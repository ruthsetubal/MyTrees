import os
import sys
import traceback
import webbrowser
import threading
import re

from flask import Flask, request, jsonify, send_from_directory
from flask_login import login_required


# ─── PyInstaller compatibility ───────────────────────────────────────────────
def _is_frozen():
    """Return True when running inside a PyInstaller bundle."""
    return getattr(sys, 'frozen', False) and hasattr(sys, '_MEIPASS')


def resource_path(relative_path: str) -> str:
    """Get the absolute path to a resource.

    Works both in normal dev mode and when bundled by PyInstaller.
    PyInstaller extracts data files to a temp folder stored in sys._MEIPASS.
    """
    if _is_frozen():
        base = sys._MEIPASS
    else:
        base = os.path.dirname(os.path.abspath(__file__))
    return os.path.join(base, relative_path)


# Allow importing sibling modules (mytrees, models, auth) by absolute name
BASE_DIR = resource_path('.')
sys.path.insert(0, BASE_DIR)

# Load environment variables from a .env file.
# In dev the .env lives at the repo root (one level above backend/).
# In a frozen build the .env can sit next to the executable.
try:
    from dotenv import load_dotenv
    if _is_frozen():
        _env_candidates = [
            os.path.join(os.path.dirname(sys.executable), '.env'),
            os.path.join(os.getcwd(), '.env'),
        ]
    else:
        _env_candidates = [
            os.path.join(os.path.dirname(os.path.normpath(BASE_DIR)), '.env'),
        ]
    for _env_path in _env_candidates:
        if os.path.isfile(_env_path):
            load_dotenv(_env_path, override=True)
            break
except ImportError:
    pass

import mytrees
from models import db
from auth import auth_bp, init_auth

app = Flask(__name__)

# ─── Configuration ───────────────────────────────────────────────────────────
app.config['SECRET_KEY'] = os.environ.get('SECRET_KEY', 'dev-insecure-change-me')

# Database: in a frozen build we store the DB next to the executable so that
# it persists between runs (the _MEIPASS temp folder is wiped on exit).
# In dev mode the DB lives inside backend/ as before.
if _is_frozen():
    _db_dir = os.path.dirname(sys.executable)
else:
    _db_dir = BASE_DIR

database_url = os.environ.get('DATABASE_URL', 'sqlite:///mytrees.db')
if database_url.startswith('sqlite:///'):
    rel = database_url[len('sqlite:///'):]
    if not os.path.isabs(rel):
        database_url = 'sqlite:///' + os.path.join(_db_dir, rel)
app.config['SQLALCHEMY_DATABASE_URI'] = database_url
app.config['SQLALCHEMY_TRACK_MODIFICATIONS'] = False

# Session cookie hardening. SESSION_COOKIE_SECURE must stay off for local http
# development (a Secure cookie is not sent over http); enable it behind HTTPS.
app.config['SESSION_COOKIE_HTTPONLY'] = True
app.config['SESSION_COOKIE_SAMESITE'] = 'Lax'
app.config['SESSION_COOKIE_SECURE'] = os.environ.get('SESSION_COOKIE_SECURE', '0') == '1'

# ─── Extensions ──────────────────────────────────────────────────────────────
db.init_app(app)
init_auth(app)
app.register_blueprint(auth_bp)

with app.app_context():
    db.create_all()

# Resolve frontend absolute directory path.
# In the PyInstaller bundle the frontend/ tree is packed inside _MEIPASS.
if _is_frozen():
    frontend_dir = resource_path('frontend')
else:
    frontend_dir = os.path.abspath(os.path.join(BASE_DIR, '..', 'frontend'))

# Note: the frontend is served same-origin by this app, so no permissive CORS
# headers are needed (the previous Access-Control-Allow-Origin '*' was removed).

@app.route('/api/test', methods=['GET', 'OPTIONS'])
def test_connection():
    if request.method == 'OPTIONS':
        return jsonify({'status': 'ok'})
    return jsonify({
        'status': 'connected',
        'message': 'MyTrees Backend Server is Active!',
        'engine': 'Python v3 (Flask)',
        'capabilities': ['none/hamming', 'p-distance', 'JC69', 'K2P', 'F84', 'TN93', 'LogDet', 'UPGMA', 'WPGMA', 'NJ',
                         'BIONJ', 'Fitch-Margoliash', 'Minimum Evolution', 'Maximum Parsimony',
                         'Maximum Likelihood (GTR family, Mk/Mkv, +G4, SH-aLRT)']
    })

@app.route('/api/build_tree', methods=['POST', 'OPTIONS'])
@login_required
def build_tree():
    if request.method == 'OPTIONS':
        return jsonify({'status': 'ok'})
        
    data = request.json or {}
    
    # 1. Inputs
    input_type = data.get('inputType', 'alignment')  # 'alignment' or 'matrix'
    method = data.get('method', 'NJ')              # NJ, UPGMA, WPGMA, FM, ME, MP, ML
    model = data.get('model', 'JC69')              # JC69, K2P, F84, TN93, LogDet, p-distance, none
    try:
        bootstrap = int(data.get('bootstrap', 0) or 0)
    except (TypeError, ValueError):
        bootstrap = 0

    # Distance-based methods that work on a distance matrix (and support bootstrap)
    DISTANCE_METHODS = ('NJ', 'BIONJ', 'UPGMA', 'WPGMA', 'FM', 'ME')

    def build_distance_tree(t, m):
        if method == 'UPGMA':
            return mytrees.upgma(t, m, weighted=False)
        if method == 'WPGMA':
            return mytrees.upgma(t, m, weighted=True)
        if method == 'FM':
            return mytrees.fitch_margoliash(t, m)
        if method == 'ME':
            return mytrees.minimum_evolution(t, m)
        if method == 'BIONJ':
            return mytrees.bionj(t, m)
        return mytrees.neighbor_joining(t, m)
    
    # 2. Logic based on input type
    taxa = []
    matrix = []
    newick = ""
    stats = {}
    
    try:
        if input_type == 'alignment':
            # Receive sequence map
            seqs_raw = data.get('seqs', {})
            # Parse alignments if text is passed instead
            raw_text = data.get('alignmentText', '')
            
            if raw_text.strip():
                seqs = mytrees.parse_alignment_auto(raw_text)
            else:
                seqs = seqs_raw
                
            if not seqs:
                return jsonify({'error': 'Nenhuma sequência biológica válida carregada.'}), 400
                
            # Clean seqs keys and values
            seqs = {k.strip(): v.replace(" ", "").upper() for k, v in seqs.items() if k.strip()}

            # Matriz/alinhamento precisa ter o mesmo nº de caracteres em todas as
            # linhas. Antes as linhas curtas eram completadas com '-' sem aviso,
            # o que escondia leituras erradas e sequências não alinhadas.
            lens = {k: len(v) for k, v in seqs.items()}
            if seqs and len(set(lens.values())) > 1:
                common = max(set(lens.values()), key=list(lens.values()).count)
                bad = [f'{k} ({n})' for k, n in lens.items() if n != common][:6]
                return jsonify({'error': f'As linhas não têm o mesmo número de caracteres (a maioria tem {common}). '
                                         f'Confira: {", ".join(bad)}. Sequências de DNA precisam estar alinhadas.'}), 400
                
            if len(seqs) < 2:
                return jsonify({'error': 'Você precisa fornecer pelo menos 2 sequências (táxons) para construir uma árvore filogenética.'}), 400
                
            if len(seqs) > 200:
                return jsonify({'error': f'Você forneceu {len(seqs)} sequências. O MyTrees aceita um limite máximo de 200 sequências simultâneas para garantir o desempenho do cálculo e evitar que seu navegador fique sem memória ao renderizar o gráfico. Por favor, divida suas espécies em subgrupos.'}), 400
            
            # Compute distance matrix
            taxa, matrix, matrix_stats = mytrees.compute_distance_matrix(seqs, model)

            # Build tree
            outgroup = data.get('outgroup')
            reps = data.get('parsimonyReps')
            parsimony_options = {
                'intensity': data.get('parsimonyIntensity', 'exhaustive'),
                'rearrange': data.get('parsimonyRearrange', 'tbr'),
                'n_reps': int(reps) if reps and str(reps).isdigit() else None,
            }
            gamma = str(data.get('gamma', '')).lower() in ('1', 'true', 'on', 'yes')
            rooted = False
            if method == 'ML':
                # ML: busca NNI a partir de BIONJ; o "bootstrap" escolhido vira o
                # nº de réplicas RELL do SH-aLRT (suporte rápido do IQ-TREE/PhyML).
                tree = mytrees.maximum_likelihood_tree(seqs, model, gamma=gamma,
                                                       sh_alrt_reps=bootstrap,
                                                       outgroup=outgroup or None)
                rooted = True
            elif bootstrap > 0 and method in ('UPGMA', 'WPGMA', 'NJ', 'BIONJ', 'FM', 'ME', 'MP'):
                # Cada réplica usa o mesmo método da árvore principal; o suporte é
                # escrito depois do enraizamento pelo outgroup.
                tree = mytrees.bootstrap_support(seqs, bootstrap, method, model,
                                                 outgroup=outgroup or None,
                                                 parsimony_options=parsimony_options)
                rooted = True
            elif method == 'MP':
                tree = mytrees.maximum_parsimony_tree(seqs, **parsimony_options)
            else:
                tree = build_distance_tree(taxa, matrix)

            mp_info = {k: tree.metadata.get(k) for k in ('mp_replicates', 'mp_best_hits', 'mp_n_trees', 'mp_length')
                       if tree.metadata.get(k) is not None}
            if outgroup and not rooted:
                tree = mytrees.reroot(tree, outgroup)
            tree.metadata.update(mp_info)
            # mesma topologia → mesmo desenho em toda execução
            mytrees.order_children(tree, list(seqs.keys()))

            newick = tree.to_newick()
            
            # Estatísticas da árvore final, para qualquer método (como o PAUP*
            # faz com "describetrees"): comprimento de parcimônia, CI, RI, RC,
            # HI e CI sem caracteres não informativos.
            if seqs:
                # MP: o comprimento é o das árvores mais parcimoniosas. O consenso
                # estrito pode ter politomias "duras", cujo comprimento é maior.
                p_score = float(tree.metadata['mp_length']) if method == 'MP' and tree.metadata.get('mp_length') is not None \
                    else mytrees.fitch_parsimony_score(tree, seqs)
                tree.metadata['parsimony_score'] = p_score
                tree.metadata.update(mytrees.parsimony_indices(seqs, tree, p_score))
                # A lnL (com AIC/BIC) só é calculada no método ML, onde é o
                # próprio critério. Otimizar a verossimilhança de toda árvore de
                # NJ/UPGMA/MP deixava análises simples vários segundos mais lentas.
                # (mytrees.tree_log_likelihood continua disponível se precisar.)

            stats = mytrees.tree_stats(tree)
            for k in ('log_likelihood', 'aic', 'aicc', 'bic', 'ml_model', 'ml_params', 'ml_n_params',
                      'ml_nni_rounds', 'ml_seconds', 'ml_note', 'support_type', 'sh_alrt_reps',
                      'outgroup_warning', 'mp_replicates', 'mp_best_hits', 'mp_n_trees',
                      'parsimony_score', 'consistency_index', 'retention_index',
                      'rescaled_consistency_index', 'homoplasy_index', 'ci_excluding_uninformative',
                      'min_steps', 'max_steps', 'informative_characters', 'n_characters',
                      'fm_sum_of_squares', 'fm_apsd', 'fm_note', 'me_tree_length'):
                if tree.metadata.get(k) is not None:
                    stats[k] = tree.metadata[k]
            
            # Merge matrix stats
            stats.update(matrix_stats)
            # Empirical nucleotide frequencies (for the statistics view)
            try:
                stats['base_frequencies'] = mytrees.get_base_frequencies(list(seqs.values()))
            except Exception:
                pass

        elif input_type == 'matrix':
            # Receive pre-computed matrix
            taxa = data.get('taxa', [])
            matrix = data.get('matrix', [])
            
            # Parse matrix from text if passed
            raw_matrix_text = data.get('matrixText', '')
            if raw_matrix_text.strip():
                taxa, matrix = mytrees.parse_phylip_matrix(raw_matrix_text)
                
            if not taxa or len(taxa) < 2:
                return jsonify({'error': 'Matriz inválida. Forneça uma matriz de distâncias (CSV ou PHYLIP) com pelo menos 2 táxons.'}), 400
                
            if len(taxa) > 200:
                return jsonify({'error': f'Sua matriz contém {len(taxa)} táxons. O limite máximo da aplicação é de 200 para evitar travamentos de memória no seu navegador.'}), 400
                
            # Build tree from matrix (MP & ML require alignments, fall back to NJ)
            if method in ('MP', 'ML'):
                method = 'NJ'  # Override to Neighbor Joining

            tree = build_distance_tree(taxa, matrix)
            
            outgroup = data.get('outgroup')
            if outgroup:
                tree = mytrees.reroot(tree, outgroup)

            newick = tree.to_newick()
            stats = mytrees.tree_stats(tree)
            
            # Analyze matrix stats
            matrix_stats = mytrees.analyze_matrix_stats(taxa, matrix)
            stats.update(matrix_stats)
            
        else:
            return jsonify({'error': 'Tipo de entrada não reconhecido.'}), 400
            
        # Surface bootstrap replicate count in stats when present
        if 'bootstrap_reps' in tree.metadata:
            stats['bootstrap_reps'] = tree.metadata['bootstrap_reps']

        return jsonify({
            # Structured tree preserves internal-node metadata (e.g. bootstrap
            # support) that a bare Newick string would lose.
            'tree': tree.to_dict(),
            'newick': newick + ";",
            'taxa': taxa,
            'matrix': matrix,
            'stats': stats,
            'method': method,
            'model': model
        })
        
    except (mytrees.MatrixParseError, mytrees.OutgroupError) as e:
        # Erros de leitura da matriz e de outgroup não encontrado já vêm com
        # mensagem pronta para o usuário.
        return jsonify({'error': str(e)}), 400
    except Exception:
        # Log full details server-side; return a generic message to the client
        # so internal structure / stack traces are not leaked.
        traceback.print_exc()
        return jsonify({'error': 'Falha no cálculo filogenético. Verifique os dados de entrada.'}), 500

# ─── Literatura científica ────────────────────────────────────────────────────
# Fonte principal: OpenAlex (https://openalex.org), índice aberto com mais de
# 250 milhões de trabalhos de TODAS as áreas (não só saúde), gratuito e sem
# chave de API. Se ele falhar ou não achar nada, usamos o Europe PMC como reserva.

OPENALEX_URL = 'https://api.openalex.org/works'
EUROPEPMC_URL = 'https://www.ebi.ac.uk/europepmc/webservices/rest/search'
_LIT_HEADERS = {'User-Agent': 'MyTrees/1.0 (phylogenetics workspace)'}


def _http_json(url, timeout=10):
    import json
    import urllib.request
    # Certificado HTTPS verificado (antes a verificação era desligada).
    req = urllib.request.Request(url, headers=_LIT_HEADERS)
    with urllib.request.urlopen(req, timeout=timeout) as response:
        return json.loads(response.read().decode('utf-8'))


def _strip_tags(text):
    return re.sub(r'<[^>]+>', '', text or '').strip()


def _openalex_abstract(inverted_index):
    """O OpenAlex guarda o resumo como índice invertido {palavra: [posições]}."""
    if not inverted_index:
        return ''
    positions = []
    for word, idxs in inverted_index.items():
        for i in idxs:
            positions.append((i, word))
    positions.sort()
    return ' '.join(w for _, w in positions)


def _parse_year_range(data):
    """Lê year_from / year_to do pedido. Devolve (ano_inicial, ano_final),
    cada um podendo ser None (sem limite naquele lado). Ignora valores
    inválidos e inverte o intervalo se vier ao contrário."""
    import datetime
    max_year = datetime.date.today().year + 1

    def one(v):
        try:
            y = int(str(v).strip())
        except (TypeError, ValueError):
            return None
        return y if 1500 <= y <= max_year else None

    y_from, y_to = one(data.get('year_from')), one(data.get('year_to'))
    if y_from and y_to and y_from > y_to:
        y_from, y_to = y_to, y_from
    return y_from, y_to


def search_openalex(query, limit=10, year_from=None, year_to=None):
    import urllib.parse
    query_params = {
        'search': query,
        'per-page': max(1, min(int(limit), 50)),
        'select': 'id,doi,display_name,publication_year,authorships,primary_location,'
                  'abstract_inverted_index,cited_by_count,open_access',
    }
    # Filtro de ano do OpenAlex: publication_year:2010-2020, >2009 ou <2021
    if year_from and year_to:
        query_params['filter'] = f'publication_year:{year_from}-{year_to}'
    elif year_from:
        query_params['filter'] = f'publication_year:>{year_from - 1}'
    elif year_to:
        query_params['filter'] = f'publication_year:<{year_to + 1}'
    params = urllib.parse.urlencode(query_params)
    data = _http_json(f'{OPENALEX_URL}?{params}', timeout=12)
    papers = []
    for w in data.get('results', []):
        authors = [((a.get('author') or {}).get('display_name') or '') for a in (w.get('authorships') or [])]
        authors = [a for a in authors if a]
        author_str = ', '.join(authors[:6]) + (' et al.' if len(authors) > 6 else '')
        source = ((w.get('primary_location') or {}).get('source') or {}).get('display_name') or ''
        doi = w.get('doi') or ''
        oa = (w.get('open_access') or {}).get('oa_url') or ''
        papers.append({
            'title': _strip_tags(w.get('display_name')) or 'Sem título',
            'authors': author_str or 'Autores não informados',
            'year': w.get('publication_year') or '',
            'journal': source,
            'abstract': _openalex_abstract(w.get('abstract_inverted_index')) or 'Resumo não disponível.',
            'link': doi or w.get('id') or '#',
            'open_access_url': oa,
            'citations': w.get('cited_by_count') or 0,
            'source': 'OpenAlex',
        })
    return papers


def search_europepmc(query, limit=10, year_from=None, year_to=None):
    import urllib.parse
    if year_from or year_to:
        query = f'({query}) AND PUB_YEAR:[{year_from or 1500} TO {year_to or 3000}]'
    params = urllib.parse.urlencode({
        'query': query, 'format': 'json', 'resultType': 'core',
        'pageSize': max(1, min(int(limit), 50)),
    })
    data = _http_json(f'{EUROPEPMC_URL}?{params}', timeout=20)
    papers = []
    for p in data.get('resultList', {}).get('result', [])[:limit]:
        pmid, doi = p.get('pmid', ''), p.get('doi', '')
        papers.append({
            'title': _strip_tags(p.get('title')) or 'Sem título',
            'authors': p.get('authorString', 'Autores não informados'),
            'year': p.get('pubYear', ''),
            'journal': p.get('journalTitle', ''),
            'abstract': _strip_tags(p.get('abstractText')) or 'Resumo não disponível.',
            'link': f'https://doi.org/{doi}' if doi else (f'https://europepmc.org/article/MED/{pmid}' if pmid else '#'),
            'open_access_url': '',
            'citations': p.get('citedByCount', 0),
            'source': 'Europe PMC',
        })
    return papers


def search_literature(query, limit=10, year_from=None, year_to=None):
    """OpenAlex primeiro; Europe PMC se o OpenAlex falhar ou vier vazio."""
    try:
        papers = search_openalex(query, limit, year_from, year_to)
        if papers:
            return papers
    except Exception as e:
        print('OpenAlex indisponível, usando Europe PMC:', e)
    try:
        return search_europepmc(query, limit, year_from, year_to)
    except Exception as e:
        print('Europe PMC indisponível:', e)
        raise


@app.route('/api/inspect_matrix', methods=['POST'])
@login_required
def inspect_matrix():
    """Lê a matriz com o MESMO leitor da análise e devolve os nomes dos
    táxons (para a lista de sugestões do campo de outgroup) e a conferência
    dos outgroups digitados. Não calcula árvore."""
    data = request.json or {}
    text = data.get('text', '') or ''
    out = {'taxa': [], 'nchar': 0, 'outgroup': None}
    if not text.strip() or text.strip().startswith('('):
        return jsonify(out)
    try:
        seqs = mytrees.parse_alignment_auto(text)
        if not seqs:
            taxa, _m = mytrees.parse_phylip_matrix(text)
        else:
            taxa = list(seqs)
        out['taxa'] = taxa
        out['nchar'] = max((len(v) for v in seqs.values()), default=0) if seqs else 0
    except mytrees.MatrixParseError as e:
        out['error'] = str(e)
        return jsonify(out)
    except Exception:
        traceback.print_exc()
        out['error'] = 'Não foi possível ler os dados.'
        return jsonify(out)

    requested = mytrees.parse_outgroup_list(data.get('outgroup', '') or '')
    if requested:
        import difflib
        norm = {}
        for t in out['taxa']:
            norm.setdefault(mytrees._normalize_taxon_name(t), []).append(t)
        found, missing, ambiguous = [], [], []
        for nm in requested:
            k = mytrees._normalize_taxon_name(nm)
            if k in norm and len(norm[k]) == 1:
                found.append(norm[k][0])
            elif k in norm:
                ambiguous.append(nm)
            else:
                sug = difflib.get_close_matches(k, list(norm), n=1, cutoff=0.6)
                missing.append({'name': nm, 'suggestion': norm[sug[0]][0] if sug else None})
        out['outgroup'] = {'found': found, 'missing': missing, 'ambiguous': ambiguous}
    return jsonify(out)


@app.route('/api/search_literature', methods=['POST'])
@app.route('/api/search_pubmed', methods=['POST'])   # nome antigo, mantido por compatibilidade
@login_required
def search_pubmed():
    data = request.json or {}
    query_text = (data.get('query') or '').strip()
    try:
        limit = max(1, min(int(data.get('limit', 10)), 50))
    except (TypeError, ValueError):
        limit = 10
    if not query_text:
        return jsonify({'error': 'Consulta vazia.'}), 400
    year_from, year_to = _parse_year_range(data)
    try:
        return jsonify({'papers': search_literature(query_text, limit, year_from, year_to)})
    except Exception:
        traceback.print_exc()
        return jsonify({'error': 'Não foi possível consultar as bases de artigos agora. Tente de novo em instantes.'}), 502


def fetch_papers_from_keywords(keywords_list, taxa_list, year_from=None, year_to=None):
    import random

    if not taxa_list and not keywords_list:
        return []

    query_parts = []
    if keywords_list:
        clean_kw = [k.strip() for k in keywords_list if len(k.strip()) > 2]
        if clean_kw:
            query_parts.append('(' + ' OR '.join(f'"{k}"' for k in clean_kw) + ')')

    if taxa_list:
        sample_taxa = random.sample(taxa_list, min(3, len(taxa_list)))
        clean_tx = []
        for t in sample_taxa:
            if len(t) >= 4 and not t.lower().startswith('seq') and 'outgroup' not in t.lower():
                # Só as letras (sem underlines e blocos com números); palavras
                # com 4+ letras para ignorar siglas (ex.: MN, MW, LC)
                words = [w for w in re.findall(r'[A-Za-z]+', t) if len(w) >= 4 and w.lower() != 'outgroup']
                if words:
                    clean_tx.append(' '.join(words[:2]))   # gênero + espécie
        if clean_tx:
            query_parts.append('(' + ' OR '.join(f'"{t}"' for t in clean_tx) + ')')

    if not query_parts:
        query_parts.append('phylogeny')

    try:
        papers = search_literature(' AND '.join(query_parts), 5, year_from, year_to)
    except Exception:
        return []
    for p in papers:
        if len(p['abstract']) > 400:
            p['abstract'] = p['abstract'][:400].rsplit(' ', 1)[0] + '…'
    return papers

@app.route('/api/ai_interpret', methods=['POST'])
@login_required
def ai_interpret():
    api_key = os.environ.get('GROQ_API_KEY')
    if not api_key or api_key in ('sua_chave_de_api_aqui', 'your_groq_api_key_here'):
        return jsonify({'error': 'Chave da API do Groq não configurada. Crie uma conta 100% gratuita em console.groq.com e adicione GROQ_API_KEY no arquivo .env.'}), 400

    api_key = api_key.strip()
    data = request.json or {}
    stats = data.get('stats', {})
    newick = data.get('newick', '')
    matrix = data.get('matrix', [])
    taxa = data.get('taxa', [])
    outgroup = data.get('outgroup')
    tree_taxa = data.get('treeTaxa') or taxa or None
    method_used = data.get('method') or ''

    tree_facts_json = "{}"
    if newick:
        tree_facts_json = mytrees.extract_tree_facts(newick, outgroup_name=outgroup, taxa=tree_taxa)
        
    system_prompt = f"""Você é um pesquisador sênior em Sistemática Filogenética e Evolução Molecular redigindo a seção "Discussão" de um artigo científico. 

Seu objetivo é descrever a topologia da árvore filogenética fornecida e formular hipóteses biológicas profundas que expliquem essas relações.

DADOS DA TOPOLOGIA (JSON RÍGIDO):
{tree_facts_json}

Método de reconstrução: {method_used or 'não informado'}

Estatísticas do Cálculo:
{stats}

REGRAS DE GERAÇÃO:
1. FIDELIDADE TOPOLÓGICA: A estrutura do JSON é lei. Nunca invente ou altere as relações de clados e grupos-irmãos descritas nos dados. Leia a hierarquia pela "estrutura_aninhada" e pelo campo "grupo_irmao" de cada clado; a ordem dos nomes dentro das listas é alfabética e NÃO representa ordem de ramificação.
2. PÚBLICO ESPECIALIZADO: Escreva para outros cientistas. É ESTRITAMENTE PROIBIDO explicar conceitos básicos (nunca explique o que é um clado, um grupo-irmão, um ancestral comum ou uma árvore não-enraizada). Assuma que o leitor domina a cladística.
3. JARGÃO ACADÊMICO: Utilize terminologia técnica adequada (ex: cladogênese, sinapomorfias putativas, pressão seletiva, linhagem divergente, radiação adaptativa, especiação simpátrica/alopátrica, homoplasia, host-switching).
4. TEORIZAÇÃO EVOLUTIVA: Para os clados e grupos-irmãos do JSON, proponha hipóteses evolutivas e discuta O PORQUÊ da proximidade. Use apenas fatos biológicos amplamente estabelecidos sobre os táxons; NÃO cite mutações, resíduos, genes, datas ou valores específicos a menos que tenha alta certeza de que são corretos. Apresente explicações causais como hipóteses, não como fatos. NUNCA invente caracteres morfológicos, comportamentos, hábitats ou distribuições para um táxon: se não tiver conhecimento confiável sobre ele (por exemplo, espécies novas "sp. n." ou pouco estudadas), diga que a hipótese depende dos caracteres da matriz e não atribua traços específicos.
4b. ENRAIZAMENTO E OUTGROUP: Siga o campo "enraizamento" do JSON. Se a árvore estiver enraizada pelo outgroup, NÃO a chame de não-enraizada; a raiz fica entre o outgroup e o restante. Táxons de outgroup servem para polarizar os caracteres: a posição relativa entre eles depende da amostragem e NÃO deve gerar propostas taxonômicas (nunca proponha elevar, rebaixar ou reclassificar gêneros ou famílias com base nessa árvore). Politomias listadas no JSON são relações não resolvidas pelos dados: não descreva ordem de divergência dentro delas.
5. TOM E ESTRUTURA: Seja direto, objetivo e analítico. Evite frases repetitivas como "Esses dois formam um grupo irmão". Vá direto para as implicações filogenéticas.
6. PROIBIÇÃO DE CITAÇÕES EXTERNAS: É estritamente proibido citar, referenciar ou inventar artigos científicos, estudos ou literatura externa. Limite sua discussão de forma absoluta às implicações biológicas da topologia fornecida no JSON.
7. ESTÉTICA VISUAL (ESTILO GEMINI): A formatação da sua resposta deve ser linda, moderna e altamente engajadora! Utilize muitos EMOJIS biológicos ou científicos (ex: 🧬, 🌿, 🦠, 🦇, 📊, 🔍) ao lado dos subtítulos e tópicos. Quebre o texto longo com subtítulos em Markdown (## e ###). Use MUITO **negrito** nas palavras-chave, nomes de clados e táxons. Estruture a leitura usando listas (bullet points).
8. EXPORTAÇÃO DE KEYWORDS: Ao final da sua resposta, adicione UMA ÚNICA LINHA no formato `KEYWORDS: termo1, termo2, termo3, termo4, termo5` contendo de 5 a 7 termos científicos/evolutivos fundamentais abordados na sua análise (obrigatório escrever os termos em INGLÊS, ex: Allopatric Speciation, Coevolution, Genetic Drift).
9. PONTUAÇÃO: Nunca use travessão (— ou –). Use vírgula, dois-pontos, parênteses ou divida em duas frases.
"""

    messages_payload = [{"role": "system", "content": system_prompt}]
    
    frontend_messages = data.get('messages', [])
    if frontend_messages:
        # Pega apenas a ÚLTIMA mensagem para isolar o contexto (Stateless)
        last_message = frontend_messages[-1]
        messages_payload.append(last_message)
    else:
        messages_payload.append({"role": "user", "content": "Faça uma descrição detalhada e aprofundada da topologia da árvore: aponte os clados principais, cite as espécies mais divergentes, analise os grupos-irmãos diretos e interprete as estatísticas. Use todo o seu conhecimento."})

    try:
        from groq import Groq

        client = Groq(api_key=api_key)

        chat_completion = client.chat.completions.create(
            messages=messages_payload,
            model="openai/gpt-oss-120b",
            temperature=0.4,
            top_p=0.85,
            reasoning_effort="medium",
            # Folga para raciocínio + resposta longa; sem isso a resposta pode ser cortada no limite padrão (~3k)
            max_completion_tokens=16000,
        )

        choice = chat_completion.choices[0]
        ai_text = choice.message.content
        if not ai_text:
            return jsonify({'error': "O Groq retornou uma resposta vazia. Tente novamente."}), 502
        if choice.finish_reason == 'length':
            print("Aviso: resposta do Groq atingiu o limite de tokens e pode estar incompleta.")

        # Extrair KEYWORDS: usadas na busca de artigos (OpenAlex)
        import re
        keywords_list = []
        match = re.search(r'KEYWORDS:?\*?\*?\s*\*?\*?\s*(.*)', ai_text, re.IGNORECASE)
        if match:
            kw_str = match.group(1)
            kw_str = re.sub(r'[*_#`]', '', kw_str)
            keywords_list = [k.strip() for k in kw_str.split(',') if k.strip()]
            # Remover a linha inteira contendo as KEYWORDS do texto original
            ai_text = re.sub(r'(?i)^.*KEYWORDS:?.*$', '', ai_text, flags=re.MULTILINE).strip()
            
        year_from, year_to = _parse_year_range(data)
        suggested_papers = fetch_papers_from_keywords(keywords_list, taxa, year_from, year_to)
        
        return jsonify({
            'result': ai_text,
            'papers': suggested_papers
        })
        
    except Exception as e:
        traceback.print_exc()
        msg = str(e)
        if '429' in msg or 'rate_limit' in msg.lower():
            return jsonify({'error': "Limite gratuito do Groq atingido. Aguarde alguns minutos e tente novamente."}), 429
        return jsonify({'error': f"Erro na requisição ao Groq: {msg}"}), 500

# ─── Static Files Router ─────────────────────────────────────────────────────

@app.route('/')
def serve_landing():
    # Public marketing landing page
    return send_from_directory(frontend_dir, 'index.html')

@app.route('/app')
def serve_app():
    # The phylogenetics workspace (SPA); gated by the login overlay
    return send_from_directory(frontend_dir, 'app.html')

@app.route('/<path:path>')
def serve_static(path):
    full = os.path.join(frontend_dir, path)
    if os.path.isfile(full):
        return send_from_directory(frontend_dir, path)
    # Unknown path → fall back to the landing page
    return send_from_directory(frontend_dir, 'index.html')

if __name__ == '__main__':
    # Make sure frontend dir exists
    os.makedirs(frontend_dir, exist_ok=True)
    debug = os.environ.get('FLASK_DEBUG', '0') == '1'
    port = int(os.environ.get('PORT', '5000'))

    url = f"http://localhost:{port}"
    print(f"Iniciando MyTrees em {url}  (debug={debug})")
    print(f"Servindo arquivos estáticos de: {frontend_dir}")

    # When running as a frozen executable, automatically open the browser
    if _is_frozen():
        threading.Timer(1.5, lambda: webbrowser.open(url)).start()

    app.run(host='0.0.0.0', port=port, debug=debug)
