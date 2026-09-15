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
            os.path.join(os.path.dirname(BASE_DIR), '.env'),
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
        'capabilities': ['none/hamming', 'p-distance', 'JC69', 'K2P', 'F84', 'LogDet', 'UPGMA', 'WPGMA', 'NJ', 'Maximum Parsimony', 'Maximum Likelihood']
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
    model = data.get('model', 'JC69')              # JC69, K2P, F84, LogDet, p-distance
    try:
        bootstrap = int(data.get('bootstrap', 0) or 0)
    except (TypeError, ValueError):
        bootstrap = 0

    # Distance-based methods that work on a distance matrix (and support bootstrap)
    DISTANCE_METHODS = ('NJ', 'UPGMA', 'WPGMA', 'FM', 'ME')

    def build_distance_tree(t, m):
        if method == 'UPGMA':
            return mytrees.upgma(t, m, weighted=False)
        if method == 'WPGMA':
            return mytrees.upgma(t, m, weighted=True)
        if method == 'FM':
            return mytrees.fitch_margoliash(t, m)
        if method == 'ME':
            return mytrees.minimum_evolution(t, m)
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
            
            # Automatically pad unaligned sequences to max length to prevent IndexError
            if seqs:
                max_len = max(len(s) for s in seqs.values())
                seqs = {k: v.ljust(max_len, '-') for k, v in seqs.items()}
                
            if len(seqs) < 2:
                return jsonify({'error': 'Você precisa fornecer pelo menos 2 sequências (táxons) para construir uma árvore filogenética.'}), 400
                
            if len(seqs) > 200:
                return jsonify({'error': f'Você forneceu {len(seqs)} sequências. O MyTrees aceita um limite máximo de 200 sequências simultâneas para garantir o desempenho do cálculo e evitar que seu navegador fique sem memória ao renderizar o gráfico. Por favor, divida suas espécies em subgrupos.'}), 400
            
            # Compute distance matrix
            taxa, matrix, matrix_stats = mytrees.compute_distance_matrix(seqs, model)

            # Build tree
            if bootstrap > 0 and method in ('UPGMA', 'WPGMA', 'NJ', 'MP'):
                # Bootstrap resampling annotates internal nodes with support (%)
                tree = mytrees.bootstrap_support(seqs, bootstrap, method, model)
            elif method == 'MP':
                intensity = data.get('parsimonyIntensity', 'exhaustive')
                rearrange = data.get('parsimonyRearrange', 'tbr')
                reps = data.get('parsimonyReps')
                n_reps = int(reps) if reps and str(reps).isdigit() else None
                tree = mytrees.maximum_parsimony_tree(seqs, intensity=intensity, rearrange=rearrange, n_reps=n_reps)
            elif method == 'ML':
                tree = mytrees.maximum_likelihood_tree(seqs, model)
            else:
                tree = build_distance_tree(taxa, matrix)

            outgroup = data.get('outgroup')
            if outgroup:
                tree = mytrees.reroot(tree, outgroup)

            newick = tree.to_newick()
            
            # Unify stats: Always compute parsimony/CI/RI for alignments
            if input_type == 'alignment' and seqs:
                p_score = mytrees.fitch_parsimony_score(tree, seqs)
                tree.metadata['parsimony_score'] = p_score
                
                max_seq_len = max(len(s) for s in seqs.values()) if seqs else 0
                M = 0
                G = 0
                for i in range(max_seq_len):
                    states = [s[i] for s in seqs.values() if i < len(s) and s[i] not in ('-', '?', 'N', 'n')]
                    if not states: continue
                    unique_states = set(states)
                    M += (len(unique_states) - 1)
                    freqs = {}
                    for st in states: freqs[st] = freqs.get(st, 0) + 1
                    if freqs:
                        G += (len(states) - max(freqs.values()))
                        
                CI = M / p_score if p_score > 0 else 1.0
                RI = (G - p_score) / (G - M) if G > M else 0.0
                tree.metadata['consistency_index'] = round(CI, 4)
                tree.metadata['retention_index'] = round(RI, 4)
                
                if 'log_likelihood' not in tree.metadata:
                    try:
                        engine = mytrees.MLEngine(seqs)
                        tree.metadata['log_likelihood'] = engine.compute_likelihood(tree)
                    except Exception:
                        pass

            stats = mytrees.tree_stats(tree)
            # Add likelihood/parsimony metadata if exists
            if 'log_likelihood' in tree.metadata:
                stats['log_likelihood'] = tree.metadata['log_likelihood']
            if 'parsimony_score' in tree.metadata:
                stats['parsimony_score'] = tree.metadata['parsimony_score']
            if 'consistency_index' in tree.metadata:
                stats['consistency_index'] = tree.metadata['consistency_index']
            if 'retention_index' in tree.metadata:
                stats['retention_index'] = tree.metadata['retention_index']
            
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
        
    except Exception:
        # Log full details server-side; return a generic message to the client
        # so internal structure / stack traces are not leaked.
        traceback.print_exc()
        return jsonify({'error': 'Falha no cálculo filogenético. Verifique os dados de entrada.'}), 500

@app.route('/api/search_pubmed', methods=['POST'])
@login_required
def search_pubmed():
    data = request.json or {}
    query_text = data.get('query', '').strip()
    limit = min(int(data.get('limit', 5)), 50)
    
    if not query_text:
        return jsonify({'error': 'Consulta vazia.'}), 400
        
    import urllib.request
    import urllib.parse
    import json
    import ssl
    
    ctx = ssl.create_default_context()
    ctx.check_hostname = False
    ctx.verify_mode = ssl.CERT_NONE
    
    query = urllib.parse.quote(query_text)
    url = f"https://www.ebi.ac.uk/europepmc/webservices/rest/search?query={query}&format=json&resultType=core&pageSize={limit}"
    try:
        req = urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0 MyTrees/1.0'})
        with urllib.request.urlopen(req, timeout=10, context=ctx) as response:
            resp_data = json.loads(response.read().decode())
            results = resp_data.get('resultList', {}).get('result', [])
            
            papers = []
            for paper in results[:limit]:
                title = paper.get('title', 'Sem título')
                abstract = paper.get('abstractText', 'Resumo não disponível.')
                author_string = paper.get('authorString', 'Autores desconhecidos')
                pmid = paper.get('pmid', '')
                doi = paper.get('doi', '')
                
                link = f"https://pubmed.ncbi.nlm.nih.gov/{pmid}" if pmid else (f"https://doi.org/{doi}" if doi else "#")
                
                papers.append({
                    'title': title,
                    'abstract': abstract,
                    'authors': author_string,
                    'link': link
                })
                
            return jsonify({'papers': papers})
    except Exception as e:
        return jsonify({'error': str(e)}), 500


def fetch_papers_from_keywords(keywords_list, taxa_list):
    import urllib.request
    import urllib.parse
    import json
    import ssl
    import random
    
    if not taxa_list and not keywords_list:
        return []
        
    papers = []
    
    ctx = ssl.create_default_context()
    ctx.check_hostname = False
    ctx.verify_mode = ssl.CERT_NONE

    query_parts = []
    if keywords_list:
        clean_kw = [k.strip() for k in keywords_list if len(k.strip()) > 2]
        if clean_kw:
            kw_str = " OR ".join([f'"{k}"' for k in clean_kw])
            query_parts.append(f"({kw_str})")
    
    if taxa_list:
        import re
        sample_taxa = random.sample(taxa_list, min(3, len(taxa_list)))
        clean_tx = []
        for t in sample_taxa:
            if len(t) >= 4 and not t.lower().startswith('seq') and 'outgroup' not in t.lower():
                # Isolar apenas as letras puras (remover underlines e blocos com numeros)
                words = re.findall(r'[A-Za-z]+', t)
                # Filtrar palavras maiores que 3 caracteres para ignorar siglas (ex: MN, MW, LC)
                valid_words = [w for w in words if len(w) >= 4 and w.lower() != 'outgroup']
                if valid_words:
                    # Tenta construir o nome binomial (Genero + especie)
                    clean_tx.append(" ".join(valid_words[:2]))
                    
        if clean_tx:
            tx_str = " OR ".join([f'"{t}"' for t in clean_tx])
            query_parts.append(f"({tx_str})")

    if not query_parts:
        query_parts.append("phylogeny")

    query_str = " AND ".join(query_parts)
    query = urllib.parse.quote(query_str)
    url = f"https://www.ebi.ac.uk/europepmc/webservices/rest/search?query={query}&format=json&resultType=core"
    try:
        req = urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0'})
        with urllib.request.urlopen(req, timeout=5, context=ctx) as response:
            data = json.loads(response.read().decode())
            results = data.get('resultList', {}).get('result', [])
            if results:
                for paper in results[:5]: # Get top 5 combined papers
                    papers.append({
                        'title': paper.get('title', 'Sem título'),
                        'authors': paper.get('authorString', 'Autores indisponíveis'),
                        'year': paper.get('pubYear', ''),
                        'journal': paper.get('journalTitle', 'Journal'),
                        'abstract': paper.get('abstractText', 'Resumo não disponível.')[:400] + '...',
                        'link': f"https://europepmc.org/article/MED/{paper.get('pmid', '')}" if paper.get('pmid') else "#"
                    })
    except Exception as e:
        print("EuropePMC fetch error:", e)
        pass
            
    return papers

@app.route('/api/ai_interpret', methods=['POST'])
@login_required
def ai_interpret():
    api_key = os.environ.get('GROQ_API_KEY')
    if not api_key or api_key == 'sua_chave_de_api_aqui':
        return jsonify({'error': 'Chave da API do Groq não configurada. Crie uma conta 100% gratuita em console.groq.com e adicione GROQ_API_KEY no arquivo .env.'}), 400
                    
    api_key = api_key.strip()
    data = request.json or {}
    stats = data.get('stats', {})
    newick = data.get('newick', '')
    matrix = data.get('matrix', [])
    taxa = data.get('taxa', [])
    outgroup = data.get('outgroup')
    
    tree_facts_json = "{}"
    if newick:
        tree_facts_json = mytrees.extract_tree_facts(newick, outgroup_name=outgroup)
        
    system_prompt = f"""Você é um pesquisador sênior em Sistemática Filogenética e Evolução Molecular redigindo a seção "Discussão" de um artigo científico. 

Seu objetivo é descrever a topologia da árvore filogenética fornecida e formular hipóteses biológicas profundas que expliquem essas relações.

DADOS DA TOPOLOGIA (JSON RÍGIDO):
{tree_facts_json}

Estatísticas do Cálculo:
{stats}

REGRAS DE GERAÇÃO:
1. FIDELIDADE TOPOLÓGICA: A estrutura do JSON é lei. Nunca invente ou altere as relações de clados e grupos-irmãos descritas nos dados.
2. PÚBLICO ESPECIALIZADO: Escreva para outros cientistas. É ESTRITAMENTE PROIBIDO explicar conceitos básicos (nunca explique o que é um clado, um grupo-irmão, um ancestral comum ou uma árvore não-enraizada). Assuma que o leitor domina a cladística.
3. JARGÃO ACADÊMICO: Utilize terminologia técnica adequada (ex: cladogênese, sinapomorfias putativas, pressão seletiva, linhagem divergente, radiação adaptativa, especiação simpátrica/alopátrica, homoplasia, host-switching).
4. TEORIZAÇÃO EVOLUTIVA: Para cada clado ou grupo-irmão identificado no JSON, utilize seu conhecimento biológico sobre os táxons para propor hipóteses evolutivas. Discuta O PORQUÊ dessa proximidade. (Ex: semelhanças em sítios de ligação a receptores, gargalos populacionais, saltos zoonóticos, adaptação a nichos ecológicos ou coevolução parasita-hospedeiro).
5. TOM E ESTRUTURA: Seja direto, objetivo e analítico. Evite frases repetitivas como "Esses dois formam um grupo irmão". Vá direto para as implicações filogenéticas.
6. PROIBIÇÃO DE CITAÇÕES EXTERNAS: É estritamente proibido citar, referenciar ou inventar artigos científicos, estudos ou literatura externa. Limite sua discussão de forma absoluta às implicações biológicas da topologia fornecida no JSON.
7. ESTÉTICA VISUAL (ESTILO GEMINI): A formatação da sua resposta deve ser linda, moderna e altamente engajadora! Utilize muitos EMOJIS biológicos ou científicos (ex: 🧬, 🌿, 🦠, 🦇, 📊, 🔍) ao lado dos subtítulos e tópicos. Quebre o texto longo com subtítulos em Markdown (## e ###). Use MUITO **negrito** nas palavras-chave, nomes de clados e táxons. Estruture a leitura usando listas (bullet points).
8. EXPORTAÇÃO DE KEYWORDS: Ao final da sua resposta, adicione UMA ÚNICA LINHA no formato `KEYWORDS: termo1, termo2, termo3, termo4, termo5` contendo de 5 a 7 termos científicos/evolutivos fundamentais abordados na sua análise (obrigatório escrever os termos em INGLÊS, ex: Allopatric Speciation, Coevolution, Genetic Drift).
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
            model="llama-3.3-70b-versatile",
            temperature=0.4,
            top_p=0.85
        )
        
        ai_text = chat_completion.choices[0].message.content
        
        # Extrair KEYWORDS: usando regex para a busca no EuropePMC
        import re
        keywords_list = []
        match = re.search(r'KEYWORDS:?\*?\*?\s*\*?\*?\s*(.*)', ai_text, re.IGNORECASE)
        if match:
            kw_str = match.group(1)
            kw_str = re.sub(r'[*_#`]', '', kw_str)
            keywords_list = [k.strip() for k in kw_str.split(',') if k.strip()]
            # Remover a linha inteira contendo as KEYWORDS do texto original
            ai_text = re.sub(r'(?i)^.*KEYWORDS:?.*$', '', ai_text, flags=re.MULTILINE).strip()
            
        suggested_papers = fetch_papers_from_keywords(keywords_list, taxa)
        
        return jsonify({
            'result': ai_text,
            'papers': suggested_papers
        })
        
    except Exception as e:
        traceback.print_exc()
        return jsonify({'error': f"Erro na requisição ao Groq: {str(e)}"}), 500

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
