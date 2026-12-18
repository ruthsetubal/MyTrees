"""Servidor do MyTrees: API de análise filogenética e interpretação por IA."""

import os
import sys
import threading
import time
import traceback
import uuid
import webbrowser

from flask import Flask, jsonify, request, send_from_directory
from flask_login import current_user, login_required

FROZEN = getattr(sys, 'frozen', False) and hasattr(sys, '_MEIPASS')
BASE_DIR = sys._MEIPASS if FROZEN else os.path.dirname(os.path.abspath(__file__))
FRONTEND_DIR = os.path.join(BASE_DIR, 'frontend') if FROZEN else os.path.join(os.path.dirname(BASE_DIR), 'frontend')
DATA_DIR = os.path.dirname(sys.executable) if FROZEN else BASE_DIR   # o banco persiste fora do _MEIPASS
sys.path.insert(0, BASE_DIR)

try:
    from dotenv import load_dotenv
    env_files = ([os.path.join(DATA_DIR, '.env'), os.path.join(os.getcwd(), '.env')] if FROZEN
                 else [os.path.join(os.path.dirname(BASE_DIR), '.env')])
    env_file = next((p for p in env_files if os.path.isfile(p)), None)
    if env_file:
        load_dotenv(env_file, override=True)
except ImportError:
    pass

import mytrees  # noqa: E402
from auth import auth_bp, init_auth  # noqa: E402
from models import db  # noqa: E402

app = Flask(__name__)
app.config['SECRET_KEY'] = os.environ.get('SECRET_KEY', 'dev-insecure-change-me')
database_url = os.environ.get('DATABASE_URL', 'sqlite:///mytrees.db')
if database_url.startswith('sqlite:///') and not os.path.isabs(database_url[10:]):
    database_url = 'sqlite:///' + os.path.join(DATA_DIR, database_url[10:])
app.config['SQLALCHEMY_DATABASE_URI'] = database_url
app.config['SQLALCHEMY_TRACK_MODIFICATIONS'] = False
app.config['SESSION_COOKIE_HTTPONLY'] = True
app.config['SESSION_COOKIE_SAMESITE'] = 'Lax'
# Secure só atrás de HTTPS: em http local o cookie não seria enviado
app.config['SESSION_COOKIE_SECURE'] = os.environ.get('SESSION_COOKIE_SECURE', '0') == '1'

db.init_app(app)
init_auth(app)
app.register_blueprint(auth_bp)
with app.app_context():
    db.create_all()

MAX_TAXA = 200
DISTANCE_METHODS = ('NJ', 'BIONJ', 'UPGMA', 'WPGMA', 'FM', 'ME')
STAT_KEYS = ('log_likelihood', 'aic', 'aicc', 'bic', 'ml_model', 'ml_params', 'ml_n_params',
             'ml_nni_rounds', 'ml_seconds', 'ml_note', 'support_type', 'sh_alrt_reps',
             'outgroup_warning', 'mp_replicates', 'mp_best_hits', 'mp_n_trees',
             'parsimony_score', 'consistency_index', 'retention_index',
             'rescaled_consistency_index', 'homoplasy_index', 'ci_excluding_uninformative',
             'min_steps', 'max_steps', 'informative_characters', 'n_characters',
             'fm_sum_of_squares', 'fm_apsd', 'fm_note', 'me_tree_length',
             'mp_consensus', 'mp_majority_cutoff', 'mp_pool_capped', 'mp_plateau_incomplete',
             'bremer_complete', 'bremer_seconds', 'bayes_generations', 'bayes_generations_requested',
             'bayes_samplefreq', 'bayes_samples', 'bayes_burnin', 'bayes_runs', 'bayes_asdsf',
             'bayes_mean_lnl', 'bayes_sd_lnl', 'bayes_acceptance', 'bayes_seconds', 'bayes_note',
             'bayes_chains', 'bayes_parallel', 'bayes_psrf_tl', 'bayes_swap_rate', 'bayes_stop_reason',
             'bayes_history', 'bayes_ess_min', 'bayes_worst_ess', 'bayes_psrf_max', 'bayes_worst_psrf',
             'bayes_converged', 'bayes_params_ok', 'bayes_param_table', 'bayes_split_table', 'bayes_topologies', 'bayes_trace',
             'bayes_ess_good', 'bayes_brlen_prior', 'bayes_prior_only', 'bayes_lambda', 'bayes_prior_check')
MP_KEYS = ('mp_replicates', 'mp_best_hits', 'mp_n_trees', 'mp_length', 'mp_consensus',
           'mp_majority_cutoff', 'mp_pool_capped', 'mp_plateau_incomplete')


class InputError(ValueError):
    """Entrada inválida, com mensagem para o usuário."""


def _number(value, default, kind=int):
    try:
        return kind(value or default)
    except (TypeError, ValueError):
        return default


@app.route('/api/test')
def test_connection():
    return jsonify({
        'status': 'connected',
        'message': 'MyTrees Backend Server is Active!',
        'engine': 'Python v3 (Flask)',
        'capabilities': ['none/hamming', 'p-distance', 'JC69', 'K2P', 'F84', 'TN93', 'LogDet', 'UPGMA', 'WPGMA', 'NJ',
                         'BIONJ', 'Fitch-Margoliash', 'Minimum Evolution', 'Maximum Parsimony',
                         'Maximum Likelihood (GTR family, Mk/Mkv, +G4, SH-aLRT)'],
    })


# ─── Construção da árvore ────────────────────────────────────────────────────

def _read_sequences(data):
    text = data.get('alignmentText', '')
    seqs = mytrees.parse_alignment_auto(text) if text.strip() else data.get('seqs', {})
    if not seqs:
        raise InputError('Nenhuma sequência biológica válida carregada.')
    seqs = {k.strip(): v.replace(' ', '').upper() for k, v in seqs.items() if k.strip()}
    lengths = [len(v) for v in seqs.values()]
    if len(set(lengths)) > 1:
        common = max(set(lengths), key=lengths.count)
        bad = [f'{k} ({len(v)})' for k, v in seqs.items() if len(v) != common][:6]
        raise InputError(f'As linhas não têm o mesmo número de caracteres (a maioria tem {common}). '
                         f'Confira: {", ".join(bad)}. Sequências de DNA precisam estar alinhadas.')
    if len(seqs) < 2:
        raise InputError('Você precisa fornecer pelo menos 2 sequências (táxons) para construir uma árvore filogenética.')
    if len(seqs) > MAX_TAXA:
        raise InputError(f'Você forneceu {len(seqs)} sequências. O MyTrees aceita um limite máximo de {MAX_TAXA} '
                         'sequências simultâneas para garantir o desempenho do cálculo e evitar que seu navegador '
                         'fique sem memória ao renderizar o gráfico. Por favor, divida suas espécies em subgrupos.')
    return seqs, text


def _parsimony_options(data):
    reps = data.get('parsimonyReps')
    return {
        'intensity': data.get('parsimonyIntensity', 'exhaustive'),
        'rearrange': data.get('parsimonyRearrange', 'tbr'),
        'n_reps': int(reps) if reps and str(reps).isdigit() else None,
        'consensus': 'majority' if data.get('consensus') == 'majority' else 'strict',
        'majority_cutoff': _number(data.get('majorityCutoff'), 50),
    }


def _bayes_options(data):
    """Opções da Bayesiana vindas do formulário."""
    stop = data.get('bayesStopAsdsf', 0.01)
    try:
        stop = float(stop)
    except (TypeError, ValueError):
        stop = 0.01
    return {
        'gamma': str(data.get('gamma', '')).lower() in ('1', 'true', 'on', 'yes'),
        'generations': max(1000, min(_number(data.get('bayesGenerations'), 1000000), 50000000)),
        'nchains': max(1, min(_number(data.get('bayesChains'), 1), 8)),
        'nruns': max(2, min(_number(data.get('bayesRuns'), mytrees.default_bayes_runs()), 8)),
        'stop_asdsf': stop if stop > 0 else None,
        'brlen_prior': 'exp' if data.get('bayesBrlenPrior') == 'exp' else 'gammadir',
        'prior_only': str(data.get('bayesPriorOnly', '')).lower() in ('1', 'true', 'on', 'yes'),
    }


def _tree_from_alignment(data, control=None):
    method, model = data.get('method', 'NJ'), data.get('model', 'JC69')
    bootstrap = _number(data.get('bootstrap'), 0)
    outgroup = data.get('outgroup') or None
    seqs, text = _read_sequences(data)
    taxa, matrix, matrix_stats = mytrees.compute_distance_matrix(seqs, model)
    popts = _parsimony_options(data)
    mp_result = bremer = None
    rooted = False

    if method == 'BAYES':
        # MCMC; o suporte é a probabilidade posterior, sem bootstrap. Como
        # trabalho em segundo plano (control) não há limite de tempo: para ao
        # convergir, ao atingir o máximo de gerações ou quando o usuário pede.
        control = control or {}
        tree = mytrees.bayesian_tree(seqs, model, outgroup=outgroup, **_bayes_options(data),
                                     progress=control.get('progress'), stop_event=control.get('stop'),
                                     max_seconds=None if control else 600.0)
        rooted = True
    elif method == 'ML':
        # o nº de "réplicas de bootstrap" vira o nº de réplicas RELL do SH-aLRT
        gamma = str(data.get('gamma', '')).lower() in ('1', 'true', 'on', 'yes')
        tree = mytrees.maximum_likelihood_tree(seqs, model, gamma=gamma, sh_alrt_reps=bootstrap, outgroup=outgroup)
        rooted = True
    elif method == 'MP':
        tree, mp_result = mytrees.maximum_parsimony_tree(seqs, **popts)
        bremer_time = max(0.0, min(_number(data.get('bremerTime'), 0.0, float), 600.0))
        if mp_result is not None and bremer_time > 0:
            bremer = mytrees.parsimony_bremer(mp_result, time_limit=bremer_time, tbr=popts['rearrange'] == 'tbr')
        if bootstrap > 0:
            tree = mytrees.bootstrap_support(seqs, bootstrap, method, model, outgroup=outgroup,
                                             parsimony_options=popts, base_tree=tree)
            rooted = True
    elif bootstrap > 0 and method in DISTANCE_METHODS:
        tree = mytrees.bootstrap_support(seqs, bootstrap, method, model, outgroup=outgroup)
        rooted = True
    else:
        tree = mytrees.build_distance_tree(taxa, matrix, method)

    if outgroup and not rooted:
        mp_info = {k: tree.metadata[k] for k in MP_KEYS if tree.metadata.get(k) is not None}
        tree = mytrees.reroot(tree, outgroup)
        tree.metadata.update(mp_info)
    mytrees.order_children(tree, list(seqs))

    mp_newicks = []
    if mp_result is not None:
        # valores por bipartição: valem em qualquer enraizamento
        if len(mp_result.trees) > 1:
            mytrees.attach_split_values(tree, mp_result.taxa, mp_result.freq, 'mpt_freq')
        if bremer is not None:
            mytrees.attach_split_values(tree, mp_result.taxa, bremer['values'], 'bremer', default=0)
            tree.metadata['bremer_complete'] = bremer['complete']
            tree.metadata['bremer_seconds'] = bremer['seconds']
        mp_newicks = mytrees.mp_tree_newicks(mp_result, outgroup, list(seqs))

    labels = data.get('characters')
    if not isinstance(labels, list) or not labels:
        labels = mytrees.parse_character_labels(text) if text else []
    labels = [c if isinstance(c, dict) else {} for c in labels]
    try:
        char_map = mytrees.map_characters(seqs, tree, labels, outgroup=outgroup)
    except Exception:
        traceback.print_exc()
        char_map = None

    # MP: o comprimento é o das árvores mais parcimoniosas (o consenso estrito
    # pode ter politomias "duras", mais longas)
    length = tree.metadata.get('mp_length') if method == 'MP' else None
    tree.metadata['parsimony_score'] = float(length) if length is not None else mytrees.fitch_parsimony_score(tree, seqs)
    tree.metadata.update(mytrees.parsimony_indices(seqs, tree, tree.metadata['parsimony_score']))

    stats = mytrees.tree_stats(tree)
    stats.update({k: tree.metadata[k] for k in STAT_KEYS if tree.metadata.get(k) is not None})
    stats.update(matrix_stats)
    stats['base_frequencies'] = mytrees.get_base_frequencies(list(seqs.values()))
    extra = {
        'mp_trees': mp_newicks,
        'char_matrix': {'taxa': list(seqs),
                        'rows': [[mytrees.cell_notation(c) for c in seqs[t]] for t in seqs]},
    }
    if char_map is not None:
        stats['characters_mapped'] = char_map['mapped']
        stats['character_states_stored'] = char_map['states_stored']
        extra['characters'] = char_map['characters']
    return tree, taxa, matrix, stats, method, extra


def _tree_from_distances(data):
    taxa, matrix = data.get('taxa', []), data.get('matrix', [])
    if data.get('matrixText', '').strip():
        taxa, matrix = mytrees.parse_phylip_matrix(data['matrixText'])
    if len(taxa) < 2:
        raise InputError('Matriz inválida. Forneça uma matriz de distâncias (CSV ou PHYLIP) com pelo menos 2 táxons.')
    if len(taxa) > MAX_TAXA:
        raise InputError(f'Sua matriz contém {len(taxa)} táxons. O limite máximo da aplicação é de {MAX_TAXA} '
                         'para evitar travamentos de memória no seu navegador.')
    method = data.get('method', 'NJ')
    if method in ('MP', 'ML', 'BAYES'):        # precisam de caracteres
        method = 'NJ'
    tree = mytrees.build_distance_tree(taxa, matrix, method)
    if data.get('outgroup'):
        tree = mytrees.reroot(tree, data['outgroup'])
    stats = mytrees.tree_stats(tree)
    stats.update(mytrees.analyze_matrix_stats(taxa, matrix))
    return tree, taxa, matrix, stats, method, {}


def _build_response(data, control=None):
    """(corpo da resposta, status HTTP) de uma construção de árvore."""
    if data.get('inputType', 'alignment') == 'alignment':
        def builder(d):
            return _tree_from_alignment(d, control)
    elif data.get('inputType') == 'matrix':
        builder = _tree_from_distances
    else:
        return {'error': 'Tipo de entrada não reconhecido.'}, 400
    try:
        tree, taxa, matrix, stats, method, extra = builder(data)
    except (InputError, mytrees.MatrixParseError, mytrees.OutgroupError) as e:
        return {'error': str(e)}, 400
    except Exception:
        traceback.print_exc()
        return {'error': 'Falha no cálculo filogenético. Verifique os dados de entrada.'}, 500
    if 'bootstrap_reps' in tree.metadata:
        stats['bootstrap_reps'] = tree.metadata['bootstrap_reps']
    return {
        **extra,
        'tree': tree.to_dict(),
        'newick': tree.to_newick() + ';',
        'taxa': taxa,
        'matrix': matrix,
        'stats': stats,
        'method': method,
        'model': data.get('model', 'JC69'),
    }, 200


@app.route('/api/build_tree', methods=['POST'])
@login_required
def build_tree():
    body, status = _build_response(request.json or {})
    return jsonify(body), status


# ─── Bayesiana em segundo plano ──────────────────────────────────────────────
# A MCMC pode levar de segundos a horas: roda numa thread (que distribui as
# corridas em processos), e a página acompanha o progresso e pode pará-la.

BAYES_JOBS = {}
BAYES_LOCK = threading.Lock()
BAYES_IDLE_STOP = 300          # s sem consulta da página: a análise é parada
BAYES_KEEP = 3600              # s que um resultado fica guardado


def _bayes_job(job_id):
    with BAYES_LOCK:
        job = BAYES_JOBS.get(job_id)
    if job is None or job['user'] != current_user.get_id():
        return None
    return job


def _run_bayes_job(job, data):
    def progress(p):
        job['progress'] = p
        if time.time() - job['last_poll'] > BAYES_IDLE_STOP:
            job['stop'].set()                   # página fechada: não gasta a máquina à toa

    body, status = _build_response(data, {'progress': progress, 'stop': job['stop']})
    job['finished'] = time.time()
    if status == 200:
        job['result'], job['status'] = body, 'done'
    else:
        job['error'], job['status'] = body.get('error', 'Falha na análise.'), 'error'


@app.route('/api/bayes/start', methods=['POST'])
@login_required
def bayes_start():
    data = dict(request.json or {})
    data['method'], data['inputType'] = 'BAYES', 'alignment'
    try:
        seqs, _ = _read_sequences(data)
    except (InputError, mytrees.MatrixParseError) as e:
        return jsonify({'error': str(e)}), 400
    og = mytrees.check_outgroups(list(seqs), data.get('outgroup', '') or '')
    if og and og.get('missing'):
        names = ', '.join(m['name'] for m in og['missing'])
        return jsonify({'error': f'Outgroup não encontrado na matriz: {names}.'}), 400
    user = current_user.get_id()
    now = time.time()
    with BAYES_LOCK:
        for jid, j in list(BAYES_JOBS.items()):
            if j['user'] == user and j['status'] == 'running':
                j['stop'].set()                 # uma análise por usuário
            if j.get('finished') and now - j['finished'] > BAYES_KEEP:
                del BAYES_JOBS[jid]
        job_id = uuid.uuid4().hex
        job = BAYES_JOBS[job_id] = {
            'user': user, 'status': 'running', 'progress': None, 'result': None, 'error': None,
            'stop': threading.Event(), 'last_poll': now, 'started': now, 'finished': None,
        }
    threading.Thread(target=_run_bayes_job, args=(job, data), daemon=True).start()
    return jsonify({'job': job_id})


@app.route('/api/bayes/status/<job_id>')
@login_required
def bayes_status(job_id):
    job = _bayes_job(job_id)
    if job is None:
        return jsonify({'error': 'Análise não encontrada (o servidor pode ter sido reiniciado).'}), 404
    job['last_poll'] = time.time()
    out = {'status': job['status'], 'progress': job['progress'], 'stopping': job['stop'].is_set()}
    if job['status'] == 'done':
        out['result'] = job['result']
    elif job['status'] == 'error':
        out['error'] = job['error']
    return jsonify(out)


@app.route('/api/bayes/stop/<job_id>', methods=['POST'])
@login_required
def bayes_stop(job_id):
    job = _bayes_job(job_id)
    if job is None:
        return jsonify({'error': 'Análise não encontrada.'}), 404
    job['stop'].set()
    return jsonify({'ok': True})


@app.route('/api/inspect_matrix', methods=['POST'])
@login_required
def inspect_matrix():
    """Táxons e nomes de caracteres da matriz, lidos com o mesmo leitor da
    análise, e a conferência dos outgroups digitados. Não calcula árvore."""
    data = request.json or {}
    text = data.get('text', '') or ''
    out = {'taxa': [], 'nchar': 0, 'outgroup': None}
    if not text.strip() or text.strip().startswith('('):
        return jsonify(out)
    try:
        seqs = mytrees.parse_alignment_auto(text)
        if seqs:
            out.update(taxa=list(seqs), nchar=max(len(v) for v in seqs.values()),
                       characters=mytrees.parse_character_labels(text))
        else:
            out['taxa'] = mytrees.parse_phylip_matrix(text)[0]
    except mytrees.MatrixParseError as e:
        out['error'] = str(e)
        return jsonify(out)
    except Exception:
        traceback.print_exc()
        out['error'] = 'Não foi possível ler os dados.'
        return jsonify(out)
    out['outgroup'] = mytrees.check_outgroups(out['taxa'], data.get('outgroup', '') or '')
    return jsonify(out)


@app.route('/api/parse_characters', methods=['POST'])
@login_required
def parse_characters():
    """Lista de caracteres colada (texto livre, NEXUS ou xread) → [{name, states}]."""
    data = request.json or {}
    try:
        return jsonify({'characters': mytrees.parse_character_labels(data.get('text', '') or '', allow_plain=True)})
    except Exception:
        traceback.print_exc()
        return jsonify({'error': 'Não foi possível ler a lista de caracteres.'}), 400


# ─── Interpretação por IA ────────────────────────────────────────────────────

def _character_context(chars, clades, limit_chars=400, limit_clades=80):
    """Lista de caracteres e sinapomorfias de cada clado, para a IA citar os
    caracteres reais da matriz."""
    if not chars and not clades:
        return ''

    def state(c, sym):
        label = ((c or {}).get('state_labels') or {}).get(sym)
        return f'{sym} ({label})' if label else sym

    lines = []
    by_index = {}
    if chars:
        lines.append('LISTA DE CARACTERES (nº. nome: estados; passos na árvore, CI):')
        for c in chars[:limit_chars]:
            if not isinstance(c, dict):
                continue
            i = c.get('index', 0)
            by_index[i] = c
            labels = c.get('state_labels') or {}
            states = ', '.join(f'{k} = {v}' for k, v in labels.items()) or ', '.join(c.get('states') or [])
            notes = []
            if c.get('steps') is not None:
                notes.append(f"{c['steps']} passos")
            if c.get('ci') is not None:
                notes.append(f"CI {c['ci']}")
            if not c.get('informative'):
                notes.append('não informativo')
            lines.append(f"{i + 1}. {c.get('name') or 'sem nome'}: {states}" + (f" [{'; '.join(notes)}]" if notes else ''))
        if len(chars) > limit_chars:
            lines.append(f'... (+{len(chars) - limit_chars} caracteres)')
    if clades:
        lines += ['', 'SINAPOMORFIAS POR CLADO (mudanças não ambíguas no ramo que leva ao clado; '
                      '"homoplástico" = o caractere muda mais de uma vez na árvore):']
        for cl in clades[:limit_clades]:
            if not isinstance(cl, dict):
                continue
            members = cl.get('members') or []
            head = f"Clado ({len(members)} táxons): {', '.join(members[:12])}" + (' ...' if len(members) > 12 else '')
            support = []
            if cl.get('bremer') is not None:
                support.append(f"Bremer {cl['bremer']}")
            if cl.get('support') is not None:
                support.append(f"suporte {cl['support']}")
            if cl.get('freq') is not None:
                support.append(f"presente em {cl['freq']}% das árvores mais parcimoniosas")
            lines.append(head + (f" [{'; '.join(support)}]" if support else ''))
            changes = cl.get('changes') or []
            if not changes:
                lines.append('  - nenhuma mudança não ambígua')
            for ch in changes[:25]:
                j = ch.get('c', 0)
                c = by_index.get(ch.get('c'))
                name = (c.get('name') if c else '') or f'caractere {j + 1}'
                lines.append(f"  - {j + 1}. {name}: {state(c, ch.get('f', '?'))} → {state(c, ch.get('t', '?'))}"
                             + (' (homoplástico)' if ch.get('h') else ''))
    return '\n'.join(lines)


SYSTEM_PROMPT = """Você é um pesquisador sênior em Sistemática Filogenética e Evolução Molecular redigindo a seção "Discussão" de um artigo científico.

Seu objetivo é descrever a topologia da árvore filogenética fornecida e formular hipóteses biológicas profundas que expliquem essas relações.

DADOS DA TOPOLOGIA (JSON RÍGIDO):
{facts}

Método de reconstrução: {method}

Estatísticas do Cálculo:
{stats}
{characters}
REGRAS DE GERAÇÃO:
1. FIDELIDADE TOPOLÓGICA: A estrutura do JSON é lei. Nunca invente ou altere as relações de clados e grupos-irmãos descritas nos dados. Leia a hierarquia pela "estrutura_aninhada" e pelo campo "grupo_irmao" de cada clado (numa árvore sem raiz, pelas "biparticoes"); a ordem dos nomes dentro das listas é alfabética e NÃO representa ordem de ramificação.
2. PÚBLICO ESPECIALIZADO: Escreva para outros cientistas. É ESTRITAMENTE PROIBIDO explicar conceitos básicos (nunca explique o que é um clado, um grupo-irmão, um ancestral comum ou uma árvore não-enraizada). Assuma que o leitor domina a cladística.
3. JARGÃO ACADÊMICO: Utilize terminologia técnica adequada (ex: cladogênese, sinapomorfias putativas, pressão seletiva, linhagem divergente, radiação adaptativa, especiação simpátrica/alopátrica, homoplasia, host-switching).
4. TEORIZAÇÃO EVOLUTIVA: Para os clados e grupos-irmãos do JSON, proponha hipóteses evolutivas e discuta O PORQUÊ da proximidade. Use apenas fatos biológicos amplamente estabelecidos sobre os táxons; NÃO cite mutações, resíduos, genes, datas ou valores específicos a menos que tenha alta certeza de que são corretos. Apresente explicações causais como hipóteses, não como fatos. NUNCA invente caracteres morfológicos, comportamentos, hábitats ou distribuições para um táxon: se não tiver conhecimento confiável sobre ele (por exemplo, espécies novas "sp. n." ou pouco estudadas), diga que a hipótese depende dos caracteres da matriz e não atribua traços específicos.
4b. ENRAIZAMENTO E OUTGROUP: Siga o campo "enraizamento" do JSON. Se a árvore estiver enraizada pelo outgroup, NÃO a chame de não-enraizada; a raiz fica entre o outgroup e o restante. Se o JSON disser que a árvore está SEM RAIZ, descreva só os agrupamentos (quais táxons se separam dos demais), sem raiz, linhagem basal, ordem de divergência, monofilia ou polarização de caracteres. Táxons de outgroup servem para polarizar os caracteres: a posição relativa entre eles depende da amostragem e NÃO deve gerar propostas taxonômicas (nunca proponha elevar, rebaixar ou reclassificar gêneros ou famílias com base nessa árvore). Politomias listadas no JSON são relações não resolvidas pelos dados: não descreva ordem de divergência dentro delas.
5. TOM E ESTRUTURA: Seja direto, objetivo e analítico. Evite frases repetitivas como "Esses dois formam um grupo irmão". Vá direto para as implicações filogenéticas.
6. PROIBIÇÃO DE CITAÇÕES EXTERNAS: É estritamente proibido citar, referenciar ou inventar artigos científicos, estudos ou literatura externa. Limite sua discussão de forma absoluta às implicações biológicas da topologia fornecida no JSON.
7. ESTÉTICA VISUAL: A formatação da sua resposta deve ser linda, moderna e altamente engajadora! Utilize muitos EMOJIS biológicos ou científicos (ex: 🧬, 🌿, 🦠, 🦇, 📊, 🔍) ao lado dos subtítulos e tópicos. Quebre o texto longo com subtítulos em Markdown (## e ###). Use MUITO **negrito** nas palavras-chave, nomes de clados e táxons. Estruture a leitura usando listas (bullet points).
8. PONTUAÇÃO: Nunca use travessão (— ou –). Use vírgula, dois-pontos, parênteses ou divida em duas frases.
9. CARACTERES: Se houver a seção "CARACTERES DA MATRIZ E SINAPOMORFIAS", descreva os clados principais citando as sinapomorfias listadas (número e nome do caractere e a mudança de estado), diferencie sinapomorfias exclusivas de homoplásticas e comente o suporte (Bremer, bootstrap, frequência no consenso) quando disponível. Use SOMENTE os caracteres e estados listados; nunca invente caracteres. Se um clado não tiver mudanças não ambíguas, diga que ele não é sustentado por sinapomorfias não ambíguas.
"""

DEFAULT_QUESTION = ('Faça uma descrição detalhada e aprofundada da topologia da árvore: aponte os clados principais, '
                    'cite as espécies mais divergentes, analise os grupos-irmãos diretos e interprete as estatísticas. '
                    'Use todo o seu conhecimento.')


# ─── Provedores de IA ────────────────────────────────────────────────────────
# Gemma (Google AI Studio, API Gemini) e GPT-OSS (Groq). Nenhum roda na máquina:
# o texto vai à API e volta pronto.
GEMMA_MODELS = [m for m in (os.environ.get('GEMMA_MODEL'), 'gemma-4-31b-it', 'gemma-4-26b-a4b-it') if m]
GEMINI_URL = 'https://generativelanguage.googleapis.com/v1beta/models/{model}:generateContent'
_GEMMA_BUSY = {}   # modelo -> instante até o qual é evitado (sobrecarga recente)
_PLACEHOLDER_KEYS = ('sua_chave_de_api_aqui', 'your_groq_api_key_here', 'your_gemini_api_key_here', 'sua_chave_gemini_aqui')


def _env_key(name):
    k = (os.environ.get(name) or '').strip()
    return '' if not k or k in _PLACEHOLDER_KEYS else k


def _ai_providers():
    out = []
    if _env_key('GEMINI_API_KEY'):
        out.append({'id': 'gemma', 'label': 'Gemma 4 (Google AI Studio)'})
    if _env_key('GROQ_API_KEY'):
        out.append({'id': 'groq', 'label': 'GPT-OSS 120B (Groq)'})
    return out


class _AIError(Exception):
    def __init__(self, msg, status=500):
        super().__init__(msg)
        self.status = status


def _ask_gemma(prompt, question):
    """Uma pergunta ao Gemma pela API do Google AI Studio (só biblioteca padrão).
    Se o modelo maior estiver sobrecarregado (503/429), tenta o seguinte."""
    import json as _json
    import urllib.error
    import urllib.request
    role = 'model' if question.get('role') == 'assistant' else 'user'
    body = _json.dumps({
        'systemInstruction': {'parts': [{'text': prompt}]},
        'contents': [{'role': role, 'parts': [{'text': question.get('content') or DEFAULT_QUESTION}]}],
        'generationConfig': {'temperature': 0.4, 'topP': 0.85, 'maxOutputTokens': 16000},
    }).encode('utf-8')
    last = None
    # modelo sobrecarregado (503/429) fica de lado por 2 min; uma segunda volta após pausa curta
    now = time.time()
    order = [m for m in GEMMA_MODELS if _GEMMA_BUSY.get(m, 0) <= now] or list(GEMMA_MODELS)
    attempts = order + [m for m in GEMMA_MODELS]
    for i, model in enumerate(attempts):
        if i == len(order):
            time.sleep(3)
        req = urllib.request.Request(GEMINI_URL.format(model=model), data=body, method='POST', headers={
            'Content-Type': 'application/json', 'x-goog-api-key': _env_key('GEMINI_API_KEY')})
        try:
            with urllib.request.urlopen(req, timeout=240) as r:
                data = _json.loads(r.read().decode('utf-8'))
        except urllib.error.HTTPError as e:
            try:
                detail = _json.loads(e.read().decode('utf-8')).get('error', {}).get('message', '')
            except Exception:
                detail = ''
            last = (e.code, detail)
            if e.code in (429, 500, 503, 504):
                _GEMMA_BUSY[model] = time.time() + 120
                print(f'Gemma: {model} respondeu {e.code}; tentando o próximo modelo.')
                continue
            if e.code in (401, 403):
                raise _AIError('Chave do Google AI Studio recusada (GEMINI_API_KEY no .env). ' + detail, 400)
            raise _AIError(f'Erro na requisição ao Gemma ({e.code}): {detail}')
        except (urllib.error.URLError, TimeoutError) as e:
            raise _AIError(f'Sem conexão com o Google AI Studio: {e}', 502)
        cands = data.get('candidates') or []
        if not cands:
            reason = (data.get('promptFeedback') or {}).get('blockReason')
            raise _AIError(f'O Gemma não respondeu{" (bloqueio: " + reason + ")" if reason else ""}. Tente novamente.', 502)
        c = cands[0]
        # partes "thought" são o raciocínio interno do modelo: ficam de fora
        text = ''.join(p.get('text', '') for p in (c.get('content') or {}).get('parts', []) if not p.get('thought'))
        if not text.strip():
            raise _AIError('O Gemma retornou uma resposta vazia. Tente novamente.', 502)
        _GEMMA_BUSY.pop(model, None)
        if c.get('finishReason') == 'MAX_TOKENS':
            print('Aviso: resposta do Gemma atingiu o limite de tokens e pode estar incompleta.')
        return text.strip(), model
    code, detail = last or (503, '')
    if code == 429:
        raise _AIError('Limite gratuito do Google AI Studio atingido. Aguarde alguns minutos e tente novamente.', 429)
    raise _AIError('Os modelos Gemma estão sobrecarregados no momento. Tente de novo em instantes '
                   'ou escolha o Groq.' + (f' ({detail})' if detail else ''), 503)


def _ask_groq(prompt, question):
    from groq import Groq
    try:
        completion = Groq(api_key=_env_key('GROQ_API_KEY')).chat.completions.create(
            messages=[{'role': 'system', 'content': prompt}, question],
            model='openai/gpt-oss-120b',
            temperature=0.4,
            top_p=0.85,
            reasoning_effort='medium',
            max_completion_tokens=16000,       # raciocínio + resposta longa sem corte
        )
    except Exception as e:
        traceback.print_exc()
        msg = str(e)
        if '429' in msg or 'rate_limit' in msg.lower():
            raise _AIError('Limite gratuito do Groq atingido. Aguarde alguns minutos e tente novamente.', 429)
        raise _AIError(f'Erro na requisição ao Groq: {msg}')
    choice = completion.choices[0]
    if not choice.message.content:
        raise _AIError('O Groq retornou uma resposta vazia. Tente novamente.', 502)
    if choice.finish_reason == 'length':
        print('Aviso: resposta do Groq atingiu o limite de tokens e pode estar incompleta.')
    return choice.message.content.strip(), 'openai/gpt-oss-120b'


@app.route('/api/ai_providers')
@login_required
def ai_providers():
    provs = _ai_providers()
    return jsonify({'providers': provs, 'default': provs[0]['id'] if provs else None})


@app.route('/api/ai_interpret', methods=['POST'])
@login_required
def ai_interpret():
    provs = [p['id'] for p in _ai_providers()]
    if not provs:
        return jsonify({'error': 'Nenhuma chave de IA configurada. Adicione no arquivo .env a GEMINI_API_KEY '
                                 '(gratuita em aistudio.google.com) ou a GROQ_API_KEY (console.groq.com).'}), 400
    data = request.json or {}
    provider = data.get('provider') if data.get('provider') in provs else provs[0]
    taxa = data.get('taxa') or []
    newick = data.get('newick', '')
    unrooted = bool(data.get('unrooted'))
    facts = mytrees.extract_tree_facts(newick, outgroup_name=None if unrooted else data.get('outgroup'),
                                       taxa=data.get('treeTaxa') or taxa or None,
                                       unrooted=unrooted) if newick else '{}'
    characters = _character_context(data.get('characters') or [], data.get('cladeCharacters') or [])
    prompt = SYSTEM_PROMPT.format(
        facts=facts, method=data.get('method') or 'não informado', stats=data.get('stats', {}),
        characters=(f'\nCARACTERES DA MATRIZ E SINAPOMORFIAS (calculados pelo MyTrees na árvore acima):\n'
                    f'{characters}\n' if characters else ''))
    # só a última mensagem: cada pergunta é respondida sem o histórico
    history = data.get('messages') or []
    question = history[-1] if history else {'role': 'user', 'content': DEFAULT_QUESTION}

    try:
        text, model = (_ask_gemma if provider == 'gemma' else _ask_groq)(prompt, question)
    except _AIError as e:
        return jsonify({'error': str(e)}), e.status
    except Exception as e:
        traceback.print_exc()
        return jsonify({'error': f'Erro na IA: {e}'}), 500
    return jsonify({'result': text, 'provider': provider, 'model': model})


# ─── Páginas ─────────────────────────────────────────────────────────────────

@app.route('/')
def serve_landing():
    return send_from_directory(FRONTEND_DIR, 'index.html')


@app.route('/app')
def serve_app():
    return send_from_directory(FRONTEND_DIR, 'app.html')


@app.route('/<path:path>')
def serve_static(path):
    if os.path.isfile(os.path.join(FRONTEND_DIR, path)):
        return send_from_directory(FRONTEND_DIR, path)
    return send_from_directory(FRONTEND_DIR, 'index.html')


if __name__ == '__main__':
    # as corridas da Bayesiana rodam em processos: necessário no executável
    import multiprocessing
    multiprocessing.freeze_support()
    port = int(os.environ.get('PORT', '5000'))
    url = f'http://localhost:{port}'
    print(f'Iniciando MyTrees em {url}')
    if FROZEN:
        threading.Timer(1.5, lambda: webbrowser.open(url)).start()
    app.run(host='0.0.0.0', port=port, debug=os.environ.get('FLASK_DEBUG', '0') == '1')
