const byId = (id) => document.getElementById(id);
const escapeHtml = (s) => String(s).replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
const valOf = (id, fallback) => { const e = byId(id); return e ? e.value : fallback; };
const checked = (id, fallback) => { const e = byId(id); return e ? e.checked : fallback; };
const setValue = (id, v) => { const e = byId(id); if (e && v !== undefined && v !== null) e.value = v; };

window.currentStats = null;
// caminho relativo: mesma origem, então o cookie de sessão vai junto
const API_URL = '/api';
let serverActive = false;

async function checkServerConnection() {
    try {
        const response = await fetch(`${API_URL}/test`, { method: 'GET', mode: 'cors' });
        serverActive = response.ok;
    } catch (e) {
        serverActive = false;
    }
    scheduleOutgroupCheck();
}

function toggleAccordion(button) {
    const section = button.parentElement;
    section.classList.toggle('active');
}

// texto de ajuda do modelo de distância
function updateModelHelper() {
    const model = byId('distance-model').value;
    const helper = byId('model-helper');
    if (!helper) return;
    const texts = {
        'none': '<b>Modo morfológico:</b> Conta o número absoluto de estados divergentes (Distância de Hamming). Adequado para matrizes de caracteres discretos (0, 1, 2, ?).',
        'JC69': 'Modelo com taxa de substituição única. Assume frequências iguais de bases (A=C=G=T=25%).',
        'K2P':  'Diferencia transições (A↔G, C↔T) de transversões. Modelo mais utilizado.',
        'F84':  'Modelo com frequências empíricas de bases e parâmetro de transição/transversão.',
        'TN93': 'Frequências empíricas e duas taxas de transição (A↔G e C↔T) diferentes. Generaliza K2P, F84 e HKY.',
        'LogDet': 'Distância paralinear não-paramétrica. Robusto contra variação composicional.',
        'p-distance': 'Proporção bruta de sítios diferentes. Sem correção para substituições múltiplas.'
    };
    const method = byId('reconstruct-method');
    let extra = '';
    if (method && (method.value === 'ML' || method.value === 'BAYES')) {
        const tag = method.value === 'ML' ? 'Na ML' : 'Na Bayesiana';
        const mlName = { none: 'JC69', 'p-distance': 'JC69', JC69: 'JC69', K2P: 'K2P', F84: 'F84', TN93: 'TN93', LogDet: 'GTR' }[model] || 'JC69';
        extra = ` <b>${tag}:</b> DNA usa o modelo ${mlName}${model === 'LogDet' ? ' (o mais geral, com 6 taxas)' : ''}; matrizes morfológicas usam Mk/Mkv automaticamente.`;
    }
    helper.innerHTML = (texts[model] || '') + extra;
}

// dados morfológicos: seleciona a distância de Hamming
function autoDetectMorphologicalModel() {
    const rawText = (byId('raw-input').value || '').trim();
    if (!rawText) return;
    const lines = rawText.split(/\r?\n/).filter(l => l.trim());
    const dataLines = lines.slice(0, 8);
    let morphoScore = 0;
    let molecularScore = 0;
    for (const line of dataLines) {
        if (line.startsWith('>')) { molecularScore += 2; continue; }
        const parts = line.trim().split(/\s+/);
        if (parts.length < 2) continue;
        const vals = parts.slice(1).join('');
        for (const ch of vals) {
            if ('0123456789'.includes(ch)) morphoScore++;
            else if ('?-'.includes(ch)) morphoScore += 0.5;
            else if ('ACGTacgt'.includes(ch)) molecularScore++;
        }
    }
    const modelSelect = byId('distance-model');
    if (morphoScore > molecularScore && morphoScore > 3) {
        modelSelect.value = 'none';
        updateModelHelper();
    }
}

// Tipo de entrada pelo conteúdo: alinhamento ou matriz de caracteres
// ('alignment'), matriz de distâncias ('matrix') ou Newick.
function detectInputType(text) {
    const t = (text || '').trim();
    if (!t) return 'alignment';
    if (t[0] === '>') return 'alignment';
    if (t[0] === '(') return 'newick';
    if (t.toUpperCase().startsWith('#NEXUS') || /\bMATRIX\b/i.test(t)) return 'alignment';
    if (/\bxread\b/i.test(t)) return 'alignment';

    const lines = t.split(/\r?\n/).filter(l => l.trim());
    const tok = s => s.replace(/[;,\t]+/g, ' ').trim().split(/\s+/);

    // cabeçalho PHYLIP: "ntax nchar" (alinhamento) ou só "ntax" (distâncias)
    const first = tok(lines[0]);
    const isPhylipHeader = (first.length === 2 && /^\d+$/.test(first[0]) && /^\d+$/.test(first[1]));
    const isCountLine = (first.length === 1 && /^\d+$/.test(first[0]));

    const dataStart = (isPhylipHeader || isCountLine) ? 1 : 0;
    const sampleLines = lines.slice(dataStart, dataStart + 5);

    // valores das primeiras linhas, sem o nome do táxon
    let hasDecimals = false;
    let hasMissing = false;       // ? or - in value columns
    let hasSmallIntegers = false;  // values are 0-9 (single digit, character states)
    let totalNumTokens = 0;

    for (const line of sampleLines) {
        const parts = tok(line);
        if (parts.length < 2) continue;
        const vals = parts.slice(1);
        for (const v of vals) {
            if (v === '?' || v === '-') {
                hasMissing = true;
                continue;
            }
            if (/^-?\d+\.\d+$/.test(v) || /^-?\d+[eE][+-]?\d+$/.test(v)) {
                hasDecimals = true;
                totalNumTokens++;
            } else if (/^\d$/.test(v)) {
                hasSmallIntegers = true;
                totalNumTokens++;
            } else if (/^\d+$/.test(v)) {
                totalNumTokens++;
            }
        }
    }

    if (isPhylipHeader) return 'alignment';

    // dados ausentes ou só dígitos isolados: matriz de caracteres
    if (hasMissing && !hasDecimals) return 'alignment';
    if (hasSmallIntegers && !hasDecimals && !hasMissing) {
        return 'alignment';
    }

    if (isCountLine) return 'matrix';

    const hasCommas = lines.slice(0, 3).some(l => l.includes(','));
    if (hasCommas && hasDecimals) return 'matrix';

    if (hasDecimals && totalNumTokens >= 2) return 'matrix';

    return 'alignment';
}


// arrastar e soltar arquivos
function setupDropZone(zoneId, fileInputId) {
    const dropZone = byId(zoneId);
    const fileInput = byId(fileInputId);
    if (!dropZone || !fileInput) return;
    
    dropZone.addEventListener('dragover', (e) => {
        e.preventDefault();
        dropZone.style.borderColor = 'var(--accent-cyan)';
        dropZone.style.background = 'rgba(34, 211, 238, 0.02)';
    });
    dropZone.addEventListener('dragleave', () => {
        dropZone.style.borderColor = 'var(--border-medium)';
        dropZone.style.background = 'transparent';
    });
    dropZone.addEventListener('drop', (e) => {
        e.preventDefault();
        dropZone.style.borderColor = 'var(--border-medium)';
        dropZone.style.background = 'transparent';
        if (e.dataTransfer.files.length > 0) handleUploadedFile(e.dataTransfer.files[0], fileInputId);
    });
    dropZone.addEventListener('click', () => fileInput.click());
    fileInput.addEventListener('change', (e) => {
        if (e.target.files.length > 0) handleUploadedFile(e.target.files[0], fileInputId);
    });
}

document.addEventListener('DOMContentLoaded', () => {
    setupDropZone('drop-zone', 'file-input');
    setupDropZone('matriz-drop', 'matriz-file');

    // opções e ajuda de cada método
    const methodSel = byId('reconstruct-method');
    if (methodSel) {
        const METHOD_HELP = {
            NJ: 'Saitou & Nei (1987). Ramos negativos viram zero e a diferença passa ao ramo irmão (como MEGA e PAUP*).',
            BIONJ: 'NJ que pondera as distâncias pela variância estimada. É a árvore inicial do PhyML, IQ-TREE e FastME.',
            UPGMA: 'Agrupamento pela média; supõe relógio molecular (árvore ultramétrica).',
            WPGMA: 'Como o UPGMA, mas cada grupo pesa igual na média.',
            FM: 'Mínimos quadrados ponderados (Fitch & Margoliash 1967, P = 2, como o fitch do PHYLIP), com ramos não negativos e busca NNI a partir do BIONJ.',
            ME: 'Evolução mínima balanceada (Desper & Gascuel 2002, como o FastME): busca NNI que minimiza o comprimento da árvore, a partir do BIONJ.',
            BAYES: 'MCMC de Metropolis-Hastings (como o MrBayes), com várias corridas independentes em paralelo: consenso de maioria e probabilidade posterior de cada clado. Roda em segundo plano até convergir (ASDSF), com progresso e botão de parar.',
            MP: 'Fitch/Hartigan com códigos ambíguos e polimorfismos tratados como conjuntos de estados (como PAUP*).',
            ML: 'Poda de Felsenstein, ramos por Newton-Raphson, parâmetros do modelo estimados e busca NNI a partir do BIONJ (como o PhyML). Mostra lnL, AIC e BIC.'
        };
        const updateParsimonyUI = () => {
            const m = methodSel.value;
            const groupPars = byId('group-parsimony-options');
            if (groupPars) groupPars.style.display = m === 'MP' ? 'block' : 'none';
            const groupMl = byId('group-ml-options');
            if (groupMl) groupMl.style.display = (m === 'ML' || m === 'BAYES') ? 'block' : 'none';
            const groupBayes = byId('group-bayes-options');
            if (groupBayes) groupBayes.style.display = m === 'BAYES' ? 'block' : 'none';
            // na Bayesiana o suporte é a probabilidade posterior: sem bootstrap
            const groupBoot = byId('group-bootstrap');
            if (groupBoot) groupBoot.style.display = m === 'BAYES' ? 'none' : '';
            const mh = byId('method-helper');
            if (mh) mh.textContent = METHOD_HELP[m] || '';
            const bh = byId('bootstrap-helper');
            if (bh) bh.textContent = m === 'ML'
                ? 'Na ML o suporte é o SH-aLRT (Guindon et al. 2010), o mesmo teste rápido do IQ-TREE e do PhyML: o nº escolhido é o de réplicas RELL. Valores ≥ 80% indicam ramo confiável. Requer servidor.'
                : 'Suporte dos ramos: cada réplica é analisada com o mesmo método da árvore. Requer servidor. Na parcimônia, 100 réplicas levam cerca de 2 min com 42 táxons.';
            updateModelHelper();
        };
        methodSel.addEventListener('change', updateParsimonyUI);
        updateParsimonyUI();
    }
});

function handleUploadedFile(file, inputId) {
    const reader = new FileReader();
    reader.onload = function(evt) {
        if (inputId === 'matriz-file') {
            byId('matriz-input').value = evt.target.result;
        } else {
            byId('raw-input').value = evt.target.result;
            autoDetectMorphologicalModel();
            scheduleOutgroupCheck();
        }
    };
    reader.readAsText(file);
}

// ─── Redesenho agrupado ───────────────────────────────────────────────
// Sliders e seletores de cor disparam dezenas de eventos por segundo;
// agrupar em um único redesenho por quadro evita que a tela trave.
let _renderQueued = false;
function scheduleRender() {
    if (_renderQueued) return;
    _renderQueued = true;
    requestAnimationFrame(() => {
        _renderQueued = false;
        const svg = byId('tree-svg');
        if (svg && window.MyTreesViz.tree) window.MyTreesViz.render(svg);
    });
}


// Mensagem curta no painel de ações (substitui os alert())
let _hintTimer = null;
function showTreeHint(msg) {
    const h = byId('tree-action-hint');
    if (!h) return;
    h.textContent = msg;
    h.classList.add('show');
    clearTimeout(_hintTimer);
    _hintTimer = setTimeout(() => h.classList.remove('show'), 3500);
}
function requireSelection() {
    const node = window.MyTreesViz.selectedNode;
    if (!node) {
        showTreeHint('Clique em um ramo da árvore para selecioná-lo primeiro.');
        if (!document.querySelector('.properties-panel.open')) toggleCustomPanel();
    }
    return node;
}

// Eixos X/Y (esticar a árvore)
function updateScales() {
    pushUndoCoalesced('scale');
    const V = window.MyTreesViz;
    V.widthScale = parseFloat(valOf('scale-x', 1)) || 1;
    V.heightScale = parseFloat(valOf('scale-y', 1)) || 1;
    scheduleRender();
}

function updateLabelConfig() {
    pushUndoCoalesced('labels');
    const V = window.MyTreesViz;
    const c = V.labelsConfig;
    c.showTaxa = checked('toggle-taxa', c.showTaxa);
    c.taxaFont = valOf('taxa-font', c.taxaFont);
    c.taxaColor = valOf('taxa-color', c.taxaColor);
    c.taxaSize = parseFloat(valOf('taxa-size', c.taxaSize)) || c.taxaSize;

    c.showBootstrap = checked('toggle-bootstrap', c.showBootstrap);
    c.bootstrapSize = parseFloat(valOf('bootstrap-size', c.bootstrapSize)) || c.bootstrapSize;
    c.bootstrapColor = valOf('bootstrap-color', c.bootstrapColor);
    c.bootstrapFont = c.taxaFont;

    c.showBranchLength = checked('toggle-branch-len', c.showBranchLength);
    c.branchLengthSize = parseFloat(valOf('branch-len-size', c.branchLengthSize)) || c.branchLengthSize;
    c.branchLengthColor = valOf('branch-len-color', c.branchLengthColor);

    c.showBremer = checked('toggle-bremer', c.showBremer);
    c.bremerSize = parseFloat(valOf('bremer-size', c.bremerSize)) || c.bremerSize;
    c.bremerColor = valOf('bremer-color', c.bremerColor);

    V.alignTipLabels = checked('toggle-align-tips', V.alignTipLabels);
    V.showGuideLines = checked('toggle-guide-lines', V.showGuideLines);
    V.italicTaxa = checked('toggle-italic-taxa', V.italicTaxa);
    V.cleanTaxaNames = checked('toggle-clean-taxa', V.cleanTaxaNames);
    V.showNodeDots = checked('toggle-node-dots', V.showNodeDots);
    scheduleRender();
}

// Cor/espessura de todos os ramos e comprimento do tronco da raiz
function updateGlobalBranchStyle() {
    pushUndoCoalesced('branches');
    const V = window.MyTreesViz;
    V.defaultBranchColor = valOf('all-branch-color', V.defaultBranchColor);
    V.defaultBranchWidth = parseFloat(valOf('all-branch-width', V.defaultBranchWidth)) || V.defaultBranchWidth;
    const stem = parseFloat(valOf('root-stem', V.rootStemLength));
    V.rootStemLength = isFinite(stem) ? Math.max(0, stem) : V.rootStemLength;
    scheduleRender();
}

// ─── Painel "Valores na árvore" ──────────────────────────────────────────
// Escolhe quais valores aparecem nos ramos. Base: bootstrap ≥ 70% (Hillis &
// Bull 1993), PP ≥ 0,95, SH-aLRT ≥ 80% (Guindon et al. 2010), Bremer abaixo do
// ramo na parcimônia (Bremer 1994); vários suportes no mesmo ramo unidos por "/".
function supportKindOf(st) {
    if (!st) return null;
    if (st.support_type === 'Probabilidade posterior') return 'pp';
    if (st.support_type === 'SH-aLRT') return 'sh';
    if (st.bootstrap_reps) return 'bs';
    return null;
}

const TV_SUPPORT_LABEL = {
    bs: ['Bootstrap (%)', 'Felsenstein 1985. Clado bem sustentado com ≥ 70% (Hillis & Bull 1993).'],
    sh: ['SH-aLRT (%)', 'Guindon et al. 2010. Clado bem sustentado com ≥ 80%.'],
    pp: ['Probabilidade posterior', 'Inferência bayesiana. Clado bem sustentado com PP ≥ 0,95.'],
    other: ['Suporte do nó', 'Valores lidos do Newick (rótulos dos nós internos).']
};

function tvAvailability() {
    const V = window.MyTreesViz, has = { support: false, mpt: false, bremer: false, syn: false, length: false };
    if (!V.tree) return has;
    (function walk(n) {
        const m = n.metadata || {};
        if (n.children.length) {
            if (m.support != null || m.bootstrap != null || (n.name && isFinite(Number(n.name)))) has.support = true;
            if (m.mpt_freq != null) has.mpt = true;
            if (m.bremer != null) has.bremer = true;
        }
        if (m.synapomorphies) has.syn = true;
        if (n.parent && n.branchLength != null && n.branchLength !== 0) has.length = true;
        n.children.forEach(walk);
    })(V.tree);
    return has;
}

function tvRows() {
    const V = window.MyTreesViz, c = V.labelsConfig, has = tvAvailability();
    const sk = TV_SUPPORT_LABEL[V.supportKind || 'other'];
    const mf = c.showMptFreq;
    return [
        { key: 'support', title: sk[0], desc: sk[1], has: has.support, on: c.showBootstrap,
          miss: 'Não calculado: escolha réplicas de Bootstrap (ou SH-aLRT na máxima verossimilhança) ou use a inferência bayesiana.' },
        { key: 'bremer', title: 'Suporte de Bremer (decay)', desc: 'Bremer 1988, 1994: passos extras para perder o clado. Usual na parcimônia, abaixo do ramo.',
          has: has.bremer, on: c.showBremer !== false, miss: 'Só na parcimônia: em Opções, "Suporte de Bremer".' },
        { key: 'mpt', title: 'Frequência nas árvores mais parcimoniosas (%)',
          desc: 'Porcentagem das árvores igualmente curtas com o clado (consenso de maioria). Não é medida de suporte.',
          has: has.mpt, on: mf === 'auto' ? !has.support : !!mf, auto: mf === 'auto',
          miss: 'Só na parcimônia, quando há mais de uma árvore mais curta.' },
        { key: 'syn', title: 'Nº de sinapomorfias no ramo', desc: 'Total de mudanças no ramo, em número (alternativa às marcas).',
          has: has.syn, on: !!c.showSynCount, miss: 'Construa a árvore a partir de uma matriz de caracteres para contar as mudanças.' },
        { key: 'length', title: 'Comprimento do ramo', desc: 'Substituições por sítio (ou passos, na parcimônia). A barra de escala costuma bastar.',
          has: has.length, on: !!c.showBranchLength, miss: 'Árvore sem comprimentos de ramo.' }
    ];
}

function renderTreeValuesPanel() {
    const box = byId('tv-dyn');
    if (!box) return;
    const V = window.MyTreesViz, c = V.labelsConfig;
    const pos = Object.assign({ support: 'above', mpt: 'above', bremer: 'below', syn: 'below', length: 'below' }, c.valuePos || {});
    const esc = t => String(t).replace(/&/g, '&amp;').replace(/</g, '&lt;');
    const rowHtml = r => `
        <div class="tv-row${r.has ? '' : ' tv-off'}">
            <label class="tv-check"><input type="checkbox" data-tv="${r.key}" ${r.on && r.has ? 'checked' : ''} ${r.has ? '' : 'disabled'}>
                <span><b>${esc(r.title)}</b>${r.auto && r.has ? ' <em>(automático)</em>' : ''}<small>${esc(r.has ? r.desc : r.miss)}</small></span></label>
            <select data-tv-pos="${r.key}" ${r.has ? '' : 'disabled'} title="Posição no ramo">
                <option value="above" ${pos[r.key] === 'above' ? 'selected' : ''}>acima</option>
                <option value="below" ${pos[r.key] !== 'above' ? 'selected' : ''}>abaixo</option>
            </select>
        </div>`;
    const all = tvRows();
    const rows = all.filter(r => r.key !== 'syn').map(rowHtml).join('');
    const syn = byId('tv-syn');
    if (syn) syn.innerHTML = all.filter(r => r.key === 'syn').map(rowHtml).join('');
    const chars = byId('chars-tree-panel');
    if (chars) chars.classList.toggle('tv-dim', !(V.hasCharacterMapping && V.hasCharacterMapping()));
    updateCharTreeHelper();
    const pp = V.supportKind === 'pp';
    const cutOpts = (pp ? [[0, 'todas'], [50, '< 0,50'], [95, '< 0,95']] : [[0, 'todos'], [50, '< 50'], [70, '< 70']])
        .map(([v, t]) => `<option value="${v}" ${Number(c.supportMin || 0) === v ? 'selected' : ''}>${t}</option>`).join('');
    const strong = pp ? 'PP ≥ 0,95' : V.supportKind === 'sh' ? 'SH-aLRT ≥ 80' : 'bootstrap ≥ 70';
    box.innerHTML = `
        <div class="tv-head">Valores na árvore</div>
        ${rows}
        <div class="tv-opts">
            <label>Ocultar suporte <select data-tv-min>${cutOpts}</select></label>
            <label class="tv-check"><input type="checkbox" data-tv-bold ${c.boldStrong ? 'checked' : ''}> <span>Negrito no suporte forte (${strong})</span></label>
        </div>`;
}

function tvApply(fn) {
    const V = window.MyTreesViz;
    pushUndoCoalesced('tree-values');
    fn(V.labelsConfig, V);
    syncControlsFromViz();
    scheduleRender();
    renderTreeValuesPanel();
}

function toggleTreeValuesPanel(ev) {
    if (ev) ev.stopPropagation();
    const box = byId('tree-values-panel'), btn = byId('btn-tree-values');
    if (!box || !btn) return;
    if (!box.hidden) { box.hidden = true; return; }
    renderTreeValuesPanel();
    const r = btn.getBoundingClientRect();
    box.hidden = false;
    const w = box.offsetWidth;
    box.style.top = (r.bottom + 6) + 'px';
    box.style.left = Math.max(8, Math.min(r.left, window.innerWidth - w - 8)) + 'px';
}

document.addEventListener('DOMContentLoaded', () => {
    const box = byId('tree-values-panel');
    if (!box) return;
    document.body.appendChild(box);   // fora de ancestrais com backdrop-filter (position: fixed)
    box.addEventListener('click', e => e.stopPropagation());
    document.addEventListener('click', () => { box.hidden = true; });
    document.addEventListener('keydown', e => { if (e.key === 'Escape') box.hidden = true; });
    box.addEventListener('change', e => {
        const t = e.target;
        if (t.dataset.tv) {
            const on = t.checked;
            tvApply(c => {
                if (t.dataset.tv === 'support') c.showBootstrap = on;
                else if (t.dataset.tv === 'bremer') c.showBremer = on;
                else if (t.dataset.tv === 'mpt') c.showMptFreq = on;
                else if (t.dataset.tv === 'syn') c.showSynCount = on;
                else if (t.dataset.tv === 'length') c.showBranchLength = on;
            });
        } else if (t.dataset.tvPos) {
            tvApply(c => { c.valuePos = Object.assign({}, c.valuePos || {}, { [t.dataset.tvPos]: t.value }); });
        } else if (t.hasAttribute('data-tv-min')) {
            tvApply(c => { c.supportMin = Number(t.value) || 0; });
        } else if (t.hasAttribute('data-tv-bold')) {
            tvApply(c => { c.boldStrong = t.checked; });
        }
    });
});

function changeTreeLayout(layoutMode, btn) {
    const V = window.MyTreesViz;
    if (V.tree && V.layout !== layoutMode) pushUndo();
    if (V.tree && !V.rooted && isUnrootedView() && layoutMode !== 'radial') {
        showTreeHint('Sem outgroup, a raiz deste desenho é arbitrária. Para enraizar: "Ponto Médio", "Reenraizar" num ramo selecionado, ou informe o outgroup e construa de novo.');
    }
    V.layout = layoutMode;
    syncLayoutButtons();
    refreshNewickText();
    updateCharTreeHelper();
    scheduleRender();
}

// ─── Árvore sem raiz ──────────────────────────────────────────────────
const isUnrootedView = () => window.MyTreesViz.layout === 'radial';

// Reenraizar dá raiz à árvore: o desenho radial não mostraria a mudança
function leaveUnrootedView() {
    if (!isUnrootedView()) return '';
    window.MyTreesViz.layout = 'rectangular-phylogram';
    syncLayoutButtons();
    return ' Desenho trocado para retangular, que mostra a raiz.';
}

function treeNewick() {
    const tree = window.MyTreesViz.tree;
    if (!tree) return lastBuildData ? lastBuildData.newick : '';
    return isUnrootedView() ? window.MyTreesEngine.unrootedNewick(tree) : tree.toNewick() + ';';
}

function refreshNewickText() {
    const out = byId('output-newick-text');
    if (out && window.MyTreesViz.tree) out.value = treeNewick();
}

// Ações sobre o ramo/clado selecionado
function triggerRotate() {
    const node = requireSelection(); if (!node) return;
    if (node.children.length < 2) { showTreeHint('Selecione um ramo interno (com dois ou mais filhos) para inverter.'); return; }
    pushUndo();
    window.MyTreesViz.rotateNode(node);
    scheduleRender();
}

function triggerCollapse() {
    const node = requireSelection(); if (!node) return;
    if (node.children.length === 0) { showTreeHint('Um táxon isolado não pode ser colapsado. Selecione um clado.'); return; }
    pushUndo();
    window.MyTreesViz.toggleCollapseClade(node);
    scheduleRender();
    refreshSelectionPanel(window.MyTreesViz.selectedNode);
}

function triggerReroot() {
    const node = requireSelection(); if (!node) return;
    if (!node.parent) { showTreeHint('Esse já é o ramo da raiz.'); return; }
    pushUndo();
    if (window.MyTreesViz.rerootAtNode(node)) {
        const note = leaveUnrootedView();
        scheduleRender();
        refreshSelectionPanel(null);
        updatePostCalculatedStats();
        showTreeHint(rerootCharNote('Árvore reenraizada no ramo selecionado.' + note));
    }
}

function triggerMidpointRoot() {
    if (!window.MyTreesViz.tree) return;
    pushUndo();
    if (window.MyTreesViz.midpointRoot()) {
        const note = leaveUnrootedView();
        scheduleRender();
        refreshSelectionPanel(null);
        updatePostCalculatedStats();
        showTreeHint(rerootCharNote('Árvore enraizada pelo ponto médio.' + note));
    }
}

let _ladderIncreasing = true;
function triggerLadderize() {
    if (!window.MyTreesViz.tree) return;
    pushUndo();
    window.MyTreesViz.ladderize(_ladderIncreasing);
    showTreeHint(_ladderIncreasing ? 'Nós ordenados: clados menores em cima.' : 'Nós ordenados: clados maiores em cima.');
    _ladderIncreasing = !_ladderIncreasing;
    scheduleRender();
}

// Estilo do ramo selecionado (aplica na hora, um Desfazer por ajuste)
function selectedStyleFromInputs() {
    return {
        stroke: valOf('branch-color-input', '#111111'),
        strokeWidth: parseFloat(valOf('branch-width-input', 1.6)) || 1.6,
        strokeDasharray: valOf('branch-style-input', 'none')
    };
}
function updateSelectedBranchStyle() {
    const node = window.MyTreesViz.selectedNode;
    if (!node) { showTreeHint('Clique em um ramo da árvore para selecioná-lo primeiro.'); return; }
    pushUndoCoalesced('branch-' + node.id);
    window.MyTreesViz.updateNodeStyle(node.id, selectedStyleFromInputs());
}

function applyStyleToSelectedClade() {
    const node = requireSelection(); if (!node) return;
    pushUndo();
    window.MyTreesViz.applyStyleToClade(node, selectedStyleFromInputs());
}

function updateNodeMarkers() {
    pushUndoCoalesced('markers');
    const tm = window.MyTreesViz.tipMarkers;
    tm.show = checked('toggle-tips', tm.show);
    tm.shape = valOf('tip-shape', tm.shape);
    tm.color = valOf('tip-color', tm.color);
    tm.size = parseFloat(valOf('tip-size', tm.size)) || 3;
    scheduleRender();
}

function updateScaleBar() {
    pushUndoCoalesced('scalebar');
    window.MyTreesViz.showScaleBar = checked('toggle-scalebar', true);
    scheduleRender();
}

// ─── Painel de seleção (mostra o que está selecionado) ────────────────
function refreshSelectionPanel(node) {
    const V = window.MyTreesViz;
    const info = byId('selection-info');
    const rerootBtn = byId('btn-reroot-branch');
    const collapseBtn = byId('btn-collapse-clade');
    const rotateBtn = byId('btn-rotate-node');
    const setEnabled = (b, on) => { if (b) b.disabled = !on; };

    if (!node) {
        if (info) info.innerHTML = 'Nada selecionado. <span>Clique em um ramo, num nome ou num triângulo.</span>';
        [rerootBtn, collapseBtn, rotateBtn].forEach(b => setEnabled(b, false));
        if (collapseBtn) collapseBtn.textContent = 'Colapsar Clado';
        return;
    }
    const leaves = (function count(n) { return n.children.length ? n.children.reduce((s, c) => s + count(c), 0) : 1; })(node);
    if (info) {
        if (node.children.length === 0) {
            info.innerHTML = 'Táxon: <strong></strong>';
            info.querySelector('strong').textContent = (node.name || '').replace(/_/g, ' ');
        } else {
            info.innerHTML = `${node.parent ? 'Clado' : 'Raiz'} com <strong>${leaves} táxons</strong>`;
        }
    }
    setEnabled(rerootBtn, !!node.parent);
    setEnabled(collapseBtn, node.children.length > 0);
    setEnabled(rotateBtn, node.children.length > 1);
    if (collapseBtn) collapseBtn.textContent = V.collapsedNodes.has(node) ? 'Expandir Clado' : 'Colapsar Clado';

    const style = V.getNodeStyle(node);
    setValue('branch-color-input', /^#[0-9a-f]{6}$/i.test(style.stroke) ? style.stroke : '#111111');
    setValue('branch-width-input', style.strokeWidth);
    setValue('branch-style-input', style.strokeDasharray);
}
window.MyTreesViz.onNodeSelectedCallback = refreshSelectionPanel;

// ─── Campo de outgroup: sugestões e conferência dos nomes ─────────────
// Os nomes vêm do MESMO leitor de matriz do backend (/api/inspect_matrix),
// então a lista mostra exatamente os nomes que a análise vai usar.
let _ogTaxa = [];
let _ogTimer = null, _ogSeq = 0;

function ogNormalize(s) {          // igual a _normalize_taxon_name no backend
    return String(s || '').normalize('NFKC')
        .replace(/[   ]/g, ' ').trim()
        .replace(/^['"‘’“”]+|['"‘’“”]+$/g, '')
        .replace(/[()\[\]{}]/g, ' ').replace(/_/g, ' ').toLowerCase()
        .replace(/\s+/g, ' ').trim();
}
function ogSplit(text) {           // igual a parse_outgroup_list no backend
    const out = []; let buf = '', quote = null;
    for (const c of String(text || '')) {
        if (quote) { if (c === quote) quote = null; else buf += c; }
        else if ('"“”'.includes(c) || (c === "'" && !buf.trim())) quote = '"“”'.includes(c) ? '"' : "'";
        else if (',;\n'.includes(c)) { out.push(buf); buf = ''; }
        else buf += c;
    }
    out.push(buf);
    return out.map(s => s.trim()).filter(Boolean);
}

function refreshOutgroupOptions() {
    const input = byId('outgroup-input');
    const dl = byId('outgroup-options');
    if (!input || !dl) return;
    const val = input.value;
    const cut = Math.max(val.lastIndexOf(','), val.lastIndexOf(';'));
    const prefix = cut >= 0 ? val.slice(0, cut + 1).replace(/\s*$/, ' ') : '';
    const chosen = new Set(ogSplit(prefix).map(ogNormalize));
    dl.innerHTML = _ogTaxa.filter(t => !chosen.has(ogNormalize(t))).slice(0, 400)
        .map(t => `<option value="${escapeHtml(prefix + t)}"></option>`).join('');
}

function ogSetStatus(html, kind) {
    const el = byId('outgroup-status');
    if (!el) return;
    el.innerHTML = html || '';
    el.className = 'outgroup-status' + (kind ? ' ' + kind : '');
}

function scheduleOutgroupCheck() {
    clearTimeout(_ogTimer);
    _ogTimer = setTimeout(checkOutgroupNames, 350);
}

async function checkOutgroupNames() {
    const raw = (byId('raw-input') || {}).value || '';
    const og = (byId('outgroup-input') || {}).value || '';
    const seq = ++_ogSeq;
    if (!raw.trim()) { _ogTaxa = []; refreshOutgroupOptions(); ogSetStatus(''); return; }
    if (!serverActive) {
        try { _ogTaxa = Object.keys(window.MyTreesEngine.parseAlignmentAuto(raw) || {}); } catch (e) { _ogTaxa = []; }
        refreshOutgroupOptions();
        ogSetStatus(og.trim() ? 'Servidor desligado: o outgroup será ignorado e a árvore ficará sem raiz definida.' : '', og.trim() ? 'warn' : '');
        return;
    }
    let res;
    try {
        const r = await fetch(`${API_URL}/inspect_matrix`, {
            method: 'POST', headers: { 'Content-Type': 'application/json' },
            body: JSON.stringify({ text: raw, outgroup: og })
        });
        res = await r.json();
    } catch (e) { return; }
    if (seq !== _ogSeq) return;            // resposta antiga
    _ogTaxa = res.taxa || [];
    chTakeFileLabels(res.characters);
    refreshOutgroupOptions();
    if (res.error) { ogSetStatus('Erro ao ler os dados: ' + escapeHtml(res.error), 'error'); return; }
    const o = res.outgroup;
    if (!o) { ogSetStatus(_ogTaxa.length ? `${_ogTaxa.length} táxons nos dados. Comece a digitar para escolher.` : ''); return; }
    const parts = [];
    if (o.found.length) parts.push('Reconhecido: ' + o.found.map(n => `<b>${escapeHtml(n)}</b>`).join(', '));
    o.missing.forEach(m => parts.push(`Não encontrado: "${escapeHtml(m.name)}"` +
        (m.suggestion ? ` <button type="button" class="og-fix" data-from="${escapeHtml(m.name)}" data-to="${escapeHtml(m.suggestion)}">usar "${escapeHtml(m.suggestion)}"</button>` : '')));
    o.ambiguous.forEach(n => parts.push(`Ambíguo: "${escapeHtml(n)}" corresponde a mais de um táxon`));
    ogSetStatus(parts.join('<br>'), (o.missing.length || o.ambiguous.length) ? 'error' : 'ok');
}

document.addEventListener('DOMContentLoaded', () => {
    const og = byId('outgroup-input');
    const raw = byId('raw-input');
    if (og) og.addEventListener('input', () => { refreshOutgroupOptions(); scheduleOutgroupCheck(); });
    if (raw) raw.addEventListener('input', scheduleOutgroupCheck);
    const st = byId('outgroup-status');
    if (st) st.addEventListener('click', (e) => {
        const b = e.target.closest('.og-fix');
        if (!b || !og) return;
        const names = ogSplit(og.value).map(n => n === b.dataset.from ? b.dataset.to : n);
        og.value = names.join(', ');
        scheduleOutgroupCheck();
    });
});

function resetApp() {
    window.location.reload();
}

const SERVER_ONLY_METHODS = new Set(['FM', 'ME', 'BIONJ', 'MP', 'BAYES']);
const CLOCK_METHODS = new Set(['UPGMA', 'WPGMA']);

async function buildOnServer(inputType, rawText, method, model, bootstrap) {
    const outgroup = valOf('outgroup-input', '').trim();
    const payload = {
        inputType, method, model, bootstrap, outgroup,
        parsimonyIntensity: valOf('parsimony-intensity', 'exhaustive'),
        parsimonyRearrange: valOf('parsimony-rearrange', 'tbr'),
        parsimonyReps: valOf('parsimony-reps', 'auto'),
        consensus: valOf('parsimony-consensus', 'strict'),
        majorityCutoff: parseInt(valOf('majority-cutoff', '50'), 10) || 50,
        bremerTime: method === 'MP' ? (parseFloat(valOf('bremer-time', '60')) || 0) : 0,
        gamma: valOf('ml-rate-het', '0'),
        bayesGenerations: parseInt(valOf('bayes-generations', '5000000'), 10) || 5000000,
        bayesStopAsdsf: parseFloat(valOf('bayes-stop', '0.01')) || 0,
        bayesChains: parseInt(valOf('bayes-chains', '1'), 10) || 1,
        bayesBrlenPrior: valOf('bayes-brlen-prior', 'gammadir'),
        bayesPriorOnly: valOf('bayes-prior-only', '0'),
    };
    if (inputType === 'alignment') {
        payload.alignmentText = rawText;
        if (chHasLabels()) payload.characters = CH.list;   // nomes e estados da aba Matriz
    } else {
        payload.matrixText = rawText;
    }
    let data;
    if (method === 'BAYES' && inputType === 'alignment') {
        data = await runBayesJob(payload);
    } else {
        const res = await fetch(`${API_URL}/build_tree`, {
            method: 'POST',
            headers: { 'Content-Type': 'application/json' },
            body: JSON.stringify(payload),
        });
        data = await res.json().catch(() => ({}));
        if (!res.ok) throw new Error(data.error || 'Erro interno no cálculo.');
    }
    data.outgroup = outgroup;   // a IA precisa saber como a árvore foi enraizada
    return data;
}

// ─── Bayesiana em segundo plano: progresso e parada ───────────────────
let bayesJobId = null;
const sleep = (ms) => new Promise(r => setTimeout(r, ms));

/** Inicia a MCMC no servidor e acompanha até terminar; devolve o mesmo
 *  resultado de /build_tree. */
async function runBayesJob(payload) {
    const res = await fetch(`${API_URL}/bayes/start`, {
        method: 'POST',
        headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify(payload),
    });
    const started = await res.json().catch(() => ({}));
    if (!res.ok) throw new Error(started.error || 'Não foi possível iniciar a análise Bayesiana.');
    bayesJobId = started.job;
    const panel = byId('bayes-progress');
    const stopBtn = byId('bp-stop');
    if (panel) panel.hidden = false;
    if (stopBtn) { stopBtn.disabled = false; stopBtn.textContent = 'Parar e montar a árvore'; }
    renderBayesProgress(null, false);
    let failures = 0;
    try {
        for (;;) {
            await sleep(1000);
            let st;
            try {
                const r = await fetch(`${API_URL}/bayes/status/${bayesJobId}`);
                st = await r.json().catch(() => ({}));
                if (!r.ok) throw new Error(st.error || 'Falha ao consultar a análise.');
                failures = 0;
            } catch (err) {
                // queda momentânea de rede: tenta de novo antes de desistir
                if (++failures >= 5) throw err;
                continue;
            }
            if (st.status === 'done') return st.result;
            if (st.status === 'error') throw new Error(st.error || 'Falha na análise Bayesiana.');
            renderBayesProgress(st.progress, st.stopping);
        }
    } finally {
        bayesJobId = null;
        if (panel) panel.hidden = true;
    }
}

async function stopBayesJob() {
    if (!bayesJobId) return;
    const btn = byId('bp-stop');
    if (btn) { btn.disabled = true; btn.textContent = 'Parando…'; }
    try {
        await fetch(`${API_URL}/bayes/stop/${bayesJobId}`, { method: 'POST' });
    } catch (err) {
        console.error(err);
        if (btn) { btn.disabled = false; btn.textContent = 'Parar e montar a árvore'; }
    }
}

function fmtElapsed(sec) {
    sec = Math.round(sec || 0);
    const h = Math.floor(sec / 3600), m = Math.floor(sec % 3600 / 60), s = sec % 60;
    return h ? `${h} h ${String(m).padStart(2, '0')} min` : m ? `${m} min ${String(s).padStart(2, '0')} s` : `${s} s`;
}

function renderBayesProgress(p, stopping) {
    const fmt = (x) => Number(x).toLocaleString('pt-BR');
    const set = (id, v) => { const el = byId(id); if (el) el.textContent = v; };
    const note = byId('bp-note');
    if (!p) {
        set('bp-gen', '–'); set('bp-asdsf', '–'); set('bp-elapsed', '0 s');
        byId('bp-gen-bar').style.width = '0';
        byId('bp-conv-bar').style.width = '0';
        byId('bp-spark').innerHTML = '';
        if (note) note.textContent = 'Iniciando as corridas e ajustando as árvores iniciais…';
        return;
    }
    set('bp-elapsed', fmtElapsed(p.elapsed));
    set('bp-gen', `${fmt(p.generation)} de ${fmt(p.generations)}`);
    byId('bp-gen-bar').style.width = `${Math.min(100, 100 * p.generation / p.generations)}%`;
    const target = p.target;
    const conv = byId('bp-conv-bar').parentElement;
    if (p.asdsf === null || p.asdsf === undefined) {
        set('bp-asdsf', 'aguardando amostras');
        byId('bp-conv-bar').style.width = '0';
    } else {
        set('bp-asdsf', p.asdsf.toFixed(4).replace('.', ',') + (target ? ` (alvo ${String(target).replace('.', ',')})` : ''));
        // escala log: 0,2 (início) → alvo (barra cheia)
        const goal = target || 0.01;
        const frac = (Math.log(0.2) - Math.log(Math.max(p.asdsf, 1e-6))) / (Math.log(0.2) - Math.log(goal));
        byId('bp-conv-bar').style.width = `${Math.max(0, Math.min(100, frac * 100))}%`;
        conv.classList.toggle('ok', p.asdsf < goal);
    }
    drawBayesSpark(p.history || [], target);
    const essEl = byId('bp-ess'), psrfEl = byId('bp-psrf');
    if (essEl) {
        essEl.textContent = p.ess_min == null ? 'aguardando amostras'
            : `${fmt(p.ess_min)} (alvo ${fmt(p.ess_target || 200)})`;
        essEl.classList.toggle('bp-ok', p.ess_min != null && p.ess_min >= (p.ess_target || 200));
    }
    if (psrfEl) {
        psrfEl.textContent = p.psrf_max == null ? 'aguardando amostras'
            : `${p.psrf_max.toFixed(3).replace('.', ',')} (alvo ≤ ${String(p.psrf_target || 1.02).replace('.', ',')})`;
        psrfEl.classList.toggle('bp-ok', p.psrf_max != null && p.psrf_max <= (p.psrf_target || 1.02));
    }
    if (note) {
        const mode = p.parallel ? 'em paralelo' : 'em sequência';
        const lnl = (p.lnl || []).filter(x => x !== null).map(x => x.toFixed(1).replace('.', ',')).join(' / ');
        note.textContent = stopping
            ? 'Parando: montando a árvore com as amostras feitas até agora…'
            : `${p.runs} corridas ${mode}, ${p.chains === 1 ? '1 cadeia' : p.chains + ' cadeias (MC³)'} cada` +
              (lnl ? `. lnL atual: ${lnl}` : '') +
              (target ? '. Para sozinha quando o ASDSF atingir o alvo (como o MrBayes); ESS e PSRF aparecem como aviso.' : '.');
    }
    const btn = byId('bp-stop');
    if (btn && stopping) { btn.disabled = true; btn.textContent = 'Parando…'; }
}

// ─── Diagnóstico da Bayesiana (como o sump/sumt do MrBayes) ───────────
const BAYES_PARAM_NAMES = {
    lnL: 'lnL', TL: 'Comprimento da árvore', alpha: 'α (forma da gama)',
    kappa: 'κ (transição/transversão)', kappa1: 'κ₁ (A↔G)', kappa2: 'κ₂ (C↔T)',
    AC: 'taxa A↔C', AG: 'taxa A↔G', AT: 'taxa A↔T', CG: 'taxa C↔G', CT: 'taxa C↔T',
};
const BAYES_ESS_TARGET = 200;
const BAYES_PSRF_TARGET = 1.02;

function escHtml(s) {
    return String(s).replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
}

function renderBayesDiagnostics(st) {
    const card = byId('card-bayes-diag'), box = byId('bayes-diag');
    if (!card || !box) return;
    if (!st || !st.bayes_param_table) { card.style.display = 'none'; box.innerHTML = ''; return; }
    card.style.display = '';
    const num = (x, sig = 5) => x == null ? '–' : Number(x).toLocaleString('pt-BR', { maximumSignificantDigits: sig });
    const dec = (x, d) => x == null ? '–' : Number(x).toFixed(d).replace('.', ',');
    const bad = (cond) => cond ? ' class="bd-bad"' : '';
    const pct = (x) => x == null ? '–' : `${dec(100 * x, 1)}%`;

    // veredito
    const good = st.bayes_ess_good || 1000;
    const priorOnly = st.bayes_prior_only
        ? '<p class="bd-verdict bd-no">Análise SEM DADOS: amostra só a prior. A árvore e as probabilidades não dizem nada sobre os táxons; use a tabela "A MCMC reproduz a prior?" abaixo.</p>' : '';
    const verdict = priorOnly + (st.bayes_converged
        ? '<p class="bd-verdict bd-ok">As corridas convergiram na topologia (ASDSF abaixo de 0,01, o critério de parada do MrBayes). Isso é necessário, mas não prova a convergência: confira no traço abaixo se as corridas oscilam em torno do mesmo nível, sem tendência.</p>' +
          (st.bayes_params_ok === false
            ? '<p class="bd-text">Atenção aos parâmetros: PSRF ou ESS (em vermelho) ainda fora do alvo. As médias e os intervalos de 95% dos parâmetros do modelo ficam aproximados; para estimá-los bem, rode mais gerações.</p>'
          : st.bayes_ess_min != null && st.bayes_ess_min < good
            ? `<p class="bd-text">ESS mínimo de ${num(st.bayes_ess_min)}: basta para as médias, mas os intervalos de 95% ficam aproximados. Para publicar, prefira ESS ≥ ${num(good)} (desligue a parada automática ou rode mais gerações).</p>` : '')
        : '<p class="bd-verdict bd-no">Critérios de convergência NÃO atingidos: as probabilidades posteriores são provisórias. Os valores em vermelho mostram o que falta.</p>');
    const crit = `<div class="bd-crit">
        <span${bad(st.bayes_asdsf > 0.01)}>ASDSF ${dec(st.bayes_asdsf, 4)} <small>(alvo &lt; 0,01)</small></span>
        <span${bad(st.bayes_psrf_max == null || st.bayes_psrf_max > BAYES_PSRF_TARGET)}>PSRF máx. ${dec(st.bayes_psrf_max, 3)} <small>(alvo ≤ 1,02${st.bayes_worst_psrf ? `; pior: ${escHtml(BAYES_PARAM_NAMES[st.bayes_worst_psrf] || st.bayes_worst_psrf)}` : ''})</small></span>
        <span${bad(st.bayes_ess_min == null || st.bayes_ess_min < BAYES_ESS_TARGET)}>ESS mín. ${num(st.bayes_ess_min)} <small>(alvo ≥ 200${st.bayes_worst_ess ? `; pior: ${escHtml(BAYES_PARAM_NAMES[st.bayes_worst_ess] || st.bayes_worst_ess)}` : ''})</small></span>
    </div>`;

    // traço da lnL
    const trace = st.bayes_trace ? `<h4>Traço da lnL <small>(depois do burn-in sombreado, deve oscilar sem tendência, como ruído; as corridas devem se sobrepor)</small></h4>${bayesTraceSvg(st.bayes_trace)}` : '';

    // tabela de parâmetros (sump)
    const prow = (r) => `<tr><td>${escHtml(BAYES_PARAM_NAMES[r.name] || r.name)}</td><td>${num(r.mean, 6)}</td>` +
        `<td>${num(r.lo95)} – ${num(r.hi95)}</td><td>${num(r.median, 6)}</td><td>${num(r.var, 3)}</td>` +
        `<td${bad(r.psrf == null || r.psrf > BAYES_PSRF_TARGET)}>${dec(r.psrf, 3)}</td>` +
        `<td${bad(r.ess == null || r.ess < BAYES_ESS_TARGET)}>${num(r.ess)}</td></tr>`;
    const params = `<h4>Parâmetros <small>(média posterior e intervalo de credibilidade de 95%: há 95% de probabilidade de o valor estar nele, dados o modelo e os dados)</small></h4>
        <div class="bd-scroll"><table class="bd-table"><thead><tr><th>Parâmetro</th><th>Média</th><th>IC 95%</th><th>Mediana</th><th>Variância</th><th title="Compara as corridas: perto de 1 quando concordam">PSRF</th><th title="Amostras independentes equivalentes">ESS</th></tr></thead>
        <tbody>${st.bayes_param_table.map(prow).join('')}</tbody></table></div>`;

    // conjuntos de credibilidade de topologias
    const t = st.bayes_topologies || {};
    const topo = t.samples ? `<h4>Topologias amostradas</h4><p class="bd-text">${num(t.distinct)} topologias diferentes em ${num(t.samples)} amostras; a mais frequente tem ${pct(t.top_pp)} da probabilidade posterior. ` +
        `Para somar 50%, 90% e 95% da probabilidade são precisas ${num(t.cred50)}, ${num(t.cred90)} e ${num(t.cred95)} árvores (conjuntos de credibilidade).` +
        (t.distinct >= 0.9 * t.samples ? ' Como quase todas as amostras são diferentes, essas contagens são imprecisas: use a probabilidade de cada clado.' : '') + '</p>' : '';

    // tabela de clados (sumt)
    const rows = st.bayes_split_table || [];
    const members = (ts) => ts.length <= 6 ? ts.join(', ') : `${ts.slice(0, 5).join(', ')} … (+${ts.length - 5})`;
    const srow = (r) => `<tr><td title="${escHtml(r.taxa.join(', '))}">${escHtml(members(r.taxa))} <small>(${r.taxa.length})</small></td>` +
        `<td>${dec(r.pp, 3)}</td><td${bad(r.sd > 0.05)}>${dec(r.sd, 3)}</td><td>${r.nruns} de ${st.bayes_runs}</td>` +
        `<td>${num(r.brlen_mean, 4)}</td><td${bad(r.psrf != null && r.psrf > 1.1)}>${dec(r.psrf, 3)}</td></tr>`;
    const splits = rows.length ? `<details class="bd-details"><summary>Clados mais frequentes (${rows.length}): probabilidade, desvio entre corridas e ramo médio</summary>
        <div class="bd-scroll"><table class="bd-table"><thead><tr><th>Clado</th><th>Prob. posterior</th><th title="Desvio padrão da frequência do clado entre as corridas: alto = as corridas discordam sobre este clado">Desvio entre corridas</th><th>Corridas</th><th>Ramo médio</th><th>PSRF do ramo</th></tr></thead>
        <tbody>${rows.map(srow).join('')}</tbody></table></div></details>` : '';

    // teste da prior (análise sem dados)
    const pc = st.bayes_prior_check || [];
    const pcrow = (r) => `<tr><td>${escHtml(r.label)}</td><td>${num(r.expected, 4)}</td><td>${num(r.observed, 4)}</td>` +
        `<td${bad(!r.ok)}>${dec(r.z, 2)}</td><td${bad(!r.ok)}>${r.ok ? 'sim' : 'NÃO'}</td></tr>`;
    const prior = pc.length ? `<h4>A MCMC reproduz a prior? <small>(sem dados, as médias amostradas devem bater com as esperadas; |z| &lt; 3 = diferença dentro do erro de Monte Carlo)</small></h4>
        <div class="bd-scroll"><table class="bd-table"><thead><tr><th>Quantidade</th><th>Esperado</th><th>Amostrado</th><th>z</th><th>Bate?</th></tr></thead>
        <tbody>${pc.map(pcrow).join('')}</tbody></table></div>` : '';

    // aceitação dos movimentos
    const acc = st.bayes_acceptance || {};
    const accNames = { brlen: 'ramo', tl: 'comprimento total', param: 'parâmetros', gnni: 'NNI', spr: 'SPR local', gspr: 'SPR global', rscale: 'razões em conjunto' };
    const accList = Object.keys(acc).map(k => `${accNames[k] || k} ${dec(acc[k], 1)}%`).join(' · ');
    const topMove = Math.max(acc.gnni || 0, acc.spr || 0, acc.gspr || 0);
    const accText = accList ? `<h4>Aceitação dos movimentos</h4><p class="bd-text">${accList}. Os movimentos de ramo, comprimento total, parâmetros e razões em conjunto se ajustam sozinhos para aceitar cerca de 35% (30–40% é o ideal).` +
        (topMove < 5 && t.top_pp > 0.9 ? ` A aceitação baixa das trocas de topologia (NNI, SPR) é esperada aqui: quando uma árvore domina a posterior (${pct(t.top_pp)}), quase toda troca leva a uma árvore muito pior. A aceitação dessas trocas não pode passar de 2 × (1 − probabilidade da melhor árvore).` : '') + '</p>' : '';

    box.innerHTML = verdict + crit + prior + trace + params + topo + accText + splits;
}

/** Traço da lnL de cada corrida ao longo das gerações, com o burn-in sombreado. */
function bayesTraceSvg(tr) {
    const series = (tr.series || []).filter(s => s.length > 1);
    if (!series.length) return '';
    const W = 600, H = 120;
    const all = series.flat();
    const g1 = Math.max(...all.map(p => p[0])) || 1;
    // eixo y pelos valores pós-burn-in (o início do burn-in é muito mais baixo e achataria o gráfico)
    const burn = Math.max(...(tr.burnin || [0]));
    const post = all.filter(p => p[0] >= burn);
    const ys = (post.length > 1 ? post : all).map(p => p[1]);
    let lo = Math.min(...ys), hi = Math.max(...ys);
    const pad = (hi - lo) * 0.1 || 1;
    lo -= pad; hi += pad;
    const x = (g) => (g / g1 * W).toFixed(1);
    const y = (v) => (H - (Math.min(hi, Math.max(lo, v)) - lo) / (hi - lo) * H).toFixed(1);
    const paths = series.map((s, i) => `<path class="bd-run bd-run${i % 4}" d="${s.map((p, j) => `${j ? 'L' : 'M'}${x(p[0])},${y(p[1])}`).join('')}"/>`).join('');
    const fmt = (v) => Number(v).toLocaleString('pt-BR', { maximumFractionDigits: 1 });
    return `<div class="bd-trace"><svg viewBox="0 0 ${W} ${H}" preserveAspectRatio="none" role="img" aria-label="Traço da lnL">` +
        `<rect class="bd-burn" x="0" y="0" width="${x(burn)}" height="${H}"/>${paths}</svg>` +
        `<div class="bd-axis"><span>lnL ${fmt(lo)} a ${fmt(hi)}</span><span>${series.length} corridas · burn-in sombreado · ${Number(g1).toLocaleString('pt-BR')} gerações</span></div></div>`;
}

/** Mini-gráfico do ASDSF ao longo das gerações (escala log), com o alvo tracejado. */
function drawBayesSpark(hist, target) {
    const svg = byId('bp-spark');
    if (!svg) return;
    const pts = hist.filter(h => h[1] > 0);
    if (pts.length < 2) { svg.innerHTML = ''; return; }
    const W = 240, H = 40;
    const g0 = pts[0][0], g1 = pts[pts.length - 1][0] || 1;
    const lo = Math.log10(Math.min(target || 0.01, ...pts.map(p => p[1])) * 0.8);
    const hi = Math.log10(Math.max(...pts.map(p => p[1])) * 1.2);
    const x = (g) => g1 > g0 ? (g - g0) / (g1 - g0) * W : 0;
    const y = (v) => H - (Math.log10(v) - lo) / (hi - lo || 1) * H;
    const d = pts.map((p, i) => `${i ? 'L' : 'M'}${x(p[0]).toFixed(1)},${y(p[1]).toFixed(1)}`).join('');
    const ty = target ? y(target).toFixed(1) : null;
    svg.innerHTML = (ty !== null ? `<line class="bp-target" x1="0" x2="${W}" y1="${ty}" y2="${ty}"/>` : '') +
        `<path class="bp-line" d="${d}"/>`;
}

/** Sem servidor: só NJ, UPGMA, WPGMA e uma ML simplificada, no navegador. */
function buildLocally(inputType, rawText, method, model) {
    const E = window.MyTreesEngine;
    const distanceTree = (taxa, matrix) =>
        method === 'UPGMA' ? E.upgma(taxa, matrix, false)
        : method === 'WPGMA' ? E.upgma(taxa, matrix, true)
        : E.neighborJoining(taxa, matrix);
    let taxa, matrix, tree, extra;
    if (inputType === 'matrix') {
        ({ taxa, matrix } = E.parsePHYLIPMatrix(rawText));
        if (!taxa.length) throw new Error('Matriz PHYLIP vazia ou incorreta.');
        tree = distanceTree(taxa, matrix);
        extra = E.analyzeMatrixStats(taxa, matrix);
    } else {
        const parsed = E.parseAlignmentAuto(rawText);
        if (!Object.keys(parsed).length) {
            throw new Error('Falha ao analisar alinhamento ou matriz morfológica. Verifique o formato do arquivo.');
        }
        if (SERVER_ONLY_METHODS.has(method)) {
            throw new Error('O servidor do MyTrees não está respondendo. Este método roda só no servidor: inicie o servidor (python app.py) e recarregue a página. Sem servidor, só NJ, UPGMA e WPGMA funcionam.');
        }
        showTreeHint(method === 'ML'
            ? 'Sem servidor: ML simplificada (JC69, sem busca de topologia). Ligue o servidor para a ML completa.'
            : 'Sem servidor: cálculo feito no navegador.');
        const seqs = {};
        for (const [name, s] of Object.entries(parsed)) seqs[name.trim()] = s.replace(/\s/g, '').toUpperCase();
        const dm = E.computeDistanceMatrix(seqs, model);
        ({ taxa, matrix } = dm);
        tree = method === 'ML' ? E.maximumLikelihood(seqs, model) : distanceTree(taxa, matrix);
        extra = { ...dm.stats };
        const values = Object.values(seqs);
        if (values.some(s => /[ACGT]/.test(s))) extra.base_frequencies = E.getBaseFrequencies(values);
        if (tree.metadata.log_likelihood !== undefined) extra.log_likelihood = tree.metadata.log_likelihood;
    }
    const stats = { ...E.treeStats(tree), ...extra };
    return { tree, data: { newick: tree.toNewick() + ';', taxa, matrix, stats, method, model } };
}

async function buildPhylogeny() {
    const rawText = byId('raw-input').value.trim();
    if (!rawText) {
        alert('Carregue dados biológicos alinhados ou uma string Newick antes de prosseguir.');
        return;
    }
    const emptyState = byId('empty-state');
    if (emptyState) emptyState.style.display = 'none';
    pushUndo();

    const buildBtn = byId('build-btn');
    const label = buildBtn.innerHTML;
    buildBtn.disabled = true;
    buildBtn.innerHTML = 'Processando...';

    const E = window.MyTreesEngine;
    const inputType = detectInputType(rawText);
    const method = byId('reconstruct-method').value;
    const model = byId('distance-model').value;
    const bootstrap = parseInt(byId('bootstrap-reps').value, 10) || 0;
    try {
        let tree, data = null;
        if (inputType === 'newick') {
            tree = E.parseNewick(rawText);
        } else {
            // o servidor pode ter sido reiniciado depois que a página abriu
            if (!serverActive) await checkServerConnection();
            if (serverActive) {
                data = await buildOnServer(inputType, rawText, method, model, bootstrap);
                tree = data.tree ? E.dictToTreeNode(data.tree) : E.parseNewick(data.newick);
            } else {
                ({ tree, data } = buildLocally(inputType, rawText, method, model));
            }
        }
        // Sem outgroup a raiz seria arbitrária: a árvore abre sem raiz. Têm raiz
        // própria o UPGMA/WPGMA (relógio molecular) e o Newick com raiz binária.
        const V = window.MyTreesViz;
        V.initTree(tree);
        const kind = supportKindOf(data && data.stats);
        if (kind !== V.supportKind) V.labelsConfig.supportMin = 0;   // o limiar depende da escala do suporte
        V.supportKind = kind;
        V.rooted = inputType === 'newick' ? tree.children.length === 2
            : CLOCK_METHODS.has(method) || !!(data && data.outgroup && serverActive);
        if (!V.rooted) V.layout = 'radial';
        else if (isUnrootedView()) V.layout = 'rectangular-phylogram';
        V.render(byId('tree-svg'));
        onNewTreeLoaded();
        if (data) updateUIElementsWithResults(data);
        else updateNewickOnlyStats(tree);
    } catch (err) {
        alert(`Erro de Processamento: ${err.message}`);
        console.error(err);
    } finally {
        buildBtn.disabled = false;
        buildBtn.innerHTML = label;
    }
}

// ─── Painéis de resultado ─────────────────────────────────────────────
let lastBuildData = null;
function updateUIElementsWithResults(data) {
    window.currentStats = data.stats;
    lastBuildData = data;
    if (data.stats && data.stats.outgroup_warning) {
        showTreeHint(data.stats.outgroup_warning);
    }
    byId('output-newick-text').value = isUnrootedView() ? treeNewick() : data.newick;

    byId('stat-taxa-count').textContent = data.stats.n_taxa || '-';
    byId('stat-total-bl').textContent = data.stats.total_branch_length !== undefined ? data.stats.total_branch_length.toFixed(4) : '-';
    byId('stat-tree-depth').textContent = data.stats.tree_depth || '-';
    byId('stat-run-method').textContent = data.method;
    byId('stat-mean-dist').textContent = data.stats.mean_distance !== undefined ? data.stats.mean_distance.toFixed(4) : '-';
    byId('stat-triangle-violations').textContent = data.stats.triangle_violations !== undefined ? data.stats.triangle_violations : '0';

    const divParsimony = byId('div-parsimony');
    const divConsistency = byId('div-consistency');
    const divRetention = byId('div-retention');
    const divLikelihood = byId('div-likelihood');
    const evalCard = byId('card-eval-scores');
    
    let msgSpan = byId('eval-unavailable-msg');
    if (msgSpan) msgSpan.remove();

    if (data.stats.parsimony_score !== undefined) {
        divParsimony.style.display = '';
        let pTxt = String(data.stats.parsimony_score);
        if (data.stats.mp_best_hits && data.stats.mp_replicates) {
            pTxt += ` (encontrada em ${data.stats.mp_best_hits} de ${data.stats.mp_replicates} réplicas)`;
        }
        byId('stat-parsimony-score').textContent = pTxt;
        
        if (data.stats.consistency_index !== undefined) {
            if (divConsistency) divConsistency.style.display = '';
            byId('stat-ci-score').textContent = data.stats.consistency_index;
        } else if (divConsistency) divConsistency.style.display = 'none';
        
        if (data.stats.retention_index !== undefined) {
            if (divRetention) divRetention.style.display = '';
            byId('stat-ri-score').textContent = data.stats.retention_index;
        } else if (divRetention) divRetention.style.display = 'none';
    } else {
        divParsimony.style.display = 'none';
        if (divConsistency) divConsistency.style.display = 'none';
        if (divRetention) divRetention.style.display = 'none';
    }

    if (data.stats.log_likelihood !== undefined) {
        divLikelihood.style.display = '';
        byId('stat-likelihood-score').textContent = data.stats.log_likelihood.toFixed(2);
    } else {
        divLikelihood.style.display = 'none';
    }

    // Índices extras (PAUP*), modelo da ML, AIC/BIC e ajuste FM/ME
    const st = data.stats;
    const showRow = (rowId, valId, value) => {
        const row = byId(rowId);
        if (!row) return;
        const ok = value !== undefined && value !== null && value !== '';
        row.style.display = ok ? '' : 'none';
        if (ok) byId(valId).textContent = value;
    };
    if (st.retention_index === null && divRetention && st.parsimony_score !== undefined) {
        divRetention.style.display = '';
        byId('stat-ri-score').textContent = 'indefinido (nenhum caractere informativo)';
    }
    showRow('div-rc', 'stat-rc-score', st.rescaled_consistency_index);
    showRow('div-hi', 'stat-hi-score', st.homoplasy_index);
    showRow('div-ci-inf', 'stat-ci-inf-score', st.ci_excluding_uninformative !== undefined && st.ci_excluding_uninformative !== null
        ? `${st.ci_excluding_uninformative} (${st.informative_characters} de ${st.n_characters} caracteres informativos)` : undefined);
    let modelTxt;
    if (st.ml_model) {
        const p = st.ml_params || {};
        const parts = [];
        if (p.kappa !== undefined) parts.push(`κ = ${p.kappa}`);
        if (p.kappa1 !== undefined) parts.push(`κ₁ (A↔G) = ${p.kappa1}`, `κ₂ (C↔T) = ${p.kappa2}`);
        if (p.AC !== undefined) parts.push(`taxas AC ${p.AC}, AG ${p.AG}, AT ${p.AT}, CG ${p.CG}, CT ${p.CT}, GT 1`);
        if (p.alpha !== undefined) parts.push(`α = ${p.alpha}`);
        modelTxt = st.ml_model + (parts.length ? ` (${parts.join('; ')})` : '');
    }
    showRow('div-ml-model', 'stat-ml-model', modelTxt);
    showRow('div-ic', 'stat-ic-score', st.aic !== undefined
        ? `${st.aic.toFixed(2)} / ${st.aicc !== undefined ? st.aicc.toFixed(2) : '–'} / ${st.bic.toFixed(2)} (k = ${st.ml_n_params})` : undefined);
    let fitTxt;
    if (st.fm_apsd !== undefined) fitTxt = `SQ ponderada ${st.fm_sum_of_squares}; desvio padrão médio (APSD) ${st.fm_apsd}%`;
    else if (st.me_tree_length !== undefined) fitTxt = `comprimento balanceado (BME) ${st.me_tree_length}`;
    showRow('div-dist-fit', 'stat-dist-fit', fitTxt);
    let bayesTxt;
    if (st.bayes_generations !== undefined) {
        const fmt = (x) => Number(x).toLocaleString('pt-BR');
        const conv = st.bayes_prior_only ? 'SEM DADOS (só a prior)'
            : st.bayes_converged === true ? (st.bayes_params_ok === false
                ? 'topologia convergiu (ASDSF); PSRF/ESS fora do alvo: veja o diagnóstico'
                : 'convergiu (ASDSF, PSRF e ESS nos alvos)')
            : st.bayes_converged === false ? 'critérios NÃO atingidos: veja o diagnóstico'
            : st.bayes_asdsf < 0.01 ? 'boa convergência' : st.bayes_asdsf <= 0.05 ? 'convergência aceitável' : 'não convergiu';
        const acc = st.bayes_acceptance || {};
        const accTxt = Object.entries(acc).map(([k, v]) => `${{ brlen: 'ramo', tl: 'comprimento total', gnni: 'NNI (Gibbs, troca)', spr: 'SPR local', gspr: 'SPR global', param: 'parâmetros' }[k] || k} ${v}%`).join(', ');
        const why = { converged: 'parou ao atingir os critérios', user: 'parada pelo usuário', max: 'atingiu o máximo de gerações', time: 'atingiu o tempo máximo' }[st.bayes_stop_reason] || '';
        const chains = st.bayes_chains > 1 ? ` × ${st.bayes_chains} cadeias (MC³${st.bayes_swap_rate != null ? `, trocas ${st.bayes_swap_rate}%` : ''})` : '';
        bayesTxt = `${fmt(st.bayes_generations)} gerações × ${st.bayes_runs} corridas${chains}${why ? ` (${why})` : ''}; ` +
            `${fmt(st.bayes_samples)} amostras após ${Math.round(st.bayes_burnin * 100)}% de burn-in; ` +
            `ASDSF ${st.bayes_asdsf.toFixed(4)} (${conv})` +
            (st.bayes_psrf_tl != null ? `; PSRF do comprimento da árvore ${st.bayes_psrf_tl}` : '') +
            `; lnL média ${st.bayes_mean_lnl} ± ${st.bayes_sd_lnl}; ${fmtElapsed(st.bayes_seconds)}` +
            (accTxt ? `; aceitação: ${accTxt}` : '');
    }
    showRow('div-bayes', 'stat-bayes', bayesTxt);
    renderBayesDiagnostics(st);
    const notes =[st.ml_note, st.fm_note, st.bayes_note].filter(Boolean);
    if (notes.length) showTreeHint(notes.join(' '));
    const supTitle = byId('support-card-title');
    if (supTitle) supTitle.textContent = st.support_type === 'SH-aLRT'
        ? `Suporte dos Ramos (SH-aLRT, ${st.sh_alrt_reps} réplicas)`
        : st.support_type === 'Probabilidade posterior' ? 'Suporte dos Ramos (Probabilidade posterior)' : 'Suporte dos Ramos (Bootstrap)';

    if (evalCard) {
        evalCard.style.display = '';
        if (data.stats.parsimony_score === undefined && data.stats.log_likelihood === undefined) {
            const body = evalCard.querySelector('.stat-card-body');
            if (body) {
                body.insertAdjacentHTML('beforeend', '<span id="eval-unavailable-msg" style="color: var(--text-muted); font-size: 11px; font-style: italic; display: block; margin-top: 5px;">Métricas indisponíveis. O cálculo requer as sequências de DNA originais, e não Matrizes de Distância.</span>');
            }
        }
    }

    // frequências de bases
    const freqContainer = byId('base-freq-visualizer');
    freqContainer.innerHTML = '';
    
    if (data.stats.base_frequencies) {
        const freqs = data.stats.base_frequencies;
        for (const base of ['A', 'C', 'G', 'T']) {
            const val = freqs[base] || 0.0;
            const pct = (val * 100).toFixed(1) + '%';

            const row = document.createElement('div');
            row.className = `base-freq-row base-${base}`;
            row.innerHTML = `
                <span class="base-letter">${base}</span>
                <div class="base-freq-bar-outer">
                    <div class="base-freq-bar-inner" style="width: ${val * 100}%;"></div>
                </div>
                <span class="base-pct">${pct}</span>
            `;
            freqContainer.appendChild(row);
        }
    } else {
        freqContainer.innerHTML = '<span style="color: var(--text-muted); font-size: 11px;">Não aplicável a matrizes de distância precomputadas.</span>';
    }

    renderDistanceHeatmap(data.taxa, data.matrix);
    // Caracteres (lista, distribuição, mudanças na árvore) e MPTs
    onCharacterResults(data);
    renderMpSummary(data);
    renderBranchSupport();
}

function renderBranchSupport() {
    const box = byId('support-list');
    if (!box) return;
    const tree = window.MyTreesViz.tree;
    const rows = [];

    const num = (v) => (v !== undefined && v !== null && v !== '' && isFinite(Number(v))) ? Number(v) : null;
    // táxons do clado, na ordem da árvore
    function cladeTaxa(node) {
        const names = [];
        (function c(x) {
            if (!x.children || !x.children.length) {
                if (x.name) names.push(x.name);
            } else {
                x.children.forEach(c);
            }
        })(node);
        return names;
    }

    if (tree) {
        (function walk(n) {
            if (n.children && n.children.length) {
                const m = n.metadata || {};
                let sup = num(m.support !== undefined && m.support !== null ? m.support : m.bootstrap);
                // Newick: suporte escrito como rótulo do nó interno, ex. ")95:0.02"
                if (sup === null && n.name && isFinite(Number(n.name))) sup = Number(n.name);
                const bremer = num(m.bremer), freq = num(m.mpt_freq);
                if (n.parent && (sup !== null || bremer !== null || freq !== null)) {
                    rows.push({ taxa: cladeTaxa(n), sup: sup !== null ? Math.round(sup) : null, raw: sup, bremer, freq });
                }
                n.children.forEach(walk);
            }
        })(tree);
    }
    const title = byId('support-card-title');
    if (!rows.length) {
        box.innerHTML = '<span class="muted-note">Rode a análise com bootstrap (ou parcimônia com Bremer) para ver o suporte de cada clado.</span>';
        return;
    }
    const hasSup = rows.some(r => r.sup !== null), hasBr = rows.some(r => r.bremer !== null), hasFreq = rows.some(r => r.freq !== null);
    // Suporte em fração (0–1) vira porcentagem
    const sups = rows.filter(r => r.raw !== null);
    if (sups.length && sups.every(r => r.raw <= 1) && sups.some(r => r.raw > 0 && r.raw < 1)) sups.forEach(r => { r.sup = Math.round(r.raw * 100); });
    rows.sort((a, b) => (b.sup ?? -1) - (a.sup ?? -1) || (b.bremer ?? -1) - (a.bremer ?? -1) || (b.freq ?? -1) - (a.freq ?? -1));
    if (title) {
        const st = window.currentStats || {};
        const parts = [];
        if (hasSup) parts.push(st.support_type === 'SH-aLRT' ? `SH-aLRT, ${st.sh_alrt_reps} réplicas`
            : st.support_type === 'Probabilidade posterior' ? 'Probabilidade posterior (%)' : 'Bootstrap');
        if (hasFreq) parts.push('% nas árvores mais parcimoniosas');
        if (hasBr) parts.push('Bremer');
        title.textContent = 'Suporte dos Ramos (' + parts.join(' · ') + ')';
    }
    // cada ramo é nomeado pelos táxons que agrupa (a lista completa fica na dica)
    const MAX = 3;
    const head = '<div class="support-row support-head"><span class="support-clade">Clado</span>' +
        (hasSup ? '<span class="support-h sup">Suporte</span>' : '') +
        (hasFreq ? '<span class="support-h" title="Frequência do clado entre as árvores mais parcimoniosas">% MPTs</span>' : '') +
        (hasBr ? '<span class="support-h" title="Passos extras para perder o clado">Bremer</span>' : '') + '</div>';
    box.innerHTML = head + rows.map(r => {
        const full = r.taxa.join(', ');
        let label;
        if (r.taxa.length <= MAX) {
            label = r.taxa.map(escapeHtml).join(' + ');
        } else {
            label = r.taxa.slice(0, MAX).map(escapeHtml).join(', ') + ' +' + (r.taxa.length - MAX) + ' táxons';
        }
        let html = '<div class="support-row"><span class="support-clade" title="' + escapeHtml(full) + '">' +
            '<b>(' + r.taxa.length + ')</b> ' + label + '</span>';
        if (hasSup) html += r.sup !== null
            ? '<span class="support-cell sup"><span class="support-bar"><span style="width:' + Math.min(100, Math.max(0, r.sup)) + '%"></span></span><span class="support-val">' + r.sup + '%</span></span>'
            : '<span class="support-cell sup muted-note">–</span>';
        if (hasFreq) html += '<span class="support-cell support-num">' + (r.freq !== null ? r.freq + '%' : '–') + '</span>';
        if (hasBr) html += '<span class="support-cell"><span class="bremer-chip' + (r.bremer === 0 ? ' zero' : '') + '">' + (r.bremer !== null ? r.bremer : '?') + '</span></span>';
        return html + '</div>';
    }).join('');
}

let chatMessages = [];

// Ctrl+Enter envia a pergunta
document.addEventListener('DOMContentLoaded', () => {
    const input = byId('chat-input-text');
    if(input) {
        // a caixa cresce com o texto (até o limite do CSS)
        input.addEventListener('input', () => {
            input.style.height = 'auto';
            input.style.height = input.scrollHeight + 'px';
        });
        input.addEventListener('keydown', (e) => {
            if (e.ctrlKey && e.key === 'Enter') {
                e.preventDefault();
                sendChatMessage();
            }
        });
    }
});

const CHAT_ICONS = {
    copy: '<svg width="14" height="14" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round"><rect x="9" y="9" width="13" height="13" rx="2" ry="2"></rect><path d="M5 15H4a2 2 0 0 1-2-2V4a2 2 0 0 1 2-2h9a2 2 0 0 1 2 2v1"></path></svg>',
    download: '<svg width="14" height="14" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round"><path d="M21 15v4a2 2 0 0 1-2 2H5a2 2 0 0 1-2-2v-4"></path><polyline points="7 10 12 15 17 10"></polyline><line x1="12" y1="15" x2="12" y2="3"></line></svg>',
    done: '<svg width="14" height="14" viewBox="0 0 24 24" fill="none" stroke="#2b9e9e" stroke-width="2" stroke-linecap="round" stroke-linejoin="round"><polyline points="20 6 9 17 4 12"></polyline></svg>',
};

function flashDone(btn) {
    const icon = btn.innerHTML;
    btn.innerHTML = CHAT_ICONS.done;
    setTimeout(() => { btn.innerHTML = icon; }, 2000);
}

function legacyCopy(text) {
    const ta = document.createElement('textarea');
    ta.value = text;
    ta.style.position = 'fixed';
    ta.style.left = '-9999px';
    document.body.appendChild(ta);
    ta.select();
    try { document.execCommand('copy'); } catch (e) { /* sem área de transferência */ }
    ta.remove();
}

function copyText(text) {
    if (navigator.clipboard && window.isSecureContext) {
        return navigator.clipboard.writeText(text).catch(() => legacyCopy(text));
    }
    legacyCopy(text);
    return Promise.resolve();
}

function appendChatBubble(role, content) {
    const history = byId('chat-history');
    if (!history) return;
    const bubble = document.createElement('div');
    bubble.className = 'chat-bubble ' + role;
    if (role === 'ai') {
        const tools = document.createElement('div');
        tools.className = 'chat-tools';
        const tool = (title, icon, action) => {
            const b = document.createElement('button');
            b.type = 'button';
            b.className = 'chat-tool';
            b.title = title;
            b.innerHTML = icon;
            b.addEventListener('click', () => action(b));
            tools.appendChild(b);
        };
        tool('Baixar em .txt', CHAT_ICONS.download, b => {
            downloadTextFile(content, 'laudo_ia_mytrees.txt');
            flashDone(b);
        });
        tool('Copiar', CHAT_ICONS.copy, b => copyText(content).then(() => {
            flashDone(b);
            const msg = document.createElement('span');
            msg.className = 'chat-copied';
            msg.textContent = 'Copiado!';
            tools.appendChild(msg);
            setTimeout(() => msg.remove(), 1200);
        }));
        const body = document.createElement('div');
        body.innerHTML = window.marked ? window.marked.parse(content) : content;
        bubble.append(tools, body);
    } else {
        bubble.textContent = content;
    }
    history.appendChild(bubble);
    history.scrollTop = history.scrollHeight;
}

async function sendChatMessage() {
    const input = byId('chat-input-text');
    const text = input ? input.value.trim() : '';
    if (!text) return;
    
    input.value = '';
    input.style.height = '';   // volta ao tamanho inicial
    appendChatBubble('user', text);
    chatMessages.push({ role: 'user', content: text });
    
    await callAIAPI();
}

async function askAiInterpretation(isInitial = false) {
    if (!window.MyTreesViz.tree) {
        alert('Por favor, construa uma árvore ou calcule uma matriz primeiro.');
        return;
    }
    if (isInitial) {
        const ask = 'Faça uma análise aprofundada da árvore gerada e interprete as relações biológicas.';
        appendChatBubble('user', ask);
        chatMessages.push({ role: 'user', content: ask });
    }
    await callAIAPI();
}

// Modelos de IA com chave no .env (Gemma pelo Google AI Studio, GPT-OSS pelo Groq)
async function loadAIProviders() {
    const sel = byId('ai-provider');
    if (!sel || sel.dataset.loaded) return;
    try {
        const r = await fetch('/api/ai_providers');
        if (!r.ok) return;
        const d = await r.json();
        const provs = d.providers || [];
        sel.innerHTML = provs.map(p => `<option value="${p.id}">${escapeHtml(p.label)}</option>`).join('');
        const saved = localStorage.getItem('mytrees_ai_provider');
        if (saved && provs.some(p => p.id === saved)) sel.value = saved;
        else if (d.default) sel.value = d.default;
        sel.closest('label').hidden = provs.length === 0;
        sel.dataset.loaded = '1';
    } catch (e) { /* sem servidor: a IA não funciona mesmo */ }
}
document.addEventListener('DOMContentLoaded', loadAIProviders);

async function callAIAPI() {
    loadAIProviders();
    const btnAsk = byId('btn-ask-ia');
    const btnSend = byId('btn-send-chat');
    const loading = byId('ai-loading');
    
    if (btnAsk) btnAsk.disabled = true;
    if (btnSend) btnSend.disabled = true;
    if (loading) loading.style.display = 'block';

    try {
        const aiChars = chAIContext();
        const response = await fetch('/api/ai_interpret', {
            method: 'POST',
            headers: { 'Content-Type': 'application/json' },
            body: JSON.stringify({
                stats: currentStats || {},
                newick: window.MyTreesViz.tree ? window.MyTreesViz.tree.toNewick() + ';' : null,
                matrix: currentMatrix ? currentMatrix.matrix : null,
                taxa: currentMatrix ? currentMatrix.taxa : null,
                unrooted: isUnrootedView(),
                outgroup: isUnrootedView() ? '' : (lastBuildData && lastBuildData.outgroup) || '',   // como a árvore foi enraizada
                treeTaxa: (lastBuildData && lastBuildData.taxa) || null,
                method: lastBuildData ? lastBuildData.method : null,
                // caracteres e sinapomorfias de cada clado, para o texto citar os caracteres reais
                characters: aiChars.characters,
                cladeCharacters: aiChars.clades,
                messages: chatMessages.slice(-4),
                provider: valOf('ai-provider', '') || undefined
            })
        });

        const data = await response.json();
        
        if (!response.ok) {
            throw new Error(data.error || 'Erro desconhecido ao processar IA');
        }
        
        const aiText = data.result;
        appendChatBubble('ai', aiText);
        chatMessages.push({ role: 'assistant', content: aiText });
        

    } catch (err) {
        appendChatBubble('ai', "Erro: " + err.message);
        console.error("Erro da IA:", err);
    } finally {
        if (btnAsk) btnAsk.disabled = false;
        if (btnSend) btnSend.disabled = false;
        if (loading) loading.style.display = 'none';
    }
}

// ═══ Aba Matriz ═══════════════════════════════════════════════════════
// O estado fica em MX (não no HTML da tabela): editar, desfazer, exportar
// e gerar a árvore partem sempre dos mesmos dados.
let currentMatrix = null;   // { taxa, matrix } da última matriz de distâncias (usado pela IA)
const MX = {
    kind: null,            // 'distance' | 'character'
    taxa: [],
    dist: null,            // number[][]
    chars: null,           // string[][] (um caractere por célula)
    srcChars: null,        // caracteres de onde saiu a matriz de distâncias (para a lista)
    dataType: 'standard',  // 'dna' | 'standard'
    model: null,
    source: '',
    editing: false,
    sel: { row: -1, col: -1 },
    undo: [],
    maxCols: 0             // colunas exibidas (matrizes de caracteres muito grandes)
};
let _mxKindChoice = 'distance';
// Matrizes já geradas, por tipo: alternar entre Distâncias e Caracteres mostra
// a guardada (com as edições), sem gerar de novo. `text` são os dados colados
// de onde saíram; se ainda forem os mesmos, o tipo que falta é gerado na hora.
let MX_CACHE = { text: null, distance: null, character: null };

function mxKindSnapshot() {
    return {
        kind: MX.kind, taxa: MX.taxa.slice(),
        dist: MX.dist ? MX.dist.map(r => r.slice()) : null,
        chars: MX.chars ? MX.chars.map(r => r.slice()) : null,
        srcChars: MX.srcChars, dataType: MX.dataType, model: MX.model, source: MX.source
    };
}

function mxRestore(snap) {
    Object.assign(MX, {
        kind: snap.kind, taxa: snap.taxa.slice(),
        dist: snap.dist ? snap.dist.map(r => r.slice()) : null,
        chars: snap.chars ? snap.chars.map(r => r.slice()) : null,
        srcChars: snap.srcChars, dataType: snap.dataType, model: snap.model, source: snap.source,
        editing: false, sel: { row: -1, col: -1 }, undo: []
    });
    if (MX.kind === 'distance') currentMatrix = { taxa: MX.taxa, matrix: MX.dist };
    mxRender();
}

// guarda a matriz exibida como a gerada a partir de `text` (null: sem dados colados)
function mxRemember(text) {
    if (text !== MX_CACHE.text) MX_CACHE = { text, distance: null, character: null };
    if (MX.kind) MX_CACHE[MX.kind] = mxKindSnapshot();
}
const MX_MAX_CELLS = 60000;
const MODEL_NAMES = { none: 'Hamming', 'p-distance': 'p-distância', JC69: 'JC69', K2P: 'K2P', F84: 'F84', TN93: 'TN93', LogDet: 'LogDet' };
const mxSafeName = (t) => String(t).trim().replace(/\s+/g, '_').replace(/[(),:;\[\]']/g, '_') || 'taxon';

function matrizMsg(t, kind) {
    const e = byId('matriz-msg');
    if (!e) return;
    e.textContent = t;
    e.className = 'mx-status' + (kind ? ' ' + kind : '');
}

function mxSyncKindButtons(kind) {
    _mxKindChoice = kind;
    document.querySelectorAll('.mx-segmented button').forEach(b => {
        const on = b.dataset.kind === kind;
        b.classList.toggle('active', on);
        b.setAttribute('aria-checked', on ? 'true' : 'false');
    });
    const g = byId('matriz-model-group');
    if (g) g.hidden = (kind !== 'distance');
}

function setMatrixKind(kind) {
    mxSyncKindButtons(kind);
    if (!MX.kind || MX.kind === kind) return;
    // guarda a matriz atual (com as edições) antes de trocar
    if (MX_CACHE[MX.kind] || MX_CACHE.text !== null) MX_CACHE[MX.kind] = mxKindSnapshot();
    if (MX_CACHE[kind]) {
        mxRestore(MX_CACHE[kind]);
        matrizMsg(kind === 'distance' ? 'Matriz de distâncias já gerada.' : 'Matriz de caracteres já gerada.', 'ok');
        return;
    }
    const text = (byId('matriz-input').value || '').trim();
    if (text && text === MX_CACHE.text) {
        computeMatrixView(kind);             // mesmos dados: gera o tipo que falta sem outro clique
    } else if (MX.kind === 'distance' && kind === 'character' && MX.srcChars) {
        mxSetCharacters(MX.srcChars.taxa, MX.srcChars.rows, MX.source);
        mxRemember(MX_CACHE.text);
    } else {
        matrizMsg('Clique em Gerar matriz para criar a matriz deste tipo.', '');
    }
}

function parseMatrizSeqs(text) {
    const seqs = window.MyTreesEngine.parseAlignmentAuto(text);
    const clean = {};
    Object.keys(seqs || {}).forEach(k => {
        if (k.trim()) clean[k.trim()] = String(seqs[k] || '').replace(/\s/g, '').toUpperCase();
    });
    return clean;
}

// ─── Gerar ────────────────────────────────────────────────────────────
function computeMatrixView(mode) {
    const kind = mode || _mxKindChoice;
    const text = (byId('matriz-input').value || '').trim();
    if (!text) { matrizMsg('Cole ou carregue dados primeiro.', 'warn'); return; }
    const type = detectInputType(text);
    try {
        if (type === 'newick') { matrizMsg('Isso parece uma árvore Newick. Para gerar matrizes, use sequências ou uma matriz.', 'warn'); return; }
        if (kind === 'character') {
            if (type === 'matrix') { matrizMsg('Uma matriz de distâncias não tem caracteres. Use sequências (FASTA/PHYLIP/NEXUS).', 'warn'); return; }
            const seqs = parseMatrizSeqs(text);
            const taxa = Object.keys(seqs);
            if (taxa.length < 2) throw new Error('são necessários pelo menos 2 táxons.');
            const lens = taxa.map(t => seqs[t].length);
            const len = Math.max(...lens);
            const ragged = lens.some(l => l !== len);
            mxSetCharacters(taxa, taxa.map(t => seqs[t].padEnd(len, '-').split('')), 'dados colados');
            mxRemember(text);
            chAutoLabels(text);
            matrizMsg(ragged
                ? 'Atenção: as sequências tinham tamanhos diferentes e foram completadas com "-" no final. Confira se estão alinhadas.'
                : `Matriz de caracteres gerada: ${taxa.length} táxons × ${len} caracteres.`, ragged ? 'warn' : 'ok');
            return;
        }
        if (type === 'matrix') {
            const m = window.MyTreesEngine.parsePHYLIPMatrix(text);
            if (!m.taxa || m.taxa.length < 2) throw new Error('nenhum táxon encontrado na matriz.');
            const problems = mxValidateDistance(m.taxa, m.matrix);
            mxSetDistance(m.taxa, m.matrix.map(r => r.map(Number)), { source: 'matriz colada' });
            mxRemember(text);
            matrizMsg(problems.length ? 'Matriz carregada com avisos: ' + problems.join(' ') : `Matriz de distâncias ${m.taxa.length}×${m.taxa.length} carregada.`, problems.length ? 'warn' : 'ok');
            return;
        }
        const seqs = parseMatrizSeqs(text);
        const taxa = Object.keys(seqs);
        if (taxa.length < 2) throw new Error('são necessários pelo menos 2 táxons.');
        let model = byId('matriz-model').value;
        const nucleotide = window.MyTreesEngine.looksNucleotide(Object.values(seqs));
        if (!nucleotide && model !== 'none' && model !== 'p-distance') {
            model = 'none';
            byId('matriz-model').value = 'none';
            matrizMsg('Os dados não parecem DNA/RNA; usei Hamming (sem modelo molecular).', 'warn');
        }
        const res = window.MyTreesEngine.computeDistanceMatrix(seqs, model);
        // guarda os caracteres: a lista de caracteres fica disponível também aqui
        const len = Math.max(...taxa.map(t => seqs[t].length));
        const chars = { taxa, rows: taxa.map(t => seqs[t].padEnd(len, '-').split('')) };
        mxSetDistance(res.taxa, res.matrix, { model, source: 'sequências', saturated: res.stats.saturated_pairs, chars });
        mxRemember(text);
        chAutoLabels(text);
        if (nucleotide || model === 'none' || model === 'p-distance') {
            const sat = res.stats.saturated_pairs || 0;
            matrizMsg(sat
                ? `Matriz ${res.taxa.length}×${res.taxa.length} gerada (${MODEL_NAMES[model]}). ${sat} par(es) saturado(s): a correção do modelo não é definida e o valor foi limitado a ${window.MyTreesEngine.SATURATED_DISTANCE}.`
                : `Matriz de distâncias ${res.taxa.length}×${res.taxa.length} gerada com ${MODEL_NAMES[model]}.`, sat ? 'warn' : 'ok');
        }
    } catch (e) {
        matrizMsg('Não foi possível gerar a matriz: ' + e.message, 'error');
    }
}

function mxValidateDistance(taxa, m) {
    const out = [];
    let asym = 0, neg = 0, bad = 0;
    for (let i = 0; i < taxa.length; i++) {
        for (let j = 0; j < taxa.length; j++) {
            const v = Number(m[i][j]);
            if (!isFinite(v)) bad++;
            else if (v < 0) neg++;
            if (j > i && Math.abs(Number(m[i][j]) - Number(m[j][i])) > 1e-9) asym++;
        }
    }
    if (bad) out.push(`${bad} valor(es) não numérico(s).`);
    if (neg) out.push(`${neg} valor(es) negativo(s).`);
    if (asym) out.push(`${asym} par(es) assimétrico(s).`);
    if (new Set(taxa).size !== taxa.length) out.push('Há nomes de táxons repetidos.');
    return out;
}

function mxSetDistance(taxa, matrix, meta = {}) {
    MX.kind = 'distance';
    MX.taxa = taxa.slice();
    MX.dist = matrix.map(r => r.slice());
    MX.chars = null;
    MX.srcChars = meta.chars || null;
    MX.model = meta.model || null;
    MX.source = meta.source || '';
    MX.sel = { row: -1, col: -1 };
    MX.undo = [];
    currentMatrix = { taxa: MX.taxa, matrix: MX.dist };
    mxRender();
}

function mxSetCharacters(taxa, rows, source) {
    MX.kind = 'character';
    MX.taxa = taxa.slice();
    MX.chars = rows.map(r => r.slice());
    MX.dist = null;
    MX.model = null;
    MX.source = source || '';
    MX.dataType = window.MyTreesEngine.looksNucleotide(rows.map(r => r.join(''))) ? 'dna' : 'standard';
    MX.sel = { row: -1, col: -1 };
    MX.undo = [];
    mxRender();
}

// chamado quando uma árvore é construída
function renderDistanceHeatmap(taxa, matrix) {
    if (!taxa || !taxa.length || !matrix) {
        mxShowEmpty('Esta análise não gerou uma matriz de distâncias.');
        return;
    }
    const model = byId('distance-model') ? byId('distance-model').value : null;
    // árvore feita de distâncias editadas: os caracteres de origem continuam
    // valendo para a lista, se forem os mesmos táxons
    let chars = null;
    if (MX.kind === 'distance' && MX.srcChars && MX.srcChars.taxa.length === taxa.length) {
        const names = new Set(MX.srcChars.taxa.map(mxSafeName));
        if (taxa.every(t => names.has(mxSafeName(t)))) chars = MX.srcChars;
    }
    mxSetDistance(taxa, matrix, { model, source: 'última árvore', chars });
    MX_CACHE = { text: null, distance: null, character: null };
    mxRemember(null);
}

// ─── Tamanho das células ─────────────────────────────────────────────
// As células crescem para a matriz ocupar a área disponível, entre um
// mínimo legível (abaixo dele, a tabela rola) e um máximo (poucos táxons não
// viram quadrados enormes). Recalcula quando a área muda de tamanho.
// Tamanho padrão das células (zoom 100%) e zoom manual (− / +)
const MX_SIZE = {
    distance: { cw: 48, ch: 48, fs: 15 },   // cabe ".123" (4 algarismos mono)
    character: { cw: 26, ch: 32, fs: 15 }
};
const MX_BASE = 0.8;   // o 100% exibido corresponde a 80% dessas medidas
const MX_ZOOM = { min: 0.5, max: 2.5, step: 0.1 };
MX.zoom = (() => {
    const z = parseFloat(localStorage.getItem('mytrees_mx_zoom_v2'));
    return isFinite(z) ? Math.max(MX_ZOOM.min, Math.min(MX_ZOOM.max, z)) : 1;
})();

function mxFit() {
    const table = byId('matrix-table');
    const z = MX.zoom || 1;
    const lbl = byId('mx-zoom-level');
    if (lbl) lbl.textContent = Math.round(z * 100) + '%';
    const out = byId('mx-zoom-out'), inn = byId('mx-zoom-in');
    if (out) out.disabled = z <= MX_ZOOM.min + 1e-9;
    if (inn) inn.disabled = z >= MX_ZOOM.max - 1e-9;
    if (!table) return;
    const f = MX.kind === 'distance' ? MX_SIZE.distance : MX_SIZE.character;
    const zs = z * MX_BASE;
    const fs = Math.round(f.fs * zs * 2) / 2;
    let cw = Math.round(f.cw * zs), ch = Math.round(f.ch * zs);
    if (MX.kind === 'distance' && MX.editing) cw = Math.max(cw, Math.ceil(fs * 3.8 + 8));   // "0.0770" ao editar
    table.style.setProperty('--mx-z', zs);
    table.style.setProperty('--mx-cw', cw + 'px');
    table.style.setProperty('--mx-ch', ch + 'px');
    table.style.setProperty('--mx-fs', fs + 'px');
}

function mxZoom(dir) {
    const z = dir === 0 ? 1 : (MX.zoom || 1) + dir * MX_ZOOM.step;
    MX.zoom = Math.round(Math.max(MX_ZOOM.min, Math.min(MX_ZOOM.max, z)) * 10) / 10;
    localStorage.setItem('mytrees_mx_zoom_v2', MX.zoom);
    mxFit();
}

// Ctrl + roda do mouse sobre a matriz = zoom (como na árvore)
document.addEventListener('DOMContentLoaded', () => {
    const box = byId('matrix-heatmap-grid');
    if (box) box.addEventListener('wheel', e => {
        if (!e.ctrlKey || !byId('matrix-table')) return;
        e.preventDefault();
        mxZoom(e.deltaY < 0 ? 1 : -1);
    }, { passive: false });
    mxFit();
});

function mxShowEmpty(msg) {
    MX.kind = null;
    MX.editing = false;
    const box = byId('matrix-heatmap-grid');
    box.innerHTML = `<div class="mx-empty"><p>${escapeHtml(msg)}</p></div>`;
    byId('mx-chips').innerHTML = '';
    byId('mx-legend').hidden = true;
    byId('mx-title').textContent = 'Matriz';
    byId('mx-subtitle').textContent = '';
    byId('btn-edit-matrix').disabled = true;
    byId('btn-sync-matrix').disabled = true;
    byId('mx-export-buttons').innerHTML = '';
    mxSyncEditUI();
    renderCharPanel();
}

// ─── Estatísticas das matrizes ────────────────────────────────────────
function mxDistanceSummary() {
    const n = MX.taxa.length, m = MX.dist;
    let min = Infinity, max = -Infinity, sum = 0, cnt = 0, sat = 0;
    for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) {
        const v = m[i][j];
        if (!isFinite(v)) continue;
        min = Math.min(min, v); max = Math.max(max, v); sum += v; cnt++;
        if (v === window.MyTreesEngine.SATURATED_DISTANCE && MX.model && MX.model !== 'none') sat++;
    }
    let viol = null;
    if (n <= 150) {   // O(n³): só para matrizes de tamanho razoável
        viol = 0;
        for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) for (let k = 0; k < n; k++) {
            if (k === i || k === j) continue;
            if (m[i][j] > m[i][k] + m[k][j] + 1e-9) { viol++; break; }
        }
    }
    return { n, min: cnt ? min : 0, max: cnt ? max : 0, mean: cnt ? sum / cnt : 0, sat, viol };
}

const MX_MISSING = new Set(['?', '-', '.', 'N', 'X']);
const MX_AMBIG = new Set(['R', 'Y', 'K', 'M', 'S', 'W', 'B', 'D', 'H', 'V']);
function mxCharacterSummary() {
    const n = MX.taxa.length, L = n ? MX.chars[0].length : 0;
    let variable = 0, informative = 0, missing = 0;
    for (let j = 0; j < L; j++) {
        const counts = {};
        for (let i = 0; i < n; i++) {
            let c = (MX.chars[i][j] || '-').toUpperCase();
            if (c === 'U') c = 'T';
            if (MX_MISSING.has(c) || (MX.dataType === 'dna' && MX_AMBIG.has(c))) { missing++; continue; }
            counts[c] = (counts[c] || 0) + 1;
        }
        const states = Object.values(counts);
        if (states.length > 1) variable++;
        // parcimônia-informativo: ≥ 2 estados, cada um em ≥ 2 táxons
        if (states.filter(x => x >= 2).length >= 2) informative++;
    }
    return { n, L, variable, informative, missingPct: n * L ? (100 * missing / (n * L)) : 0 };
}

// ─── Desenho ──────────────────────────────────────────────────────────
// Nome curto para o cabeçalho: "Homo sapiens" → "H. sapiens"
function mxShortName(t) {
    const w = String(t).replace(/_/g, ' ').trim().split(/\s+/);
    // só nomes binomiais (Gênero espécie); "Taxon 9" fica como está
    return w.length >= 2 && /^[A-Z][a-z]+$/.test(w[0]) && /^[a-z]/.test(w[1]) ? `${w[0][0]}. ${w.slice(1).join(' ')}` : w.join(' ');
}

// Distância compacta, como nas ilustrações: 0.135 → ".135"
function mxFmtDist(v) {
    const x = Number(v);
    if (x === 0) return '0';
    if (x >= 10) return x.toFixed(1);
    if (x >= 1) return x.toFixed(2);
    return x.toFixed(3).replace(/^0/, '');
}

function mxColorFor(ratio) {
    // escala sequencial do claro (#eef6f7) ao azul-petróleo (#0f4c64), como na demonstração da página inicial
    const a = [238, 246, 247], b = [15, 76, 100];
    const t = Math.max(0, Math.min(1, ratio));
    const c = a.map((v, i) => Math.round(v + (b[i] - v) * t));
    return `rgb(${c[0]},${c[1]},${c[2]})`;
}

const CHAR_CLASS = (ch, dna) => {
    const c = (ch || '').toUpperCase();
    if (c === '?' || c === 'N' || c === 'X') return 'st-missing';
    if (c === '-' || c === '.') return 'st-gap';
    if (dna) return ({ A: 'st-a', C: 'st-c', G: 'st-g', T: 'st-t', U: 'st-t' })[c] || 'st-amb';
    return /[0-9]/.test(c) ? 'st-' + c : 'st-amb';
};

function mxRender() {
    const box = byId('matrix-heatmap-grid');
    if (!MX.kind) { mxShowEmpty('Sem matriz.'); return; }
    const n = MX.taxa.length;
    const isDist = MX.kind === 'distance';
    mxSyncKindButtons(MX.kind);

    // Cabeçalho e chips de resumo
    const chips = [];
    if (isDist) {
        const s = mxDistanceSummary();
        byId('mx-title').textContent = 'Matriz de distâncias';
        byId('mx-subtitle').textContent = [MX.model ? 'Modelo ' + (MODEL_NAMES[MX.model] || MX.model) : null, MX.source ? 'origem: ' + MX.source : null].filter(Boolean).join(' · ') || 'Distâncias par a par';
        chips.push(['Táxons', n], ['Distância mínima', s.min.toFixed(4)], ['Distância média', s.mean.toFixed(4)], ['Distância máxima', s.max.toFixed(4)]);
        if (s.viol !== null) chips.push(['Violações do triângulo', s.viol, s.viol ? 'warn' : '']);
        if (s.sat) chips.push(['Pares saturados', s.sat, 'warn']);
    } else {
        const s = mxCharacterSummary();
        byId('mx-title').textContent = 'Matriz de caracteres';
        byId('mx-subtitle').textContent = (MX.dataType === 'dna' ? 'Nucleotídeos' : 'Caracteres discretos (morfológicos)') + (MX.source ? ' · origem: ' + MX.source : '');
        chips.push(['Táxons', n], ['Caracteres', s.L], ['Variáveis', s.variable], ['Parcimônia-informativos', s.informative], ['Dados ausentes', s.missingPct.toFixed(1) + '%', s.missingPct > 25 ? 'warn' : '']);
    }
    byId('mx-chips').innerHTML = chips.map(([k, v, cls]) =>
        `<div class="mx-stat${cls ? ' ' + cls : ''}"><span class="mx-stat-label">${escapeHtml(k)}</span><span class="mx-stat-value">${escapeHtml(v)}</span></div>`).join('');

    // Tabela
    const editable = MX.editing ? ' contenteditable="true" spellcheck="false"' : '';
    let html = `<table class="mx-table ${isDist ? 'mx-dist' : 'mx-char'}${MX.editing ? ' editing' : ''}" id="matrix-table"><thead><tr><th class="mx-corner">Táxon</th>`;
    if (isDist) {
        // colunas numeradas na ordem das linhas (como nas ilustrações); o nome fica na dica
        MX.taxa.forEach((t, j) => {
            html += `<th data-col="${j}" title="${j + 1}: ${escapeHtml(t.replace(/_/g, ' '))}">${j + 1}</th>`;
        });
    } else {
        const L = MX.chars[0] ? MX.chars[0].length : 0;
        MX.maxCols = Math.min(L, Math.max(20, Math.floor(MX_MAX_CELLS / Math.max(1, n))));
        const step = MX.maxCols <= 40 ? 2 : 5;
        for (let j = 0; j < MX.maxCols; j++) {
            const show = step === 2 ? j % 2 === 0 : (j === 0 || (j + 1) % 5 === 0);
            html += `<th data-col="${j}">${show ? j + 1 : ''}</th>`;
        }
    }
    html += '</tr></thead><tbody>';

    let maxVal = 0;
    if (isDist) for (const r of MX.dist) for (const v of r) if (isFinite(v) && v > maxVal) maxVal = v;
    for (let i = 0; i < n; i++) {
        const shown = escapeHtml(MX.taxa[i].replace(/_/g, ' '));
        const idx = isDist ? `<span class="mx-idx">${i + 1}</span>` : '';
        html += MX.editing
            ? `<tr data-row="${i}"><th class="mx-rowlabel" data-row="${i}"><div class="mx-rowlabel-in">${idx}<input class="mx-name-input" data-taxon="${i}" value="${shown}" spellcheck="false" aria-label="Nome do táxon ${i + 1}"></div></th>`
            : `<tr data-row="${i}"><th class="mx-rowlabel" data-row="${i}" title="${isDist ? (i + 1) + ': ' : ''}${shown}"><div class="mx-rowlabel-in">${idx}<span class="mx-name">${escapeHtml(mxShortName(MX.taxa[i]))}</span></div></th>`;
        if (isDist) {
            for (let j = 0; j < n; j++) {
                const v = MX.dist[i][j];
                if (i === j) { html += `<td class="mx-diag" data-row="${i}" data-col="${j}">0</td>`; continue; }
                const ratio = maxVal > 0 && isFinite(v) ? v / maxVal : 0;
                const fg = ratio > 0.5 ? '#ffffff' : '#0f4c64';
                // Leitura: valor compacto (.135), como nas ilustrações; edição: 4 casas. O exato fica na dica.
                const txt = !isFinite(v) ? '—' : (MX.editing ? Number(v).toFixed(4) : mxFmtDist(v));
                const tip = isFinite(v) ? `${escapeHtml(MX.taxa[i].replace(/_/g, ' '))} × ${escapeHtml(MX.taxa[j].replace(/_/g, ' '))}: ${Number(v).toFixed(4)}` : '';
                html += `<td data-row="${i}" data-col="${j}" title="${tip}" style="background:${mxColorFor(ratio)};color:${fg}"${editable}>${txt}</td>`;
            }
        } else {
            const row = MX.chars[i];
            for (let j = 0; j < MX.maxCols; j++) {
                const ch = row[j] || '-';
                html += `<td class="${CHAR_CLASS(ch, MX.dataType === 'dna')}" data-row="${i}" data-col="${j}"${editable}>${escapeHtml(ch)}</td>`;
            }
        }
        html += '</tr>';
    }
    html += '</tbody></table>';
    box.innerHTML = html;

    // Legenda
    const leg = byId('mx-legend');
    if (isDist) {
        leg.hidden = false;
        leg.innerHTML = `<span>0</span><div class="mx-gradient"></div><span>${maxVal.toFixed(3)}</span><em>quanto mais escuro, mais distantes</em>`;
    } else {
        const L = MX.chars[0] ? MX.chars[0].length : 0;
        // Legenda só com os estados que aparecem na matriz
        const present = new Set();
        for (const row of MX.chars) for (let j = 0; j < MX.maxCols; j++) present.add(CHAR_CLASS(row[j] || '-', MX.dataType === 'dna'));
        const all = MX.dataType === 'dna'
            ? [['st-a', 'A'], ['st-c', 'C'], ['st-g', 'G'], ['st-t', 'T'], ['st-amb', 'ambíguo'], ['st-missing', '? / N ausente'], ['st-gap', '– gap']]
            : [...'0123456789'].map(d => ['st-' + d, d]).concat([['st-amb', 'outro'], ['st-missing', '? ausente'], ['st-gap', '– inaplicável']]);
        const items = all.filter(([c]) => present.has(c));
        leg.hidden = false;
        leg.innerHTML = items.map(([c, l]) => `<span class="mx-key"><i class="${c}"></i>${l}</span>`).join('') +
            (MX.maxCols < L ? `<em>Exibindo ${MX.maxCols} de ${L} caracteres; a exportação inclui todos.</em>` : '');
    }

    // Exportar
    const fmts = isDist ? [['csv', 'CSV'], ['phylip', 'PHYLIP'], ['nexus', 'NEXUS']] : [['fasta', 'FASTA'], ['phylip', 'PHYLIP'], ['nexus', 'NEXUS'], ['xread', 'xread']];
    byId('mx-export-buttons').innerHTML = fmts.map(([f, l]) =>
        `<button class="btn btn-secondary btn-sm" onclick="exportMatrix('${f}')">${l}</button>`).join('');
    byId('btn-edit-matrix').disabled = false;
    byId('btn-sync-matrix').disabled = false;
    mxFit();
    mxPaintSelection();
    mxSyncEditUI();
    renderCharPanel();
}

function mxPaintSelection() {
    const t = byId('matrix-table');
    if (!t) return;
    t.querySelectorAll('.sel-row, .sel-col').forEach(e => e.classList.remove('sel-row', 'sel-col'));
    const { row, col } = MX.sel;
    if (row >= 0) t.querySelectorAll(`[data-row="${row}"]`).forEach(e => e.classList.add('sel-row'));
    if (col >= 0) t.querySelectorAll(`[data-col="${col}"]`).forEach(e => e.classList.add('sel-col'));
}

// ─── Edição ───────────────────────────────────────────────────────────
function mxSnapshot() {
    return JSON.stringify({ taxa: MX.taxa, dist: MX.dist, chars: MX.chars });
}
function pushMatrixUndo() {
    MX.undo.push(mxSnapshot());
    if (MX.undo.length > 80) MX.undo.shift();
    mxSyncEditUI();
}
function popMatrixUndo() {
    if (!MX.undo.length) return;
    const s = JSON.parse(MX.undo.pop());
    MX.taxa = s.taxa; MX.dist = s.dist; MX.chars = s.chars;
    if (MX.kind === 'distance') currentMatrix = { taxa: MX.taxa, matrix: MX.dist };
    mxRender();
}

function toggleMatrixEdit() {
    if (!MX.kind) return;
    MX.editing = !MX.editing;
    mxRender();
}
function mxSyncEditUI() {
    const tb = byId('matrix-edit-toolbar');
    const btn = byId('btn-edit-matrix');
    if (tb) tb.hidden = !MX.editing || !MX.kind;
    if (btn) {
        btn.classList.toggle('active', MX.editing);
        const label = btn.querySelector('span');
        if (label) label.textContent = MX.editing ? 'Concluir edição' : 'Editar';
    }
    document.querySelectorAll('.mx-char-only').forEach(e => { e.hidden = MX.kind !== 'character'; });
    const u = byId('btn-matrix-undo');
    if (u) u.disabled = MX.undo.length === 0;
    const hint = byId('mx-edit-hint');
    if (hint) hint.hidden = !MX.editing || !MX.kind;
    if (hint) hint.textContent = MX.kind === 'character'
        ? 'Clique no nome de um táxon para renomeá-lo, ou numa célula para digitar o estado (? = ausente, - = gap/inaplicável). Enter confirma, Esc cancela.'
        : 'Clique no nome de um táxon (linha ou coluna) para renomeá-lo, ou numa célula para mudar a distância; o valor simétrico muda junto. Enter confirma, Esc cancela.';
}

// Clique seleciona linha/coluna; edição confirma ao sair da célula ou com Enter
let _mxEditStart = null;
document.addEventListener('DOMContentLoaded', () => {
    const box = byId('matrix-heatmap-grid');
    if (!box) return;
    box.addEventListener('click', (e) => {
        const cell = e.target.closest('td, th');
        if (!cell || !MX.kind) return;
        const r = cell.dataset.row !== undefined ? +cell.dataset.row : -1;
        const c = cell.dataset.col !== undefined ? +cell.dataset.col : -1;
        MX.sel = { row: r, col: MX.kind === 'character' ? c : -1 };
        if (MX.kind === 'distance' && r >= 0 && c >= 0) MX.sel.col = c;
        mxPaintSelection();
    });
    box.addEventListener('focusin', (e) => {
        if (e.target.isContentEditable) _mxEditStart = { el: e.target, text: e.target.textContent, snap: mxSnapshot() };
        if (e.target.classList.contains('mx-name-input')) e.target.select();
    });

    // Nomes dos táxons: campos de texto (linhas e, na matriz de distâncias, colunas)
    box.addEventListener('keydown', (e) => {
        const el = e.target;
        if (!el.classList.contains('mx-name-input')) return;
        if (e.key === 'Enter') { e.preventDefault(); el.blur(); }
        if (e.key === 'Escape') { el.value = MX.taxa[+el.dataset.taxon].replace(/_/g, ' '); el.blur(); }
    });
    box.addEventListener('change', (e) => {
        const el = e.target;
        if (!el.classList.contains('mx-name-input')) return;
        const i = +el.dataset.taxon;
        const old = MX.taxa[i];
        const name = el.value.trim().replace(/\s+/g, '_');
        if (!name) { el.value = old.replace(/_/g, ' '); matrizMsg('O nome do táxon não pode ficar vazio.', 'warn'); return; }
        if (name === old) return;
        if (MX.taxa.some((t, k) => k !== i && t === name)) {
            matrizMsg(`Já existe um táxon chamado "${el.value.trim()}".`, 'warn');
            el.value = old.replace(/_/g, ' ');
            return;
        }
        MX.undo.push(mxSnapshot());
        MX.taxa[i] = name;
        if (MX.kind === 'distance') currentMatrix = { taxa: MX.taxa, matrix: MX.dist };
        // atualiza o mesmo táxon na linha/coluna correspondente sem redesenhar (mantém o foco do Tab)
        box.querySelectorAll(`.mx-name-input[data-taxon="${i}"]`).forEach(inp => { if (inp !== el) inp.value = el.value.trim(); });
        mxSyncEditUI();
    });

    box.addEventListener('keydown', (e) => {
        if (!e.target.isContentEditable) return;
        if (e.key === 'Enter') { e.preventDefault(); e.target.blur(); }
        if (e.key === 'Escape' && _mxEditStart) { e.target.textContent = _mxEditStart.text; e.target.blur(); }
    });
    box.addEventListener('input', (e) => {
        const el = e.target;
        if (!el.isContentEditable || MX.kind !== 'character' || el.dataset.label) return;
        const v = el.textContent.trim().toUpperCase();
        if (v.length > 1) {   // uma célula = um estado: fica o último digitado
            el.textContent = v.slice(-1);
            const range = document.createRange();
            range.selectNodeContents(el); range.collapse(false);
            const s = window.getSelection(); s.removeAllRanges(); s.addRange(range);
        }
    });
    box.addEventListener('focusout', (e) => {
        const el = e.target;
        if (!el.isContentEditable || !_mxEditStart || _mxEditStart.el !== el) return;
        const start = _mxEditStart;
        _mxEditStart = null;
        const text = el.textContent.trim();
        if (text === start.text.trim()) return;
        const r = +el.dataset.row;
        if (el.dataset.label) {
            const name = text.replace(/\s+/g, '_');
            if (!name) { el.textContent = start.text; return; }
            if (MX.taxa.some((t, k) => k !== r && t === name)) { matrizMsg(`Já existe um táxon chamado "${text}".`, 'warn'); el.textContent = start.text; return; }
            MX.undo.push(start.snap);
            MX.taxa[r] = name;
            mxRender();
            return;
        }
        const c = +el.dataset.col;
        if (MX.kind === 'distance') {
            const v = parseFloat(text.replace(',', '.'));
            if (!isFinite(v) || v < 0) { matrizMsg('Distâncias precisam ser números maiores ou iguais a zero.', 'warn'); el.textContent = start.text; return; }
            MX.undo.push(start.snap);
            MX.dist[r][c] = v;
            MX.dist[c][r] = v;   // mantém a matriz simétrica
        } else {
            let ch = text.toUpperCase().slice(-1) || '?';
            const ok = MX.dataType === 'dna' ? /^[ACGTUNRYKMSWBDHV?\-.]$/.test(ch) : /^[0-9?\-.A-Z]$/.test(ch);
            if (!ok) { matrizMsg(`"${ch}" não é um estado válido.`, 'warn'); el.textContent = start.text; return; }
            MX.undo.push(start.snap);
            MX.chars[r][c] = ch;
        }
        if (MX.kind === 'distance') currentMatrix = { taxa: MX.taxa, matrix: MX.dist };
        mxRender();
    });

    // Arrastar/soltar arquivo na barra lateral da Matriz
    const dz = byId('matriz-drop'), fi = byId('matriz-file');
    if (dz && fi) {
        dz.addEventListener('click', () => fi.click());
        fi.addEventListener('change', e => { if (e.target.files[0]) loadMatrizFile(e.target.files[0]); fi.value = ''; });
        dz.addEventListener('dragover', e => { e.preventDefault(); dz.classList.add('drag-over'); });
        dz.addEventListener('dragleave', () => dz.classList.remove('drag-over'));
        dz.addEventListener('drop', e => { e.preventDefault(); dz.classList.remove('drag-over'); if (e.dataTransfer.files[0]) loadMatrizFile(e.dataTransfer.files[0]); });
    }
    setMatrixKind('distance');
});

function mxNewName() {
    let k = MX.taxa.length + 1;
    while (MX.taxa.includes('Taxon_' + k)) k++;
    return 'Taxon_' + k;
}

function addMatrixTaxon() {
    if (!MX.kind) return;
    pushMatrixUndo();
    const at = MX.sel.row >= 0 ? MX.sel.row + 1 : MX.taxa.length;
    const name = mxNewName();
    MX.taxa.splice(at, 0, name);
    if (MX.kind === 'distance') {
        MX.dist.forEach(r => r.splice(at, 0, 0));
        MX.dist.splice(at, 0, Array(MX.taxa.length).fill(0));
        currentMatrix = { taxa: MX.taxa, matrix: MX.dist };
    } else {
        const L = MX.chars[0] ? MX.chars[0].length : 1;
        MX.chars.splice(at, 0, Array(L).fill('?'));
    }
    MX.sel = { row: at, col: -1 };
    mxRender();
    matrizMsg(`"${name}" adicionado. Clique no nome para renomear.`, 'ok');
}

function removeMatrixTaxon() {
    if (!MX.kind) return;
    const min = MX.kind === 'distance' ? 3 : 2;
    if (MX.taxa.length <= min) { matrizMsg(`A matriz precisa de pelo menos ${min} táxons.`, 'warn'); return; }
    const at = MX.sel.row >= 0 ? MX.sel.row : MX.taxa.length - 1;
    pushMatrixUndo();
    const name = MX.taxa[at];
    MX.taxa.splice(at, 1);
    if (MX.kind === 'distance') {
        MX.dist.splice(at, 1);
        MX.dist.forEach(r => r.splice(at, 1));
        currentMatrix = { taxa: MX.taxa, matrix: MX.dist };
    } else {
        MX.chars.splice(at, 1);
    }
    MX.sel = { row: -1, col: -1 };
    mxRender();
    matrizMsg(`"${name.replace(/_/g, ' ')}" removido.`, 'ok');
}

function addMatrixCharacter() {
    if (MX.kind !== 'character') return;
    pushMatrixUndo();
    const at = MX.sel.col >= 0 ? MX.sel.col + 1 : MX.chars[0].length;
    MX.chars.forEach(r => r.splice(at, 0, '?'));
    MX.sel = { row: -1, col: at };
    mxRender();
}

function removeMatrixCharacter() {
    if (MX.kind !== 'character') return;
    if (MX.chars[0].length <= 1) { matrizMsg('A matriz precisa de pelo menos 1 caractere.', 'warn'); return; }
    const at = MX.sel.col >= 0 ? MX.sel.col : MX.chars[0].length - 1;
    pushMatrixUndo();
    MX.chars.forEach(r => r.splice(at, 1));
    MX.sel = { row: -1, col: -1 };
    mxRender();
}

function createEmptyMatrix() {
    if (_mxKindChoice === 'character') {
        const taxa = ['Taxon_1', 'Taxon_2', 'Taxon_3', 'Taxon_4'];
        mxSetCharacters(taxa, taxa.map(() => Array(10).fill('?')), 'nova matriz');
        MX.dataType = 'standard';
    } else {
        const taxa = ['Taxon_1', 'Taxon_2', 'Taxon_3', 'Taxon_4'];
        mxSetDistance(taxa, taxa.map(() => Array(4).fill(0)), { source: 'nova matriz' });
    }
    MX.editing = true;
    MX_CACHE = { text: null, distance: null, character: null };
    mxRemember(null);
    mxRender();
    matrizMsg('Matriz em branco criada. Edite os nomes e os valores direto na tabela.', 'ok');
}

function loadMatrizFile(file) {
    const r = new FileReader();
    r.onload = ev => {
        byId('matriz-input').value = ev.target.result;
        matrizMsg(`Arquivo "${file.name}" carregado. Escolha o tipo e clique em Gerar matriz.`, 'ok');
    };
    r.onerror = () => matrizMsg('Não foi possível ler o arquivo.', 'error');
    r.readAsText(file);
}

// ─── Gerar árvore a partir da matriz editada ─────────────────────────
function mxToText() {
    if (MX.kind === 'distance') {
        const names = MX.taxa.map(mxSafeName);
        const w = Math.max(10, ...names.map(s => s.length)) + 2;
        return MX.taxa.length + '\n' + names.map((t, i) => t.padEnd(w) + MX.dist[i].map(v => Number(v).toFixed(6)).join(' ')).join('\n') + '\n';
    }
    return MX.taxa.map((t, i) => '>' + mxSafeName(t) + '\n' + MX.chars[i].join('')).join('\n') + '\n';
}

function syncMatrixAndRecalculate() {
    if (!MX.kind) return;
    if (document.activeElement && document.activeElement.isContentEditable) document.activeElement.blur();
    if (MX.kind === 'distance') {
        const problems = mxValidateDistance(MX.taxa.map(mxSafeName), MX.dist);
        if (problems.length) { matrizMsg('Corrija antes de gerar a árvore: ' + problems.join(' '), 'error'); return; }
    } else if (new Set(MX.taxa.map(mxSafeName)).size !== MX.taxa.length) {
        matrizMsg('Corrija antes de gerar a árvore: há nomes de táxons repetidos.', 'error'); return;
    }
    const raw = byId('raw-input');
    // Distâncias que saíram de caracteres e não foram editadas: a árvore é
    // construída dos caracteres (Bayesiana, MP e ML precisam deles, e a lista
    // de caracteres, os passos e o "Ver na árvore" também)
    const fromChars = MX.kind === 'distance' && MX.srcChars && MX.srcChars.rows.length && !MX.undo.length;
    if (fromChars) {
        const sc = MX.srcChars;
        raw.value = sc.taxa.map((t, i) => '>' + mxSafeName(t) + '\n' + sc.rows[i].join('')).join('\n') + '\n';
        autoDetectMorphologicalModel();
        const dm = byId('distance-model');
        if (dm && MX.model && [...dm.options].some(o => o.value === MX.model)) dm.value = MX.model;
        matrizMsg('Gerando a árvore a partir dos caracteres desta matriz…', 'ok');
    } else {
        const text = mxToText();
        byId('matriz-input').value = text;
        raw.value = text;
        autoDetectMorphologicalModel();
        matrizMsg(MX.kind === 'distance'
            ? 'Gerando a árvore com a matriz de distâncias editada (Bayesiana, Parcimônia e ML precisam de caracteres: com distâncias, o método vira NJ).'
            : 'Gerando a árvore com a matriz editada…', 'ok');
    }
    switchView('workspace');
    buildPhylogeny();
}

// ─── Exportar ─────────────────────────────────────────────────────────
function exportMatrix(format) {
    if (!MX.kind) return alert('Nenhuma matriz disponível. Gere uma matriz primeiro.');
    const names = MX.taxa.map(mxSafeName);
    const n = names.length;
    let out = '', fn = '';
    if (MX.kind === 'distance') {
        const row = (i, sep) => MX.dist[i].map(v => Number(v).toFixed(6)).join(sep);
        if (format === 'csv') {
            out = ',' + names.join(',') + '\n' + names.map((t, i) => t + ',' + row(i, ',')).join('\n') + '\n';
            fn = 'matriz_distancias.csv';
        } else if (format === 'phylip') {
            out = mxToText();
            fn = 'matriz_distancias.phy';
        } else {
            const w = Math.max(...names.map(s => s.length)) + 2;
            out = '#NEXUS\n\nBEGIN TAXA;\n  DIMENSIONS NTAX=' + n + ';\n  TAXLABELS ' + names.join(' ') + ';\nEND;\n\n' +
                  'BEGIN DISTANCES;\n  DIMENSIONS NTAX=' + n + ';\n  FORMAT TRIANGLE=BOTH DIAGONAL LABELS;\n  MATRIX\n' +
                  names.map((t, i) => '    ' + t.padEnd(w) + row(i, ' ')).join('\n') + '\n  ;\nEND;\n';
            fn = 'matriz_distancias.nex';
        }
    } else {
        const L = MX.chars[0] ? MX.chars[0].length : 0;
        const seq = i => MX.chars[i].join('');
        if (format === 'fasta') {
            out = mxToText();
            fn = 'matriz_caracteres.fasta';
        } else if (format === 'phylip') {
            const w = Math.max(10, ...names.map(s => s.length)) + 2;
            out = n + ' ' + L + '\n' + names.map((t, i) => t.padEnd(w) + seq(i)).join('\n') + '\n';
            fn = 'matriz_caracteres.phy';
        } else if (format === 'xread') {
            // Matriz xread (Hennig86/NONA, lida também pelo WinClada) com os
            // nomes dos caracteres e dos estados no bloco cnames
            // (numeração a partir de 0; espaços viram '_').
            const w = Math.max(...names.map(s => s.length)) + 2;
            const cell = c => /^[0-9A-Za-z?\-]$/.test(c) ? c : '?';
            const tok = t => String(t).trim().replace(/[;{}\[\]']/g, '').replace(/\s+/g, '_') || '?';
            let head = '';
            if (MX.dataType === 'dna') head = 'nstates dna;\n';
            else if (MX.chars.flat().some(c => /[A-Za-z]/.test(c))) head = 'nstates 32;\n';
            out = head + 'xread\n' + L + ' ' + n + '\n' +
                  names.map((t, i) => t.padEnd(w) + MX.chars[i].map(cell).join('')).join('\n') + '\n;\n';
            if (MX.dataType !== 'dna' && chHasLabels()) {
                const items = [];
                for (let j = 0; j < Math.min(L, CH.list.length); j++) {
                    const c = CH.list[j] || {};
                    const st = (c.states || []).map(tok);
                    if (!(c.name || '').trim() && !(c.states || []).some(x => (x || '').trim())) continue;
                    items.push('{' + j + ' ' + tok((c.name || '').trim() || ('caractere ' + (j + 1))) + (st.length ? ' ' + st.join(' ') : '') + ';');
                }
                if (items.length) out += 'cnames\n' + items.join('\n') + '\n;\n';
            }
            out += 'proc /;\n';
            fn = 'matriz_caracteres.ss';
        } else {
            const w = Math.max(...names.map(s => s.length)) + 2;
            let fmt;
            if (MX.dataType === 'dna') {
                fmt = 'DATATYPE=DNA MISSING=? GAP=-';
            } else {
                const sym = Array.from(new Set(MX.chars.flat().filter(c => /[0-9A-Z]/i.test(c) && c !== '?'))).sort().join('');
                fmt = 'DATATYPE=STANDARD MISSING=? GAP=- SYMBOLS="' + (sym || '01') + '"';
            }
            // Nomes dos caracteres e dos estados (lista da aba Matriz)
            let labelsBlock = '';
            if (MX.dataType !== 'dna' && chHasLabels()) {
                const q = (t) => "'" + String(t).replace(/'/g, "''") + "'";
                const items = [];
                for (let j = 0; j < Math.min(L, CH.list.length); j++) {
                    const c = CH.list[j] || {};
                    const st = (c.states || []).map(x => q(x || '?'));
                    if (!(c.name || '').trim() && !st.length) continue;
                    items.push('    ' + (j + 1) + ' ' + q((c.name || '').trim() || ('caractere ' + (j + 1))) + (st.length ? ' / ' + st.join(' ') : ''));
                }
                if (items.length) labelsBlock = '  CHARSTATELABELS\n' + items.join(',\n') + '\n  ;\n';
            }
            out = '#NEXUS\n\nBEGIN DATA;\n  DIMENSIONS NTAX=' + n + ' NCHAR=' + L + ';\n  FORMAT ' + fmt + ';\n' + labelsBlock + '  MATRIX\n' +
                  names.map((t, i) => '    ' + t.padEnd(w) + seq(i)).join('\n') + '\n  ;\nEND;\n';
            fn = 'matriz_caracteres.nex';
        }
    }
    downloadTextFile(out, fn);
}

// ═══ Caracteres: lista, distribuição e mapeamento na árvore ═════════════
// CH.list: nomes e estados digitados/colados ou lidos do arquivo
// (NEXUS CHARSTATELABELS / xread cnames). CH.info: resumo calculado pelo
// servidor na última árvore (passos, CI, RI, estados observados).
const CH = {
    list: [],               // [{ name, states: [rótulo do estado 0, 1, ...] }]
    source: '',             // 'arquivo' | 'colada' | 'editada'
    info: null,             // data.characters da última árvore
    buildMatrix: null,      // data.char_matrix da última árvore
    tab: 'list',
    sort: 'index',
    open: false             // gaveta "Lista de caracteres" aberta
};
const CH_MAX_ROWS = 600;

function chHasLabels() {
    return CH.list.some(c => c && ((c.name || '').trim() || (c.states || []).some(x => (x || '').trim())));
}

function syncConsensusUI() {
    const maj = valOf('parsimony-consensus', 'strict') === 'majority';
    const cut = byId('majority-cutoff');
    if (cut) cut.hidden = !maj;
    const help = byId('consensus-helper');
    if (help) help.textContent = maj
        ? 'Maioria: clados presentes em mais da metade das árvores mais parcimoniosas (ou no mínimo indicado, em %). A frequência de cada clado aparece acima do ramo quando não há bootstrap.'
        : 'Após a busca, TBR sobre as árvores mais curtas guarda todas as de mesmo comprimento. O nº de árvores aparece em Estatísticas. Estrito: só clados presentes em todas.';
}

// Nomes/estados de um caractere, juntando a lista do usuário e o resumo do servidor
function chMergedInfo() {
    const base = CH.info || [];
    const n = Math.max(base.length, chMatrixData() ? chMatrixData().L : 0);
    const out = [];
    for (let j = 0; j < n; j++) {
        const b = base[j] || { index: j, states: [], state_labels: {} };
        const u = CH.list[j] || {};
        const labels = Object.assign({}, b.state_labels || {});
        (u.states || []).forEach((lab, k) => {
            const sym = k < 10 ? String(k) : String.fromCharCode(55 + k);
            if ((lab || '').trim()) labels[sym] = lab.trim(); else delete labels[sym];
        });
        out.push(Object.assign({}, b, { index: j, name: (u.name || '').trim() || b.name || '', state_labels: labels }));
    }
    return out;
}

// Matriz de caracteres disponível: a da aba Matriz (se for de caracteres)
// ou a usada na última árvore
function chMatrixData() {
    if (MX.kind === 'character' && MX.chars && MX.chars.length) {
        return { taxa: MX.taxa, rows: MX.chars, L: MX.chars[0].length, dna: MX.dataType === 'dna', source: 'matriz' };
    }
    // matriz de distâncias gerada aqui: usa os caracteres de origem, a não ser
    // que a árvore construída seja destes mesmos táxons (aí vale a da árvore,
    // que traz passos, CI e o "Ver na árvore")
    const bmSame = CH.buildMatrix && MX.srcChars && CH.buildMatrix.taxa &&
        CH.buildMatrix.taxa.length === MX.srcChars.taxa.length &&
        CH.buildMatrix.taxa.every((t, i) => t === MX.srcChars.taxa[i]);
    if (MX.kind === 'distance' && MX.srcChars && MX.srcChars.rows.length && !bmSame) {
        const sc = MX.srcChars;
        return { taxa: sc.taxa, rows: sc.rows, L: sc.rows[0].length,
                 dna: window.MyTreesEngine.looksNucleotide(sc.rows.map(r => r.join(''))), source: 'matriz' };
    }
    const bm = CH.buildMatrix;
    if (bm && bm.rows && bm.rows.length) {
        const rows = bm.rows.map(r => Array.isArray(r) ? r : String(r).split(''));
        const dna = window.MyTreesEngine.looksNucleotide(rows.map(r => r.join('')));
        return { taxa: bm.taxa, rows, L: rows[0].length, dna, source: 'árvore' };
    }
    return null;
}

// A matriz da aba mudou (outra matriz ou edição): o resumo da árvore só
// vale se ainda for a mesma matriz
function chInfoMatches(md) {
    if (!CH.info || !md) return false;
    if (md.source === 'árvore') return true;
    const bm = CH.buildMatrix;
    if (!bm || bm.taxa.length !== md.taxa.length || CH.info.length !== md.L) return false;
    const norm = (c) => String(c).toUpperCase().replace(/[{}()\[\]\s,\/]/g, '').split('').sort().join('');
    const cells = (r) => (Array.isArray(r) ? r : String(r).split('')).map(norm).join('|');
    return bm.taxa.every((t, i) => t === md.taxa[i]) &&
        bm.rows.every((r, i) => cells(r) === cells(md.rows[i]));
}

// Contagem de estados por coluna (no navegador; vale sem árvore)
function chColumnCounts(md, j) {
    const counts = {};
    let missing = 0, poly = 0;
    for (const row of md.rows) {
        let c = String(row[j] || '-').toUpperCase();
        if (md.dna && c === 'U') c = 'T';
        if (c.length > 1 || /[\[\]{}()\/&]/.test(c)) { poly++; continue; }
        if (MX_MISSING.has(c) || (md.dna && MX_AMBIG.has(c))) { missing++; continue; }
        counts[c] = (counts[c] || 0) + 1;
    }
    return { counts, missing, poly };
}

function onCharacterResults(data) {
    CH.info = Array.isArray(data.characters) ? data.characters : null;
    CH.buildMatrix = data.char_matrix || null;
    // Nomes lidos do arquivo pelo servidor entram na lista se ela estiver vazia
    if (CH.info && !chHasLabels() && CH.info.some(c => c.name || Object.keys(c.state_labels || {}).length)) {
        CH.list = CH.info.map(c => {
            const labels = [];
            Object.entries(c.state_labels || {}).forEach(([sym, lab]) => {
                const k = /^[0-9]$/.test(sym) ? +sym : sym.toUpperCase().charCodeAt(0) - 55;
                if (k >= 0) labels[k] = lab;
            });
            return { name: c.name || '', states: Array.from(labels, x => x || '') };
        });
        CH.source = 'arquivo';
    }
    const V = window.MyTreesViz;
    V.charsStale = false;
    V.charInfo = CH.info ? chMergedInfo() : null;
    if (V.characters && V.characters.mapChar >= (CH.info ? CH.info.length : 0)) V.characters.mapChar = -1;
    refreshCharMapSelect();
    updateCharTreeHelper();
    renderCharPanel();
}

function renderMpSummary(data) {
    const st = (data && data.stats) || {};
    const rowM = byId('div-mpt'), rowB = byId('div-bremer');
    if (rowM) {
        const n = st.mp_n_trees;
        rowM.style.display = n ? '' : 'none';
        if (n) {
            const L = st.parsimony_score;
            let t = `${n} ${n === 1 ? 'árvore' : 'árvores'} (L = ${L})`;
            if (n > 1) t += st.mp_consensus === 'majority'
                ? `; exibindo o consenso de maioria (≥ ${st.mp_majority_cutoff || 50}%)`
                : '; exibindo o consenso estrito';
            if (st.mp_pool_capped) t += '. Limite de 500 árvores atingido: pode haver mais';
            else if (st.mp_plateau_incomplete) t += '. A varredura das árvores de mesmo comprimento parou pelo tempo: pode haver mais';
            byId('stat-mpt').textContent = t;
            const btn = byId('btn-download-mpts');
            if (btn) btn.hidden = !(data.mp_trees && data.mp_trees.length);
        }
    }
    if (rowB) {
        const has = st.bremer_complete !== undefined;
        rowB.style.display = has ? '' : 'none';
        if (has) byId('stat-bremer').textContent = (st.bremer_complete
            ? `calculado em ${st.bremer_seconds} s`
            : `tempo esgotado (${st.bremer_seconds} s): valores são limites superiores; use "Completo" para refinar`) +
            '. Valores abaixo dos ramos.';
    }
}

function downloadMPTs() {
    const trees = (lastBuildData && lastBuildData.mp_trees) || [];
    if (!trees.length) return;
    const L = lastBuildData.stats && lastBuildData.stats.parsimony_score;
    const txt = `[MyTrees: ${trees.length} árvore(s) mais parcimoniosa(s), comprimento ${L}]\n` + trees.join('\n') + '\n';
    downloadTextFile(txt, 'arvores_mais_parcimoniosas.tre');
}

// ─── Árvore: marcas e coloração ───────────────────────────────────────
function refreshCharMapSelect() {
    const sel = byId('char-map-select');
    if (!sel) return;
    const V = window.MyTreesViz;
    const info = V.charInfo || [];
    const cur = V.characters ? V.characters.mapChar : -1;
    const canMap = V.tree && V.tree.metadata && Array.isArray(V.tree.metadata.states);
    const opts = ['<option value="-1">Nenhum</option>'];
    if (canMap) {
        info.forEach((c, j) => {
            if (!c.states || c.states.length < 2) return;     // constantes não têm o que colorir
            const nm = c.name ? ` ${c.name}` : '';
            opts.push(`<option value="${j}">${j + 1}.${escapeHtml(nm)}${c.informative ? '' : ' (não informativo)'}</option>`);
        });
    }
    sel.innerHTML = opts.join('');
    sel.value = String(cur);
    if (sel.value !== String(cur)) sel.value = '-1';
    sel.disabled = !canMap;
}

function updateCharTreeHelper() {
    const h = byId('char-tree-helper');
    if (!h) return;
    const V = window.MyTreesViz;
    if (isUnrootedView() && V.tree) {
        h.textContent = 'Desenho sem raiz: as mudanças de caracteres dependem da raiz (de qual estado para qual) e não aparecem aqui. ' +
            'Escolha outro desenho para vê-las; com o outgroup informado, a raiz tem sentido biológico.';
    } else if (V.hasCharacterMapping && V.hasCharacterMapping()) {
        const st = window.currentStats || {};
        h.textContent = 'Número acima da marca = caractere; abaixo = estado derivado. Passe o mouse para ver o nome.' +
            (st.character_states_stored === false ? ' Matriz grande: a coloração por caractere fica desativada.' : '');
    } else if (V.charsStale) {
        h.textContent = 'A árvore foi reenraizada aqui na tela: as mudanças de caracteres dependem da raiz e foram removidas. Informe o outgroup na barra lateral e construa a árvore de novo.';
    } else if (CH.info && window.currentStats && window.currentStats.characters_mapped === false) {
        h.textContent = 'Matriz grande demais para mapear os caracteres na árvore.';
    } else {
        h.textContent = 'Construa a árvore a partir de uma matriz de caracteres (servidor ligado) para ver as mudanças de estado. Os nomes vêm da lista de caracteres da aba Matriz.';
    }
    refreshCharMapSelect();
}

function rerootCharNote(msg) {
    updateCharTreeHelper();
    return window.MyTreesViz.charsStale && !window.MyTreesViz.hasCharacterMapping()
        ? msg + ' As mudanças de caracteres foram removidas (dependem da raiz).' : msg;
}

function updateCharDisplay() {
    pushUndoCoalesced('chars');
    const V = window.MyTreesViz;
    V.characters = Object.assign({}, V.characters || {}, {
        show: checked('toggle-char-marks', false),
        ambiguous: checked('toggle-char-ambiguous', false),
        numbers: checked('toggle-char-numbers', true),
        states: checked('toggle-char-states', true),
        mapChar: parseInt(valOf('char-map-select', '-1'), 10)
    });
    if ((V.characters.show || V.characters.mapChar >= 0) && isUnrootedView()) {
        showTreeHint('No desenho sem raiz as mudanças de caracteres não aparecem: escolha outro desenho.');
    } else if (V.characters.show && !(V.hasCharacterMapping && V.hasCharacterMapping())) {
        showTreeHint(V.charsStale ? 'Reconstrua a árvore para recalcular as mudanças (a raiz foi alterada).'
            : 'Esta árvore não tem caracteres mapeados. Construa a partir de uma matriz de caracteres.');
    }
    scheduleRender();
}

// Abre a árvore colorida por um caractere (botão da lista/distribuição)
function mapCharacterOnTree(j) {
    const V = window.MyTreesViz;
    if (!V.tree || !V.tree.metadata || !Array.isArray(V.tree.metadata.states)) {
        const msg = 'Para ver o caractere na árvore, construa a árvore com esta matriz (botão "Gerar árvore com esta matriz", servidor ligado).';
        matrizMsg(msg, 'warn');
        const sub = byId('ch-sub');
        if (CH.open && sub) { sub.textContent = msg; sub.classList.add('ch-warn'); setTimeout(() => sub.classList.remove('ch-warn'), 4000); }
        return;
    }
    V.characters = Object.assign({}, V.characters || {}, { mapChar: j });
    syncControlsFromViz();
    switchView('workspace', document.querySelector('.view-tab[data-view="workspace"]'));
    scheduleRender();
}

// ─── Aba Matriz: painel de caracteres ─────────────────────────────────
/** Abre/fecha a gaveta "Lista de caracteres" sobre a matriz. */
function toggleCharPanel(force) {
    CH.open = force !== undefined ? !!force : !CH.open;
    renderCharPanel();
    if (CH.open) {
        const first = document.querySelector('#ch-panel .ch-tabs button.active');
        if (first) first.focus();
    } else {
        const btn = byId('btn-char-list');
        if (btn && !btn.disabled) btn.focus();
    }
}
document.addEventListener('keydown', (e) => {
    if (e.key === 'Escape' && CH.open) toggleCharPanel(false);
});

function setCharTab(tab) {
    CH.tab = tab;
    document.querySelectorAll('.ch-tabs button').forEach(b => {
        const on = b.dataset.chtab === tab;
        b.classList.toggle('active', on);
        b.setAttribute('aria-selected', on ? 'true' : 'false');
    });
    renderCharPanel();
}

function toggleCharImport(force) {
    const box = byId('ch-import');
    if (!box) return;
    box.hidden = force !== undefined ? !force : !box.hidden;
    if (!box.hidden) byId('ch-import-text').focus();
}

async function importCharList() {
    const text = (byId('ch-import-text').value || '').trim();
    const msg = byId('ch-import-msg');
    if (!text) { msg.textContent = 'Cole a lista primeiro.'; return; }
    if (!serverActive) await checkServerConnection();
    if (!serverActive) { msg.textContent = 'A leitura da lista precisa do servidor ligado.'; return; }
    try {
        const r = await fetch(`${API_URL}/parse_characters`, {
            method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify({ text })
        });
        const d = await r.json();
        if (!r.ok) throw new Error(d.error || 'erro');
        const list = d.characters || [];
        if (!list.length) { msg.textContent = 'Nenhum caractere reconhecido. Use uma linha por caractere: "1. Nome: 0 estado; 1 estado".'; return; }
        CH.list = list.map(c => ({ name: c.name || '', states: (c.states || []).slice() }));
        CH.source = 'colada';
        const md = chMatrixData();
        msg.textContent = `${list.length} caractere(s) lido(s)` + (md && md.L !== list.length ? `; a matriz tem ${md.L}.` : '.');
        chApplyLabels();
    } catch (e) {
        msg.textContent = 'Não foi possível ler a lista: ' + e.message;
    }
}

function exportCharList() {
    const md = chMatrixData();
    const n = Math.max(CH.list.length, md ? md.L : 0);
    if (!n) return alert('Não há caracteres para exportar.');
    const info = chMergedInfo();
    const lines = [];
    for (let j = 0; j < n; j++) {
        const u = CH.list[j] || {};
        const states = (u.states || []).map((lab, k) => `(${k < 10 ? k : String.fromCharCode(55 + k)}) ${lab}`).filter(x => !/\)\s*$/.test(x));
        const c = info[j] || {};
        const stat = c.steps !== undefined && CH.info ? `  [passos ${c.steps}; CI ${c.ci ?? '–'}; RI ${c.ri ?? '–'}]` : '';
        lines.push(`${j + 1}. ${(u.name || c.name || '').trim() || 'Caractere ' + (j + 1)}: ${states.join('; ')}${stat}`);
    }
    downloadTextFile(lines.join('\n') + '\n', 'lista_de_caracteres.txt');
}

// Nomes alterados: atualiza a árvore (dicas e legenda) e os painéis
function chApplyLabels() {
    const V = window.MyTreesViz;
    if (CH.info) V.charInfo = chMergedInfo();
    refreshCharMapSelect();
    renderCharPanel();
    if (V.tree) scheduleRender();
}

function chEditName(j, value) {
    while (CH.list.length <= j) CH.list.push({ name: '', states: [] });
    CH.list[j].name = value;
    CH.source = 'editada';
    chApplyLabelsSoon();
}
function chEditStates(j, value) {
    while (CH.list.length <= j) CH.list.push({ name: '', states: [] });
    // "ausente; presente" → rótulos dos estados 0, 1, ...
    CH.list[j].states = value.split(/\s*;\s*/).map(s => s.replace(/^\(?[0-9A-Z]\)\s*/i, '').trim());
    while (CH.list[j].states.length && !CH.list[j].states[CH.list[j].states.length - 1]) CH.list[j].states.pop();
    CH.source = 'editada';
    chApplyLabelsSoon();
}
let _chTimer = null;
function chApplyLabelsSoon() {
    clearTimeout(_chTimer);
    _chTimer = setTimeout(() => {
        const V = window.MyTreesViz;
        if (CH.info) V.charInfo = chMergedInfo();
        refreshCharMapSelect();
        if (V.tree) scheduleRender();
    }, 300);
}

// Lê nomes de caracteres do arquivo (NEXUS/xread) sem calcular a árvore
async function chAutoLabels(text) {
    if (!text || !serverActive || (chHasLabels() && CH.source !== 'arquivo')) return;
    try {
        const r = await fetch(`${API_URL}/inspect_matrix`, {
            method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify({ text })
        });
        const d = await r.json();
        chTakeFileLabels(d.characters);
    } catch (e) { /* sem servidor: a lista pode ser colada depois */ }
}
function chTakeFileLabels(list) {
    if (!Array.isArray(list) || !list.length) return;
    if (chHasLabels() && CH.source !== 'arquivo') return;     // não sobrescreve o que foi digitado
    CH.list = list.map(c => ({ name: c.name || '', states: (c.states || []).slice() }));
    CH.source = 'arquivo';
    chApplyLabels();
}

function chStateChip(sym, count, md, labels) {
    const lab = labels && labels[sym] ? labels[sym] : '';
    const color = window.MyTreesViz.stateColor(sym);
    return `<span class="ch-chip" title="${escapeHtml(sym + (lab ? ' = ' + lab : '') + ': ' + count + ' táxon(s)')}"><i style="background:${color}"></i>${escapeHtml(sym)}:<b>${count}</b></span>`;
}

/** Gaveta aberta sem matriz de caracteres: explica e mostra a lista já colada. */
function renderCharPanelNoMatrix() {
    const n = CH.list.length;
    byId('ch-sub').textContent = n ? `${n} caracteres na lista · sem matriz de caracteres carregada` : 'Sem matriz de caracteres carregada';
    const names = CH.list.slice(0, CH_MAX_ROWS).map((c, j) =>
        `<tr><td class="num">${j + 1}</td><td>${escapeHtml(c.name || '')}</td><td>${escapeHtml((c.states || []).join('; '))}</td></tr>`).join('');
    byId('ch-body').innerHTML =
        '<p class="ch-note">A lista se apoia numa <b>matriz de caracteres</b>, e a aba mostra agora uma matriz de distâncias (ou nenhuma). ' +
        'Para ver estados, contagens e CI por caractere: na barra lateral, escolha <b>Tipo de matriz: Caracteres</b> e clique em <b>Gerar matriz</b>, ' +
        'ou construa uma árvore a partir de uma matriz de caracteres. Você já pode usar <b>Colar lista</b>: os nomes ficam guardados e são aplicados quando a matriz for carregada.</p>' +
        (n ? '<div class="ch-table-wrap" style="margin-top:10px"><table class="ch-table"><thead><tr><th class="num">Nº</th><th>Caractere</th><th>Estados</th></tr></thead><tbody>' + names + '</tbody></table></div>' : '');
}

function renderCharPanel() {
    const panel = byId('ch-panel');
    if (!panel) return;
    const md = chMatrixData();
    const btn = byId('btn-char-list');
    panel.hidden = !CH.open;
    if (btn) {
        btn.disabled = false;                 // a lista pode ser colada antes da matriz
        btn.classList.toggle('active', CH.open);
        btn.setAttribute('aria-expanded', CH.open ? 'true' : 'false');
    }
    if (!CH.open) return;
    if (!md) { renderCharPanelNoMatrix(); return; }
    const useInfo = chInfoMatches(md);
    const info = useInfo ? chMergedInfo() : [];
    const sub = byId('ch-sub');
    const nNamed = CH.list.filter(c => c && (c.name || '').trim()).length;
    sub.textContent = `${md.L} caracteres` + (md.source === 'árvore' ? ' · matriz da última árvore' : '') +
        (nNamed ? ` · ${nNamed} com nome` : ' · sem nomes (cole a lista ou digite abaixo)') +
        (useInfo ? ' · passos, CI e RI na árvore atual' : (CH.info ? ' · construa a árvore com esta matriz para ver passos e CI' : ''));
    if (CH.tab === 'dist') renderCharDistribution(md, info, useInfo);
    else renderCharList(md, info, useInfo);
}

function renderCharList(md, info, useInfo) {
    const body = byId('ch-body');
    if (md.dna) {
        body.innerHTML = '<p class="ch-note">Sequências de DNA/RNA: cada sítio é um caractere com estados A, C, G e T, então não há lista de nomes. Veja a aba <b>Distribuição</b>.</p>';
        return;
    }
    const n = Math.min(md.L, CH_MAX_ROWS);
    let html = '<div class="ch-table-wrap"><table class="ch-table"><thead><tr>' +
        '<th class="num">Nº</th><th>Caractere</th><th>Estados (0; 1; 2...)</th><th>Na matriz</th>' +
        (useInfo ? '<th class="num" title="Passos na árvore / mínimo possível">Passos</th><th class="num">CI</th><th class="num">RI</th>' : '') +
        '<th></th></tr></thead><tbody>';
    for (let j = 0; j < n; j++) {
        const u = CH.list[j] || {};
        const c = info[j] || {};
        const { counts, missing, poly } = chColumnCounts(md, j);
        const syms = Object.keys(counts).sort();
        const labels = useInfo ? c.state_labels : null;
        const chips = syms.map(s => chStateChip(s, counts[s], md, labels)).join('') +
            (poly ? `<span class="ch-chip poly" title="Polimórfico/incerto">poli:<b>${poly}</b></span>` : '') +
            (missing ? `<span class="ch-chip miss" title="Dado ausente ou inaplicável">?:<b>${missing}</b></span>` : '');
        const statesVal = (u.states || []).join('; ');
        const homo = useInfo && c.ci !== null && c.ci !== undefined && c.ci < 1;
        html += `<tr${!syms.length || syms.length + (poly ? 1 : 0) < 2 ? ' class="const"' : ''}>` +
            `<td class="num">${j + 1}</td>` +
            `<td><input class="ch-in" value="${escapeHtml(u.name || '')}" placeholder="Nome do caractere" aria-label="Nome do caractere ${j + 1}" oninput="chEditName(${j}, this.value)"></td>` +
            `<td><input class="ch-in" value="${escapeHtml(statesVal)}" placeholder="ex.: ausente; presente" aria-label="Estados do caractere ${j + 1}" oninput="chEditStates(${j}, this.value)"></td>` +
            `<td class="ch-chips">${chips}</td>` +
            (useInfo ? `<td class="num">${c.steps ?? '–'}<span class="ch-min">/${c.min_steps ?? '–'}</span></td>` +
                `<td class="num${homo ? ' homo' : ''}">${c.ci ?? '–'}</td><td class="num">${c.ri ?? '–'}</td>` : '') +
            `<td>${syms.length > 1 ? `<button type="button" class="btn btn-secondary btn-sm ch-map-btn" onclick="mapCharacterOnTree(${j})" title="${useInfo ? 'Colorir a árvore pelos estados deste caractere' : 'Construa a árvore com esta matriz para ver o caractere nela'}">Ver na árvore</button>` : ''}</td>` +
            '</tr>';
    }
    html += '</tbody></table></div>';
    if (md.L > n) html += `<p class="ch-note">Mostrando ${n} de ${md.L} caracteres.</p>`;
    body.innerHTML = html;
}

function renderCharDistribution(md, info, useInfo) {
    const body = byId('ch-body');
    const n = md.L;
    const rows = [];
    let constant = 0, uninf = 0, informative = 0, homo = 0;
    const ciBins = [0, 0, 0, 0, 0];                 // [0–.2) [.2–.4) [.4–.6) [.6–.8) [.8–1]
    for (let j = 0; j < n; j++) {
        const cc = chColumnCounts(md, j);
        const syms = Object.keys(cc.counts);
        const c = info[j] || {};
        const nInf = syms.filter(s => cc.counts[s] >= 2).length;
        if (syms.length + (cc.poly ? 1 : 0) < 2) constant++;
        else if (nInf >= 2 || (useInfo && c.informative)) informative++;
        else uninf++;
        if (useInfo && c.ci !== null && c.ci !== undefined && syms.length > 1) {
            if (c.ci < 1) homo++;
            ciBins[Math.min(4, Math.floor(c.ci * 5))]++;
        }
        rows.push({ j, cc, syms, c });
    }
    if (CH.sort === 'ci' && useInfo) rows.sort((a, b) => (a.c.ci ?? 2) - (b.c.ci ?? 2) || a.j - b.j);
    else if (CH.sort === 'states') rows.sort((a, b) => b.syms.length - a.syms.length || a.j - b.j);
    else if (CH.sort === 'missing') rows.sort((a, b) => b.cc.missing - a.cc.missing || a.j - b.j);

    const total = md.taxa.length;
    const summary = [['Constantes', constant], ['Variáveis não informativos', uninf], ['Parcimônia-informativos', informative]];
    if (useInfo) summary.push(['Homoplásticos (CI < 1)', homo, homo ? 'warn' : '']);
    let html = '<div class="ch-dist-top">' + summary.map(([k, v, cls]) =>
        `<div class="mx-stat${cls ? ' ' + cls : ''}"><span class="mx-stat-label">${k}</span><span class="mx-stat-value">${v}</span></div>`).join('');
    if (useInfo) {
        const mx = Math.max(1, ...ciBins);
        html += '<div class="ch-ci-hist" title="Quantos caracteres variáveis caem em cada faixa de CI"><span class="mx-stat-label">Distribuição do CI</span><div class="ch-hist-bars">' +
            ciBins.map((v, i) => `<div class="ch-hist-col"><div class="ch-hist-bar" style="height:${Math.round(36 * v / mx)}px" title="${v} caractere(s)"></div><span>${(i / 5).toFixed(1)}</span></div>`).join('') +
            '</div></div>';
    }
    html += '</div>';
    html += `<div class="ch-dist-tools"><label for="ch-sort">Ordenar</label><select id="ch-sort" onchange="CH.sort=this.value; renderCharPanel()">` +
        [['index', 'Nº do caractere'], ['ci', 'CI (menor primeiro)'], ['states', 'Nº de estados'], ['missing', 'Dados ausentes']]
            .filter(([v]) => v !== 'ci' || useInfo)
            .map(([v, l]) => `<option value="${v}"${CH.sort === v ? ' selected' : ''}>${l}</option>`).join('') +
        '</select><span class="ch-note">Cada barra mostra quantos táxons têm cada estado.</span></div>';
    html += '<div class="ch-dist">';
    const shown = rows.slice(0, CH_MAX_ROWS);
    for (const r of shown) {
        const labels = r.c.state_labels || {};
        const name = r.c.name || (CH.list[r.j] && CH.list[r.j].name) || '';
        const segs = r.syms.sort().map(s => {
            const lab = labels[s] ? ` = ${labels[s]}` : '';
            return `<span style="flex:${r.cc.counts[s]};background:${window.MyTreesViz.stateColor(s)}" title="${escapeHtml(s + lab)}: ${r.cc.counts[s]} de ${total}">${r.cc.counts[s] / total > 0.12 ? escapeHtml(s) : ''}</span>`;
        });
        if (r.cc.poly) segs.push(`<span class="seg-poly" style="flex:${r.cc.poly}" title="Polimórfico/incerto: ${r.cc.poly}"></span>`);
        if (r.cc.missing) segs.push(`<span class="seg-miss" style="flex:${r.cc.missing}" title="Ausente/inaplicável: ${r.cc.missing}"></span>`);
        const ci = useInfo && r.c.ci !== null && r.c.ci !== undefined && r.syms.length > 1 ? r.c.ci : null;
        html += `<div class="ch-dist-row">` +
            `<span class="ch-dist-name" title="${escapeHtml((r.j + 1) + '. ' + name)}"><b>${r.j + 1}</b> ${escapeHtml(name)}</span>` +
            `<span class="ch-dist-bar">${segs.join('')}</span>` +
            (useInfo ? `<span class="ch-dist-ci" title="Índice de consistência na árvore">${ci !== null ? `<span class="ch-ci-bar"><span style="width:${Math.round(ci * 100)}%"></span></span>${ci.toFixed(2)}` : ''}</span>` : '') +
            (r.syms.length > 1 ? `<button type="button" class="ch-link" onclick="mapCharacterOnTree(${r.j})" title="Ver na árvore">árvore</button>` : '<span></span>') +
            '</div>';
    }
    html += '</div>';
    if (rows.length > shown.length) html += `<p class="ch-note">Mostrando ${shown.length} de ${rows.length} caracteres.</p>`;
    body.innerHTML = html;
}

// ─── IA: caracteres e sinapomorfias da árvore atual ───────────────────
function chAIContext() {
    const V = window.MyTreesViz;
    if (!CH.info) return { characters: null, clades: null };
    const characters = chMergedInfo().map(c => ({
        index: c.index, name: c.name, states: c.states, state_labels: c.state_labels,
        steps: c.steps, ci: c.ci, informative: c.informative
    }));
    const clades = [];
    // as sinapomorfias dependem da raiz: sem raiz, só a lista de caracteres
    if (V.tree && V.hasCharacterMapping() && !isUnrootedView()) {
        (function walk(n) {
            if (!n.children.length) return;
            if (n.parent) {
                const members = [];
                (function c(x) { if (!x.children.length) { if (x.name) members.push(x.name); } else x.children.forEach(c); })(n);
                const m = n.metadata || {};
                clades.push({
                    members, bremer: m.bremer ?? null, support: m.support ?? null, freq: m.mpt_freq ?? null,
                    changes: (m.synapomorphies || []).filter(s => s.u).map(s => ({ c: s.c, f: s.f, t: s.t, h: s.h }))
                });
            }
            n.children.forEach(walk);
        })(V.tree);
        clades.sort((a, b) => b.members.length - a.members.length);
    }
    return { characters, clades };
}

function updateNewickOnlyStats(tree) {
    const stats = window.MyTreesEngine.treeStats(tree);
    
    byId('output-newick-text').value = treeNewick();
    byId('stat-taxa-count').textContent = stats.n_taxa;
    byId('stat-total-bl').textContent = stats.total_branch_length.toFixed(4);
    byId('stat-tree-depth').textContent = stats.tree_depth;
    byId('stat-run-method').textContent = 'Newick (direto)';
    byId('stat-mean-dist').textContent = stats.mean_branch_length.toFixed(4);
    byId('stat-triangle-violations').textContent = '0';
    
    ['div-parsimony', 'div-consistency', 'div-retention', 'div-likelihood', 'div-mpt', 'div-bremer'].forEach(id => {
        const e = byId(id); if (e) e.style.display = 'none';
    });
    byId('base-freq-visualizer').innerHTML = '<span class="muted-note">Uma árvore Newick não traz sequências, então não há composição de bases.</span>';
    renderBranchSupport();
    onCharacterResults({});
    mxShowEmpty('Uma árvore Newick pronta não traz matriz. Cole as sequências na barra lateral para gerar uma.');
}

function updatePostCalculatedStats() {
    // a topologia mudou (reenraizamento): atualiza os cartões
    updateCharTreeHelper();
    if (window.MyTreesViz.tree) {
        const stats = window.MyTreesEngine.treeStats(window.MyTreesViz.tree);
        byId('stat-total-bl').textContent = stats.total_branch_length.toFixed(4);
        byId('stat-tree-depth').textContent = stats.tree_depth;
        byId('output-newick-text').value = treeNewick();
    }
}

// ─── Exportação ───────────────────────────────────────────────────────
function showExportModal() {
    if (!window.MyTreesViz.tree) {
        alert('Construa uma árvore antes de exportar.');
        return;
    }
    byId('export-modal').style.display = 'flex';
}

function closeExportModal() {
    byId('export-modal').style.display = 'none';
}

function showDocs() { byId('docs-overlay').style.display = 'flex'; }
function closeDocs() { byId('docs-overlay').style.display = 'none'; }
document.addEventListener('keydown', (e) => {
    if (e.key === 'Escape') closeDocs();
});

function copyNewickText() {
    const txt = byId('output-newick-text');
    txt.select();
    document.execCommand('copy');
    alert('Copiado para a área de transferência!');
}

// SVG, PNG, Newick, NEXUS e matriz
function downloadTextFile(text, filename) {
    const blob = new Blob([text], { type: 'text/plain;charset=utf-8' });
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url; a.download = filename;
    document.body.appendChild(a); a.click(); document.body.removeChild(a);
    URL.revokeObjectURL(url);
}
function exportNewickFile() {
    if (!window.MyTreesViz.tree) return alert('Construa uma árvore antes de exportar.');
    downloadTextFile(treeNewick(), 'arvore_mytrees.nwk');
}
function exportNexusTree() {
    if (!window.MyTreesViz.tree) return alert('Construa uma árvore antes de exportar.');
    const taxa = (lastBuildData && lastBuildData.taxa) || [];
    let nex = '#NEXUS\n\n';
    if (taxa.length) {
        nex += 'BEGIN TAXA;\n  DIMENSIONS NTAX=' + taxa.length + ';\n  TAXLABELS ' +
               taxa.map(t => t.replace(/\s+/g, '_')).join(' ') + ';\nEND;\n\n';
    }
    nex += 'BEGIN TREES;\n  TREE tree1 = ' + (isUnrootedView() ? '[&U] ' : '[&R] ') + treeNewick() + '\nEND;\n';
    downloadTextFile(nex, 'arvore_mytrees.nex');
}
function exportPNG() {
    const svg = byId('tree-svg');
    if (!svg || !window.MyTreesViz.tree) return alert('Construa uma árvore antes de exportar.');
    const w = svg.clientWidth || 1000, h = svg.clientHeight || 700;
    const sel = window.MyTreesViz.selectedNode;
    window.MyTreesViz.selectedNode = null;
    window.MyTreesViz.render(svg);
    const data = new XMLSerializer().serializeToString(svg);
    window.MyTreesViz.selectedNode = sel;
    window.MyTreesViz.render(svg);
    const img = new Image();
    img.onload = function () {
        const scale = 2;
        const canvas = document.createElement('canvas');
        canvas.width = w * scale; canvas.height = h * scale;
        const ctx = canvas.getContext('2d');
        ctx.scale(scale, scale);
        ctx.fillStyle = window.MyTreesViz.backgroundColor || '#ffffff';
        ctx.fillRect(0, 0, w, h);
        ctx.drawImage(img, 0, 0, w, h);
        const a = document.createElement('a');
        a.download = 'arvore_mytrees.png';
        a.href = canvas.toDataURL('image/png');
        a.click();
    };
    img.onerror = function () { alert('Falha ao gerar o PNG.'); };
    img.src = 'data:image/svg+xml;base64,' + btoa(unescape(encodeURIComponent(data)));
}
function downloadSVGTree() {
    const svg = byId('tree-svg');
    if (!svg) return;
    
    // exporta sem a seleção
    const originalSelection = window.MyTreesViz.selectedNode;
    window.MyTreesViz.selectedNode = null;
    window.MyTreesViz.render(svg);

    const serializer = new XMLSerializer();
    let source = serializer.serializeToString(svg);

    // garante o namespace sem duplicar o atributo
    if (!/^<svg[^>]*\sxmlns="http:\/\/www\.w3\.org\/2000\/svg"/.test(source)) {
        source = source.replace(/^<svg/, '<svg xmlns="http://www.w3.org/2000/svg"');
    }

    source = '<?xml version="1.0" encoding="utf-8"?>\n' + source;

    const url = 'data:image/svg+xml;charset=utf-8,' + encodeURIComponent(source);
    const downloadLink = document.createElement('a');
    downloadLink.href = url;
    downloadLink.download = 'arvore_mytrees.svg';
    document.body.appendChild(downloadLink);
    downloadLink.click();
    document.body.removeChild(downloadLink);

    window.MyTreesViz.selectedNode = originalSelection;
    window.MyTreesViz.render(svg);
}

// prepara a área de trabalho depois do login
let appBootstrapped = false;
function startWorkspace() {
    if (appBootstrapped) return;
    appBootstrapped = true;
    checkServerConnection();
}

// confere a sessão: abre a aplicação ou mostra o login
window.addEventListener('load', () => {
    window.MyTreesAuth.init({
        onAuthenticated: startWorkspace
    });
});

// ─── Abas (Matriz / Árvore / Estatísticas / IA) ───────────────────────
function switchView(view, btn) {
    const views = ['workspace', 'matriz', 'estatisticas', 'ia'];
    views.forEach(v => document.body.classList.remove('view-' + v));
    document.body.classList.add('view-' + view);
    document.querySelectorAll('.view-tab').forEach(t => t.classList.toggle('active', t.dataset.view === view));
    if (view !== 'workspace') closeCustomPanel();
    if (view === 'workspace') {
        const svg = byId('tree-svg');
        if (svg && window.MyTreesViz.tree) window.MyTreesViz.render(svg);
    }
}

// ─── Painel de personalização ─────────────────────────────────────────
// encaixado ao lado da árvore, sem cobrir os nomes das pontas
function toggleCustomPanel() {
    const panel = document.querySelector('.properties-panel');
    if (!panel) return;
    if (panel.classList.contains('open')) { closeCustomPanel(); return; }
    panel.classList.add('open');
    document.querySelector('main').classList.add('custom-open');
    const btn = byId('custom-toggle-btn');
    if (btn) btn.classList.add('active');
    scheduleRender();
}
function closeCustomPanel() {
    const panel = document.querySelector('.properties-panel');
    if (panel) panel.classList.remove('open');
    const main = document.querySelector('main');
    if (main) main.classList.remove('custom-open');
    const btn = byId('custom-toggle-btn');
    if (btn) btn.classList.remove('active');
    scheduleRender();
}

// ─── Cor de fundo (vai também para o SVG exportado) ───────────────────
function setBackgroundColor(color) {
    pushUndoCoalesced('bg');
    window.MyTreesViz.backgroundColor = color;
    const ws = byId('canvas-area');
    if (ws) ws.style.background = color;
    scheduleRender();
}

// Restaura todo o estilo (ramos, rótulos, marcadores, fundo, escala).
// A topologia escolhida e as edições da árvore são mantidas.
function resetCustomization() {
    if (!window.MyTreesViz.tree) return;
    pushUndo();
    window.MyTreesViz.resetStyle();
    const ws = byId('canvas-area'); if (ws) ws.style.background = '';
    syncControlsFromViz();
    scheduleRender();
}

// Árvore nova: zera o histórico e devolve os controles ao estado atual
function onNewTreeLoaded() {
    const tv = byId('tree-values-panel'); if (tv) tv.hidden = true;
    undoStack.length = 0;
    _undoCoalesceKey = null;
    updateUndoBtn();
    syncControlsFromViz();
    refreshSelectionPanel(null);
}

window.addEventListener('resize', scheduleRender);

// Ctrl + roda do mouse = zoom (como no FigTree)
document.addEventListener('DOMContentLoaded', () => {
    const area = byId('canvas-area');
    if (!area) return;
    area.addEventListener('wheel', (e) => {
        if (!(e.ctrlKey || e.metaKey) || !window.MyTreesViz.tree) return;
        e.preventDefault();
        zoomTree(e.deltaY < 0 ? 0.1 : -0.1);
    }, { passive: false });
});

// ─── Desfazer (Ctrl+Z e botão) ────────────────────────────────────────
const undoStack = [];
let _undoCoalesceKey = null, _undoCoalesceTime = 0;
function pushUndo() {
    if (!window.MyTreesViz.tree) return;
    _undoCoalesceKey = null;   // a discrete action ends any coalescing chain
    undoStack.push(window.MyTreesViz.snapshot());
    if (undoStack.length > 60) undoStack.shift();
    updateUndoBtn();
}
// controles contínuos (cor, sliders): um único Desfazer por interação
function pushUndoCoalesced(key) {
    const now = Date.now();
    if (key && key === _undoCoalesceKey && (now - _undoCoalesceTime) < 1500) {
        _undoCoalesceTime = now;
        return;
    }
    _undoCoalesceTime = now;
    if (!window.MyTreesViz.tree) return;
    undoStack.push(window.MyTreesViz.snapshot());
    if (undoStack.length > 60) undoStack.shift();
    updateUndoBtn();
    _undoCoalesceKey = key;
}
function updateUndoBtn() {
    const b = byId('undo-btn');
    if (b) b.disabled = undoStack.length === 0;
}
function undoLastChange() {
    if (undoStack.length === 0) return;
    window.MyTreesViz.restore(undoStack.pop());
    const svg = byId('tree-svg');
    if (svg) window.MyTreesViz.render(svg);
    syncControlsFromViz();
    updateUndoBtn();
}
// Copia o estado do motor para TODOS os controles (após Desfazer,
// Restaurar padrão, Estilo FigTree ou árvore nova)
function syncControlsFromViz() {
    const V = window.MyTreesViz, c = V.labelsConfig;
    const setC = (id, v) => { const e = byId(id); if (e) e.checked = !!v; };
    const hex = (v, fb) => /^#[0-9a-f]{6}$/i.test(v || '') ? v : fb;

    setValue('scale-x', V.widthScale); setValue('scale-y', V.heightScale);
    setValue('bg-color', hex(V.backgroundColor, '#ffffff'));
    setValue('all-branch-color', hex(V.defaultBranchColor, '#111111'));
    setValue('all-branch-width', V.defaultBranchWidth);
    setValue('root-stem', V.rootStemLength);

    setC('toggle-taxa', c.showTaxa);
    setValue('taxa-font', c.taxaFont); setValue('taxa-color', hex(c.taxaColor, '#111111')); setValue('taxa-size', c.taxaSize);
    setC('toggle-align-tips', V.alignTipLabels); setC('toggle-guide-lines', V.showGuideLines);
    setC('toggle-italic-taxa', V.italicTaxa); setC('toggle-clean-taxa', V.cleanTaxaNames);
    setC('toggle-node-dots', V.showNodeDots);
    setC('toggle-bootstrap', c.showBootstrap);
    setValue('bootstrap-size', c.bootstrapSize); setValue('bootstrap-color', hex(c.bootstrapColor, '#111111'));
    setC('toggle-branch-len', c.showBranchLength);
    setValue('branch-len-size', c.branchLengthSize); setValue('branch-len-color', hex(c.branchLengthColor, '#555555'));
    setC('toggle-bremer', c.showBremer !== false);
    setValue('bremer-size', c.bremerSize || 10); setValue('bremer-color', hex(c.bremerColor, '#9a4a16'));
    const ch = V.characters || {};
    setC('toggle-char-marks', ch.show); setC('toggle-char-ambiguous', ch.ambiguous);
    setC('toggle-char-numbers', ch.numbers !== false); setC('toggle-char-states', ch.states !== false);
    setValue('char-map-select', String(ch.mapChar !== undefined ? ch.mapChar : -1));

    setC('toggle-tips', V.tipMarkers.show); setValue('tip-shape', V.tipMarkers.shape);
    setValue('tip-color', hex(V.tipMarkers.color, '#111111')); setValue('tip-size', V.tipMarkers.size);
    setC('toggle-scalebar', V.showScaleBar);

    const ws = byId('canvas-area');
    if (ws) ws.style.background = (V.backgroundColor && V.backgroundColor !== '#ffffff') ? V.backgroundColor : '';
    syncLayoutButtons();
    refreshSelectionPanel(V.selectedNode);
}

function syncLayoutButtons() {
    const ids = {
        'rectangular-phylogram': 'btn-layout-rect-phy',
        'rectangular-cladogram': 'btn-layout-rect-clad',
        'slanted-cladogram': 'btn-layout-slanted-clad',
        'circular-phylogram': 'btn-layout-circ-phy',
        'circular-cladogram': 'btn-layout-circ-clad',
        'radial': 'btn-layout-radial'
    };
    Object.values(ids).forEach(id => { const b = byId(id); if (b) b.classList.remove('active'); });
    const b = byId(ids[window.MyTreesViz.layout]);
    if (b) b.classList.add('active');
}
document.addEventListener('keydown', (e) => {
    if ((e.ctrlKey || e.metaKey) && (e.key === 'z' || e.key === 'Z')) {
        const tag = (e.target.tagName || '').toLowerCase();
        if (tag === 'input' || tag === 'textarea') return;
        e.preventDefault();
        undoLastChange();
    }
});
function zoomTree(amount) {
    const sx = byId('scale-x');
    const sy = byId('scale-y');
    if(sx && sy) {
        let nvX = parseFloat(sx.value) + amount;
        let nvY = parseFloat(sy.value) + amount;
        sx.value = Math.max(0.1, Math.min(5.0, nvX));
        sy.value = Math.max(0.1, Math.min(5.0, nvY));
        updateScales();
    }
}

function toggleTheme() {
    const isDark = document.documentElement.getAttribute('data-theme') === 'dark';
    const iconPath = document.querySelector('#icon-moon path');
    if (isDark) {
        document.documentElement.removeAttribute('data-theme');
        localStorage.setItem('mytrees_theme', 'light');
        if (iconPath) iconPath.setAttribute('d', 'M21 12.79A9 9 0 1 1 11.21 3 7 7 0 0 0 21 12.79z'); // lua
    } else {
        document.documentElement.setAttribute('data-theme', 'dark');
        localStorage.setItem('mytrees_theme', 'dark');
        if (iconPath) iconPath.setAttribute('d', 'M12 3v2m0 14v2m9-9h-2M5 12H3m14.48-6.48l-1.42 1.42M6.94 17.06l-1.42 1.42m12.96 0l-1.42-1.42M6.94 6.94L5.52 5.52M16 12a4 4 0 1 1-8 0 4 4 0 0 1 8 0z'); // sol
    }
}

// Métodos & Modelos: o texto de ajuda de cada campo vira um "?" ao lado
// do rótulo, e o texto só aparece ao passar o cursor (ou focar pelo teclado).
(function initHelpTips() {
    const anchor = byId('group-model');
    const section = anchor && anchor.closest('.accordion-content');
    if (!section) return;
    section.querySelectorAll('.form-group').forEach((group, i) => {
        const helper = group.querySelector(':scope > .input-helper');
        const label = group.querySelector(':scope > label');
        if (!helper || !label) return;
        if (!helper.id) helper.id = 'help-tip-' + i;
        const row = document.createElement('div');
        row.className = 'label-row';
        label.replaceWith(row);
        const tip = document.createElement('button');
        tip.type = 'button';
        tip.className = 'help-tip';
        tip.textContent = '?';
        tip.setAttribute('aria-label', 'Mais informações');
        tip.setAttribute('aria-describedby', helper.id);
        helper.classList.add('help-pop');
        helper.setAttribute('role', 'tooltip');
        row.append(label, tip, helper);
    });
})();
