/**
 * Desenho das árvores em SVG (filograma, cladograma, inclinado, circular e
 * radial sem raiz) e
 * edição interativa: selecionar ramos e clados, girar, colapsar, reenraizar
 * (no ramo ou pelo ponto médio), ordenar nós e estilizar ramos e rótulos.
 */

(function (window) {
    'use strict';

    const NS = 'http://www.w3.org/2000/svg';
    const SELECT_COLOR = '#f06c53';
    const SANS = "'IBM Plex Sans', Arial, sans-serif";
    // tamanho natural da árvore; o zoom (X/Y) multiplica estes valores
    const MAX_TIP_GAP = 34;       // px máximos entre duas pontas vizinhas
    const MAX_TREE_W = 720;       // px máximos de ramos (sem contar os rótulos)
    const MIN_CIRC_R = 210;       // raio mínimo das árvores circulares
    const CIRC_R_PER_TIP = 18;    // o raio cresce com o número de pontas

    // Estilo padrão (também o de "Restaurar estilo padrão")
    function defaultStyleState() {
        return {
            backgroundColor: '#ffffff',
            defaultBranchColor: '#111111',
            defaultBranchWidth: 1.6,
            alignTipLabels: false,
            showGuideLines: true,
            italicTaxa: true,
            cleanTaxaNames: true,
            showNodeDots: false,
            rootStemLength: 20,
            tipMarkers: { show: false, shape: 'circle', color: '#111111', size: 3 },
            showScaleBar: true,
            labelSizeScale: 1.0,
            labelsConfig: {
                showTaxa: true,
                taxaColor: '#111111',
                taxaSize: 12,
                taxaFont: "'Times New Roman', Times, serif",
                taxaWeight: '400',

                showBootstrap: true,
                bootstrapColor: '#111111',
                bootstrapSize: 10,
                bootstrapFont: "'Times New Roman', Times, serif",
                bootstrapWeight: '400',

                showBranchLength: false,
                branchLengthColor: '#555555',
                branchLengthSize: 9,
                branchLengthFont: "'IBM Plex Mono', monospace",
                branchLengthWeight: '400',

                // Suporte de Bremer: abaixo do ramo que entra no nó
                showBremer: true,
                bremerColor: '#9a4a16',
                bremerSize: 10,

                // Painel "Valores na árvore"
                // frequência do clado nas árvores mais parcimoniosas: 'auto' = só sem outro suporte
                showMptFreq: 'auto',
                mptFreqColor: '#2f6f86',
                // nº de sinapomorfias (mudanças) no ramo, após mapear os caracteres
                showSynCount: false,
                synColor: '#4a7a3a',
                // posição de cada valor: 'above' (unidos por "/") ou 'below' (empilhados)
                valuePos: { support: 'above', mpt: 'above', bremer: 'below', syn: 'below', length: 'below' },
                // oculta suporte abaixo deste valor (em %; a probabilidade posterior é ×100)
                supportMin: 0,
                // negrito no suporte forte (BS ≥ 70, SH-aLRT ≥ 80, PP ≥ 0,95)
                boldStrong: false
            },
            // marcas das mudanças nos ramos e cor dos ramos pelo estado de um caractere
            characters: { show: false, ambiguous: false, mapChar: -1, numbers: true, states: true }
        };
    }

    // cores dos estados, as mesmas da aba Matriz
    const CHAR_COLORS = ['#7d8f99', '#2b9e9e', '#f06c53', '#0f4c64', '#e0a526', '#7d68b0', '#5c9a4e', '#c2577f', '#4f7fb5', '#8c6a4a'];
    const DNA_COLORS = { A: '#2b9e9e', C: '#f06c53', G: '#0f4c64', T: '#e0a526', U: '#e0a526' };
    const AMBIG_COLOR = '#b4bec5';
    function stateColor(sym) {
        const c = String(sym || '').toUpperCase();
        if (/^[0-9]$/.test(c)) return CHAR_COLORS[+c];
        if (DNA_COLORS[c]) return DNA_COLORS[c];
        if (/^[A-Z]$/.test(c)) return CHAR_COLORS[(c.charCodeAt(0) - 55) % CHAR_COLORS.length];
        return AMBIG_COLOR;
    }

    const MyTreesViz = Object.assign({
        tree: null,
        layout: 'rectangular-phylogram', // rectangular-phylogram | rectangular-cladogram | slanted-cladogram | circular-phylogram | circular-cladogram | radial
        widthScale: 1.0,
        heightScale: 1.0,
        selectedNode: null,
        nodeStyles: new Map(),     // node.id -> { stroke, strokeWidth, strokeDasharray }
        collapsedNodes: new Set(), // TreeNodes desenhados como triângulo
        onNodeSelectedCallback: null,
        charInfo: null,            // resumo por caractere vindo do servidor (nomes, estados, CI)
        charsStale: false,         // true depois de reenraizar: as mudanças precisam ser recalculadas
        rooted: false              // a raiz tem sentido (outgroup, UPGMA, ponto médio, reenraizamento)
    }, defaultStyleState());
    MyTreesViz.stateColor = stateColor;

    // ─── Utilidades ─────────────────────────────────────────────────────────
    function el(tag, attrs) {
        const e = document.createElementNS(NS, tag);
        if (attrs) {
            for (const k in attrs) {
                const v = attrs[k];
                if (v !== undefined && v !== null && v !== false) e.setAttribute(k, v);
            }
        }
        return e;
    }

    let idCounter = 0;   // nunca é zerado: ids continuam únicos depois de reenraizar
    function newId() { return 'node_' + (idCounter++); }

    function walk(node, fn) {
        fn(node);
        for (const c of node.children) walk(c, fn);
    }

    function assignNodeIds(node) {
        walk(node, n => { if (!n.id) n.id = newId(); });
    }

    // Clona preservando os ids, para que estilos e clados colapsados continuem
    // apontando para os mesmos nós depois de Desfazer.
    function cloneWithIds(node) {
        const TreeNode = window.MyTreesEngine.TreeNode;
        const n = new TreeNode(node.name, node.branchLength);
        n.id = node.id;
        n.metadata = node.metadata ? JSON.parse(JSON.stringify(node.metadata)) : {};
        for (const c of node.children) n.addChild(cloneWithIds(c));
        return n;
    }

    function isCollapsed(node) { return MyTreesViz.collapsedNodes.has(node); }
    function isVisibleLeaf(node) { return node.children.length === 0 || isCollapsed(node); }

    function allLeaves(node, list = []) {
        if (node.children.length === 0) list.push(node);
        else for (const c of node.children) allLeaves(c, list);
        return list;
    }

    function bl(node) {
        return (node.branchLength !== null && node.branchLength !== undefined && isFinite(node.branchLength))
            ? Math.max(0, node.branchLength) : 0;
    }

    function displayName(node) {
        let s = node.name || '';
        if (MyTreesViz.cleanTaxaNames) s = s.replace(/_/g, ' ');
        return s;
    }

    function supportValue(node) {
        const m = node.metadata || {};
        let v = null;
        if (m.support !== undefined && m.support !== null) v = m.support;
        else if (m.bootstrap !== undefined && m.bootstrap !== null) v = m.bootstrap;
        else if (node.children.length > 0 && node.name) v = node.name;
        if (v === null || v === '') return null;
        const n = Number(v);
        if (!isFinite(n)) return String(v);
        if (Number.isInteger(n)) return String(n);
        return n <= 1 ? n.toFixed(2) : String(Math.round(n));
    }

    // Tipo do suporte da árvore atual: 'pp' (probabilidade posterior), 'sh'
    // (SH-aLRT), 'bs' (bootstrap) ou null; definido pela interface
    MyTreesViz.supportKind = null;

    // Suporte em % (a probabilidade posterior vai de 0 a 1)
    function supportPercent(sv) {
        const n = Number(sv);
        if (!isFinite(n)) return null;
        return MyTreesViz.supportKind === 'pp' || (MyTreesViz.supportKind == null && n <= 1 && !Number.isInteger(n)) ? n * 100 : n;
    }

    // Limiar de suporte forte da literatura: PP ≥ 0,95; SH-aLRT ≥ 80
    // (Guindon et al. 2010); bootstrap ≥ 70 (Hillis & Bull 1993)
    function strongCut() {
        const k = MyTreesViz.supportKind;
        return k === 'pp' ? 95 : k === 'sh' ? 80 : 70;
    }

    // Medição de texto (para reservar espaço exato para os rótulos)
    let _measureCtx = null;
    function textWidth(text, sizePx, family, italic, weight) {
        if (!_measureCtx) _measureCtx = document.createElement('canvas').getContext('2d');
        _measureCtx.font = `${italic ? 'italic ' : ''}${weight || 400} ${sizePx}px ${family}`;
        return _measureCtx.measureText(text).width;
    }

    // ─── Inicialização, Desfazer ────────────────────────────────────────────
    MyTreesViz.initTree = function (tree) {
        assignNodeIds(tree);
        this.tree = tree;
        this.selectedNode = null;
        this.collapsedNodes = new Set();
        this.nodeStyles = new Map();
    };

    const STYLE_KEYS = Object.keys(defaultStyleState());

    MyTreesViz.snapshot = function () {
        const snap = {
            tree: this.tree ? cloneWithIds(this.tree) : null,
            nodeStyles: new Map(this.nodeStyles),
            widthScale: this.widthScale,
            heightScale: this.heightScale,
            layout: this.layout,
            rooted: this.rooted,
            collapsedIds: Array.from(this.collapsedNodes).map(n => n.id),
            selectedId: this.selectedNode ? this.selectedNode.id : null
        };
        for (const k of STYLE_KEYS) snap[k] = JSON.parse(JSON.stringify(this[k]));
        return snap;
    };

    MyTreesViz.restore = function (snap) {
        if (!snap) return;
        this.tree = snap.tree ? cloneWithIds(snap.tree) : null;
        this.nodeStyles = new Map(snap.nodeStyles);
        this.widthScale = snap.widthScale;
        this.heightScale = snap.heightScale;
        this.layout = snap.layout;
        this.rooted = !!snap.rooted;
        for (const k of STYLE_KEYS) {
            if (snap[k] !== undefined) this[k] = JSON.parse(JSON.stringify(snap[k]));
        }
        const byId = {};
        if (this.tree) walk(this.tree, n => { byId[n.id] = n; });
        this.collapsedNodes = new Set((snap.collapsedIds || []).map(id => byId[id]).filter(Boolean));
        this.selectedNode = (snap.selectedId && byId[snap.selectedId]) || null;
    };

    MyTreesViz.resetStyle = function () {
        const d = defaultStyleState();
        for (const k of STYLE_KEYS) this[k] = d[k];
        this.nodeStyles = new Map();
        this.widthScale = 1.0;
        this.heightScale = 1.0;
    };

    // ─── Edição da topologia ────────────────────────────────────────────────
    MyTreesViz.rotateNode = function (node) {
        if (node && node.children.length > 1) {
            node.children.reverse();
            return true;
        }
        return false;
    };

    // Ordena os nós como o "Increasing/Decreasing node order" do FigTree
    MyTreesViz.ladderize = function (increasing = true) {
        if (!this.tree) return false;
        const counts = new Map();
        (function count(n) {
            let c = n.children.length === 0 ? 1 : 0;
            for (const ch of n.children) c += count(ch);
            counts.set(n, c);
            return c;
        })(this.tree);
        walk(this.tree, n => {
            n.children.sort((a, b) => increasing ? counts.get(a) - counts.get(b) : counts.get(b) - counts.get(a));
        });
        return true;
    };

    MyTreesViz.toggleCollapseClade = function (node) {
        if (!node || node.children.length === 0) return false;
        if (this.collapsedNodes.has(node)) {
            this.collapsedNodes.delete(node);
        } else {
            this.collapsedNodes.add(node);
            if (this.selectedNode && this.selectedNode !== node && isDescendantOf(this.selectedNode, node)) {
                this.selectedNode = node;
            }
        }
        return true;
    };

    function isDescendantOf(child, ancestor) {
        for (let c = child ? child.parent : null; c; c = c.parent) if (c === ancestor) return true;
        return false;
    }

    // Rótulos de suporte pertencem ao ramo que entra no nó. Ao inverter o
    // caminho até a raiz antiga eles precisam acompanhar o ramo.
    function getSupportBundle(n) {
        const m = n.metadata || {};
        return { support: m.support, bootstrap: m.bootstrap, bremer: m.bremer, mpt_freq: m.mpt_freq,
                 name: n.children.length > 0 ? n.name : undefined };
    }
    function setSupportBundle(n, b) {
        n.metadata = n.metadata || {};
        for (const k of ['support', 'bootstrap', 'bremer', 'mpt_freq']) {
            if (b[k] === undefined) delete n.metadata[k]; else n.metadata[k] = b[k];
        }
        if (n.children.length > 0) n.name = (b.name === undefined) ? null : b.name;
    }

    // Reenraíza no ramo que leva a `child`, a `distFromChild` do nó filho.
    function rerootOnEdge(child, distFromChild) {
        const TreeNode = window.MyTreesEngine.TreeNode;
        const P = child.parent;
        if (!P) return false;
        const L = bl(child);
        const d = Math.min(Math.max(distFromChild, 0), L);

        const path = [];                         // P, avô, ..., raiz antiga
        for (let n = P; n; n = n.parent) path.push(n);
        const lens = path.map(n => n.branchLength);
        const bundles = path.map(getSupportBundle);
        const childBundle = getSupportBundle(child);

        const newRoot = new TreeNode(null, null);
        newRoot.id = newId();
        newRoot.metadata = {};

        P.removeChild(child);
        for (let i = 0; i < path.length - 1; i++) path[i + 1].removeChild(path[i]);

        child.branchLength = d;
        newRoot.addChild(child);
        newRoot.addChild(path[0]);
        path[0].branchLength = L - d;
        for (let i = 1; i < path.length; i++) {
            path[i - 1].addChild(path[i]);
            path[i].branchLength = lens[i - 1];
        }

        // O ramo raiz->P é o mesmo ramo original de `child`; nos demais o
        // suporte desce um nó no caminho invertido.
        setSupportBundle(path[0], childBundle);
        for (let i = 1; i < path.length; i++) setSupportBundle(path[i], bundles[i - 1]);

        // A raiz antiga pode ter ficado com um filho só: remove o nó de grau 2
        const oldRoot = path[path.length - 1];
        if (oldRoot.children.length === 1 && oldRoot.parent) {
            const only = oldRoot.children[0];
            const par = oldRoot.parent;
            const idx = par.children.indexOf(oldRoot);
            par.children[idx] = only;
            only.parent = par;
            only.branchLength = bl(only) + bl(oldRoot);
            oldRoot.parent = null;
            oldRoot.children = [];
            MyTreesViz.collapsedNodes.delete(oldRoot);
        }

        newRoot.branchLength = null;
        MyTreesViz.tree = newRoot;
        MyTreesViz.rooted = true;
        clearCharacterMapping();
        return true;
    }

    // As mudanças de estado dependem da posição da raiz (de onde para onde o
    // caractere muda). Depois de reenraizar no navegador elas deixam de valer.
    const isMapped = n => !!(n.metadata.synapomorphies || n.metadata.states);

    function clearCharacterMapping() {
        if (!MyTreesViz.hasCharacterMapping()) return;
        walk(MyTreesViz.tree, n => {
            delete n.metadata.synapomorphies;
            delete n.metadata.states;
        });
        MyTreesViz.charsStale = true;
    }

    MyTreesViz.hasCharacterMapping = function () {
        let found = false;
        if (this.tree) walk(this.tree, n => { found = found || isMapped(n); });
        return found;
    };

    // Reenraíza no meio do ramo selecionado (como o "Reroot" do FigTree)
    MyTreesViz.rerootAtNode = function (targetNode) {
        if (!targetNode || !targetNode.parent) return false;
        const ok = rerootOnEdge(targetNode, bl(targetNode) / 2);
        this.selectedNode = null;
        return ok;
    };

    // Distâncias a partir de um nó, percorrendo a árvore como grafo não dirigido
    function distancesFrom(start) {
        const dist = new Map([[start, 0]]);
        const prev = new Map();
        const stack = [start];
        while (stack.length) {
            const u = stack.pop();
            const du = dist.get(u);
            const nbrs = u.children.map(c => [c, bl(c)]);
            if (u.parent) nbrs.push([u.parent, bl(u)]);
            for (const [v, w] of nbrs) {
                if (!dist.has(v)) {
                    dist.set(v, du + w);
                    prev.set(v, u);
                    stack.push(v);
                }
            }
        }
        return { dist, prev };
    }

    // Enraizamento pelo ponto médio do maior caminho entre duas folhas. O(n).
    MyTreesViz.midpointRoot = function () {
        if (!this.tree) return false;
        const leaves = allLeaves(this.tree);
        if (leaves.length < 2) return false;

        const farthest = (dist) => {
            let best = null, bd = -1;
            for (const lf of leaves) { const d = dist.get(lf); if (d > bd) { bd = d; best = lf; } }
            return [best, bd];
        };
        const [A] = farthest(distancesFrom(leaves[0]).dist);
        const fromA = distancesFrom(A);
        const [B, D] = farthest(fromA.dist);
        if (!B || !(D > 0)) return false;

        const path = [B];                         // B ... A
        while (path[path.length - 1] !== A) path.push(fromA.prev.get(path[path.length - 1]));
        path.reverse();                           // A ... B

        const half = D / 2;
        for (let i = 0; i < path.length - 1; i++) {
            const u = path[i], v = path[i + 1];
            const a = fromA.dist.get(u), b = fromA.dist.get(v);
            if (b >= half) {
                const ok = (v.parent === u)
                    ? rerootOnEdge(v, b - half)   // v é o filho do ramo
                    : rerootOnEdge(u, half - a);  // u é o filho do ramo
                this.selectedNode = null;
                return ok;
            }
        }
        return false;
    };

    // ─── Layout ──────────────────────────────────────────────────────────────
    function measureTree(root) {
        // height = nº de níveis abaixo; dist = distância da raiz; maxDescDist
        // ignora o colapso (ponta real do triângulo)
        let maxDist = 0, maxHeight = 0;
        (function rec(n, d) {
            n.distanceFromRoot = d;
            let h = 0, md = d;
            for (const c of n.children) {
                rec(c, d + bl(c));
                md = Math.max(md, c.maxDescDist);
            }
            n.maxDescDist = md;
            // altura real (mesmo colapsado): o vértice do triângulo fica na
            // posição do nó e a base chega às pontas, como no FigTree
            for (const c of n.children) h = Math.max(h, c.height + 1);
            n.height = h;
            maxDist = Math.max(maxDist, isCollapsed(n) ? md : d);
            if (n === root) maxHeight = h;
        })(root, 0);
        return { maxDist: maxDist || 1, maxHeight: maxHeight || 1 };
    }

    // Lista as "pontas visíveis" (folhas e clados colapsados) com o peso de cada
    // uma: clados colapsados ocupam duas linhas para o triângulo ter espaço.
    function visibleTips(root) {
        const tips = [];
        (function rec(n) {
            if (isVisibleLeaf(n)) tips.push(n);
            else for (const c of n.children) rec(c);
        })(root);
        let units = 0;
        for (const t of tips) {
            const w = isCollapsed(t) ? 2 : 1;
            t._slot = units + (w - 1) / 2;
            units += w;
        }
        return { tips, units };
    }

    function tipLabelText(node) {
        if (isCollapsed(node)) {
            const n = allLeaves(node).length;
            const isLabel = node.name && !isFinite(Number(node.name));   // nome de clado, não suporte
            const name = isLabel ? displayName(node) + ' ' : '';
            return `${name}[${n} táxons]`;
        }
        return displayName(node);
    }

    function labelSpace(tips) {
        const L = MyTreesViz.labelsConfig;
        if (!L.showTaxa) return 12;
        const size = L.taxaSize * MyTreesViz.labelSizeScale;
        let w = 0;
        for (const t of tips) {
            w = Math.max(w, textWidth(tipLabelText(t), size, L.taxaFont, MyTreesViz.italicTaxa, L.taxaWeight));
        }
        const marker = MyTreesViz.tipMarkers.show ? MyTreesViz.tipMarkers.size * 2 : 0;
        return w + 14 + marker;
    }

    MyTreesViz.calculateCoordinates = function (baseW, baseH) {
        const root = this.tree;
        const { maxDist, maxHeight } = measureTree(root);
        const { tips, units } = visibleTips(root);
        const labelW = labelSpace(tips);
        if (this.layout === 'radial') return (this._geom = radialCoordinates(this, root, baseW, baseH, tips, units));
        const isCircular = this.layout.startsWith('circular');
        const byHeight = this.layout.endsWith('cladogram');     // cladograma e inclinado
        const g = { isCircular, maxDist, tips, units, labelW };

        if (!isCircular) {
            const stem = Math.max(0, this.rootStemLength || 0);
            const padL = 18, padT = 26 + (this._legendPad || 0);
            const padB = (this.showScaleBar && !byHeight) ? 52 : 26;
            const padR = labelW + 16;
            // até MAX_TIP_GAP px entre pontas e MAX_TREE_W px de largura,
            // limitados pela área disponível
            const availW = Math.max(120, baseW - padL - padR);
            const availH = Math.max(30, baseH - padT - padB);
            const naturalW = Math.min(availW, MAX_TREE_W);
            const naturalH = Math.min(availH, Math.max(30, (units - 1) * MAX_TIP_GAP));
            const drawW = Math.max(120, naturalW * this.widthScale);
            const drawH = Math.max(30, naturalH * this.heightScale);
            const usable = Math.max(60, drawW - stem);
            const x0 = padL + stem;
            const spacing = units > 1 ? drawH / (units - 1) : 0;

            g.svgW = padL + drawW + padR;
            g.svgH = padT + drawH + padB;
            g.alignedTipX = x0 + usable;
            g.pxPerDist = byHeight ? 0 : usable / maxDist;
            g.spacing = spacing;
            g.stemX = padL;
            g.scaleBarY = padT + drawH + 30;

            const xOf = (n, d) => byHeight
                ? x0 + (1 - n.height / maxHeight) * usable
                : x0 + (d / maxDist) * usable;

            const slanted = this.layout === 'slanted-cladogram';
            (function rec(n) {
                n.x = xOf(n, n.distanceFromRoot);
                if (isVisibleLeaf(n)) {
                    n.y = units > 1 ? padT + n._slot * spacing : padT + drawH / 2;
                    n._firstY = n._lastY = n.y;
                } else {
                    for (const c of n.children) rec(c);
                    const f = n.children[0], l = n.children[n.children.length - 1];
                    n._firstY = f._firstY;
                    n._lastY = l._lastY;
                    n.y = slanted ? (n._firstY + n._lastY) / 2 : (f.y + l.y) / 2;
                }
                if (isCollapsed(n)) {
                    n._tipX = byHeight ? g.alignedTipX : x0 + (n.maxDescDist / maxDist) * usable;
                    n._halfH = Math.min(26, Math.max(5, spacing * 0.8));
                }
            })(root);
        } else {
            const avail = Math.min(baseW, baseH) / 2 - labelW - 14;
            // raio natural: cresce com o número de pontas, sem passar do espaço disponível
            const naturalR = Math.min(avail, Math.max(MIN_CIRC_R, units * CIRC_R_PER_TIP));
            const R = Math.max(60, naturalR * Math.min(this.widthScale, this.heightScale));
            const half = R + labelW + 14;
            g.svgW = half * 2;
            const lp = this._legendPad || 0;
            g.svgH = half * 2 + 30 + lp;   // espaço da barra de escala (e da legenda)
            g.cx = g.svgW / 2;
            g.cy = (g.svgH + lp) / 2;
            g.R = R;
            g.pxPerDist = byHeight ? 0 : R / maxDist;
            const step = (2 * Math.PI) / Math.max(1, units);
            g.step = step;
            g.scaleBarY = g.svgH - 26;

            (function rec(n) {
                n.radius = byHeight ? (1 - n.height / maxHeight) * R : (n.distanceFromRoot / maxDist) * R;
                if (isVisibleLeaf(n)) {
                    n.angle = -Math.PI / 2 + (n._slot + 0.5) * step;
                } else {
                    for (const c of n.children) rec(c);
                    // ângulos das pontas são crescentes, então a média do 1º e do
                    // último filho nunca "dá a volta" no círculo
                    n.angle = (n.children[0].angle + n.children[n.children.length - 1].angle) / 2;
                }
                n.x = g.cx + n.radius * Math.cos(n.angle);
                n.y = g.cy + n.radius * Math.sin(n.angle);
                if (isCollapsed(n)) {
                    n._tipR = byHeight ? R : (n.maxDescDist / maxDist) * R;
                    n._halfA = Math.min(step * 0.8, Math.PI / 14);
                }
            })(root);
        }
        this._geom = g;
        return g;
    };

    // ─── Desenho radial (árvore sem raiz) ───────────────────────────────────
    // Algoritmo de ângulos iguais: cada subárvore recebe uma fatia do círculo
    // proporcional ao número de pontas. A raiz de grau 2 não aparece: os dois
    // ramos dela viram um só segmento reto, como numa árvore não enraizada.
    function radialCoordinates(V, root, baseW, baseH, tips, units) {
        const weight = new Map();
        walk(root, n => { n._rx = undefined; });   // nós dentro de clados colapsados não são posicionados
        (function count(n) {
            let w = isVisibleLeaf(n) ? (isCollapsed(n) ? 2 : 1) : 0;
            if (!isVisibleLeaf(n)) for (const c of n.children) w += count(c);
            weight.set(n, w);
            return w;
        })(root);
        const total = weight.get(root);
        let useLengths = false;
        walk(root, n => { if (n !== root && bl(n) > 0) useLengths = true; });
        const len = n => useLengths ? bl(n) : 1;
        const merged = root.children.length === 2 && !isCollapsed(root);
        const sibling = n => root.children[0] === n ? root.children[1] : root.children[0];

        // vizinhos de v no grafo não dirigido: [nó, comprimento, peso do lado]
        function neighbours(v) {
            const out = [];
            if (!isVisibleLeaf(v)) for (const c of v.children) out.push([c, len(c), weight.get(c)]);
            const p = v.parent;
            if (p === root && merged) out.push([sibling(v), len(v) + len(sibling(v)), weight.get(sibling(v))]);
            else if (p) out.push([p, len(v), total - weight.get(v)]);
            return out;
        }

        // centro: a raiz, ou o filho interno mais pesado quando ela tem grau 2
        let center = root;
        if (merged) {
            const inner = root.children.filter(c => !isVisibleLeaf(c));
            center = inner.length ? inner.reduce((a, b) => weight.get(b) > weight.get(a) ? b : a) : root.children[0];
        }
        center._rx = 0; center._ry = 0;
        (function place(v, from, a0, a1) {
            const list = neighbours(v).filter(([u]) => u !== from);
            const sum = list.reduce((s, x) => s + x[2], 0) || 1;
            let a = a0;
            for (const [u, L, w] of list) {
                const span = (a1 - a0) * w / sum, mid = a + span / 2;
                u._rx = v._rx + L * Math.cos(mid);
                u._ry = v._ry + L * Math.sin(mid);
                u.angle = mid;
                place(u, v, a, a + span);
                a += span;
            }
            if (!from && list.length) v.angle = list[0][0].angle + Math.PI;
        })(center, null, -Math.PI / 2, 1.5 * Math.PI);
        if (merged) {
            const [a, b] = root.children;
            const t = (len(a) + len(b)) > 0 ? len(a) / (len(a) + len(b)) : 0.5;
            root._rx = a._rx + (b._rx - a._rx) * t;
            root._ry = a._ry + (b._ry - a._ry) * t;
        }

        // escala: o raio natural cresce com o número de pontas, como no circular
        const tipLen = n => useLengths ? n.maxDescDist - n.distanceFromRoot : n.height;
        let maxR = 0;
        walk(root, n => {
            if (n._rx === undefined) return;
            const extra = isCollapsed(n) ? tipLen(n) : 0;
            maxR = Math.max(maxR, Math.hypot(n._rx, n._ry) + extra);
        });
        const labelW = labelSpace(tips);
        const avail = Math.max(80, Math.min(baseW, baseH) / 2 - labelW - 14);
        const naturalR = Math.min(avail, Math.max(MIN_CIRC_R, units * CIRC_R_PER_TIP));
        const R = Math.max(60, naturalR * Math.min(V.widthScale, V.heightScale));
        const scale = R / (maxR || 1);

        // caixa que contém a árvore e os rótulos, para dimensionar o SVG
        const Lc = V.labelsConfig;
        const size = Lc.taxaSize * V.labelSizeScale;
        const marker = V.tipMarkers.show ? V.tipMarkers.size + 2 : 0;
        let minX = 0, maxX = 0, minY = 0, maxY = 0;
        const grow = (x, y) => { minX = Math.min(minX, x); maxX = Math.max(maxX, x); minY = Math.min(minY, y); maxY = Math.max(maxY, y); };
        walk(root, n => {
            if (n._rx === undefined) return;
            n.x = n._rx * scale; n.y = n._ry * scale;
            grow(n.x, n.y);
            if (isCollapsed(n)) {
                n._tipLenPx = tipLen(n) * scale;
                n._halfH = Math.min(26, Math.max(6, n._tipLenPx * 0.35));
            }
        });
        for (const t of tips) {
            const reach = (isCollapsed(t) ? t._tipLenPx : 0) + 6 + marker +
                (Lc.showTaxa ? textWidth(tipLabelText(t), size, Lc.taxaFont, V.italicTaxa, Lc.taxaWeight) : 0);
            const ex = t.x + Math.cos(t.angle) * reach, ey = t.y + Math.sin(t.angle) * reach;
            grow(ex - size / 2, ey - size / 2);
            grow(ex + size / 2, ey + size / 2);
        }
        const pad = 20;
        const dx = pad - minX, dy = pad - minY;
        walk(root, n => { if (n._rx !== undefined) { n.x += dx; n.y += dy; } });

        const g = { isCircular: false, isRadial: true, tips, units, labelW };
        g.svgW = maxX - minX + 2 * pad;
        g.svgH = maxY - minY + 2 * pad + (V.showScaleBar && useLengths ? 30 : 0);
        g.pxPerDist = useLengths ? scale : 0;
        g.scaleBarY = g.svgH - 26;
        return g;
    }

    // ─── Estilos ─────────────────────────────────────────────────────────────
    MyTreesViz.getNodeStyle = function (node) {
        const s = node ? this.nodeStyles.get(node.id) : null;
        return {
            stroke: (s && s.stroke) || this.defaultBranchColor,
            strokeWidth: (s && s.strokeWidth) || this.defaultBranchWidth,
            strokeDasharray: (s && s.strokeDasharray) || 'none'
        };
    };

    MyTreesViz.updateNodeStyle = function (nodeId, properties) {
        const cur = this.nodeStyles.get(nodeId) || {};
        this.nodeStyles.set(nodeId, Object.assign({}, cur, properties));
        rerenderDefault();
    };

    MyTreesViz.applyStyleToClade = function (node, properties) {
        if (!node) return;
        walk(node, n => {
            const cur = this.nodeStyles.get(n.id) || {};
            this.nodeStyles.set(n.id, Object.assign({}, cur, properties));
        });
        rerenderDefault();
    };

    function rerenderDefault() {
        const svg = document.getElementById('tree-svg');
        if (svg) MyTreesViz.render(svg);
    }

    // ─── Render ──────────────────────────────────────────────────────────────
    function arcPoint(g, r, a) { return [g.cx + r * Math.cos(a), g.cy + r * Math.sin(a)]; }

    // Caminho do ramo que entra em `child` (o "cotovelo" pertence ao filho,
    // então colorir um clado colore também a parte vertical/arco dele)
    function edgePath(layout, g, parent, child) {
        if (layout === 'slanted-cladogram' || layout === 'radial') {
            return `M${parent.x} ${parent.y}L${child.x} ${child.y}`;
        }
        if (!g.isCircular) {
            return `M${parent.x} ${parent.y}V${child.y}H${child.x}`;
        }
        const [sx, sy] = arcPoint(g, parent.radius, parent.angle);
        const [ex, ey] = arcPoint(g, parent.radius, child.angle);
        const delta = child.angle - parent.angle;
        let d = `M${sx} ${sy}`;
        if (parent.radius > 0.5 && Math.abs(delta) > 1e-4) {
            const large = Math.abs(delta) > Math.PI ? 1 : 0;
            const sweep = delta > 0 ? 1 : 0;
            d += `A${parent.radius} ${parent.radius} 0 ${large} ${sweep} ${ex} ${ey}`;
        } else {
            d += `L${ex} ${ey}`;
        }
        return d + `L${child.x} ${child.y}`;
    }

    MyTreesViz.render = function (svgElement) {
        if (!this.tree || !svgElement) return;
        const self = this;
        const parentEl = svgElement.parentElement;
        const baseW = Math.max(320, parentEl ? parentEl.clientWidth : 800);
        const baseH = Math.max(240, parentEl ? parentEl.clientHeight : 550);

        const info = this.charInfo || [];
        const CH = this.characters || {};
        // sem raiz não há direção nas mudanças: marcas e cores ficam ocultas
        const radial = this.layout === 'radial';
        const showMarks = !!CH.show && !radial;
        const mapJ = CH.mapChar ?? -1;
        const mapping = !radial && mapJ >= 0 && Array.isArray(this.tree.metadata.states);
        // espaço no topo para a legenda do caractere colorido
        this._legendPad = mapping ? 22 + (((info[mapJ] || {}).states || []).length + 1) * 16 + 8 : 0;

        const g = this.calculateCoordinates(baseW, baseH);
        const layout = this.layout;
        const straight = layout === 'slanted-cladogram' || radial;
        const L = this.labelsConfig;
        const sel = this.selectedNode;
        // no radial os dois ramos da raiz formam um só segmento: os rótulos
        // dele aparecem uma vez, no primeiro filho
        const hiddenRoot = radial && this.tree.children.length === 2 && !isCollapsed(this.tree);
        const rootSecond = hiddenRoot ? this.tree.children[1] : null;

        svgElement.style.width = g.svgW + 'px';
        svgElement.style.height = g.svgH + 'px';
        svgElement.setAttribute('viewBox', `0 0 ${g.svgW} ${g.svgH}`);
        while (svgElement.firstChild) svgElement.removeChild(svgElement.firstChild);

        // clique no fundo desmarca (registrado uma única vez por SVG)
        if (!svgElement._mtBound) {
            svgElement._mtBound = true;
            svgElement.addEventListener('click', (e) => {
                if (e.target === svgElement || (e.target.dataset && e.target.dataset.bg)) self.selectNode(null);
            });
        }

        const frag = document.createDocumentFragment();
        if (this.backgroundColor && this.backgroundColor !== 'transparent') {
            frag.appendChild(el('rect', { x: 0, y: 0, width: g.svgW, height: g.svgH, fill: this.backgroundColor, 'data-bg': '1' }));
        }

        const gGuides = el('g'), gBranches = el('g'), gClades = el('g'), gHits = el('g');
        const gNodes = el('g'), gLabels = el('g', { 'pointer-events': 'none' }), gTipLabels = el('g');
        const gChars = el('g', { class: 'char-marks' });
        [gGuides, gBranches, gClades, gHits, gNodes, gChars, gLabels, gTipLabels].forEach(x => frag.appendChild(x));

        const inSelectedClade = (n) => sel && (n === sel || isDescendantOf(n, sel));
        const onPick = (node) => (e) => { e.stopPropagation(); self.selectNode(node); };

        const mappedState = node => {
            const st = node.metadata.states;
            return st && st[mapJ] !== undefined ? st[mapJ] : null;
        };

        function strokeFor(node) {
            const st = self.getNodeStyle(node);
            if (node === sel) return { color: SELECT_COLOR, width: st.strokeWidth + 2, dash: st.strokeDasharray };
            if (inSelectedClade(node)) return { color: SELECT_COLOR, width: st.strokeWidth, dash: st.strokeDasharray };
            if (mapping) {
                const s = mappedState(node);
                if (s && s.length === 1 && s !== '?') return { color: stateColor(s), width: st.strokeWidth + 1.2, dash: 'none' };
                return { color: AMBIG_COLOR, width: st.strokeWidth + 1.2, dash: '4,3' };
            }
            return { color: st.stroke, width: st.strokeWidth, dash: st.strokeDasharray };
        }

        // Ponto a uma fração f do trecho do ramo que representa o comprimento
        function branchPoint(node, f) {
            const p = node.parent;
            if (straight) return [p.x + (node.x - p.x) * f, p.y + (node.y - p.y) * f];
            if (!g.isCircular) return [p.x + (node.x - p.x) * f, node.y];
            return arcPoint(g, p.radius + (node.radius - p.radius) * f, node.angle);
        }
        function branchPx(node) {
            const p = node.parent;
            if (g.isCircular) return Math.abs(node.radius - p.radius);
            if (straight) return Math.hypot(node.x - p.x, node.y - p.y);
            return Math.abs(node.x - p.x);
        }
        function charTitle(sy) {
            const c = info[sy.c] || {};
            const lab = (sym) => {
                const parts = String(sym).split('').map(x => (c.state_labels && c.state_labels[x]) ? `${x} (${c.state_labels[x]})` : x);
                return parts.join(' ou ');
            };
            return `Caractere ${sy.c + 1}${c.name ? ': ' + c.name : ''}\n${lab(sy.f)} → ${lab(sy.t)}\n` +
                (sy.u ? 'Mudança não ambígua' : 'Mudança ambígua (só em algumas reconstruções)') +
                (sy.h ? '; caractere homoplástico' : '; caractere sem homoplasia');
        }
        function drawCharMarks(node) {
            const list = (node.metadata.synapomorphies || []).filter(x => x.u || CH.ambiguous);
            if (!list.length) return;
            const px = branchPx(node);
            const reserve = 16;                                  // espaço do suporte junto ao nó
            const span = Math.max(0, px - reserve - 4);
            const step = 13;
            const fit = Math.max(1, Math.floor(span / step));
            const extra = list.length > fit ? list.length - (fit - 1) : 0;
            const shown = extra ? list.slice(0, Math.max(0, fit - 1)) : list;
            const total = shown.length + (extra ? 1 : 0);
            const startPx = 4 + Math.max(0, (span - total * step) / 2) + step / 2;
            const fs = 8 * self.labelSizeScale;
            shown.forEach((sy, i) => {
                const f = px > 0 ? (startPx + i * step) / px : 0.5;
                const [x, y] = branchPoint(node, Math.min(0.98, f));
                const grp = el('g');
                const fill = !sy.u ? AMBIG_COLOR : (sy.h ? '#ffffff' : '#111111');
                grp.appendChild(el('circle', { cx: x, cy: y, r: 4, fill, stroke: '#111111', 'stroke-width': 1 }));
                if (CH.numbers !== false) {
                    const t = el('text', { x, y: y - 6.5, 'text-anchor': 'middle', 'font-size': fs + 'px', fill: '#111111', 'font-family': SANS });
                    t.textContent = String(sy.c + 1);
                    grp.appendChild(t);
                }
                if (CH.states !== false) {
                    const t = el('text', { x, y: y + 6.5 + fs * 0.8, 'text-anchor': 'middle', 'font-size': fs + 'px', fill: '#4a5a63', 'font-family': SANS });
                    t.textContent = sy.t.length > 1 ? '{' + sy.t + '}' : sy.t;
                    grp.appendChild(t);
                }
                const tt = el('title');
                tt.textContent = charTitle(sy);
                grp.appendChild(tt);
                gChars.appendChild(grp);
            });
            if (extra) {
                const f = px > 0 ? (startPx + shown.length * step) / px : 0.6;
                const [x, y] = branchPoint(node, Math.min(0.98, f));
                const t = el('text', { x, y: y - 3, 'text-anchor': 'middle', 'font-size': fs + 'px', fill: '#9a4a16', 'font-weight': 600, 'font-family': SANS });
                t.textContent = '+' + extra;
                const tt = el('title');
                tt.textContent = `Mais ${extra} mudança(s) neste ramo. Aumente a largura (zoom X) para ver todas:\n` +
                    list.slice(shown.length).map(sy => `${sy.c + 1}: ${sy.f}→${sy.t}`).join(', ');
                t.appendChild(tt);
                gChars.appendChild(t);
            }
        }

        function addEdge(d, node, cap) {
            const s = strokeFor(node);
            gBranches.appendChild(el('path', {
                d, fill: 'none', stroke: s.color, 'stroke-width': s.width,
                'stroke-linecap': cap || 'square', 'stroke-linejoin': 'miter',
                'stroke-dasharray': s.dash !== 'none' ? s.dash : null
            }));
            const hit = el('path', { d, fill: 'none', stroke: 'transparent', 'stroke-width': 12, cursor: 'pointer' });
            hit.addEventListener('click', onPick(node));
            gHits.appendChild(hit);
        }

        // Tronco da raiz (selecionar a raiz = clicar no tronco)
        if (!g.isCircular && !radial && this.rootStemLength > 0) {
            addEdge(`M${g.stemX} ${this.tree.y}H${this.tree.x}`, this.tree);
        }

        const tipSize = L.taxaSize * this.labelSizeScale;
        (function draw(node) {
            if (!isCollapsed(node)) {
                for (const c of node.children) {
                    addEdge(edgePath(layout, g, node, c), c, straight ? 'round' : 'square');
                    draw(c);
                }
            } else {
                drawCollapsed(node);
            }

            // pontos nos nós internos; o selecionado e as politomias sempre têm
            // ponto, para que o ramo que chega não pareça continuar num táxon
            // sem raiz, um nó interno comum tem três ramos (os filhos e o pai)
            const isPolytomy = radial ? node.children.length + (node.parent ? 1 : 0) > 3 : node.children.length > 2;
            const hidden = hiddenRoot && node === self.tree;
            if (node.children.length > 0 && !isCollapsed(node) && !hidden && (self.showNodeDots || node === sel || isPolytomy)) {
                const st = strokeFor(node);
                const dot = el('circle', {
                    cx: node.x, cy: node.y, r: node === sel ? 4.5 : Math.max(2.5, st.width + 0.8),
                    fill: st.color, cursor: 'pointer'
                });
                if (isPolytomy) {
                    const t = el('title');
                    const n = radial ? node.children.length + (node.parent ? 1 : 0) : node.children.length;
                    t.textContent = `Politomia: ${n} ramos saem deste nó (os dados não resolvem a relação entre eles)`;
                    dot.appendChild(t);
                }
                dot.addEventListener('click', onPick(node));
                gNodes.appendChild(dot);
            }

            const leaf = isVisibleLeaf(node);

            // Marcadores nas pontas
            if (leaf && !isCollapsed(node) && self.tipMarkers.show) {
                const tm = self.tipMarkers;
                const m = tm.shape === 'square'
                    ? el('rect', { x: node.x - tm.size, y: node.y - tm.size, width: tm.size * 2, height: tm.size * 2 })
                    : el('circle', { cx: node.x, cy: node.y, r: tm.size });
                m.setAttribute('fill', tm.color || '#111111');
                gNodes.appendChild(m);
            }

            // Nomes das pontas (clicáveis: selecionam o táxon)
            if (leaf && L.showTaxa) drawTipLabel(node);

            // mudanças de caracteres no ramo que entra no nó
            const marksHere = showMarks && node.parent && !isCollapsed(node.parent);
            if (marksHere) drawCharMarks(node);

            // Posição dos rótulos do ramo: no meio dele ou, com as marcas de
            // caracteres, junto ao nó (o meio fica para as marcas)
            function branchLabelPos(dy) {
                if (marksHere && (node.metadata.synapomorphies || []).length) {
                    const [x, y] = branchPoint(node, 1);
                    return { x: x - 3, y: y + dy, anchor: 'end' };
                }
                let x, y;
                if (straight) {
                    x = (node.parent.x + node.x) / 2; y = (node.parent.y + node.y) / 2 + (dy < 0 ? dy - 1 : dy);
                } else if (!g.isCircular) {
                    x = (node.parent.x + node.x) / 2; y = node.y + dy;
                } else {
                    const r = (node.parent.radius + node.radius) / 2;
                    [x, y] = arcPoint(g, r, node.angle);
                    y += dy < 0 ? dy : dy - 1;
                }
                return { x, y, anchor: 'middle' };
            }

            // Valores do ramo (painel "Valores na árvore"): os de cima unidos por
            // "/" (ex.: BS/PP, BS/Bremer); os de baixo empilhados
            if (node.parent && node.children.length > 0) {
                const onRootEdge = node === rootSecond || (hiddenRoot && node.parent === self.tree);
                const sib = self.tree.children[0];
                const VP = Object.assign({ support: 'above', mpt: 'above', bremer: 'below', syn: 'below', length: 'below' }, L.valuePos || {});
                const items = [];
                const supSize = L.bootstrapSize * self.labelSizeScale;
                // suporte (bootstrap / SH-aLRT / probabilidade posterior)
                let sv = supportValue(node);
                if (node === rootSecond && supportValue(sib) !== null) sv = null;
                let hasSupport = sv !== null;
                if (sv !== null && L.showBootstrap) {
                    const pct = supportPercent(sv);
                    if (!(pct !== null && pct < (L.supportMin || 0))) {
                        const strong = L.boldStrong && pct !== null && pct >= strongCut(sv);
                        items.push({ key: 'support', txt: sv, color: L.bootstrapColor, weight: strong ? '700' : L.bootstrapWeight });
                    }
                }
                // frequência nas árvores mais parcimoniosas
                const mf = node.metadata.mpt_freq;
                const showMf = L.showMptFreq === 'auto' ? !hasSupport : !!L.showMptFreq;
                if (showMf && mf != null && !(node === rootSecond && sib.metadata.mpt_freq != null)) {
                    items.push({ key: 'mpt', txt: String(mf), color: L.mptFreqColor || L.bootstrapColor,
                        weight: L.showMptFreq === 'auto' ? L.bootstrapWeight : '400' });
                }
                // Bremer
                const br = node === rootSecond && sib.metadata.bremer != null ? null : node.metadata.bremer;
                if (L.showBremer !== false && br != null) {
                    items.push({ key: 'bremer', txt: String(br), color: L.bremerColor || '#9a4a16', weight: '600',
                        size: (L.bremerSize || 10) * self.labelSizeScale });
                }
                // nº de sinapomorfias
                const syn = node.metadata.synapomorphies;
                if (L.showSynCount && syn && node !== rootSecond) {
                    const n = syn.filter(x => x.u || (self.characters && self.characters.ambiguous)).length;
                    items.push({ key: 'syn', txt: String(n), color: L.synColor || '#4a7a3a', weight: '400' });
                }
                // comprimento do ramo
                if (L.showBranchLength && node.branchLength != null && node !== rootSecond) {
                    const value = onRootEdge ? bl(sib) + bl(self.tree.children[1]) : node.branchLength;
                    items.push({ key: 'length', txt: Number(value).toFixed(4), color: L.branchLengthColor, weight: L.branchLengthWeight,
                        size: L.branchLengthSize * self.labelSizeScale, family: L.branchLengthFont });
                }
                const above = items.filter(it => VP[it.key] === 'above');
                const below = items.filter(it => VP[it.key] !== 'above');
                if (above.length) {
                    const p = branchLabelPos(-4);
                    const t = textEl('', p.x, p.y, p.anchor, above[0].color, supSize, L.bootstrapFont, L.bootstrapWeight);
                    above.forEach((it, i) => {
                        if (i) { const sep = el('tspan', { fill: '#777777' }); sep.textContent = '/'; t.appendChild(sep); }
                        const ts = el('tspan', { fill: it.color, 'font-weight': it.weight });
                        ts.textContent = it.txt;
                        t.appendChild(ts);
                    });
                    gLabels.appendChild(t);
                }
                below.forEach((it, i) => {
                    const p = branchLabelPos(12 * (i + 1));
                    gLabels.appendChild(textEl(it.txt, p.x, p.y, p.anchor, it.color, it.size || supSize,
                        it.family || L.bootstrapFont, it.weight));
                });
            }
        })(this.tree);

        // Ponto da raiz no circular (para conseguir selecionar a raiz)
        if (g.isCircular) {
            const rootDot = el('circle', { cx: g.cx, cy: g.cy, r: this.tree === sel ? 5 : 3.5, fill: this.tree === sel ? SELECT_COLOR : this.defaultBranchColor, cursor: 'pointer' });
            rootDot.addEventListener('click', onPick(this.tree));
            gNodes.appendChild(rootDot);
        }

        function textEl(txt, x, y, anchor, color, size, family, weight, italic) {
            const t = el('text', {
                x, y, 'text-anchor': anchor, fill: color || '#111111',
                'font-size': size + 'px', 'font-family': family, 'font-weight': weight,
                'font-style': italic ? 'italic' : null
            });
            t.textContent = txt;
            return t;
        }

        function drawTipLabel(node) {
            const txt = tipLabelText(node);
            if (!txt) return;
            const markerPad = self.tipMarkers.show ? self.tipMarkers.size + 2 : 0;
            const italic = self.italicTaxa && !isCollapsed(node);
            let t;
            if (radial) {
                const a = node.angle;
                const r = (isCollapsed(node) ? node._tipLenPx : 0) + 6 + markerPad;
                const x = node.x + r * Math.cos(a), y = node.y + r * Math.sin(a);
                const right = Math.cos(a) >= 0;
                const deg = a * 180 / Math.PI + (right ? 0 : 180);
                t = textEl(txt, x, y, right ? 'start' : 'end', L.taxaColor, tipSize, L.taxaFont, L.taxaWeight, italic);
                t.setAttribute('dy', '0.35em');
                t.setAttribute('transform', `rotate(${deg} ${x} ${y})`);
            } else if (!g.isCircular) {
                let x = (isCollapsed(node) ? node._tipX : node.x) + 6 + markerPad;
                if (self.alignTipLabels && !isCollapsed(node)) {
                    if (self.showGuideLines && node.x < g.alignedTipX - 3) {
                        gGuides.appendChild(el('line', {
                            x1: node.x + 3 + markerPad, y1: node.y, x2: g.alignedTipX + 3, y2: node.y,
                            stroke: '#b8c2cc', 'stroke-width': 0.9, 'stroke-dasharray': '2,3'
                        }));
                    }
                    x = g.alignedTipX + 6 + markerPad;
                }
                t = textEl(txt, x, node.y, 'start', L.taxaColor, tipSize, L.taxaFont, L.taxaWeight, italic);
                t.setAttribute('dy', '0.35em');
            } else {
                const r = (isCollapsed(node) ? node._tipR : node.radius) + 6 + markerPad;
                const [x, y] = arcPoint(g, r, node.angle);
                const right = Math.cos(node.angle) >= 0;
                let deg = node.angle * 180 / Math.PI;
                if (!right) deg += 180;
                t = textEl(txt, x, y, right ? 'start' : 'end', L.taxaColor, tipSize, L.taxaFont, L.taxaWeight, italic);
                t.setAttribute('dy', '0.35em');
                t.setAttribute('transform', `rotate(${deg} ${x} ${y})`);
            }
            if (node === sel || inSelectedClade(node)) t.setAttribute('fill', SELECT_COLOR);
            t.setAttribute('cursor', 'pointer');
            t.addEventListener('click', onPick(node));
            gTipLabels.appendChild(t);
        }

        function drawCollapsed(node) {
            const st = strokeFor(node);
            const fill = (node === sel) ? 'rgba(240,108,83,0.18)' : 'rgba(0,0,0,0.07)';
            let d;
            if (radial) {
                const c = Math.cos(node.angle), s = Math.sin(node.angle), h = node._halfH;
                const tx = node.x + c * node._tipLenPx, ty = node.y + s * node._tipLenPx;
                d = `M${node.x} ${node.y}L${tx - s * h} ${ty + c * h}L${tx + s * h} ${ty - c * h}Z`;
            } else if (!g.isCircular) {
                d = `M${node.x} ${node.y}L${node._tipX} ${node.y - node._halfH}L${node._tipX} ${node.y + node._halfH}Z`;
            } else {
                const a1 = node.angle - node._halfA, a2 = node.angle + node._halfA;
                const [x1, y1] = arcPoint(g, node._tipR, a1);
                const [x2, y2] = arcPoint(g, node._tipR, a2);
                d = `M${node.x} ${node.y}L${x1} ${y1}A${node._tipR} ${node._tipR} 0 0 1 ${x2} ${y2}Z`;
            }
            const poly = el('path', { d, fill, stroke: st.color, 'stroke-width': Math.max(1.2, st.width * 0.8), 'stroke-linejoin': 'round', cursor: 'pointer' });
            poly.addEventListener('click', onPick(node));
            gClades.appendChild(poly);
        }

        // Legenda do caractere mapeado
        if (mapping) frag.appendChild(charLegend(mapJ));
        function charLegend(j) {
            const grp = el('g', { class: 'char-legend', 'pointer-events': 'none' });
            const c = info[j] || {};
            const states = (c.states && c.states.length) ? c.states : [];
            const fs = 11;
            const title = `Caractere ${j + 1}${c.name ? ': ' + c.name : ''}`;
            const rows = states.map(sym => [stateColor(sym), sym + (c.state_labels && c.state_labels[sym] ? ' ' + c.state_labels[sym] : ''), false]);
            rows.push([AMBIG_COLOR, 'ambíguo / ausente', true]);
            let w = textWidth(title, fs, SANS, false, 600);
            rows.forEach(r => { w = Math.max(w, 26 + textWidth(r[1], fs, SANS, false, 400)); });
            const h = 22 + rows.length * 16;
            grp.appendChild(el('rect', { x: 8, y: 6, width: w + 16, height: h, rx: 6, fill: 'rgba(255,255,255,0.92)', stroke: '#c9d6db' }));
            const t = el('text', { x: 16, y: 21, 'font-size': fs + 'px', 'font-weight': 600, fill: '#0f2f3d', 'font-family': SANS });
            t.textContent = title;
            grp.appendChild(t);
            rows.forEach((r, i) => {
                const y = 30 + i * 16;
                grp.appendChild(el('line', { x1: 16, y1: y + 5, x2: 34, y2: y + 5, stroke: r[0], 'stroke-width': 3, 'stroke-dasharray': r[2] ? '4,3' : null }));
                const tx = el('text', { x: 40, y: y + 9, 'font-size': fs + 'px', fill: '#25343b', 'font-family': SANS });
                tx.textContent = r[1];
                grp.appendChild(tx);
            });
            return grp;
        }

        // Barra de escala (filogramas retangular e circular)
        if (this.showScaleBar && g.pxPerDist > 0) {
            frag.appendChild(scaleBar(g, L));
        }

        svgElement.appendChild(frag);
    };

    function niceNumber(x) {
        if (!(x > 0)) return 0;
        const exp = Math.floor(Math.log10(x));
        const f = x / Math.pow(10, exp);
        const nf = f < 1.5 ? 1 : f < 3 ? 2 : f < 7 ? 5 : 10;
        return nf * Math.pow(10, exp);
    }

    function scaleBar(g, L) {
        const dist = niceNumber(100 / g.pxPerDist);
        const grp = el('g', { class: 'figtree-scale-bar', 'pointer-events': 'none' });
        if (!(dist > 0) || !isFinite(dist)) return grp;
        const len = dist * g.pxPerDist;
        const x0 = 24, y0 = g.scaleBarY;
        const color = L.taxaColor || '#111111';
        grp.appendChild(el('path', {
            d: `M${x0} ${y0}H${x0 + len}M${x0} ${y0 - 4}V${y0 + 4}M${x0 + len} ${y0 - 4}V${y0 + 4}`,
            stroke: color, 'stroke-width': 1.4, fill: 'none'
        }));
        const label = el('text', {
            x: x0 + len / 2, y: y0 + 16, 'text-anchor': 'middle', fill: color,
            'font-size': '11px', 'font-family': L.taxaFont
        });
        label.textContent = String(+dist.toPrecision(3));
        grp.appendChild(label);
        return grp;
    }

    // ─── Seleção ─────────────────────────────────────────────────────────────
    MyTreesViz.selectNode = function (node) {
        this.selectedNode = (node && node === this.selectedNode) ? null : node;
        rerenderDefault();
        if (this.onNodeSelectedCallback) this.onNodeSelectedCallback(this.selectedNode);
    };

    window.MyTreesViz = MyTreesViz;

})(window);
