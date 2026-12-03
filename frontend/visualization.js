/**
 * MyTrees Visualization Engine
 * Desenha árvores filogenéticas em SVG (filograma, cladograma, inclinado e circular)
 * e oferece a edição no estilo do FigTree: selecionar ramos/clados, girar, colapsar,
 * reenraizar (no ramo ou pelo ponto médio), ordenar nós e estilizar ramos e rótulos.
 */

(function (window) {
    'use strict';

    const NS = 'http://www.w3.org/2000/svg';
    const SELECT_COLOR = '#f06c53';

    // ─── Estado padrão de estilo (também usado por "Restaurar estilo padrão") ──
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
                branchLengthWeight: '400'
            }
        };
    }

    const MyTreesViz = Object.assign({
        tree: null,
        layout: 'rectangular-phylogram', // rectangular-phylogram | rectangular-cladogram | slanted-cladogram | circular-phylogram | circular-cladogram
        widthScale: 1.0,
        heightScale: 1.0,
        selectedNode: null,
        nodeStyles: new Map(),     // node.id -> { stroke, strokeWidth, strokeDasharray }
        collapsedNodes: new Set(), // TreeNodes desenhados como triângulo
        onNodeSelectedCallback: null
    }, defaultStyleState());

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
        return { support: m.support, bootstrap: m.bootstrap, name: n.children.length > 0 ? n.name : undefined };
    }
    function setSupportBundle(n, b) {
        n.metadata = n.metadata || {};
        if (b.support === undefined) delete n.metadata.support; else n.metadata.support = b.support;
        if (b.bootstrap === undefined) delete n.metadata.bootstrap; else n.metadata.bootstrap = b.bootstrap;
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
        return true;
    }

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
        const isCircular = this.layout.startsWith('circular');
        const byHeight = this.layout.endsWith('cladogram');     // cladograma e inclinado
        const g = { isCircular, maxDist, tips, units, labelW };

        if (!isCircular) {
            const stem = Math.max(0, this.rootStemLength || 0);
            const padL = 18, padT = 26;
            const padB = (this.showScaleBar && !byHeight) ? 52 : 26;
            const padR = labelW + 16;
            const drawW = Math.max(120, (baseW - padL - padR) * this.widthScale);
            const drawH = Math.max(30, (baseH - padT - padB) * this.heightScale);
            const usable = Math.max(60, drawW - stem);
            const x0 = padL + stem;
            const spacing = units > 1 ? drawH / (units - 1) : 0;

            g.svgW = Math.max(baseW, padL + drawW + padR);
            g.svgH = Math.max(baseH, padT + drawH + padB);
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
            const R = Math.max(60, avail * Math.min(this.widthScale, this.heightScale));
            const half = R + labelW + 14;
            g.svgW = Math.max(baseW, half * 2);
            g.svgH = Math.max(baseH, half * 2);
            g.cx = g.svgW / 2;
            g.cy = g.svgH / 2;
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
        if (layout === 'slanted-cladogram') {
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

        const g = this.calculateCoordinates(baseW, baseH);
        const layout = this.layout;
        const L = this.labelsConfig;
        const sel = this.selectedNode;

        svgElement.style.width = g.svgW + 'px';
        svgElement.style.height = g.svgH + 'px';
        svgElement.setAttribute('viewBox', `0 0 ${g.svgW} ${g.svgH}`);
        while (svgElement.firstChild) svgElement.removeChild(svgElement.firstChild);

        // Clique no fundo desmarca. Registrado UMA vez só: antes cada render
        // adicionava mais um listener e a página ia travando com o uso.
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
        [gGuides, gBranches, gClades, gHits, gNodes, gLabels, gTipLabels].forEach(x => frag.appendChild(x));

        const inSelectedClade = (n) => sel && (n === sel || isDescendantOf(n, sel));
        const onPick = (node) => (e) => { e.stopPropagation(); self.selectNode(node); };

        function strokeFor(node) {
            const st = self.getNodeStyle(node);
            if (node === sel) return { color: SELECT_COLOR, width: st.strokeWidth + 2, dash: st.strokeDasharray };
            if (inSelectedClade(node)) return { color: SELECT_COLOR, width: st.strokeWidth, dash: st.strokeDasharray };
            return { color: st.stroke, width: st.strokeWidth, dash: st.strokeDasharray };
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
        if (!g.isCircular && this.rootStemLength > 0) {
            addEdge(`M${g.stemX} ${this.tree.y}H${this.tree.x}`, this.tree);
        }

        const tipSize = L.taxaSize * this.labelSizeScale;
        (function draw(node) {
            if (!isCollapsed(node)) {
                for (const c of node.children) {
                    addEdge(edgePath(layout, g, node, c), c, layout === 'slanted-cladogram' ? 'round' : 'square');
                    draw(c);
                }
            } else {
                drawCollapsed(node);
            }

            // Pontos nos nós internos (o selecionado sempre aparece)
            // Politomia (3+ filhos): o nó fica na altura do filho do meio e o ramo
            // que chega parece continuar direto nele. O ponto mostra que ali saem
            // vários ramos ao mesmo tempo, e não que um táxon é o "tronco".
            const isPolytomy = node.children.length > 2;
            if (node.children.length > 0 && !isCollapsed(node) && (self.showNodeDots || node === sel || isPolytomy)) {
                const st = strokeFor(node);
                const dot = el('circle', {
                    cx: node.x, cy: node.y, r: node === sel ? 4.5 : Math.max(2.5, st.width + 0.8),
                    fill: st.color, cursor: 'pointer'
                });
                if (isPolytomy) {
                    const t = el('title', {});
                    t.textContent = `Politomia: ${node.children.length} ramos saem deste nó (os dados não resolvem a relação entre eles)`;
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

            // Suporte (bootstrap) acima do ramo que entra no nó
            const sv = node.children.length > 0 ? supportValue(node) : null;
            if (L.showBootstrap && sv !== null && node.parent) {
                let x, y, anchor = 'middle';
                if (layout === 'slanted-cladogram') {
                    x = (node.parent.x + node.x) / 2; y = (node.parent.y + node.y) / 2 - 5;
                } else if (!g.isCircular) {
                    x = (node.parent.x + node.x) / 2; y = node.y - 4;
                } else {
                    const r = (node.parent.radius + node.radius) / 2;
                    [x, y] = arcPoint(g, r, node.angle);
                    y -= 4;
                }
                gLabels.appendChild(textEl(sv, x, y, anchor, L.bootstrapColor, L.bootstrapSize * self.labelSizeScale, L.bootstrapFont, L.bootstrapWeight));
            }

            // Comprimento do ramo abaixo do ramo
            if (L.showBranchLength && node.parent && node.branchLength !== null && node.branchLength !== undefined) {
                let x, y;
                if (layout === 'slanted-cladogram') {
                    x = (node.parent.x + node.x) / 2; y = (node.parent.y + node.y) / 2 + 12;
                } else if (!g.isCircular) {
                    x = (node.parent.x + node.x) / 2; y = node.y + 12;
                } else {
                    const r = (node.parent.radius + node.radius) / 2;
                    [x, y] = arcPoint(g, r, node.angle);
                    y += 11;
                }
                gLabels.appendChild(textEl(Number(node.branchLength).toFixed(4), x, y, 'middle', L.branchLengthColor,
                    L.branchLengthSize * self.labelSizeScale, L.branchLengthFont, L.branchLengthWeight));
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
            if (!g.isCircular) {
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
            if (!g.isCircular) {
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

    // ─── Preset "Estilo FigTree": figura de publicação ──────────────────────
    MyTreesViz.applyFigTreePreset = function () {
        this.layout = 'rectangular-phylogram';
        this.alignTipLabels = false;
        this.showGuideLines = true;
        this.italicTaxa = true;
        this.cleanTaxaNames = true;
        this.showNodeDots = false;
        this.showScaleBar = true;
        this.backgroundColor = '#ffffff';
        this.defaultBranchColor = '#000000';
        this.defaultBranchWidth = 1.5;
        this.rootStemLength = 20;
        this.tipMarkers = { show: false, shape: 'circle', color: '#000000', size: 3 };
        Object.assign(this.labelsConfig, {
            showTaxa: true,
            taxaFont: "'Times New Roman', Times, serif", taxaSize: 13, taxaColor: '#000000', taxaWeight: '400',
            showBootstrap: true,
            bootstrapFont: "'Times New Roman', Times, serif", bootstrapSize: 11, bootstrapColor: '#000000', bootstrapWeight: '400'
        });
        this.nodeStyles = new Map();
        rerenderDefault();
    };

    window.MyTreesViz = MyTreesViz;

})(window);
