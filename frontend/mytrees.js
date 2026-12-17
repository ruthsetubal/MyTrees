/**
 * Motor filogenético do navegador, usado quando o servidor não responde:
 * leitura de matrizes, distâncias (p, Hamming, JC69, K2P, F84, TN93, LogDet),
 * UPGMA/WPGMA, NJ e uma ML simples (JC69, pruning).
 * FM, ME, BIONJ, a busca de parcimônia e a ML completa ficam no servidor.
 */
(function (window) {
    'use strict';

    const E = {};

    // ─── Árvore ──────────────────────────────────────────────────────────────

    class TreeNode {
        constructor(name = null, branchLength = null) {
            this.name = name;
            this.branchLength = branchLength;
            this.children = [];
            this.parent = null;
            this.metadata = {};
        }

        isLeaf() {
            return this.children.length === 0;
        }

        addChild(child) {
            child.parent = this;
            this.children.push(child);
        }

        removeChild(child) {
            const i = this.children.indexOf(child);
            if (i !== -1) {
                this.children.splice(i, 1);
                child.parent = null;
            }
        }

        /** Newick sem o ';'. O suporte vira rótulo do nó interno: (A,B)95:0.01 */
        toNewick() {
            const length = this.branchLength !== null ? ':' + this.branchLength.toFixed(6) : '';
            if (this.isLeaf()) return (this.name ? this.name.replace(/[():;,]/g, '_') : '') + length;
            const sup = this.metadata.support;
            const label = typeof sup === 'number' && isFinite(sup) ? String(Math.round(sup)) : '';
            return '(' + this.children.map(c => c.toNewick()).join(',') + ')' + label + length;
        }
    }

    E.TreeNode = TreeNode;

    /** Newick sem raiz (com ';'): a raiz de grau 2 é desfeita e o nó central
     *  fica com três ou mais ramos, como (A,B,(C,D)); */
    E.unrootedNewick = function (tree) {
        const [a, b] = tree.children;
        const inner = tree.children.length !== 2 ? null : !a.isLeaf() ? a : !b.isLeaf() ? b : null;
        if (!inner) return tree.toNewick() + ';';
        const other = inner === a ? b : a;
        const length = (inner.branchLength === null && other.branchLength === null) ? null
            : (inner.branchLength || 0) + (other.branchLength || 0);
        // o ramo único que sobra carrega o suporte da mesma bipartição
        const joined = Object.assign(Object.create(TreeNode.prototype), other, {
            branchLength: length,
            metadata: Object.assign({}, other.metadata, { support: other.metadata.support ?? inner.metadata.support })
        });
        return '(' + [joined, ...inner.children].map(c => c.toNewick()).join(',') + ');';
    };

    /** Reconstrói a árvore enviada pelo servidor (TreeNode.to_dict), com os
     *  metadados dos nós internos que o Newick perderia. */
    E.dictToTreeNode = function dictToTreeNode(d) {
        if (!d) return null;
        const node = new TreeNode(d.name || null, d.length ?? null);
        node.metadata = d.metadata ? JSON.parse(JSON.stringify(d.metadata)) : {};
        for (const c of d.children || []) {
            const child = dictToTreeNode(c);
            if (child) node.addChild(child);
        }
        return node;
    };

    const NEWICK_TOKEN = /\[[^\]]*\]|'(?:[^']|'')*'|[(),:;]|[^\s(),:;\[']+/g;

    /** Newick com nomes entre aspas, comentários [..], rótulos internos e
     *  comprimentos de ramo. Lança erro se o texto estiver malformado. */
    E.parseNewick = function (text) {
        const tokens = (String(text).match(NEWICK_TOKEN) || []).filter(t => t[0] !== '[');
        if (!tokens.length) throw new Error('Newick vazio.');
        const root = new TreeNode();
        let node = root, expectLength = false;
        for (const tok of tokens) {
            if (tok === ';') break;
            if (tok === ':') { expectLength = true; continue; }
            if (tok === '(') {
                const child = new TreeNode();
                node.addChild(child);
                node = child;
            } else if (tok === ',') {
                if (!node.parent) throw new Error('Newick inválido: vírgula fora de parênteses.');
                const sibling = new TreeNode();
                node.parent.addChild(sibling);
                node = sibling;
            } else if (tok === ')') {
                if (!node.parent) throw new Error('Newick inválido: parênteses desbalanceados.');
                node = node.parent;
            } else if (expectLength) {
                const v = Number(tok);
                if (!isFinite(v)) throw new Error('Comprimento de ramo inválido: ' + tok);
                node.branchLength = v;
            } else {
                node.name = tok[0] === "'" ? tok.slice(1, -1).replace(/''/g, "'") : tok;
            }
            expectLength = false;
        }
        if (node !== root) throw new Error('Newick inválido: parênteses desbalanceados.');
        return root;
    };

    // ─── Distâncias ──────────────────────────────────────────────────────────

    const SATURATED = 5.0;   // teto quando a correção não é definida (saturação)
    const NUC = { A: 0, C: 1, G: 2, T: 3, U: 3 };
    const MISSING = new Set(['-', '?', '.', 'N', 'X']);
    const IUPAC_AMBIG = new Set(['R', 'Y', 'K', 'M', 'S', 'W', 'B', 'D', 'H', 'V']);

    function getBaseFrequencies(seqs) {
        const counts = { A: 0, C: 0, G: 0, T: 0 };
        let total = 0;
        for (const seq of seqs) {
            for (const ch of seq.toUpperCase()) {
                if (ch in counts) { counts[ch]++; total++; }
            }
        }
        if (total === 0) return { A: 0.25, C: 0.25, G: 0.25, T: 0.25 };
        return { A: counts.A / total, C: counts.C / total, G: counts.G / total, T: counts.T / total };
    }

    /** Pares de bases comparáveis (as duas em ACGT/U): gaps, ausentes e
     *  ambíguos ficam de fora, deleção par a par. */
    function nucPairs(s1, s2) {
        const out = [];
        const len = Math.min(s1.length, s2.length);
        for (let i = 0; i < len; i++) {
            const a = NUC[s1[i].toUpperCase()], b = NUC[s2[i].toUpperCase()];
            if (a !== undefined && b !== undefined) out.push([a, b]);
        }
        return out;
    }

    const isPurine = x => x === 0 || x === 2;

    /** Proporções de transições (P) e transversões (Q) entre bases válidas. */
    function countPQ(s1, s2) {
        const pairs = nucPairs(s1, s2);
        let ts = 0, tv = 0;
        for (const [a, b] of pairs) {
            if (a === b) continue;
            if (isPurine(a) === isPurine(b)) ts++; else tv++;
        }
        const n = pairs.length;
        return { n, P: n ? ts / n : 0, Q: n ? tv / n : 0 };
    }

    /** Proporção de sítios diferentes; em DNA também ignora códigos ambíguos. */
    function pDistance(s1, s2, nucleotide = true) {
        let n = 0, diffs = 0;
        const len = Math.min(s1.length, s2.length);
        for (let i = 0; i < len; i++) {
            let a = s1[i].toUpperCase(), b = s2[i].toUpperCase();
            if (a === 'U') a = 'T';
            if (b === 'U') b = 'T';
            if (MISSING.has(a) || MISSING.has(b)) continue;
            if (nucleotide && (IUPAC_AMBIG.has(a) || IUPAC_AMBIG.has(b))) continue;
            n++;
            if (a !== b) diffs++;
        }
        return n === 0 ? 0.0 : diffs / n;
    }

    /** Número de estados diferentes, sem modelo: a métrica dos dados morfológicos. */
    function hammingDistance(s1, s2) {
        const gap = c => c === '-' || c === '?' || c === '.';
        let diffs = 0;
        const len = Math.min(s1.length, s2.length);
        for (let i = 0; i < len; i++) {
            const a = s1[i].toUpperCase(), b = s2[i].toUpperCase();
            if (!gap(a) && !gap(b) && a !== b) diffs++;
        }
        return diffs;
    }

    /** Jukes & Cantor (1969). */
    function jc69(s1, s2) {
        const { n, P, Q } = countPQ(s1, s2);
        const p = P + Q;
        if (n === 0 || p === 0) return 0.0;
        const arg = 1.0 - (4.0 / 3.0) * p;
        return arg <= 0 ? SATURATED : -0.75 * Math.log(arg);
    }

    /** Kimura (1980), dois parâmetros. */
    function k2p(s1, s2) {
        const { n, P, Q } = countPQ(s1, s2);
        if (n === 0) return 0.0;
        const v1 = 1.0 - 2.0 * P - Q, v2 = 1.0 - 2.0 * Q;
        if (v1 <= 0 || v2 <= 0) return SATURATED;
        return Math.max(0, -0.5 * Math.log(v1) - 0.25 * Math.log(v2));
    }

    /** Felsenstein (1984), como o dnadist do PHYLIP:
     *    A = πCπT/πY + πAπG/πR,  B = πCπT + πAπG,  C = πRπY
     *    d = -2A·ln(1 - P/(2A) - (A-B)·Q/(2AC)) + 2(A-B-C)·ln(1 - Q/(2C))  */
    function f84(s1, s2, freqs = getBaseFrequencies([s1, s2])) {
        const { A: fA, C: fC, G: fG, T: fT } = freqs;
        const fR = fA + fG, fY = fC + fT;
        if (!(fR > 0) || !(fY > 0)) return k2p(s1, s2);
        const { n, P, Q } = countPQ(s1, s2);
        if (n === 0) return 0.0;
        const A = fC * fT / fY + fA * fG / fR;
        const B = fC * fT + fA * fG;
        const C = fR * fY;
        const v1 = 1.0 - P / (2.0 * A) - (A - B) * Q / (2.0 * A * C);
        const v2 = 1.0 - Q / (2.0 * C);
        if (v1 <= 0 || v2 <= 0) return SATURATED;
        return Math.max(0, -2.0 * A * Math.log(v1) + 2.0 * (A - B - C) * Math.log(v2));
    }

    /** Tamura & Nei (1993), com frequências empíricas, igual ao servidor. */
    function tn93(s1, s2, freqs = getBaseFrequencies([s1, s2])) {
        const { A: fA, C: fC, G: fG, T: fT } = freqs;
        const fR = fA + fG, fY = fC + fT;
        if (!(Math.min(fA, fC, fG, fT) > 0)) return k2p(s1, s2);
        const pairs = nucPairs(s1, s2);
        const n = pairs.length;
        if (n === 0) return 0.0;
        let ag = 0, ct = 0, tv = 0;
        for (const [a, b] of pairs) {
            if (a === b) continue;
            if (a + b === 2 && a !== 1) ag++;          // A(0) ↔ G(2)
            else if (a + b === 4 && a !== 2) ct++;     // C(1) ↔ T(3)
            else tv++;
        }
        const P1 = ag / n, P2 = ct / n, Q = tv / n;
        const w1 = 1 - fR * P1 / (2 * fA * fG) - Q / (2 * fR);
        const w2 = 1 - fY * P2 / (2 * fC * fT) - Q / (2 * fY);
        const w3 = 1 - Q / (2 * fR * fY);
        if (w1 <= 0 || w2 <= 0 || w3 <= 0) return SATURATED;
        const d = -(2 * fA * fG / fR) * Math.log(w1)
                  - (2 * fC * fT / fY) * Math.log(w2)
                  - 2 * (fR * fY - fA * fG * fY / fR - fC * fT * fR / fY) * Math.log(w3);
        return Math.max(0, d);
    }

    /** Determinante 4×4 por eliminação de Gauss com pivoteamento parcial. */
    function det4(F) {
        const M = F.map(r => r.slice());
        let det = 1;
        for (let c = 0; c < 4; c++) {
            let piv = c;
            for (let r = c + 1; r < 4; r++) if (Math.abs(M[r][c]) > Math.abs(M[piv][c])) piv = r;
            if (Math.abs(M[piv][c]) < 1e-15) return 0;
            if (piv !== c) { [M[piv], M[c]] = [M[c], M[piv]]; det = -det; }
            det *= M[c][c];
            for (let r = c + 1; r < 4; r++) {
                const f = M[r][c] / M[c][c];
                for (let k = c; k < 4; k++) M[r][k] -= f * M[c][k];
            }
        }
        return det;
    }

    /** LogDet / paralinear (Lockhart et al. 1994):
     *    d = -1/4 · [ln det F - 1/2 · (ln Π fx + ln Π fy)]  */
    function logdet(s1, s2) {
        const pairs = nucPairs(s1, s2);
        const n = pairs.length;
        if (n === 0) return 0.0;
        const F = Array.from({ length: 4 }, () => [0, 0, 0, 0]);
        for (const [a, b] of pairs) F[a][b] += 1 / n;
        const d = det4(F);
        if (!(d > 0)) return SATURATED;
        let lx = 0, ly = 0;
        for (let i = 0; i < 4; i++) {
            const fx = F[i].reduce((s, v) => s + v, 0);
            const fy = F[0][i] + F[1][i] + F[2][i] + F[3][i];
            if (fx <= 0 || fy <= 0) return SATURATED;
            lx += Math.log(fx);
            ly += Math.log(fy);
        }
        return Math.max(0, -0.25 * (Math.log(d) - 0.5 * (lx + ly)));
    }

    /** Nucleotídeos se ≥ 90% dos estados forem A/C/G/T/U/N ou códigos IUPAC. */
    function looksNucleotide(seqs) {
        let nuc = 0, total = 0;
        for (const s of seqs) {
            for (const ch of s.toUpperCase()) {
                if (ch === '-' || ch === '?' || ch === '.') continue;
                total++;
                if ('ACGTUN'.includes(ch) || IUPAC_AMBIG.has(ch)) nuc++;
            }
        }
        return total === 0 || nuc / total >= 0.9;
    }

    const DISTANCES = {
        'hamming': hammingDistance,
        'none': hammingDistance,
        'p-distance': (a, b, ctx) => pDistance(a, b, ctx.nucleotide),
        'K2P': k2p,
        'F84': (a, b, ctx) => f84(a, b, ctx.freqs),
        'TN93': (a, b, ctx) => tn93(a, b, ctx.freqs),
        'LogDet': logdet,
    };

    E.getBaseFrequencies = getBaseFrequencies;
    E.looksNucleotide = looksNucleotide;
    E.SATURATED_DISTANCE = SATURATED;

    E.computeDistanceMatrix = function (seqs, model = 'JC69') {
        const taxa = Object.keys(seqs);
        const n = taxa.length;
        const values = taxa.map(t => String(seqs[t] || ''));
        const ctx = {
            freqs: getBaseFrequencies(values.map(s => s.toUpperCase().replace(/U/g, 'T'))),
            nucleotide: looksNucleotide(values),
        };
        const distance = Object.hasOwn(DISTANCES, model) ? DISTANCES[model] : jc69;
        const counted = distance !== hammingDistance;
        const matrix = Array.from({ length: n }, () => Array(n).fill(0.0));
        let saturated = 0;
        for (let i = 0; i < n; i++) {
            for (let j = i + 1; j < n; j++) {
                const d = distance(values[i], values[j], ctx);
                if (counted && d === SATURATED) saturated++;
                matrix[i][j] = matrix[j][i] = parseFloat(d.toFixed(6));
            }
        }
        const stats = analyzeMatrixStats(taxa, matrix);
        stats.saturated_pairs = saturated;
        stats.nucleotide = ctx.nucleotide;
        return { taxa, matrix, stats };
    };

    function analyzeMatrixStats(taxa, matrix) {
        const n = taxa.length;
        const vals = [];
        for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) vals.push(matrix[i][j]);
        if (vals.length === 0) return {};
        const mean = vals.reduce((a, b) => a + b, 0) / vals.length;
        const variance = vals.reduce((a, b) => a + Math.pow(b - mean, 2), 0) / vals.length;

        const tol = 1e-5;
        let violations = 0;
        for (let i = 0; i < n; i++) {
            for (let j = i + 1; j < n; j++) {
                for (let k = j + 1; k < n; k++) {
                    if (matrix[i][j] > matrix[i][k] + matrix[k][j] + tol) violations++;
                    if (matrix[i][k] > matrix[i][j] + matrix[j][k] + tol) violations++;
                    if (matrix[j][k] > matrix[j][i] + matrix[i][k] + tol) violations++;
                }
            }
        }
        const round6 = x => parseFloat(x.toFixed(6));
        return {
            n_taxa: n,
            min_distance: round6(Math.min(...vals)),
            max_distance: round6(Math.max(...vals)),
            mean_distance: round6(mean),
            std_distance: round6(Math.sqrt(variance)),
            is_symmetric: true,
            triangle_violations: violations,
            n_pairs: vals.length,
        };
    }

    E.analyzeMatrixStats = analyzeMatrixStats;

    // ─── Leitura de matrizes ─────────────────────────────────────────────────

    E.parseFASTA = function (text) {
        const seqs = {};
        let current = null;
        for (const raw of text.split('\n')) {
            const line = raw.trim();
            if (!line) continue;
            if (line[0] === '>') {
                current = line.slice(1).trim();
                seqs[current] = '';
            } else if (current) {
                seqs[current] += line.replace(/\s/g, '');
            }
        }
        return seqs;
    };

    /** PHYLIP sequencial ou intercalado; sem cabeçalho numérico, cai no FASTA. */
    E.parsePHYLIPAlignment = function (text) {
        const lines = text.split('\n').map(l => l.trim()).filter(Boolean);
        if (!lines.length) return {};
        const header = lines[0].split(/\s+/);
        const ntax = parseInt(header[0]);
        if (header.length < 2 || isNaN(ntax)) return E.parseFASTA(text);

        const seqs = {};
        const names = [];
        let i = 1;
        for (; i < lines.length && names.length < ntax; i++) {
            const parts = lines[i].split(/\s+/);
            if (parts.length < 2) continue;
            seqs[parts[0]] = parts.slice(1).join('');
            names.push(parts[0]);
        }
        // blocos seguintes: na mesma ordem, com ou sem o nome no início
        for (let k = 0; i < lines.length; i++, k++) {
            const parts = lines[i].split(/\s+/);
            const name = names[k % ntax];
            seqs[name] += (parts[0] === name && parts.length >= 2 ? parts.slice(1) : parts).join('');
        }
        return seqs;
    };

    /** Polimorfismos, incertezas e '.' viram '?' nesta leitura rápida. */
    function cleanStates(s) {
        if (!s) return '';
        return s
            .replace(/\[[^\]]*\]/g, '?')
            .replace(/\([^)]*\)/g, '?')
            .replace(/\{[^}]*\}/g, '?')
            .replace(/\d+[/&,]\d+/g, '?')
            .replace(/\./g, '?')
            .replace(/\s+/g, '');
    }

    const STATE_TOKEN = /^(\d+|[A-Za-z]|-|\?|\.|\d+\/\d+|\d+&\d+|\[[^\]]*\]|\([^)]*\)|\{[^}]*\})$/;
    const unquote = s => s.replace(/^['"]|['"]$/g, '');

    /** Separa uma linha da matriz em { name, states }. Aceita CSV, nome entre
     *  aspas, estados contíguos ou estados separados por espaço. */
    function splitTaxonAndStates(line) {
        line = (line || '').trim();
        if (!line) return null;

        if (line.includes(',') && line[0] !== '#' && line[0] !== '[') {
            const parts = line.split(',').map(p => p.trim());
            return { name: unquote(parts[0]), states: cleanStates(parts.slice(1).join('')) };
        }

        const quoted = line.match(/^\s*(['"])(.*?)\1\s*(.*)$/);
        if (quoted) return { name: quoted[2].trim(), states: cleanStates(quoted[3]) };

        const tokens = line.split(/\s+/);
        if (tokens.length < 2) return null;

        const last = tokens[tokens.length - 1];
        if (last.length > 1 && /^[0-9A-Za-z\-?./[\](){}&]+$/.test(last) && /[0-9?\-.]/.test(last)) {
            return { name: tokens.slice(0, -1).join(' '), states: cleanStates(last) };
        }

        // estados separados por espaço, lidos do fim; letras só depois de outro estado
        let idx = tokens.length - 1;
        const states = [];
        for (; idx >= 1; idx--) {
            const tok = tokens[idx];
            if (!STATE_TOKEN.test(tok)) break;
            const letter = /^[A-Za-z]$/.test(tok);
            if (letter && !states.length) break;
            states.push(tok);
        }
        if (states.length) {
            return { name: tokens.slice(0, idx + 1).join(' '), states: cleanStates(states.reverse().join('')) };
        }
        return { name: unquote(tokens[0]), states: cleanStates(tokens.slice(1).join('')) };
    }

    /** Linhas → { táxon: estados }, juntando blocos intercalados do mesmo táxon. */
    function collectRows(lines, accept = () => true, maxTaxa = Infinity) {
        const seqs = new Map();
        for (const line of lines) {
            const row = splitTaxonAndStates(line);
            if (!row || !row.name || !row.states || !accept(row.states)) continue;
            if (seqs.has(row.name)) seqs.set(row.name, seqs.get(row.name) + row.states);
            else if (seqs.size < maxTaxa) seqs.set(row.name, row.states);
        }
        return seqs;
    }

    E.parseNEXUS = function (text) {
        text = (text || '').replace(/\[.*?\]/gs, ' ');
        const m = text.match(/\bMATRIX\b(.*?);/is) || text.match(/\bMATRIX\b(.*?)(\bEND\b|;|$)/is);
        if (!m) return {};
        const lines = m[1].split(/\r?\n/).map(l => l.trim()).filter(l => l && l[0] !== ';');
        return Object.fromEntries(collectRows(lines));
    };

    E.parseXread = function (text) {
        const m = (text || '').match(/\bxread\b/i);
        if (!m) return {};
        let lines = text.slice(m.index + m[0].length).split(/\r?\n/);
        // linha de dimensões "nchar ntax"
        let ntax = Infinity;
        const dim = lines.findIndex(l => /\b\d+\s+\d+\b/.test(l) && !/[A-Za-z]/.test(l.replace(/xread|nstates/gi, '')));
        if (dim !== -1) {
            ntax = parseInt(lines[dim].match(/\b(\d+)\s+(\d+)\b/)[2], 10);
            lines = lines.slice(dim + 1);
        }
        lines = lines.map(l => l.trim()).filter(Boolean);
        const end = lines.findIndex(l => l[0] === ';');
        if (end !== -1) lines = lines.slice(0, end);
        return Object.fromEntries(collectRows(lines, s => /[0-9?\-ACGT]/i.test(s), ntax));
    };

    const HEADER_NAMES = new Set(['taxon', 'taxa', 'species', 'especie', 'name', 'character', 'characters']);
    const COMMENT_PREFIXES = ['#', '//', '/*', '!', '['];

    /** Tabela simples (espaços, tabulação ou CSV), uma linha por táxon. */
    E.parseCharacterMatrix = function (text) {
        const lines = (text || '').split(/\r?\n/).map(l => l.trim())
            .filter(l => l && !COMMENT_PREFIXES.some(c => l.startsWith(c)));
        const seqs = collectRows(lines, s => /[0-9?\-.]/.test(s));
        const first = seqs.keys().next().value;
        if (first !== undefined && HEADER_NAMES.has(first.toLowerCase())) seqs.delete(first);
        return Object.fromEntries(seqs);
    };

    const nonEmpty = o => Object.keys(o).length > 0;

    E.parseAlignmentAuto = function (text) {
        const s = (text || '').trim();
        if (!s) return {};
        if (s[0] === '>') return E.parseFASTA(s);
        const attempts = [];
        if (/\bxread\b/i.test(s)) attempts.push(E.parseXread);
        if (s.toUpperCase().startsWith('#NEXUS') || /\bMATRIX\b/i.test(s)) attempts.push(E.parseNEXUS);
        if (/^\d+\s+\d+$/.test(s.split(/\r?\n/)[0].trim())) attempts.push(E.parsePHYLIPAlignment);
        attempts.push(E.parseCharacterMatrix);
        for (const parse of attempts) {
            const res = parse(s);
            if (nonEmpty(res)) return res;
        }
        return {};
    };

    /** Matriz de distâncias em PHYLIP (espaços) ou CSV, com linha de contagem
     *  e/ou cabeçalho de colunas opcionais. */
    E.parsePHYLIPMatrix = function (text) {
        const lines = text.split(/\r?\n/).map(l => l.trim()).filter(Boolean);
        if (!lines.length) return { taxa: [], matrix: [] };
        const tok = l => l.replace(/[;,\t]+/g, ' ').trim().split(/\s+/);
        const isNum = s => s !== '' && !isNaN(Number(s));
        const first = tok(lines[0]);
        const skipFirst = (first.length === 1 && /^\d+$/.test(first[0])) ||
                          (first.length > 1 && first.every(s => !isNum(s)));
        const taxa = [], matrix = [];
        for (const line of lines.slice(skipFirst ? 1 : 0)) {
            const parts = tok(line);
            if (parts.length < 2) continue;
            taxa.push(parts[0]);
            matrix.push(parts.slice(1).map(Number).filter(x => !isNaN(x)));
        }
        return { taxa, matrix };
    };

    // ─── Árvores de distância ────────────────────────────────────────────────

    /** Remove as linhas/colunas u e v e acrescenta o novo grupo no fim. */
    function mergeRows(matrix, u, v, row) {
        const keep = matrix.map((_, i) => i).filter(i => i !== u && i !== v);
        const out = keep.map((i, a) => [...keep.map(j => matrix[i][j]), row[a]]);
        out.push([...row, 0.0]);
        return out;
    }

    const without = (arr, u, v) => arr.filter((_, i) => i !== u && i !== v);

    function closestPair(m, score) {
        let best = Infinity, u = -1, v = -1;
        for (let i = 0; i < m.length; i++) {
            for (let j = i + 1; j < m.length; j++) {
                const s = score(i, j);
                if (s < best) { best = s; u = i; v = j; }
            }
        }
        return [u, v, best];
    }

    E.upgma = function (taxa, dMatrix, weighted = false) {
        let matrix = dMatrix.map(r => r.slice());
        let nodes = taxa.map(name => new TreeNode(name));
        let sizes = nodes.map(() => 1);
        while (nodes.length > 1) {
            const [u, v, d] = closestPair(matrix, (i, j) => matrix[i][j]);
            if (u === -1) break;
            const height = d / 2.0;
            const parent = new TreeNode();
            for (const child of [nodes[u], nodes[v]]) {
                child.branchLength = Math.max(0.0, height - (child.metadata.height || 0.0));
                parent.addChild(child);
            }
            parent.metadata.height = height;
            const su = sizes[u], sv = sizes[v], size = su + sv;
            const row = [];
            for (let i = 0; i < nodes.length; i++) {
                if (i === u || i === v) continue;
                row.push(weighted ? (matrix[u][i] + matrix[v][i]) / 2.0
                                  : (su * matrix[u][i] + sv * matrix[v][i]) / size);
            }
            matrix = mergeRows(matrix, u, v, row);
            nodes = [...without(nodes, u, v), parent];
            sizes = [...without(sizes, u, v), size];
        }
        return nodes[0];
    };

    E.neighborJoining = function (taxa, dMatrix) {
        let matrix = dMatrix.map(r => r.slice());
        let nodes = taxa.map(name => new TreeNode(name));
        while (nodes.length > 2) {
            const n = nodes.length;
            const r = matrix.map(row => row.reduce((a, b) => a + b, 0.0));
            const [u, v] = closestPair(matrix, (i, j) => (n - 2) * matrix[i][j] - r[i] - r[j]);
            if (u === -1) break;
            const duv = matrix[u][v];
            let bu = 0.5 * duv + (r[u] - r[v]) / (2.0 * (n - 2));
            let bv = duv - bu;
            // ramo negativo vira zero e a diferença passa ao irmão (Kuhner & Felsenstein 1994)
            if (bu < 0) { bu = 0; bv = Math.max(0, duv); }
            else if (bv < 0) { bv = 0; bu = Math.max(0, duv); }
            nodes[u].branchLength = bu;
            nodes[v].branchLength = bv;
            const parent = new TreeNode();
            parent.addChild(nodes[u]);
            parent.addChild(nodes[v]);
            const row = [];
            for (let i = 0; i < n; i++) {
                if (i !== u && i !== v) row.push(0.5 * (matrix[u][i] + matrix[v][i] - duv));
            }
            matrix = mergeRows(matrix, u, v, row);
            nodes = [...without(nodes, u, v), parent];
        }
        if (nodes.length !== 2) return nodes[0];
        const root = new TreeNode();
        for (const child of nodes) {
            child.branchLength = Math.max(0, matrix[0][1] / 2.0);
            root.addChild(child);
        }
        return root;
    };

    // ─── Verossimilhança ─────────────────────────────────────────────────────

    const BASE = { A: 0, C: 1, G: 2, T: 3 };

    /** ln L sob JC69 (pruning de Felsenstein), arredondado a 6 casas. */
    function jcLogLikelihood(tree, rows, seqLen, freqs) {
        const partial = node => {
            if (node.isLeaf()) {
                const seq = rows[node.name.toUpperCase()] || '-'.repeat(seqLen);
                return Array.from({ length: seqLen }, (_, i) => {
                    const b = BASE[seq[i]];
                    return b === undefined ? [1.0, 1.0, 1.0, 1.0] : [0, 1, 2, 3].map(k => (k === b ? 1.0 : 0.0));
                });
            }
            const kids = node.children.map(c => {
                const t = Math.max(0.0, c.branchLength !== null ? c.branchLength : 0.1);
                const e = Math.exp(-4.0 / 3.0 * t);
                const same = 0.25 + 0.75 * e, diff = 0.25 - 0.25 * e;
                return { L: partial(c), P: [0, 1, 2, 3].map(i => [0, 1, 2, 3].map(j => (i === j ? same : diff))) };
            });
            return Array.from({ length: seqLen }, (_, site) => {
                const probs = [1.0, 1.0, 1.0, 1.0];
                for (const { L, P } of kids) {
                    const x = L[site];
                    for (let i = 0; i < 4; i++) {
                        let s = 0.0;
                        for (let j = 0; j < 4; j++) s += P[i][j] * x[j];
                        probs[i] *= s;
                    }
                }
                return probs;
            });
        };
        const root = partial(tree);
        const pi = ['A', 'C', 'G', 'T'].map(b => freqs[b] || 0.25);
        let lnL = 0.0;
        for (const probs of root) {
            let site = 0.0;
            for (let i = 0; i < 4; i++) site += probs[i] * pi[i];
            lnL += site > 0 ? Math.log(site) : -100.0;
        }
        return parseFloat(lnL.toFixed(6));
    }

    /** Árvore NJ com os ramos ajustados por subida de encosta em ln L (JC69). */
    E.maximumLikelihood = function (seqs, model = 'JC69') {
        const taxa = Object.keys(seqs);
        const tree = E.neighborJoining(taxa, E.computeDistanceMatrix(seqs, model).matrix);
        const rows = {};
        for (const t of taxa) rows[t.toUpperCase()] = seqs[t].toUpperCase();
        const seqLen = seqs[taxa[0]].length;
        const freqs = getBaseFrequencies(Object.values(seqs));
        const lnL = () => jcLogLikelihood(tree, rows, seqLen, freqs);

        const branches = [];
        (function gather(node) {
            for (const c of node.children) { branches.push(c); gather(c); }
        })(tree);

        const MIN_BL = 0.0001;
        let best = lnL(), step = 0.05;
        for (let iter = 0; iter < 15; iter++) {
            let improved = false;
            for (const node of branches) {
                const bl = node.branchLength !== null ? node.branchLength : 0.1;
                const upBl = Math.max(MIN_BL, bl + step), downBl = Math.max(MIN_BL, bl - step);
                node.branchLength = upBl;
                const up = lnL();
                node.branchLength = downBl;
                const down = lnL();
                if (up > best && up > down) { best = up; node.branchLength = upBl; improved = true; }
                else if (down > best) { best = down; node.branchLength = downBl; improved = true; }
                else node.branchLength = bl;
            }
            if (!improved) {
                step /= 2.0;
                if (step < 0.001) break;
            }
        }
        tree.metadata.log_likelihood = best;
        tree.metadata.method = 'Maximum Likelihood';
        return tree;
    };

    // ─── Estatísticas ────────────────────────────────────────────────────────

    E.treeStats = function (tree) {
        const nodes = [];
        (function gather(node) { nodes.push(node); node.children.forEach(gather); })(tree);
        const leaves = nodes.filter(n => n.isLeaf());
        const lengths = nodes.map(n => n.branchLength).filter(x => x !== null);
        const total = lengths.reduce((a, b) => a + b, 0.0);
        const depth = node => (node.isLeaf() ? 0 : 1 + Math.max(...node.children.map(depth)));
        return {
            n_taxa: leaves.length,
            n_leaves: leaves.length,
            n_internal: nodes.length - leaves.length,
            total_branch_length: parseFloat(total.toFixed(6)),
            mean_branch_length: parseFloat((lengths.length ? total / lengths.length : 0.0).toFixed(6)),
            tree_depth: depth(tree),
            taxa: leaves.map(l => l.name).filter(Boolean),
        };
    };

    window.MyTreesEngine = E;
})(window);
