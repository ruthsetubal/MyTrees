/**
 * MyTrees JS - Client-Side Phylogenetic Analysis Engine
 * Implements: UPGMA, WPGMA, NJ, Fitch Parsimony, Maximum Likelihood (Felsenstein's Pruning)
 * Distance Models: p-distance, JC69, K2P, F84, TN93, LogDet
 * (FM, ME, BIONJ e a ML completa com SH-aLRT ficam no servidor Python.)
 */

(function(window) {
    'use strict';

    const MyTreesEngine = {};

    // ─── TreeNode Data Structure ───────────────────────────────────────────────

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
            const index = this.children.indexOf(child);
            if (index !== -1) {
                this.children.splice(index, 1);
                child.parent = null;
            }
        }

        toNewick() {
            if (this.isLeaf()) {
                const namePart = this.name ? this.name.replace(/[\(\):;,]/g, '_') : "";
                if (this.branchLength !== null) {
                    return `${namePart}:${this.branchLength.toFixed(6)}`;
                }
                return namePart;
            } else {
                const childrenStr = this.children.map(c => c.toNewick()).join(",");
                // suporte (bootstrap / SH-aLRT) como rótulo do nó interno,
                // formato lido por FigTree, iTOL, Dendroscope e ape
                const sup = this.metadata ? this.metadata.support : undefined;
                const label = (typeof sup === 'number' && isFinite(sup)) ? String(Math.round(sup)) : '';
                if (this.branchLength !== null) {
                    return `(${childrenStr})${label}:${this.branchLength.toFixed(6)}`;
                }
                return `(${childrenStr})${label}`;
            }
        }

        clone() {
            const newNode = new TreeNode(this.name, this.branchLength);
            newNode.metadata = JSON.parse(JSON.stringify(this.metadata));
            for (const child of this.children) {
                newNode.addChild(child.clone());
            }
            return newNode;
        }
    }

    MyTreesEngine.TreeNode = TreeNode;

    /**
     * Rebuilds a TreeNode from the structured dict produced by the Python
     * backend's TreeNode.to_dict(). Unlike re-parsing Newick, this preserves
     * internal-node metadata such as bootstrap support. The backend field
     * `length` maps to this engine's `branchLength`.
     */
    MyTreesEngine.dictToTreeNode = function dictToTreeNode(d) {
        if (!d) return null;
        const len = (d.length !== undefined && d.length !== null) ? d.length : null;
        const node = new TreeNode(d.name ? d.name : null, len);
        node.metadata = d.metadata ? JSON.parse(JSON.stringify(d.metadata)) : {};
        if (Array.isArray(d.children)) {
            for (const childDict of d.children) {
                const child = dictToTreeNode(childDict);
                if (child) node.addChild(child);
            }
        }
        return node;
    };

    // ─── Distance Models ─────────────────────────────────────────────────────────

    function getBaseFrequencies(seqs) {
        const counts = { 'A': 0, 'C': 0, 'G': 0, 'T': 0 };
        let total = 0;
        for (const seq of seqs) {
            for (let i = 0; i < seq.length; i++) {
                const char = seq[i].toUpperCase();
                if (char in counts) {
                    counts[char]++;
                    total++;
                }
            }
        }
        if (total === 0) {
            return { 'A': 0.25, 'C': 0.25, 'G': 0.25, 'T': 0.25 };
        }
        return {
            'A': counts['A'] / total,
            'C': counts['C'] / total,
            'G': counts['G'] / total,
            'T': counts['T'] / total
        };
    }

    // Sítios comparáveis. Modelos de nucleotídeos (JC69, K2P, F84, LogDet) só
    // usam pares em que as DUAS bases são A, C, G ou T (U conta como T): gaps,
    // dados ausentes e códigos ambíguos (N, R, Y...) ficam de fora (deleção par
    // a par). Antes um "N" contra "A" contava como diferença, e no K2P/F84
    // como transversão.
    const NUC = { A: 0, C: 1, G: 2, T: 3, U: 3 };
    const MISSING = new Set(['-', '?', '.', 'N', 'X']);
    const IUPAC_AMBIG = new Set(['R', 'Y', 'K', 'M', 'S', 'W', 'B', 'D', 'H', 'V']);

    function nucPairs(seq1, seq2) {
        const out = [];
        const len = Math.min(seq1.length, seq2.length);
        for (let i = 0; i < len; i++) {
            const a = NUC[seq1[i].toUpperCase()], b = NUC[seq2[i].toUpperCase()];
            if (a !== undefined && b !== undefined) out.push([a, b]);
        }
        return out;
    }

    // Transições (A<->G, C<->T) e transversões entre bases válidas
    function countPQ(seq1, seq2) {
        const pairs = nucPairs(seq1, seq2);
        let ts = 0, tv = 0;
        for (const [a, b] of pairs) {
            if (a === b) continue;
            const aPur = (a === 0 || a === 2), bPur = (b === 0 || b === 2);
            if (aPur === bPur) ts++; else tv++;
        }
        const n = pairs.length;
        return { n, P: n ? ts / n : 0, Q: n ? tv / n : 0 };
    }

    // p-distância: proporção de sítios diferentes. Em DNA ignora gaps, ausentes
    // e ambíguos; em outros dados (morfológicos) ignora só gaps/ausentes.
    function pDistance(seq1, seq2, nucleotide = true) {
        let n = 0, diffs = 0;
        const len = Math.min(seq1.length, seq2.length);
        for (let i = 0; i < len; i++) {
            let a = seq1[i].toUpperCase(), b = seq2[i].toUpperCase();
            if (a === 'U') a = 'T';
            if (b === 'U') b = 'T';
            if (MISSING.has(a) || MISSING.has(b)) continue;
            if (nucleotide && (IUPAC_AMBIG.has(a) || IUPAC_AMBIG.has(b))) continue;
            n++;
            if (a !== b) diffs++;
        }
        return n === 0 ? 0.0 : diffs / n;
    }

    // Hamming: número absoluto de estados diferentes, SEM modelo evolutivo.
    // Métrica correta para dados morfológicos/discretos. Ignora '-', '?' e '.'.
    function hammingDistance(seq1, seq2) {
        let diffs = 0;
        const len = Math.min(seq1.length, seq2.length);
        for (let i = 0; i < len; i++) {
            const a = seq1[i].toUpperCase(), b = seq2[i].toUpperCase();
            if (a === '-' || a === '?' || a === '.' || b === '-' || b === '?' || b === '.') continue;
            if (a !== b) diffs++;
        }
        return diffs;
    }

    const SATURATED = 5.0;   // teto usado quando a correção não é definida (saturação)

    // Jukes & Cantor (1969)
    function jc69(seq1, seq2) {
        const { n, P, Q } = countPQ(seq1, seq2);
        if (n === 0) return 0.0;
        const p = P + Q;
        if (p === 0) return 0.0;
        const arg = 1.0 - (4.0 / 3.0) * p;
        return arg <= 0 ? SATURATED : -0.75 * Math.log(arg);
    }

    // Kimura (1980) 2 parâmetros
    function k2p(seq1, seq2) {
        const { n, P, Q } = countPQ(seq1, seq2);
        if (n === 0) return 0.0;
        const v1 = 1.0 - 2.0 * P - Q, v2 = 1.0 - 2.0 * Q;
        if (v1 <= 0 || v2 <= 0) return SATURATED;
        return Math.max(0, -0.5 * Math.log(v1) - 0.25 * Math.log(v2));
    }

    // Felsenstein (1984), como no dnadist do PHYLIP:
    //   A = πCπT/πY + πAπG/πR,  B = πCπT + πAπG,  C = πRπY
    //   d = -2A·ln(1 - P/(2A) - (A-B)·Q/(2AC)) + 2(A-B-C)·ln(1 - Q/(2C))
    // Com frequências iguais (0,25) a fórmula coincide com a do K2P.
    // A versão anterior usava -4A e 4(A-C), o que dava distâncias erradas.
    function f84(seq1, seq2, baseFreqs = null) {
        if (!baseFreqs) baseFreqs = getBaseFrequencies([seq1, seq2]);
        const fA = baseFreqs.A, fC = baseFreqs.C, fG = baseFreqs.G, fT = baseFreqs.T;
        const fR = fA + fG, fY = fC + fT;
        if (!(fR > 0) || !(fY > 0)) return k2p(seq1, seq2);
        const { n, P, Q } = countPQ(seq1, seq2);
        if (n === 0) return 0.0;
        const A = fC * fT / fY + fA * fG / fR;
        const B = fC * fT + fA * fG;
        const C = fR * fY;
        const v1 = 1.0 - P / (2.0 * A) - (A - B) * Q / (2.0 * A * C);
        const v2 = 1.0 - Q / (2.0 * C);
        if (v1 <= 0 || v2 <= 0) return SATURATED;
        return Math.max(0, -2.0 * A * Math.log(v1) + 2.0 * (A - B - C) * Math.log(v2));
    }

    // Tamura & Nei (1993), com frequências empíricas (como no MEGA); igual ao
    // tn93() do servidor. Com frequências iguais e P1 = P2 coincide com o K2P.
    function tn93(seq1, seq2, baseFreqs = null) {
        if (!baseFreqs) baseFreqs = getBaseFrequencies([seq1, seq2]);
        const fA = baseFreqs.A, fC = baseFreqs.C, fG = baseFreqs.G, fT = baseFreqs.T;
        const fR = fA + fG, fY = fC + fT;
        if (!(Math.min(fA, fC, fG, fT) > 0)) return k2p(seq1, seq2);
        const pairs = nucPairs(seq1, seq2);
        const n = pairs.length;
        if (n === 0) return 0.0;
        let ag = 0, ct = 0, tv = 0;
        for (const [a, b] of pairs) {
            if (a === b) continue;
            if (a + b === 2 && a !== 1) ag++;          // A(0)↔G(2)
            else if (a + b === 4 && a !== 2) ct++;     // C(1)↔T(3)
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

    function det4(F) {
        // eliminação de Gauss com pivoteamento parcial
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

    // LogDet / paralinear (Lockhart et al. 1994):
    //   d = -1/4 · [ ln det F - 1/2 · (ln Π fx + ln Π fy) ]
    // F é a tabela 4x4 de pares de bases dividida pelo nº de pares VÁLIDOS.
    function logdet(seq1, seq2) {
        const pairs = nucPairs(seq1, seq2);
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
            if (fx <= 0 || fy <= 0) return SATURATED;   // base ausente: determinante indefinido
            lx += Math.log(fx);
            ly += Math.log(fy);
        }
        return Math.max(0, -0.25 * (Math.log(d) - 0.5 * (lx + ly)));
    }

    // Detecta se o alinhamento é de nucleotídeos (≥ 90% A/C/G/T/U/N/gaps)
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

    MyTreesEngine.looksNucleotide = looksNucleotide;
    MyTreesEngine.SATURATED_DISTANCE = SATURATED;

    MyTreesEngine.computeDistanceMatrix = function(seqs, model = 'JC69') {
        const taxa = Object.keys(seqs);
        const n = taxa.length;
        const matrix = Array(n).fill(0).map(() => Array(n).fill(0.0));
        const values = taxa.map(t => String(seqs[t] || ''));
        const baseFreqs = getBaseFrequencies(values.map(s => s.toUpperCase().replace(/U/g, 'T')));
        const nucleotide = looksNucleotide(values);
        let saturated = 0;

        for (let i = 0; i < n; i++) {
            for (let j = i + 1; j < n; j++) {
                const s1 = values[i], s2 = values[j];
                let d;
                if (model === 'hamming' || model === 'none') d = hammingDistance(s1, s2);
                else if (model === 'p-distance') d = pDistance(s1, s2, nucleotide);
                else if (model === 'K2P') d = k2p(s1, s2);
                else if (model === 'F84') d = f84(s1, s2, baseFreqs);
                else if (model === 'TN93') d = tn93(s1, s2, baseFreqs);
                else if (model === 'LogDet') d = logdet(s1, s2);
                else d = jc69(s1, s2);
                if (d === SATURATED && model !== 'hamming' && model !== 'none') saturated++;
                const v = parseFloat(d.toFixed(6));
                matrix[i][j] = v;
                matrix[j][i] = v;
            }
        }

        const stats = analyzeMatrixStats(taxa, matrix);
        stats.saturated_pairs = saturated;
        stats.nucleotide = nucleotide;
        return { taxa, matrix, stats };
    };

    function analyzeMatrixStats(taxa, matrix) {
        const n = taxa.length;
        const vals = [];
        for (let i = 0; i < n; i++) {
            for (let j = i + 1; j < n; j++) {
                vals.push(matrix[i][j]);
            }
        }
        if (vals.length === 0) return {};
        const sum = vals.reduce((a, b) => a + b, 0);
        const mean = sum / vals.length;
        const variance = vals.reduce((a, b) => a + Math.pow(b - mean, 2), 0) / vals.length;
        const stdDev = Math.sqrt(variance);

        let violations = 0;
        for (let i = 0; i < n; i++) {
            for (let j = i + 1; j < n; j++) {
                for (let k = j + 1; k < n; k++) {
                    if (matrix[i][j] > matrix[i][k] + matrix[k][j] + 1e-5) violations++;
                    if (matrix[i][k] > matrix[i][j] + matrix[j][k] + 1e-5) violations++;
                    if (matrix[j][k] > matrix[j][i] + matrix[i][k] + 1e-5) violations++;
                }
            }
        }

        return {
            n_taxa: n,
            min_distance: parseFloat(Math.min(...vals).toFixed(6)),
            max_distance: parseFloat(Math.max(...vals).toFixed(6)),
            mean_distance: parseFloat(mean.toFixed(6)),
            std_distance: parseFloat(stdDev.toFixed(6)),
            is_symmetric: true,
            triangle_violations: violations,
            n_pairs: vals.length
        };
    }

    MyTreesEngine.analyzeMatrixStats = analyzeMatrixStats;

    // ─── Parsers ─────────────────────────────────────────────────────────────────

    MyTreesEngine.parseFASTA = function(text) {
        const seqs = {};
        let currentTaxon = null;
        const lines = text.split('\n');
        
        for (let line of lines) {
            line = line.trim();
            if (!line) continue;
            if (line.startsWith('>')) {
                currentTaxon = line.substring(1).trim();
                seqs[currentTaxon] = "";
            } else if (currentTaxon) {
                seqs[currentTaxon] += line.replace(/\s/g, "");
            }
        }
        return seqs;
    };

    MyTreesEngine.parsePHYLIPAlignment = function(text) {
        const lines = text.split('\n').map(l => l.trim()).filter(l => l.length > 0);
        if (lines.length === 0) return {};
        const header = lines[0].split(/\s+/);
        if (header.length < 2) return MyTreesEngine.parseFASTA(text);

        const numTaxa = parseInt(header[0]);
        if (isNaN(numTaxa)) return MyTreesEngine.parseFASTA(text);

        const seqs = {};
        const parsedTaxa = [];
        let i = 1;
        
        // Read initial round of sequences
        while (i < lines.length && parsedTaxa.length < numTaxa) {
            const parts = lines[i].split(/\s+/);
            if (parts.length >= 2) {
                const name = parts[0];
                const seq = parts.slice(1).join("");
                seqs[name] = seq;
                parsedTaxa.push(name);
            }
            i++;
        }

        // Interleaved contents continuation
        let idx = 0;
        while (i < lines.length) {
            const line = lines[i];
            const parts = line.split(/\s+/);
            if (parts.length > 0) {
                const targetTaxon = parsedTaxa[idx % numTaxa];
                // Check if interleaving rows carry names
                if (parts[0] === targetTaxon && parts.length >= 2) {
                    seqs[targetTaxon] += parts.slice(1).join("");
                } else {
                    seqs[targetTaxon] += parts.join("");
                }
                idx++;
            }
            i++;
        }

        return seqs;
    };

    function cleanCharacterStates(s) {
        if (!s) return "";
        return s
            .replace(/\[[^\]]*\]/g, '?')
            .replace(/\([^)]*\)/g, '?')
            .replace(/\{[^}]*\}/g, '?')
            .replace(/\d+[\/\&,]\d+/g, '?')
            .replace(/\./g, '?')
            .replace(/\s+/g, '');
    }

    function splitTaxonAndStates(line) {
        line = (line || "").trim();
        if (!line) return null;

        // CSV check
        if (line.includes(',') && !line.startsWith('#') && !line.startsWith('[')) {
            const parts = line.split(',').map(p => p.trim());
            if (parts.length >= 2) {
                const name = parts[0].replace(/^['"]|['"]$/g, '');
                const states = cleanCharacterStates(parts.slice(1).join(''));
                return { name, states };
            }
        }

        // Quoted taxon name: 'Taxon Name' or "Taxon Name"
        const m = line.match(/^\s*(['"])(.*?)\1\s*(.*)$/);
        if (m) {
            const name = m[2].trim();
            const states = cleanCharacterStates(m[3]);
            return { name, states };
        }

        // Unquoted: tokens
        const tokens = line.split(/\s+/);
        if (tokens.length < 2) return null;

        // If last token is a contiguous string of states
        const last = tokens[tokens.length - 1];
        if (last.length > 1 && /^[0-9A-Za-z\-\?\.\/\[\]\(\)\{\}\&]+$/.test(last) && /[0-9\?\-\.]/.test(last)) {
            const name = tokens.slice(0, -1).join(' ');
            return { name, states: cleanCharacterStates(last) };
        }

        // Space-separated states: scan backwards
        const stateTokens = [];
        let idx = tokens.length - 1;
        while (idx >= 1) {
            const tok = tokens[idx];
            if (/^(\d+|[A-Za-z]|-|\?|\.|\d+\/\d+|\d+&\d+|\[[^\]]*\]|\([^\)]*\)|\{[^\}]*\})$/.test(tok)) {
                if (/^\d+$/.test(tok) || ['-', '?', '.'].includes(tok) || tok.includes('/') || tok.includes('&') || ['[', '(', '{'].includes(tok[0])) {
                    stateTokens.push(tok);
                    idx--;
                    continue;
                } else if (tok.length === 1 && /^[A-Za-z]$/.test(tok) && stateTokens.length > 0) {
                    stateTokens.push(tok);
                    idx--;
                    continue;
                }
            }
            break;
        }

        if (stateTokens.length > 0) {
            stateTokens.reverse();
            const name = tokens.slice(0, idx + 1).join(' ');
            return { name, states: cleanCharacterStates(stateTokens.join('')) };
        }

        return {
            name: tokens[0].replace(/^['"]|['"]$/g, ''),
            states: cleanCharacterStates(tokens.slice(1).join(''))
        };
    }

    MyTreesEngine.parseNEXUS = function(text) {
        text = (text || '').replace(/\[.*?\]/gs, ' ');
        let m = text.match(/\bMATRIX\b(.*?);/is);
        if (!m) m = text.match(/\bMATRIX\b(.*?)(\bEND\b|;|$)/is);
        if (!m) return {};
        const body = m[1];
        const seqs = {};
        const order = [];
        for (const raw of body.split(/\r?\n/)) {
            const line = raw.trim();
            if (!line || line.startsWith(';')) continue;
            const res = splitTaxonAndStates(line);
            if (!res || !res.name || !res.states) continue;
            if (seqs[res.name]) {
                seqs[res.name] += res.states;
            } else {
                seqs[res.name] = res.states;
                order.push(res.name);
            }
        }
        const out = {};
        for (const n of order) out[n] = seqs[n];
        return out;
    };

    MyTreesEngine.parseTNT = function(text) {
        const m = (text || '').match(/\bxread\b/i);
        if (!m) return {};
        const rest = text.substring(m.index + m[0].length);
        const lines = rest.split(/\r?\n/);
        let dimIdx = null;
        let ntax = null;
        for (let i = 0; i < lines.length; i++) {
            const mm = lines[i].match(/\b(\d+)\s+(\d+)\b/);
            if (mm && !/[A-Za-z]/.test(lines[i].replace(/xread|nstates/gi, ''))) {
                dimIdx = i;
                ntax = parseInt(mm[2], 10);
                break;
            }
        }
        const dataLines = dimIdx !== null ? lines.slice(dimIdx + 1) : lines;
        const seqs = {};
        const order = [];
        for (const ln of dataLines) {
            const s = ln.trim();
            if (!s) continue;
            if (s[0] === ';') break;
            const res = splitTaxonAndStates(s);
            if (!res || !res.name || !res.states) continue;
            if (!/[0-9\?\-ACGT]/i.test(res.states)) continue;
            if (seqs[res.name]) {
                seqs[res.name] += res.states;
            } else if (ntax === null || order.length < ntax) {
                seqs[res.name] = res.states;
                order.push(res.name);
            }
        }
        const out = {};
        for (const n of order) out[n] = seqs[n];
        return out;
    };

    MyTreesEngine.parseCharacterMatrix = function(text) {
        const lines = (text || '').split(/\r?\n/).map(l => l.trim()).filter(l => l.length > 0);
        if (!lines.length) return {};
        const seqs = {};
        const order = [];
        for (const line of lines) {
            if (['#', '//', '/*', '!', '['].some(c => line.startsWith(c))) continue;
            const res = splitTaxonAndStates(line);
            if (!res || !res.name || !res.states) continue;
            if (!/[0-9\?\-\.]/.test(res.states)) continue;
            if (seqs[res.name]) {
                seqs[res.name] += res.states;
            } else {
                seqs[res.name] = res.states;
                order.push(res.name);
            }
        }
        if (order.length && ['taxon', 'taxa', 'species', 'especie', 'name', 'character', 'characters'].includes(order[0].toLowerCase())) {
            delete seqs[order[0]];
            order.shift();
        }
        const out = {};
        for (const n of order) out[n] = seqs[n];
        return out;
    };

    MyTreesEngine.parseAlignmentAuto = function(text) {
        const s = (text || '').trim();
        if (!s) return {};
        if (s.startsWith('>')) return MyTreesEngine.parseFASTA(s);
        if (/\bxread\b/i.test(s)) {
            const res = MyTreesEngine.parseTNT(s);
            if (Object.keys(res).length > 0) return res;
        }
        if (s.toUpperCase().startsWith('#NEXUS') || /\bMATRIX\b/i.test(s)) {
            const res = MyTreesEngine.parseNEXUS(s);
            if (Object.keys(res).length > 0) return res;
        }
        const first = s.split(/\r?\n/)[0].trim().split(/\s+/);
        if (first.length === 2 && /^\d+$/.test(first[0]) && /^\d+$/.test(first[1])) {
            const res = MyTreesEngine.parsePHYLIPAlignment(s);
            if (Object.keys(res).length > 0) return res;
        }
        const cm = MyTreesEngine.parseCharacterMatrix(s);
        if (Object.keys(cm).length > 0) return cm;
        return MyTreesEngine.parseTNT(s) || MyTreesEngine.parseNEXUS(s) || MyTreesEngine.parsePHYLIPAlignment(s) || MyTreesEngine.parseFASTA(s);
    };

    MyTreesEngine.parsePHYLIPMatrix = function(text) {
        // Aceita PHYLIP (espaços) e CSV (vírgulas), com linha de contagem e/ou
        // cabeçalho de colunas opcionais.
        const lines = text.split(/\r?\n/).map(l => l.trim()).filter(l => l.length > 0);
        if (lines.length === 0) return { taxa: [], matrix: [] };

        const tok = l => l.replace(/[;,\t]+/g, ' ').trim().split(/\s+/);
        const isInt = s => /^\d+$/.test(s);
        const isNum = s => s !== '' && !isNaN(Number(s));

        let start = 0;
        const first = tok(lines[0]);
        if (first.length === 1 && isInt(first[0])) {
            start = 1; // linha de contagem PHYLIP
        } else if (first.length > 1 && first.every(s => !isNum(s))) {
            start = 1; // cabeçalho com nomes de colunas (ex.: CSV ",A,B,C")
        }

        const taxa = [];
        const matrix = [];
        for (let i = start; i < lines.length; i++) {
            const parts = tok(lines[i]);
            if (parts.length < 2) continue;
            taxa.push(parts[0]);
            matrix.push(parts.slice(1).map(Number).filter(x => !isNaN(x)));
        }

        return { taxa, matrix };
    };

    MyTreesEngine.parseNewick = function(str) {
        str = str.trim();
        if (str.endsWith(';')) str = str.slice(0, -1);

        function parseNode(s) {
            s = s.trim();
            if (!s.startsWith('(')) {
                const colonIdx = s.indexOf(':');
                if (colonIdx !== -1) {
                    const name = s.substring(0, colonIdx).trim();
                    const bl = parseFloat(s.substring(colonIdx + 1));
                    return [new TreeNode(name, isNaN(bl) ? 0.1 : bl), s.length];
                }
                return [new TreeNode(s, null), s.length];
            }

            const node = new TreeNode();
            let i = 1;
            
            while (i < s.length) {
                let depth = 0;
                let j = i;
                while (j < s.length) {
                    if (s[j] === '(') depth++;
                    else if (s[j] === ')') {
                        if (depth === 0) break;
                        depth--;
                    } else if (s[j] === ',') {
                        if (depth === 0) break;
                    }
                    j++;
                }

                const [child, parsedLen] = parseNode(s.substring(i, j));
                node.addChild(child);

                i = j;
                if (s[i] === ',') i++;
                else if (s[i] === ')') {
                    i++;
                    break;
                }
            }

            // Extract labels/branch length for internal node
            const remaining = s.substring(i);
            let endIdx = 0;
            for (let k = 0; k < remaining.length; k++) {
                if (remaining[k] === ',' || remaining[k] === ')' || remaining[k] === ';') break;
                endIdx++;
            }

            const labelPart = remaining.substring(0, endIdx).trim();
            const colonIdx = labelPart.indexOf(':');
            if (colonIdx !== -1) {
                const name = labelPart.substring(0, colonIdx).trim();
                node.name = name === "" ? null : name;
                const bl = parseFloat(labelPart.substring(colonIdx + 1));
                node.branchLength = isNaN(bl) ? 0.1 : bl;
            } else {
                node.name = labelPart === "" ? null : labelPart;
                node.branchLength = null;
            }

            return [node, i + endIdx];
        }

        const [tree] = parseNode(str);
        return tree;
    };

    // ─── Algorithms ─────────────────────────────────────────────────────────────

    MyTreesEngine.upgma = function(taxa, dMatrix, weighted = false) {
        const n = taxa.length;
        let matrix = dMatrix.map(row => row.slice());
        let nodes = taxa.map(name => new TreeNode(name));
        let clusterSizes = Array(n).fill(1);

        while (nodes.length > 1) {
            let minD = Infinity;
            let u = -1, v = -1;
            const currN = nodes.length;

            for (let i = 0; i < currN; i++) {
                for (let j = i + 1; j < currN; j++) {
                    if (matrix[i][j] < minD) {
                        minD = matrix[i][j];
                        u = i;
                        v = j;
                    }
                }
            }

            if (u === -1 || v === -1) break;

            const nodeU = nodes[u];
            const nodeV = nodes[v];

            const parent = new TreeNode();
            const height = minD / 2.0;

            const uHeight = nodeU.metadata.height || 0.0;
            const vHeight = nodeV.metadata.height || 0.0;

            nodeU.branchLength = Math.max(0.0, height - uHeight);
            nodeV.branchLength = Math.max(0.0, height - vHeight);

            parent.addChild(nodeU);
            parent.addChild(nodeV);
            parent.metadata.height = height;

            const sizeU = clusterSizes[u];
            const sizeV = clusterSizes[v];
            const newSize = sizeU + sizeV;

            // Recalculate cluster distances
            const newRow = [];
            for (let i = 0; i < currN; i++) {
                if (i === u || i === v) continue;
                let dNew = 0.0;
                if (weighted) {
                    dNew = (matrix[u][i] + matrix[v][i]) / 2.0;
                } else {
                    dNew = (sizeU * matrix[u][i] + sizeV * matrix[v][i]) / newSize;
                }
                newRow.push(dNew);
            }

            // Slice out columns & rows
            const newMatrix = [];
            for (let i = 0; i < currN; i++) {
                if (i === u || i === v) continue;
                const newMatrixRow = [];
                for (let j = 0; j < currN; j++) {
                    if (j === u || j === v) continue;
                    newMatrixRow.push(matrix[i][j]);
                }
                newMatrix.push(newMatrixRow);
            }

            for (let i = 0; i < newMatrix.length; i++) {
                newMatrix[i].push(newRow[i]);
            }
            newMatrix.push([...newRow, 0.0]);

            matrix = newMatrix;

            nodes = nodes.filter((_, idx) => idx !== u && idx !== v);
            nodes.push(parent);

            clusterSizes = clusterSizes.filter((_, idx) => idx !== u && idx !== v);
            clusterSizes.push(newSize);
        }

        return nodes[0];
    };

    MyTreesEngine.neighborJoining = function(taxa, dMatrix) {
        const n = taxa.length;
        let matrix = dMatrix.map(row => row.slice());
        let nodes = taxa.map(name => new TreeNode(name));

        while (nodes.length > 2) {
            const currN = nodes.length;
            const r = matrix.map(row => row.reduce((a, b) => a + b, 0.0));

            let minQ = Infinity;
            let u = -1, v = -1;

            for (let i = 0; i < currN; i++) {
                for (let j = i + 1; j < currN; j++) {
                    const q = (currN - 2) * matrix[i][j] - r[i] - r[j];
                    if (q < minQ) {
                        minQ = q;
                        u = i;
                        v = j;
                    }
                }
            }

            if (u === -1 || v === -1) break;

            const nodeU = nodes[u];
            const nodeV = nodes[v];
            const d_uv = matrix[u][v];

            let blU = 0.5 * d_uv + (r[u] - r[v]) / (2.0 * (currN - 2));
            let blV = d_uv - blU;
            // ramo negativo vira zero e a diferença passa para o irmão, mantendo
            // d(u,v) (Kuhner & Felsenstein 1994; como MEGA, PAUP* e o servidor)
            if (blU < 0) { blU = 0; blV = Math.max(0, d_uv); }
            else if (blV < 0) { blV = 0; blU = Math.max(0, d_uv); }

            nodeU.branchLength = blU;
            nodeV.branchLength = blV;

            const parent = new TreeNode();
            parent.addChild(nodeU);
            parent.addChild(nodeV);

            // Compute distance from parent to others
            const newRow = [];
            for (let i = 0; i < currN; i++) {
                if (i === u || i === v) continue;
                const dNew = 0.5 * (matrix[u][i] + matrix[v][i] - d_uv);
                newRow.push(dNew);
            }

            // Build new matrix
            const newMatrix = [];
            for (let i = 0; i < currN; i++) {
                if (i === u || i === v) continue;
                const newMatrixRow = [];
                for (let j = 0; j < currN; j++) {
                    if (j === u || j === v) continue;
                    newMatrixRow.push(matrix[i][j]);
                }
                newMatrix.push(newMatrixRow);
            }

            for (let i = 0; i < newMatrix.length; i++) {
                newMatrix[i].push(newRow[i]);
            }
            newMatrix.push([...newRow, 0.0]);

            matrix = newMatrix;

            nodes = nodes.filter((_, idx) => idx !== u && idx !== v);
            nodes.push(parent);
        }

        if (nodes.length === 2) {
            const nodeU = nodes[0];
            const nodeV = nodes[1];
            const dist = matrix[0][1];

            const root = new TreeNode();
            nodeU.branchLength = Math.max(0, dist / 2.0);
            nodeV.branchLength = Math.max(0, dist / 2.0);
            root.addChild(nodeU);
            root.addChild(nodeV);
            return root;
        }

        return nodes[0];
    };

    // ─── Fitch Parsimony Score ──────────────────────────────────────────────────

    MyTreesEngine.fitchParsimony = function(tree, alignment) {
        const taxa = Object.keys(alignment);
        const seqLen = alignment[taxa[0]].length;
        const nodeSets = new Map();

        function downpass(node) {
            let score = 0;
            if (node.isLeaf()) {
                const seq = alignment[node.name] || "-".repeat(seqLen);
                const leafSets = [];
                for (let i = 0; i < seqLen; i++) {
                    leafSets.push(new Set([seq[i].toUpperCase()]));
                }
                nodeSets.set(node, leafSets);
                return 0;
            }

            for (const child of node.children) {
                score += downpass(child);
            }

            if (node.children.length >= 2) {
                const left = node.children[0];
                const right = node.children[1];
                const parentSets = [];

                for (let site = 0; site < seqLen; site++) {
                    const S1 = nodeSets.get(left)[site];
                    const S2 = nodeSets.get(right)[site];
                    
                    const intersect = new Set([...S1].filter(x => S2.has(x)));
                    if (intersect.size > 0) {
                        parentSets.push(intersect);
                    } else {
                        const union = new Set([...S1, ...S2]);
                        parentSets.push(union);
                        score++;
                    }
                }
                nodeSets.set(node, parentSets);
            } else if (node.children.length === 1) {
                nodeSets.set(node, nodeSets.get(node.children[0]));
            }

            return score;
        }

        return downpass(tree);
    };

    // ─── Maximum Likelihood (Pruning JC69) ────────────────────────────────────────

    class MLEngine {
        constructor(alignment) {
            this.alignment = {};
            for (const k of Object.keys(alignment)) {
                this.alignment[k.toUpperCase()] = alignment[k].toUpperCase();
            }
            this.taxa = Object.keys(alignment);
            this.seqLen = alignment[this.taxa[0]].length;
            this.baseFreqs = getBaseFrequencies(Object.values(alignment));
            this.bases = ['A', 'C', 'G', 'T'];
            this.baseIdx = { 'A': 0, 'C': 1, 'G': 2, 'T': 3 };
        }

        jcTransitionProb(base_i, base_j, t) {
            if (t < 0) t = 0.0;
            const expTerm = Math.exp(-4.0 / 3.0 * t);
            if (base_i === base_j) {
                return 0.25 + 0.75 * expTerm;
            } else {
                return 0.25 - 0.25 * expTerm;
            }
        }

        computeLikelihood(tree) {
            const condLikes = new Map();
            const self = this;

            function postorder(node) {
                if (node.isLeaf()) {
                    const seq = self.alignment[node.name.toUpperCase()] || "-".repeat(self.seqLen);
                    const siteProbs = [];
                    for (let site = 0; site < self.seqLen; site++) {
                        const char = seq[site];
                        const probs = [0.0, 0.0, 0.0, 0.0];
                        if (char in self.baseIdx) {
                            probs[self.baseIdx[char]] = 1.0;
                        } else {
                            // Gaps/ambiguity
                            for (let idx = 0; idx < 4; idx++) probs[idx] = 1.0;
                        }
                        siteProbs.push(probs);
                    }
                    condLikes.set(node, siteProbs);
                    return;
                }

                for (const child of node.children) {
                    postorder(child);
                }

                const nodeProbs = [];
                for (let site = 0; site < self.seqLen; site++) {
                    const probs = [1.0, 1.0, 1.0, 1.0];
                    for (const child of node.children) {
                        const childProbs = condLikes.get(child)[site];
                        const t = child.branchLength !== null ? child.branchLength : 0.1;
                        const childContrib = [0.0, 0.0, 0.0, 0.0];

                        for (let i = 0; i < 4; i++) {
                            for (let j = 0; j < 4; j++) {
                                childContrib[i] += self.jcTransitionProb(i, j, t) * childProbs[j];
                            }
                        }

                        for (let i = 0; i < 4; i++) {
                            probs[i] *= childContrib[i];
                        }
                    }
                    nodeProbs.push(probs);
                }
                condLikes.set(node, nodeProbs);
            }

            postorder(tree);

            let logLikelihood = 0.0;
            const rootProbs = condLikes.get(tree);

            for (let site = 0; site < self.seqLen; site++) {
                let siteLike = 0.0;
                for (let i = 0; i < 4; i++) {
                    const base = self.bases[i];
                    const freq = self.baseFreqs[base] || 0.25;
                    siteLike += rootProbs[site][i] * freq;
                }
                if (siteLike > 0) {
                    logLikelihood += Math.log(siteLike);
                } else {
                    logLikelihood += -100.0;
                }
            }

            return parseFloat(logLikelihood.toFixed(6));
        }

        optimizeBranchLengths(tree, maxIter = 15) {
            const nodes = [];
            function gather(node) {
                for (const c of node.children) {
                    nodes.push(c);
                    gather(c);
                }
            }
            gather(tree);

            let bestLL = this.computeLikelihood(tree);
            let stepSize = 0.05;

            for (let iteration = 0; iteration < maxIter; iteration++) {
                let improved = false;
                for (const node of nodes) {
                    const originalBl = node.branchLength !== null ? node.branchLength : 0.1;

                    // Try positive step
                    node.branchLength = Math.max(0.0001, originalBl + stepSize);
                    const llUp = this.computeLikelihood(tree);

                    // Try negative step
                    node.branchLength = Math.max(0.0001, originalBl - stepSize);
                    const llDown = this.computeLikelihood(tree);

                    if (llUp > bestLL && llUp > llDown) {
                        bestLL = llUp;
                        node.branchLength = originalBl + stepSize;
                        improved = true;
                    } else if (llDown > bestLL) {
                        bestLL = llDown;
                        node.branchLength = Math.max(0.0001, originalBl - stepSize);
                        improved = true;
                    } else {
                        node.branchLength = originalBl;
                    }
                }

                if (!improved) {
                    stepSize /= 2.0;
                    if (stepSize < 0.001) break;
                }
            }

            return bestLL;
        }
    }

    MyTreesEngine.maximumLikelihood = function(seqs, model = 'JC69') {
        const taxa = Object.keys(seqs);
        const { matrix } = MyTreesEngine.computeDistanceMatrix(seqs, model);
        const tree = MyTreesEngine.neighborJoining(taxa, matrix);
        
        const engine = new MLEngine(seqs);
        const bestLL = engine.optimizeBranchLengths(tree);
        
        tree.metadata.log_likelihood = bestLL;
        tree.metadata.method = 'Maximum Likelihood';
        return tree;
    };

    MyTreesEngine.maximumParsimony = function(seqs) {
        const taxa = Object.keys(seqs);
        const { matrix } = MyTreesEngine.computeDistanceMatrix(seqs, 'p-distance');
        const tree = MyTreesEngine.neighborJoining(taxa, matrix);
        const score = MyTreesEngine.fitchParsimony(tree, seqs);
        tree.metadata.parsimony_score = score;
        tree.metadata.method = 'Maximum Parsimony';
        return tree;
    };

    // ─── Statistics helper ──────────────────────────────────────────────────────

    MyTreesEngine.treeStats = function(tree) {
        const nodes = [];
        function gather(node) {
            nodes.push(node);
            for (const child of node.children) {
                gather(child);
            }
        }
        gather(tree);

        const leaves = nodes.filter(n => n.isLeaf());
        const internal = nodes.filter(n => !n.isLeaf());
        
        const branchLengths = nodes.map(n => n.branchLength).filter(x => x !== null);
        const totalLength = branchLengths.reduce((a, b) => a + b, 0.0);
        const meanBl = branchLengths.length > 0 ? totalLength / branchLengths.length : 0.0;
        
        function getMaxDepth(node, current = 0) {
            if (node.isLeaf()) return current;
            return Math.max(...node.children.map(c => getMaxDepth(c, current + 1)));
        }

        const depth = getMaxDepth(tree);
        const leafNames = leaves.map(l => l.name).filter(x => x);

        return {
            n_taxa: leaves.length,
            n_leaves: leaves.length,
            n_internal: internal.length,
            total_branch_length: parseFloat(totalLength.toFixed(6)),
            mean_branch_length: parseFloat(meanBl.toFixed(6)),
            tree_depth: depth,
            taxa: leafNames
        };
    };

    // Register globally
    window.MyTreesEngine = MyTreesEngine;

})(window);
