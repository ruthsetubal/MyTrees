"""
MyTrees - Molecular Systematics & Phylogenetic Analysis Engine
Implements: UPGMA, WPGMA, NJ, BIONJ, Fitch-Margoliash (WLS + NNI), Minimum Evolution
(BME + NNI), Maximum Parsimony (Fitch/Hartigan, TBR + ratchet), Maximum Likelihood (ml_engine.py)
Distance models: p-distance, Hamming, JC69, K2P, F84, TN93, LogDet
"""

import math
import json
import copy
import re
from typing import Optional, Dict, List, Tuple, Any

# ─── Tree Node Representation ───────────────────────────────────────────────

class TreeNode:
    def __init__(self, name: Optional[str] = None, branch_length: Optional[float] = None):
        self.name: Optional[str] = name
        self.branch_length: Optional[float] = branch_length
        self.children: List['TreeNode'] = []
        self.parent: Optional['TreeNode'] = None
        self.metadata: Dict[str, Any] = {}

    def is_leaf(self) -> bool:
        return len(self.children) == 0

    def add_child(self, child: 'TreeNode'):
        child.parent = self
        self.children.append(child)

    def remove_child(self, child: 'TreeNode'):
        if child in self.children:
            self.children.remove(child)
            child.parent = None

    def to_newick(self) -> str:
        """Converts the node and its subtree to a Newick string representation."""
        if self.is_leaf():
            name_part = self.name if self.name else ""
            # Clean up the name for Newick compatibility if needed
            name_part = re.sub(r'[\(\):;,]', '_', name_part)
            if self.branch_length is not None:
                return f"{name_part}:{self.branch_length:.6f}"
            return name_part
        else:
            children_str = ",".join(c.to_newick() for c in self.children)
            # suporte (bootstrap / SH-aLRT) como rótulo do nó interno, formato
            # lido por FigTree, iTOL, Dendroscope e ape: (A,B)95:0.01
            sup = self.metadata.get('support') if self.metadata else None
            label = str(int(round(sup))) if isinstance(sup, (int, float)) else ''
            if self.branch_length is not None:
                return f"({children_str}){label}:{self.branch_length:.6f}"
            return f"({children_str}){label}"

    def clone(self) -> 'TreeNode':
        """Deep clones the node and its children recursively."""
        new_node = TreeNode(self.name, self.branch_length)
        new_node.metadata = copy.deepcopy(self.metadata)
        for child in self.children:
            new_node.add_child(child.clone())
        return new_node

    def to_dict(self) -> dict:
        """Serializes the node (and subtree) into a structured dict.

        Unlike Newick, this preserves internal-node metadata such as bootstrap
        support, so the frontend can render it without re-parsing a lossy string.
        Node IDs are assigned deterministically in pre-order (root = 0).
        """
        counter = {'i': 0}

        def build(node: 'TreeNode') -> dict:
            nid = counter['i']
            counter['i'] += 1
            return {
                'id': nid,
                'name': node.name if node.name else '',
                'length': node.branch_length if node.branch_length is not None else 0.0,
                'metadata': node.metadata,
                'children': [build(c) for c in node.children],
            }

        return build(self)


# ─── Distance Models ─────────────────────────────────────────────────────────

def get_base_frequencies(seqs: List[str]) -> Dict[str, float]:
    """Calculates empirical base frequencies from a list of sequences, ignoring gaps."""
    counts = {'A': 0.0, 'C': 0.0, 'G': 0.0, 'T': 0.0}
    total = 0.0
    for seq in seqs:
        for char in seq.upper():
            if char in counts:
                counts[char] += 1
                total += 1.0
    if total == 0:
        return {'A': 0.25, 'C': 0.25, 'G': 0.25, 'T': 0.25}
    return {k: v / total for k, v in counts.items()}


# Modelos de nucleotídeos (JC69, K2P, F84, LogDet) só usam pares em que as DUAS
# bases são A, C, G ou T (U conta como T). Gaps, dados ausentes e códigos
# ambíguos (N, R, Y...) ficam de fora (deleção par a par). Antes um "N" contra
# "A" contava como diferença e, no K2P/F84, como transversão.
_NUC = {'A': 0, 'C': 1, 'G': 2, 'T': 3, 'U': 3}
_MISSING = set('-?.NX')
_IUPAC_AMBIG = set('RYKMSWBDHV')
SATURATED_DISTANCE = 5.0  # teto quando a correção não é definida (saturação)


def _nuc_pairs(seq1: str, seq2: str) -> List[Tuple[int, int]]:
    pairs = []
    for a, b in zip(seq1.upper(), seq2.upper()):
        ia, ib = _NUC.get(a), _NUC.get(b)
        if ia is not None and ib is not None:
            pairs.append((ia, ib))
    return pairs


def _count_pq(seq1: str, seq2: str) -> Tuple[int, float, float]:
    """Nº de sítios válidos e proporções de transições (P) e transversões (Q)."""
    pairs = _nuc_pairs(seq1, seq2)
    ts = tv = 0
    for a, b in pairs:
        if a == b:
            continue
        if (a in (0, 2)) == (b in (0, 2)):
            ts += 1
        else:
            tv += 1
    n = len(pairs)
    return n, (ts / n if n else 0.0), (tv / n if n else 0.0)


def p_distance(seq1: str, seq2: str, nucleotide: bool = True) -> float:
    """Proporção de sítios diferentes. Em DNA ignora gaps, ausentes e ambíguos;
    em outros dados (morfológicos) ignora só gaps e ausentes."""
    n = diffs = 0
    for a, b in zip(seq1.upper(), seq2.upper()):
        a = 'T' if a == 'U' else a
        b = 'T' if b == 'U' else b
        if a in _MISSING or b in _MISSING or a in _POLY_SETS or b in _POLY_SETS:
            continue
        if nucleotide and (a in _IUPAC_AMBIG or b in _IUPAC_AMBIG):
            continue
        n += 1
        if a != b:
            diffs += 1
    return diffs / n if n else 0.0


def hamming_distance(seq1: str, seq2: str) -> float:
    """Hamming: número absoluto de estados diferentes, SEM modelo evolutivo.

    Métrica correta para caracteres morfológicos / discretos ("Standard").
    Gaps e dados ausentes ('-', '?', '.') são ignorados. Um polimorfismo só
    conta diferença se não tiver nenhum estado em comum com o outro terminal
    (como a "total character difference" do PAUP*).
    """
    skip = set('-?.')
    n = 0
    for a, b in zip(seq1.upper(), seq2.upper()):
        if a in skip or b in skip or a == b:
            continue
        sa, sb = _POLY_SETS.get(a), _POLY_SETS.get(b)
        if sa or sb:
            if (sa or {a}) & (sb or {b}):
                continue
        n += 1
    return float(n)


def jc69(seq1: str, seq2: str) -> float:
    """Jukes & Cantor (1969)."""
    n, P, Q = _count_pq(seq1, seq2)
    p = P + Q
    if n == 0 or p == 0:
        return 0.0
    arg = 1.0 - (4.0 / 3.0) * p
    return SATURATED_DISTANCE if arg <= 0 else -0.75 * math.log(arg)


def k2p(seq1: str, seq2: str) -> float:
    """Kimura (1980) 2 parâmetros."""
    n, P, Q = _count_pq(seq1, seq2)
    if n == 0:
        return 0.0
    v1, v2 = 1.0 - 2.0 * P - Q, 1.0 - 2.0 * Q
    if v1 <= 0 or v2 <= 0:
        return SATURATED_DISTANCE
    return max(0.0, -0.5 * math.log(v1) - 0.25 * math.log(v2))


def f84(seq1: str, seq2: str, base_freqs: Optional[Dict[str, float]] = None) -> float:
    """Felsenstein (1984), como no dnadist do PHYLIP.

    A = πCπT/πY + πAπG/πR,  B = πCπT + πAπG,  C = πRπY
    d = -2A·ln(1 - P/(2A) - (A-B)·Q/(2AC)) + 2(A-B-C)·ln(1 - Q/(2C))

    Com frequências iguais a fórmula coincide com a do K2P. A versão anterior
    usava -4A e 4(A-C), o que dava distâncias erradas.
    """
    if base_freqs is None:
        base_freqs = get_base_frequencies([seq1, seq2])
    fA, fC = base_freqs.get('A', 0.25), base_freqs.get('C', 0.25)
    fG, fT = base_freqs.get('G', 0.25), base_freqs.get('T', 0.25)
    fR, fY = fA + fG, fC + fT
    if fR <= 0 or fY <= 0:
        return k2p(seq1, seq2)
    n, P, Q = _count_pq(seq1, seq2)
    if n == 0:
        return 0.0
    A = fC * fT / fY + fA * fG / fR
    B = fC * fT + fA * fG
    C = fR * fY
    v1 = 1.0 - P / (2.0 * A) - (A - B) * Q / (2.0 * A * C)
    v2 = 1.0 - Q / (2.0 * C)
    if v1 <= 0 or v2 <= 0:
        return SATURATED_DISTANCE
    return max(0.0, -2.0 * A * math.log(v1) + 2.0 * (A - B - C) * math.log(v2))


def _count_p1p2q(seq1: str, seq2: str) -> Tuple[int, float, float, float]:
    """Nº de sítios válidos e proporções de transições A↔G (P1), C↔T (P2) e
    transversões (Q)."""
    pairs = _nuc_pairs(seq1, seq2)
    ag = ct = tv = 0
    for a, b in pairs:
        if a == b:
            continue
        if {a, b} == {0, 2}:
            ag += 1
        elif {a, b} == {1, 3}:
            ct += 1
        else:
            tv += 1
    n = len(pairs)
    if not n:
        return 0, 0.0, 0.0, 0.0
    return n, ag / n, ct / n, tv / n


def tn93(seq1: str, seq2: str, base_freqs: Optional[Dict[str, float]] = None) -> float:
    """Tamura & Nei (1993), com frequências de bases empíricas (como no MEGA).

    d = -(2πAπG/πR)·ln(1 - πR·P1/(2πAπG) - Q/(2πR))
        -(2πCπT/πY)·ln(1 - πY·P2/(2πCπT) - Q/(2πY))
        -2(πRπY - πAπGπY/πR - πCπTπR/πY)·ln(1 - Q/(2πRπY))

    Com frequências iguais e as duas taxas de transição iguais, coincide com o K2P.
    """
    if base_freqs is None:
        base_freqs = get_base_frequencies([seq1, seq2])
    fA, fC = base_freqs.get('A', 0.25), base_freqs.get('C', 0.25)
    fG, fT = base_freqs.get('G', 0.25), base_freqs.get('T', 0.25)
    fR, fY = fA + fG, fC + fT
    if min(fA, fC, fG, fT) <= 0:
        return k2p(seq1, seq2)        # base ausente: TN93 indefinido
    n, P1, P2, Q = _count_p1p2q(seq1, seq2)
    if n == 0:
        return 0.0
    w1 = 1.0 - fR * P1 / (2.0 * fA * fG) - Q / (2.0 * fR)
    w2 = 1.0 - fY * P2 / (2.0 * fC * fT) - Q / (2.0 * fY)
    w3 = 1.0 - Q / (2.0 * fR * fY)
    if w1 <= 0 or w2 <= 0 or w3 <= 0:
        return SATURATED_DISTANCE
    d = (-(2.0 * fA * fG / fR) * math.log(w1)
         - (2.0 * fC * fT / fY) * math.log(w2)
         - 2.0 * (fR * fY - fA * fG * fY / fR - fC * fT * fR / fY) * math.log(w3))
    return max(0.0, d)


def _det4(F: List[List[float]]) -> float:
    M = [row[:] for row in F]
    det = 1.0
    for c in range(4):
        piv = max(range(c, 4), key=lambda r: abs(M[r][c]))
        if abs(M[piv][c]) < 1e-15:
            return 0.0
        if piv != c:
            M[piv], M[c] = M[c], M[piv]
            det = -det
        det *= M[c][c]
        for r in range(c + 1, 4):
            f = M[r][c] / M[c][c]
            for k in range(c, 4):
                M[r][k] -= f * M[c][k]
    return det


def logdet(seq1: str, seq2: str) -> float:
    """LogDet / paralinear (Lockhart et al. 1994).

    d = -1/4 · [ln det F - 1/2 · (ln Π fx + ln Π fy)], com F dividida pelo
    número de pares VÁLIDOS (antes o denominador incluía sítios ambíguos).
    """
    pairs = _nuc_pairs(seq1, seq2)
    n = len(pairs)
    if n == 0:
        return 0.0
    F = [[0.0] * 4 for _ in range(4)]
    for a, b in pairs:
        F[a][b] += 1.0 / n
    d = _det4(F)
    if d <= 0:
        return SATURATED_DISTANCE
    lx = ly = 0.0
    for i in range(4):
        fx = sum(F[i])
        fy = sum(F[j][i] for j in range(4))
        if fx <= 0 or fy <= 0:
            return SATURATED_DISTANCE
        lx += math.log(fx)
        ly += math.log(fy)
    return max(0.0, -0.25 * (math.log(d) - 0.5 * (lx + ly)))


def looks_nucleotide(seqs: List[str]) -> bool:
    """True se ≥ 90% dos caracteres (sem gaps) forem nucleotídeos/ambíguos."""
    nuc = total = 0
    for s in seqs:
        for ch in s.upper():
            if ch in '-?.' or ch in _POLY_SETS:
                continue
            total += 1
            if ch in 'ACGTUN' or ch in _IUPAC_AMBIG:
                nuc += 1
    return total == 0 or nuc / total >= 0.9


def compute_distance_matrix(seqs: Dict[str, str], model: str = 'JC69') -> Tuple[List[str], List[List[float]], Dict[str, Any]]:
    """Computes the complete pairwise distance matrix under the specified evolutionary model."""
    taxa = list(seqs.keys())
    n = len(taxa)
    matrix = [[0.0 for _ in range(n)] for _ in range(n)]
    values = [str(seqs[t] or '') for t in taxa]
    base_freqs = get_base_frequencies([v.upper().replace('U', 'T') for v in values])
    nucleotide = looks_nucleotide(values)
    saturated = 0

    for i in range(n):
        for j in range(i + 1, n):
            seq1, seq2 = values[i], values[j]
            if model in ('hamming', 'none'):
                d = hamming_distance(seq1, seq2)
            elif model == 'p-distance':
                d = p_distance(seq1, seq2, nucleotide)
            elif model == 'K2P':
                d = k2p(seq1, seq2)
            elif model == 'F84':
                d = f84(seq1, seq2, base_freqs)
            elif model == 'TN93':
                d = tn93(seq1, seq2, base_freqs)
            elif model == 'LogDet':
                d = logdet(seq1, seq2)
            else:
                d = jc69(seq1, seq2)
            if d == SATURATED_DISTANCE and model not in ('hamming', 'none'):
                saturated += 1
            matrix[i][j] = round(d, 6)
            matrix[j][i] = round(d, 6)

    stats = analyze_matrix_stats(taxa, matrix)
    stats['saturated_pairs'] = saturated
    return taxa, matrix, stats


def analyze_matrix_stats(taxa: List[str], matrix: List[List[float]]) -> Dict[str, Any]:
    """Analyzes distance matrix parameters and checks for metrics like triangle inequality."""
    n = len(taxa)
    all_vals = []
    for i in range(n):
        for j in range(i+1, n):
            all_vals.append(matrix[i][j])
            
    if not all_vals:
        return {}
        
    mean_val = sum(all_vals) / len(all_vals)
    variance = sum((x - mean_val)**2 for x in all_vals) / len(all_vals)
    std_dev = math.sqrt(variance)
    
    is_symmetric = True
    for i in range(n):
        for j in range(n):
            if abs(matrix[i][j] - matrix[j][i]) > 1e-5:
                is_symmetric = False
                break
                
    violations = 0
    for i in range(n):
        for j in range(i+1, n):
            for k in range(j+1, n):
                # Triangle inequality check: d(i,j) <= d(i,k) + d(k,j)
                if matrix[i][j] > matrix[i][k] + matrix[k][j] + 1e-5:
                    violations += 1
                if matrix[i][k] > matrix[i][j] + matrix[j][k] + 1e-5:
                    violations += 1
                if matrix[j][k] > matrix[j][i] + matrix[i][k] + 1e-5:
                    violations += 1
                    
    return {
        'n_taxa': n,
        'min_distance': round(min(all_vals), 6),
        'max_distance': round(max(all_vals), 6),
        'mean_distance': round(mean_val, 6),
        'std_distance': round(std_dev, 6),
        'is_symmetric': is_symmetric,
        'triangle_violations': violations,
        'n_pairs': len(all_vals),
    }


# ─── Parsers ─────────────────────────────────────────────────────────────────

# ─── Leitura de matrizes: regras únicas para todos os formatos ────────────────
#
# Todos os leitores passam pelas mesmas funções, para que um mesmo dado seja
# lido igual em CSV, TSV, FASTA, PHYLIP, NEXUS ou TNT:
#   * '?' = dado ausente, '-' = gap/inaplicável;
#   * '.' = dado ausente, exceto em NEXUS com MATCHCHAR (= estado do 1º táxon);
#   * polimorfismos/incertezas ([01], {01}, (01), 0/1, 0&1) = um único símbolo
#     que guarda o conjunto de estados (ver _poly_symbol), nunca vários
#     caracteres soltos que deslocam as colunas;
#   * o nome do táxon é separado dos estados usando o nº de caracteres
#     declarado (PHYLIP/NEXUS/TNT) ou o nº que a maioria das linhas tem;
#   * nomes repetidos, linhas ambíguas e tamanhos diferentes geram erro claro.

import csv as _csv
import io as _io
import unicodedata as _ud

_STATE_CHARS = frozenset('0123456789?-.ACGTURYKMSWBDHVNXacgturykmswbdhvnx')
_SEP_CHARS = frozenset(' ,/&;')
_HEADER_WORDS = {'taxon', 'taxa', 'taxons', 'táxon', 'táxons', 'species', 'especie', 'espécie',
                 'especies', 'espécies', 'name', 'names', 'nome', 'nomes', 'otu', 'otus',
                 'terminal', 'terminais', 'terminals', 'character', 'characters',
                 'caractere', 'caracteres', 'id', 'sample', 'amostra'}
_TOKEN_RE = re.compile(r"'(?:[^']|'')*'|\"[^\"]*\"|(?:[^\s\[\{\(]|[\[\{\(][^\]\}\)]*[\]\}\)])+")


class MatrixParseError(ValueError):
    """Erro de leitura com mensagem pronta para mostrar ao usuário."""


def _clean_text(content: str) -> str:
    """Remove BOM, padroniza quebras de linha e espaços não separáveis."""
    s = (content or '').replace('﻿', '')
    s = s.replace('\r\n', '\n').replace('\r', '\n')
    return s.replace(' ', ' ').replace(' ', ' ').replace(' ', ' ')


def _clean_name(name: str) -> str:
    name = (name or '').strip()
    if len(name) >= 2 and name[0] == name[-1] and name[0] in '\'"':
        name = name[1:-1].replace("''", "'")
    return ' '.join(name.split())


# Polimorfismos e incertezas ([01], {01}, (01), 0/1, 0&1) viram UM símbolo
# privado (área de uso privado do Unicode) que representa o CONJUNTO de estados.
# Assim a coluna continua com um caractere por táxon e a parcimônia trata o
# terminal como {0,1}, como PAUP*, TNT e Mesquite (antes virava '?', o que
# descartava a informação). Nas distâncias o símbolo conta como ambíguo.
_POLY_BASE = 0xE000
_POLY_SETS: Dict[str, frozenset] = {}
_POLY_CHARS: Dict[frozenset, str] = {}


def _poly_symbol(states: str) -> str:
    """Símbolo único para um conjunto de estados ('?' se houver ausente/gap)."""
    st = set()
    for c in states:
        if c in _SEP_CHARS:
            continue
        if c in '?-':
            return '?'
        sub = _POLY_SETS.get(c)
        st |= set(sub) if sub else {c.upper()}
    if not st:
        return '?'
    if len(st) == 1:
        return next(iter(st))
    key = frozenset(st)
    ch = _POLY_CHARS.get(key)
    if ch is None:
        ch = _POLY_CHARS.setdefault(key, chr(_POLY_BASE + len(_POLY_CHARS)))
        _POLY_SETS[ch] = key
    return ch


def is_polymorphic_symbol(ch: str) -> bool:
    return ch in _POLY_SETS


def _poly_group(inner: str) -> bool:
    """Conteúdo de [..]/{..}/(..) é um polimorfismo (só símbolos de estado)?"""
    body = [c for c in inner if c not in _SEP_CHARS]
    return bool(body) and all(c in _STATE_CHARS for c in body) and (
        len(body) <= 10 and (any(c.isdigit() or c in '?-' for c in body) or len(body) <= 4))


def _state_token(tok: str, symbol_map: Optional[Dict[str, str]] = None) -> Optional[str]:
    """Converte um token em estados (str) ou devolve None se não for estado."""
    if not tok:
        return None
    if symbol_map:
        tok = ''.join(symbol_map.get(c, c) for c in tok)
    if tok[0] in '[{(' and tok[-1] in ']})':
        return _poly_symbol(tok[1:-1]) if _poly_group(tok[1:-1]) else None
    out = []
    i = 0
    while i < len(tok):
        c = tok[i]
        if c in '[{(':
            j = i + 1
            while j < len(tok) and tok[j] not in ']})':
                j += 1
            if j >= len(tok) or not _poly_group(tok[i + 1:j]):
                return None
            out.append(_poly_symbol(tok[i + 1:j]))
            i = j + 1
            continue
        if c in '/&':                         # 0/1 ou 0&1: alternativa do estado anterior
            if not out or i + 1 >= len(tok) or tok[i + 1] not in _STATE_CHARS:
                return None
            out[-1] = _poly_symbol(out[-1] + tok[i + 1])
            i += 2
            continue
        if c not in _STATE_CHARS:
            return None
        out.append(c)
        i += 1
    return ''.join(out)


def _tokens(line: str) -> List[str]:
    return _TOKEN_RE.findall(line)


def _candidates(tokens: List[str], symbol_map=None) -> List[Tuple[int, str]]:
    """Formas possíveis de dividir a linha em (nº de tokens do nome, estados)."""
    cands = []
    suffix = ''
    for k in range(len(tokens) - 1, 0, -1):
        st = _state_token(tokens[k], symbol_map)
        if st is None:
            break
        suffix = st + suffix
        cands.append((k, suffix))
    return cands[::-1]


def _split_rows(lines: List[str], nchar: Optional[int] = None, symbol_map=None,
                fmt: str = 'tabela') -> List[Tuple[str, str]]:
    """Divide linhas 'nome estados' usando o nº de caracteres (dado ou da maioria)."""
    parsed = []
    for ln in lines:
        toks = _tokens(ln)
        if len(toks) < 2:
            continue
        parsed.append((ln, toks, _candidates(toks, symbol_map)))
    if not parsed:
        return []
    if nchar is None:
        votes: Dict[int, int] = {}
        for _ln, _t, cands in parsed:
            for L in {len(s) for _k, s in cands}:
                votes[L] = votes.get(L, 0) + 1
        if not votes:
            raise MatrixParseError(f'Não encontrei estados de caracteres nas linhas ({fmt}).')
        nchar = max(votes, key=lambda L: (votes[L], L))
    rows = []
    for ln, toks, cands in parsed:
        match = [(k, s) for k, s in cands if len(s) == nchar]
        if not match:
            nome = ln.strip()[:60]
            raise MatrixParseError(
                f'A linha "{nome}…" não tem {nchar} caracteres como as demais ({fmt}). '
                'Confira se há estado faltando, sobrando ou separado do resto.')
        k, s = match[0]
        rows.append((_clean_name(' '.join(toks[:k])), s))
    return rows


def _finalize(rows: List[Tuple[str, str]], fmt: str, allow_continue: bool = False,
              nchar: Optional[int] = None, matchchar: Optional[str] = None) -> Dict[str, str]:
    """Junta linhas (intercaladas se permitido), resolve MATCHCHAR e '.', e
    recusa nomes repetidos."""
    seqs: Dict[str, str] = {}
    order: List[str] = []
    for name, states in rows:
        if not name:
            continue
        if name in seqs:
            full = nchar is not None and len(seqs[name]) >= nchar
            if not allow_continue or full:
                raise MatrixParseError(f'O táxon "{name}" aparece mais de uma vez na matriz ({fmt}).')
            seqs[name] += states
        else:
            seqs[name] = states
            order.append(name)
    if matchchar and order:
        ref = seqs[order[0]]
        for n in order[1:]:
            seqs[n] = ''.join(ref[i] if c == matchchar and i < len(ref) else c for i, c in enumerate(seqs[n]))
    return {n: seqs[n].replace('.', '?') for n in order}


# ─── FASTA ────────────────────────────────────────────────────────────────────

def parse_fasta(content: str) -> Dict[str, str]:
    """FASTA: '>' + nome (pode ter espaços); sequência em uma ou várias linhas."""
    rows, name, buf = [], None, []
    for line in _clean_text(content).split('\n'):
        s = line.strip()
        if not s or s.startswith(';'):
            continue
        if s.startswith('>'):
            if name is not None:
                rows.append((name, ''.join(buf)))
            name, buf = _clean_name(s[1:]), []
        elif name is not None:
            for tok in _tokens(s):
                st = _state_token(tok)
                if st is None:
                    raise MatrixParseError(f'Símbolo inválido "{tok}" na sequência de "{name}" (FASTA).')
                buf.append(st)
    if name is not None:
        rows.append((name, ''.join(buf)))
    return _finalize(rows, 'FASTA')


# ─── PHYLIP ───────────────────────────────────────────────────────────────────

def parse_phylip_alignment(content: str) -> Dict[str, str]:
    """PHYLIP sequencial, intercalado, relaxado (nomes de qualquer tamanho,
    inclusive com espaços) ou estrito (nome nas 10 primeiras colunas)."""
    lines = [l for l in _clean_text(content).split('\n') if l.strip()]
    if not lines:
        return {}
    head = lines[0].split()
    try:
        ntax, nchar = int(head[0]), int(head[1])
    except (ValueError, IndexError):
        return parse_fasta(content)
    data = lines[1:]

    # 1) Sequencial (uma linha por táxon), nomes com ou sem espaços
    if len(data) >= ntax:
        try:
            rows = _split_rows(data[:ntax], nchar, fmt='PHYLIP')
            if len(rows) == ntax and len(data) == ntax:
                return _finalize(rows, 'PHYLIP', nchar=nchar)
        except MatrixParseError:
            pass
        # 2) Estrito: nome nas colunas 1–10, estados a partir da 11ª
        strict = []
        for ln in data[:ntax]:
            st = _state_token(re.sub(r'\s+', '', ln[10:]))
            if st is None or len(st) != nchar:
                strict = None
                break
            strict.append((_clean_name(ln[:10]), st))
        if strict and len(data) == ntax:
            return _finalize(strict, 'PHYLIP estrito', nchar=nchar)

    # 3) Intercalado: 1º bloco com nomes, demais blocos na mesma ordem
    names, seqs = [], {}
    for ln in data[:ntax]:
        toks = _tokens(ln)
        cands = _candidates(toks)
        if not cands:
            raise MatrixParseError(f'Não consegui separar o nome dos estados em "{ln.strip()[:60]}" (PHYLIP).')
        k, s = cands[0]
        nm = _clean_name(' '.join(toks[:k]))
        names.append(nm)
        seqs[nm] = s
    i = 0
    for ln in data[ntax:]:
        toks = _tokens(ln)
        cands = _candidates(toks) if len(toks) > 1 else []
        nm_try = _clean_name(' '.join(toks[:cands[0][0]])) if cands else None
        if nm_try in seqs:
            seqs[nm_try] += cands[0][1]
        else:
            st = _state_token(''.join(toks))
            if st is None:
                raise MatrixParseError(f'Linha inválida no bloco intercalado: "{ln.strip()[:60]}" (PHYLIP).')
            seqs[names[i % ntax]] += st
            i += 1
    if len(set(names)) != len(names):
        raise MatrixParseError('Há nomes de táxons repetidos no arquivo PHYLIP.')
    return {n: seqs[n].replace('.', '?') for n in names}


# ─── Matriz de distâncias (PHYLIP quadrada/triangular ou CSV) ─────────────────

def parse_phylip_matrix(content: str) -> Tuple[List[str], List[List[float]]]:
    """Matriz de distâncias em PHYLIP (quadrada ou triangular) ou CSV/TSV.
    Nomes podem ter espaços; triangulares são completadas por simetria."""
    text = _clean_text(content)
    lines = [l for l in text.split('\n') if l.strip()]
    if not lines:
        return [], []

    def num(s):
        try:
            return float(s.replace(',', '.')) if s.strip() else None
        except ValueError:
            return None

    delim = _detect_delimiter(lines)
    if delim:
        table = [[c.strip() for c in r] for r in _csv.reader(_io.StringIO('\n'.join(lines)), delimiter=delim)]
        if table and (table[0][0] == '' or all(num(c) is None for c in table[0][1:] if c)):
            table = table[1:]                     # cabeçalho com os nomes
        taxa = [_clean_name(r[0]) for r in table]
        rows = [[num(c) for c in r[1:] if c != ''] for r in table]
    else:
        start = 1 if re.fullmatch(r'\s*\d+\s*', lines[0]) else 0
        taxa, rows = [], []
        for ln in lines[start:]:
            toks = ln.split()
            k = len(toks)
            while k > 0 and num(toks[k - 1]) is not None:
                k -= 1
            if k == 0:
                k = 1
            taxa.append(_clean_name(' '.join(toks[:k])))
            rows.append([num(t) for t in toks[k:]])
    n = len(taxa)
    if len(set(taxa)) != n:
        raise MatrixParseError('Há nomes de táxons repetidos na matriz de distâncias.')
    M = [[0.0] * n for _ in range(n)]
    lens = [len(r) for r in rows]
    if all(L == n for L in lens):
        M = [[float(v) for v in r] for r in rows]
    elif all(L == i for i, L in enumerate(lens)) or all(L == i + 1 for i, L in enumerate(lens)):
        for i, r in enumerate(rows):                       # triangular inferior
            for j, v in enumerate(r[:i]):
                M[i][j] = M[j][i] = float(v)
    elif all(L == n - i for i, L in enumerate(lens)) or all(L == n - i - 1 for i, L in enumerate(lens)):
        for i, r in enumerate(rows):                       # triangular superior
            off = i if len(r) == n - i else i + 1
            for k, v in enumerate(r):
                j = off + k
                if j != i:
                    M[i][j] = M[j][i] = float(v)
    else:
        raise MatrixParseError('A matriz de distâncias não é quadrada nem triangular: confira se algum valor está faltando.')
    return taxa, M


# ─── Tabelas delimitadas (CSV vírgula/ponto e vírgula, TSV) ───────────────────

def _detect_delimiter(lines: List[str]) -> Optional[str]:
    sample = lines[:min(len(lines), 20)]
    best, best_score = None, 0
    for d in ('\t', ';', ','):
        try:
            counts = [len(r) for r in _csv.reader(_io.StringIO('\n'.join(sample)), delimiter=d)]
        except _csv.Error:
            continue
        if not counts or max(counts) < 3:
            continue
        common = max(set(counts), key=counts.count)
        score = counts.count(common) * common
        if counts.count(common) >= max(2, len(counts) // 2) and score > best_score:
            best, best_score = d, score
    return best


def _parse_delimited(content: str, delim: str) -> Dict[str, str]:
    lines = [l for l in _clean_text(content).split('\n') if l.strip()]
    table = list(_csv.reader(_io.StringIO('\n'.join(lines)), delimiter=delim))
    while table and not any(c.strip() for c in table[-1]):
        table.pop()
    # ignora células vazias no fim da linha (comum em exportações do Excel)
    table = [r[:max([i + 1 for i, c in enumerate(r) if c.strip()] or [0])] for r in table]
    fmt = {'\t': 'TSV', ';': 'CSV com ponto e vírgula', ',': 'CSV'}[delim]

    def row_states(cells):
        if len(cells) == 1:                       # sequência inteira numa célula
            return _state_token(re.sub(r'\s+', '', cells[0]))
        out = []
        for c in cells:
            c = c.strip()
            st = '?' if c == '' else _state_token(c)
            if st is None or len(st) != 1:        # cada célula = um estado
                return None
            out.append(st)
        return ''.join(out)

    rows = []
    for idx, r in enumerate(table):
        if not r:
            continue
        name = _clean_name(r[0])
        st = row_states(r[1:])
        if st is None:
            if idx == 0 or name.lower() in _HEADER_WORDS or name == '':
                continue                           # linha de cabeçalho
            raise MatrixParseError(f'A linha do táxon "{name}" tem células que não são estados de caractere ({fmt}).')
        if idx == 0 and (name.lower() in _HEADER_WORDS or st == '123456789'[:len(st)]):
            continue                               # cabeçalho numerado 1, 2, 3...
        rows.append((name, st))
    lens = {len(s) for _n, s in rows}
    if len(lens) > 1:
        common = max(lens, key=lambda L: sum(1 for _n, s in rows if len(s) == L))
        bad = [n for n, s in rows if len(s) != common][:5]
        raise MatrixParseError(f'Linhas com número de caracteres diferente de {common} ({fmt}): {", ".join(bad)}.')
    return _finalize(rows, fmt)


# ─── NEXUS ────────────────────────────────────────────────────────────────────

def _strip_nexus_comments(text: str) -> str:
    out, depth, quote = [], 0, False
    for c in text:
        if c == "'" and depth == 0:
            quote = not quote
        if not quote and c == '[':
            depth += 1
            continue
        if not quote and c == ']' and depth:
            depth -= 1
            continue
        if depth == 0:
            out.append(c)
    return ''.join(out)


def parse_nexus(content: str) -> Dict[str, str]:
    """NEXUS (DATA/CHARACTERS): nomes com ou sem aspas, sequencial ou
    intercalado, MISSING/GAP/MATCHCHAR personalizados."""
    text = _strip_nexus_comments(_clean_text(content))
    dims = re.search(r'\bDIMENSIONS\b([^;]*);', text, re.IGNORECASE)
    nchar = None
    if dims:
        m = re.search(r'NCHAR\s*=\s*(\d+)', dims.group(1), re.IGNORECASE)
        nchar = int(m.group(1)) if m else None
    fmt = re.search(r'\bFORMAT\b([^;]*);', text, re.IGNORECASE)
    fmt_s = fmt.group(1) if fmt else ''

    def opt(key):
        m = re.search(key + r'\s*=\s*(?:"([^"]+)"|(\S))', fmt_s, re.IGNORECASE)
        return (m.group(1) or m.group(2)) if m else None

    missing, gap, matchchar = opt('MISSING'), opt('GAP'), opt('MATCHCHAR')
    smap = {}
    if missing and missing != '?':
        smap[missing] = '?'
        smap[missing.lower()] = '?'
    if gap and gap != '-':
        smap[gap] = '-'
    mm = re.search(r'\bMATRIX\b(.*?);', text, re.IGNORECASE | re.DOTALL)
    if not mm:
        return {}
    lines = [l for l in mm.group(1).split('\n') if l.strip()]
    interleave = bool(re.search(r'\bINTERLEAVE\b(?!\s*=\s*NO)', fmt_s, re.IGNORECASE))

    rows = []
    quoted = all(_tokens(l)[0][0] in '\'"' for l in lines)
    if quoted or interleave:
        for l in lines:
            toks = _tokens(l)
            name = _clean_name(toks[0])
            st = ''
            for t in toks[1:]:
                s = _state_token(t, smap)
                if s is None:
                    raise MatrixParseError(f'Símbolo inválido "{t}" na linha de "{name}" (NEXUS).')
                st += s
            rows.append((name, st))
    else:
        rows = _split_rows(lines, nchar, smap, fmt='NEXUS')
    mc = matchchar if matchchar else None
    if mc:
        rows = [(n, s.replace('.', '\x00') if mc == '.' else s) for n, s in rows]
        res = _finalize(rows, 'NEXUS', allow_continue=True, nchar=nchar, matchchar='\x00' if mc == '.' else mc)
        return res
    return _finalize(rows, 'NEXUS', allow_continue=True, nchar=nchar)


# ─── TNT ──────────────────────────────────────────────────────────────────────

def parse_tnt(content: str) -> Dict[str, str]:
    """TNT xread: título opcional entre aspas, 'NCHAR NTAX', linhas
    'nome estados' (polimorfismos entre colchetes) e blocos &[...] intercalados."""
    text = _clean_text(content)
    m = re.search(r'\bxread\b', text, re.IGNORECASE)
    if not m:
        return {}
    rest = text[m.end():]
    rest = re.sub(r"^\s*'[^']*'", ' ', rest, count=1)     # título
    dm = re.search(r'^\s*(\d+)\s+(\d+)', rest)
    if not dm:
        raise MatrixParseError('Não encontrei a linha "nº de caracteres  nº de táxons" após xread (TNT).')
    nchar, ntax = int(dm.group(1)), int(dm.group(2))
    body = rest[dm.end():]
    end = re.search(r'^\s*;', body, re.MULTILINE)
    body = body[:end.start()] if end else body
    rows = []
    for l in body.split('\n'):
        s = l.strip()
        last = ';' in s
        s = s.split(';')[0].strip()
        if not s or s.startswith('&'):
            if last:
                break
            continue
        toks = _tokens(s)
        name = _clean_name(toks[0])
        st = ''
        for t in toks[1:]:
            x = _state_token(t)
            if x is None:
                raise MatrixParseError(f'Símbolo inválido "{t}" na linha de "{name}" (TNT).')
            st += x
        rows.append((name, st))
        if last:
            break
    seqs = _finalize(rows, 'TNT', allow_continue=True, nchar=nchar)
    if len(seqs) != ntax:
        raise MatrixParseError(f'O arquivo TNT declara {ntax} táxons, mas encontrei {len(seqs)}.')
    return seqs


# ─── Compatibilidade com funções antigas ──────────────────────────────────────

def clean_character_states(s: str) -> str:
    st = _state_token(re.sub(r'\s+', '', s or ''))
    return (st or '').replace('.', '?')


def split_taxon_and_states(line: str) -> Tuple[str, str]:
    toks = _tokens(line.strip())
    cands = _candidates(toks)
    if not cands:
        return '', ''
    k, s = cands[0]
    return _clean_name(' '.join(toks[:k])), s.replace('.', '?')


def parse_character_matrix(content: str) -> Dict[str, str]:
    """Tabela de caracteres (CSV, ponto e vírgula, TSV ou espaços)."""
    lines = [l for l in _clean_text(content).split('\n') if l.strip()
             and not l.strip().startswith(('#', '//', '/*', '!'))]
    if not lines:
        return {}
    delim = _detect_delimiter(lines)
    if delim:
        return _parse_delimited('\n'.join(lines), delim)
    first = _tokens(lines[0])
    if first and _clean_name(first[0]).lower() in _HEADER_WORDS and not _candidates(first):
        lines = lines[1:]
    elif first and _clean_name(first[0]).lower() in _HEADER_WORDS:
        # cabeçalho tipo "Taxa 01 02 03": números com 2+ dígitos não são estados
        if any(len(t) > 1 for t in first[1:]):
            lines = lines[1:]
    rows = _split_rows(lines, None, fmt='tabela')
    return _finalize(rows, 'tabela')


def parse_alignment_auto(content: str) -> Dict[str, str]:
    """Detecta o formato e lê a matriz: FASTA, TNT, NEXUS, PHYLIP, CSV
    (vírgula ou ponto e vírgula), TSV ou tabela separada por espaços."""
    s = _clean_text(content).strip()
    if not s:
        return {}
    if s.startswith('>'):
        return parse_fasta(s)
    if re.search(r'\bxread\b', s, re.IGNORECASE):
        return parse_tnt(s)
    upper = s.upper()
    if upper.startswith('#NEXUS') or re.search(r'\bMATRIX\b', upper):
        return parse_nexus(s)
    first = s.split('\n')[0].split()
    if len(first) == 2 and all(re.fullmatch(r'\d+', t) for t in first):
        return parse_phylip_alignment(s)
    return parse_character_matrix(s)


# ─── Outgroup declared inside the file ────────────────────────────────────────

def parse_outgroup_from_text(content: str) -> str:
    """Extracts an outgroup declaration embedded in the matrix file, if any.

    Recognised conventions (case-insensitive):
      * a comment/line ``[OUTGROUP: name1, name2, ...]`` or ``OUTGROUP: a, b`` —
        works inside NEXUS ``[ ]`` comments and as a plain line in TNT/CSV;
      * a PAUP* ``outgroup name1 name2 ... ;`` command;
      * a TNT ``outgroup`` command with taxon NAMES.
    Returns a comma-separated string of names (empty string if none found).
    """
    # [OUTGROUP: a, b, c]  or  OUTGROUP: a, b, c   (the most portable convention)
    m = re.search(r'OUTGROUP\s*[:=]\s*([^\]\n\r;]+)', content, re.IGNORECASE)
    if m:
        names = [n.strip().strip("'\"") for n in re.split(r'[,\s]+', m.group(1)) if n.strip()]
        if names:
            return ", ".join(names)

    # PAUP*/TNT command:  outgroup name1 name2 ... ;
    m = re.search(r'\boutgroup\b\s+([^;]+);', content, re.IGNORECASE)
    if m:
        raw = m.group(1)
        names = [n.strip().strip("'\"") for n in re.split(r'[,\s]+', raw) if n.strip()]
        # Ignore pure taxon-number lists (TNT numeric form) — we cannot map an
        # index to a name reliably here without the full taxon order.
        names = [n for n in names if not re.fullmatch(r'\d+', n)]
        if names:
            return ", ".join(names)

    return ""


def parse_newick(newick_str: str) -> TreeNode:
    """Parses a Newick string into a TreeNode tree."""
    newick_str = newick_str.strip()
    if newick_str.endswith(';'):
        newick_str = newick_str[:-1]
        
    def parse_node(s: str) -> Tuple[TreeNode, int]:
        s = s.strip()
        if not s.startswith('('):
            # It's a leaf node. Syntax: Name:BranchLength or Name
            colon_idx = s.find(':')
            if colon_idx != -1:
                name = s[:colon_idx].strip()
                try:
                    bl = float(s[colon_idx+1:])
                except ValueError:
                    bl = 0.1
                return TreeNode(name, bl), len(s)
            else:
                return TreeNode(s.strip(), None), len(s)
                
        # It's an internal node. Syntax: (child1,child2,...)Name:BranchLength
        node = TreeNode()
        i = 1  # Skip '('
        
        while i < len(s):
            # Find matching parenthesis or comma to split children
            # We must be careful with nested parentheses
            depth = 0
            j = i
            while j < len(s):
                if s[j] == '(':
                    depth += 1
                elif s[j] == ')':
                    if depth == 0:
                        break
                    depth -= 1
                elif s[j] == ',':
                    if depth == 0:
                        break
                j += 1
                
            child, parsed_len = parse_node(s[i:j])
            node.add_child(child)
            
            i = j
            if s[i] == ',':
                i += 1  # Skip comma and parse next child
            elif s[i] == ')':
                i += 1  # Skip ')' and extract internal node label & branch length
                break
                
        # Extract internal node label / branch length
        remaining = s[i:]
        # Find bounds of label & branch length
        end_idx = 0
        for char in remaining:
            if char in (',', ')', ';'):
                break
            end_idx += 1
            
        label_part = remaining[:end_idx].strip()
        colon_idx = label_part.find(':')
        if colon_idx != -1:
            node.name = label_part[:colon_idx].strip()
            if not node.name:
                node.name = None  # None for blank label
            try:
                node.branch_length = float(label_part[colon_idx+1:])
            except ValueError:
                node.branch_length = 0.1
        else:
            node.name = label_part if label_part else None
            node.branch_length = None
            
        return node, i + end_idx

    tree, _ = parse_node(newick_str)
    return tree


# ─── Tree Construction Methods ───────────────────────────────────────────────

def upgma(taxa: List[str], d_matrix: List[List[float]], weighted: bool = False) -> TreeNode:
    """Builds a tree using UPGMA (weighted=False) or WPGMA (weighted=True) algorithm."""
    n = len(taxa)
    # Deep copy the matrix
    matrix = [row[:] for row in d_matrix]
    
    # Active nodes map: list of TreeNode
    nodes = [TreeNode(name) for name in taxa]
    
    # Tracks the size (number of leaves) in each node cluster
    cluster_sizes = [1 for _ in range(n)]
    
    # Main clustering loop
    while len(nodes) > 1:
        # Find minimum distance in active matrix
        min_d = float('inf')
        u, v = -1, -1
        curr_n = len(nodes)
        
        for i in range(curr_n):
            for j in range(i+1, curr_n):
                if matrix[i][j] < min_d:
                    min_d = matrix[i][j]
                    u, v = i, j
                    
        if u == -1 or v == -1:
            break
            
        # Merge node u and node v.
        node_u = nodes[u]
        node_v = nodes[v]
        
        parent = TreeNode()
        # Set node heights / branch lengths
        # In UPGMA, parent height is min_d / 2
        # branch length = height - child height
        height = min_d / 2.0
        
        node_u_height = node_u.metadata.get('height', 0.0)
        node_v_height = node_v.metadata.get('height', 0.0)
        
        node_u.branch_length = max(0.0, height - node_u_height)
        node_v.branch_length = max(0.0, height - node_v_height)
        
        parent.add_child(node_u)
        parent.add_child(node_v)
        parent.metadata['height'] = height
        
        # Calculate new sizes
        size_u = cluster_sizes[u]
        size_v = cluster_sizes[v]
        new_size = size_u + size_v
        
        # Calculate new distances from parent cluster to all other clusters
        new_row = []
        for i in range(curr_n):
            if i == u or i == v:
                continue
            # Distance update formula:
            if weighted:
                # WPGMA: simple average
                d_new = (matrix[u][i] + matrix[v][i]) / 2.0
            else:
                # UPGMA: arithmetic mean weighted by cluster size
                d_new = (size_u * matrix[u][i] + size_v * matrix[v][i]) / new_size
            new_row.append(d_new)
            
        # Re-construct distance matrix
        new_matrix = []
        for i in range(curr_n):
            if i == u or i == v:
                continue
            new_matrix_row = []
            for j in range(curr_n):
                if j == u or j == v:
                    continue
                new_matrix_row.append(matrix[i][j])
            new_matrix.append(new_matrix_row)
            
        # Append the new cluster column/row to new_matrix
        for i in range(len(new_matrix)):
            new_matrix[i].append(new_row[i])
        new_matrix.append(new_row + [0.0])
        
        matrix = new_matrix
        
        # Update active nodes list
        new_nodes = [nodes[i] for i in range(curr_n) if i != u and i != v]
        new_nodes.append(parent)
        nodes = new_nodes
        
        # Update cluster sizes
        new_sizes = [cluster_sizes[i] for i in range(curr_n) if i != u and i != v]
        new_sizes.append(new_size)
        cluster_sizes = new_sizes
        
    return nodes[0]


def neighbor_joining(taxa: List[str], d_matrix: List[List[float]]) -> TreeNode:
    """Builds a tree using Neighbor Joining (NJ) algorithm (Saitou and Nei 1987)."""
    n = len(taxa)
    matrix = [row[:] for row in d_matrix]
    nodes = [TreeNode(name) for name in taxa]
    
    # NJ runs until we have 2 nodes remaining, which are then connected by a single branch
    while len(nodes) > 2:
        curr_n = len(nodes)
        
        # 1. Compute net divergence r[i] for each node
        r = [sum(matrix[i]) for i in range(curr_n)]
        
        # 2. Find pair (i,j) that minimizes Q-criterion: Q[i,j] = (N - 2)*d(i,j) - r[i] - r[j]
        min_q = float('inf')
        u, v = -1, -1
        
        for i in range(curr_n):
            for j in range(i+1, curr_n):
                q = (curr_n - 2) * matrix[i][j] - r[i] - r[j]
                if q < min_q:
                    min_q = q
                    u, v = i, j
                    
        if u == -1 or v == -1:
            break
            
        node_u = nodes[u]
        node_v = nodes[v]
        
        # 3. Calculate branch lengths from parent to u and v
        # d(parent, u) = 0.5 * d(u,v) + (r[u] - r[v]) / (2 * (N - 2))
        d_uv = matrix[u][v]
        bl_u = 0.5 * d_uv + (r[u] - r[v]) / (2.0 * (curr_n - 2))
        bl_v = d_uv - bl_u
        bl_u, bl_v = _no_negative_pair(bl_u, bl_v, d_uv)
        node_u.branch_length = bl_u
        node_v.branch_length = bl_v
        
        parent = TreeNode()
        parent.add_child(node_u)
        parent.add_child(node_v)
        
        # 4. Compute distance from parent node to all other nodes:
        # d(parent, k) = 0.5 * (d(u,k) + d(v,k) - d(u,v))
        new_row = []
        for i in range(curr_n):
            if i == u or i == v:
                continue
            d_new = 0.5 * (matrix[u][i] + matrix[v][i] - d_uv)
            new_row.append(d_new)
            
        # Re-construct matrix
        new_matrix = []
        for i in range(curr_n):
            if i == u or i == v:
                continue
            new_matrix_row = []
            for j in range(curr_n):
                if j == u or j == v:
                    continue
                new_matrix_row.append(matrix[i][j])
            new_matrix.append(new_matrix_row)
            
        # Append the new column/row
        for i in range(len(new_matrix)):
            new_matrix[i].append(new_row[i])
        new_matrix.append(new_row + [0.0])
        
        matrix = new_matrix
        
        # Update active nodes list
        new_nodes = [nodes[i] for i in range(curr_n) if i != u and i != v]
        new_nodes.append(parent)
        nodes = new_nodes
        
    # Hook the final 2 nodes together
    if len(nodes) == 2:
        node_u = nodes[0]
        node_v = nodes[1]
        dist = matrix[0][1]
        
        # Connect to a root node
        root = TreeNode()
        node_u.branch_length = max(0.0, dist / 2.0)
        node_v.branch_length = max(0.0, dist / 2.0)
        root.add_child(node_u)
        root.add_child(node_v)
        return root

    return nodes[0]


def _no_negative_pair(bl_u: float, bl_v: float, d_uv: float) -> Tuple[float, float]:
    """Ramo negativo vira zero e a diferença passa para o ramo irmão, mantendo
    a soma d(u,v) (Kuhner & Felsenstein 1994; como MEGA e PAUP*)."""
    if bl_u < 0:
        return 0.0, max(0.0, d_uv)
    if bl_v < 0:
        return max(0.0, d_uv), 0.0
    return bl_u, bl_v


def bionj(taxa: List[str], d_matrix: List[List[float]]) -> TreeNode:
    """BIONJ (Gascuel 1997): NJ com estimativa da variância das distâncias.

    É a árvore inicial padrão do PhyML, do IQ-TREE e do FastME; costuma ser
    mais precisa que o NJ quando as distâncias são grandes.
    """
    n = len(taxa)
    if n < 3:
        return neighbor_joining(taxa, d_matrix)
    D = [row[:] for row in d_matrix]
    V = [row[:] for row in d_matrix]
    nodes = [TreeNode(name) for name in taxa]
    while len(nodes) > 2:
        m = len(nodes)
        r = [sum(D[i]) for i in range(m)]
        best, u, v = float('inf'), 0, 1
        for i in range(m):
            for j in range(i + 1, m):
                q = (m - 2) * D[i][j] - r[i] - r[j]
                if q < best:
                    best, u, v = q, i, j
        d_uv = D[u][v]
        bl_u = 0.5 * d_uv + (r[u] - r[v]) / (2.0 * (m - 2))
        bl_v = d_uv - bl_u
        # λ que minimiza a variância da nova distância
        if m > 2 and V[u][v] > 0:
            s = sum(V[v][k] - V[u][k] for k in range(m) if k != u and k != v)
            lam = 0.5 + s / (2.0 * (m - 2) * V[u][v])
            lam = min(1.0, max(0.0, lam))
        else:
            lam = 0.5
        new_d, new_v = [], []
        for k in range(m):
            if k == u or k == v:
                continue
            new_d.append(lam * (D[u][k] - bl_u) + (1 - lam) * (D[v][k] - bl_v))
            new_v.append(lam * V[u][k] + (1 - lam) * V[v][k] - lam * (1 - lam) * V[u][v])
        bl_u, bl_v = _no_negative_pair(bl_u, bl_v, d_uv)
        nodes[u].branch_length, nodes[v].branch_length = bl_u, bl_v
        parent = TreeNode()
        parent.add_child(nodes[u])
        parent.add_child(nodes[v])
        keep = [k for k in range(m) if k != u and k != v]
        D = [[D[i][j] for j in keep] + [new_d[a]] for a, i in enumerate(keep)] + [new_d + [0.0]]
        V = [[V[i][j] for j in keep] + [new_v[a]] for a, i in enumerate(keep)] + [new_v + [0.0]]
        nodes = [nodes[k] for k in keep] + [parent]
    root = TreeNode()
    dist = max(0.0, D[0][1])
    for nd in nodes:
        nd.branch_length = dist / 2.0
        root.add_child(nd)
    root.metadata['method'] = 'BIONJ'
    return root


# ─── Fitch-Margoliash (FM) Least-Squares ─────────────────────────────────────

# Árvores não enraizadas para FM e ME: adj[nó] = lista de vizinhos; folhas são
# 0..n-1 (na ordem de `taxa`), nós internos têm ids ≥ n. Comprimentos ficam em
# um dicionário com chave (menor id, maior id).

def _ekey(a: int, b: int) -> Tuple[int, int]:
    return (a, b) if a < b else (b, a)


def _to_unrooted(tree: TreeNode, taxa: List[str]):
    """TreeNode → (adj, comprimentos) binária e sem raiz."""
    idx = {t: i for i, t in enumerate(taxa)}
    adj: Dict[int, List[int]] = {}
    length: Dict[Tuple[int, int], float] = {}
    nxt = [len(taxa)]

    def nid(node):
        if node.is_leaf():
            return idx[node.name]
        k = nxt[0]
        nxt[0] += 1
        return k

    def link(a, b, ln):
        adj.setdefault(a, []).append(b)
        adj.setdefault(b, []).append(a)
        length[_ekey(a, b)] = max(0.0, ln or 0.0)

    def walk(node, me):
        for ch in node.children:
            c = nid(ch)
            link(me, c, ch.branch_length)
            walk(ch, c)

    root_id = nid(tree)
    adj.setdefault(root_id, [])
    walk(tree, root_id)
    # raiz de grau 2: some, e os dois vizinhos ficam ligados pela soma
    if len(adj[root_id]) == 2:
        a, b = adj.pop(root_id)
        ln = length.pop(_ekey(root_id, a)) + length.pop(_ekey(root_id, b))
        adj[a][adj[a].index(root_id)] = b
        adj[b][adj[b].index(root_id)] = a
        length[_ekey(a, b)] = ln
    # politomias viram nós binários ligados por ramos de comprimento zero
    for v in list(adj):
        while v >= len(taxa) and len(adj[v]) > 3:
            x, y = adj[v][-2], adj[v][-1]
            w = nxt[0]
            nxt[0] += 1
            adj[v] = adj[v][:-2] + [w]
            adj[w] = [v, x, y]
            for z in (x, y):
                adj[z][adj[z].index(v)] = w
                length[_ekey(w, z)] = length.pop(_ekey(v, z))
            length[_ekey(v, w)] = 0.0
    return adj, length


def _from_unrooted(adj, length, taxa: List[str]) -> TreeNode:
    """(adj, comprimentos) → TreeNode com a raiz no meio do ramo do 1º táxon
    (o enraizamento pelo outgroup é aplicado depois)."""
    n = len(taxa)

    def build(prev, v):
        node = TreeNode(taxa[v] if v < n else None, length.get(_ekey(prev, v), 0.0))
        if v >= n:
            for w in adj[v]:
                if w != prev:
                    node.add_child(build(v, w))
        return node

    u = adj[0][0]
    half = length.get(_ekey(0, u), 0.0) / 2.0
    root = TreeNode()
    leaf0 = TreeNode(taxa[0], half)
    sub = build(0, u)
    sub.branch_length = half
    root.add_child(leaf0)
    root.add_child(sub)
    return root


def _internal_edges(adj, n):
    return [(u, v) for u in adj for v in adj[u] if u < v and u >= n and v >= n]


def _nni_swap(adj, u, v, which: int):
    """NNI no ramo interno u–v: troca o 2º vizinho de u pelo 1º ou 2º de v.
    Devolve os dados para desfazer."""
    a_side = [x for x in adj[u] if x != v]
    c_side = [x for x in adj[v] if x != u]
    b, c = a_side[1], c_side[which]
    adj[u][adj[u].index(b)] = c
    adj[v][adj[v].index(c)] = b
    adj[b][adj[b].index(u)] = v
    adj[c][adj[c].index(v)] = u
    return (u, v, b, c)


def _nni_undo(adj, undo):
    u, v, b, c = undo
    adj[u][adj[u].index(c)] = b
    adj[v][adj[v].index(b)] = c
    adj[b][adj[b].index(v)] = u
    adj[c][adj[c].index(u)] = v


def _nni_hill_climb(adj, n, score, max_sweeps: int, deadline: float) -> Tuple[float, int]:
    """Busca local por NNI: aceita a primeira troca que melhora o critério e
    repete até não haver melhora (ou acabar o número de varreduras/tempo)."""
    import time
    best = score(adj)
    sweeps = 0
    improved = True
    while improved and sweeps < max_sweeps and time.monotonic() < deadline:
        improved = False
        sweeps += 1
        for u, v in _internal_edges(adj, n):
            if v not in adj[u]:
                continue
            for which in (0, 1):
                undo = _nni_swap(adj, u, v, which)
                s = score(adj)
                if s < best - 1e-10 * max(1.0, abs(best)):
                    best, improved = s, True
                    break
                _nni_undo(adj, undo)
            if time.monotonic() >= deadline:
                break
    return best, sweeps


def _leaf_paths(adj, n):
    """Para cada par de folhas i<j, a lista de ramos (chaves) do caminho."""
    paths = {}
    for i in range(n):
        stack = [(i, -1, [])]
        while stack:
            v, prev, path = stack.pop()
            if v < n and v > i:
                paths[(i, v)] = path
            for w in adj[v]:
                if w != prev and (w >= n or w > i):
                    stack.append((w, v, path + [_ekey(v, w)]))
    return paths


def _solve_spd(A: List[List[float]], b: List[float]) -> List[float]:
    """Resolve A·x = b (A simétrica positiva definida) por Cholesky."""
    m = len(b)
    L = [[0.0] * m for _ in range(m)]
    for i in range(m):
        Li, Ai = L[i], A[i]
        for j in range(i + 1):
            Lj = L[j]
            s = Ai[j]
            for k in range(j):
                s -= Li[k] * Lj[k]
            if i == j:
                Li[i] = math.sqrt(s if s > 1e-14 else 1e-14)
            else:
                Li[j] = s / Lj[j]
    y = [0.0] * m
    for i in range(m):
        s = b[i]
        Li = L[i]
        for k in range(i):
            s -= Li[k] * y[k]
        y[i] = s / Li[i]
    x = [0.0] * m
    for i in range(m - 1, -1, -1):
        s = y[i]
        for k in range(i + 1, m):
            s -= L[k][i] * x[k]
        x[i] = s / L[i][i]
    return x


def _fm_fit(adj, n, D, power: float = 2.0):
    """Mínimos quadrados ponderados de Fitch & Margoliash (1967), como o
    programa fitch do PHYLIP: minimiza Σ (d_ij − p_ij)² / d_ij^P (P = 2),
    sem ramos negativos (ramos que ficariam negativos são fixados em zero e
    o sistema é resolvido de novo). Devolve (soma de quadrados, comprimentos)."""
    paths = _leaf_paths(adj, n)
    edges = sorted({_ekey(u, v) for u in adj for v in adj[u]})
    eidx = {e: k for k, e in enumerate(edges)}
    E = len(edges)
    rows = []
    for (i, j), path in paths.items():
        d = D[i][j]
        w = 1.0 / (max(d, 1e-4) ** power) if power else 1.0
        rows.append(([eidx[e] for e in path], d, w))
    zero = set()
    x = [0.0] * E
    for _ in range(E):
        free = [k for k in range(E) if k not in zero]
        pos = {k: a for a, k in enumerate(free)}
        m = len(free)
        A = [[0.0] * m for _ in range(m)]
        bb = [0.0] * m
        for ks, d, w in rows:
            fk = [pos[k] for k in ks if k in pos]
            for a in fk:
                bb[a] += w * d
                Aa = A[a]
                for c in fk:
                    Aa[c] += w
        sol = _solve_spd(A, bb) if m else []
        neg = [free[a] for a, val in enumerate(sol) if val < -1e-12]
        x = [0.0] * E
        for a, k in enumerate(free):
            x[k] = max(0.0, sol[a])
        if not neg:
            break
        zero.update(neg)
    ss = 0.0
    ss_rel = 0.0
    for ks, d, w in rows:
        p = sum(x[k] for k in ks)
        ss += w * (d - p) ** 2
        if d > 0:
            ss_rel += ((d - p) / d) ** 2
    return ss, {e: x[k] for e, k in eidx.items()}, ss_rel, len(rows)


def fitch_margoliash(taxa: List[str], d_matrix: List[List[float]],
                     max_sweeps: int = 50, time_limit: float = 90.0) -> TreeNode:
    """Fitch-Margoliash (mínimos quadrados ponderados, P = 2), como o fitch do PHYLIP.

    Começa pela árvore BIONJ e melhora a topologia por NNI, escolhendo a que
    tem a menor soma de quadrados ponderada. Relata também o "Average Percent
    Standard Deviation" do PHYLIP. Acima de 60 táxons só os comprimentos são
    ajustados (sem rearranjos), para o cálculo não ficar lento demais.
    """
    import time
    n = len(taxa)
    if n < 3:
        tree = neighbor_joining(taxa, d_matrix)
        tree.metadata['method'] = 'Fitch-Margoliash'
        return tree
    adj, _len = _to_unrooted(bionj(taxa, d_matrix), taxa)
    deadline = time.monotonic() + time_limit
    sweeps = 0
    if n > 3 and n <= 60 and max_sweeps > 0:
        _best, sweeps = _nni_hill_climb(adj, n, lambda a: _fm_fit(a, n, d_matrix)[0], max_sweeps, deadline)
    ss, lengths, ss_rel, npairs = _fm_fit(adj, n, d_matrix)
    tree = _from_unrooted(adj, lengths, taxa)
    dof = npairs - (2 * n - 3)
    tree.metadata['method'] = 'Fitch-Margoliash'
    tree.metadata['fm_sum_of_squares'] = round(ss, 8)
    if dof > 0:
        tree.metadata['fm_apsd'] = round(100.0 * math.sqrt(ss_rel / dof), 4)
    tree.metadata['fm_nni_sweeps'] = sweeps
    if n > 60:
        tree.metadata['fm_note'] = 'Mais de 60 táxons: topologia do BIONJ, só os comprimentos foram ajustados por mínimos quadrados.'
    return tree


def _bme_length(adj, n, D) -> float:
    """Comprimento da árvore pelo critério de evolução mínima balanceada
    (Pauplin 2000; Desper & Gascuel 2002, FastME): Σ 2^(1−τij)·dij, onde τij é
    o número de ramos entre as folhas i e j."""
    total = 0.0
    for i in range(n):
        Di = D[i]
        seen = {i: 0}
        frontier = [i]
        while frontier:
            nxt = []
            for v in frontier:
                dv = seen[v] + 1
                for w in adj[v]:
                    if w not in seen:
                        seen[w] = dv
                        nxt.append(w)
            frontier = nxt
        for j in range(i + 1, n):
            total += Di[j] * 2.0 ** (1 - seen[j])
    return total


def _bme_branch_lengths(adj, n, D) -> Dict[Tuple[int, int], float]:
    """Comprimentos de ramo balanceados (Desper & Gascuel 2002), via médias
    balanceadas Δ entre subárvores."""
    wmemo = {}

    def weights(x, y):
        """Pesos das folhas da subárvore em y, olhando para longe de x."""
        key = (x, y)
        r = wmemo.get(key)
        if r is not None:
            return r
        if y < n:
            r = {y: 1.0}
        else:
            kids = [w for w in adj[y] if w != x]
            r = {}
            f = 1.0 / len(kids)
            for k in kids:
                for leaf, wt in weights(y, k).items():
                    r[leaf] = r.get(leaf, 0.0) + f * wt
        wmemo[key] = r
        return r

    def delta(X, Y):
        wx, wy = weights(*X), weights(*Y)
        s = 0.0
        for a, pa in wx.items():
            Da = D[a]
            for b, pb in wy.items():
                s += pa * pb * Da[b]
        return s

    out = {}
    for u in adj:
        for v in adj[u]:
            if u > v:
                continue
            if u < n or v < n:
                leaf, inner = (u, v) if u < n else (v, u)
                if inner < n:                      # só 2 táxons
                    out[_ekey(u, v)] = D[u][v]
                    continue
                B, C = [(inner, w) for w in adj[inner] if w != leaf][:2]
                Lf = (inner, leaf)
                ln = 0.5 * (delta(Lf, B) + delta(Lf, C) - delta(B, C))
            else:
                A, B = [(u, w) for w in adj[u] if w != v][:2]
                C, Dd = [(v, w) for w in adj[v] if w != u][:2]
                ln = (0.25 * (delta(A, C) + delta(B, Dd) + delta(A, Dd) + delta(B, C))
                      - 0.5 * (delta(A, B) + delta(C, Dd)))
            out[_ekey(u, v)] = max(0.0, ln)
    return out


def minimum_evolution(taxa: List[str], d_matrix: List[List[float]],
                      max_sweeps: int = 50, time_limit: float = 90.0) -> TreeNode:
    """Evolução Mínima balanceada (BME), como o FastME.

    Parte da árvore BIONJ e faz busca por NNI escolhendo a topologia de menor
    comprimento balanceado; os comprimentos de ramo também são os balanceados.
    """
    import time
    n = len(taxa)
    if n < 4:
        tree = neighbor_joining(taxa, d_matrix)
        tree.metadata['method'] = 'Minimum Evolution'
        return tree
    adj, _len = _to_unrooted(bionj(taxa, d_matrix), taxa)
    deadline = time.monotonic() + time_limit
    best, sweeps = _nni_hill_climb(adj, n, lambda a: _bme_length(a, n, d_matrix), max_sweeps, deadline)
    lengths = _bme_branch_lengths(adj, n, d_matrix)
    tree = _from_unrooted(adj, lengths, taxa)
    tree.metadata['method'] = 'Minimum Evolution'
    tree.metadata['me_tree_length'] = round(best, 8)
    tree.metadata['me_nni_sweeps'] = sweeps
    return tree


# ─── Bootstrap Support ───────────────────────────────────────────────────────

def _get_leaves_ordered(node: TreeNode) -> List[TreeNode]:
    """Returns leaves of the subtree in left-to-right order."""
    if node.is_leaf():
        return [node]
    result: List[TreeNode] = []
    for c in node.children:
        result.extend(_get_leaves_ordered(c))
    return result


def _build_distance_tree(taxa: List[str], d_matrix: List[List[float]], method: str,
                         replicate: bool = False) -> TreeNode:
    """Constrói a árvore de distância pelo nome do método. Nas réplicas de
    bootstrap, FM e ME fazem uma busca NNI mais curta (o critério é o mesmo)."""
    m = (method or 'NJ').upper()
    if m == 'UPGMA':
        return upgma(taxa, d_matrix, weighted=False)
    if m == 'WPGMA':
        return upgma(taxa, d_matrix, weighted=True)
    if m == 'FM':
        if replicate:
            return fitch_margoliash(taxa, d_matrix, max_sweeps=2 if len(taxa) <= 40 else 0, time_limit=10.0)
        return fitch_margoliash(taxa, d_matrix)
    if m == 'ME':
        if replicate:
            return minimum_evolution(taxa, d_matrix, max_sweeps=5, time_limit=10.0)
        return minimum_evolution(taxa, d_matrix)
    if m == 'BIONJ':
        return bionj(taxa, d_matrix)
    return neighbor_joining(taxa, d_matrix)


def _get_internal_clades(node: TreeNode) -> List[List[str]]:
    """Returns the leaf-name set of every internal (non-trivial) clade."""
    result: List[List[str]] = []

    def rec(n: TreeNode):
        if n.is_leaf():
            return
        leaves = [l.name for l in _get_leaves_ordered(n) if l.name]
        if len(leaves) > 1:
            result.append(leaves)
        for c in n.children:
            rec(c)

    rec(node)
    return result


def _attach_support(node: TreeNode, counts: Dict[frozenset, int], n_reps: int):
    """Writes bootstrap percentages into each internal node's metadata['support']."""
    if not node.is_leaf() and node.children:
        leaves = frozenset(l.name for l in _get_leaves_ordered(node) if l.name)
        if leaves in counts:
            node.metadata['support'] = round(counts[leaves] / n_reps * 100)
        for c in node.children:
            _attach_support(c, counts, n_reps)


def _tree_splits(tree: TreeNode, taxa: List[str]) -> List[frozenset]:
    """Bipartições não triviais de uma árvore (lado sem o 1º táxon), para que a
    comparação entre réplicas não dependa de onde a raiz foi colocada."""
    idx = {t: i for i, t in enumerate(taxa)}
    n = len(taxa)
    full = frozenset(range(n))
    out = []

    def rec(node):
        if node.is_leaf():
            i = idx.get(node.name)
            return frozenset([i]) if i is not None else frozenset()
        s = frozenset().union(*[rec(c) for c in node.children])
        if node.parent is not None:
            k = full - s if 0 in s else s
            if 1 < len(k) < n - 1:
                out.append(k)
        return s

    rec(tree)
    return out


def _attach_split_support(tree: TreeNode, taxa: List[str], counts: Dict[frozenset, int], n_reps: int):
    """Escreve o suporte (%) em cada nó interno a partir das bipartições."""
    idx = {t: i for i, t in enumerate(taxa)}
    full = frozenset(range(len(taxa)))

    def rec(node):
        if node.is_leaf():
            i = idx.get(node.name)
            return frozenset([i]) if i is not None else frozenset()
        s = frozenset().union(*[rec(c) for c in node.children])
        node.metadata.pop('support', None)
        if node.parent is not None:
            k = full - s if 0 in s else s
            if k in counts:
                node.metadata['support'] = round(counts[k] / n_reps * 100)
        return s

    rec(tree)


def bootstrap_support(seqs: Dict[str, str], n_reps: int, method: str = 'NJ',
                      model: str = 'JC69', outgroup: Optional[str] = None,
                      parsimony_options: Optional[Dict[str, Any]] = None,
                      seed: Optional[int] = None) -> TreeNode:
    """Árvore + suporte de bootstrap (%) em cada clado.

    As colunas da matriz são reamostradas com reposição `n_reps` vezes e cada
    réplica é analisada com O MESMO método da árvore principal (antes, com MP,
    as réplicas eram feitas por Neighbor Joining). A contagem usa bipartições,
    então não depende da raiz, e o suporte é escrito depois do enraizamento
    pelo outgroup, para cair nos clados certos.
    """
    import random
    rng = random.Random(seed) if seed is not None else random.Random()
    taxa = list(seqs.keys())
    seq_len = max((len(s) for s in seqs.values()), default=0)
    m = (method or 'NJ').upper()
    popts = dict(parsimony_options or {})

    if m == 'MP':
        tree = maximum_parsimony_tree(seqs, **popts)
    else:
        o_taxa, o_matrix, _ = compute_distance_matrix(seqs, model)
        tree = _build_distance_tree(o_taxa, o_matrix, m)

    if outgroup:
        meta = dict(tree.metadata)
        tree = reroot(tree, outgroup)
        for k in ('mp_replicates', 'mp_best_hits', 'mp_n_trees', 'mp_length', 'parsimony_score'):
            if k in meta and k not in tree.metadata:
                tree.metadata[k] = meta[k]
    if seq_len == 0 or n_reps <= 0:
        return tree

    counts: Dict[frozenset, int] = {s: 0 for s in _tree_splits(tree, taxa)}

    if m == 'MP':
        # Reamostrar colunas = dar a cada caractere um peso igual ao nº de vezes
        # que foi sorteado; a matriz codificada é reaproveitada em todas as réplicas.
        data = _FitchData(seqs, taxa)
        tbr = popts.get('rearrange', 'tbr') == 'tbr'
        for _ in range(n_reps):
            mult = [0] * data.nchar
            for _k in range(data.nchar):
                mult[rng.randrange(data.nchar)] += 1
            groups: Dict[int, int] = {}
            for j, w in enumerate(mult):
                if w:
                    groups[w] = groups.get(w, 0) | (1 << j)
            wg = tuple(groups.items())
            adj, _ = _mp_search(data, rng, wg, n_reps=1, n_starts=2, iterations=5, tbr=tbr)
            # Só conta clados sustentados na réplica (ramos que não podem ter
            # comprimento zero), como o TNT; uma resolução arbitrária de
            # politomia não é evidência para o clado.
            for s in _mp_supported_splits(adj, data, wg):
                if s in counts:
                    counts[s] += 1
    else:
        for _ in range(n_reps):
            cols = [rng.randrange(seq_len) for _k in range(seq_len)]
            resampled = {t: ''.join(seqs[t][c] for c in cols) for t in taxa}
            b_taxa, b_matrix, _ = compute_distance_matrix(resampled, model)
            b_tree = _build_distance_tree(b_taxa, b_matrix, m, replicate=True)
            for s in _tree_splits(b_tree, taxa):
                if s in counts:
                    counts[s] += 1

    _attach_split_support(tree, taxa, counts, n_reps)
    tree.metadata['bootstrap_reps'] = n_reps
    return tree


# ─── Character Parsimony (MP) Fitch Algorithm ────────────────────────────────

# Characters treated as missing / fully ambiguous (cost no steps in parsimony).
_MISSING_STATES = frozenset({'-', '?', 'N', 'n', 'X', 'x'})


# Códigos ambíguos IUPAC (só em dados de nucleotídeos): na parcimônia o
# terminal admite qualquer um dos estados do conjunto, como PAUP*, TNT e
# Mesquite. Antes R, Y, ... viravam um 5º "estado" e custavam passos falsos.
_IUPAC_SETS = {'R': 'AG', 'Y': 'CT', 'S': 'CG', 'W': 'AT', 'K': 'GT', 'M': 'AC',
               'B': 'CGT', 'D': 'AGT', 'H': 'ACT', 'V': 'ACG'}


def _fitch_state_set(ch: str, nucleotide: bool) -> Optional[frozenset]:
    """Conjunto de estados admitidos por uma célula (None = dado ausente)."""
    if ch in _MISSING_STATES:
        return None
    poly = _POLY_SETS.get(ch)
    if poly is not None:
        if not nucleotide:
            return poly
        out = set()
        for c in poly:
            c = 'T' if c == 'U' else c
            out |= set(_IUPAC_SETS.get(c, c))
        return frozenset(out)
    if nucleotide:
        if ch == 'U':
            ch = 'T'
        amb = _IUPAC_SETS.get(ch)
        if amb is not None:
            return frozenset(amb)
    return frozenset((ch,))


def _min_hitting_set_size(sets: List[frozenset]) -> int:
    """Menor nº de estados que intersecta todos os conjuntos (passos mínimos + 1)."""
    distinct = set(sets)
    if not distinct:
        return 0
    if all(len(s) == 1 for s in distinct):
        return len(distinct)
    # remove conjuntos que contêm outro (são atingidos automaticamente)
    minimal = [s for s in distinct if not any(o < s for o in distinct)]
    states = sorted(set().union(*minimal))
    if len(states) > 16:   # nunca ocorre com caracteres reais; limite de segurança
        return len({min(s) for s in minimal})
    from itertools import combinations
    for k in range(1, len(states) + 1):
        for combo in combinations(states, k):
            h = set(combo)
            if all(s & h for s in minimal):
                return k
    return len(states)


def character_step_bounds(seqs: Dict[str, str], taxa: Optional[List[str]] = None):
    """Passos mínimos (m) e máximos (g) de cada caractere em qualquer árvore,
    para caracteres não ordenados (Fitch), com terminais ambíguos/polimórficos
    tratados como incerteza (convenção do TNT/WinClada).

    m = (menor conjunto de estados que atinge todos os terminais) − 1
    g = min sobre os estados s do nº de terminais que não admitem s (árvore-estrela)
    Dado ausente ('?', '-', 'N') não entra em nenhum dos dois."""
    taxa = taxa or list(seqs.keys())
    L = max((len(seqs[t]) for t in taxa), default=0)
    norm = [seqs[t].upper().ljust(L, '-')[:L] for t in taxa]
    nucleotide = looks_nucleotide(norm)
    mins, maxs = [], []
    for j in range(L):
        col = [_fitch_state_set(row[j], nucleotide) for row in norm]
        col = [s for s in col if s is not None]
        if len(col) < 2:
            mins.append(0); maxs.append(0)
            continue
        m = max(0, _min_hitting_set_size(col) - 1)
        states = set().union(*col)
        g = min(sum(1 for s in col if st not in s) for st in states)
        mins.append(m)
        maxs.append(max(g, m))
    return mins, maxs


def _fitch_tree_length(tree: TreeNode, data: '_FitchData', wgroups=None) -> int:
    """Comprimento de Fitch/Hartigan de uma árvore (exato em politomias).
    `wgroups` = ((peso, máscara de caracteres), ...) restringe/pondera colunas."""
    idx = {t: i for i, t in enumerate(data.taxa)}
    missing = tuple(data.all for _ in range(data.K))
    total = 0

    def down(node):
        nonlocal total
        if node.is_leaf():
            i = idx.get(node.name)
            return data.leaves[i] if i is not None else missing
        sets = [down(c) for c in node.children]
        p, c = data.join_many(sets, wgroups)
        total += c
        return p

    if not tree.is_leaf():
        down(tree)
    return int(total)


def parsimony_indices(seqs: Dict[str, str], tree: TreeNode,
                      length: Optional[float] = None) -> Dict[str, Any]:
    """Índices de homoplasia do conjunto de caracteres (como PAUP* e TNT):

    CI  = M / L                      (Kluge & Farris 1969)
    RI  = (G − L) / (G − M)          (Farris 1989)
    RC  = CI × RI
    HI  = 1 − CI
    CI* = CI sem caracteres não informativos (PAUP*: "CI excluding
          uninformative characters"), M e L só dos informativos.
    M/G = soma dos passos mínimos/máximos possíveis de cada caractere.
    RI fica None quando nenhum caractere é informativo (G = M)."""
    if not seqs:
        return {}
    taxa = list(seqs.keys())
    data = _FitchData(seqs, taxa)
    mins, maxs = character_step_bounds(seqs, taxa)
    if length is None:
        length = _fitch_tree_length(tree, data)
    L = float(length)
    M, G = sum(mins), sum(maxs)
    inf_mask = 0
    M_inf = 0
    n_inf = 0
    for j, (m, g) in enumerate(zip(mins, maxs)):
        if g > m:
            inf_mask |= 1 << j
            M_inf += m
            n_inf += 1
    L_inf = _fitch_tree_length(tree, data, ((1, inf_mask),)) if inf_mask else 0

    ci = (M / L) if L > 0 else 1.0
    ri = ((G - L) / (G - M)) if G > M else None
    out = {
        'tree_length': L,
        'min_steps': M,
        'max_steps': G,
        'n_characters': len(mins),
        'informative_characters': n_inf,
        'consistency_index': round(ci, 4),
        'homoplasy_index': round(1.0 - ci, 4),
        'retention_index': round(ri, 4) if ri is not None else None,
        'rescaled_consistency_index': round(ci * ri, 4) if ri is not None else None,
        'ci_excluding_uninformative': round(M_inf / L_inf, 4) if L_inf > 0 else None,
    }
    return out


def fitch_parsimony_score(tree: TreeNode, alignment: Dict[str, str]) -> float:
    """Parsimony length of a topology under Fitch's algorithm (unordered states).

    Missing data and gaps ('?', '-', 'N', ...) are treated as full ambiguity and
    therefore cost no steps — matching the convention used by standard parsimony
    software (PAUP*, TNT, Mesquite). Multi-state characters (0/1/2..., A/C/G/T)
    are handled natively via bitmask state sets.
    """
    if not alignment:
        return 0.0
    # Hartigan nos nós com mais de 2 filhos: exato também para politomias
    # (ex.: árvores de parcimônia com ramos de comprimento zero colapsados).
    taxa = list(alignment.keys())
    return float(_fitch_tree_length(tree, _FitchData(alignment, taxa)))


# ─── Fast Parsimony Search Engine (SPR / TBR / Wagner / Ratchet) ─────────────
#
# Como o TNT, a busca não copia a árvore nem recalcula o comprimento do zero
# para cada rearranjo:
#   * Caracteres em paralelo: cada conjunto de estados é uma tupla de inteiros
#     ("planos"), um por estado; o bit j indica se o estado é possível no
#     caractere j. Uma operação AND/OR trata todos os caracteres de uma vez.
#   * Cálculo indireto (Goloboff 1996): com os conjuntos direcionais de cada
#     ramo calculados uma vez, o custo de reconectar uma subárvore S num ramo e
#     é  L(T') + L(S) + nº de caracteres em que  S ∩ X(e) = ∅ , sem reconstruir
#     a árvore. Isso vale para SPR e para TBR (S reenraizada em qualquer ramo).
#   * Pesos (ratchet e bootstrap) entram como grupos (peso, máscara de bits).

class _FitchData:
    """Codificação bit-paralela da matriz para o algoritmo de Fitch."""

    def __init__(self, seqs: Dict[str, str], taxa: List[str]):
        self.taxa = taxa
        n = len(taxa)
        L = max((len(seqs[t]) for t in taxa), default=0)
        norm = [seqs[t].upper().ljust(L, '-')[:L] for t in taxa]
        nucleotide = looks_nucleotide(norm)
        # conjunto de estados de cada célula (None = ausente)
        cells = [[_fitch_state_set(norm[i][j], nucleotide) for j in range(L)] for i in range(n)]
        self.cells = cells
        state_idx = [dict() for _ in range(L)]
        for j in range(L):
            d = state_idx[j]
            for i in range(n):
                st = cells[i][j]
                if st is None:
                    continue
                for ch in sorted(st):
                    if ch not in d:
                        d[ch] = len(d)
        K = max([len(d) for d in state_idx] + [1])
        self.n, self.nchar, self.K = n, L, K
        self.all = (1 << L) - 1
        # Plano s da coluna "cheia": todos os estados observados na coluna
        # (é o conjunto usado para dado ausente: custo zero).
        colfull = [0] * K
        for j, d in enumerate(state_idx):
            if not d:
                colfull[0] |= 1 << j
            for s in d.values():
                colfull[s] |= 1 << j
        leaves = []
        for i in range(n):
            planes = [0] * K
            row = cells[i]
            for j in range(L):
                st = row[j]
                bit = 1 << j
                if st is None:
                    for k in range(K):
                        if colfull[k] & bit:
                            planes[k] |= bit
                else:
                    for ch in st:
                        planes[state_idx[j][ch]] |= bit
            leaves.append(tuple(planes))
        self.leaves = leaves
        self.unit = ((1, self.all),)

    def join(self, a, b):
        """Une dois conjuntos de Fitch; devolve (conjunto, máscara de mudanças)."""
        ne = 0
        inter = []
        for x, y in zip(a, b):
            z = x & y
            inter.append(z)
            ne |= z
        empty = self.all & ~ne
        if empty:
            return tuple(z | (empty & (x | y)) for z, x, y in zip(inter, a, b)), empty
        return tuple(inter), 0

    def empty_of(self, a, b):
        ne = 0
        for x, y in zip(a, b):
            ne |= x & y
        return self.all & ~ne

    def join_many(self, sets, wgroups=None):
        """Hartigan (1973) para um nó com k filhos: em cada caractere o custo é
        k − (maior nº de filhos que admitem um mesmo estado) e o conjunto do nó
        são os estados com essa frequência máxima. Exato para politomias (o
        Fitch par a par superestima). Devolve (conjunto, custo)."""
        if len(sets) == 1:
            return sets[0], 0
        if len(sets) == 2:
            p, e = self.join(sets[0], sets[1])
            return p, self.cost(e, wgroups or self.unit)
        k, ALL = len(sets), self.all
        levels = []                               # levels[s][t]: ≥ t filhos admitem s
        for s in range(self.K):
            lv = [ALL] + [0] * k
            for x in sets:
                xs = x[s]
                for t in range(k, 0, -1):
                    lv[t] |= lv[t - 1] & xs
            levels.append(lv)
        M = [0] * (k + 2)
        for t in range(1, k + 1):
            acc = 0
            for lv in levels:
                acc |= lv[t]
            M[t] = acc
        res = [0] * self.K
        for t in range(1, k + 1):
            exact = M[t] & ~M[t + 1]
            if exact:
                for s, lv in enumerate(levels):
                    res[s] |= lv[t] & exact
        wg = wgroups or self.unit
        cost = 0
        for w, m in wg:
            cost += w * (k * (ALL & m).bit_count() - sum((M[t] & m).bit_count() for t in range(1, k + 1)))
        return tuple(res), cost

    @staticmethod
    def cost(empty, wgroups):
        if not empty:
            return 0
        if len(wgroups) == 1 and wgroups[0][0] == 1:
            return (empty & wgroups[0][1]).bit_count()
        return sum(w * (empty & m).bit_count() for w, m in wgroups)


def _mp_dirsets(adj, data: _FitchData, wgroups, override=None):
    """Conjuntos direcionais: d(u, v) = (conjunto, passos) da parte que contém v
    quando o ramo u–v é cortado. `override` troca a vizinhança de alguns nós
    (usado para avaliar a árvore com um nó suprimido sem copiá-la)."""
    n = data.n
    memo = {}
    join, cost, leaves = data.join, data.cost, data.leaves
    nb = (lambda w: override.get(w) or adj[w]) if override else (lambda w: adj[w])

    def d(u, v):
        key = (u, v)
        r = memo.get(key)
        if r is not None:
            return r
        if v < n:
            r = (leaves[v], 0)
        else:
            x, y = [w for w in nb(v) if w != u]
            a, ca = d(v, x)
            b, cb = d(v, y)
            p, e = join(a, b)
            r = (p, ca + cb + cost(e, wgroups))
        memo[key] = r
        return r

    return d, nb


def _mp_edges(start, nb):
    """Lista os ramos (p, q) da componente que contém `start`."""
    edges, stack, seen = [], [start], {start}
    while stack:
        p = stack.pop()
        for q in nb(p):
            if q not in seen:
                seen.add(q)
                edges.append((p, q))
                stack.append(q)
    return edges


def _mp_length(adj, data, wgroups, start=None):
    d, nb = _mp_dirsets(adj, data, wgroups)
    u = data.n if start is None else start
    v = adj[u][0]
    a, ca = d(u, v)
    b, cb = d(v, u)
    return ca + cb + data.cost(data.empty_of(a, b), wgroups)


def _mp_wagner(data: _FitchData, rng, wgroups) -> List[List[int]]:
    """Adição passo a passo (Wagner) com ordem aleatória dos táxons."""
    n = data.n
    order = list(range(n))
    rng.shuffle(order)
    adj: List[List[int]] = [[] for _ in range(2 * n - 2)]
    a, b, c = order[:3]
    root = n
    adj[root] = [a, b, c]
    adj[a], adj[b], adj[c] = [root], [root], [root]
    nxt = n + 1
    for leaf in order[3:]:
        d, nb = _mp_dirsets(adj, data, wgroups)
        best, ties = None, []
        lp = data.leaves[leaf]
        for p, q in _mp_edges(root, nb):
            X, _ = data.join(d(p, q)[0], d(q, p)[0])
            c_ = data.cost(data.empty_of(lp, X), wgroups)
            if best is None or c_ < best:
                best, ties = c_, [(p, q)]
            elif c_ == best:
                ties.append((p, q))
        p, q = rng.choice(ties)
        w = nxt
        nxt += 1
        adj[p][adj[p].index(q)] = w
        adj[q][adj[q].index(p)] = w
        adj[w] = [p, q, leaf]
        adj[leaf] = [w]
    return adj


def _mp_best_move(adj, data, wgroups, u, v, gd, tbr: bool):
    """Melhor reconexão para o corte do ramo u–v (S = lado de v, u interno).
    Devolve (comprimento, ramo_em_T', ramo_em_S' ou None)."""
    n = data.n
    c, d_ = [w for w in adj[u] if w != v]
    override = {c: [d_ if z == u else z for z in adj[c]],
                d_: [c if z == u else z for z in adj[d_]]}
    dT, nbT = _mp_dirsets(adj, data, wgroups, override)
    t_edges = _mp_edges(c, nbT)
    Xt = []
    for p, q in t_edges:
        X, _ = data.join(dT(p, q)[0], dT(q, p)[0])
        Xt.append(X)
    a, ca = dT(c, d_)
    b, cb = dT(d_, c)
    L_T = ca + cb + data.cost(data.empty_of(a, b), wgroups)

    if v < n:
        s_opts = [(data.leaves[v], None)]
        L_S = 0
        orig_s = None
    else:
        x, y = [w for w in adj[v] if w != u]
        orig_s = (x, y)
        Sset, L_S = gd(u, v)
        if not tbr:
            s_opts = [(Sset, orig_s)]
        else:
            ov = {x: [y if z == v else z for z in adj[x]],
                  y: [x if z == v else z for z in adj[y]]}
            dS, nbS = _mp_dirsets(adj, data, wgroups, ov)
            s_opts = []
            for p, q in _mp_edges(x, nbS):
                X, _ = data.join(dS(p, q)[0], dS(q, p)[0])
                s_opts.append((X, (p, q)))

    base = L_T + L_S
    best_len, best = None, []
    empty_of, cost = data.empty_of, data.cost
    for Xs, es in s_opts:
        is_orig_s = (es is None) or (es == orig_s) or (es == (orig_s[1], orig_s[0]) if orig_s else False)
        for k, Xe in enumerate(Xt):
            et = t_edges[k]
            if is_orig_s and (et == (c, d_) or et == (d_, c)):
                continue                       # é a própria árvore atual
            ln = base + cost(empty_of(Xs, Xe), wgroups)
            if best_len is None or ln < best_len:
                best_len, best = ln, [(et, es)]
            elif ln == best_len:
                best.append((et, es))
    return best_len, best


def _mp_apply(adj, u, v, et, es):
    """Aplica a reconexão: corta u–v, suprime u (e v, se reenraizar S), e
    reconecta S no ramo `es` de S' e no ramo `et` de T'."""
    c, d_ = [w for w in adj[u] if w != v]
    adj[c][adj[c].index(u)] = d_
    adj[d_][adj[d_].index(u)] = c
    if es is not None:
        x, y = [w for w in adj[v] if w != u]
        adj[x][adj[x].index(v)] = y
        adj[y][adj[y].index(v)] = x
        r, s = es
        adj[r][adj[r].index(s)] = v
        adj[s][adj[s].index(r)] = v
        adj[v] = [r, s, u]
    p, q = et
    adj[p][adj[p].index(q)] = u
    adj[q][adj[q].index(p)] = u
    adj[u] = [p, q, v]


def _mp_climb(adj, data, wgroups, rng, tbr=True, max_rounds=10_000):
    """Busca local por SPR/TBR: aceita a primeira melhora encontrada (como o
    swapping do TNT) e recomeça até não haver rearranjo mais curto."""
    n = data.n
    for _ in range(max_rounds):
        gd, _nb = _mp_dirsets(adj, data, wgroups)
        cur = _mp_length(adj, data, wgroups)
        splits = []
        for u in range(n, 2 * n - 2):
            for v in adj[u]:
                if tbr and v >= n and v < u:
                    continue                   # TBR: cada ramo interno uma vez
                splits.append((u, v))
        rng.shuffle(splits)
        moved = False
        for u, v in splits:
            ln, moves = _mp_best_move(adj, data, wgroups, u, v, gd, tbr)
            if ln is not None and ln < cur:
                et, es = rng.choice(moves)
                _mp_apply(adj, u, v, et, es)
                moved = True
                break
        if not moved:
            return adj, cur
    return adj, _mp_length(adj, data, wgroups)


def _mp_splits(adj, data) -> List[frozenset]:
    """Bipartições não triviais (lado sem o táxon 0), independentes da raiz."""
    n = data.n
    out = []
    memo = {}

    def side(u, v):
        key = (u, v)
        r = memo.get(key)
        if r is None:
            if v < n:
                r = frozenset([v])
            else:
                r = frozenset().union(*[side(v, w) for w in adj[v] if w != u])
            memo[key] = r
        return r

    for u in range(n, 2 * n - 2):
        for v in adj[u]:
            if v >= n and u < v:
                s = side(u, v)
                if 0 in s:
                    s = frozenset(range(n)) - s
                if 1 < len(s) < n - 1:
                    out.append(s)
    return out


def _mp_supported_splits(adj, data: _FitchData, wgroups) -> List[frozenset]:
    """Bipartições cujo ramo NÃO pode ter comprimento zero (regra de colapso
    padrão do TNT: "comprimento mínimo = 0").

    Contrair o ramo u–v cria um nó de grau 4 (vizinhos a, b de u e c, d de v).
    Pelo algoritmo de Hartigan, o custo nesse nó, por caractere, é
    4 − (maior nº de vizinhos que admitem um mesmo estado). O ramo é colapsável
    se esse custo for igual ao custo da resolução binária atual."""
    n = data.n
    ALL = data.all
    gd, _ = _mp_dirsets(adj, data, wgroups)
    cost = data.cost
    out = []
    full = frozenset(range(n))
    side_memo = {}

    def side(u, v):
        key = (u, v)
        r = side_memo.get(key)
        if r is None:
            r = frozenset([v]) if v < n else frozenset().union(*[side(v, w) for w in adj[v] if w != u])
            side_memo[key] = r
        return r

    for u in range(n, 2 * n - 2):
        for v in adj[u]:
            if v < n or v < u:
                continue
            a, b = [w for w in adj[u] if w != v]
            c, d_ = [w for w in adj[v] if w != u]
            Sa, Sb, Sc, Sd = gd(u, a)[0], gd(u, b)[0], gd(v, c)[0], gd(v, d_)[0]
            ab, e1 = data.join(Sa, Sb)
            cd, e2 = data.join(Sc, Sd)
            e3 = data.empty_of(ab, cd)
            binary = cost(e1, wgroups) + cost(e2, wgroups) + cost(e3, wgroups)
            m2 = m3 = m4 = 0
            for A, B, C, D in zip(Sa, Sb, Sc, Sd):
                m2 |= (A & B) | (A & C) | (A & D) | (B & C) | (B & D) | (C & D)
                m3 |= (A & B & C) | (A & B & D) | (A & C & D) | (B & C & D)
                m4 |= A & B & C & D
            # custo = 3 − [≥2] − [≥3] − [≥4] em cada caractere
            if len(wgroups) == 1 and wgroups[0][0] == 1:
                msk = wgroups[0][1]
                poly = 3 * (ALL & msk).bit_count() - (m2 & msk).bit_count() - (m3 & msk).bit_count() - (m4 & msk).bit_count()
            else:
                poly = sum(w * (3 * (ALL & m).bit_count() - (m2 & m).bit_count() - (m3 & m).bit_count() - (m4 & m).bit_count())
                           for w, m in wgroups)
            if poly > binary:              # contrair aumenta o comprimento: ramo sustentado
                s = side(u, v)
                if 0 in s:
                    s = full - s
                if 1 < len(s) < n - 1:
                    out.append(s)
    return out


def _mp_to_treenode(adj, data, keep=None) -> TreeNode:
    """Converte a árvore não enraizada em TreeNode (raiz no ramo do 1º táxon).
    Com `keep` (bipartições sustentadas), os ramos de comprimento zero são
    colapsados em politomias, como o TNT faz antes de relatar as árvores."""
    n, taxa = data.n, data.taxa
    full = frozenset(range(n))

    def build(prev, v):
        """Devolve (lista de nós, folhas abaixo). Ramo colapsado = filhos
        de v sobem direto para o pai."""
        if v < n:
            return [TreeNode(taxa[v])], frozenset([v])
        kids, leaves = [], frozenset()
        for w in adj[v]:
            if w != prev:
                nodes, lv = build(v, w)
                kids.extend(nodes)
                leaves |= lv
        split = full - leaves if 0 in leaves else leaves
        if keep is not None and prev >= n and split not in keep:
            return kids, leaves
        node = TreeNode()
        for k in kids:
            node.add_child(k)
        return [node], leaves

    root = TreeNode()
    root.add_child(TreeNode(taxa[0]))
    nodes, _ = build(0, adj[0][0])
    for k in nodes:
        root.add_child(k)
    return root


def _mp_assign_branch_lengths(tree: TreeNode, data: _FitchData) -> int:
    """Comprimento de cada ramo = nº de mudanças numa reconstrução de Fitch
    (passagem descendente + atribuição de cima para baixo). A soma é o
    comprimento da árvore."""
    name_idx = {t: i for i, t in enumerate(data.taxa)}
    K, ALL = data.K, data.all
    down = {}

    def dn(node):
        if node.is_leaf():
            i = name_idx.get(node.name)
            down[id(node)] = data.leaves[i] if i is not None else tuple([ALL] + [0] * (K - 1))
            return down[id(node)]
        acc, _c = data.join_many([dn(ch) for ch in node.children])
        down[id(node)] = acc
        return acc

    def first(p):
        sel, taken = [], 0
        for x in p:
            f = x & ~taken
            sel.append(f)
            taken |= f
        return sel

    dn(tree)
    total = 0
    stack = [(tree, first(down[id(tree)]))]
    tree.branch_length = None
    while stack:
        node, sel = stack.pop()
        for ch in node.children:
            dc = down[id(ch)]
            inter = [a & b for a, b in zip(sel, dc)]
            keep = 0
            for z in inter:
                keep |= z
            fc = first(dc)
            sel_c = [z | (f & ~keep) for z, f in zip(inter, fc)]
            changes = (ALL & ~keep).bit_count()
            ch.branch_length = float(changes)
            total += changes
            stack.append((ch, sel_c))
    return total


def _mp_search(data: _FitchData, rng, wgroups, n_reps=1, n_starts=10,
               iterations=50, reweight_frac=0.25, tbr=True, patience=None,
               min_hits=1, max_extra_reps=0, stats=None, pool=None, pool_cap=500):
    """Wagner + SPR/TBR + ratchet (Nixon 1999) com réplicas independentes.
    `patience`: encerra o ratchet da réplica após esse nº de ciclos seguidos
    sem encontrar árvore mais curta (critério de parada, como no TNT).
    `min_hits`: como o "hit the best length N times" do TNT, o resultado só é
    aceito quando o menor comprimento foi alcançado por pelo menos `min_hits`
    réplicas independentes; senão roda até `max_extra_reps` réplicas extras.
    Uma única réplica pode ficar presa num ótimo local (ex.: 115 em vez de 114).
    `pool` (dict): guarda as árvores mais parcimoniosas DISTINTAS encontradas
    (já colapsadas pela regra 1 do TNT), para o consenso estrito."""

    def record(adj, ln):
        if pool is None:
            return
        if pool.get('len') is None or ln < pool['len']:
            pool['len'] = ln
            pool['trees'] = set()
        if ln == pool['len'] and len(pool['trees']) < pool_cap:
            pool['trees'].add(frozenset(_mp_supported_splits(adj, data, wgroups)))

    def one_replicate():
        rep_adj, rep_len = None, None
        for _ in range(max(1, n_starts)):
            adj = _mp_wagner(data, rng, wgroups)
            adj, ln = _mp_climb(adj, data, wgroups, rng, tbr)
            record(adj, ln)
            if rep_len is None or ln < rep_len:
                rep_adj, rep_len = adj, ln
        current = [list(x) for x in rep_adj]
        stale = 0
        for _ in range(max(0, iterations)):
            if patience is not None and stale >= patience:
                break
            # Perturbação: dobra o peso de ~25% dos caracteres e busca
            pert = 0
            for j in range(data.nchar):
                if rng.random() < reweight_frac:
                    pert |= 1 << j
            pw = tuple((w * 2, m & pert) for w, m in wgroups) + tuple((w, m & ~pert) for w, m in wgroups)
            pw = tuple((w, m) for w, m in pw if m)
            t1, _ = _mp_climb([list(x) for x in current], data, pw, rng, tbr)
            t2, ln = _mp_climb(t1, data, wgroups, rng, tbr)
            record(t2, ln)
            if ln < rep_len:
                rep_adj, rep_len = [list(x) for x in t2], ln
                current = t2
                stale = 0
            else:
                stale += 1
                if ln == rep_len:
                    current = t2               # caminha pelo platô de árvores iguais
        return rep_adj, rep_len

    best_adj, best_len, hits, done = None, None, 0, 0
    total_allowed = max(1, n_reps) + max(0, max_extra_reps)
    while done < total_allowed:
        if done >= max(1, n_reps) and hits >= min_hits:
            break                              # comprimento mínimo confirmado
        rep_adj, rep_len = one_replicate()
        done += 1
        if best_len is None or rep_len < best_len:
            best_adj, best_len, hits = rep_adj, rep_len, 1
        elif rep_len == best_len:
            hits += 1
    if stats is not None:
        stats.update({'replicates': done, 'best_hits': hits})
    return best_adj, best_len

def _mp_prepare(seqs: Dict[str, str]):
    taxa = list(seqs.keys())
    return taxa, _FitchData(seqs, taxa)


def parsimony_spr_search(seqs: Dict[str, str], start_tree: Optional[TreeNode] = None,
                         n_starts: int = 4, max_rounds: int = 100,
                         rearrange: str = 'spr',
                         seed: int = 0) -> Tuple[TreeNode, int]:
    """Busca local SPR/TBR a partir de várias árvores de Wagner (sem ratchet)."""
    import random
    taxa, data = _mp_prepare(seqs)
    rng = random.Random(seed)
    adj, ln = _mp_search(data, rng, data.unit, n_reps=1, n_starts=n_starts,
                         iterations=0, tbr=(rearrange == 'tbr'))
    tree = _mp_to_treenode(adj, data, set(_mp_supported_splits(adj, data, data.unit)))
    _mp_assign_branch_lengths(tree, data)
    return tree, int(ln)


def parsimony_ratchet(seqs: Dict[str, str], iterations: int = 60,
                      reweight_frac: float = 0.25, n_starts: int = 20,
                      max_rounds: int = 100, n_reps: int = 1,
                      rearrange: str = 'tbr',
                      seed: Optional[int] = None) -> Tuple[TreeNode, int]:
    """Ratchet de parcimônia (Nixon 1999) sobre busca SPR/TBR rápida."""
    import random
    taxa, data = _mp_prepare(seqs)
    rng = random.Random(seed) if seed is not None else random.Random()
    starts = max(1, n_starts // max(1, n_reps))
    info = {}
    pool = {}
    adj, ln = _mp_search(data, rng, data.unit, n_reps=n_reps, n_starts=starts,
                         iterations=iterations, reweight_frac=reweight_frac,
                         tbr=(rearrange == 'tbr'), patience=max(15, iterations // 4),
                         min_hits=2, max_extra_reps=max(3, 2 * n_reps), stats=info, pool=pool)
    # Consenso estrito das árvores mais parcimoniosas encontradas (como TNT e
    # PAUP*): só aparecem os clados presentes em TODAS. Antes era mostrada uma
    # única árvore, que podia ter clados ausentes em outras igualmente curtas.
    trees = pool.get('trees') or {frozenset(_mp_supported_splits(adj, data, data.unit))}
    keep = set(frozenset.intersection(*trees))
    tree = _mp_to_treenode(adj, data, keep)
    tree.metadata['mp_replicates'] = info.get('replicates')
    tree.metadata['mp_best_hits'] = info.get('best_hits')
    tree.metadata['mp_n_trees'] = len(trees)
    tree.metadata['mp_length'] = int(ln)
    _mp_assign_branch_lengths(tree, data)
    return tree, int(ln)


def maximum_parsimony_tree(seqs: Dict[str, str], search: bool = True,
                           strategy: str = 'ratchet', intensity: str = 'exhaustive',
                           rearrange: str = 'tbr', n_reps: Optional[int] = None,
                           n_starts: Optional[int] = None, ratchet_iters: Optional[int] = None,
                           max_rounds: int = 100, seed: Optional[int] = None) -> TreeNode:
    """Find a most-parsimonious tree and annotate parsimony length, CI and RI.

    Search intensity (réplicas × árvores de Wagner × ciclos de ratchet):
    - 'normal':     1 réplica,   15 Wagner, 40 ciclos
    - 'deep':       3 réplicas,  25 Wagner, 80 ciclos
    - 'exhaustive': 5 réplicas,  35 Wagner, 120 ciclos
    - 'ultra':     10 réplicas,  50 Wagner, 200 ciclos
    """
    taxa = list(seqs.keys())
    presets = {'normal': (1, 15, 40), 'deep': (3, 25, 80),
               'exhaustive': (5, 35, 120), 'ultra': (10, 50, 200)}
    p_reps, p_starts, p_iters = presets.get(intensity, presets['exhaustive'])
    reps = n_reps or p_reps
    starts = n_starts or p_starts
    iters = ratchet_iters if ratchet_iters is not None else p_iters

    if search and len(taxa) >= 4:
        if strategy == 'spr':
            tree, score = parsimony_spr_search(seqs, n_starts=starts, rearrange=rearrange,
                                               seed=seed if seed is not None else 0)
            tree.metadata['method'] = f'Maximum Parsimony ({rearrange.upper()})'
        else:
            tree, score = parsimony_ratchet(seqs, iterations=iters, n_starts=starts,
                                            n_reps=reps, rearrange=rearrange, seed=seed)
            tree.metadata['method'] = f'Maximum Parsimony ({rearrange.upper()} Ratchet {intensity.capitalize()})'
    else:
        nj_taxa, d_mat, _ = compute_distance_matrix(seqs, 'p-distance')
        tree = neighbor_joining(nj_taxa, d_mat)
        score = int(fitch_parsimony_score(tree, seqs))
        tree.metadata['method'] = 'Maximum Parsimony'

    tree.metadata['parsimony_score'] = float(score)

    # CI, RI, RC, HI e CI sem caracteres não informativos (como PAUP*/TNT)
    if seqs:
        tree.metadata.update(parsimony_indices(seqs, tree, score))
    return tree


# ─── Maximum Likelihood (ML) ─────────────────────────────────────────────────
# O motor de verossimilhança fica em ml_engine.py (GTR/TN93/F84/K2P/JC69, Mk/Mkv,
# +G4, poda de Felsenstein com escala, Newton nos ramos, NNI e SH-aLRT).

def maximum_likelihood_tree(seqs: Dict[str, str], model: str = 'JC69', gamma: bool = False,
                            sh_alrt_reps: int = 0, outgroup: Optional[str] = None,
                            time_limit: float = 150.0, seed: Optional[int] = None) -> TreeNode:
    """Árvore de ML: início BIONJ, busca NNI e (opcional) suporte SH-aLRT."""
    import ml_engine
    return ml_engine.ml_tree(seqs, model=model, gamma=gamma, sh_alrt_reps=sh_alrt_reps,
                             outgroup=outgroup, time_limit=time_limit, seed=seed)


def tree_log_likelihood(seqs: Dict[str, str], tree: TreeNode, model: str = 'JC69',
                        gamma: bool = False, time_limit: float = 30.0) -> Dict[str, Any]:
    """lnL (e AIC/BIC) de uma topologia fixa, com ramos e parâmetros otimizados."""
    import ml_engine
    return ml_engine.evaluate_tree(seqs, tree, model=model, gamma=gamma, time_limit=time_limit)


def order_children(tree: TreeNode, taxa: List[str]) -> TreeNode:
    """Ordem fixa dos ramos: cada nó lista primeiro o filho que contém o táxon
    que aparece antes na matriz (como TNT e PAUP*). Sem isso a ordem vinha da
    árvore interna da busca (aleatória), e a MESMA topologia era desenhada de
    um jeito diferente a cada execução. Não altera a topologia."""
    idx = {t: i for i, t in enumerate(taxa)}
    big = len(taxa)

    def rec(node):
        if node.is_leaf():
            return idx.get(node.name, big)
        keys = [(rec(c), c) for c in node.children]
        keys.sort(key=lambda kc: kc[0])
        node.children = [c for _, c in keys]
        return keys[0][0]

    rec(tree)
    return tree


class OutgroupError(ValueError):
    """Problema com os nomes de outgroup informados (mensagem para o usuário)."""


def _normalize_taxon_name(s: str) -> str:
    """Forma canônica para comparar nomes de táxons: ignora maiúsculas, aspas,
    parênteses/colchetes, '_' e diferenças de espaço/Unicode (ex.: espaço não
    separável e ligaduras que vêm ao copiar nomes de um PDF)."""
    import unicodedata
    s = unicodedata.normalize('NFKC', s or '')
    s = s.replace(' ', ' ').replace(' ', ' ').replace(' ', ' ')
    s = s.strip().strip('\'"‘’“”')
    s = re.sub(r'[\(\)\[\]\{\}]', ' ', s)
    s = s.replace('_', ' ').lower()
    return re.sub(r'\s+', ' ', s).strip()


def parse_outgroup_list(text: str) -> List[str]:
    """Divide o campo de outgroup em nomes. Separadores: vírgula, ponto e
    vírgula ou quebra de linha; nomes entre aspas podem conter vírgula."""
    out, buf, quote = [], [], None
    for c in (text or ''):
        if quote:
            if c == quote:
                quote = None
            else:
                buf.append(c)
        elif c in '"“”' or (c == "'" and not ''.join(buf).strip()):
            quote = '"' if c in '"“”' else "'"
        elif c in ',;\n':
            out.append(''.join(buf)); buf = []
        else:
            buf.append(c)
    out.append(''.join(buf))
    return [n.strip() for n in out if n.strip()]


def reroot(root: TreeNode, outgroup_name: str) -> TreeNode:
    """Enraíza a árvore pelo(s) grupo(s) externo(s) (nomes separados por vírgula).

    * Um táxon: a raiz fica no meio do ramo terminal desse táxon (como o
      comando `outgroup` do TNT, que usa um único terminal).
    * Vários táxons que formam um lado de uma bipartição da árvore: a raiz
      fica no ramo que separa esse conjunto do ingroup (os outgroups saem
      juntos, como grupo-irmão do ingroup; convenção do PAUP*).
    * Vários táxons que NÃO formam um grupo: em vez de escolher um pedaço
      arbitrário (como antes), enraíza no PRIMEIRO táxon da lista e registra
      um aviso em metadata['outgroup_warning'].
    """
    requested = parse_outgroup_list(outgroup_name)
    if not requested:
        return root
    req_norm = [_normalize_taxon_name(n) for n in requested]

    all_nodes = _get_all_nodes(root)
    leaves = [n for n in all_nodes if n.is_leaf() and n.name]
    by_norm: Dict[str, List[TreeNode]] = {}
    for lf in leaves:
        by_norm.setdefault(_normalize_taxon_name(lf.name), []).append(lf)

    # Nomes que só diferem por maiúsculas/_/parênteses tornariam a escolha ambígua
    ambiguous = [k for k in dict.fromkeys(req_norm) if len(by_norm.get(k, [])) > 1]
    if ambiguous:
        nomes = '; '.join(' / '.join(l.name for l in by_norm[k]) for k in ambiguous)
        raise OutgroupError(f'Há táxons diferentes com o mesmo nome (sem contar maiúsculas, "_" ou parênteses): {nomes}. '
                            'Renomeie-os na matriz para poder usá-los como outgroup.')

    missing = [requested[i] for i, k in enumerate(req_norm) if k not in by_norm]
    if missing:
        import difflib
        keys = list(by_norm)
        dicas = []
        for nm in missing:
            sug = difflib.get_close_matches(_normalize_taxon_name(nm), keys, n=1, cutoff=0.6)
            dicas.append(f'"{nm}"' + (f' (você quis dizer "{by_norm[sug[0]][0].name}"?)' if sug else ''))
        raise OutgroupError('Outgroup não encontrado na matriz: ' + ', '.join(dicas) +
                            '. Use os nomes exatamente como aparecem nos dados, separados por vírgula.')
    by_norm = {k: v[0] for k, v in by_norm.items()}

    out_leaves = [by_norm[k] for k in dict.fromkeys(req_norm)]
    out_ids = {id(l) for l in out_leaves}
    n_out, n_in = len(out_leaves), len(leaves) - len(out_leaves)
    warning = None

    if n_out == 1 or n_in == 0:
        target = out_leaves[0]
    else:
        # Procura um nó cujo clado seja exatamente os outgroups ou exatamente o
        # ingroup: os dois correspondem à mesma bipartição da árvore sem raiz.
        counts = {}

        def count(node):
            if node.is_leaf():
                c = (1, 0) if id(node) in out_ids else (0, 1)
            else:
                co = ci = 0
                for ch in node.children:
                    a, b = count(ch)
                    co += a
                    ci += b
                c = (co, ci)
            counts[id(node)] = c
            return c

        count(root)
        target = None
        for node in all_nodes:
            if node is root:
                continue
            co, ci = counts[id(node)]
            if (co == n_out and ci == 0) or (co == 0 and ci == n_in):
                target = node
                break
        if target is None:
            target = out_leaves[0]
            warning = ('Os táxons informados como outgroup não formam um grupo na árvore; '
                       f'a raiz foi colocada no primeiro deles ({out_leaves[0].name}).')

    if target.parent is None:
        if warning:
            root.metadata['outgroup_warning'] = warning
        return root

    # Caminho do alvo até a raiz atual, guardando os comprimentos ORIGINAIS
    # (antes cada ramo herdava o comprimento do vizinho ao inverter o caminho).
    path = []
    cur = target
    while cur is not None:
        path.append(cur)
        cur = cur.parent
    orig_len = [n.branch_length for n in path]

    half = (orig_len[0] or 0.0) / 2.0
    P = path[1]
    P.remove_child(target)
    for i in range(1, len(path) - 1):
        child, parent = path[i], path[i + 1]
        parent.remove_child(child)
        child.add_child(parent)
        parent.branch_length = orig_len[i]           # o ramo child–parent mantém seu comprimento

    new_root = TreeNode()
    new_root.metadata = {}
    target.branch_length = half
    P.branch_length = half
    new_root.add_child(target)
    new_root.add_child(P)

    # A raiz antiga pode ter ficado com um único filho: suprime o nó de grau 2
    old = path[-1]
    if len(old.children) == 1 and old.parent is not None:
        only = old.children[0]
        par = old.parent
        idx = par.children.index(old)
        par.children[idx] = only
        only.parent = par
        only.branch_length = (only.branch_length or 0.0) + (old.branch_length or 0.0)
        old.children = []
        old.parent = None

    if warning:
        new_root.metadata['outgroup_warning'] = warning
    return new_root


# ─── Statistics & Rooting ──────────────────────────────────────────

def tree_stats(tree: TreeNode) -> Dict[str, Any]:
    """Computes analytical stats for a phylogenetic tree."""
    all_nodes = _get_all_nodes(tree)
    leaves = [n for n in all_nodes if n.is_leaf()]
    internal = [n for n in all_nodes if not n.is_leaf()]
    
    branch_lengths = [n.branch_length for n in all_nodes if n.branch_length is not None]
    total_length = sum(branch_lengths) if branch_lengths else 0.0
    mean_bl = total_length / len(branch_lengths) if branch_lengths else 0.0
    max_bl = max(branch_lengths) if branch_lengths else 0.0
    min_bl = min(branch_lengths) if branch_lengths else 0.0
    
    depth = _max_depth(tree)
    leaf_names = [leaf.name for leaf in leaves if leaf.name]
    
    return {
        'n_taxa': len(leaves),
        'n_leaves': len(leaves),
        'n_internal': len(internal),
        'total_branch_length': round(total_length, 6),
        'mean_branch_length': round(mean_bl, 6),
        'max_branch_length': round(max_bl, 6),
        'min_branch_length': round(min_bl, 6),
        'tree_depth': depth,
        'taxa': leaf_names,
    }


def _get_all_nodes(node: TreeNode) -> List[TreeNode]:
    result = [node]
    for c in node.children:
        result.extend(_get_all_nodes(c))
    return result


def _max_depth(node: TreeNode, current=0) -> int:
    if node.is_leaf():
        return current
    return max(_max_depth(c, current+1) for c in node.children)


# ─── LLM Topological Facts Extractor ─────────────────────────────────────────

def extract_tree_facts(newick_str: str, outgroup_name: str = None,
                       taxa: Optional[List[str]] = None) -> str:
    """Fatos topológicos da árvore em JSON, para a IA não inventar relações.

    * `outgroup_name`: texto do campo de outgroup (um ou vários nomes).
    * `taxa`: nomes originais dos táxons. O Newick do navegador troca
      parênteses e vírgulas dos nomes por '_' ("Dicranomyia _Dicranomyia_
      quadra"); com a lista os nomes voltam ao original.
    Diz explicitamente se a árvore está enraizada pelo outgroup, separa
    outgroup e ingroup e lista as politomias."""
    if not newick_str or newick_str == 'Nenhuma árvore fornecida.':
        return "{}"
    try:
        tree = parse_newick(newick_str)
    except Exception:
        return "{}"

    # nomes originais
    if taxa:
        back = {re.sub(r'[\(\):;,]', '_', x): x for x in taxa}
        for nd in _get_all_nodes(tree):
            if nd.is_leaf() and nd.name in back:
                nd.name = back[nd.name]

    def get_leaves(node) -> list:
        if node.is_leaf():
            return [node.name] if node.name else []
        out = []
        for c in node.children:
            out.extend(get_leaves(c))
        return out

    def topology(node) -> str:
        if node.is_leaf():
            return node.name or "?"
        return "(" + ", ".join(topology(c) for c in node.children) + ")"

    all_leaves = get_leaves(tree)
    norm_leaf = {_normalize_taxon_name(x): x for x in all_leaves}
    og = []
    for nm in parse_outgroup_list(outgroup_name or ''):
        hit = norm_leaf.get(_normalize_taxon_name(nm))
        if hit and hit not in og:
            og.append(hit)
    og_set = set(og)

    # a raiz separa exatamente o outgroup do resto?
    root_sides = [set(get_leaves(c)) for c in tree.children]
    rooted_by_og = bool(og_set) and (any(s == og_set for s in root_sides) or
                                     any(s == set(all_leaves) - og_set for s in root_sides))
    if rooted_by_og:
        rooting = (f"Árvore ENRAIZADA pelo outgroup {', '.join(og)}. A raiz está entre o outgroup e o "
                   "restante; a ordem de ramificação a partir da raiz é interpretável.")
    elif og_set:
        rooting = (f"Outgroup informado ({', '.join(og)}), mas a raiz atual da árvore não o separa do restante "
                   "(a árvore pode ter sido reenraizada manualmente). Trate a raiz como a que está desenhada.")
    else:
        rooting = ("Nenhum outgroup informado: a raiz desenhada é arbitrária (ponto de enraizamento do método). "
                   "Não interprete qual linhagem é 'mais basal'.")

    facts_obj = {
        "enraizamento": rooting,
        "outgroup": og or None,
        "estrutura_aninhada": topology(tree),
        "grupos_irmaos_diretos": [],
        "clados": [],
        "politomias": [],
        "total_de_taxons": len(all_leaves),
        "nota": "Os nomes dentro de cada lista estao em ordem alfabetica e NAO indicam ordem de ramificacao. "
                "Use 'estrutura_aninhada' e o campo 'grupo_irmao' de cada clado para entender a hierarquia. "
                "Uma politomia significa que os dados NAO resolvem a relacao entre aqueles ramos.",
    }

    def walk(node, parent):
        if node.is_leaf():
            return
        leaves = get_leaves(node)
        if len(node.children) > 2:
            facts_obj["politomias"].append([sorted(get_leaves(c)) for c in node.children])
        if parent is not None:
            sister = []
            for s in parent.children:
                if s is not node:
                    sister.extend(get_leaves(s))
            if len(leaves) == 2:
                pair = sorted(leaves)
                if pair not in facts_obj["grupos_irmaos_diretos"]:
                    facts_obj["grupos_irmaos_diretos"].append(pair)
            elif len(leaves) > 2:
                item = {"membros": sorted(leaves), "grupo_irmao": sorted(sister)}
                if og_set and set(leaves) == set(all_leaves) - og_set:
                    item["observacao"] = "INGROUP (todos os táxons exceto o outgroup)"
                facts_obj["clados"].append(item)
        for c in node.children:
            walk(c, node)

    walk(tree, None)
    facts_obj["clados"].sort(key=lambda c: len(c["membros"]), reverse=True)
    for k in ("clados", "politomias", "grupos_irmaos_diretos"):
        if not facts_obj[k]:
            del facts_obj[k]
    return json.dumps(facts_obj, ensure_ascii=False, indent=2)
