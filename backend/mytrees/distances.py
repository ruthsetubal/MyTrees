"""Distâncias entre pares de sequências e estatísticas da matriz.

Os modelos de nucleotídeos usam só os sítios em que as DUAS bases são A, C, G
ou T (U = T): gaps, ausentes e códigos ambíguos ficam de fora (deleção par a
par). Quando a correção não é definida (saturação) a distância vale
SATURATED_DISTANCE.
"""

import math
from typing import Any, Dict, List, Optional, Tuple

from .matrix import POLY_SETS

SATURATED_DISTANCE = 5.0
_NUC = {'A': 0, 'C': 1, 'G': 2, 'T': 3, 'U': 3}
_MISSING = frozenset('-?.NX')
_IUPAC_AMBIG = frozenset('RYKMSWBDHV')
_PURINES, _PYRIMIDINES = {0, 2}, {1, 3}
_EQUAL_FREQS = {'A': 0.25, 'C': 0.25, 'G': 0.25, 'T': 0.25}


def get_base_frequencies(seqs: List[str]) -> Dict[str, float]:
    counts = dict.fromkeys('ACGT', 0)
    for seq in seqs:
        for c in seq.upper():
            if c in counts:
                counts[c] += 1
    total = sum(counts.values())
    if not total:
        return dict(_EQUAL_FREQS)
    return {k: v / total for k, v in counts.items()}


def looks_nucleotide(seqs: List[str]) -> bool:
    """Pelo menos 90% dos símbolos (sem gaps) são nucleotídeos ou ambíguos."""
    nuc = total = 0
    for s in seqs:
        for c in s.upper():
            if c in '-?.' or c in POLY_SETS:
                continue
            total += 1
            if c in 'ACGTUN' or c in _IUPAC_AMBIG:
                nuc += 1
    return total == 0 or nuc / total >= 0.9


def _nuc_pairs(seq1: str, seq2: str) -> List[Tuple[int, int]]:
    pairs = []
    for a, b in zip(seq1.upper(), seq2.upper()):
        ia, ib = _NUC.get(a), _NUC.get(b)
        if ia is not None and ib is not None:
            pairs.append((ia, ib))
    return pairs


def _substitutions(seq1: str, seq2: str) -> Tuple[int, int, int, int]:
    """Sítios válidos, transições A↔G, transições C↔T e transversões."""
    pairs = _nuc_pairs(seq1, seq2)
    ag = ct = tv = 0
    for a, b in pairs:
        if a == b:
            continue
        pair = {a, b}
        if pair == _PURINES:
            ag += 1
        elif pair == _PYRIMIDINES:
            ct += 1
        else:
            tv += 1
    return len(pairs), ag, ct, tv


def p_distance(seq1: str, seq2: str, nucleotide: bool = True) -> float:
    """Proporção de sítios diferentes. Em DNA ignora gaps, ausentes e ambíguos;
    em dados morfológicos, só gaps e ausentes."""
    n = diffs = 0
    for a, b in zip(seq1.upper().replace('U', 'T'), seq2.upper().replace('U', 'T')):
        if a in _MISSING or b in _MISSING or a in POLY_SETS or b in POLY_SETS:
            continue
        if nucleotide and (a in _IUPAC_AMBIG or b in _IUPAC_AMBIG):
            continue
        n += 1
        diffs += a != b
    return diffs / n if n else 0.0


def hamming_distance(seq1: str, seq2: str) -> float:
    """Nº de caracteres com estados diferentes, sem modelo evolutivo (dados
    morfológicos). Ignora gaps e ausentes; um polimorfismo só conta se não
    tiver estado em comum com o outro terminal."""
    n = 0
    for a, b in zip(seq1.upper(), seq2.upper()):
        if a in '-?.' or b in '-?.' or a == b:
            continue
        sa, sb = POLY_SETS.get(a), POLY_SETS.get(b)
        if (sa or sb) and (sa or {a}) & (sb or {b}):
            continue
        n += 1
    return float(n)


def jc69(seq1: str, seq2: str) -> float:
    """Jukes & Cantor (1969)."""
    n, ag, ct, tv = _substitutions(seq1, seq2)
    p = (ag + ct) / n + tv / n if n else 0.0
    if p == 0:
        return 0.0
    arg = 1.0 - 4.0 / 3.0 * p
    return SATURATED_DISTANCE if arg <= 0 else -0.75 * math.log(arg)


def k2p(seq1: str, seq2: str) -> float:
    """Kimura (1980), 2 parâmetros."""
    n, ag, ct, tv = _substitutions(seq1, seq2)
    if n == 0:
        return 0.0
    P, q = (ag + ct) / n, tv / n
    v1, v2 = 1.0 - 2.0 * P - q, 1.0 - 2.0 * q
    if v1 <= 0 or v2 <= 0:
        return SATURATED_DISTANCE
    return max(0.0, -0.5 * math.log(v1) - 0.25 * math.log(v2))


def _freqs(freqs: Optional[Dict[str, float]], seq1: str, seq2: str):
    f = freqs or get_base_frequencies([seq1, seq2])
    return f.get('A', 0.25), f.get('C', 0.25), f.get('G', 0.25), f.get('T', 0.25)


def f84(seq1: str, seq2: str, base_freqs: Optional[Dict[str, float]] = None) -> float:
    """Felsenstein (1984), como o dnadist do PHYLIP:
    d = -2A·ln(1 - P/(2A) - (A-B)·Q/(2AC)) + 2(A-B-C)·ln(1 - Q/(2C)),
    A = πCπT/πY + πAπG/πR,  B = πCπT + πAπG,  C = πRπY."""
    fA, fC, fG, fT = _freqs(base_freqs, seq1, seq2)
    fR, fY = fA + fG, fC + fT
    if fR <= 0 or fY <= 0:
        return k2p(seq1, seq2)
    n, ag, ct, tv = _substitutions(seq1, seq2)
    if n == 0:
        return 0.0
    P, Q = (ag + ct) / n, tv / n
    A = fC * fT / fY + fA * fG / fR
    B = fC * fT + fA * fG
    C = fR * fY
    v1 = 1.0 - P / (2.0 * A) - (A - B) * Q / (2.0 * A * C)
    v2 = 1.0 - Q / (2.0 * C)
    if v1 <= 0 or v2 <= 0:
        return SATURATED_DISTANCE
    return max(0.0, -2.0 * A * math.log(v1) + 2.0 * (A - B - C) * math.log(v2))


def tn93(seq1: str, seq2: str, base_freqs: Optional[Dict[str, float]] = None) -> float:
    """Tamura & Nei (1993) com frequências empíricas, como no MEGA."""
    fA, fC, fG, fT = _freqs(base_freqs, seq1, seq2)
    fR, fY = fA + fG, fC + fT
    if min(fA, fC, fG, fT) <= 0:
        return k2p(seq1, seq2)
    n, ag, ct, tv = _substitutions(seq1, seq2)
    if n == 0:
        return 0.0
    P1, P2, Q = ag / n, ct / n, tv / n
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
    """LogDet/paralinear (Lockhart et al. 1994):
    d = -1/4 · [ln det F - 1/2 · (ln Π fx + ln Π fy)]."""
    pairs = _nuc_pairs(seq1, seq2)
    n = len(pairs)
    if n == 0:
        return 0.0
    F = [[0.0] * 4 for _ in range(4)]
    for a, b in pairs:
        F[a][b] += 1.0 / n
    det = _det4(F)
    if det <= 0:
        return SATURATED_DISTANCE
    lx = ly = 0.0
    for i in range(4):
        fx, fy = sum(F[i]), sum(row[i] for row in F)
        if fx <= 0 or fy <= 0:
            return SATURATED_DISTANCE
        lx += math.log(fx)
        ly += math.log(fy)
    return max(0.0, -0.25 * (math.log(det) - 0.5 * (lx + ly)))


def compute_distance_matrix(seqs: Dict[str, str], model: str = 'JC69'
                            ) -> Tuple[List[str], List[List[float]], Dict[str, Any]]:
    taxa = list(seqs)
    values = [str(seqs[t] or '') for t in taxa]
    freqs = get_base_frequencies([v.upper().replace('U', 'T') for v in values])
    morphological = model in ('hamming', 'none')
    if morphological:
        dist = hamming_distance
    elif model == 'p-distance':
        nucleotide = looks_nucleotide(values)
        dist = lambda a, b: p_distance(a, b, nucleotide)
    elif model in ('F84', 'TN93'):
        model_fn = f84 if model == 'F84' else tn93
        dist = lambda a, b: model_fn(a, b, freqs)
    else:
        dist = {'K2P': k2p, 'LogDet': logdet}.get(model, jc69)

    n = len(taxa)
    matrix = [[0.0] * n for _ in range(n)]
    saturated = 0
    for i in range(n):
        for j in range(i + 1, n):
            d = dist(values[i], values[j])
            saturated += d == SATURATED_DISTANCE and not morphological
            matrix[i][j] = matrix[j][i] = round(d, 6)
    stats = analyze_matrix_stats(taxa, matrix)
    stats['saturated_pairs'] = saturated
    return taxa, matrix, stats


def analyze_matrix_stats(taxa: List[str], matrix: List[List[float]]) -> Dict[str, Any]:
    """Resumo da matriz e nº de violações da desigualdade triangular."""
    n = len(taxa)
    vals = [matrix[i][j] for i in range(n) for j in range(i + 1, n)]
    if not vals:
        return {}
    mean = sum(vals) / len(vals)
    std = math.sqrt(sum((x - mean) ** 2 for x in vals) / len(vals))
    symmetric = all(abs(matrix[i][j] - matrix[j][i]) <= 1e-5 for i in range(n) for j in range(n))
    tol = 1e-5
    violations = 0
    for i in range(n):
        for j in range(i + 1, n):
            for k in range(j + 1, n):
                dij, dik, djk = matrix[i][j], matrix[i][k], matrix[j][k]
                violations += (dij > dik + matrix[k][j] + tol) + (dik > dij + djk + tol) \
                    + (djk > matrix[j][i] + dik + tol)
    return {
        'n_taxa': n,
        'min_distance': round(min(vals), 6),
        'max_distance': round(max(vals), 6),
        'mean_distance': round(mean, 6),
        'std_distance': round(std, 6),
        'is_symmetric': symmetric,
        'triangle_violations': violations,
        'n_pairs': len(vals),
    }
