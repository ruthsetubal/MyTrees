"""Máxima Parcimônia: comprimento de Fitch/Hartigan, índices de homoplasia,
busca Wagner + SPR/TBR + ratchet, consenso e suporte de Bremer.

A busca não copia a árvore nem recalcula o comprimento do zero a cada
rearranjo:
  * caracteres em paralelo: cada conjunto de estados é uma tupla de inteiros
    ("planos"), um por estado, e o bit j diz se o estado é possível no
    caractere j; um AND/OR trata todos os caracteres de uma vez;
  * avaliação indireta (Goloboff 1996): com os conjuntos direcionais de cada
    ramo, o custo de reconectar uma subárvore S no ramo e é
    L(T') + L(S) + nº de caracteres com S ∩ X(e) = ∅, para SPR e TBR;
  * pesos (ratchet, bootstrap) entram como grupos (peso, máscara de bits).
Árvores não enraizadas são listas de adjacência: folhas 0..n-1, nós
internos n..2n-3. Bipartições seguem `tree.node_splits`.
"""

import random
import time
from collections import deque
from dataclasses import dataclass, field
from itertools import combinations
from typing import Any, Dict, FrozenSet, List, Optional, Set, Tuple

from .distance_trees import neighbor_joining
from .distances import compute_distance_matrix, looks_nucleotide
from .matrix import POLY_SETS
from .rooting import OutgroupError, reroot
from .tree import TreeNode, order_children, tree_from_splits

Adj = List[List[int]]
Split = FrozenSet[int]
WGroups = Tuple[Tuple[int, int], ...]

_MISSING_STATES = frozenset('-?NnXx')
_IUPAC_SETS = {'R': 'AG', 'Y': 'CT', 'S': 'CG', 'W': 'AT', 'K': 'GT', 'M': 'AC',
               'B': 'CGT', 'D': 'AGT', 'H': 'ACT', 'V': 'ACG'}


def fitch_state_set(ch: str, nucleotide: bool) -> Optional[frozenset]:
    """Estados admitidos por uma célula (None = dado ausente). Polimorfismos
    e, em DNA, códigos IUPAC são incerteza entre os estados do conjunto."""
    if ch in _MISSING_STATES:
        return None
    states = POLY_SETS.get(ch, ch)
    if not nucleotide:
        return frozenset(states)
    out = set()
    for c in states:
        c = 'T' if c == 'U' else c
        out |= set(_IUPAC_SETS.get(c, c))
    return frozenset(out)


def _padded_rows(seqs: Dict[str, str], taxa: List[str]) -> List[str]:
    L = max((len(seqs[t]) for t in taxa), default=0)
    return [seqs[t].upper().ljust(L, '-')[:L] for t in taxa]


def _min_hitting_set_size(sets: List[frozenset]) -> int:
    """Menor nº de estados que intersecta todos os conjuntos."""
    distinct = set(sets)
    if not distinct:
        return 0
    if all(len(s) == 1 for s in distinct):
        return len(distinct)
    minimal = [s for s in distinct if not any(o < s for o in distinct)]
    states = sorted(set().union(*minimal))
    if len(states) > 16:                       # limite de segurança, não ocorre com dados reais
        return len({min(s) for s in minimal})
    for k in range(1, len(states) + 1):
        for combo in combinations(states, k):
            if all(s.intersection(combo) for s in minimal):
                return k
    return len(states)


def character_step_bounds(seqs: Dict[str, str], taxa: Optional[List[str]] = None) -> Tuple[List[int], List[int]]:
    """Passos mínimos (m) e máximos (g) de cada caractere não ordenado:
    m = (menor conjunto de estados que atinge todos os terminais) − 1;
    g = menor nº de terminais que não admitem um estado (árvore-estrela).
    Dado ausente não entra em nenhum dos dois."""
    taxa = taxa or list(seqs)
    rows = _padded_rows(seqs, taxa)
    nucleotide = looks_nucleotide(rows)
    mins, maxs = [], []
    for j in range(len(rows[0]) if rows else 0):
        col = [s for s in (fitch_state_set(r[j], nucleotide) for r in rows) if s is not None]
        if len(col) < 2:
            mins.append(0)
            maxs.append(0)
            continue
        m = max(0, _min_hitting_set_size(col) - 1)
        g = min(sum(1 for s in col if st not in s) for st in set().union(*col))
        mins.append(m)
        maxs.append(max(g, m))
    return mins, maxs


class FitchData:
    """Matriz codificada bit a bit para o algoritmo de Fitch."""

    def __init__(self, seqs: Dict[str, str], taxa: List[str]):
        self.taxa = taxa
        rows = _padded_rows(seqs, taxa)
        L = len(rows[0]) if rows else 0
        nucleotide = looks_nucleotide(rows)
        cells = [[fitch_state_set(c, nucleotide) for c in row] for row in rows]
        index: List[Dict[str, int]] = [{} for _ in range(L)]
        for row in cells:
            for j, st in enumerate(row):
                if st is not None:
                    for ch in sorted(st):
                        index[j].setdefault(ch, len(index[j]))
        K = max([len(d) for d in index] + [1])
        self.n, self.nchar, self.K = len(taxa), L, K
        self.all = (1 << L) - 1
        self.unit: WGroups = ((1, self.all),)
        # dado ausente admite todos os estados observados na coluna (custo zero)
        full = [0] * K
        for j, d in enumerate(index):
            for s in (d.values() if d else (0,)):
                full[s] |= 1 << j
        self.leaves = []
        for row in cells:
            planes = [0] * K
            for j, st in enumerate(row):
                bit = 1 << j
                if st is None:
                    for k in range(K):
                        if full[k] & bit:
                            planes[k] |= bit
                else:
                    for ch in st:
                        planes[index[j][ch]] |= bit
            self.leaves.append(tuple(planes))
        self.missing = tuple(self.all for _ in range(K))

    def join(self, a, b):
        """Fitch para dois filhos: (conjunto do pai, máscara dos caracteres que mudam)."""
        inter = tuple(x & y for x, y in zip(a, b))
        ne = 0
        for z in inter:
            ne |= z
        empty = self.all & ~ne
        if empty:
            return tuple(z | (empty & (x | y)) for z, x, y in zip(inter, a, b)), empty
        return inter, 0

    def empty_of(self, a, b) -> int:
        ne = 0
        for x, y in zip(a, b):
            ne |= x & y
        return self.all & ~ne

    @staticmethod
    def cost(empty: int, wgroups: WGroups) -> int:
        if not empty:
            return 0
        if len(wgroups) == 1 and wgroups[0][0] == 1:
            return (empty & wgroups[0][1]).bit_count()
        return sum(w * (empty & m).bit_count() for w, m in wgroups)

    def join_many(self, sets, wgroups: Optional[WGroups] = None):
        """Hartigan (1973) para k filhos, exato em politomias: o custo de cada
        caractere é k − (maior nº de filhos que admitem um mesmo estado) e o
        conjunto do nó são os estados com essa frequência. (conjunto, custo)."""
        wgroups = wgroups or self.unit
        if len(sets) == 1:
            return sets[0], 0
        if len(sets) == 2:
            p, e = self.join(*sets)
            return p, self.cost(e, wgroups)
        k, ALL = len(sets), self.all
        levels = []                            # levels[s][t]: ≥ t filhos admitem s
        for s in range(self.K):
            lv = [ALL] + [0] * k
            for x in sets:
                for t in range(k, 0, -1):
                    lv[t] |= lv[t - 1] & x[s]
            levels.append(lv)
        at_least = [0] * (k + 2)
        for t in range(1, k + 1):
            for lv in levels:
                at_least[t] |= lv[t]
        res = [0] * self.K
        for t in range(1, k + 1):
            exact = at_least[t] & ~at_least[t + 1]
            if exact:
                for s, lv in enumerate(levels):
                    res[s] |= lv[t] & exact
        cost = sum(w * (k * (ALL & m).bit_count() - sum((at_least[t] & m).bit_count() for t in range(1, k + 1)))
                   for w, m in wgroups)
        return tuple(res), cost


# ─── Comprimento e índices de uma árvore enraizada ───────────────────────────

def _tree_length(tree: TreeNode, data: FitchData, wgroups: Optional[WGroups] = None) -> int:
    idx = {t: i for i, t in enumerate(data.taxa)}
    down: Dict[int, tuple] = {}
    total = 0
    for node in tree.postorder():
        if node.is_leaf():
            i = idx.get(node.name)
            down[id(node)] = data.leaves[i] if i is not None else data.missing
        else:
            down[id(node)], c = data.join_many([down[id(ch)] for ch in node.children], wgroups)
            total += c
    return int(total)


def fitch_parsimony_score(tree: TreeNode, seqs: Dict[str, str]) -> float:
    """Comprimento de parcimônia (Fitch; Hartigan nas politomias). Dado ausente
    e gap não custam passos."""
    if not seqs:
        return 0.0
    return float(_tree_length(tree, FitchData(seqs, list(seqs))))


def parsimony_indices(seqs: Dict[str, str], tree: TreeNode, length: Optional[float] = None) -> Dict[str, Any]:
    """CI = M/L (Kluge & Farris 1969), RI = (G − L)/(G − M) (Farris 1989),
    RC = CI·RI, HI = 1 − CI e CI sem caracteres não informativos.
    RI é None quando nenhum caractere é informativo."""
    if not seqs:
        return {}
    taxa = list(seqs)
    data = FitchData(seqs, taxa)
    mins, maxs = character_step_bounds(seqs, taxa)
    L = float(_tree_length(tree, data) if length is None else length)
    M, G = sum(mins), sum(maxs)
    informative = [j for j, (m, g) in enumerate(zip(mins, maxs)) if g > m]
    inf_mask = sum(1 << j for j in informative)
    M_inf = sum(mins[j] for j in informative)
    L_inf = _tree_length(tree, data, ((1, inf_mask),)) if inf_mask else 0
    ci = M / L if L > 0 else 1.0
    ri = (G - L) / (G - M) if G > M else None
    return {
        'tree_length': L,
        'min_steps': M,
        'max_steps': G,
        'n_characters': len(mins),
        'informative_characters': len(informative),
        'consistency_index': round(ci, 4),
        'homoplasy_index': round(1.0 - ci, 4),
        'retention_index': round(ri, 4) if ri is not None else None,
        'rescaled_consistency_index': round(ci * ri, 4) if ri is not None else None,
        'ci_excluding_uninformative': round(M_inf / L_inf, 4) if L_inf > 0 else None,
    }


# ─── Árvores não enraizadas ──────────────────────────────────────────────────

def _copy(adj: Adj) -> Adj:
    return [list(x) for x in adj]


def _dirsets(adj: Adj, data: FitchData, wgroups: WGroups, override=None):
    """d(u, v) = (conjunto, passos) do lado de v quando o ramo u–v é cortado.
    `override` troca a vizinhança de alguns nós, para avaliar a árvore com um
    nó suprimido sem copiá-la."""
    n, join, cost, leaves = data.n, data.join, data.cost, data.leaves
    memo = {}
    nb = (lambda w: override.get(w) or adj[w]) if override else adj.__getitem__

    def d(u, v):
        r = memo.get((u, v))
        if r is None:
            if v < n:
                r = (leaves[v], 0)
            else:
                x, y = [w for w in nb(v) if w != u]
                (a, ca), (b, cb) = d(v, x), d(v, y)
                p, e = join(a, b)
                r = (p, ca + cb + cost(e, wgroups))
            memo[(u, v)] = r
        return r

    return d, nb


def _edges(start: int, nb) -> List[Tuple[int, int]]:
    edges, stack, seen = [], [start], {start}
    while stack:
        p = stack.pop()
        for q in nb(p):
            if q not in seen:
                seen.add(q)
                edges.append((p, q))
                stack.append(q)
    return edges


def _length(adj: Adj, data: FitchData, wgroups: WGroups) -> int:
    d, _ = _dirsets(adj, data, wgroups)
    u = data.n
    v = adj[u][0]
    (a, ca), (b, cb) = d(u, v), d(v, u)
    return ca + cb + data.cost(data.empty_of(a, b), wgroups)


def _cuts(adj: Adj, n: int, tbr: bool) -> List[Tuple[int, int]]:
    """Ramos a cortar: (u interno, v = lado da subárvore). No TBR cada ramo
    interno basta uma vez."""
    return [(u, v) for u in range(n, 2 * n - 2) for v in adj[u] if not (tbr and n <= v < u)]


def _wagner(data: FitchData, rng: random.Random, wgroups: WGroups) -> Adj:
    """Adição passo a passo com ordem aleatória dos táxons."""
    n = data.n
    order = list(range(n))
    rng.shuffle(order)
    adj: Adj = [[] for _ in range(2 * n - 2)]
    a, b, c = order[:3]
    adj[n] = [a, b, c]
    adj[a], adj[b], adj[c] = [n], [n], [n]
    for w, leaf in enumerate(order[3:], start=n + 1):
        d, nb = _dirsets(adj, data, wgroups)
        lp = data.leaves[leaf]
        best, ties = None, []
        for p, q in _edges(n, nb):
            X, _ = data.join(d(p, q)[0], d(q, p)[0])
            c_ = data.cost(data.empty_of(lp, X), wgroups)
            if best is None or c_ < best:
                best, ties = c_, [(p, q)]
            elif c_ == best:
                ties.append((p, q))
        p, q = rng.choice(ties)
        adj[p][adj[p].index(q)] = w
        adj[q][adj[q].index(p)] = w
        adj[w] = [p, q, leaf]
        adj[leaf] = [w]
    return adj


def _reconnections(adj: Adj, data: FitchData, wgroups: WGroups, u: int, v: int, gd, tbr: bool):
    """Toda reconexão da subárvore S (lado de v) depois de cortar u–v, com o
    comprimento exato da árvore resultante: (comprimento, ramo de T', ramo de S')."""
    n = data.n
    c, d_ = [w for w in adj[u] if w != v]
    dT, nbT = _dirsets(adj, data, wgroups, {c: [d_ if z == u else z for z in adj[c]],
                                             d_: [c if z == u else z for z in adj[d_]]})
    t_edges = _edges(c, nbT)
    Xt = [data.join(dT(p, q)[0], dT(q, p)[0])[0] for p, q in t_edges]
    (a, ca), (b, cb) = dT(c, d_), dT(d_, c)
    base = ca + cb + data.cost(data.empty_of(a, b), wgroups)
    if v < n:
        s_opts, orig = [(data.leaves[v], None)], None
    else:
        x, y = [w for w in adj[v] if w != u]
        orig = (x, y)
        Sset, L_S = gd(u, v)
        base += L_S
        if tbr:
            dS, nbS = _dirsets(adj, data, wgroups, {x: [y if z == v else z for z in adj[x]],
                                                     y: [x if z == v else z for z in adj[y]]})
            s_opts = [(data.join(dS(p, q)[0], dS(q, p)[0])[0], (p, q)) for p, q in _edges(x, nbS)]
        else:
            s_opts = [(Sset, orig)]
    current = {(c, d_), (d_, c)}
    for Xs, es in s_opts:
        same_root = es is None or es == orig or (orig is not None and es == orig[::-1])
        for Xe, et in zip(Xt, t_edges):
            if same_root and et in current:
                continue                       # é a própria árvore atual
            yield base + data.cost(data.empty_of(Xs, Xe), wgroups), et, es


def _apply(adj: Adj, u: int, v: int, et, es) -> None:
    """Corta u–v, suprime u (e v, se S for reenraizada no ramo `es`) e
    reconecta S no ramo `et` de T'."""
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


def _climb(adj: Adj, data: FitchData, wgroups: WGroups, rng: random.Random, tbr: bool = True,
           max_rounds: int = 10_000) -> Tuple[Adj, int]:
    """Busca local SPR/TBR: aplica a primeira melhora encontrada e recomeça."""
    for _ in range(max_rounds):
        gd, _ = _dirsets(adj, data, wgroups)
        cur = _length(adj, data, wgroups)
        cuts = _cuts(adj, data.n, tbr)
        rng.shuffle(cuts)
        for u, v in cuts:
            best, moves = None, []
            for ln, et, es in _reconnections(adj, data, wgroups, u, v, gd, tbr):
                if best is None or ln < best:
                    best, moves = ln, [(et, es)]
                elif ln == best:
                    moves.append((et, es))
            if best is not None and best < cur:
                _apply(adj, u, v, *rng.choice(moves))
                break
        else:
            return adj, cur
    return adj, _length(adj, data, wgroups)


def _splits(adj: Adj, n: int, keep=None) -> List[Split]:
    """Bipartições não triviais; com `keep(u, v)`, só as dos ramos aceitos."""
    memo: Dict[Tuple[int, int], Split] = {}
    full = frozenset(range(n))

    def side(u, v):
        r = memo.get((u, v))
        if r is None:
            r = frozenset((v,)) if v < n else frozenset().union(*(side(v, w) for w in adj[v] if w != u))
            memo[(u, v)] = r
        return r

    out = []
    for u in range(n, 2 * n - 2):
        for v in adj[u]:
            if v >= n and u < v and (keep is None or keep(u, v)):
                s = side(u, v)
                s = full - s if 0 in s else s
                if 1 < len(s) < n - 1:
                    out.append(s)
    return out


def _supported_splits(adj: Adj, data: FitchData, wgroups: WGroups) -> List[Split]:
    """Bipartições cujo ramo não pode ter comprimento zero. Contrair u–v cria
    um nó de grau 4; por Hartigan, o custo por caractere passa a ser
    4 − (maior nº de vizinhos que admitem um mesmo estado). O ramo é
    sustentado se esse custo for maior que o da resolução binária."""
    ALL, cost = data.all, data.cost
    gd, _ = _dirsets(adj, data, wgroups)
    unit = len(wgroups) == 1 and wgroups[0][0] == 1

    def supported(u, v):
        a, b = [w for w in adj[u] if w != v]
        c, d_ = [w for w in adj[v] if w != u]
        Sa, Sb, Sc, Sd = gd(u, a)[0], gd(u, b)[0], gd(v, c)[0], gd(v, d_)[0]
        ab, e1 = data.join(Sa, Sb)
        cd, e2 = data.join(Sc, Sd)
        binary = cost(e1, wgroups) + cost(e2, wgroups) + cost(data.empty_of(ab, cd), wgroups)
        m2 = m3 = m4 = 0                       # ≥ 2, ≥ 3 e 4 vizinhos admitem o estado
        for A, B, C, D in zip(Sa, Sb, Sc, Sd):
            m2 |= (A & B) | (A & C) | (A & D) | (B & C) | (B & D) | (C & D)
            m3 |= (A & B & C) | (A & B & D) | (A & C & D) | (B & C & D)
            m4 |= A & B & C & D

        def poly(m):
            return 3 * (ALL & m).bit_count() - (m2 & m).bit_count() - (m3 & m).bit_count() - (m4 & m).bit_count()

        contracted = poly(wgroups[0][1]) if unit else sum(w * poly(m) for w, m in wgroups)
        return contracted > binary

    return _splits(adj, data.n, supported)


def _to_treenode(adj: Adj, data: FitchData, keep: Optional[Set[Split]] = None) -> TreeNode:
    """Raiz no ramo do táxon 0. Com `keep`, os ramos fora dele são colapsados."""
    n, taxa = data.n, data.taxa
    full = frozenset(range(n))

    def build(prev, v):
        if v < n:
            return [TreeNode(taxa[v])], frozenset((v,))
        kids, leaves = [], frozenset()
        for w in adj[v]:
            if w != prev:
                nodes, lv = build(v, w)
                kids.extend(nodes)
                leaves |= lv
        split = full - leaves if 0 in leaves else leaves
        if keep is not None and prev >= n and split not in keep:
            return kids, leaves                # ramo colapsado: os filhos sobem
        node = TreeNode()
        for k in kids:
            node.add_child(k)
        return [node], leaves

    root = TreeNode()
    root.add_child(TreeNode(taxa[0]))
    for k in build(0, adj[0][0])[0]:
        root.add_child(k)
    return root


def _assign_branch_lengths(tree: TreeNode, data: FitchData) -> int:
    """Comprimento de cada ramo = nº de mudanças numa reconstrução de Fitch
    (passagem descendente e atribuição de cima para baixo)."""
    idx = {t: i for i, t in enumerate(data.taxa)}
    ALL = data.all
    unknown = tuple([ALL] + [0] * (data.K - 1))
    down: Dict[int, tuple] = {}
    for node in tree.postorder():
        if node.is_leaf():
            i = idx.get(node.name)
            down[id(node)] = data.leaves[i] if i is not None else unknown
        else:
            down[id(node)] = data.join_many([down[id(c)] for c in node.children])[0]

    def first_state(planes):
        sel, taken = [], 0
        for x in planes:
            sel.append(x & ~taken)
            taken |= x
        return sel

    total = 0
    tree.branch_length = None
    stack = [(tree, first_state(down[id(tree)]))]
    while stack:
        node, sel = stack.pop()
        for ch in node.children:
            dc = down[id(ch)]
            inter = [a & b for a, b in zip(sel, dc)]
            kept = 0
            for z in inter:
                kept |= z
            changes = (ALL & ~kept).bit_count()
            ch.branch_length = float(changes)
            total += changes
            stack.append((ch, [z | (f & ~kept) for z, f in zip(inter, first_state(dc))]))
    return total


# ─── Busca ───────────────────────────────────────────────────────────────────

class _Pool:
    """Árvores mais curtas distintas (já colapsadas) encontradas na busca."""
    MAX_STARTS = 20                            # topologias binárias guardadas para o Bremer

    def __init__(self, data: FitchData, cap: int = 500):
        self.data, self.cap = data, cap
        self.length: Optional[int] = None
        self.trees: Set[FrozenSet[Split]] = set()
        self.adjs: List[Adj] = []
        self.capped = self.incomplete = False

    def add(self, adj: Adj, key: FrozenSet[Split]) -> bool:
        """Guarda a árvore; False quando o limite foi atingido."""
        if key in self.trees:
            return True
        if len(self.trees) >= self.cap:
            self.capped = True
            return False
        self.trees.add(key)
        if len(self.adjs) < self.MAX_STARTS:
            self.adjs.append(_copy(adj))
        return True

    def record(self, adj: Adj, length: int) -> None:
        if self.length is None or length < self.length:
            self.length, self.trees, self.adjs, self.capped = length, set(), [], False
        if length == self.length:
            if len(self.trees) >= self.cap:
                self.capped = True
                return
            self.add(adj, frozenset(_supported_splits(adj, self.data, self.data.unit)))


def _perturbed(data: FitchData, rng: random.Random, wgroups: WGroups, frac: float) -> WGroups:
    """Ratchet: dobra o peso de uma fração aleatória dos caracteres."""
    pert = 0
    for j in range(data.nchar):
        if rng.random() < frac:
            pert |= 1 << j
    pw = tuple((w * 2, m & pert) for w, m in wgroups) + tuple((w, m & ~pert) for w, m in wgroups)
    return tuple((w, m) for w, m in pw if m)


def _search(data: FitchData, rng: random.Random, wgroups: WGroups, n_reps: int = 1, n_starts: int = 10,
            iterations: int = 50, reweight_frac: float = 0.25, tbr: bool = True,
            patience: Optional[int] = None, min_hits: int = 1, max_extra_reps: int = 0,
            pool: Optional[_Pool] = None) -> Tuple[Adj, int, Dict[str, int]]:
    """Wagner + SPR/TBR + ratchet (Nixon 1999) em réplicas independentes.

    `patience`: ciclos de ratchet sem melhora até encerrar a réplica.
    `min_hits`: o comprimento só é aceito depois de alcançado por esse nº de
    réplicas; senão roda até `max_extra_reps` réplicas extras."""
    record = pool.record if pool is not None else (lambda adj, ln: None)

    def replicate():
        best_adj, best_len = None, None
        for _ in range(max(1, n_starts)):
            adj, ln = _climb(_wagner(data, rng, wgroups), data, wgroups, rng, tbr)
            record(adj, ln)
            if best_len is None or ln < best_len:
                best_adj, best_len = adj, ln
        current = _copy(best_adj)
        stale = 0
        for _ in range(max(0, iterations)):
            if patience is not None and stale >= patience:
                break
            t1, _ = _climb(_copy(current), data, _perturbed(data, rng, wgroups, reweight_frac), rng, tbr)
            t2, ln = _climb(t1, data, wgroups, rng, tbr)
            record(t2, ln)
            if ln < best_len:
                best_adj, best_len, current, stale = _copy(t2), ln, t2, 0
            else:
                stale += 1
                if ln == best_len:
                    current = t2               # caminha pelo platô
        return best_adj, best_len

    best_adj, best_len, hits, done = None, None, 0, 0
    while done < max(1, n_reps) + max(0, max_extra_reps):
        if done >= max(1, n_reps) and hits >= min_hits:
            break
        adj, ln = replicate()
        done += 1
        if best_len is None or ln < best_len:
            best_adj, best_len, hits = adj, ln, 1
        elif ln == best_len:
            hits += 1
    return best_adj, best_len, {'replicates': done, 'best_hits': hits}


def _walk_plateau(pool: _Pool, tbr: bool = True, time_limit: float = 15.0, max_visits: int = 3000) -> None:
    """Percorre por TBR (busca em largura) o platô das árvores mais curtas e
    guarda no pool cada árvore colapsada nova."""
    data, W, best = pool.data, pool.data.unit, pool.length
    deadline = time.time() + time_limit
    queue = deque(_copy(a) for a in pool.adjs)
    seen = {frozenset(_splits(a, data.n)) for a in queue}
    visits = 0
    while queue and visits < max_visits and time.time() < deadline:
        adj = queue.popleft()
        visits += 1
        gd, _ = _dirsets(adj, data, W)
        for u in range(data.n, 2 * data.n - 2):
            if time.time() >= deadline:
                break
            for v in list(adj[u]):
                if tbr and data.n <= v < u:
                    continue
                for ln, et, es in _reconnections(adj, data, W, u, v, gd, tbr):
                    if ln != best:
                        continue
                    cand = _copy(adj)
                    _apply(cand, u, v, et, es)
                    key = frozenset(_splits(cand, data.n))
                    if key in seen:
                        continue
                    seen.add(key)
                    queue.append(cand)
                    if not pool.add(cand, frozenset(_supported_splits(cand, data, W))):
                        return
    if queue:
        pool.incomplete = True


def mp_consensus_splits(trees, kind: str = 'strict', cutoff: int = 50) -> Set[Split]:
    """Bipartições do consenso estrito (em todas as árvores) ou de maioria
    (em mais de 50% e em pelo menos `cutoff`% delas)."""
    trees = list(trees)
    if not trees:
        return set()
    if kind != 'majority' or len(trees) == 1:
        return set(frozenset.intersection(*trees))
    cutoff = max(50, min(100, int(cutoff or 50)))
    freq = _split_counts(trees)
    return {s for s, c in freq.items() if 2 * c > len(trees) and 100 * c >= cutoff * len(trees)}


def _split_counts(trees) -> Dict[Split, int]:
    freq: Dict[Split, int] = {}
    for t in trees:
        for s in t:
            freq[s] = freq.get(s, 0) + 1
    return freq


@dataclass
class ParsimonyTrees:
    """Árvores mais parcimoniosas de uma busca, usadas para o Bremer, as
    frequências do consenso e a exportação."""
    data: FitchData
    taxa: List[str]
    trees: List[FrozenSet[Split]]
    adjs: List[Adj]
    length: int
    strict: Set[Split]
    consensus: Set[Split]
    freq: Dict[Split, int] = field(default_factory=dict)


SEARCH_PRESETS = {                             # réplicas, árvores de Wagner, ciclos de ratchet
    'normal': (1, 15, 40),
    'deep': (3, 25, 80),
    'exhaustive': (5, 35, 120),
    'ultra': (10, 50, 200),
}


def maximum_parsimony_tree(seqs: Dict[str, str], intensity: str = 'exhaustive', rearrange: str = 'tbr',
                           n_reps: Optional[int] = None, consensus: str = 'strict',
                           majority_cutoff: int = 50, seed: Optional[int] = None
                           ) -> Tuple[TreeNode, Optional[ParsimonyTrees]]:
    """Busca as árvores mais parcimoniosas e devolve o consenso estrito ou de
    maioria (`majority_cutoff`%), com comprimento, CI e RI nos metadados."""
    taxa = list(seqs)
    if len(taxa) < 4:
        nj_taxa, d, _ = compute_distance_matrix(seqs, 'p-distance')
        tree = neighbor_joining(nj_taxa, d)
        score = int(fitch_parsimony_score(tree, seqs))
        tree.metadata['method'] = 'Maximum Parsimony'
        result = None
    else:
        reps, starts, iters = SEARCH_PRESETS.get(intensity, SEARCH_PRESETS['exhaustive'])
        tree, result = _ratchet(seqs, iters, starts, n_reps or reps, rearrange == 'tbr', seed,
                                consensus, majority_cutoff)
        score = result.length
        tree.metadata['method'] = f'Maximum Parsimony ({rearrange.upper()} Ratchet {intensity.capitalize()})'
    tree.metadata['parsimony_score'] = float(score)
    tree.metadata.update(parsimony_indices(seqs, tree, score))
    return tree, result


def _ratchet(seqs: Dict[str, str], iterations: int, n_starts: int, n_reps: int, tbr: bool,
             seed: Optional[int], consensus: str, majority_cutoff: int) -> Tuple[TreeNode, ParsimonyTrees]:
    taxa = list(seqs)
    data = FitchData(seqs, taxa)
    rng = random.Random(seed)
    pool = _Pool(data)
    adj, length, info = _search(data, rng, data.unit, n_reps=n_reps, n_starts=max(1, n_starts // max(1, n_reps)),
                                iterations=iterations, tbr=tbr, patience=max(15, iterations // 4),
                                min_hits=2, max_extra_reps=max(3, 2 * n_reps), pool=pool)
    if pool.trees:
        _walk_plateau(pool, tbr=tbr)           # o ratchet sozinho pode deixar de visitar algumas
    trees = list(pool.trees or [frozenset(_supported_splits(adj, data, data.unit))])
    strict = mp_consensus_splits(trees, 'strict')
    majority = consensus == 'majority'
    if majority and len(trees) > 1:
        keep = mp_consensus_splits(trees, 'majority', majority_cutoff)
        tree = tree_from_splits(taxa, keep)
    else:
        keep = strict
        tree = _to_treenode(adj, data, keep)
    tree.metadata.update({'mp_replicates': info['replicates'], 'mp_best_hits': info['best_hits'],
                          'mp_n_trees': len(trees), 'mp_length': int(length),
                          'mp_consensus': 'majority' if majority else 'strict'})
    if majority:
        tree.metadata['mp_majority_cutoff'] = max(50, min(100, int(majority_cutoff or 50)))
    if pool.capped:
        tree.metadata['mp_pool_capped'] = True
    if pool.incomplete:
        tree.metadata['mp_plateau_incomplete'] = True
    _assign_branch_lengths(tree, data)
    freq = {s: round(100.0 * c / len(trees)) for s, c in _split_counts(trees).items()}
    return tree, ParsimonyTrees(data, taxa, trees, pool.adjs or [adj], int(length), strict, keep, freq)


def parsimony_bootstrap_counts(seqs: Dict[str, str], splits: List[Split], n_reps: int,
                               rng: random.Random, tbr: bool = True) -> Dict[Split, int]:
    """Em quantas réplicas cada bipartição é sustentada. Reamostrar colunas é
    dar a cada caractere o peso do nº de vezes em que foi sorteado; uma
    resolução arbitrária de politomia não conta como evidência."""
    data = FitchData(seqs, list(seqs))
    counts = dict.fromkeys(splits, 0)
    for _ in range(n_reps):
        mult = [0] * data.nchar
        for _ in range(data.nchar):
            mult[rng.randrange(data.nchar)] += 1
        groups: Dict[int, int] = {}
        for j, w in enumerate(mult):
            if w:
                groups[w] = groups.get(w, 0) | (1 << j)
        wg = tuple(groups.items())
        adj, _, _ = _search(data, rng, wg, n_reps=1, n_starts=2, iterations=5, tbr=tbr)
        for s in _supported_splits(adj, data, wg):
            if s in counts:
                counts[s] += 1
    return counts


# ─── Suporte de Bremer ───────────────────────────────────────────────────────
# Bremer de um clado = comprimento da árvore mais curta SEM o clado − comprimento
# das mais parcimoniosas (Bremer 1988, 1994). Obtido por busca de árvores
# subótimas, é um limite superior do valor exato:
#   1. rearranjos TBR de cada árvore mais parcimoniosa, do mais curto para o
#      mais longo, até cada clado ter uma árvore que não o contém;
#   2. para cada clado, busca TBR com restrição negativa a partir da melhor
#      encontrada, com alguns ciclos de ratchet.
# Ramo de comprimento zero não conta como clado.

def _lacks(adj: Adj, data: FitchData, clade: Split) -> bool:
    return clade not in set(_supported_splits(adj, data, data.unit))


def _constrained_climb(adj: Adj, data: FitchData, wgroups: WGroups, clade: Split, rng: random.Random,
                       tbr: bool, deadline: float, cur: Optional[int] = None) -> Tuple[Adj, int]:
    """Busca local TBR que só aceita árvores sem `clade`. Devolve a árvore e o
    comprimento com pesos unitários."""
    if cur is None:
        cur = _length(adj, data, wgroups)
    while time.time() < deadline:
        gd, _ = _dirsets(adj, data, wgroups)
        cuts = _cuts(adj, data.n, tbr)
        rng.shuffle(cuts)
        moved = False
        for u, v in cuts:
            if time.time() >= deadline:
                break
            moves = sorted((m for m in _reconnections(adj, data, wgroups, u, v, gd, tbr) if m[0] < cur),
                           key=lambda m: m[0])
            for ln, et, es in moves:
                cand = _copy(adj)
                _apply(cand, u, v, et, es)
                if _lacks(cand, data, clade):
                    adj, cur, moved = cand, ln, True
                    break
            if moved:
                break
        if not moved:
            break
    return adj, _length(adj, data, data.unit)


def parsimony_bremer(result: ParsimonyTrees, time_limit: float = 60.0, tbr: bool = True,
                     seed: Optional[int] = 0, ratchet_iters: int = 3) -> Dict[str, Any]:
    """Bremer dos clados do consenso estrito:
    {'values': {bipartição: valor ou None}, 'complete': bool, 'seconds': s}."""
    t0 = time.time()
    deadline = t0 + max(1.0, float(time_limit))
    targets = sorted(result.strict, key=len)
    if not targets:
        return {'values': {}, 'complete': True, 'seconds': 0.0}
    rng = random.Random(seed)
    data, best, W, n = result.data, result.length, result.data.unit, result.data.n
    upper: Dict[Split, Optional[int]] = dict.fromkeys(targets)
    start: Dict[Split, Adj] = {}

    def note(adj, ln):
        present = set(_supported_splits(adj, data, W))
        for c in targets:
            if c not in present and (upper[c] is None or ln < upper[c]):
                upper[c] = ln
                start[c] = _copy(adj)

    timed_out = False
    for adj0 in result.adjs[:10]:
        gd, _ = _dirsets(adj0, data, W)
        moves = sorted(((ln, u, v, et, es) for u, v in _cuts(adj0, n, tbr)
                        for ln, et, es in _reconnections(adj0, data, W, u, v, gd, tbr)), key=lambda m: m[0])
        for ln, u, v, et, es in moves:
            if all(upper[c] is not None and upper[c] <= ln for c in targets):
                break
            if time.time() >= deadline:
                timed_out = True
                break
            cand = _copy(adj0)
            _apply(cand, u, v, et, es)
            note(cand, ln)
        if timed_out:
            break

    for c in sorted(targets, key=lambda x: -(upper[x] or 0)):
        if time.time() >= deadline:
            timed_out = True
            break
        if c not in start or upper[c] is None or upper[c] <= best:
            continue
        adj, ln = _constrained_climb(start[c], data, W, c, rng, tbr, deadline, cur=upper[c])
        if ln < upper[c]:
            upper[c], start[c] = ln, adj
        note(adj, ln)
        for _ in range(max(0, ratchet_iters)):
            if time.time() >= deadline or upper[c] <= best:
                break
            pw = _perturbed(data, rng, W, 0.25)
            a1, _ = _constrained_climb(_copy(start[c]), data, pw, c, rng, tbr, deadline)
            a2, l2 = _constrained_climb(a1, data, W, c, rng, tbr, deadline)
            if l2 < upper[c] and _lacks(a2, data, c):
                upper[c], start[c] = l2, a2
            note(a2, l2)

    values = {c: (upper[c] - best if upper[c] is not None else None) for c in targets}
    return {'values': values, 'complete': not timed_out, 'seconds': round(time.time() - t0, 1)}


def mp_tree_newicks(result: ParsimonyTrees, outgroup: Optional[str] = None,
                    order: Optional[List[str]] = None, limit: int = 100) -> List[str]:
    """Newick de cada árvore mais parcimoniosa (colapsada), para exportação."""
    out = []
    for splits in result.trees[:limit]:
        t = tree_from_splits(result.taxa, splits)
        _assign_branch_lengths(t, result.data)
        if outgroup:
            try:
                t = reroot(t, outgroup)
            except OutgroupError:
                pass
        order_children(t, order or result.taxa)
        out.append(t.to_newick() + ';')
    return out
