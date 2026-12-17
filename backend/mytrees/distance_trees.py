"""Árvores a partir de matrizes de distância: UPGMA/WPGMA, NJ, BIONJ,
Fitch-Margoliash e Evolução Mínima balanceada."""

import math
import time
from typing import Dict, List, Tuple

from .tree import TreeNode

Matrix = List[List[float]]


def _merge(matrix: Matrix, u: int, v: int, new_row: List[float]) -> Matrix:
    """Remove as linhas/colunas u e v e acrescenta o novo nó no fim."""
    keep = [k for k in range(len(matrix)) if k != u and k != v]
    return [[matrix[i][j] for j in keep] + [new_row[a]] for a, i in enumerate(keep)] + [new_row + [0.0]]


def _closest_pair(m: int, score) -> Tuple[int, int]:
    best, u, v = float('inf'), -1, -1
    for i in range(m):
        for j in range(i + 1, m):
            s = score(i, j)
            if s < best:
                best, u, v = s, i, j
    return u, v


def _no_negative_pair(bl_u: float, bl_v: float, d_uv: float) -> Tuple[float, float]:
    """Ramo negativo vira zero e a diferença passa ao irmão, mantendo d(u,v)
    (Kuhner & Felsenstein 1994)."""
    if bl_u < 0:
        return 0.0, max(0.0, d_uv)
    if bl_v < 0:
        return max(0.0, d_uv), 0.0
    return bl_u, bl_v


def _join(a: TreeNode, b: TreeNode) -> TreeNode:
    parent = TreeNode()
    parent.add_child(a)
    parent.add_child(b)
    return parent


def upgma(taxa: List[str], d_matrix: Matrix, weighted: bool = False) -> TreeNode:
    """UPGMA ou, com `weighted`, WPGMA."""
    matrix = [row[:] for row in d_matrix]
    nodes = [TreeNode(name) for name in taxa]
    sizes = [1] * len(taxa)
    while len(nodes) > 1:
        m = len(nodes)
        u, v = _closest_pair(m, lambda i, j: matrix[i][j])
        if u < 0:
            break
        height = matrix[u][v] / 2.0
        for node in (nodes[u], nodes[v]):
            node.branch_length = max(0.0, height - node.metadata.get('height', 0.0))
        parent = _join(nodes[u], nodes[v])
        parent.metadata['height'] = height
        su, sv = sizes[u], sizes[v]
        others = [k for k in range(m) if k != u and k != v]
        if weighted:
            new_row = [(matrix[u][k] + matrix[v][k]) / 2.0 for k in others]
        else:
            new_row = [(su * matrix[u][k] + sv * matrix[v][k]) / (su + sv) for k in others]
        matrix = _merge(matrix, u, v, new_row)
        nodes = [nodes[k] for k in others] + [parent]
        sizes = [sizes[k] for k in others] + [su + sv]
    return nodes[0]


def neighbor_joining(taxa: List[str], d_matrix: Matrix) -> TreeNode:
    """Neighbor Joining (Saitou & Nei 1987)."""
    matrix = [row[:] for row in d_matrix]
    nodes = [TreeNode(name) for name in taxa]
    while len(nodes) > 2:
        m = len(nodes)
        r = [sum(row) for row in matrix]
        u, v = _closest_pair(m, lambda i, j: (m - 2) * matrix[i][j] - r[i] - r[j])
        if u < 0:
            break
        d_uv = matrix[u][v]
        bl_u = 0.5 * d_uv + (r[u] - r[v]) / (2.0 * (m - 2))
        nodes[u].branch_length, nodes[v].branch_length = _no_negative_pair(bl_u, d_uv - bl_u, d_uv)
        parent = _join(nodes[u], nodes[v])
        others = [k for k in range(m) if k != u and k != v]
        matrix = _merge(matrix, u, v, [0.5 * (matrix[u][k] + matrix[v][k] - d_uv) for k in others])
        nodes = [nodes[k] for k in others] + [parent]
    if len(nodes) == 2:
        half = max(0.0, matrix[0][1] / 2.0)
        nodes[0].branch_length = nodes[1].branch_length = half
        return _join(*nodes)
    return nodes[0]


def bionj(taxa: List[str], d_matrix: Matrix) -> TreeNode:
    """BIONJ (Gascuel 1997): NJ que estima a variância das distâncias. É a
    árvore inicial do PhyML, do IQ-TREE e do FastME."""
    if len(taxa) < 3:
        return neighbor_joining(taxa, d_matrix)
    D = [row[:] for row in d_matrix]
    V = [row[:] for row in d_matrix]
    nodes = [TreeNode(name) for name in taxa]
    while len(nodes) > 2:
        m = len(nodes)
        r = [sum(row) for row in D]
        u, v = _closest_pair(m, lambda i, j: (m - 2) * D[i][j] - r[i] - r[j])
        u, v = (u, v) if u >= 0 else (0, 1)
        d_uv = D[u][v]
        bl_u = 0.5 * d_uv + (r[u] - r[v]) / (2.0 * (m - 2))
        bl_v = d_uv - bl_u
        others = [k for k in range(m) if k != u and k != v]
        lam = 0.5                              # λ que minimiza a variância da nova distância
        if V[u][v] > 0:
            s = sum(V[v][k] - V[u][k] for k in others)
            lam = min(1.0, max(0.0, 0.5 + s / (2.0 * (m - 2) * V[u][v])))
        new_d = [lam * (D[u][k] - bl_u) + (1 - lam) * (D[v][k] - bl_v) for k in others]
        new_v = [lam * V[u][k] + (1 - lam) * V[v][k] - lam * (1 - lam) * V[u][v] for k in others]
        nodes[u].branch_length, nodes[v].branch_length = _no_negative_pair(bl_u, bl_v, d_uv)
        parent = _join(nodes[u], nodes[v])
        D, V = _merge(D, u, v, new_d), _merge(V, u, v, new_v)
        nodes = [nodes[k] for k in others] + [parent]
    half = max(0.0, D[0][1]) / 2.0
    nodes[0].branch_length = nodes[1].branch_length = half
    root = _join(*nodes)
    root.metadata['method'] = 'BIONJ'
    return root


# ─── Árvores não enraizadas (FM e ME) ────────────────────────────────────────
# adj[nó] = vizinhos; as folhas são 0..n-1 (na ordem de `taxa`) e os nós
# internos têm id ≥ n. Comprimentos ficam num dicionário com chave (menor, maior).

Edge = Tuple[int, int]


def _ekey(a: int, b: int) -> Edge:
    return (a, b) if a < b else (b, a)


def to_unrooted(tree: TreeNode, taxa: List[str]):
    """TreeNode → (adj, comprimentos), binária e sem raiz."""
    idx = {t: i for i, t in enumerate(taxa)}
    adj: Dict[int, List[int]] = {}
    length: Dict[Edge, float] = {}
    next_id = len(taxa)

    def node_id(node):
        nonlocal next_id
        if node.is_leaf():
            return idx[node.name]
        next_id += 1
        return next_id - 1

    def walk(node, me):
        for child in node.children:
            c = node_id(child)
            adj.setdefault(me, []).append(c)
            adj.setdefault(c, []).append(me)
            length[_ekey(me, c)] = max(0.0, child.branch_length or 0.0)
            walk(child, c)

    root = node_id(tree)
    adj.setdefault(root, [])
    walk(tree, root)
    if len(adj[root]) == 2:                    # raiz de grau 2 some
        a, b = adj.pop(root)
        adj[a][adj[a].index(root)] = b
        adj[b][adj[b].index(root)] = a
        length[_ekey(a, b)] = length.pop(_ekey(root, a)) + length.pop(_ekey(root, b))
    for v in list(adj):                        # politomias → ramos internos de comprimento zero
        while v >= len(taxa) and len(adj[v]) > 3:
            x, y = adj[v][-2:]
            w = next_id
            next_id += 1
            adj[v] = adj[v][:-2] + [w]
            adj[w] = [v, x, y]
            for z in (x, y):
                adj[z][adj[z].index(v)] = w
                length[_ekey(w, z)] = length.pop(_ekey(v, z))
            length[_ekey(v, w)] = 0.0
    return adj, length


def from_unrooted(adj, length, taxa: List[str]) -> TreeNode:
    """Raiz no meio do ramo do 1º táxon (o outgroup é aplicado depois)."""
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
    sub = build(0, u)
    sub.branch_length = half
    return _join(TreeNode(taxa[0], half), sub)


def _nni_swap(adj, u, v, which: int):
    """NNI no ramo interno u–v: troca o 2º vizinho de u pelo 1º ou 2º de v."""
    b = [x for x in adj[u] if x != v][1]
    c = [x for x in adj[v] if x != u][which]
    adj[u][adj[u].index(b)] = c
    adj[v][adj[v].index(c)] = b
    adj[b][adj[b].index(u)] = v
    adj[c][adj[c].index(v)] = u
    return b, c


def _nni_undo(adj, u, v, b, c):
    adj[u][adj[u].index(c)] = b
    adj[v][adj[v].index(b)] = c
    adj[b][adj[b].index(v)] = u
    adj[c][adj[c].index(u)] = v


def _nni_hill_climb(adj, n, score, max_sweeps: int, deadline: float) -> Tuple[float, int]:
    """Aceita a primeira troca NNI que melhora o critério, até não haver melhora."""
    best = score(adj)
    sweeps = 0
    improved = True
    while improved and sweeps < max_sweeps and time.monotonic() < deadline:
        improved = False
        sweeps += 1
        edges = [(u, v) for u in adj for v in adj[u] if n <= u < v]
        for u, v in edges:
            if v not in adj[u]:
                continue
            for which in (0, 1):
                b, c = _nni_swap(adj, u, v, which)
                s = score(adj)
                if s < best - 1e-10 * max(1.0, abs(best)):
                    best, improved = s, True
                    break
                _nni_undo(adj, u, v, b, c)
            if time.monotonic() >= deadline:
                break
    return best, sweeps


def _leaf_paths(adj, n) -> Dict[Edge, List[Edge]]:
    """Ramos do caminho entre cada par de folhas i < j."""
    paths = {}
    for i in range(n):
        stack = [(i, -1, [])]
        while stack:
            v, prev, path = stack.pop()
            if i < v < n:
                paths[(i, v)] = path
            for w in adj[v]:
                if w != prev and (w >= n or w > i):
                    stack.append((w, v, path + [_ekey(v, w)]))
    return paths


def _solve_spd(A: Matrix, b: List[float]) -> List[float]:
    """A·x = b para A simétrica positiva definida (Cholesky)."""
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
        for k in range(i):
            s -= L[i][k] * y[k]
        y[i] = s / L[i][i]
    x = [0.0] * m
    for i in range(m - 1, -1, -1):
        s = y[i]
        for k in range(i + 1, m):
            s -= L[k][i] * x[k]
        x[i] = s / L[i][i]
    return x


def _fm_fit(adj, n, D, power: float = 2.0):
    """Mínimos quadrados ponderados de Fitch & Margoliash (1967): minimiza
    Σ (d_ij − p_ij)² / d_ij^P sem ramos negativos (os que ficariam negativos
    são fixados em zero e o sistema é resolvido de novo).
    Devolve (soma de quadrados, comprimentos, soma relativa, nº de pares)."""
    edges = sorted({_ekey(u, v) for u in adj for v in adj[u]})
    eidx = {e: k for k, e in enumerate(edges)}
    E = len(edges)
    rows = []
    for (i, j), path in _leaf_paths(adj, n).items():
        d = D[i][j]
        rows.append(([eidx[e] for e in path], d, 1.0 / (max(d, 1e-4) ** power) if power else 1.0))
    zero = set()
    x = [0.0] * E
    for _ in range(E):
        free = [k for k in range(E) if k not in zero]
        pos = {k: a for a, k in enumerate(free)}
        A = [[0.0] * len(free) for _ in free]
        rhs = [0.0] * len(free)
        for ks, d, w in rows:
            fk = [pos[k] for k in ks if k in pos]
            for a in fk:
                rhs[a] += w * d
                Aa = A[a]
                for c in fk:
                    Aa[c] += w
        sol = _solve_spd(A, rhs) if free else []
        x = [0.0] * E
        for a, k in enumerate(free):
            x[k] = max(0.0, sol[a])
        negative = [free[a] for a, val in enumerate(sol) if val < -1e-12]
        if not negative:
            break
        zero.update(negative)
    ss = ss_rel = 0.0
    for ks, d, w in rows:
        p = sum(x[k] for k in ks)
        ss += w * (d - p) ** 2
        if d > 0:
            ss_rel += ((d - p) / d) ** 2
    return ss, {e: x[k] for e, k in eidx.items()}, ss_rel, len(rows)


def fitch_margoliash(taxa: List[str], d_matrix: Matrix,
                     max_sweeps: int = 50, time_limit: float = 90.0) -> TreeNode:
    """Fitch-Margoliash (P = 2), como o fitch do PHYLIP: parte do BIONJ e
    melhora a topologia por NNI. Acima de 60 táxons só ajusta os comprimentos."""
    n = len(taxa)
    if n < 3:
        tree = neighbor_joining(taxa, d_matrix)
        tree.metadata['method'] = 'Fitch-Margoliash'
        return tree
    adj, _ = to_unrooted(bionj(taxa, d_matrix), taxa)
    sweeps = 0
    if 3 < n <= 60 and max_sweeps > 0:
        _, sweeps = _nni_hill_climb(adj, n, lambda a: _fm_fit(a, n, d_matrix)[0], max_sweeps,
                                    time.monotonic() + time_limit)
    ss, lengths, ss_rel, npairs = _fm_fit(adj, n, d_matrix)
    tree = from_unrooted(adj, lengths, taxa)
    dof = npairs - (2 * n - 3)
    tree.metadata.update({'method': 'Fitch-Margoliash', 'fm_sum_of_squares': round(ss, 8)})
    if dof > 0:                                # "Average Percent Standard Deviation" do PHYLIP
        tree.metadata['fm_apsd'] = round(100.0 * math.sqrt(ss_rel / dof), 4)
    tree.metadata['fm_nni_sweeps'] = sweeps
    if n > 60:
        tree.metadata['fm_note'] = ('Mais de 60 táxons: topologia do BIONJ, só os comprimentos '
                                    'foram ajustados por mínimos quadrados.')
    return tree


def _bme_length(adj, n, D) -> float:
    """Comprimento de evolução mínima balanceada (Pauplin 2000; Desper &
    Gascuel 2002): Σ 2^(1−τij)·dij, τij = nº de ramos entre as folhas i e j."""
    total = 0.0
    for i in range(n):
        depth = {i: 0}
        frontier = [i]
        while frontier:
            nxt = []
            for v in frontier:
                for w in adj[v]:
                    if w not in depth:
                        depth[w] = depth[v] + 1
                        nxt.append(w)
            frontier = nxt
        Di = D[i]
        for j in range(i + 1, n):
            total += Di[j] * 2.0 ** (1 - depth[j])
    return total


def _bme_branch_lengths(adj, n, D) -> Dict[Edge, float]:
    """Comprimentos balanceados (Desper & Gascuel 2002) pelas médias Δ entre
    subárvores."""
    memo: Dict[Edge, Dict[int, float]] = {}

    def weights(x, y):
        """Peso de cada folha da subárvore em y, olhando para longe de x."""
        if (x, y) not in memo:
            if y < n:
                memo[(x, y)] = {y: 1.0}
            else:
                kids = [w for w in adj[y] if w != x]
                f = 1.0 / len(kids)
                acc: Dict[int, float] = {}
                for k in kids:
                    for leaf, wt in weights(y, k).items():
                        acc[leaf] = acc.get(leaf, 0.0) + f * wt
                memo[(x, y)] = acc
        return memo[(x, y)]

    def delta(X, Y):
        wy = weights(*Y)
        return sum(pa * pb * D[a][b] for a, pa in weights(*X).items() for b, pb in wy.items())

    out = {}
    for u in adj:
        for v in adj[u]:
            if u > v:
                continue
            if u < n or v < n:
                leaf, inner = (u, v) if u < n else (v, u)
                if inner < n:                  # só 2 táxons
                    out[_ekey(u, v)] = D[u][v]
                    continue
                B, C = [(inner, w) for w in adj[inner] if w != leaf][:2]
                F = (inner, leaf)
                ln = 0.5 * (delta(F, B) + delta(F, C) - delta(B, C))
            else:
                A, B = [(u, w) for w in adj[u] if w != v][:2]
                C, E = [(v, w) for w in adj[v] if w != u][:2]
                ln = (0.25 * (delta(A, C) + delta(B, E) + delta(A, E) + delta(B, C))
                      - 0.5 * (delta(A, B) + delta(C, E)))
            out[_ekey(u, v)] = max(0.0, ln)
    return out


def minimum_evolution(taxa: List[str], d_matrix: Matrix,
                      max_sweeps: int = 50, time_limit: float = 90.0) -> TreeNode:
    """Evolução Mínima balanceada, como o FastME: parte do BIONJ e busca por NNI
    a topologia de menor comprimento balanceado."""
    n = len(taxa)
    if n < 4:
        tree = neighbor_joining(taxa, d_matrix)
        tree.metadata['method'] = 'Minimum Evolution'
        return tree
    adj, _ = to_unrooted(bionj(taxa, d_matrix), taxa)
    best, sweeps = _nni_hill_climb(adj, n, lambda a: _bme_length(a, n, d_matrix), max_sweeps,
                                   time.monotonic() + time_limit)
    tree = from_unrooted(adj, _bme_branch_lengths(adj, n, d_matrix), taxa)
    tree.metadata.update({'method': 'Minimum Evolution', 'me_tree_length': round(best, 8),
                          'me_nni_sweeps': sweeps})
    return tree


def build_distance_tree(taxa: List[str], d_matrix: Matrix, method: str = 'NJ',
                        replicate: bool = False) -> TreeNode:
    """Árvore pelo nome do método. Nas réplicas de bootstrap, FM e ME fazem uma
    busca NNI mais curta (o critério é o mesmo)."""
    m = (method or 'NJ').upper()
    if m in ('UPGMA', 'WPGMA'):
        return upgma(taxa, d_matrix, weighted=m == 'WPGMA')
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
