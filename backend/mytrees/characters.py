"""Mapeamento dos caracteres na árvore: passos, CI/RI e sinapomorfias."""

from typing import Any, Dict, List, Optional

from .distances import looks_nucleotide
from .matrix import CharLabels, state_index
from .parsimony import character_step_bounds, fitch_state_set
from .rooting import normalize_taxon_name, parse_outgroup_list
from .tree import TreeNode

_INF = 10 ** 9


def _outgroup_child(tree: TreeNode, outgroup: Optional[str]) -> Optional[int]:
    """id do filho da raiz formado só pelo outgroup, se houver."""
    wanted = {normalize_taxon_name(x) for x in parse_outgroup_list(outgroup or '')}
    if not wanted or len(tree.children) != 2:
        return None
    for child in tree.children:
        names = [leaf.name for leaf in child.leaves()]
        if names and all(normalize_taxon_name(x or '') in wanted for x in names):
            return id(child)
    return None


def _summary(j: int, column: List[Optional[frozenset]], labels: CharLabels, lo: int, hi: int) -> Dict[str, Any]:
    present = [s for s in column if s is not None]
    universe = sorted(set().union(*present)) if present else []
    counts: Dict[str, int] = {}
    for s in present:
        if len(s) == 1:
            (sym,) = s
            counts[sym] = counts.get(sym, 0) + 1
    names = labels[j].get('states') or [] if j < len(labels) else []
    state_labels = {}
    for sym in universe:
        k = state_index(sym)
        if 0 <= k < len(names) and names[k]:
            state_labels[sym] = names[k]
    return {
        'index': j,
        'name': (labels[j].get('name') if j < len(labels) else '') or '',
        'states': universe,
        'state_labels': state_labels,
        'counts': counts,
        'polymorphic': sum(1 for s in present if len(s) > 1),
        'missing': len(column) - len(present),
        'min_steps': lo, 'max_steps': hi,
        'informative': hi > lo,
        'steps': 0, 'ci': None, 'ri': None,
    }


def map_characters(seqs: Dict[str, str], tree: TreeNode, characters: Optional[CharLabels] = None,
                   max_state_cells: int = 250_000, max_work: int = 2_500_000,
                   outgroup: Optional[str] = None) -> Dict[str, Any]:
    """Otimiza cada caractere na árvore enraizada (Sankoff com custo unitário,
    exato em politomias; polimorfismos são incerteza e dado ausente não custa
    passos) e considera todas as reconstruções mais parcimoniosas (MPRs):
      * estados possíveis em cada nó → metadata['states'] (se couber);
      * mudanças em cada ramo → metadata['synapomorphies'] = [{c, f, t, u, h}]
        (caractere, estado de origem → destino, u = ocorre em todas as MPRs,
        h = caractere homoplástico).
    Com outgroup na raiz, o ramo do outgroup não recebe mudanças e os estados
    ficam polarizados por ele. Devolve o resumo de cada caractere."""
    taxa = list(seqs)
    L = max((len(seqs[t]) for t in taxa), default=0)
    rows = {t: seqs[t].upper().ljust(L, '-')[:L] for t in taxa}
    nucleotide = looks_nucleotide(list(rows.values()))
    labels = characters or []
    mins, maxs = character_step_bounds(seqs, taxa)

    order = list(tree.preorder())
    post = order[::-1]
    leaves = [nd for nd in order if nd.is_leaf()]
    fixed = _outgroup_child(tree, outgroup)

    cols = [{id(lf): fitch_state_set(rows[lf.name][j], nucleotide) if lf.name in rows else None
             for lf in leaves} for j in range(L)]
    infos = [_summary(j, list(cols[j].values()), labels, mins[j], maxs[j]) for j in range(L)]
    variable = {j for j in range(L) if len(infos[j]['states']) > 1}

    mapped = len(variable) * len(order) * 4 <= max_work
    store_states = mapped and L * len(order) <= max_state_cells
    syn: Dict[int, List[Dict[str, Any]]] = {id(nd): [] for nd in order}
    node_states: Dict[int, List[str]] = {id(nd): [] for nd in order}

    for j in range(L):
        info, col = infos[j], cols[j]
        universe = info['states']
        if j not in variable or not mapped:
            if store_states:
                fill = universe[0] if len(universe) == 1 else ''
                for nd in order:
                    s = col.get(id(nd))
                    node_states[id(nd)].append((''.join(sorted(s)) if s else '?') if nd.is_leaf() else fill)
            if j not in variable:
                info['ci'] = 1.0 if universe else None
            continue

        k = len(universe)
        sidx = {s: i for i, s in enumerate(universe)}
        down: Dict[int, List[int]] = {}
        via: Dict[int, List[int]] = {}         # custo visto pelo pai, por estado
        for nd in post:
            if nd.is_leaf():
                s = col.get(id(nd))
                ok = {sidx[x] for x in s} if s is not None else set(range(k))
                down[id(nd)] = [0 if i in ok else _INF for i in range(k)]
                continue
            acc = [0] * k
            for ch in nd.children:
                dc = down[id(ch)]
                if id(ch) == fixed:
                    f = list(dc)
                else:
                    m1 = min(dc) + 1
                    f = [x if x < m1 else m1 for x in dc]
                via[id(ch)] = f
                acc = [a + b for a, b in zip(acc, f)]
            down[id(nd)] = acc

        total = min(down[id(tree)])
        lo, hi = mins[j], maxs[j]
        homoplastic = total > lo
        info['steps'] = total
        info['ci'] = round(lo / total, 4) if total > 0 else 1.0
        info['ri'] = round((hi - total) / (hi - lo), 4) if hi > lo else None

        up: Dict[int, List[int]] = {id(tree): [0] * k}
        for nd in order:
            if nd.is_leaf():
                continue
            ap, dp = up[id(nd)], down[id(nd)]
            for ch in nd.children:
                out = [a + d - f for a, d, f in zip(ap, dp, via[id(ch)])]
                if id(ch) == fixed:
                    up[id(ch)] = out
                    continue
                mo = min(out) + 1
                up[id(ch)] = [x if x < mo else mo for x in out]
                dc = down[id(ch)]
                in_all = min(o + d for o, d in zip(out, dc)) != total
                frm, to = set(), set()
                for a in range(k):
                    if out[a] + 1 > total:
                        continue
                    for b in range(k):
                        if a != b and out[a] + 1 + dc[b] == total:
                            frm.add(universe[a])
                            to.add(universe[b])
                if frm:
                    syn[id(ch)].append({'c': j, 'f': ''.join(sorted(frm)), 't': ''.join(sorted(to)),
                                        'u': in_all, 'h': homoplastic})
        if store_states:
            for nd in order:
                a, d = up[id(nd)], down[id(nd)]
                node_states[id(nd)].append(''.join(universe[i] for i in range(k) if a[i] + d[i] == total))

    for nd in order:
        nd.metadata.pop('synapomorphies', None)
        nd.metadata.pop('states', None)
        if mapped and nd.parent is not None and syn[id(nd)]:
            nd.metadata['synapomorphies'] = syn[id(nd)]
        if store_states:
            nd.metadata['states'] = node_states[id(nd)]
    return {'characters': infos, 'mapped': mapped, 'states_stored': store_states}
