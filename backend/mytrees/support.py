"""Suporte de bootstrap (Felsenstein 1985)."""

import random
from typing import Any, Dict, Optional

from .distance_trees import build_distance_tree
from .distances import compute_distance_matrix
from .parsimony import maximum_parsimony_tree, parsimony_bootstrap_counts
from .rooting import reroot
from .tree import TreeNode, attach_split_values, tree_splits

_KEEP_AFTER_REROOT = ('mp_replicates', 'mp_best_hits', 'mp_n_trees', 'mp_length', 'parsimony_score',
                      'mp_consensus', 'mp_majority_cutoff', 'mp_pool_capped')


def bootstrap_support(seqs: Dict[str, str], n_reps: int, method: str = 'NJ', model: str = 'JC69',
                      outgroup: Optional[str] = None, parsimony_options: Optional[Dict[str, Any]] = None,
                      seed: Optional[int] = None, base_tree: Optional[TreeNode] = None) -> TreeNode:
    """Árvore com o suporte (%) de cada clado em metadata['support'].

    Cada réplica reamostra as colunas com reposição e usa o mesmo método da
    árvore principal. A contagem é feita por bipartições, independente da
    raiz, e o suporte é escrito depois do enraizamento pelo outgroup."""
    rng = random.Random(seed)
    taxa = list(seqs)
    seq_len = max((len(s) for s in seqs.values()), default=0)
    method = (method or 'NJ').upper()
    popts = dict(parsimony_options or {})

    tree = base_tree
    if tree is None and method == 'MP':
        tree, _ = maximum_parsimony_tree(seqs, **popts)
    elif tree is None:
        tree = build_distance_tree(*compute_distance_matrix(seqs, model)[:2], method)
    if outgroup:
        meta = tree.metadata
        tree = reroot(tree, outgroup)
        for k in _KEEP_AFTER_REROOT:
            if k in meta:
                tree.metadata.setdefault(k, meta[k])
    if seq_len == 0 or n_reps <= 0:
        return tree

    splits = tree_splits(tree, taxa)
    if method == 'MP':
        counts = parsimony_bootstrap_counts(seqs, splits, n_reps, rng, popts.get('rearrange', 'tbr') == 'tbr')
    else:
        counts = dict.fromkeys(splits, 0)
        for _ in range(n_reps):
            cols = [rng.randrange(seq_len) for _ in range(seq_len)]
            sample = {t: ''.join(seqs[t][c] for c in cols) for t in taxa}
            replicate = build_distance_tree(*compute_distance_matrix(sample, model)[:2], method, replicate=True)
            for s in tree_splits(replicate, taxa):
                if s in counts:
                    counts[s] += 1

    attach_split_values(tree, taxa, {s: round(c / n_reps * 100) for s, c in counts.items()}, 'support')
    tree.metadata['bootstrap_reps'] = n_reps
    return tree
