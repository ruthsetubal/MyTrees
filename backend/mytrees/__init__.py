"""MyTrees: motor de análise filogenética.

Distâncias (p, Hamming, JC69, K2P, F84, TN93, LogDet), UPGMA/WPGMA, NJ, BIONJ,
Fitch-Margoliash, Evolução Mínima, Máxima Parcimônia (Fitch/Hartigan, TBR +
ratchet, Bremer), Máxima Verossimilhança (GTR, Mk/Mkv, +G4, SH-aLRT), Inferência Bayesiana
(MCMC, como o MrBayes) e bootstrap.
"""

from .bayesian import bayesian_tree
from .bayesian import default_runs as default_bayes_runs
from .characters import map_characters
from .distance_trees import (bionj, build_distance_tree, fitch_margoliash, minimum_evolution,
                             neighbor_joining, upgma)
from .distances import analyze_matrix_stats, compute_distance_matrix, get_base_frequencies
from .facts import extract_tree_facts
from .likelihood import maximum_likelihood_tree
from .matrix import (MatrixParseError, cell_notation, parse_alignment_auto, parse_character_labels,
                     parse_phylip_matrix)
from .parsimony import (ParsimonyTrees, fitch_parsimony_score, maximum_parsimony_tree, mp_tree_newicks,
                        parsimony_bremer, parsimony_indices)
from .rooting import OutgroupError, check_outgroups, reroot
from .support import bootstrap_support
from .tree import TreeNode, attach_split_values, order_children, parse_newick, tree_stats

__all__ = [
    'MatrixParseError', 'OutgroupError', 'ParsimonyTrees', 'TreeNode',
    'analyze_matrix_stats', 'attach_split_values', 'bayesian_tree', 'bionj', 'default_bayes_runs', 'bootstrap_support', 'build_distance_tree',
    'cell_notation', 'check_outgroups', 'compute_distance_matrix', 'extract_tree_facts',
    'fitch_margoliash', 'fitch_parsimony_score', 'get_base_frequencies', 'map_characters',
    'maximum_likelihood_tree', 'maximum_parsimony_tree', 'minimum_evolution', 'mp_tree_newicks',
    'neighbor_joining', 'order_children', 'parse_alignment_auto', 'parse_character_labels',
    'parse_newick', 'parse_phylip_matrix', 'parsimony_bremer', 'parsimony_indices', 'reroot',
    'tree_stats', 'upgma',
]
