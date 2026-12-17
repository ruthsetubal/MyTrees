"""Árvore enraizada, leitura de Newick e utilidades sobre bipartições."""

import copy
import re
from typing import Any, Dict, Iterable, Iterator, List, Optional, Tuple

_UNSAFE_NAME = re.compile(r'[():;,]')


def newick_safe(name: str) -> str:
    """Nome sem os símbolos que quebram o Newick (o navegador faz o mesmo)."""
    return _UNSAFE_NAME.sub('_', name)


class TreeNode:
    __slots__ = ('name', 'branch_length', 'children', 'parent', 'metadata')

    def __init__(self, name: Optional[str] = None, branch_length: Optional[float] = None):
        self.name = name
        self.branch_length = branch_length
        self.children: List['TreeNode'] = []
        self.parent: Optional['TreeNode'] = None
        self.metadata: Dict[str, Any] = {}

    def is_leaf(self) -> bool:
        return not self.children

    def add_child(self, child: 'TreeNode') -> None:
        child.parent = self
        self.children.append(child)

    def remove_child(self, child: 'TreeNode') -> None:
        if child in self.children:
            self.children.remove(child)
            child.parent = None

    def preorder(self) -> Iterator['TreeNode']:
        stack = [self]
        while stack:
            node = stack.pop()
            yield node
            stack.extend(reversed(node.children))

    def postorder(self) -> List['TreeNode']:
        out, stack = [], [self]
        while stack:
            node = stack.pop()
            out.append(node)
            stack.extend(node.children)
        return out[::-1]

    def leaves(self) -> List['TreeNode']:
        return [n for n in self.preorder() if not n.children]

    def leaf_names(self) -> List[str]:
        return [n.name for n in self.leaves() if n.name]

    def to_newick(self) -> str:
        """Newick sem o ';' final. O suporte (bootstrap/SH-aLRT) vira o rótulo
        do nó interno, como lido por FigTree, iTOL e ape: (A,B)95:0.01"""
        length = f':{self.branch_length:.6f}' if self.branch_length is not None else ''
        if self.is_leaf():
            return newick_safe(self.name or '') + length
        sup = self.metadata.get('support')
        label = str(int(round(sup))) if isinstance(sup, (int, float)) else ''
        return '(' + ','.join(c.to_newick() for c in self.children) + ')' + label + length

    def clone(self) -> 'TreeNode':
        node = TreeNode(self.name, self.branch_length)
        node.metadata = copy.deepcopy(self.metadata)
        for c in self.children:
            node.add_child(c.clone())
        return node

    def to_dict(self) -> dict:
        """Estrutura para o navegador, com os metadados dos nós internos
        (suporte, sinapomorfias) que o Newick perderia. Ids em pré-ordem."""
        ids = {id(n): i for i, n in enumerate(self.preorder())}

        def build(node):
            return {
                'id': ids[id(node)],
                'name': node.name or '',
                'length': node.branch_length if node.branch_length is not None else 0.0,
                'metadata': node.metadata,
                'children': [build(c) for c in node.children],
            }

        return build(self)


# ─── Newick ──────────────────────────────────────────────────────────────────

_NEWICK_TOKEN = re.compile(r"\[[^\]]*\]|'(?:[^']|'')*'|[(),:;]|[^\s(),:;\[']+")


def parse_newick(text: str) -> TreeNode:
    """Lê Newick com nomes entre aspas, comentários [..], rótulos de nós
    internos e comprimentos de ramo."""
    tokens = [t for t in _NEWICK_TOKEN.findall(text) if not t.startswith('[')]
    if not tokens:
        raise ValueError('Newick vazio.')
    root = node = TreeNode()
    expect_length = False
    for tok in tokens:
        if tok == '(':
            child = TreeNode()
            node.add_child(child)
            node = child
        elif tok == ',':
            if node.parent is None:
                raise ValueError('Newick inválido: vírgula fora de parênteses.')
            sibling = TreeNode()
            node.parent.add_child(sibling)
            node = sibling
        elif tok == ')':
            if node.parent is None:
                raise ValueError('Newick inválido: parênteses desbalanceados.')
            node = node.parent
        elif tok == ':':
            expect_length = True
            continue
        elif tok == ';':
            break
        elif expect_length:
            try:
                node.branch_length = float(tok)
            except ValueError:
                raise ValueError(f'Comprimento de ramo inválido: {tok}') from None
        else:
            node.name = tok[1:-1].replace("''", "'") if tok.startswith("'") else tok
        expect_length = False
    if node is not root:
        raise ValueError('Newick inválido: parênteses desbalanceados.')
    return root


# ─── Ordem, estatísticas e bipartições ───────────────────────────────────────

def order_children(tree: TreeNode, taxa: List[str]) -> TreeNode:
    """Ordena os filhos de cada nó pelo primeiro táxon (na ordem da matriz)
    que contêm: a mesma topologia é sempre desenhada do mesmo jeito."""
    idx = {t: i for i, t in enumerate(taxa)}
    last = len(taxa)

    def rec(node):
        if node.is_leaf():
            return idx.get(node.name, last)
        keyed = sorted(((rec(c), c) for c in node.children), key=lambda kc: kc[0])
        node.children = [c for _, c in keyed]
        return keyed[0][0]

    rec(tree)
    return tree


def tree_stats(tree: TreeNode) -> Dict[str, Any]:
    nodes = list(tree.preorder())
    leaves = [n for n in nodes if n.is_leaf()]
    lengths = [n.branch_length for n in nodes if n.branch_length is not None]
    total = sum(lengths)

    def depth(node):
        return 0 if node.is_leaf() else 1 + max(depth(c) for c in node.children)

    return {
        'n_taxa': len(leaves),
        'n_leaves': len(leaves),
        'n_internal': len(nodes) - len(leaves),
        'total_branch_length': round(total, 6),
        'mean_branch_length': round(total / len(lengths), 6) if lengths else 0.0,
        'max_branch_length': round(max(lengths), 6) if lengths else 0.0,
        'min_branch_length': round(min(lengths), 6) if lengths else 0.0,
        'tree_depth': depth(tree),
        'taxa': [n.name for n in leaves if n.name],
    }


# Uma bipartição é guardada pelo lado que NÃO contém o táxon 0 (frozenset de
# índices), o que a torna independente de onde a raiz está.

def node_splits(tree: TreeNode, taxa: List[str]) -> Iterator[Tuple[TreeNode, frozenset]]:
    """(nó, bipartição) de cada nó interno abaixo da raiz, em pós-ordem."""
    idx = {t: i for i, t in enumerate(taxa)}
    full = frozenset(range(len(taxa)))
    below: Dict[int, frozenset] = {}
    for node in tree.postorder():
        if node.is_leaf():
            i = idx.get(node.name)
            below[id(node)] = frozenset() if i is None else frozenset((i,))
            continue
        s = frozenset().union(*(below[id(c)] for c in node.children))
        below[id(node)] = s
        if node.parent is not None:
            yield node, (full - s if 0 in s else s)


def tree_splits(tree: TreeNode, taxa: List[str]) -> List[frozenset]:
    """Bipartições não triviais da árvore."""
    n = len(taxa)
    return [s for _, s in node_splits(tree, taxa) if 1 < len(s) < n - 1]


def attach_split_values(tree: TreeNode, taxa: List[str], values: Dict[frozenset, Any], key: str,
                        default: Any = None) -> None:
    """Escreve values[bipartição] em metadata[key] de cada nó interno (vale em
    qualquer enraizamento). `default` vai para os clados ausentes de `values`."""
    n = len(taxa)
    for node in tree.preorder():
        if not node.is_leaf():
            node.metadata.pop(key, None)
    for node, s in node_splits(tree, taxa):
        if not 1 < len(s) < n - 1:
            continue
        if s in values:
            if values[s] is not None:
                node.metadata[key] = values[s]
        elif default is not None:
            node.metadata[key] = default


def tree_from_splits(taxa: List[str], splits: Iterable[frozenset]) -> TreeNode:
    """Árvore com exatamente estas bipartições (compatíveis entre si): raiz com
    o táxon 0 e o restante como filhos."""
    root = TreeNode()
    root.add_child(TreeNode(taxa[0]))
    placed: List[Tuple[frozenset, TreeNode]] = []
    for s in sorted(set(splits), key=len, reverse=True):
        parent = root
        for t, node in placed:                 # o último que contém s é o menor
            if s < t:
                parent = node
        node = TreeNode()
        parent.add_child(node)
        placed.append((s, node))
    smallest_first = placed[::-1]
    for i in range(1, len(taxa)):
        parent = next((node for t, node in smallest_first if i in t), root)
        parent.add_child(TreeNode(taxa[i]))
    return root
