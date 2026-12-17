"""Nomes de outgroup e enraizamento da árvore."""

import difflib
import re
import unicodedata
from typing import Dict, List, Optional

from .tree import TreeNode


class OutgroupError(ValueError):
    """Problema com os nomes de outgroup (mensagem pronta para o usuário)."""


def normalize_taxon_name(s: str) -> str:
    """Forma canônica para comparar nomes: ignora maiúsculas, aspas,
    parênteses, '_' e variações de espaço/Unicode (comuns ao copiar de PDF)."""
    s = unicodedata.normalize('NFKC', s or '').strip().strip('\'"‘’“”')
    s = re.sub(r'[()\[\]{}]', ' ', s).replace('_', ' ').lower()
    return ' '.join(s.split())


def parse_outgroup_list(text: str) -> List[str]:
    """Nomes separados por vírgula, ponto e vírgula ou quebra de linha; entre
    aspas, um nome pode conter vírgula."""
    out, buf, quote = [], [], None
    for c in text or '':
        if quote:
            if c == quote:
                quote = None
            else:
                buf.append(c)
        elif c in '"“”' or (c == "'" and not ''.join(buf).strip()):
            quote = '"' if c in '"“”' else "'"
        elif c in ',;\n':
            out.append(''.join(buf))
            buf = []
        else:
            buf.append(c)
    out.append(''.join(buf))
    return [n.strip() for n in out if n.strip()]


def _closest(name: str, keys: List[str]) -> Optional[str]:
    match = difflib.get_close_matches(normalize_taxon_name(name), keys, n=1, cutoff=0.6)
    return match[0] if match else None


def check_outgroups(taxa: List[str], text: str) -> Optional[Dict[str, list]]:
    """Confere os outgroups digitados contra os táxons da matriz:
    {'found': [...], 'missing': [{'name', 'suggestion'}], 'ambiguous': [...]}."""
    requested = parse_outgroup_list(text)
    if not requested:
        return None
    by_norm: Dict[str, List[str]] = {}
    for t in taxa:
        by_norm.setdefault(normalize_taxon_name(t), []).append(t)
    found, missing, ambiguous = [], [], []
    for name in requested:
        hits = by_norm.get(normalize_taxon_name(name))
        if hits and len(hits) == 1:
            found.append(hits[0])
        elif hits:
            ambiguous.append(name)
        else:
            key = _closest(name, list(by_norm))
            missing.append({'name': name, 'suggestion': by_norm[key][0] if key else None})
    return {'found': found, 'missing': missing, 'ambiguous': ambiguous}


def outgroup_leaves(tree: TreeNode, text: str) -> List[TreeNode]:
    """Folhas da árvore indicadas no campo de outgroup, na ordem digitada."""
    requested = parse_outgroup_list(text)
    if not requested:
        return []
    by_norm: Dict[str, List[TreeNode]] = {}
    for leaf in tree.leaves():
        if leaf.name:
            by_norm.setdefault(normalize_taxon_name(leaf.name), []).append(leaf)
    keys = list(dict.fromkeys(normalize_taxon_name(n) for n in requested))

    repeated = [k for k in keys if len(by_norm.get(k, [])) > 1]
    if repeated:
        names = '; '.join(' / '.join(l.name for l in by_norm[k]) for k in repeated)
        raise OutgroupError(f'Há táxons diferentes com o mesmo nome (sem contar maiúsculas, "_" ou parênteses): {names}. '
                            'Renomeie-os na matriz para poder usá-los como outgroup.')
    missing = [n for n in requested if normalize_taxon_name(n) not in by_norm]
    if missing:
        hints = []
        for name in missing:
            key = _closest(name, list(by_norm))
            hints.append(f'"{name}"' + (f' (você quis dizer "{by_norm[key][0].name}"?)' if key else ''))
        raise OutgroupError('Outgroup não encontrado na matriz: ' + ', '.join(hints) +
                            '. Use os nomes exatamente como aparecem nos dados, separados por vírgula.')
    return [by_norm[k][0] for k in keys]


def reroot(root: TreeNode, outgroup: str) -> TreeNode:
    """Enraíza pelo(s) outgroup(s) (nomes separados por vírgula).

    * Um táxon: a raiz fica no meio do ramo terminal dele.
    * Vários táxons que formam um lado de uma bipartição: a raiz fica no ramo
      que os separa do ingroup.
    * Vários táxons que não formam um grupo: raiz no primeiro deles, com aviso
      em metadata['outgroup_warning'].
    """
    out_leaves = outgroup_leaves(root, outgroup)
    if not out_leaves:
        return root
    out_ids = {id(l) for l in out_leaves}
    n_out = len(out_leaves)
    n_in = sum(1 for l in root.leaves() if l.name) - n_out
    warning = None

    target = out_leaves[0]
    if n_out > 1 and n_in > 0:
        # um clado que seja só outgroup ou só ingroup: a mesma bipartição
        counts = {}
        for node in root.postorder():
            if node.is_leaf():
                counts[id(node)] = (1, 0) if id(node) in out_ids else (0, 1)
            else:
                counts[id(node)] = tuple(map(sum, zip(*(counts[id(c)] for c in node.children))))
        clade = next((node for node in root.preorder() if node is not root
                      and counts[id(node)] in ((n_out, 0), (0, n_in))), None)
        if clade is not None:
            target = clade
        else:
            warning = ('Os táxons informados como outgroup não formam um grupo na árvore; '
                       f'a raiz foi colocada no primeiro deles ({out_leaves[0].name}).')

    if target.parent is None:
        if warning:
            root.metadata['outgroup_warning'] = warning
        return root

    path = [target]
    while path[-1].parent is not None:
        path.append(path[-1].parent)
    lengths = [n.branch_length for n in path]

    half = (lengths[0] or 0.0) / 2.0
    path[1].remove_child(target)
    for i in range(1, len(path) - 1):          # inverte o caminho até a raiz antiga
        child, parent = path[i], path[i + 1]
        parent.remove_child(child)
        child.add_child(parent)
        parent.branch_length = lengths[i]
    target.branch_length = path[1].branch_length = half
    new_root = TreeNode()
    new_root.add_child(target)
    new_root.add_child(path[1])

    old = path[-1]                             # a raiz antiga com um só filho some
    if len(old.children) == 1 and old.parent is not None:
        only, parent = old.children[0], old.parent
        parent.children[parent.children.index(old)] = only
        only.parent = parent
        only.branch_length = (only.branch_length or 0.0) + (old.branch_length or 0.0)
        old.children, old.parent = [], None

    if warning:
        new_root.metadata['outgroup_warning'] = warning
    return new_root
