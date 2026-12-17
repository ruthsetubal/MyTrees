"""Fatos topológicos da árvore, em JSON, para a interpretação por IA."""

import json
from typing import Any, Dict, List, Optional

from .rooting import normalize_taxon_name, parse_outgroup_list
from .tree import newick_safe, parse_newick

_NOTE = ("Os nomes dentro de cada lista estao em ordem alfabetica e NAO indicam ordem de ramificacao. "
         "Use 'estrutura_aninhada' e o campo 'grupo_irmao' de cada clado para entender a hierarquia. "
         "Uma politomia significa que os dados NAO resolvem a relacao entre aqueles ramos.")


def extract_tree_facts(newick: str, outgroup_name: Optional[str] = None,
                       taxa: Optional[List[str]] = None, unrooted: bool = False) -> str:
    """Clados, grupos-irmãos, politomias e enraizamento, para que a IA não
    invente relações. `taxa` devolve aos nomes os caracteres que o Newick do
    navegador troca por '_'. Com `unrooted`, só as bipartições, que não
    dependem da raiz."""
    if not newick or newick == 'Nenhuma árvore fornecida.':
        return '{}'
    try:
        tree = parse_newick(newick)
    except ValueError:
        return '{}'
    if taxa:
        original = {newick_safe(x): x for x in taxa}
        for leaf in tree.leaves():
            leaf.name = original.get(leaf.name, leaf.name)

    if unrooted:
        return _unrooted_facts(tree)

    def topology(node) -> str:
        if node.is_leaf():
            return node.name or '?'
        return '(' + ', '.join(topology(c) for c in node.children) + ')'

    all_leaves = tree.leaf_names()
    by_norm = {normalize_taxon_name(x): x for x in all_leaves}
    og: List[str] = []
    for name in parse_outgroup_list(outgroup_name or ''):
        hit = by_norm.get(normalize_taxon_name(name))
        if hit and hit not in og:
            og.append(hit)
    og_set, ingroup = set(og), set(all_leaves) - set(og)

    sides = [set(c.leaf_names()) for c in tree.children]
    if og_set and any(s == og_set or s == ingroup for s in sides):
        rooting = (f"Árvore ENRAIZADA pelo outgroup {', '.join(og)}. A raiz está entre o outgroup e o "
                   "restante; a ordem de ramificação a partir da raiz é interpretável.")
    elif og_set:
        rooting = (f"Outgroup informado ({', '.join(og)}), mas a raiz atual da árvore não o separa do restante "
                   "(a árvore pode ter sido reenraizada manualmente). Trate a raiz como a que está desenhada.")
    else:
        rooting = ("Nenhum outgroup informado: a raiz desenhada é arbitrária (ponto de enraizamento do método). "
                   "Não interprete qual linhagem é 'mais basal'.")

    sisters: List[List[str]] = []
    clades: List[Dict[str, Any]] = []
    polytomies: List[List[List[str]]] = []
    for node in tree.preorder():
        if node.is_leaf():
            continue
        members = node.leaf_names()
        if len(node.children) > 2:
            polytomies.append([sorted(c.leaf_names()) for c in node.children])
        if node.parent is None:
            continue
        if len(members) == 2:
            if sorted(members) not in sisters:
                sisters.append(sorted(members))
        elif len(members) > 2:
            sister = [x for s in node.parent.children if s is not node for x in s.leaf_names()]
            item = {'membros': sorted(members), 'grupo_irmao': sorted(sister)}
            if og_set and set(members) == ingroup:
                item['observacao'] = 'INGROUP (todos os táxons exceto o outgroup)'
            clades.append(item)
    clades.sort(key=lambda c: len(c['membros']), reverse=True)

    facts = {
        'enraizamento': rooting,
        'outgroup': og or None,
        'estrutura_aninhada': topology(tree),
        'grupos_irmaos_diretos': sisters,
        'clados': clades,
        'politomias': polytomies,
        'total_de_taxons': len(all_leaves),
        'nota': _NOTE,
    }
    return json.dumps({k: v for k, v in facts.items() if v != [] or k == 'outgroup'},
                      ensure_ascii=False, indent=2)


_UNROOTED_NOTE = ("Arvore SEM RAIZ. Cada biparticao lista o menor dos dois lados de um "
                  "ramo interno: esses taxons se separam de todos os outros. Nao existe ordem de ramificacao, "
                  "linhagem basal, ancestral nem grupo-irmao do restante; nao fale em clados monofileticos.")


def _unrooted_facts(tree) -> str:
    """Bipartições e politomias de uma árvore lida sem raiz."""
    all_leaves = tree.leaf_names()
    n = len(all_leaves)
    splits: List[List[str]] = []
    polytomies: List[List[List[str]]] = []
    for node in tree.preorder():
        if node.is_leaf():
            continue
        # grau sem raiz: filhos + o ramo do pai (a raiz de grau 2 não conta)
        degree = len(node.children) + (node.parent is not None)
        if degree > 3:
            groups = [sorted(c.leaf_names()) for c in node.children]
            if node.parent is not None:
                groups.append(sorted(set(all_leaves) - set(node.leaf_names())))
            polytomies.append(groups)
        if node.parent is None:
            continue
        side = set(node.leaf_names())
        if 2 <= len(side) <= n - 2:
            small = sorted(side if len(side) * 2 <= n else set(all_leaves) - side)
            if small not in splits:
                splits.append(small)
    splits.sort(key=len)
    facts = {
        'enraizamento': ("Árvore SEM RAIZ (sem outgroup ou desenhada sem raiz). Ela mostra só quais grupos "
                         "de táxons se separam dos demais."),
        'outgroup': None,
        'biparticoes': splits,
        'politomias': polytomies,
        'total_de_taxons': n,
        'nota': _UNROOTED_NOTE,
    }
    return json.dumps({k: v for k, v in facts.items() if v != [] or k == 'outgroup'},
                      ensure_ascii=False, indent=2)
