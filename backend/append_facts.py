import os

code = """

# ─── LLM Topological Facts Extractor ─────────────────────────────────────────

def extract_tree_facts(newick_str: str) -> str:
    \"\"\"
    Parses a newick string and returns a flat string of pure topological facts 
    to prevent LLM hallucination on raw parenthesis.
    \"\"\"
    if not newick_str or newick_str == 'Nenhuma árvore fornecida.':
        return ""
    try:
        tree = parse_newick(newick_str)
    except Exception:
        return ""
        
    facts = []
    
    def get_leaves(node) -> list:
        if node.is_leaf():
            return [node.name] if node.name else []
        leaves = []
        for c in node.children:
            leaves.extend(get_leaves(c))
        return leaves

    def walk(node, depth: int):
        if node.is_leaf():
            return
            
        leaves = get_leaves(node)
        if len(leaves) == 2:
            facts.append(f"- As espécies '{leaves[0]}' e '{leaves[1]}' formam um grupo-irmão direto.")
        elif 2 < len(leaves) <= 10:
            facts.append(f"- Existe um clado ancestral monofilético bem definido que engloba as seguintes {len(leaves)} espécies: {', '.join(leaves)}.")
        elif len(leaves) > 10:
            facts.append(f"- Existe um macrogrupo ancestral profundo que se divide e engloba um total de {len(leaves)} espécies (ramificação basal).")
            
        for c in node.children:
            walk(c, depth + 1)

    walk(tree, 0)
    
    unique_facts = []
    for f in facts:
        if f not in unique_facts:
            unique_facts.append(f)
            
    unique_facts.sort(key=len)
    
    if unique_facts:
        return "### FATOS TOPOLÓGICOS REAIS EXTRAÍDOS DO SISTEMA:\\n" + "\\n".join(unique_facts)
    return ""
"""

with open('backend/mytrees.py', 'a', encoding='utf-8') as f:
    f.write(code)
