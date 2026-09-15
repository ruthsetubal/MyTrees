import re

ai_text = """
Some analysis.
**KEYWORDS:** Phylogeny, Evolution, Outgroup
"""
match = re.search(r'KEYWORDS:\s*(.*)', ai_text, re.IGNORECASE)
if match:
    kw_str = match.group(1)
    # se o AI colocar ** depois do dois-pontos: **KEYWORDS:**
    print("Matched kw_str:", kw_str)
    
    # regex mais robusto
    match2 = re.search(r'KEYWORDS:?\*?\*?\s*\*?\*?\s*(.*)', ai_text, re.IGNORECASE)
    print("Match2:", match2.group(1))
    
    # limpando tudo de marcadores markdown
    clean_str = re.sub(r'[*_#]', '', kw_str)
    print("Cleaned:", clean_str)
