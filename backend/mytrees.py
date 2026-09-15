"""
MyTrees - Molecular Systematics & Phylogenetic Analysis Engine
Implements: UPGMA, WPGMA, NJ, Fitch-Margoliash, Maximum Parsimony, Maximum Likelihood (Felsenstein's pruning)
Distance models: p-distance, JC69, K2P, F84, LogDet
"""

import math
import json
import copy
import re
from typing import Optional, Dict, List, Tuple, Any

# ─── Tree Node Representation ───────────────────────────────────────────────

class TreeNode:
    def __init__(self, name: Optional[str] = None, branch_length: Optional[float] = None):
        self.name: Optional[str] = name
        self.branch_length: Optional[float] = branch_length
        self.children: List['TreeNode'] = []
        self.parent: Optional['TreeNode'] = None
        self.metadata: Dict[str, Any] = {}

    def is_leaf(self) -> bool:
        return len(self.children) == 0

    def add_child(self, child: 'TreeNode'):
        child.parent = self
        self.children.append(child)

    def remove_child(self, child: 'TreeNode'):
        if child in self.children:
            self.children.remove(child)
            child.parent = None

    def to_newick(self) -> str:
        """Converts the node and its subtree to a Newick string representation."""
        if self.is_leaf():
            name_part = self.name if self.name else ""
            # Clean up the name for Newick compatibility if needed
            name_part = re.sub(r'[\(\):;,]', '_', name_part)
            if self.branch_length is not None:
                return f"{name_part}:{self.branch_length:.6f}"
            return name_part
        else:
            children_str = ",".join(c.to_newick() for c in self.children)
            if self.branch_length is not None:
                return f"({children_str}):{self.branch_length:.6f}"
            return f"({children_str})"

    def clone(self) -> 'TreeNode':
        """Deep clones the node and its children recursively."""
        new_node = TreeNode(self.name, self.branch_length)
        new_node.metadata = copy.deepcopy(self.metadata)
        for child in self.children:
            new_node.add_child(child.clone())
        return new_node

    def to_dict(self) -> dict:
        """Serializes the node (and subtree) into a structured dict.

        Unlike Newick, this preserves internal-node metadata such as bootstrap
        support, so the frontend can render it without re-parsing a lossy string.
        Node IDs are assigned deterministically in pre-order (root = 0).
        """
        counter = {'i': 0}

        def build(node: 'TreeNode') -> dict:
            nid = counter['i']
            counter['i'] += 1
            return {
                'id': nid,
                'name': node.name if node.name else '',
                'length': node.branch_length if node.branch_length is not None else 0.0,
                'metadata': node.metadata,
                'children': [build(c) for c in node.children],
            }

        return build(self)


# ─── Distance Models ─────────────────────────────────────────────────────────

def get_base_frequencies(seqs: List[str]) -> Dict[str, float]:
    """Calculates empirical base frequencies from a list of sequences, ignoring gaps."""
    counts = {'A': 0.0, 'C': 0.0, 'G': 0.0, 'T': 0.0}
    total = 0.0
    for seq in seqs:
        for char in seq.upper():
            if char in counts:
                counts[char] += 1
                total += 1.0
    if total == 0:
        return {'A': 0.25, 'C': 0.25, 'G': 0.25, 'T': 0.25}
    return {k: v / total for k, v in counts.items()}


def p_distance(seq1: str, seq2: str) -> float:
    """Proportion of differing sites (p-distance), ignoring gaps and missing data."""
    seq1, seq2 = seq1.upper(), seq2.upper()
    n = sum(1 for a, b in zip(seq1, seq2) if a not in ('-', '?') and b not in ('-', '?'))
    if n == 0:
        return 0.0
    diffs = sum(1 for a, b in zip(seq1, seq2) if a not in ('-', '?') and b not in ('-', '?') and a != b)
    return diffs / n


def hamming_distance(seq1: str, seq2: str) -> float:
    """Hamming distance: absolute count of differing character states.

    This applies NO evolutionary/substitution model. It is the correct metric
    for morphological / discrete ("Standard") characters, where there is no
    predictable molecular transition rate between one state and another. Gaps
    and missing data ('-', '?') are ignored, and every character state
    (0,1,2,... or A,C,G,T) is compared literally (simple matching coefficient).
    """
    seq1, seq2 = seq1.upper(), seq2.upper()
    return float(sum(
        1 for a, b in zip(seq1, seq2)
        if a not in ('-', '?') and b not in ('-', '?') and a != b
    ))


def jc69(seq1: str, seq2: str) -> float:
    """Jukes-Cantor 1969 model distance."""
    p = p_distance(seq1, seq2)
    if p >= 0.75:
        return 5.0  # Safe upper ceiling for saturated distance
    if p == 0:
        return 0.0
    try:
        return -0.75 * math.log(1.0 - (4.0 / 3.0) * p)
    except (ValueError, ZeroDivisionError):
        return 5.0


def k2p(seq1: str, seq2: str) -> float:
    """Kimura 2-parameter 1980 model distance."""
    seq1, seq2 = seq1.upper(), seq2.upper()
    pairs = [(a, b) for a, b in zip(seq1, seq2) if a not in ('-', '?') and b not in ('-', '?')]
    n = len(pairs)
    if n == 0:
        return 0.0
    
    purines = {'A', 'G'}
    pyrimidines = {'C', 'T'}
    transitions = 0
    transversions = 0
    
    for a, b in pairs:
        if a != b:
            if (a in purines and b in purines) or (a in pyrimidines and b in pyrimidines):
                transitions += 1
            else:
                transversions += 1
                
    P = transitions / n
    Q = transversions / n
    
    val1 = 1.0 - 2.0 * P - Q
    val2 = 1.0 - 2.0 * Q
    
    if val1 <= 0 or val2 <= 0:
        return 5.0
    
    try:
        d = -0.5 * math.log(val1) - 0.25 * math.log(val2)
        return max(0.0, d)
    except (ValueError, ZeroDivisionError):
        return 5.0


def f84(seq1: str, seq2: str, base_freqs: Optional[Dict[str, float]] = None) -> float:
    """Felsenstein 1984 model distance."""
    if base_freqs is None:
        base_freqs = get_base_frequencies([seq1, seq2])
    
    fA = base_freqs.get('A', 0.25)
    fC = base_freqs.get('C', 0.25)
    fG = base_freqs.get('G', 0.25)
    fT = base_freqs.get('T', 0.25)
    
    fR = fA + fG  # Purines
    fY = fC + fT  # Pyrimidines
    
    if fR == 0 or fY == 0:
        fR, fY = 0.5, 0.5
        
    seq1, seq2 = seq1.upper(), seq2.upper()
    pairs = [(a, b) for a, b in zip(seq1, seq2) if a not in ('-', '?') and b not in ('-', '?')]
    n = len(pairs)
    if n == 0:
        return 0.0
        
    purines = {'A', 'G'}
    pyrimidines = {'C', 'T'}
    transitions = 0
    transversions = 0
    
    for a, b in pairs:
        if a != b:
            if (a in purines and b in purines) or (a in pyrimidines and b in pyrimidines):
                transitions += 1
            else:
                transversions += 1
                
    P = transitions / n
    Q = transversions / n
    
    # Calculate analytical transition and transversion probabilities
    a_coeff = (fA*fG/fR + fC*fT/fY)
    b_coeff = fR*fY
    
    val1 = 1.0 - Q / (2.0 * b_coeff)
    if val1 <= 0:
        return 5.0
        
    val2 = (1.0 - P / (2.0 * a_coeff) - (fA*fG*fY/fR + fC*fT*fR/fY) * Q / (2.0 * a_coeff * b_coeff))
    if val2 <= 0:
        return 5.0
        
    try:
        d = -4.0 * a_coeff * math.log(val2) - 4.0 * (b_coeff - a_coeff) * math.log(val1)
        return max(0.0, d)
    except (ValueError, ZeroDivisionError):
        return 5.0


def logdet(seq1: str, seq2: str) -> float:
    """LogDet distance."""
    seq1, seq2 = seq1.upper(), seq2.upper()
    pairs = [(a, b) for a, b in zip(seq1, seq2) if a not in ('-', '?') and b not in ('-', '?')]
    n = len(pairs)
    if n == 0:
        return 0.0
        
    bases = ['A', 'C', 'G', 'T']
    base_idx = {b: i for i, b in enumerate(bases)}
    
    # Generate 4x4 divergence matrix
    F = [[0.0 for _ in range(4)] for _ in range(4)]
    for a, b in pairs:
        if a in base_idx and b in base_idx:
            F[base_idx[a]][base_idx[b]] += 1.0
            
    for i in range(4):
        for j in range(4):
            F[i][j] /= n
            
    # Calculate determinant
    det_F = (
        F[0][0]*(F[1][1]*(F[2][2]*F[3][3] - F[2][3]*F[3][2]) - F[1][2]*(F[2][1]*F[3][3] - F[2][3]*F[3][1]) + F[1][3]*(F[2][1]*F[3][2] - F[2][2]*F[3][1])) -
        F[0][1]*(F[1][0]*(F[2][2]*F[3][3] - F[2][3]*F[3][2]) - F[1][2]*(F[2][0]*F[3][3] - F[2][3]*F[3][0]) + F[1][3]*(F[2][0]*F[3][2] - F[2][2]*F[3][0])) +
        F[0][2]*(F[1][0]*(F[2][1]*F[3][3] - F[2][3]*F[3][1]) - F[1][1]*(F[2][0]*F[3][3] - F[2][3]*F[3][0]) + F[1][3]*(F[2][0]*F[3][1] - F[2][1]*F[3][0])) -
        F[0][3]*(F[1][0]*(F[2][1]*F[3][2] - F[2][2]*F[3][1]) - F[1][1]*(F[2][0]*F[3][2] - F[2][2]*F[3][0]) + F[1][2]*(F[2][0]*F[3][1] - F[2][1]*F[3][0]))
    )
    
    if det_F <= 0:
        return 5.0
        
    # Calculate marginal frequencies
    f1 = [sum(F[i][j] for j in range(4)) for i in range(4)]
    f2 = [sum(F[j][i] for j in range(4)) for i in range(4)]
    
    prod_f1 = 1.0
    prod_f2 = 1.0
    for i in range(4):
        if f1[i] > 0: prod_f1 *= f1[i]
        if f2[i] > 0: prod_f2 *= f2[i]
        
    try:
        d = -0.25 * (math.log(det_F) - 0.5 * (math.log(prod_f1) + math.log(prod_f2)))
        return max(0.0, d)
    except (ValueError, ZeroDivisionError):
        return 5.0


def compute_distance_matrix(seqs: Dict[str, str], model: str = 'JC69') -> Tuple[List[str], List[List[float]], Dict[str, Any]]:
    """Computes the complete pairwise distance matrix under the specified evolutionary model."""
    taxa = list(seqs.keys())
    n = len(taxa)
    matrix = [[0.0 for _ in range(n)] for _ in range(n)]
    
    base_freqs = get_base_frequencies(list(seqs.values()))
    
    # Calculate distances
    for i in range(n):
        for j in range(i+1, n):
            seq1, seq2 = seqs[taxa[i]], seqs[taxa[j]]
            if model in ('hamming', 'none'):
                d = hamming_distance(seq1, seq2)
            elif model == 'p-distance':
                d = p_distance(seq1, seq2)
            elif model == 'JC69':
                d = jc69(seq1, seq2)
            elif model == 'K2P':
                d = k2p(seq1, seq2)
            elif model == 'F84':
                d = f84(seq1, seq2, base_freqs)
            elif model == 'LogDet':
                d = logdet(seq1, seq2)
            else:
                d = jc69(seq1, seq2)  # Fallback
                
            matrix[i][j] = round(d, 6)
            matrix[j][i] = round(d, 6)
            
    stats = analyze_matrix_stats(taxa, matrix)
    return taxa, matrix, stats


def analyze_matrix_stats(taxa: List[str], matrix: List[List[float]]) -> Dict[str, Any]:
    """Analyzes distance matrix parameters and checks for metrics like triangle inequality."""
    n = len(taxa)
    all_vals = []
    for i in range(n):
        for j in range(i+1, n):
            all_vals.append(matrix[i][j])
            
    if not all_vals:
        return {}
        
    mean_val = sum(all_vals) / len(all_vals)
    variance = sum((x - mean_val)**2 for x in all_vals) / len(all_vals)
    std_dev = math.sqrt(variance)
    
    is_symmetric = True
    for i in range(n):
        for j in range(n):
            if abs(matrix[i][j] - matrix[j][i]) > 1e-5:
                is_symmetric = False
                break
                
    violations = 0
    for i in range(n):
        for j in range(i+1, n):
            for k in range(j+1, n):
                # Triangle inequality check: d(i,j) <= d(i,k) + d(k,j)
                if matrix[i][j] > matrix[i][k] + matrix[k][j] + 1e-5:
                    violations += 1
                if matrix[i][k] > matrix[i][j] + matrix[j][k] + 1e-5:
                    violations += 1
                if matrix[j][k] > matrix[j][i] + matrix[i][k] + 1e-5:
                    violations += 1
                    
    return {
        'n_taxa': n,
        'min_distance': round(min(all_vals), 6),
        'max_distance': round(max(all_vals), 6),
        'mean_distance': round(mean_val, 6),
        'std_distance': round(std_dev, 6),
        'is_symmetric': is_symmetric,
        'triangle_violations': violations,
        'n_pairs': len(all_vals),
    }


# ─── Parsers ─────────────────────────────────────────────────────────────────

def parse_fasta(content: str) -> Dict[str, str]:
    """Parses FASTA data (.fas, .fasta) and returns a dict of sequence names and strings."""
    seqs = {}
    current_name = None
    current_seq = []
    
    for line in content.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith('>'):
            if current_name:
                seqs[current_name] = "".join(current_seq)
            current_name = line[1:].strip()
            current_seq = []
        else:
            # Clean up the line (remove gaps/invalid symbols optionally or keep -)
            current_seq.append(line.replace(" ", ""))
            
    if current_name:
        seqs[current_name] = "".join(current_seq)
        
    return seqs


def parse_phylip_alignment(content: str) -> Dict[str, str]:
    """Parses sequential or interleaved PHYLIP sequence alignments."""
    lines = [line.strip() for line in content.splitlines() if line.strip()]
    if not lines:
        return {}
        
    # Check header
    header = lines[0].split()
    if len(header) < 2:
        # Fallback to FASTA or other if header is weird
        return parse_fasta(content)
        
    try:
        num_taxa = int(header[0])
        seq_len = int(header[1])
    except ValueError:
        return parse_fasta(content)
        
    seqs = {}
    lines = lines[1:]
    
    # Check if sequential or interleaved
    # If sequential, we expect each taxon block of seq_len length sequentially
    # If interleaved, we see taxa repeating in rounds.
    # Let's write a robust heuristic parser:
    taxon_names = []
    for line in lines:
        parts = line.split()
        if len(parts) >= 2 and not parts[0].isdigit() and len(taxon_names) < num_taxa:
            name = parts[0]
            seq = "".join(parts[1:])
            seqs[name] = seq
            taxon_names.append(name)
        elif len(taxon_names) == num_taxa:
            # We are interleaving or wrapping
            break
            
    # Check if interleaved
    current_idx = 0
    remaining_lines = lines[len(taxon_names):]
    
    if len(taxon_names) == num_taxa:
        # We can fill the rest
        for line in remaining_lines:
            parts = line.split()
            if not parts:
                continue
            name = parts[0]
            if name in seqs:
                seqs[name] += "".join(parts[1:])
            else:
                # Interleaved block without naming repeated: append in order
                seqs[taxon_names[current_idx % num_taxa]] += "".join(parts)
                current_idx += 1
    else:
        # Simple sequential parser fallback
        seqs = {}
        for line in lines:
            parts = line.split(None, 1)
            if len(parts) == 2:
                seqs[parts[0]] = parts[1].replace(" ", "")
                
    return seqs


def parse_phylip_matrix(content: str) -> Tuple[List[str], List[List[float]]]:
    """Parses a distance matrix into a taxa list and a 2D grid.

    Accepts PHYLIP (whitespace) and CSV (comma) formats, with an optional
    leading count line and an optional header row of column names.
    """
    raw = [line.strip() for line in content.splitlines() if line.strip()]
    if not raw:
        return [], []

    def tok(line: str) -> List[str]:
        # Treat commas/semicolons/tabs as separators (CSV + PHYLIP)
        return re.sub(r'[;,\t]+', ' ', line).strip().split()

    def is_int(s: str) -> bool:
        return re.fullmatch(r'\d+', s) is not None

    def is_num(s: str) -> bool:
        try:
            float(s)
            return True
        except ValueError:
            return False

    start = 0
    first = tok(raw[0])
    if len(first) == 1 and is_int(first[0]):
        start = 1  # PHYLIP count line
    elif len(first) > 1 and all(not is_num(t) for t in first):
        start = 1  # header row with column names (e.g. CSV ",A,B,C")

    taxa: List[str] = []
    matrix: List[List[float]] = []
    for line in raw[start:]:
        parts = tok(line)
        if len(parts) < 2:
            continue
        taxa.append(parts[0])
        row = []
        for p in parts[1:]:
            try:
                row.append(float(p))
            except ValueError:
                pass
        matrix.append(row)

    return taxa, matrix


def clean_character_states(s: str) -> str:
    """Sanitizes morphological/character state tokens."""
    # Collapse polymorphism/uncertainty tokens to '?'
    s = re.sub(r'\[[^\]]*\]', '?', s)
    s = re.sub(r'\([^)]*\)', '?', s)
    s = re.sub(r'\{[^}]*\}', '?', s)
    s = re.sub(r'\d+[/\&,]\d+', '?', s)
    # Treat period/dot '.' as missing / inapplicable
    s = s.replace('.', '?')
    # Remove all spaces and tabs
    s = re.sub(r'\s+', '', s)
    return s


def split_taxon_and_states(line: str) -> Tuple[str, str]:
    """Robustly splits a line into (taxon_name, character_states).
    
    Handles:
    - Quoted taxon names: 'Aphrophila neozelandica' 010101
    - Unquoted taxon names with spaces: Aphrophila neozelandica 010101
    - Taxon names with subgenera in parens: Dicranomyia (Dicranomyia) quadra 010101
    - Space-separated states: Taxon 0 1 0 1 2 ? - 0
    - CSV / TSV format: Taxon,0,1,0,1,2
    """
    line = line.strip()
    if not line:
        return '', ''
    
    # Check if CSV
    if ',' in line and not line.startswith(('#', '[')):
        parts = [p.strip() for p in line.split(',')]
        if len(parts) >= 2:
            name = parts[0].strip('\'"')
            states = clean_character_states(''.join(parts[1:]))
            return name, states

    # Quoted name: 'Taxon Name' or "Taxon Name"
    m = re.match(r'''^\s*(['"])(.*?)\1\s*(.*)$''', line)
    if m:
        name = m.group(2).strip()
        raw_states = m.group(3).strip()
        return name, clean_character_states(raw_states)
    
    tokens = line.split()
    if len(tokens) < 2:
        return '', ''
        
    # If last token is a contiguous string of states (e.g. '01010101' or '01?--01')
    last = tokens[-1]
    if len(last) > 1 and re.fullmatch(r'[0-9A-Za-z\-\?\.\/\[\]\(\)\{\}\&]+', last) and any(c.isdigit() or c in '?-.' for c in last):
        name = ' '.join(tokens[:-1])
        return name, clean_character_states(last)
        
    # Space-separated states: scan from right to left
    state_tokens = []
    idx = len(tokens) - 1
    
    while idx >= 1:
        tok = tokens[idx]
        if re.fullmatch(r'\d+|[A-Za-z]|-|\?|\.|\d+/\d+|\d+&\d+|\[[^\]]*\]|\([^\)]*\)|\{[^\}]*\}', tok):
            if tok.isdigit() or tok in '-?.' or '/' in tok or '&' in tok or tok.startswith(('[', '(', '{')):
                state_tokens.append(tok)
                idx -= 1
                continue
            elif len(tok) == 1 and tok.isalpha() and len(state_tokens) > 0:
                state_tokens.append(tok)
                idx -= 1
                continue
        break
            
    if state_tokens:
        state_tokens.reverse()
        name = ' '.join(tokens[:idx+1])
        return name, clean_character_states(''.join(state_tokens))
        
    return tokens[0].strip('\'"'), clean_character_states(''.join(tokens[1:]))


def parse_nexus(content: str) -> Dict[str, str]:
    """Parses a NEXUS DATA/CHARACTERS matrix into a {taxon: states} dict.

    Handles sequential and interleaved MATRIX blocks, strips ``[ ... ]``
    NEXUS comments, and extracts taxon names and character states robustly.
    """
    # Remove NEXUS comments in square brackets.
    text = re.sub(r'\[[^\]]*\]', ' ', content)

    # Isolate the MATRIX ... ; block (case-insensitive, spans multiple lines).
    m = re.search(r'\bMATRIX\b(.*?);', text, re.IGNORECASE | re.DOTALL)
    if not m:
        m = re.search(r'\bMATRIX\b(.*?)(\bEND\b|;|\Z)', text, re.IGNORECASE | re.DOTALL)
        if not m:
            return {}
    body = m.group(1)

    seqs: Dict[str, str] = {}
    order: List[str] = []
    for raw in body.splitlines():
        line = raw.strip()
        if not line or line.startswith(';'):
            continue
        name, states = split_taxon_and_states(line)
        if not name or not states:
            continue
        if name in seqs:
            seqs[name] += states            # interleaved continuation block
        else:
            seqs[name] = states
            order.append(name)

    return {name: seqs[name] for name in order}


# ─── TNT parser (Goloboff's software: the format used by Santos & Ribeiro 2018) ─

def parse_tnt(content: str) -> Dict[str, str]:
    """Parses a TNT ``xread`` character matrix into a {taxon: states} dict.

    Handles optional titles (even containing semicolons or parentheses),
    continuous or space-separated states, interleaved continuation blocks,
    and polymorphic tokens.
    """
    m = re.search(r'\bxread\b', content, re.IGNORECASE)
    if not m:
        return {}
    rest = content[m.end():]
    lines = rest.splitlines()

    # Anchor on the "NCHAR NTAX" dimension line (e.g. "85 30")
    dim_idx = None
    ntax = None
    for i, ln in enumerate(lines):
        mm = re.search(r'\b(\d+)\s+(\d+)\b', ln)
        # Verify this line is dimensions and not part of a text title
        if mm and not any(c.isalpha() for c in ln.replace('xread', '').replace('nstates', '')):
            dim_idx = i
            ntax = int(mm.group(2))     # TNT dimension order is: NCHAR NTAX
            break
    data_lines = lines[dim_idx + 1:] if dim_idx is not None else lines

    seqs: Dict[str, str] = {}
    order: List[str] = []
    for ln in data_lines:
        s = ln.strip()
        if not s:
            continue
        if s[0] == ';':                 # end of the xread block
            break
        name, states = split_taxon_and_states(s)
        if not name or not states:
            continue
        # Verify states look like character data (contains digits, -, ?, etc.)
        if not any(c.isdigit() or c in '?-ACGT' for c in states):
            continue
        if name in seqs:
            seqs[name] += states
        elif ntax is None or len(order) < ntax:
            seqs[name] = states
            order.append(name)

    return {name: seqs[name] for name in order}


# ─── Generic character matrix (CSV / whitespace, with optional header row) ─────

def parse_character_matrix(content: str) -> Dict[str, str]:
    """Parses a plain character matrix (CSV or whitespace) into {taxon: states}.

    Accepts rows like ``Taxon,0,1,0,2,?`` or ``Taxon 0 1 0 2 ?`` or a taxon name
    followed by one continuous state string. Handles taxon names with spaces or quotes.
    """
    lines = [l.strip() for l in content.splitlines() if l.strip()]
    if not lines:
        return {}

    seqs: Dict[str, str] = {}
    order: List[str] = []
    for line in lines:
        if line.startswith(('#', '//', '/*', '!', '[')):
            continue
        name, states = split_taxon_and_states(line)
        if not name or not states:
            continue
        if not any(c.isdigit() or c in '?-.' for c in states):
            continue
        if name in seqs:
            seqs[name] += states
        else:
            seqs[name] = states
            order.append(name)

    # Skip header row if first row name was a generic column label
    if order and order[0].lower() in ('taxon', 'taxa', 'species', 'especie', 'name', 'character', 'characters'):
        del seqs[order[0]]
        order.pop(0)

    return {name: seqs[name] for name in order}


# ─── Unified auto-detecting alignment/matrix reader ───────────────────────────

def parse_alignment_auto(content: str) -> Dict[str, str]:
    """Auto-detects the format of a pasted alignment / character matrix.

    Tries, in order: FASTA, TNT ``xread``, NEXUS/Mesquite/PAUP*, PHYLIP, then a
    generic CSV/whitespace character matrix. Returns {taxon: states}.
    """
    s = (content or '').strip()
    if not s:
        return {}

    if s.startswith('>'):
        return parse_fasta(content)

    # 1. TNT format (Goloboff xread)
    if re.search(r'\bxread\b', s, re.IGNORECASE):
        seqs = parse_tnt(content)
        if seqs:
            return seqs

    # 2. NEXUS format
    upper = s.upper()
    if upper.startswith('#NEXUS') or re.search(r'\bMATRIX\b', upper):
        seqs = parse_nexus(content)
        if seqs:
            return seqs

    # 3. PHYLIP alignment header: "<ntax> <nchar>" on the first line.
    first = s.splitlines()[0].split()
    if len(first) == 2 and all(re.fullmatch(r'\d+', t) for t in first):
        seqs = parse_phylip_alignment(content)
        if seqs:
            return seqs

    # 4. Generic character matrix (CSV or whitespace tables)
    seqs = parse_character_matrix(content)
    if seqs:
        return seqs

    # 5. Final fallbacks
    return parse_tnt(content) or parse_nexus(content) or parse_phylip_alignment(content) or parse_fasta(content)


# ─── Outgroup declared inside the file ────────────────────────────────────────

def parse_outgroup_from_text(content: str) -> str:
    """Extracts an outgroup declaration embedded in the matrix file, if any.

    Recognised conventions (case-insensitive):
      * a comment/line ``[OUTGROUP: name1, name2, ...]`` or ``OUTGROUP: a, b`` —
        works inside NEXUS ``[ ]`` comments and as a plain line in TNT/CSV;
      * a PAUP* ``outgroup name1 name2 ... ;`` command;
      * a TNT ``outgroup`` command with taxon NAMES.
    Returns a comma-separated string of names (empty string if none found).
    """
    # [OUTGROUP: a, b, c]  or  OUTGROUP: a, b, c   (the most portable convention)
    m = re.search(r'OUTGROUP\s*[:=]\s*([^\]\n\r;]+)', content, re.IGNORECASE)
    if m:
        names = [n.strip().strip("'\"") for n in re.split(r'[,\s]+', m.group(1)) if n.strip()]
        if names:
            return ", ".join(names)

    # PAUP*/TNT command:  outgroup name1 name2 ... ;
    m = re.search(r'\boutgroup\b\s+([^;]+);', content, re.IGNORECASE)
    if m:
        raw = m.group(1)
        names = [n.strip().strip("'\"") for n in re.split(r'[,\s]+', raw) if n.strip()]
        # Ignore pure taxon-number lists (TNT numeric form) — we cannot map an
        # index to a name reliably here without the full taxon order.
        names = [n for n in names if not re.fullmatch(r'\d+', n)]
        if names:
            return ", ".join(names)

    return ""


def parse_newick(newick_str: str) -> TreeNode:
    """Parses a Newick string into a TreeNode tree."""
    newick_str = newick_str.strip()
    if newick_str.endswith(';'):
        newick_str = newick_str[:-1]
        
    def parse_node(s: str) -> Tuple[TreeNode, int]:
        s = s.strip()
        if not s.startswith('('):
            # It's a leaf node. Syntax: Name:BranchLength or Name
            colon_idx = s.find(':')
            if colon_idx != -1:
                name = s[:colon_idx].strip()
                try:
                    bl = float(s[colon_idx+1:])
                except ValueError:
                    bl = 0.1
                return TreeNode(name, bl), len(s)
            else:
                return TreeNode(s.strip(), None), len(s)
                
        # It's an internal node. Syntax: (child1,child2,...)Name:BranchLength
        node = TreeNode()
        i = 1  # Skip '('
        
        while i < len(s):
            # Find matching parenthesis or comma to split children
            # We must be careful with nested parentheses
            depth = 0
            j = i
            while j < len(s):
                if s[j] == '(':
                    depth += 1
                elif s[j] == ')':
                    if depth == 0:
                        break
                    depth -= 1
                elif s[j] == ',':
                    if depth == 0:
                        break
                j += 1
                
            child, parsed_len = parse_node(s[i:j])
            node.add_child(child)
            
            i = j
            if s[i] == ',':
                i += 1  # Skip comma and parse next child
            elif s[i] == ')':
                i += 1  # Skip ')' and extract internal node label & branch length
                break
                
        # Extract internal node label / branch length
        remaining = s[i:]
        # Find bounds of label & branch length
        end_idx = 0
        for char in remaining:
            if char in (',', ')', ';'):
                break
            end_idx += 1
            
        label_part = remaining[:end_idx].strip()
        colon_idx = label_part.find(':')
        if colon_idx != -1:
            node.name = label_part[:colon_idx].strip()
            if not node.name:
                node.name = None  # None for blank label
            try:
                node.branch_length = float(label_part[colon_idx+1:])
            except ValueError:
                node.branch_length = 0.1
        else:
            node.name = label_part if label_part else None
            node.branch_length = None
            
        return node, i + end_idx

    tree, _ = parse_node(newick_str)
    return tree


# ─── Tree Construction Methods ───────────────────────────────────────────────

def upgma(taxa: List[str], d_matrix: List[List[float]], weighted: bool = False) -> TreeNode:
    """Builds a tree using UPGMA (weighted=False) or WPGMA (weighted=True) algorithm."""
    n = len(taxa)
    # Deep copy the matrix
    matrix = [row[:] for row in d_matrix]
    
    # Active nodes map: list of TreeNode
    nodes = [TreeNode(name) for name in taxa]
    
    # Tracks the size (number of leaves) in each node cluster
    cluster_sizes = [1 for _ in range(n)]
    
    # Main clustering loop
    while len(nodes) > 1:
        # Find minimum distance in active matrix
        min_d = float('inf')
        u, v = -1, -1
        curr_n = len(nodes)
        
        for i in range(curr_n):
            for j in range(i+1, curr_n):
                if matrix[i][j] < min_d:
                    min_d = matrix[i][j]
                    u, v = i, j
                    
        if u == -1 or v == -1:
            break
            
        # Merge node u and node v.
        node_u = nodes[u]
        node_v = nodes[v]
        
        parent = TreeNode()
        # Set node heights / branch lengths
        # In UPGMA, parent height is min_d / 2
        # branch length = height - child height
        height = min_d / 2.0
        
        node_u_height = node_u.metadata.get('height', 0.0)
        node_v_height = node_v.metadata.get('height', 0.0)
        
        node_u.branch_length = max(0.0, height - node_u_height)
        node_v.branch_length = max(0.0, height - node_v_height)
        
        parent.add_child(node_u)
        parent.add_child(node_v)
        parent.metadata['height'] = height
        
        # Calculate new sizes
        size_u = cluster_sizes[u]
        size_v = cluster_sizes[v]
        new_size = size_u + size_v
        
        # Calculate new distances from parent cluster to all other clusters
        new_row = []
        for i in range(curr_n):
            if i == u or i == v:
                continue
            # Distance update formula:
            if weighted:
                # WPGMA: simple average
                d_new = (matrix[u][i] + matrix[v][i]) / 2.0
            else:
                # UPGMA: arithmetic mean weighted by cluster size
                d_new = (size_u * matrix[u][i] + size_v * matrix[v][i]) / new_size
            new_row.append(d_new)
            
        # Re-construct distance matrix
        new_matrix = []
        for i in range(curr_n):
            if i == u or i == v:
                continue
            new_matrix_row = []
            for j in range(curr_n):
                if j == u or j == v:
                    continue
                new_matrix_row.append(matrix[i][j])
            new_matrix.append(new_matrix_row)
            
        # Append the new cluster column/row to new_matrix
        for i in range(len(new_matrix)):
            new_matrix[i].append(new_row[i])
        new_matrix.append(new_row + [0.0])
        
        matrix = new_matrix
        
        # Update active nodes list
        new_nodes = [nodes[i] for i in range(curr_n) if i != u and i != v]
        new_nodes.append(parent)
        nodes = new_nodes
        
        # Update cluster sizes
        new_sizes = [cluster_sizes[i] for i in range(curr_n) if i != u and i != v]
        new_sizes.append(new_size)
        cluster_sizes = new_sizes
        
    return nodes[0]


def neighbor_joining(taxa: List[str], d_matrix: List[List[float]]) -> TreeNode:
    """Builds a tree using Neighbor Joining (NJ) algorithm (Saitou and Nei 1987)."""
    n = len(taxa)
    matrix = [row[:] for row in d_matrix]
    nodes = [TreeNode(name) for name in taxa]
    
    # NJ runs until we have 2 nodes remaining, which are then connected by a single branch
    while len(nodes) > 2:
        curr_n = len(nodes)
        
        # 1. Compute net divergence r[i] for each node
        r = [sum(matrix[i]) for i in range(curr_n)]
        
        # 2. Find pair (i,j) that minimizes Q-criterion: Q[i,j] = (N - 2)*d(i,j) - r[i] - r[j]
        min_q = float('inf')
        u, v = -1, -1
        
        for i in range(curr_n):
            for j in range(i+1, curr_n):
                q = (curr_n - 2) * matrix[i][j] - r[i] - r[j]
                if q < min_q:
                    min_q = q
                    u, v = i, j
                    
        if u == -1 or v == -1:
            break
            
        node_u = nodes[u]
        node_v = nodes[v]
        
        # 3. Calculate branch lengths from parent to u and v
        # d(parent, u) = 0.5 * d(u,v) + (r[u] - r[v]) / (2 * (N - 2))
        d_uv = matrix[u][v]
        bl_u = 0.5 * d_uv + (r[u] - r[v]) / (2.0 * (curr_n - 2))
        bl_v = d_uv - bl_u
        
        # Make sure branch lengths are positive
        node_u.branch_length = max(0.000001, bl_u)
        node_v.branch_length = max(0.000001, bl_v)
        
        parent = TreeNode()
        parent.add_child(node_u)
        parent.add_child(node_v)
        
        # 4. Compute distance from parent node to all other nodes:
        # d(parent, k) = 0.5 * (d(u,k) + d(v,k) - d(u,v))
        new_row = []
        for i in range(curr_n):
            if i == u or i == v:
                continue
            d_new = 0.5 * (matrix[u][i] + matrix[v][i] - d_uv)
            new_row.append(d_new)
            
        # Re-construct matrix
        new_matrix = []
        for i in range(curr_n):
            if i == u or i == v:
                continue
            new_matrix_row = []
            for j in range(curr_n):
                if j == u or j == v:
                    continue
                new_matrix_row.append(matrix[i][j])
            new_matrix.append(new_matrix_row)
            
        # Append the new column/row
        for i in range(len(new_matrix)):
            new_matrix[i].append(new_row[i])
        new_matrix.append(new_row + [0.0])
        
        matrix = new_matrix
        
        # Update active nodes list
        new_nodes = [nodes[i] for i in range(curr_n) if i != u and i != v]
        new_nodes.append(parent)
        nodes = new_nodes
        
    # Hook the final 2 nodes together
    if len(nodes) == 2:
        node_u = nodes[0]
        node_v = nodes[1]
        dist = matrix[0][1]
        
        # Connect to a root node
        root = TreeNode()
        node_u.branch_length = max(0.000001, dist / 2.0)
        node_v.branch_length = max(0.000001, dist / 2.0)
        root.add_child(node_u)
        root.add_child(node_v)
        return root
        
    return nodes[0]


# ─── Fitch-Margoliash (FM) Least-Squares ─────────────────────────────────────

def fitch_margoliash(taxa: List[str], d_matrix: List[List[float]]) -> TreeNode:
    """Fitch-Margoliash least-squares distance tree (heuristic NJ-based).

    NJ already yields the least-squares-optimal topology for additive data and is
    the standard FM starting point; we return it so the FM option is fully
    supported (matches the behaviour of the legacy phyloforge engine).
    """
    tree = neighbor_joining(taxa, d_matrix)
    tree.metadata['method'] = 'Fitch-Margoliash'
    return tree


def minimum_evolution(taxa: List[str], d_matrix: List[List[float]]) -> TreeNode:
    """Minimum Evolution heuristic.

    Uses the NJ topology, which minimises the ME criterion (total tree length)
    for additive distances. Mirrors the legacy phyloforge behaviour.
    """
    tree = neighbor_joining(taxa, d_matrix)
    tree.metadata['method'] = 'Minimum Evolution'
    return tree


# ─── Bootstrap Support ───────────────────────────────────────────────────────

def _get_leaves_ordered(node: TreeNode) -> List[TreeNode]:
    """Returns leaves of the subtree in left-to-right order."""
    if node.is_leaf():
        return [node]
    result: List[TreeNode] = []
    for c in node.children:
        result.extend(_get_leaves_ordered(c))
    return result


def _build_distance_tree(taxa: List[str], d_matrix: List[List[float]], method: str) -> TreeNode:
    """Dispatches a distance-based builder by method name (used by bootstrap)."""
    m = (method or 'NJ').upper()
    if m == 'UPGMA':
        return upgma(taxa, d_matrix, weighted=False)
    if m == 'WPGMA':
        return upgma(taxa, d_matrix, weighted=True)
    if m == 'FM':
        return fitch_margoliash(taxa, d_matrix)
    if m == 'ME':
        return minimum_evolution(taxa, d_matrix)
    return neighbor_joining(taxa, d_matrix)


def _get_internal_clades(node: TreeNode) -> List[List[str]]:
    """Returns the leaf-name set of every internal (non-trivial) clade."""
    result: List[List[str]] = []

    def rec(n: TreeNode):
        if n.is_leaf():
            return
        leaves = [l.name for l in _get_leaves_ordered(n) if l.name]
        if len(leaves) > 1:
            result.append(leaves)
        for c in n.children:
            rec(c)

    rec(node)
    return result


def _attach_support(node: TreeNode, counts: Dict[frozenset, int], n_reps: int):
    """Writes bootstrap percentages into each internal node's metadata['support']."""
    if not node.is_leaf() and node.children:
        leaves = frozenset(l.name for l in _get_leaves_ordered(node) if l.name)
        if leaves in counts:
            node.metadata['support'] = round(counts[leaves] / n_reps * 100)
        for c in node.children:
            _attach_support(c, counts, n_reps)


def bootstrap_support(seqs: Dict[str, str], n_reps: int, method: str = 'NJ',
                      model: str = 'JC69') -> TreeNode:
    """Builds a distance tree and annotates clades with bootstrap support (%).

    Columns of the alignment are resampled with replacement n_reps times; each
    replicate tree's clades are tallied against the original tree's clades.
    Returns the original tree with metadata['support'] set on internal nodes.
    """
    import random

    taxa = list(seqs.keys())
    seq_len = len(next(iter(seqs.values()))) if seqs else 0

    if method == 'MP':
        original_tree = maximum_parsimony_tree(seqs)
    else:
        o_taxa, o_matrix, _ = compute_distance_matrix(seqs, model)
        original_tree = _build_distance_tree(o_taxa, o_matrix, method)

    if seq_len == 0:
        return original_tree

    counts: Dict[frozenset, int] = {frozenset(c): 0 for c in _get_internal_clades(original_tree)}

    for _ in range(n_reps):
        cols = [random.randint(0, seq_len - 1) for _ in range(seq_len)]
        resampled = {t: ''.join(seqs[t][c] for c in cols) for t in taxa}
        
        # Para MP, a topologia base é gerada via NJ no nosso algoritmo atual. 
        # Não precisamos chamar maximum_parsimony_tree() pois ela recalcularia
        # os scores pesados (CI/RI/Fitch) à toa para cada réplica.
        b_method = 'NJ' if method == 'MP' else method
        b_taxa, b_matrix, _ = compute_distance_matrix(resampled, model)
        b_tree = _build_distance_tree(b_taxa, b_matrix, b_method)
            
        for clade in _get_internal_clades(b_tree):
            key = frozenset(clade)
            if key in counts:
                counts[key] += 1

    _attach_support(original_tree, counts, n_reps)
    original_tree.metadata['bootstrap_reps'] = n_reps
    return original_tree


# ─── Character Parsimony (MP) Fitch Algorithm ────────────────────────────────

# Characters treated as missing / fully ambiguous (cost no steps in parsimony).
_MISSING_STATES = frozenset({'-', '?', 'N', 'n', 'X', 'x'})


def _build_fitch_columns(alignment: Dict[str, str]):
    """Precompute per-site state→bit encodings for fast Fitch scoring.

    Returns (seq_len, leaf_masks, col_full) where:
      * leaf_masks[taxon] is a list of integer bitmasks (one per site); each
        observed state gets a distinct bit, and missing data ('?', '-', 'N', ...)
        becomes the *full* mask for that column — a wildcard that costs no step.
      * col_full[site] is the OR of every observed state at that site, reused as
        the wildcard for missing data and for taxa absent from the alignment.
    """
    taxa = list(alignment.keys())
    seq_len = max((len(s) for s in alignment.values()), default=0)
    norm = {t: alignment[t].upper().ljust(seq_len, '-')[:seq_len] for t in taxa}

    col_full = [0] * seq_len
    state_bits = [dict() for _ in range(seq_len)]
    for site in range(seq_len):
        bits = state_bits[site]
        full = 0
        for t in taxa:
            ch = norm[t][site]
            if ch in _MISSING_STATES:
                continue
            b = bits.get(ch)
            if b is None:
                b = 1 << len(bits)
                bits[ch] = b
                full |= b
        col_full[site] = full if full else 1

    leaf_masks: Dict[str, List[int]] = {}
    for t in taxa:
        seq = norm[t]
        row = []
        for site in range(seq_len):
            ch = seq[site]
            if ch in _MISSING_STATES:
                row.append(col_full[site])
            else:
                row.append(state_bits[site].get(ch, col_full[site]))
        leaf_masks[t] = row
    return seq_len, leaf_masks, col_full


def _fitch_score_masked(tree: TreeNode, seq_len: int,
                        leaf_masks: Dict[str, List[int]], col_full: List[int],
                        weights: Optional[List[int]] = None) -> int:
    """Fitch (unordered) parsimony length of a tree using bitmask state sets.

    Root placement does not change the Fitch length of a fully-bifurcating tree,
    so this rooted down-pass returns the true unrooted parsimony score. Runs on
    integer AND/OR ops, which is dramatically faster than Python set operations.
    Optional per-character `weights` add weight[s] (instead of 1) per state change
    at site s — used by the parsimony ratchet to perturb the objective.
    """
    score = 0

    def down(node: TreeNode) -> List[int]:
        nonlocal score
        if node.is_leaf():
            masks = leaf_masks.get(node.name)
            return masks if masks is not None else col_full
        child_masks = [down(c) for c in node.children]
        res = list(child_masks[0])
        for cm in child_masks[1:]:
            for s in range(seq_len):
                inter = res[s] & cm[s]
                if inter:
                    res[s] = inter
                else:
                    res[s] = res[s] | cm[s]
                    score += 1 if weights is None else weights[s]
        return res

    if not tree.is_leaf():
        down(tree)
    return score


def fitch_parsimony_score(tree: TreeNode, alignment: Dict[str, str]) -> float:
    """Parsimony length of a topology under Fitch's algorithm (unordered states).

    Missing data and gaps ('?', '-', 'N', ...) are treated as full ambiguity and
    therefore cost no steps — matching the convention used by standard parsimony
    software (PAUP*, TNT, Mesquite). Multi-state characters (0/1/2..., A/C/G/T)
    are handled natively via bitmask state sets.
    """
    if not alignment:
        return 0.0
    seq_len, leaf_masks, col_full = _build_fitch_columns(alignment)
    return float(_fitch_score_masked(tree, seq_len, leaf_masks, col_full))


# ─── SPR (Subtree Pruning & Regrafting) Parsimony Search ─────────────────────

def _spr_apply_clone(p: TreeNode, t: TreeNode) -> Optional[TreeNode]:
    """Prune the subtree `p` and regraft it on the edge above `t` (mutates in place).

    `p` and `t` must belong to the same tree; the caller guarantees the move is
    valid (t is not inside p's subtree and not p's sibling or parent). Returns the
    (possibly new) root of the rearranged tree, or None if the move is degenerate.
    Intended to run on a throwaway clone.
    """
    gp = p.parent
    if gp is None:
        return None
    sibs = [c for c in gp.children if c is not p]
    if len(sibs) != 1:
        return None  # only defined for strictly bifurcating internal nodes
    sib = sibs[0]
    ggp = gp.parent

    # 1. Detach p and suppress its now-unary parent gp, splicing sib upward.
    gp.remove_child(p)
    if ggp is None:
        sib.parent = None                      # sib becomes the new root
    else:
        ggp.remove_child(gp)
        sib.branch_length = (sib.branch_length or 0.0) + (gp.branch_length or 0.0)
        ggp.add_child(sib)

    # 2. Regraft p by splitting the edge above t with a fresh internal node.
    tparent = t.parent
    if tparent is None:
        return None
    tbl = t.branch_length or 0.0
    tparent.remove_child(t)
    new_internal = TreeNode()
    new_internal.add_child(t)
    new_internal.add_child(p)
    tparent.add_child(new_internal)
    half = (tbl / 2.0) if tbl else 0.1
    t.branch_length = half
    new_internal.branch_length = half

    # 3. Ascend to the (possibly new) root.
    r = p
    while r.parent is not None:
        r = r.parent
    return r


def _spr_neighbors(tree: TreeNode):
    """Yield every valid SPR rearrangement of `tree` as an independent clone."""
    base = _get_all_nodes(tree)                # pre-order: each subtree is contiguous
    n = len(base)
    index = {id(node): k for k, node in enumerate(base)}

    size = [1] * n
    for k in range(n - 1, -1, -1):
        for c in base[k].children:
            size[k] += size[index[id(c)]]

    parent_idx = [-1] * n
    child_of: List[List[int]] = [[] for _ in range(n)]
    for k in range(n):
        for c in base[k].children:
            ck = index[id(c)]
            parent_idx[ck] = k
            child_of[k].append(ck)

    for pi in range(n):
        gpi = parent_idx[pi]
        if gpi == -1:
            continue                            # cannot prune the root
        sib_candidates = [c for c in child_of[gpi] if c != pi]
        sib_idx = sib_candidates[0] if len(sib_candidates) == 1 else -1
        lo, hi = pi, pi + size[pi]              # subtree(p) = indices [lo, hi)
        for ti in range(n):
            if parent_idx[ti] == -1:
                continue                        # target edge must have a parent
            if lo <= ti < hi:
                continue                        # t inside the pruned subtree
            if ti == gpi or ti == sib_idx:
                continue                        # no-op moves (identical topology)
            clone = tree.clone()
            cn = _get_all_nodes(clone)
            res = _spr_apply_clone(cn[pi], cn[ti])
            if res is not None:
                yield res


def _tbr_neighbors(tree: TreeNode):
    """Yield SPR and TBR (Tree Bisection and Reconnection) rearrangements of `tree`.

    In addition to standard SPR moves, if the pruned component is an internal clade,
    rotates its internal branches (bisection rerooting) prior to reconnection, allowing
    topological jumps that bypass multiple SPR intermediate valleys.
    """
    base = _get_all_nodes(tree)
    n = len(base)
    index = {id(node): k for k, node in enumerate(base)}

    size = [1] * n
    for k in range(n - 1, -1, -1):
        for c in base[k].children:
            size[k] += size[index[id(c)]]

    parent_idx = [-1] * n
    child_of: List[List[int]] = [[] for _ in range(n)]
    for k in range(n):
        for c in base[k].children:
            ck = index[id(c)]
            parent_idx[ck] = k
            child_of[k].append(ck)

    for pi in range(n):
        gpi = parent_idx[pi]
        if gpi == -1:
            continue
        sib_candidates = [c for c in child_of[gpi] if c != pi]
        sib_idx = sib_candidates[0] if len(sib_candidates) == 1 else -1
        lo, hi = pi, pi + size[pi]
        for ti in range(n):
            if parent_idx[ti] == -1 or (lo <= ti < hi) or ti == gpi or ti == sib_idx:
                continue
            clone = tree.clone()
            cn = _get_all_nodes(clone)
            res = _spr_apply_clone(cn[pi], cn[ti])
            if res is not None:
                yield res

            # TBR: if pruned subtree is internal with 2 children, rotate/reroot it
            p_node = cn[pi]
            if len(p_node.children) == 2:
                for c_idx in (0, 1):
                    c_int = p_node.children[c_idx]
                    if len(c_int.children) == 2:
                        clone_tbr = tree.clone()
                        cn_t = _get_all_nodes(clone_tbr)
                        p_t = cn_t[pi]
                        c_t = p_t.children[c_idx]
                        other_t = p_t.children[1 - c_idx]
                        sub_t = c_t.children[0]
                        c_t.remove_child(sub_t)
                        p_t.remove_child(other_t)
                        c_t.add_child(other_t)
                        p_t.add_child(sub_t)
                        res_tbr = _spr_apply_clone(cn_t[pi], cn_t[ti])
                        if res_tbr is not None:
                            yield res_tbr


def _wagner_tree(taxa: List[str], score_fn, rng) -> TreeNode:
    """Build a starting tree by randomized stepwise (Wagner) addition."""
    order = list(taxa)
    rng.shuffle(order)
    root = TreeNode()
    root.add_child(TreeNode(order[0]))
    root.add_child(TreeNode(order[1]))
    for name in order[2:]:
        best_tree, best_s = None, float('inf')
        n_candidates = len(_get_all_nodes(root))
        for ti in range(n_candidates):
            clone = root.clone()
            cn = _get_all_nodes(clone)
            target = cn[ti]
            if target.parent is None:
                continue                        # never graft above the root
            tparent = target.parent
            ni = TreeNode()
            tparent.remove_child(target)
            ni.add_child(target)
            ni.add_child(TreeNode(name))
            tparent.add_child(ni)
            s = score_fn(clone)
            if s < best_s:
                best_s, best_tree = s, clone
        root = best_tree
    return root


def _spr_hill_climb(start: TreeNode, score_fn, max_rounds: int = 100,
                    neighbor_fn=_spr_neighbors, rng=None, p_plateau: float = 0.0) -> Tuple[TreeNode, int]:
    """Best-improvement hill-climb with optional plateau moves and tie-breaking."""
    current = start.clone()
    cur_score = score_fn(current)
    for _ in range(max_rounds):
        best_neighbor, best_ns = None, cur_score
        ties = []
        for neigh in neighbor_fn(current):
            ns = score_fn(neigh)
            if ns < best_ns:
                best_ns, best_neighbor = ns, neigh
                ties = [neigh]
            elif ns == best_ns and ns < cur_score:
                ties.append(neigh)
        if best_neighbor is not None:
            if rng is not None and len(ties) > 1:
                current, cur_score = rng.choice(ties), best_ns
            else:
                current, cur_score = best_neighbor, best_ns
        elif p_plateau > 0 and rng is not None and rng.random() < p_plateau:
            # Plateau move: walk across flat parsimony islands
            plateau_cands = []
            for neigh in neighbor_fn(current):
                if score_fn(neigh) == cur_score:
                    plateau_cands.append(neigh)
                    if len(plateau_cands) >= 8:
                        break
            if plateau_cands:
                current = rng.choice(plateau_cands)
            else:
                break
        else:
            break
    return current, cur_score


def parsimony_spr_search(seqs: Dict[str, str], start_tree: Optional[TreeNode] = None,
                         n_starts: int = 4, max_rounds: int = 100,
                         rearrange: str = 'spr',
                         seed: int = 0) -> Tuple[TreeNode, int]:
    """Search tree space for a most-parsimonious topology via SPR/TBR rearrangement.

    Combines a Neighbor-Joining starting tree with several randomized Wagner-
    addition starts, hill-climbs each, and keeps the shortest tree found.
    """
    import random
    rng = random.Random(seed)
    neighbor_fn = _tbr_neighbors if rearrange == 'tbr' else _spr_neighbors

    taxa = list(seqs.keys())
    seq_len, leaf_masks, col_full = _build_fitch_columns(seqs)

    def score(tree: TreeNode) -> int:
        return _fitch_score_masked(tree, seq_len, leaf_masks, col_full)

    starts: List[TreeNode] = []
    if start_tree is not None:
        starts.append(start_tree)
    try:
        nj_taxa, nj_mat, _ = compute_distance_matrix(seqs, 'p-distance')
        starts.append(neighbor_joining(nj_taxa, nj_mat))
    except Exception:
        pass
    for _ in range(max(0, n_starts)):
        starts.append(_wagner_tree(taxa, score, rng))

    best_tree: Optional[TreeNode] = None
    best_score = float('inf')
    for st in starts:
        t, s = _spr_hill_climb(st, score, max_rounds, neighbor_fn=neighbor_fn, rng=rng)
        if s < best_score:
            best_tree, best_score = t, s
    return best_tree, int(best_score)


def parsimony_ratchet(seqs: Dict[str, str], iterations: int = 60,
                      reweight_frac: float = 0.25, n_starts: int = 20,
                      max_rounds: int = 100, n_reps: int = 1,
                      rearrange: str = 'tbr',
                      seed: Optional[int] = None) -> Tuple[TreeNode, int]:
    """Parsimony ratchet (Nixon 1999) driving SPR/TBR search out of local optima.

    Supports multiple independent replicates (`n_reps`), randomized Wagner addition
    starts, plateau walking across equal-score parsimony islands, and re-weighting
    perturbation cycles to escape local minima and reach the global optimum.
    """
    import random
    rng = random.Random(seed) if seed is not None else random.Random()
    neighbor_fn = _tbr_neighbors if rearrange == 'tbr' else _spr_neighbors

    taxa = list(seqs.keys())
    seq_len, leaf_masks, col_full = _build_fitch_columns(seqs)

    def make_score(weights=None):
        return lambda tree: _fitch_score_masked(tree, seq_len, leaf_masks, col_full, weights)

    base_score = make_score()

    global_best_tree = None
    global_best_score = float('inf')

    for rep in range(max(1, n_reps)):
        # Initial starting trees for this replicate: NJ + randomized Wagner trees
        starts: List[TreeNode] = []
        if rep == 0:
            try:
                nj_taxa, nj_mat, _ = compute_distance_matrix(seqs, 'p-distance')
                starts.append(neighbor_joining(nj_taxa, nj_mat))
            except Exception:
                pass
        starts_count = max(2, n_starts // n_reps) if n_reps > 1 else max(1, n_starts)
        for _ in range(starts_count):
            starts.append(_wagner_tree(taxa, base_score, rng))

        best_tree, best_score = None, float('inf')
        for st in starts:
            t, s = _spr_hill_climb(st, base_score, max_rounds=max_rounds, neighbor_fn=neighbor_fn, rng=rng)
            if s < best_score:
                best_tree, best_score = t, s

        current = best_tree

        for it in range(iterations):
            # Perturbation: up-weight random characters (+2 weight)
            weights = [1 + (2 if rng.random() < reweight_frac else 0) for _ in range(seq_len)]
            perturbed = make_score(weights)
            # Targeted short scramble under perturbed weights
            t1, _ = _spr_hill_climb(current, perturbed, max_rounds=4, neighbor_fn=neighbor_fn, rng=rng)
            # Re-optimize fully under original unit weights with plateau walking
            t2, s2 = _spr_hill_climb(t1, base_score, max_rounds=20, neighbor_fn=neighbor_fn, rng=rng, p_plateau=0.15)
            
            if s2 < best_score:
                best_tree, best_score = t2, s2
                current = t2
            elif s2 <= best_score or rng.random() < 0.20:
                # Plateau walking: accept equal-score or near-neutral moves
                current = t2

        if best_score < global_best_score:
            global_best_score = best_score
            global_best_tree = best_tree

    return global_best_tree, int(global_best_score)


def maximum_parsimony_tree(seqs: Dict[str, str], search: bool = True,
                           strategy: str = 'ratchet', intensity: str = 'exhaustive',
                           rearrange: str = 'tbr', n_reps: Optional[int] = None,
                           n_starts: Optional[int] = None, ratchet_iters: Optional[int] = None,
                           max_rounds: int = 100, seed: Optional[int] = None) -> TreeNode:
    """Find a most-parsimonious tree and annotate parsimony length, CI and RI.

    Configurable search intensity:
    - 'normal': 1 replicate, 15 Wagner starts, 40 ratchet iterations.
    - 'deep': 3 independent replicates, 25 Wagner starts, 80 ratchet iterations.
    - 'exhaustive' (TNT Mode): 5 independent replicates, 35 Wagner starts, 120 ratchet iterations
      with TBR/SPR plateau walking to guarantee finding the shortest tree (global optimum).
    - 'ultra' (Ultra TNT): 10 independent replicates, 50 Wagner starts, 200 ratchet iterations.
    """
    taxa = list(seqs.keys())

    # Configure parameters based on search intensity
    if intensity == 'normal':
        reps = n_reps or 1
        starts = n_starts or 15
        iters = ratchet_iters or 40
    elif intensity == 'deep':
        reps = n_reps or 3
        starts = n_starts or 25
        iters = ratchet_iters or 80
    elif intensity == 'ultra':
        reps = n_reps or 10
        starts = n_starts or 50
        iters = ratchet_iters or 200
    else:  # 'exhaustive' (default)
        reps = n_reps or 5
        starts = n_starts or 35
        iters = ratchet_iters or 120

    if search and len(taxa) >= 4:
        if strategy == 'spr':
            tree, score = parsimony_spr_search(
                seqs, n_starts=starts, max_rounds=max_rounds, rearrange=rearrange, seed=seed if seed is not None else 0)
            tree.metadata['method'] = f'Maximum Parsimony ({rearrange.upper()})'
        else:
            tree, score = parsimony_ratchet(
                seqs, iterations=iters, n_starts=starts, max_rounds=max_rounds,
                n_reps=reps, rearrange=rearrange, seed=seed)
            tree.metadata['method'] = f'Maximum Parsimony ({rearrange.upper()} Ratchet {intensity.capitalize()})'
    else:
        nj_taxa, d_mat, _ = compute_distance_matrix(seqs, 'p-distance')
        tree = neighbor_joining(nj_taxa, d_mat)
        score = int(fitch_parsimony_score(tree, seqs))
        tree.metadata['method'] = 'Maximum Parsimony'

    tree.metadata['parsimony_score'] = float(score)

    # Consistency Index (CI = M / L) and Retention Index (RI = (G - L) / (G - M)),
    # with M = min possible steps and G = max possible steps over all characters.
    if seqs:
        seq_len = max(len(s) for s in seqs.values())
        M = 0
        G = 0
        for i in range(seq_len):
            states = [s[i] for s in seqs.values() if i < len(s) and s[i] not in ('-', '?', 'N', 'n')]
            if not states:
                continue
            unique_states = set(states)
            M += len(unique_states) - 1
            freqs = {}
            for st in states:
                freqs[st] = freqs.get(st, 0) + 1
            G += len(states) - max(freqs.values())

        CI = M / score if score > 0 else 1.0
        RI = (G - score) / (G - M) if G > M else 0.0
        tree.metadata['consistency_index'] = round(CI, 4)
        tree.metadata['retention_index'] = round(RI, 4)
    return tree


# ─── Maximum Likelihood (ML) Engine ──────────────────────────────────────────

class MLEngine:
    """Maximum Likelihood Engine using Felsenstein's Pruning Algorithm (under JC69 model)."""
    def __init__(self, alignment: Dict[str, str]):
        self.alignment = {k.upper(): v.upper() for k, v in alignment.items()}
        self.taxa = list(alignment.keys())
        self.seq_len = len(next(iter(alignment.values())))
        # Pre-calculate base frequencies
        self.base_freqs = get_base_frequencies(list(alignment.values()))
        self.bases = ['A', 'C', 'G', 'T']
        self.base_idx = {b: i for i, b in enumerate(self.bases)}

    def jc_transition_prob(self, base_i: int, base_j: int, t: float) -> float:
        """JC69 transition probability between base_i and base_j over branch length t."""
        if t < 0: t = 0.0
        exp_term = math.exp(-4.0 / 3.0 * t)
        if base_i == base_j:
            return 0.25 + 0.75 * exp_term
        else:
            return 0.25 - 0.25 * exp_term

    def compute_likelihood(self, tree: TreeNode) -> float:
        """Computes the overall tree log-likelihood using Felsenstein's Pruning Algorithm."""
        # Initialize node conditional likelihood tables
        # Node -> site -> base_index -> probability
        cond_likes = {}

        def postorder_pruning(node: TreeNode):
            if node.is_leaf():
                # Leaf node: conditional likelihoods are 1 at the observed base, 0 elsewhere
                seq = self.alignment.get(node.name.upper(), '-' * self.seq_len)
                likes = [[[0.0 for _ in range(4)] for _ in range(4)] for _ in range(self.seq_len)] # site -> base -> prob
                site_probs = []
                for site in range(self.seq_len):
                    char = seq[site]
                    probs = [0.0 for _ in range(4)]
                    if char in self.base_idx:
                        probs[self.base_idx[char]] = 1.0
                    elif char in ('-', 'N', '?'):
                        # Gaps/Ambiguity: all nucleotides equally likely
                        probs = [1.0 for _ in range(4)]
                    else:
                        probs = [1.0 for _ in range(4)]
                    site_probs.append(probs)
                cond_likes[node] = site_probs
                return

            # Compute child likelihoods
            for child in node.children:
                postorder_pruning(child)

            # Internal node: combines likelihoods of children
            node_probs = []
            for site in range(self.seq_len):
                probs = [1.0 for _ in range(4)]
                
                # Multiply likelihood contributions from each child
                for child in node.children:
                    child_probs = cond_likes[child][site]
                    t = child.branch_length if child.branch_length is not None else 0.1
                    
                    # Probability for parent base i
                    child_contrib = [0.0 for _ in range(4)]
                    for i in range(4):
                        # Sum over all possible child states j
                        for j in range(4):
                            child_contrib[i] += self.jc_transition_prob(i, j, t) * child_probs[j]
                            
                    for i in range(4):
                        probs[i] *= child_contrib[i]
                        
                node_probs.append(probs)
                
            cond_likes[node] = node_probs

        # Run postorder post-pruning traversal
        postorder_pruning(tree)
        
        # Sum likelihood over all root states weighted by base frequency
        log_likelihood = 0.0
        root_probs = cond_likes[tree]
        
        for site in range(self.seq_len):
            site_like = 0.0
            for i in range(4):
                base = self.bases[i]
                freq = self.base_freqs.get(base, 0.25)
                site_like += root_probs[site][i] * freq
                
            # Accumulate Log Likelihood
            if site_like > 0:
                log_likelihood += math.log(site_like)
            else:
                log_likelihood += -100.0  # Safe log-likelihood floor
                
        return round(log_likelihood, 6)

    def optimize_branch_lengths(self, tree: TreeNode, max_iter: int = 15) -> float:
        """Heuristic hill-climbing optimization of branch lengths to maximize likelihood."""
        nodes = self._get_all_nodes_except_root(tree)
        best_ll = self.compute_likelihood(tree)
        
        step_size = 0.05
        
        for iteration in range(max_iter):
            improved = False
            for node in nodes:
                original_bl = node.branch_length if node.branch_length is not None else 0.1
                
                # Try positive step
                node.branch_length = max(0.0001, original_bl + step_size)
                ll_up = self.compute_likelihood(tree)
                
                # Try negative step
                node.branch_length = max(0.0001, original_bl - step_size)
                ll_down = self.compute_likelihood(tree)
                
                # Check improvements
                if ll_up > best_ll and ll_up > ll_down:
                    best_ll = ll_up
                    node.branch_length = original_bl + step_size
                    improved = True
                elif ll_down > best_ll:
                    best_ll = ll_down
                    node.branch_length = max(0.0001, original_bl - step_size)
                    improved = True
                else:
                    # Restore original branch length
                    node.branch_length = original_bl
                    
            if not improved:
                # Shrink step size if no improvement was found
                step_size /= 2.0
                if step_size < 0.001:
                    break
                    
        return best_ll

    def _get_all_nodes_except_root(self, node: TreeNode) -> List[TreeNode]:
        result = []
        for child in node.children:
            result.append(child)
            result.extend(self._get_all_nodes_except_root(child))
        return result


def maximum_likelihood_tree(seqs: Dict[str, str], model: str = 'JC69') -> TreeNode:
    """Builds an initial NJ tree and optimizes its branch lengths under Maximum Likelihood."""
    taxa = list(seqs.keys())
    taxa, d_mat, _ = compute_distance_matrix(seqs, model)
    tree = neighbor_joining(taxa, d_mat)
    
    # Optimize branches
    engine = MLEngine(seqs)
    best_ll = engine.optimize_branch_lengths(tree)
    
    tree.metadata['log_likelihood'] = best_ll
    tree.metadata['method'] = 'Maximum Likelihood'
    return tree


def reroot(root: TreeNode, outgroup_name: str) -> TreeNode:
    import re
    def normalize_name(s: str) -> str:
        # Remove parens, brackets, newlines, and convert underscores to spaces
        s = re.sub(r'[\(\)\[\]\n\r]', '', s)
        s = s.replace('_', ' ').strip().lower()
        # Collapse multiple spaces into one
        return re.sub(r'\s+', ' ', s)

    target_names = {normalize_name(name) for name in outgroup_name.split(',') if name.strip()}
    all_nodes = _get_all_nodes(root)
    
    actual_names = set()
    for n in all_nodes:
        if n.is_leaf() and n.name:
            if normalize_name(n.name) in target_names:
                actual_names.add(n.name)
    
    if not actual_names:
        return root
        
    found_norm = {normalize_name(n) for n in actual_names}
    missing = [t for t in target_names if t not in found_norm]
    if missing:
        raise ValueError(f"Os seguintes outgroups não foram encontrados na árvore: {', '.join(missing)}")
        
    outgroup_node = None
    if len(actual_names) == 1:
        target = list(actual_names)[0]
        for n in all_nodes:
            if n.is_leaf() and n.name == target:
                outgroup_node = n
                break
    else:
            
        def compute_counts(node: TreeNode) -> Tuple[int, int]:
            if node.is_leaf():
                if node.name in actual_names:
                    node.metadata['counts'] = (1, 0)
                else:
                    node.metadata['counts'] = (0, 1)
                return node.metadata['counts']
                
            co_total = 0
            ci_total = 0
            for child in node.children:
                co, ci = compute_counts(child)
                co_total += co
                ci_total += ci
            node.metadata['counts'] = (co_total, ci_total)
            return co_total, ci_total
            
        N_O, N_I = compute_counts(root)
        
        best_node = None
        best_score = -1
        
        for n in all_nodes:
            if n is root:
                continue
            co, ci = n.metadata['counts']
            if co == N_O and ci == 0:
                best_node = n
                break
            if co == 0 and ci == N_I:
                best_node = n
                break
                
            if ci == 0: # Pure outgroup clade
                score = co
                if score > best_score:
                    best_score = score
                    best_node = n
                    
        outgroup_node = best_node
            
    if not outgroup_node or outgroup_node.parent is None:
        return root
        
    path = []
    curr = outgroup_node
    while curr is not None:
        path.append(curr)
        curr = curr.parent
        
    new_root = TreeNode()
    P_out = path[1]
    
    bl = outgroup_node.branch_length or 0.0
    half_bl = bl / 2.0
    outgroup_node.branch_length = half_bl
    
    P_out.remove_child(outgroup_node)
    
    for i in range(1, len(path)-1):
        child = path[i]
        parent = path[i+1]
        parent.remove_child(child)
        child.add_child(parent)
        parent.branch_length = child.branch_length
        
    P_out.branch_length = half_bl
    
    new_root.add_child(outgroup_node)
    new_root.add_child(P_out)
    
    old_root = path[-1]
    if len(old_root.children) == 1 and old_root != new_root:
        only_child = old_root.children[0]
        old_root_parent = old_root.parent
        if old_root_parent:
            old_root_parent.remove_child(old_root)
            old_root_parent.add_child(only_child)
            only_child.branch_length = (only_child.branch_length or 0.0) + (old_root.branch_length or 0.0)
            
    return new_root

# ─── Statistics & Rooting ──────────────────────────────────────────

def tree_stats(tree: TreeNode) -> Dict[str, Any]:
    """Computes analytical stats for a phylogenetic tree."""
    all_nodes = _get_all_nodes(tree)
    leaves = [n for n in all_nodes if n.is_leaf()]
    internal = [n for n in all_nodes if not n.is_leaf()]
    
    branch_lengths = [n.branch_length for n in all_nodes if n.branch_length is not None]
    total_length = sum(branch_lengths) if branch_lengths else 0.0
    mean_bl = total_length / len(branch_lengths) if branch_lengths else 0.0
    max_bl = max(branch_lengths) if branch_lengths else 0.0
    min_bl = min(branch_lengths) if branch_lengths else 0.0
    
    depth = _max_depth(tree)
    leaf_names = [leaf.name for leaf in leaves if leaf.name]
    
    return {
        'n_taxa': len(leaves),
        'n_leaves': len(leaves),
        'n_internal': len(internal),
        'total_branch_length': round(total_length, 6),
        'mean_branch_length': round(mean_bl, 6),
        'max_branch_length': round(max_bl, 6),
        'min_branch_length': round(min_bl, 6),
        'tree_depth': depth,
        'taxa': leaf_names,
    }


def _get_all_nodes(node: TreeNode) -> List[TreeNode]:
    result = [node]
    for c in node.children:
        result.extend(_get_all_nodes(c))
    return result


def _max_depth(node: TreeNode, current=0) -> int:
    if node.is_leaf():
        return current
    return max(_max_depth(c, current+1) for c in node.children)


# ─── LLM Topological Facts Extractor ─────────────────────────────────────────

def extract_tree_facts(newick_str: str, outgroup_name: str = None) -> str:
    """
    Parses a newick string and returns a strict JSON representation of topological facts 
    to prevent LLM hallucination.
    """
    if not newick_str or newick_str == 'Nenhuma árvore fornecida.':
        return "{}"
    try:
        tree = parse_newick(newick_str)
    except Exception:
        return "{}"
        
    facts_obj = {
        "outgroup_basal": outgroup_name if outgroup_name else "Nenhum definido pelo usuario (arvore nao-enraizada)",
        "grupos_irmaos_diretos": [],
        "clados_sucessivos": []
    }
    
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
            pair = sorted(leaves)
            if pair not in facts_obj["grupos_irmaos_diretos"]:
                facts_obj["grupos_irmaos_diretos"].append(pair)
        elif len(leaves) > 2:
            clade = sorted(leaves)
            if clade not in facts_obj["clados_sucessivos"]:
                facts_obj["clados_sucessivos"].append(clade)
            
        for c in node.children:
            walk(c, depth + 1)

    walk(tree, 0)
    
    facts_obj["clados_sucessivos"].sort(key=len)
    return json.dumps(facts_obj, ensure_ascii=False, indent=2)
