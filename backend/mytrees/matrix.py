"""Leitura de matrizes (FASTA, PHYLIP, NEXUS, xread, CSV/TSV, tabela) e das
listas de nomes de caracteres.

Regras comuns a todos os formatos:
  * '?' = dado ausente, '-' = gap/inaplicável; '.' = ausente, exceto em NEXUS
    com MATCHCHAR, onde repete o estado do 1º táxon;
  * polimorfismos e incertezas ([01], {01}, (01), 0/1, 0&1) viram UM símbolo
    que representa o conjunto de estados, para não deslocar as colunas;
  * o nome do táxon é separado dos estados pelo nº de caracteres declarado
    ou, sem declaração, pelo nº que a maioria das linhas tem;
  * nomes repetidos, linhas ambíguas e tamanhos diferentes geram erro claro.
"""

import csv
import io
import re
from typing import Any, Dict, List, Optional, Tuple


class MatrixParseError(ValueError):
    """Erro de leitura com mensagem pronta para o usuário."""


Seqs = Dict[str, str]

_STATE_CHARS = frozenset('0123456789?-.ACGTURYKMSWBDHVNXacgturykmswbdhvnx')
_SEPARATORS = frozenset(' ,/&;')
_HEADER_WORDS = {'taxon', 'taxa', 'taxons', 'táxon', 'táxons', 'species', 'especie', 'espécie',
                 'especies', 'espécies', 'name', 'names', 'nome', 'nomes', 'otu', 'otus',
                 'terminal', 'terminais', 'terminals', 'character', 'characters',
                 'caractere', 'caracteres', 'id', 'sample', 'amostra'}
_TOKEN = re.compile(r"'(?:[^']|'')*'|\"[^\"]*\"|(?:[^\s\[\{\(]|[\[\{\(][^\]\}\)]*[\]\}\)])+")
_SPACES = str.maketrans({' ': ' ', ' ': ' ', ' ': ' '})


def clean_text(content: str) -> str:
    """Sem BOM, com quebras de linha '\\n' e espaços não separáveis comuns."""
    s = (content or '').replace('﻿', '').replace('\r\n', '\n').replace('\r', '\n')
    return s.translate(_SPACES)


def clean_name(name: str) -> str:
    name = (name or '').strip()
    if len(name) >= 2 and name[0] == name[-1] and name[0] in '\'"':
        name = name[1:-1].replace("''", "'")
    return ' '.join(name.split())


# ─── Polimorfismos ───────────────────────────────────────────────────────────
# Cada conjunto de estados recebe um caractere da área de uso privado do
# Unicode, e a coluna continua com um símbolo por táxon.

POLY_SETS: Dict[str, frozenset] = {}
_POLY_CHARS: Dict[frozenset, str] = {}


def poly_symbol(states: str) -> str:
    """Símbolo do conjunto de estados ('?' se houver ausente ou gap)."""
    found = set()
    for c in states:
        if c in _SEPARATORS:
            continue
        if c in '?-':
            return '?'
        found |= POLY_SETS.get(c) or {c.upper()}
    if not found:
        return '?'
    if len(found) == 1:
        return next(iter(found))
    key = frozenset(found)
    if key not in _POLY_CHARS:
        sym = chr(0xE000 + len(_POLY_CHARS))
        _POLY_CHARS[key] = sym
        POLY_SETS[sym] = key
    return _POLY_CHARS[key]


def cell_notation(sym: str) -> str:
    """Célula como o usuário escreve: polimorfismo volta a ser '[01]'."""
    states = POLY_SETS.get(sym)
    return '[' + ''.join(sorted(states)) + ']' if states else sym


def _is_poly_group(inner: str) -> bool:
    body = [c for c in inner if c not in _SEPARATORS]
    return (bool(body) and all(c in _STATE_CHARS for c in body) and len(body) <= 10
            and (any(c.isdigit() or c in '?-' for c in body) or len(body) <= 4))


def _state_token(tok: str, symbol_map: Optional[Dict[str, str]] = None) -> Optional[str]:
    """Estados de um token, ou None se o token não for feito de estados."""
    if not tok:
        return None
    if symbol_map:
        tok = ''.join(symbol_map.get(c, c) for c in tok)
    if tok[0] in '[{(' and tok[-1] in ']})':
        return poly_symbol(tok[1:-1]) if _is_poly_group(tok[1:-1]) else None
    out: List[str] = []
    i = 0
    while i < len(tok):
        c = tok[i]
        if c in '[{(':
            j = i + 1
            while j < len(tok) and tok[j] not in ']})':
                j += 1
            if j >= len(tok) or not _is_poly_group(tok[i + 1:j]):
                return None
            out.append(poly_symbol(tok[i + 1:j]))
            i = j + 1
        elif c in '/&':                        # 0/1, 0&1: alternativa ao estado anterior
            if not out or i + 1 >= len(tok) or tok[i + 1] not in _STATE_CHARS:
                return None
            out[-1] = poly_symbol(out[-1] + tok[i + 1])
            i += 2
        elif c in _STATE_CHARS:
            out.append(c)
            i += 1
        else:
            return None
    return ''.join(out)


def _states_of(tokens: List[str], name: str, fmt: str, symbol_map=None) -> str:
    out = []
    for t in tokens:
        st = _state_token(t, symbol_map)
        if st is None:
            raise MatrixParseError(f'Símbolo inválido "{t}" na linha de "{name}" ({fmt}).')
        out.append(st)
    return ''.join(out)


# ─── Separação de nome e estados ─────────────────────────────────────────────

def _tokens(line: str) -> List[str]:
    return _TOKEN.findall(line)


def _splits(tokens: List[str], symbol_map=None) -> List[Tuple[int, str]]:
    """Divisões possíveis da linha: (nº de tokens do nome, estados)."""
    out, suffix = [], ''
    for k in range(len(tokens) - 1, 0, -1):
        st = _state_token(tokens[k], symbol_map)
        if st is None:
            break
        suffix = st + suffix
        out.append((k, suffix))
    return out[::-1]


def _split_rows(lines: List[str], nchar: Optional[int] = None, symbol_map=None,
                fmt: str = 'tabela') -> List[Tuple[str, str]]:
    parsed = []
    for ln in lines:
        toks = _tokens(ln)
        if len(toks) >= 2:
            parsed.append((ln, toks, _splits(toks, symbol_map)))
    if not parsed:
        return []
    if nchar is None:
        votes: Dict[int, int] = {}
        for _, _, options in parsed:
            for size in {len(s) for _, s in options}:
                votes[size] = votes.get(size, 0) + 1
        if not votes:
            raise MatrixParseError(f'Não encontrei estados de caracteres nas linhas ({fmt}).')
        nchar = max(votes, key=lambda size: (votes[size], size))
    rows = []
    for ln, toks, options in parsed:
        match = next(((k, s) for k, s in options if len(s) == nchar), None)
        if match is None:
            raise MatrixParseError(
                f'A linha "{ln.strip()[:60]}…" não tem {nchar} caracteres como as demais ({fmt}). '
                'Confira se há estado faltando, sobrando ou separado do resto.')
        k, s = match
        rows.append((clean_name(' '.join(toks[:k])), s))
    return rows


def _finalize(rows: List[Tuple[str, str]], fmt: str, allow_continue: bool = False,
              nchar: Optional[int] = None, matchchar: Optional[str] = None) -> Seqs:
    """Junta blocos intercalados, resolve MATCHCHAR e '.', recusa nomes repetidos."""
    seqs: Seqs = {}
    for name, states in rows:
        if not name:
            continue
        if name in seqs:
            if not allow_continue or (nchar is not None and len(seqs[name]) >= nchar):
                raise MatrixParseError(f'O táxon "{name}" aparece mais de uma vez na matriz ({fmt}).')
            seqs[name] += states
        else:
            seqs[name] = states
    if matchchar and seqs:
        names = list(seqs)
        ref = seqs[names[0]]
        for n in names[1:]:
            seqs[n] = ''.join(ref[i] if c == matchchar and i < len(ref) else c
                              for i, c in enumerate(seqs[n]))
    return {n: s.replace('.', '?') for n, s in seqs.items()}


# ─── Formatos ────────────────────────────────────────────────────────────────

def parse_fasta(content: str) -> Seqs:
    rows, name, buf = [], None, []
    for line in clean_text(content).split('\n'):
        s = line.strip()
        if not s or s.startswith(';'):
            continue
        if s.startswith('>'):
            if name is not None:
                rows.append((name, ''.join(buf)))
            name, buf = clean_name(s[1:]), []
        elif name is not None:
            for tok in _tokens(s):
                st = _state_token(tok)
                if st is None:
                    raise MatrixParseError(f'Símbolo inválido "{tok}" na sequência de "{name}" (FASTA).')
                buf.append(st)
    if name is not None:
        rows.append((name, ''.join(buf)))
    return _finalize(rows, 'FASTA')


def parse_phylip_alignment(content: str) -> Seqs:
    """PHYLIP sequencial, intercalado, relaxado (nomes de qualquer tamanho) ou
    estrito (nome nas 10 primeiras colunas)."""
    lines = [l for l in clean_text(content).split('\n') if l.strip()]
    if not lines:
        return {}
    try:
        ntax, nchar = (int(x) for x in lines[0].split()[:2])
    except ValueError:
        return parse_fasta(content)
    data = lines[1:]

    if len(data) == ntax:
        try:
            rows = _split_rows(data, nchar, fmt='PHYLIP')
            if len(rows) == ntax:
                return _finalize(rows, 'PHYLIP', nchar=nchar)
        except MatrixParseError:
            pass
        strict = []
        for ln in data:
            st = _state_token(re.sub(r'\s+', '', ln[10:]))
            if st is None or len(st) != nchar:
                break
            strict.append((clean_name(ln[:10]), st))
        else:
            return _finalize(strict, 'PHYLIP estrito', nchar=nchar)

    # intercalado: 1º bloco com os nomes, os demais na mesma ordem
    names: List[str] = []
    seqs: Seqs = {}
    for ln in data[:ntax]:
        toks = _tokens(ln)
        options = _splits(toks)
        if not options:
            raise MatrixParseError(f'Não consegui separar o nome dos estados em "{ln.strip()[:60]}" (PHYLIP).')
        k, s = options[0]
        name = clean_name(' '.join(toks[:k]))
        names.append(name)
        seqs[name] = s
    i = 0
    for ln in data[ntax:]:
        toks = _tokens(ln)
        options = _splits(toks) if len(toks) > 1 else []
        name = clean_name(' '.join(toks[:options[0][0]])) if options else None
        if name in seqs:
            seqs[name] += options[0][1]
            continue
        st = _state_token(''.join(toks))
        if st is None:
            raise MatrixParseError(f'Linha inválida no bloco intercalado: "{ln.strip()[:60]}" (PHYLIP).')
        seqs[names[i % ntax]] += st
        i += 1
    if len(set(names)) != len(names):
        raise MatrixParseError('Há nomes de táxons repetidos no arquivo PHYLIP.')
    return {n: seqs[n].replace('.', '?') for n in names}


def _csv_rows(lines: List[str], delim: str) -> List[List[str]]:
    return list(csv.reader(io.StringIO('\n'.join(lines)), delimiter=delim))


def _detect_delimiter(lines: List[str]) -> Optional[str]:
    sample = lines[:20]
    best, best_score = None, 0
    for d in ('\t', ';', ','):
        try:
            counts = [len(r) for r in _csv_rows(sample, d)]
        except csv.Error:
            continue
        if not counts or max(counts) < 3:
            continue
        common = max(set(counts), key=counts.count)
        score = counts.count(common) * common
        if counts.count(common) >= max(2, len(counts) // 2) and score > best_score:
            best, best_score = d, score
    return best


def _parse_delimited(lines: List[str], delim: str) -> Seqs:
    table = _csv_rows(lines, delim)
    while table and not any(c.strip() for c in table[-1]):
        table.pop()
    # células vazias no fim da linha (comuns em exportações do Excel)
    table = [r[:max((i + 1 for i, c in enumerate(r) if c.strip()), default=0)] for r in table]
    fmt = {'\t': 'TSV', ';': 'CSV com ponto e vírgula', ',': 'CSV'}[delim]

    def row_states(cells):
        if len(cells) == 1:                    # sequência inteira numa célula
            return _state_token(re.sub(r'\s+', '', cells[0]))
        out = []
        for c in cells:
            st = _state_token(c.strip()) if c.strip() else '?'
            if st is None or len(st) != 1:
                return None
            out.append(st)
        return ''.join(out)

    rows = []
    for idx, r in enumerate(table):
        if not r:
            continue
        name = clean_name(r[0])
        st = row_states(r[1:])
        is_header = name.lower() in _HEADER_WORDS
        if st is None:
            if idx == 0 or is_header or not name:
                continue
            raise MatrixParseError(f'A linha do táxon "{name}" tem células que não são estados de caractere ({fmt}).')
        if idx == 0 and (is_header or st == '123456789'[:len(st)]):
            continue
        rows.append((name, st))
    sizes = {len(s) for _, s in rows}
    if len(sizes) > 1:
        common = max(sizes, key=lambda size: sum(1 for _, s in rows if len(s) == size))
        bad = [n for n, s in rows if len(s) != common][:5]
        raise MatrixParseError(f'Linhas com número de caracteres diferente de {common} ({fmt}): {", ".join(bad)}.')
    return _finalize(rows, fmt)


def parse_phylip_matrix(content: str) -> Tuple[List[str], List[List[float]]]:
    """Matriz de distâncias em PHYLIP (quadrada ou triangular) ou CSV/TSV."""
    lines = [l for l in clean_text(content).split('\n') if l.strip()]
    if not lines:
        return [], []

    def num(s):
        try:
            return float(s.replace(',', '.')) if s.strip() else None
        except ValueError:
            return None

    delim = _detect_delimiter(lines)
    if delim:
        table = [[c.strip() for c in r] for r in _csv_rows(lines, delim)]
        if table and (table[0][0] == '' or all(num(c) is None for c in table[0][1:] if c)):
            table = table[1:]                  # cabeçalho com os nomes
        taxa = [clean_name(r[0]) for r in table]
        rows = [[num(c) for c in r[1:] if c != ''] for r in table]
    else:
        start = 1 if re.fullmatch(r'\s*\d+\s*', lines[0]) else 0
        taxa, rows = [], []
        for ln in lines[start:]:
            toks = ln.split()
            k = len(toks)
            while k > 0 and num(toks[k - 1]) is not None:
                k -= 1
            k = max(k, 1)
            taxa.append(clean_name(' '.join(toks[:k])))
            rows.append([num(t) for t in toks[k:]])
    n = len(taxa)
    if len(set(taxa)) != n:
        raise MatrixParseError('Há nomes de táxons repetidos na matriz de distâncias.')
    sizes = [len(r) for r in rows]
    if all(size == n for size in sizes):
        return taxa, [[float(v) for v in r] for r in rows]
    M = [[0.0] * n for _ in range(n)]
    if all(size == i for i, size in enumerate(sizes)) or all(size == i + 1 for i, size in enumerate(sizes)):
        for i, r in enumerate(rows):           # triangular inferior
            for j, v in enumerate(r[:i]):
                M[i][j] = M[j][i] = float(v)
    elif all(size == n - i for i, size in enumerate(sizes)) or all(size == n - i - 1 for i, size in enumerate(sizes)):
        for i, r in enumerate(rows):           # triangular superior
            offset = i if len(r) == n - i else i + 1
            for k, v in enumerate(r):
                if offset + k != i:
                    M[i][offset + k] = M[offset + k][i] = float(v)
    else:
        raise MatrixParseError('A matriz de distâncias não é quadrada nem triangular: confira se algum valor está faltando.')
    return taxa, M


def _strip_nexus_comments(text: str) -> str:
    out, depth, quoted = [], 0, False
    for c in text:
        if c == "'" and depth == 0:
            quoted = not quoted
        if not quoted and c == '[':
            depth += 1
        elif not quoted and c == ']' and depth:
            depth -= 1
        elif depth == 0:
            out.append(c)
    return ''.join(out)


def parse_nexus(content: str) -> Seqs:
    """Bloco DATA/CHARACTERS: nomes com ou sem aspas, sequencial ou intercalado,
    MISSING/GAP/MATCHCHAR próprios."""
    text = _strip_nexus_comments(clean_text(content))
    dims = re.search(r'\bDIMENSIONS\b([^;]*);', text, re.IGNORECASE)
    m = re.search(r'NCHAR\s*=\s*(\d+)', dims.group(1), re.IGNORECASE) if dims else None
    nchar = int(m.group(1)) if m else None
    fmt = re.search(r'\bFORMAT\b([^;]*);', text, re.IGNORECASE)
    fmt = fmt.group(1) if fmt else ''

    def option(key):
        m = re.search(key + r'\s*=\s*(?:"([^"]+)"|(\S))', fmt, re.IGNORECASE)
        return (m.group(1) or m.group(2)) if m else None

    missing, gap, matchchar = option('MISSING'), option('GAP'), option('MATCHCHAR')
    smap = {}
    if missing and missing != '?':
        smap[missing] = smap[missing.lower()] = '?'
    if gap and gap != '-':
        smap[gap] = '-'
    block = re.search(r'\bMATRIX\b(.*?);', text, re.IGNORECASE | re.DOTALL)
    if not block:
        return {}
    lines = [l for l in block.group(1).split('\n') if l.strip()]
    interleave = re.search(r'\bINTERLEAVE\b(?!\s*=\s*NO)', fmt, re.IGNORECASE)

    if interleave or all(_tokens(l)[0][0] in '\'"' for l in lines):
        rows = []
        for l in lines:
            toks = _tokens(l)
            name = clean_name(toks[0])
            rows.append((name, _states_of(toks[1:], name, 'NEXUS', smap)))
    else:
        rows = _split_rows(lines, nchar, smap, fmt='NEXUS')
    if matchchar == '.':                       # '.' deixa de significar ausente
        rows = [(n, s.replace('.', '\x00')) for n, s in rows]
        matchchar = '\x00'
    return _finalize(rows, 'NEXUS', allow_continue=True, nchar=nchar, matchchar=matchchar)


def parse_xread(content: str) -> Seqs:
    """xread: título opcional entre aspas, 'NCHAR NTAX', linhas 'nome estados'
    e blocos &[...] intercalados."""
    text = clean_text(content)
    m = re.search(r'\bxread\b', text, re.IGNORECASE)
    if not m:
        return {}
    rest = re.sub(r"^\s*'[^']*'", ' ', text[m.end():], count=1)
    dims = re.search(r'^\s*(\d+)\s+(\d+)', rest)
    if not dims:
        raise MatrixParseError('Não encontrei a linha "nº de caracteres  nº de táxons" após xread.')
    nchar, ntax = int(dims.group(1)), int(dims.group(2))
    body = rest[dims.end():]
    end = re.search(r'^\s*;', body, re.MULTILINE)
    rows = []
    for line in (body[:end.start()] if end else body).split('\n'):
        last = ';' in line
        s = line.split(';')[0].strip()
        if s and not s.startswith('&'):
            toks = _tokens(s)
            name = clean_name(toks[0])
            rows.append((name, _states_of(toks[1:], name, 'xread')))
        if last:
            break
    seqs = _finalize(rows, 'xread', allow_continue=True, nchar=nchar)
    if len(seqs) != ntax:
        raise MatrixParseError(f'O arquivo xread declara {ntax} táxons, mas encontrei {len(seqs)}.')
    return seqs


def parse_character_matrix(content: str) -> Seqs:
    """Tabela de caracteres separada por vírgula, ponto e vírgula, tab ou espaços."""
    lines = [l for l in clean_text(content).split('\n')
             if l.strip() and not l.strip().startswith(('#', '//', '/*', '!'))]
    if not lines:
        return {}
    delim = _detect_delimiter(lines)
    if delim:
        return _parse_delimited(lines, delim)
    first = _tokens(lines[0])
    if first and clean_name(first[0]).lower() in _HEADER_WORDS:
        # "Taxa 01 02 03": números com 2+ dígitos não são estados
        if not _splits(first) or any(len(t) > 1 for t in first[1:]):
            lines = lines[1:]
    return _finalize(_split_rows(lines, None, fmt='tabela'), 'tabela')


def parse_alignment_auto(content: str) -> Seqs:
    """Reconhece o formato e lê a matriz."""
    s = clean_text(content).strip()
    if not s:
        return {}
    if s.startswith('>'):
        return parse_fasta(s)
    if re.search(r'\bxread\b', s, re.IGNORECASE):
        return parse_xread(s)
    if s.upper().startswith('#NEXUS') or re.search(r'\bMATRIX\b', s, re.IGNORECASE):
        return parse_nexus(s)
    first = s.split('\n')[0].split()
    if len(first) == 2 and all(t.isdecimal() for t in first):
        return parse_phylip_alignment(s)
    return parse_character_matrix(s)


# ─── Nomes dos caracteres e dos estados ──────────────────────────────────────

CharLabels = List[Dict[str, Any]]


def state_index(sym: str) -> int:
    """Posição do rótulo do estado: 0–9, depois A=10, B=11, ..."""
    if sym.isdigit():
        return int(sym)
    if sym.isalpha() and len(sym) == 1:
        return 10 + ord(sym.upper()) - ord('A')
    return -1


def _label(tok: str) -> str:
    return clean_name(tok).replace('_', ' ')


def _as_list(chars: Dict[int, Dict[str, Any]]) -> CharLabels:
    if not chars:
        return []
    return [chars.get(i, {'name': '', 'states': []}) for i in range(max(chars) + 1)]


def _parse_nexus_labels(text: str) -> CharLabels:
    text = _strip_nexus_comments(text)
    chars: Dict[int, Dict[str, Any]] = {}

    def entry(i):
        return chars.setdefault(i, {'name': '', 'states': []})

    def tokens(s):
        return re.findall(r"'(?:[^']|'')*'|\"[^\"]*\"|[,/]|[^\s,/;]+", s)

    m = re.search(r'\bCHARSTATELABELS\b(.*?);', text, re.IGNORECASE | re.DOTALL)
    if m:
        toks = tokens(m.group(1))
        i = 0
        while i < len(toks):
            if not toks[i].isdigit():
                i += 1
                continue
            e = entry(int(toks[i]) - 1)
            i += 1
            if i < len(toks) and toks[i] not in (',', '/'):
                e['name'] = _label(toks[i])
                i += 1
            if i < len(toks) and toks[i] == '/':
                i += 1
                while i < len(toks) and toks[i] != ',':
                    e['states'].append(_label(toks[i]))
                    i += 1
            if i < len(toks) and toks[i] == ',':
                i += 1
    m = re.search(r'\bCHARLABELS\b(.*?);', text, re.IGNORECASE | re.DOTALL)
    if m:
        for k, t in enumerate(tokens(m.group(1))):
            entry(k)['name'] = entry(k)['name'] or _label(t)
    m = re.search(r'\bSTATELABELS\b(.*?);', text, re.IGNORECASE | re.DOTALL)
    if m:
        toks = tokens(m.group(1))
        i = 0
        while i < len(toks):
            if toks[i].isdigit():
                e = entry(int(toks[i]) - 1)
                i += 1
                labels = []
                while i < len(toks) and toks[i] != ',':
                    labels.append(_label(toks[i]))
                    i += 1
                if labels and not e['states']:
                    e['states'] = labels
            i += 1
    return _as_list(chars)


def _parse_cnames(text: str) -> CharLabels:
    """Bloco cnames de um arquivo xread: {número nome estado0 estado1 ...;"""
    m = re.search(r'\bcnames\b(.*?)(?:^\s*;|\Z)', text, re.IGNORECASE | re.DOTALL | re.MULTILINE)
    if not m:
        return []
    chars: Dict[int, Dict[str, Any]] = {}
    last = -1
    for em in re.finditer(r'\{\s*(\d+|\+)\s+([^;]*);', m.group(1)):
        idx = last + 1 if em.group(1) == '+' else int(em.group(1))
        last = idx
        toks = em.group(2).split()
        if toks:
            chars[idx] = {'name': toks[0].replace('_', ' '), 'states': [t.replace('_', ' ') for t in toks[1:]]}
    return _as_list(chars)


_PLAIN_LINE = re.compile(r'\s*(?:car[aá]c?t?er(?:e)?|char(?:acter)?|ch|c)?\.?\s*(\d+)\s*[\.\):\-–—]?\s+(.+)$',
                         re.IGNORECASE)


def _parse_plain_list(text: str) -> CharLabels:
    """Uma linha por caractere, por exemplo:
        1. Asa: (0) ausente; (1) presente
        2 Cor do corpo: 0 = preta, 1 = amarela, 2 = vermelha
    Os estados são procurados em sequência (0, 1, 2...), para que números
    dentro do nome de um estado ("2 pares de cerdas") não confundam."""
    chars: Dict[int, Dict[str, Any]] = {}
    for line in text.split('\n'):
        m = _PLAIN_LINE.match(line)
        if not m:
            continue
        num, rest = int(m.group(1)), m.group(2).strip()

        def marker(k, start, strict=False):
            # strict: o estado vem depois de ';' ou ',' ("0 1 par; 1 2 pares")
            before = r'(?:[;,]\s*)' if strict else r'(?:^|(?<=[\s:;,\-–—]))'
            return re.compile(before + r'\(?' + str(k) + r'\)?\s*[=:\-–—.)]?\s+').search(rest, start)

        cur = marker(0, 0)
        if cur is None:
            chars[num - 1] = {'name': rest.strip(' :-–—.'), 'states': []}
            continue
        name = rest[:cur.start()].strip(' :-–—.;,')
        strict = marker(1, cur.end(), strict=True) is not None
        states, k = [], 0
        while cur is not None:
            nxt = marker(k + 1, cur.end(), strict=strict)
            states.append(rest[cur.end():nxt.start() if nxt else len(rest)].strip(' ;,.'))
            cur, k = nxt, k + 1
        chars[num - 1] = {'name': name, 'states': states}
    return _as_list(chars)


def parse_character_labels(content: str, allow_plain: bool = False) -> CharLabels:
    """[{'name', 'states'}] na ordem dos caracteres, lidos de NEXUS
    (CHARSTATELABELS, CHARLABELS, STATELABELS), de xread (cnames) ou, com
    `allow_plain`, de uma lista em texto livre."""
    text = clean_text(content)
    if not text.strip():
        return []
    if re.search(r'\b(CHARSTATELABELS|CHARLABELS|STATELABELS)\b', text, re.IGNORECASE):
        out = _parse_nexus_labels(text)
        if out:
            return out
    if re.search(r'\bcnames\b', text, re.IGNORECASE):
        out = _parse_cnames(text)
        if out:
            return out
    out = _parse_csv_header(text)
    if out:
        return out
    return _parse_plain_list(text) if allow_plain else []


def _parse_csv_header(text: str) -> CharLabels:
    """Nomes dos caracteres no cabeçalho de uma matriz CSV/TSV ("Táxon,Asa,Cor
    do corpo,..."). Cabeçalhos só com números (1, 2, 01, 02...) não são nomes."""
    lines = [ln for ln in text.splitlines() if ln.strip()]
    if len(lines) < 3 or lines[0].lstrip().startswith(('>', '#')):
        return []
    delim = _detect_delimiter(lines)
    if delim is None:
        return []
    try:
        table = _csv_rows(lines[:3], delim)
    except csv.Error:
        return []
    head, first = table[0], table[1]
    names = [c.strip() for c in head[1:]]
    while names and not names[-1]:
        names.pop()
    if len(names) < 2 or all(re.fullmatch(r'\d+', n) for n in names if n):
        return []
    # a 1ª linha de dados precisa ser uma linha de estados (cabeçalho de fato)
    cells = [c.strip() for c in first[1:len(names) + 1]]
    if len(cells) != len(names) or any(c and _state_token(c) is None for c in cells):
        return []
    return [{'name': n, 'states': []} for n in names]
