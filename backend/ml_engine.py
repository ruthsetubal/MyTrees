"""
ml_engine.py — Máxima Verossimilhança (ML) em Python puro (sem numpy)
=====================================================================

Segue o que fazem PhyML, IQ-TREE e RAxML-NG, em escala menor:

* Modelos de nucleotídeos da família GTR: JC69, K2P, F84, TN93 e GTR
  (frequências empíricas quando o modelo as usa). P(t) por decomposição
  espectral da matriz simétrica  Π^½ Q Π^-½  (Jacobi).
* Dados morfológicos: Mk (Lewis 2001); Mkv com correção de averiguação
  (+ASC) quando a matriz não tem caracteres constantes, como é o comum.
* Variação de taxa entre sítios +G4: gama discreta com 4 categorias de
  média igual (Yang 1994), α estimado.
* Algoritmo de poda de Felsenstein com padrões de sítio comprimidos,
  reescalonamento contra underflow e verossimilhanças parciais direcionais.
* Comprimentos de ramo por Newton–Raphson (derivadas analíticas na base
  espectral); parâmetros do modelo por Brent em escala log.
* Busca de topologia por NNI a partir de BIONJ (como o PhyML), aplicando
  várias trocas compatíveis por rodada (como o IQ-TREE).
* Suporte SH-aLRT (Guindon et al. 2010) com réplicas RELL, no mesmo
  formato do IQ-TREE (porcentagem).
* lnL, AIC, AICc e BIC (k = ramos + parâmetros livres do modelo).
"""

import math
import random
import sys
import time
from operator import mul
from typing import Any, Dict, List, Optional, Tuple

SCALE_EXP = 256
SCALE = 2.0 ** SCALE_EXP
SCALE_INV = 2.0 ** -SCALE_EXP
LOG_SCALE = SCALE_EXP * math.log(2.0)
MIN_BL = 1e-6
MAX_BL = 10.0
DNA_STATES = 'ACGT'
TS_PAIRS = {(0, 2), (1, 3)}          # A↔G, C↔T


# ─── Álgebra ─────────────────────────────────────────────────────────────────

def _jacobi_eigen(A: List[List[float]], max_sweeps: int = 100):
    """Autovalores/autovetores de uma matriz simétrica (método de Jacobi).
    Devolve (lam, V) com A = V diag(lam) Vᵀ (colunas de V = autovetores)."""
    n = len(A)
    a = [row[:] for row in A]
    V = [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
    for _ in range(max_sweeps):
        off = sum(a[i][j] * a[i][j] for i in range(n) for j in range(i + 1, n))
        if off < 1e-30:
            break
        for p in range(n - 1):
            for q in range(p + 1, n):
                apq = a[p][q]
                if abs(apq) < 1e-300:
                    continue
                theta = (a[q][q] - a[p][p]) / (2.0 * apq)
                t = (1.0 if theta >= 0 else -1.0) / (abs(theta) + math.sqrt(theta * theta + 1.0))
                c = 1.0 / math.sqrt(t * t + 1.0)
                s = t * c
                for k in range(n):
                    akp, akq = a[k][p], a[k][q]
                    a[k][p] = c * akp - s * akq
                    a[k][q] = s * akp + c * akq
                for k in range(n):
                    apk, aqk = a[p][k], a[q][k]
                    a[p][k] = c * apk - s * aqk
                    a[q][k] = s * apk + c * aqk
                for k in range(n):
                    vkp, vkq = V[k][p], V[k][q]
                    V[k][p] = c * vkp - s * vkq
                    V[k][q] = s * vkp + c * vkq
    return [a[i][i] for i in range(n)], V


def _gammp(a: float, x: float) -> float:
    """Função gama incompleta inferior regularizada P(a, x)."""
    if x <= 0.0:
        return 0.0
    gln = math.lgamma(a)
    if x < a + 1.0:
        ap, s = a, 1.0 / a
        d = s
        for _ in range(10000):
            ap += 1.0
            d *= x / ap
            s += d
            if abs(d) < abs(s) * 1e-16:
                break
        return min(1.0, s * math.exp(-x + a * math.log(x) - gln))
    b = x + 1.0 - a
    c = 1.0 / 1e-300
    d = 1.0 / b
    h = d
    for i in range(1, 10000):
        an = -i * (i - a)
        b += 2.0
        d = an * d + b
        if abs(d) < 1e-300:
            d = 1e-300
        c = b + an / c
        if abs(c) < 1e-300:
            c = 1e-300
        d = 1.0 / d
        de = d * c
        h *= de
        if abs(de - 1.0) < 1e-16:
            break
    return max(0.0, 1.0 - math.exp(-x + a * math.log(x) - gln) * h)


def _gamma_quantile(a: float, p: float) -> float:
    """x tal que P(a, x) = p (bisseção; usado só para os limites das categorias)."""
    hi = max(1.0, a)
    while _gammp(a, hi) < p:
        hi *= 2.0
        if hi > 1e8:
            break
    lo = 0.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if _gammp(a, mid) < p:
            lo = mid
        else:
            hi = mid
        if hi - lo < 1e-14 * max(1.0, hi):
            break
    return 0.5 * (lo + hi)


def discrete_gamma_rates(alpha: float, ncat: int = 4) -> List[float]:
    """Taxas médias das categorias da gama discreta (Yang 1994), média 1."""
    if ncat <= 1:
        return [1.0]
    cuts = [_gamma_quantile(alpha, k / ncat) for k in range(1, ncat)]
    cum = [0.0] + [_gammp(alpha + 1.0, x) for x in cuts] + [1.0]
    rates = [ncat * (cum[k + 1] - cum[k]) for k in range(ncat)]
    mean = sum(rates) / ncat
    return [max(r / mean, 1e-12) for r in rates]


def _brent_min(f, a: float, b: float, x0: float, tol: float = 1e-3, max_iter: int = 40):
    """Minimiza f em [a, b] pelo método de Brent, começando em x0."""
    golden = 0.3819660112501051
    x = w = v = min(max(x0, a + 1e-9), b - 1e-9)
    fx = fw = fv = f(x)
    d = e = 0.0
    for _ in range(max_iter):
        m = 0.5 * (a + b)
        tol1 = tol
        tol2 = 2.0 * tol1
        if abs(x - m) <= tol2 - 0.5 * (b - a):
            break
        use_golden = True
        if abs(e) > tol1:
            r = (x - w) * (fx - fv)
            q = (x - v) * (fx - fw)
            p = (x - v) * q - (x - w) * r
            q = 2.0 * (q - r)
            if q > 0:
                p = -p
            q = abs(q)
            etemp, e = e, d
            if not (abs(p) >= abs(0.5 * q * etemp) or p <= q * (a - x) or p >= q * (b - x)):
                d = p / q
                u = x + d
                if u - a < tol2 or b - u < tol2:
                    d = tol1 if m >= x else -tol1
                use_golden = False
        if use_golden:
            e = (a - x) if x >= m else (b - x)
            d = golden * e
        u = x + d if abs(d) >= tol1 else x + (tol1 if d >= 0 else -tol1)
        fu = f(u)
        if fu <= fx:
            if u >= x:
                a = x
            else:
                b = x
            v, w, x = w, x, u
            fv, fw, fx = fw, fx, fu
        else:
            if u < x:
                a = u
            else:
                b = u
            if fu <= fw or w == x:
                v, w = w, u
                fv, fw = fw, fu
            elif fu <= fv or v == x or v == w:
                v, fv = u, fu
    return x, fx


def _mv(row, planes):
    """Combinação linear Σ_j row[j]·planes[j] (planes = listas por padrão)."""
    K = len(planes)
    if K == 4:
        r0, r1, r2, r3 = row
        p0, p1, p2, p3 = planes
        return [r0 * a + r1 * b + r2 * c + r3 * d for a, b, c, d in zip(p0, p1, p2, p3)]
    if K == 2:
        r0, r1 = row
        return [r0 * a + r1 * b for a, b in zip(planes[0], planes[1])]
    acc = [row[0] * x for x in planes[0]]
    for j in range(1, K):
        r = row[j]
        if r:
            acc = [s + r * x for s, x in zip(acc, planes[j])]
    return acc


# ─── Modelo de substituição ──────────────────────────────────────────────────

class SubstModel:
    """Modelo reversível no tempo  Q = S·Π  (S simétrica), normalizado para
    1 substituição esperada por sítio por unidade de comprimento de ramo."""

    def __init__(self, name: str, K: int, freqs: List[float], ncat: int = 1):
        self.name = name                     # JC69, K2P, F84, TN93, GTR, MK
        self.K = K
        self.freqs = self._clean_freqs(freqs, K)
        self.ncat = ncat
        self.alpha = 1.0 if ncat > 1 else None
        self.params: Dict[str, float] = {}
        if name == 'K2P':
            self.params = {'kappa': 2.0}
        elif name == 'F84':
            self.params = {'kappa': 1.0}
        elif name == 'TN93':
            self.params = {'kappa1': 2.0, 'kappa2': 2.0}
        elif name == 'GTR':
            self.params = {'AC': 1.0, 'AG': 2.0, 'AT': 1.0, 'CG': 1.0, 'CT': 2.0}
        self.update()

    @staticmethod
    def _clean_freqs(freqs, K):
        f = [max(float(x), 1e-6) for x in (freqs or [1.0 / K] * K)]
        s = sum(f)
        return [x / s for x in f]

    def free_params(self) -> int:
        k = {'JC69': 0, 'K2P': 1, 'F84': 4, 'TN93': 5, 'GTR': 8, 'MK': 0}.get(self.name, 0)
        return k + (1 if self.ncat > 1 else 0)

    def label(self, asc: bool = False) -> str:
        base = {'MK': 'Mkv' if asc else 'Mk'}.get(self.name, self.name)
        return base + ('+G4' if self.ncat > 1 else '')

    def _exchange(self) -> List[List[float]]:
        K = self.K
        S = [[1.0] * K for _ in range(K)]
        if self.K == 4:
            p = self.params
            piA, piC, piG, piT = self.freqs
            if self.name == 'K2P':
                ts, tv = p['kappa'], 1.0
                S = [[0, tv, ts, tv], [tv, 0, tv, ts], [ts, tv, 0, tv], [tv, ts, tv, 0]]
            elif self.name == 'F84':
                piR, piY = piA + piG, piC + piT
                ag, ct = 1.0 + p['kappa'] / piR, 1.0 + p['kappa'] / piY
                S = [[0, 1, ag, 1], [1, 0, 1, ct], [ag, 1, 0, 1], [1, ct, 1, 0]]
            elif self.name == 'TN93':
                ag, ct = p['kappa1'], p['kappa2']
                S = [[0, 1, ag, 1], [1, 0, 1, ct], [ag, 1, 0, 1], [1, ct, 1, 0]]
            elif self.name == 'GTR':
                ac, ag, at, cg, ct = p['AC'], p['AG'], p['AT'], p['CG'], p['CT']
                S = [[0, ac, ag, at], [ac, 0, cg, ct], [ag, cg, 0, 1.0], [at, ct, 1.0, 0]]
        return [[float(x) for x in row] for row in S]

    def update(self):
        K, pi = self.K, self.freqs
        S = self._exchange()
        Q = [[S[i][j] * pi[j] if i != j else 0.0 for j in range(K)] for i in range(K)]
        for i in range(K):
            Q[i][i] = -sum(Q[i][j] for j in range(K) if j != i)
        mu = -sum(pi[i] * Q[i][i] for i in range(K))
        Q = [[x / mu for x in row] for row in Q]
        sq = [math.sqrt(p) for p in pi]
        B = [[sq[i] * Q[i][j] / sq[j] for j in range(K)] for i in range(K)]
        for i in range(K):                              # simetriza (erro numérico)
            for j in range(i + 1, K):
                m = 0.5 * (B[i][j] + B[j][i])
                B[i][j] = B[j][i] = m
        lam, U = _jacobi_eigen(B)
        self.lam = [min(0.0, l) for l in lam]
        # P(t) = V diag(e^{λt}) W ;  V = Π^-½ U ,  W = Uᵀ Π^½
        self.V = [[U[i][k] / sq[i] for k in range(K)] for i in range(K)]
        self.W = [[U[j][k] * sq[j] for j in range(K)] for k in range(K)]
        # vetores usados na verossimilhança de um ramo:  Σ_i π_i A_i V_ik
        self.VL = [[pi[i] * self.V[i][k] for i in range(K)] for k in range(K)]
        if self.ncat > 1:
            if getattr(self, '_rates_alpha', None) != self.alpha:
                self._rates = discrete_gamma_rates(self.alpha, self.ncat)
                self._rates_alpha = self.alpha
            self.rates = self._rates
        else:
            self.rates = [1.0]

    def pmat(self, t: float) -> List[List[float]]:
        K, V, W = self.K, self.V, self.W
        E = [math.exp(l * t) for l in self.lam]
        P = []
        for i in range(K):
            Vi = V[i]
            row = []
            for j in range(K):
                s = 0.0
                for k in range(K):
                    s += Vi[k] * E[k] * W[k][j]
                row.append(s if s > 0.0 else 0.0)
            P.append(row)
        return P


# ─── Dados ───────────────────────────────────────────────────────────────────

class PatternData:
    """Padrões de sítio comprimidos e vetores das folhas."""

    def __init__(self, seqs: Dict[str, str], taxa: List[str]):
        import mytrees as _mt
        self.taxa = taxa
        n = len(taxa)
        L = max((len(seqs[t]) for t in taxa), default=0)
        rows = [seqs[t].upper().ljust(L, '-')[:L] for t in taxa]
        self.nucleotide = _mt.looks_nucleotide(rows)
        cells = [[_mt._fitch_state_set(r[j], self.nucleotide) for j in range(L)] for r in rows]
        if self.nucleotide:
            states = list(DNA_STATES)
        else:
            sym = set()
            for r in cells:
                for st in r:
                    if st:
                        sym |= st
            states = sorted(sym, key=lambda c: (not c.isdigit(), c))
            if len(states) < 2:
                states = (states + ['0', '1'])[:2] if states else ['0', '1']
        self.states = states
        K = self.K = len(states)
        sidx = {s: i for i, s in enumerate(states)}
        allset = frozenset(range(K))

        def code(st):
            if st is None:
                return allset
            return frozenset(sidx[c] for c in st if c in sidx) or allset

        patterns: Dict[tuple, int] = {}
        order: List[tuple] = []
        for j in range(L):
            col = tuple(code(cells[i][j]) for i in range(n))
            if col in patterns:
                patterns[col] += 1
            else:
                patterns[col] = 1
                order.append(col)
        self.nsites = L
        self.weights = [patterns[c] for c in order]
        self.npat_real = len(order)
        # Mkv: sem nenhum caractere constante, aplica a correção de averiguação
        has_constant = any(frozenset.intersection(*col) for col in order) if order else True
        self.asc = (not self.nucleotide) and not has_constant
        if self.asc:
            for s in range(K):
                order.append(tuple(frozenset((s,)) for _ in range(n)))
        self.npat = len(order)
        self.tips = []
        for i in range(n):
            planes = [[1.0 if k in col[i] else 0.0 for col in order] for k in range(K)]
            self.tips.append(planes)
        # frequências empíricas (contagens fracionárias dos ambíguos)
        cnt = [0.0] * K
        for col, w in zip(order[:self.npat_real], self.weights):
            for st in col:
                if len(st) < K:
                    for k in st:
                        cnt[k] += w / len(st)
        tot = sum(cnt)
        self.empirical_freqs = [c / tot for c in cnt] if tot > 0 else [1.0 / K] * K


# ─── Motor de verossimilhança numa árvore não enraizada ──────────────────────

class LikelihoodTree:
    """Árvore não enraizada (adj, comprimentos) + modelo + dados."""

    def __init__(self, data: PatternData, model: SubstModel, adj, length):
        self.data, self.model = data, model
        self.adj, self.length = adj, length
        self.n = len(data.taxa)
        self.memo: Dict[Tuple[int, int], Any] = {}
        C = model.ncat
        self.tip_partials = [([tips] * C, None) for tips in data.tips]
        self.n_eval = 0
        if sys.getrecursionlimit() < 10000:
            sys.setrecursionlimit(10000)

    # ── utilidades ──
    def L(self, a, b):
        return self.length[(a, b) if a < b else (b, a)]

    def setL(self, a, b, t):
        self.length[(a, b) if a < b else (b, a)] = min(MAX_BL, max(MIN_BL, t))

    def invalidate(self):
        self.memo.clear()

    # ── parciais ──
    def _combine(self, A, tA, B, tB):
        m = self.model
        pa, sa = A
        pb, sb = B
        K = m.K
        out = []
        for c, r in enumerate(m.rates):
            PA, PB = m.pmat(tA * r), m.pmat(tB * r)
            Ac, Bc = pa[c], pb[c]
            if K == 4:
                a0, a1, a2, a3 = Ac
                b0, b1, b2, b3 = Bc
                planes = []
                for i in range(4):
                    p0, p1, p2, p3 = PA[i]
                    q0, q1, q2, q3 = PB[i]
                    planes.append([(p0 * x0 + p1 * x1 + p2 * x2 + p3 * x3) *
                                   (q0 * y0 + q1 * y1 + q2 * y2 + q3 * y3)
                                   for x0, x1, x2, x3, y0, y1, y2, y3
                                   in zip(a0, a1, a2, a3, b0, b1, b2, b3)])
            else:
                planes = [[x * y for x, y in zip(_mv(PA[i], Ac), _mv(PB[i], Bc))] for i in range(K)]
            out.append(planes)
        if sa is None and sb is None:
            scale = None
        elif sa is None:
            scale = list(sb)
        elif sb is None:
            scale = list(sa)
        else:
            scale = [x + y for x, y in zip(sa, sb)]
        flat = [pl for planes in out for pl in planes]
        mx = list(map(max, *flat)) if len(flat) > 1 else list(flat[0])
        if min(mx) < SCALE_INV:
            if scale is None:
                scale = [0] * len(mx)
            for p, v in enumerate(mx):
                if 0.0 < v < SCALE_INV:
                    for pl in flat:
                        pl[p] *= SCALE
                    scale[p] += 1
        return (out, scale)

    def cl(self, v, u):
        """Verossimilhança parcial do lado de v quando o ramo v–u é cortado."""
        key = (v, u)
        r = self.memo.get(key)
        if r is not None:
            return r
        if v < self.n:
            r = self.tip_partials[v]
        else:
            w1, w2 = [w for w in self.adj[v] if w != u]
            r = self._combine(self.cl(w1, v), self.L(v, w1), self.cl(w2, v), self.L(v, w2))
            self.n_eval += 1
        self.memo[key] = r
        return r

    # ── um ramo ──
    def edge_eval(self, A, B):
        """Pré-calcula, para o ramo entre as parciais A e B, os coeficientes
        g_p,ck  tais que  L_p(t) = Σ_ck g_p,ck · e^{λ_k r_c t}."""
        m, d = self.model, self.data
        pa, sa = A
        pb, sb = B
        wc = 1.0 / m.ncat
        g, lamr = [], []
        for c, r in enumerate(m.rates):
            Ac, Bc = pa[c], pb[c]
            for k in range(m.K):
                a = _mv(m.VL[k], Ac)
                b = _mv(m.W[k], Bc)
                g.append([wc * x * y for x, y in zip(a, b)])
                lamr.append(m.lam[k] * r)
        rows = list(zip(*g))
        if sa is None and sb is None:
            scale = None
        elif sa is None:
            scale = sb
        elif sb is None:
            scale = sa
        else:
            scale = [x + y for x, y in zip(sa, sb)]
        npr = d.npat_real
        const = 0.0
        if scale is not None:
            const = LOG_SCALE * sum(w * s for w, s in zip(d.weights, scale[:npr]))
        dummy = rows[npr:]
        if dummy and scale is not None:
            dummy = [tuple(x * (SCALE_INV ** scale[npr + i]) for x in row) if scale[npr + i] else row
                     for i, row in enumerate(dummy)]
        return (rows[:npr], dummy, lamr, const)

    def _asc_n(self):
        return float(sum(self.data.weights))

    def edge_loglik(self, ev, t: float) -> float:
        rows, dummy, lamr, const = ev
        E = [math.exp(l * t) for l in lamr]
        log = math.log
        f = 0.0
        for row, w in zip(rows, self.data.weights):
            Lp = sum(map(mul, row, E))
            f += w * log(Lp if Lp > 1e-300 else 1e-300)
        f -= const
        if dummy:
            D = sum(sum(map(mul, row, E)) for row in dummy)
            f -= self._asc_n() * log(max(1.0 - D, 1e-300))
        return f

    def edge_site_loglik(self, ev, t: float) -> List[float]:
        rows, dummy, lamr, const = ev
        E = [math.exp(l * t) for l in lamr]
        out = [math.log(max(sum(map(mul, row, E)), 1e-300)) for row in rows]
        return out

    def _site_scale(self, A, B):
        sa, sb = A[1], B[1]
        npr = self.data.npat_real
        if sa is None and sb is None:
            return None
        s = [0] * npr
        for src in (sa, sb):
            if src is not None:
                for i in range(npr):
                    s[i] += src[i]
        return s

    def site_loglik(self, A, B, ev, t: float) -> List[float]:
        """lnL por padrão (com escala e correção ASC por sítio)."""
        sl = self.edge_site_loglik(ev, t)
        sc = self._site_scale(A, B)
        if sc is not None:
            sl = [x - LOG_SCALE * s for x, s in zip(sl, sc)]
        rows, dummy, lamr, const = ev
        if dummy:
            E = [math.exp(l * t) for l in lamr]
            D = sum(sum(map(mul, row, E)) for row in dummy)
            corr = math.log(max(1.0 - D, 1e-300))
            sl = [x - corr for x in sl]
        return sl

    def _derivs(self, ev, t: float):
        rows, dummy, lamr, const = ev
        E = [math.exp(l * t) for l in lamr]
        E1 = [l * e for l, e in zip(lamr, E)]
        E2 = [l * e for l, e in zip(lamr, E1)]
        log = math.log
        f = d1 = d2 = 0.0
        for row, w in zip(rows, self.data.weights):
            Lp = sum(map(mul, row, E))
            if Lp < 1e-300:
                Lp = 1e-300
            r1 = sum(map(mul, row, E1)) / Lp
            r2 = sum(map(mul, row, E2)) / Lp
            f += w * log(Lp)
            d1 += w * r1
            d2 += w * (r2 - r1 * r1)
        f -= const
        if dummy:
            N = self._asc_n()
            D = D1 = D2 = 0.0
            for row in dummy:
                D += sum(map(mul, row, E))
                D1 += sum(map(mul, row, E1))
                D2 += sum(map(mul, row, E2))
            one = max(1.0 - D, 1e-300)
            f -= N * log(one)
            d1 += N * D1 / one
            d2 += N * (D2 / one + (D1 / one) ** 2)
        return f, d1, d2

    def optimize_edge(self, ev, t0: float, max_iter: int = 30) -> Tuple[float, float]:
        """Newton–Raphson com salvaguarda (passo reduzido se piorar)."""
        t = min(MAX_BL, max(MIN_BL, t0))
        f, d1, d2 = self._derivs(ev, t)
        for _ in range(max_iter):
            if d2 < 0.0:
                step = -d1 / d2
            else:
                step = t if d1 > 0 else -0.5 * t
            tn = min(MAX_BL, max(MIN_BL, t + step))
            if abs(tn - t) < 1e-8:
                break
            fn, d1n, d2n = self._derivs(ev, tn)
            k = 0
            while fn < f - 1e-12 and k < 30:
                tn = 0.5 * (t + tn)
                fn, d1n, d2n = self._derivs(ev, tn)
                k += 1
            if fn < f - 1e-12:
                break
            done = abs(tn - t) < 1e-7 * max(1.0, t) and abs(fn - f) < 1e-9
            t, f, d1, d2 = tn, fn, d1n, d2n
            if done:
                break
        return t, f

    # ── árvore toda ──
    def loglik(self) -> float:
        x = self.adj[0][0]
        A, B = self.cl(0, x), self.cl(x, 0)
        return self.edge_loglik(self.edge_eval(A, B), self.L(0, x))

    def branch_pass(self):
        """Otimiza cada ramo uma vez, percorrendo a árvore em profundidade a
        partir da folha 0 e recalculando só as parciais necessárias."""
        self.invalidate()
        memo, n = self.memo, self.n

        def visit(c, p):
            ev = self.edge_eval(self.cl(p, c), self.cl(c, p))
            t, _ = self.optimize_edge(ev, self.L(p, c))
            self.setL(p, c, t)
            if c < n:
                return
            a, b = [w for w in self.adj[c] if w != p]
            memo.pop((c, a), None)
            visit(a, c)
            memo.pop((c, b), None)
            visit(b, c)
            memo.pop((c, a), None)
            memo.pop((c, p), None)
            self.cl(c, p)

        visit(self.adj[0][0], 0)
        self.invalidate()

    def optimize_branches(self, max_passes: int = 6, tol: float = 0.01, deadline: float = None) -> float:
        lnl = self.loglik()
        for _ in range(max_passes):
            self.branch_pass()
            new = self.loglik()
            gain = new - lnl
            lnl = new
            if gain < tol or (deadline and time.time() > deadline):
                break
        return lnl

    def _param_list(self):
        m = self.model
        out = [(k, 1e-3, 200.0) for k in m.params]
        if m.ncat > 1:
            out.append(('alpha', 0.02, 100.0))
        return out

    def optimize_params(self) -> float:
        m = self.model
        best = self.loglik()
        for name, lo, hi in self._param_list():
            cur = m.alpha if name == 'alpha' else m.params[name]

            def setp(v, name=name):
                if name == 'alpha':
                    m.alpha = v
                else:
                    m.params[name] = v
                m.update()
                self.invalidate()

            def f(x, setp=setp):
                setp(math.exp(x))
                return -self.loglik()

            x, fx = _brent_min(f, math.log(lo), math.log(hi), math.log(cur), tol=2e-3)
            if -fx >= best - 1e-9:
                setp(math.exp(x))
                best = -fx
            else:
                setp(cur)
        return best

    def optimize_all(self, rounds: int = 10, deadline: float = None) -> float:
        lnl = self.optimize_branches(deadline=deadline)
        for _ in range(rounds):
            if deadline and time.time() > deadline:
                break
            before = lnl
            if self._param_list():
                lnl = self.optimize_params()
            lnl = self.optimize_branches(max_passes=3, deadline=deadline)
            if lnl - before < 0.01:
                break
        return lnl

    # ── NNI ──
    def internal_edges(self):
        n = self.n
        return [(u, v) for u in self.adj for v in self.adj[u] if n <= u < v]

    def _nni_alternatives(self, u, v):
        """Para o ramo interno u–v, avalia as duas topologias vizinhas com o
        ramo central otimizado. Devolve [(lnL, which, t), ...] e o ev atual."""
        a, b = [x for x in self.adj[u] if x != v]
        c, d = [x for x in self.adj[v] if x != u]
        Pa, Pb = self.cl(a, u), self.cl(b, u)
        Pc, Pd = self.cl(c, v), self.cl(d, v)
        ta, tb, tc, td = self.L(u, a), self.L(u, b), self.L(v, c), self.L(v, d)
        t0 = self.L(u, v)
        res = []
        # which = 0: troca b↔c  → (a,c | b,d);  which = 1: troca b↔d → (a,d | c,b)
        for which, (X1, tx1, X2, tx2, Y1, ty1, Y2, ty2) in enumerate((
                (Pa, ta, Pc, tc, Pb, tb, Pd, td),
                (Pa, ta, Pd, td, Pc, tc, Pb, tb))):
            X = self._combine(X1, tx1, X2, tx2)
            Y = self._combine(Y1, ty1, Y2, ty2)
            ev = self.edge_eval(X, Y)
            t, f = self.optimize_edge(ev, t0)
            res.append((f, which, t, X, Y, ev))
        return res

    def apply_nni(self, u, v, which, t):
        a, b = [x for x in self.adj[u] if x != v]
        c_side = [x for x in self.adj[v] if x != u]
        c = c_side[which]
        lb, lc = self.L(u, b), self.L(v, c)
        del self.length[(u, b) if u < b else (b, u)]
        del self.length[(v, c) if v < c else (c, v)]
        self.adj[u][self.adj[u].index(b)] = c
        self.adj[v][self.adj[v].index(c)] = b
        self.adj[b][self.adj[b].index(u)] = v
        self.adj[c][self.adj[c].index(v)] = u
        self.setL(v, b, lb)
        self.setL(u, c, lc)
        self.setL(u, v, t)
        self.invalidate()

    def snapshot(self):
        return ({k: list(v) for k, v in self.adj.items()}, dict(self.length))

    def restore(self, snap):
        adj, length = snap
        self.adj.clear()
        self.adj.update({k: list(v) for k, v in adj.items()})
        self.length.clear()
        self.length.update(length)
        self.invalidate()

    def nni_search(self, deadline: float, max_rounds: int = 200) -> Tuple[float, int]:
        """Devolve (lnL, nº de rodadas em que alguma troca foi aceita)."""
        lnl = self.loglik()
        rounds = 0
        applied = 0
        while rounds < max_rounds and time.time() < deadline:
            rounds += 1
            self.invalidate()
            cands = []
            for (u, v) in self.internal_edges():
                if time.time() > deadline:
                    break
                for f, which, t, *_ in self._nni_alternatives(u, v):
                    if f > lnl + 1e-3:
                        cands.append((f - lnl, u, v, which, t))
            if not cands:
                break
            cands.sort(key=lambda x: -x[0])
            used = set()
            chosen = []
            for gain, u, v, which, t in cands:
                around = {u, v} | set(self.adj[u]) | set(self.adj[v])
                if around & used:
                    continue
                chosen.append((gain, u, v, which, t))
                used |= around
            snap = self.snapshot()
            for _, u, v, which, t in chosen:
                self.apply_nni(u, v, which, t)
            new = self.optimize_branches(max_passes=2, deadline=deadline)
            if new <= lnl + 1e-4 and len(chosen) > 1:
                self.restore(snap)
                _, u, v, which, t = chosen[0]
                self.apply_nni(u, v, which, t)
                new = self.optimize_branches(max_passes=2, deadline=deadline)
            if new <= lnl + 1e-4:
                self.restore(snap)
                break
            lnl = new
            applied += 1
        return lnl, applied

    # ── SH-aLRT ──
    def sh_alrt(self, reps: int, rng: random.Random, deadline: Optional[float] = None) -> Dict[Tuple[int, int], float]:
        """SH-aLRT (Guindon et al. 2010) por ramo interno, com RELL, no mesmo
        critério do IQ-TREE: conta a réplica quando  δ > (cs₁ − cs₂) + 0,05."""
        d = self.data
        npr, w = d.npat_real, d.weights
        N = sum(w)
        cum = []
        acc = 0
        for x in w:
            acc += x
            cum.append(acc)
        boots = []
        pidx = range(npr)
        for _ in range(reps):
            cnt = [0] * npr
            for p in rng.choices(pidx, cum_weights=cum, k=N):
                cnt[p] += 1
            boots.append(cnt)
        self.invalidate()
        out = {}
        for (u, v) in self.internal_edges():
            if deadline and time.time() > deadline:
                break
            A, B = self.cl(u, v), self.cl(v, u)
            ev0 = self.edge_eval(A, B)
            t0, _ = self.optimize_edge(ev0, self.L(u, v))
            sl = [self.site_loglik(A, B, ev0, t0)]
            for f, which, t, X, Y, ev in self._nni_alternatives(u, v):
                sl.append(self.site_loglik(X, Y, ev, t))
            lh = [sum(map(mul, s, w)) for s in sl]
            alrt = lh[0] - max(lh[1], lh[2])
            if alrt <= 0:
                out[(u, v)] = 0.0
                continue
            support = 0
            for cnt in boots:
                cs = [sum(map(mul, s, cnt)) - l for s, l in zip(sl, lh)]
                c0, c1, c2 = cs
                if c0 >= c1 and c0 >= c2:
                    best, second = c0, max(c1, c2)
                elif c1 >= c2:
                    best, second = c1, max(c0, c2)
                else:
                    best, second = c2, max(c0, c1)
                if alrt > (best - second) + 0.05:
                    support += 1
            out[(u, v)] = 100.0 * support / reps
        return out

    def split_of(self, u, v) -> frozenset:
        """Táxons do lado de v (normalizado: o lado sem o táxon 0)."""
        side = set()
        stack = [(v, u)]
        while stack:
            x, p = stack.pop()
            if x < self.n:
                side.add(x)
            else:
                for y in self.adj[x]:
                    if y != p:
                        stack.append((y, x))
        s = frozenset(side)
        if 0 in s:
            s = frozenset(range(self.n)) - s
        return s


# ─── Interface usada pelo app ────────────────────────────────────────────────

ML_MODEL_MAP = {
    'JC69': 'JC69', 'JC': 'JC69', 'none': 'JC69', 'hamming': 'JC69', 'p-distance': 'JC69',
    'K2P': 'K2P', 'F84': 'F84', 'TN93': 'TN93', 'GTR': 'GTR', 'LogDet': 'GTR',
}
_START_DIST = {'JC69': 'JC69', 'K2P': 'K2P', 'F84': 'F84', 'TN93': 'TN93', 'GTR': 'LogDet', 'MK': 'p-distance'}


def resolve_model(model: str, nucleotide: bool) -> str:
    if not nucleotide:
        return 'MK'
    return ML_MODEL_MAP.get(model or 'JC69', 'JC69')


def _make_model(data: PatternData, name: str, gamma: bool) -> SubstModel:
    K = data.K
    if name in ('JC69', 'K2P', 'MK'):
        freqs = [1.0 / K] * K
    else:
        freqs = data.empirical_freqs
    return SubstModel(name, K, freqs, ncat=4 if gamma else 1)


def _info_criteria(lnl: float, k: int, nsites: int) -> Dict[str, float]:
    aic = -2.0 * lnl + 2.0 * k
    aicc = aic + (2.0 * k * (k + 1) / (nsites - k - 1) if nsites - k - 1 > 0 else float('nan'))
    bic = -2.0 * lnl + k * math.log(max(nsites, 1))
    out = {'aic': round(aic, 4), 'bic': round(bic, 4)}
    if aicc == aicc:
        out['aicc'] = round(aicc, 4)
    return out


def _model_report(model: SubstModel) -> Dict[str, Any]:
    rep = {k: round(v, 4) for k, v in model.params.items()}
    if model.ncat > 1:
        rep['alpha'] = round(model.alpha, 4)
    if model.name in ('F84', 'TN93', 'GTR'):
        rep['freqs'] = {s: round(f, 4) for s, f in zip(DNA_STATES, model.freqs)}
    return rep


def _star_or_pair(n: int):
    if n == 2:
        return {0: [1], 1: [0]}, {(0, 1): 0.1}
    adj = {0: [3], 1: [3], 2: [3], 3: [0, 1, 2]}
    return adj, {(0, 3): 0.1, (1, 3): 0.1, (2, 3): 0.1}


def _attach_values(tree, taxa: List[str], values: Dict[frozenset, float], key: str = 'support'):
    idx = {t: i for i, t in enumerate(taxa)}
    full = frozenset(range(len(taxa)))

    def rec(node):
        if node.is_leaf():
            i = idx.get(node.name)
            return frozenset([i]) if i is not None else frozenset()
        s = frozenset().union(*[rec(c) for c in node.children])
        node.metadata.pop(key, None)
        if node.parent is not None:
            k = full - s if 0 in s else s
            if k in values:
                node.metadata[key] = round(values[k])
        return s

    rec(tree)


def ml_tree(seqs: Dict[str, str], model: str = 'JC69', gamma: bool = False,
            sh_alrt_reps: int = 0, outgroup: Optional[str] = None,
            time_limit: float = 150.0, seed: Optional[int] = None):
    """Árvore de máxima verossimilhança: BIONJ → otimização → NNI → SH-aLRT."""
    import mytrees as _mt
    t_start = time.time()
    deadline = t_start + time_limit
    taxa = list(seqs.keys())
    n = len(taxa)
    data = PatternData(seqs, taxa)
    mname = resolve_model(model, data.nucleotide)
    sm = _make_model(data, mname, gamma)

    if n <= 3:
        adj, length = _star_or_pair(n)
    else:
        d_taxa, d_mat, _ = _mt.compute_distance_matrix(seqs, _START_DIST[mname])
        start = _mt.bionj(d_taxa, d_mat)
        adj, length = _mt._to_unrooted(start, taxa)
    for k in length:
        length[k] = min(MAX_BL, max(1e-3, length[k]))

    lt = LikelihoodTree(data, sm, adj, length)
    lnl = lt.optimize_all(rounds=3, deadline=deadline)
    rounds = 0
    if n > 3:
        # NNI ⇄ reestimar o modelo, até nenhuma troca melhorar a verossimilhança
        for _ in range(20):
            lnl, applied = lt.nni_search(deadline=deadline)
            rounds += applied
            lnl = lt.optimize_all(deadline=deadline + 15)
            if applied == 0 or time.time() > deadline:
                break

    support = {}
    reps = int(sh_alrt_reps or 0)
    if reps > 0 and n > 3:
        rng = random.Random(seed) if seed is not None else random.Random()
        raw = lt.sh_alrt(reps, rng, deadline=deadline + 60)
        support = {lt.split_of(u, v): val for (u, v), val in raw.items()}

    tree = _mt._from_unrooted(lt.adj, lt.length, taxa)
    if outgroup:
        tree = _mt.reroot(tree, outgroup)
    if support:
        _attach_values(tree, taxa, support)
        tree.metadata['support_type'] = 'SH-aLRT'
        tree.metadata['sh_alrt_reps'] = reps

    k = (2 * n - 3 if n > 2 else 1) + sm.free_params()
    tree.metadata.update({
        'method': 'Maximum Likelihood',
        'log_likelihood': round(lnl, 4),
        'ml_model': sm.label(data.asc),
        'ml_params': _model_report(sm),
        'ml_n_params': k,
        'ml_nni_rounds': rounds,
        'ml_seconds': round(time.time() - t_start, 1),
        'ml_patterns': data.npat_real,
    })
    tree.metadata.update(_info_criteria(lnl, k, data.nsites))
    if time.time() > deadline:
        tree.metadata['ml_note'] = 'Tempo limite atingido: a busca NNI parou antes de convergir.'
    return tree


def evaluate_tree(seqs: Dict[str, str], tree, model: str = 'JC69', gamma: bool = False,
                  time_limit: float = 30.0) -> Dict[str, Any]:
    """lnL de uma topologia FIXA (de NJ, MP, ...) sob o modelo escolhido, com
    comprimentos de ramo e parâmetros otimizados (como `iqtree -te`). Não
    altera a árvore recebida."""
    import mytrees as _mt
    taxa = list(seqs.keys())
    n = len(taxa)
    names = {lf.name for lf in _mt._get_all_nodes(tree) if lf.is_leaf()}
    if names != set(taxa) or n < 2:
        return {}
    data = PatternData(seqs, taxa)
    mname = resolve_model(model, data.nucleotide)
    sm = _make_model(data, mname, gamma)
    if n <= 3:
        adj, length = _star_or_pair(n)
    else:
        adj, length = _mt._to_unrooted(tree, taxa)
    for k in length:
        length[k] = min(MAX_BL, max(1e-3, length[k]))
    lt = LikelihoodTree(data, sm, adj, length)
    deadline = time.time() + time_limit
    lnl = lt.optimize_all(deadline=deadline)
    k = (2 * n - 3 if n > 2 else 1) + sm.free_params()
    out = {
        'log_likelihood': round(lnl, 4),
        'ml_model': sm.label(data.asc),
        'ml_params': _model_report(sm),
        'ml_n_params': k,
    }
    out.update(_info_criteria(lnl, k, data.nsites))
    return out
