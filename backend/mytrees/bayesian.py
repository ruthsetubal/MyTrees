"""Inferência Bayesiana por MCMC (Metropolis–Hastings), no estilo do MrBayes.

* Mesma verossimilhança da ML (likelihood.py): JC69, K2P, F84, TN93, GTR para
  DNA e Mk/Mkv para morfologia, com +G4 opcional.
* Priors como os padrões do MrBayes 3.2.10: topologias uniformes, comprimentos
  de ramo gama-Dirichlet GammaDir(1; 0,1; 1; 1) (Rannala, Zhu & Yang 2012; a
  Exponencial(10) i.i.d., padrão antigo, fica como opção: com muitos táxons
  ela impõe uma prior forte no comprimento total e alonga a árvore), forma da
  gama Exponencial(1); razões de taxa com prior Dirichlet(1,…,1)
  sobre as razões normalizadas, como o MrBayes (Zwickl & Holder 2004). As
  razões são guardadas relativas a uma razão fixa (G↔T = 1 no GTR); nessa
  escala a Dirichlet tem densidade ∝ (1 + Σx)^−(k+1), que no K2P/HKY/F84 é a
  beta(1,1) da razão transição/transversão do MrBayes. Limites [0,001; 200].
  As frequências de bases ficam fixas nas empíricas.
* Os multiplicadores se ajustam sozinhos (autotune com adaptação decrescente)
  para aceitar ~35% das propostas (30–40%, Nascimento, dos Reis & Yang 2017).
* Modo "sem dados" (prior_only): amostra a prior, para testar o programa e ver
  quanto os dados informam cada parâmetro.
* Movimentos: multiplicador de ramo (numa caminhada por ramos vizinhos), multiplicador do comprimento total,
  NNI de Gibbs (sorteia entre as 3 topologias vizinhas), SPR local (poda e
  reenxerto a até 4 ramos, como o eSPR), SPR global (qualquer ramo),
  multiplicador de cada parâmetro do modelo e multiplicador conjunto das
  razões de taxa (elas são relativas a uma razão fixa e variam juntas; sem
  ele, o ESS das razões do GTR era o gargalo: ~3x menos gerações com ele).
* Verossimilhança vetorizada com NumPy (likelihood_np.py) quando disponível;
  sem NumPy, usa o motor em Python puro (mais lento, mesmo resultado).
* Várias corridas independentes, cada uma num processo (usa os núcleos da
  máquina), opcionalmente com cadeias aquecidas (MC³, Metropolis-coupled).
  A 1ª corrida parte da árvore BioNJ; as outras, de árvores aleatórias
  diferentes (pontos de partida sobredispersos, como no MrBayes: sem isso, a
  concordância entre as corridas não prova convergência).
* Sem limite fixo de tempo: a análise informa o progresso, pode ser parada a
  qualquer momento (o resultado usa as amostras já feitas) e para sozinha
  quando converge. Como no MrBayes (stoprule), a parada olha só a
  concordância da topologia entre as corridas (ASDSF abaixo do alvo, 0,01).
  PSRF (≤ 1,02) e ESS (≥ 200) de cada parâmetro continuam calculados e,
  se não forem atingidos, viram aviso no resultado (como o sump do MrBayes):
  as médias e os intervalos dos parâmetros ficam aproximados. O máximo de
  gerações é só um teto.
* Resumo: 25% de burn-in por corrida, consenso de maioria (halfcompat) com a
  probabilidade posterior de cada clado; tabelas como as do sump/sumt do
  MrBayes (média, intervalo de credibilidade de 95%, PSRF e ESS de cada
  parâmetro; frequência, desvio entre corridas e ramo médio de cada clado),
  conjuntos de credibilidade de topologias e o traço da lnL.
"""

import math
import multiprocessing as mp
import os
import queue
import random
import threading
import time
import traceback
from typing import Any, Callable, Dict, List, Optional

from .distance_trees import bionj, to_unrooted
from .distances import compute_distance_matrix
from .likelihood import (MAX_BL, MIN_BL, LikelihoodTree, PatternData, _make_model, _model_report,
                         _START_DIST, _star_or_pair, resolve_model)
from .likelihood_np import HAVE_NUMPY, NumpyLikelihoodTree
from .rooting import reroot
from .tree import TreeNode, attach_split_values, node_splits, tree_from_splits

if HAVE_NUMPY:
    import numpy as np

BRLEN_RATE = 10.0          # prior Exponencial(10) nos ramos
ALPHA_RATE = 1.0           # prior Exponencial(1) na forma da gama
PARAM_BOUNDS = (1e-3, 200.0)
ALPHA_BOUNDS = (0.02, 100.0)
LAMBDA_BRLEN = 2.0 * math.log(4.0)    # tamanhos iniciais dos multiplicadores (ajustados
LAMBDA_TL = 2.0 * math.log(1.5)       # automaticamente durante a corrida: autotune)
LAMBDA_PARAM = 2.0 * math.log(1.5)
PARAM_WEIGHT = 10          # pesos relativos dos movimentos de parâmetros do modelo
RSCALE_WEIGHT = 5
TUNE_TARGET = 0.35         # aceitação-alvo dos movimentos dentro da árvore (30–40%, Nascimento et al. 2017)
TUNE_BATCH = 50            # propostas por lote de ajuste
LAMBDA_BOUNDS = (1e-3, 10.0)
GAMMADIR = (1.0, 0.1)      # prior gama-Dirichlet: comprimento total ~ Gama(1; 0,1), proporções ~ Dirichlet(1)
BURNIN_FRAC = 0.25
SPR_RADIUS = 4
BRLEN_WALK = 6             # ramos vizinhos atualizados por movimento de ramo
HEAT = 0.1                 # temperatura do MC³: β_i = 1 / (1 + HEAT·i)
MIN_SAMPLES_STOP = 100     # amostras pós-burn-in por corrida antes de aceitar a parada
MIN_ESS = 200              # amostra efetiva mínima de cada parâmetro (convenção do Tracer)
GOOD_ESS = 1000            # abaixo disto, os intervalos de 95% são aproximados (Nascimento et al. 2017)
MAX_PSRF = 1.02            # PSRF máximo de cada parâmetro ("idealmente abaixo de 1,02", MrBayes)
DIAG_EVERY = 1.0 if HAVE_NUMPY else 10.0   # s entre cálculos de ESS/PSRF (sem NumPy é lento)
START_BRLEN = 0.1          # ramos das árvores iniciais aleatórias (como no MrBayes)
SPLIT_TABLE_MAX = 60       # clados listados na tabela (os mais frequentes)
TRACE_POINTS = 250         # pontos por corrida no traço da lnL
REPORT_EVERY = 0.5         # segundos entre mensagens de progresso de cada corrida
SAMPLE_FREQ = 50           # amostra a cada N gerações...
MAX_SAMPLES = 4000         # ...e, passando disto por corrida, descarta uma a cada duas (rareia)


def _multiplier(rng: random.Random, lam: float) -> float:
    return math.exp(lam * (rng.random() - 0.5))


# ─── Uma cadeia ──────────────────────────────────────────────────────────────

class _Chain:
    """Uma cadeia MCMC: árvore não enraizada + modelo, com temperatura β."""

    def __init__(self, data: PatternData, mname: str, gamma: bool, adj, length,
                 rng: random.Random, beta: float = 1.0, use_numpy: bool = True,
                 brlen_prior: str = 'gammadir', prior_only: bool = False):
        self.rng = rng
        self.beta = beta
        self.model = _make_model(data, mname, gamma)
        engine = NumpyLikelihoodTree if (HAVE_NUMPY and use_numpy) else LikelihoodTree
        self.lt = engine(data, self.model, adj, length)
        if prior_only:
            # sem dados: verossimilhança constante, a cadeia amostra só a prior
            self.lt.loglik = lambda: 0.0
            self.lt.edge_loglik = lambda *a, **k: 0.0
        self.n = len(data.taxa)
        self.nbr = len(length)                # nº de ramos (2n − 3)
        self.brlen_prior = brlen_prior
        # autotune: tamanho de cada multiplicador, ajustado por lotes com passo
        # decrescente (adaptação que se anula, como o autotune do MrBayes 3.2)
        self.lam = {'brlen': LAMBDA_BRLEN, 'tl': LAMBDA_TL, 'rscale': LAMBDA_PARAM}
        names = list(self.model.params) + (['alpha'] if self.model.ncat > 1 else [])
        for k in names:
            self.lam['param:' + k] = LAMBDA_PARAM
        self._tune = {k: [0, 0, 0] for k in self.lam}   # propostas, aceitas, lotes
        self.lnl = self.lt.loglik()
        self.tl = sum(length.values())
        self.tried = {'brlen': 0, 'tl': 0, 'gnni': 0, 'spr': 0, 'gspr': 0, 'param': 0, 'rscale': 0}
        self.accepted = dict.fromkeys(self.tried, 0)
        self.internal_nodes = [k for k in adj if k >= self.n]
        moves = [('brlen', 40)]
        if self.n > 3:
            moves.append(('gnni', 20))
        if self.n > 4:
            moves.append(('spr', 17))
        if self.n > 6:
            moves.append(('gspr', 8))
        moves.append(('tl', 2))
        if self.model.params or self.model.ncat > 1:
            moves.append(('param', PARAM_WEIGHT))
        if len(self.model.params) >= 2:
            moves.append(('rscale', RSCALE_WEIGHT))
        self.moves = [m for m, _ in moves]
        self.move_w = [w for _, w in moves]

    def lp_brlen(self, tl: float) -> float:
        """Log da prior dos comprimentos de ramo (sem constantes). Nos dois
        casos ela só depende do comprimento total T:
        * 'exp': ramos i.i.d. Exponencial(λ) → λ^m e^(−λT);
        * 'gammadir': T ~ Gama(αT, βT) e proporções ~ Dirichlet(1,…,1)
          (Rannala, Zhu & Yang 2012) → T^(αT−1) e^(−βT·T) · T^−(m−1)."""
        if self.brlen_prior == 'gammadir':
            a_t, b_t = GAMMADIR
            return (a_t - self.nbr) * math.log(tl) - b_t * tl
        return -BRLEN_RATE * tl

    def lp_rates(self, total: float) -> float:
        """Log da prior das razões de taxa (sem constantes), dada a soma das k
        razões livres: Dirichlet(1,…,1) nas k+1 razões normalizadas."""
        return -(len(self.model.params) + 1) * math.log1p(total)

    def _tuned(self, key: str, ok: bool):
        """Registra uma proposta e, a cada lote, ajusta λ rumo a TUNE_TARGET."""
        t = self._tune[key]
        t[0] += 1
        t[1] += ok
        if t[0] >= TUNE_BATCH:
            t[2] += 1
            rate = t[1] / t[0]
            lam = self.lam[key] * math.exp((rate - TUNE_TARGET) / math.sqrt(t[2]))
            self.lam[key] = min(LAMBDA_BOUNDS[1], max(LAMBDA_BOUNDS[0], lam))
            t[0] = t[1] = 0

    def log_prior(self) -> float:
        """Log da prior, sem as constantes (servem só às trocas do MC³)."""
        m = self.model
        lp = self.lp_brlen(self.tl) + (self.lp_rates(sum(m.params.values())) if m.params else 0.0)
        if m.ncat > 1:
            lp -= ALPHA_RATE * m.alpha
        return lp

    def reset(self):
        self.lt.invalidate()
        self.lnl = self.lt.loglik()
        self.tl = sum(self.lt.length.values())

    # ── invalidação local das parciais ──
    def _prune_outward(self, x, p):
        """Remove as parciais que contêm o ramo x–p (as que 'olham' para ele)."""
        memo, adj, n = self.lt.memo, self.lt.adj, self.n
        stack = [(x, p)]
        while stack:
            x, p = stack.pop()
            if x < n:
                continue
            for y in adj[x]:
                if y != p:
                    memo.pop((x, y), None)
                    stack.append((y, x))

    def _accept(self, d_lnl: float, d_prior: float, log_h: float) -> bool:
        r = self.beta * (d_lnl + d_prior) + log_h
        return r >= 0 or self.rng.random() < math.exp(r)

    # ── movimentos ──
    def _move_brlen(self):
        """Multiplicador de ramo numa caminhada por BRLEN_WALK ramos vizinhos.
        Cada passo avalia a verossimilhança no próprio ramo (as parciais que
        apontam para ele não dependem do seu comprimento), então custa ~1
        parcial nova. A escolha dos ramos depende só da topologia, que este
        movimento não altera: cada passo é um Metropolis–Hastings válido."""
        lt, rng, n = self.lt, self.rng, self.n
        keys = list(lt.length)
        u, v = keys[rng.randrange(len(keys))]
        tried = acc = 0
        for _ in range(BRLEN_WALK):
            t = lt.L(u, v)
            m = _multiplier(rng, self.lam['brlen'])
            t2 = t * m
            if MIN_BL <= t2 <= MAX_BL:
                tried += 1
                new = lt.edge_loglik(lt.edge_eval(lt.cl(u, v), lt.cl(v, u)), t2)
                tl2 = self.tl + t2 - t
                ok = self._accept(new - self.lnl, self.lp_brlen(tl2) - self.lp_brlen(self.tl), math.log(m))
                self._tuned('brlen', ok)
                if ok:
                    lt.length[(u, v) if u < v else (v, u)] = t2
                    self._prune_outward(u, v)
                    self._prune_outward(v, u)
                    self.lnl, self.tl = new, tl2
                    acc += 1
            ends = [w for w in (u, v) if w >= n]
            if not ends:
                break
            w = ends[rng.randrange(len(ends))]
            other = v if w == u else u
            z = rng.choice([x for x in lt.adj[w] if x != other])
            u, v = w, z
        return tried, acc

    def _move_tl(self):
        lt = self.lt
        m = _multiplier(self.rng, self.lam['tl'])
        old = dict(lt.length)
        if any(not MIN_BL <= t * m <= MAX_BL for t in old.values()):
            self._tuned('tl', False)
            return False
        saved = lt.memo
        for k in lt.length:
            lt.length[k] = old[k] * m
        lt.memo = {}
        new = lt.loglik()
        # soma exata (não self.tl·m: isso multiplicaria o erro de arredondamento
        # acumulado a cada aceitação, e o erro cresceria sem limite)
        tl2 = sum(lt.length.values())
        ok = self._accept(new - self.lnl, self.lp_brlen(tl2) - self.lp_brlen(self.tl), len(old) * math.log(m))
        self._tuned('tl', ok)
        if ok:
            self.lnl, self.tl = new, tl2
            return True
        lt.length.clear()
        lt.length.update(old)
        lt.memo = saved
        return False

    def _move_nni(self):
        """NNI estocástico: troca uma subárvore de cada lado de um ramo interno
        (proposta simétrica; os ramos viajam com as subárvores)."""
        lt, rng = self.lt, self.rng
        internal = lt.internal_edges()
        if not internal:
            return False
        u, v = internal[rng.randrange(len(internal))]
        b = rng.choice([x for x in lt.adj[u] if x != v])
        c = rng.choice([x for x in lt.adj[v] if x != u])
        saved_memo = dict(lt.memo)
        snap = ({k: list(lt.adj[k]) for k in (u, v, b, c)}, dict(lt.length))
        lb, lc = lt.L(u, b), lt.L(v, c)
        del lt.length[(u, b) if u < b else (b, u)]
        del lt.length[(v, c) if v < c else (c, v)]
        lt.adj[u][lt.adj[u].index(b)] = c
        lt.adj[v][lt.adj[v].index(c)] = b
        lt.adj[b][lt.adj[b].index(u)] = v
        lt.adj[c][lt.adj[c].index(v)] = u
        lt.setL(v, b, lb)
        lt.setL(u, c, lc)
        memo = lt.memo
        for k in [k for k in memo if k[0] in (u, v) or k[1] in (u, v)]:
            del memo[k]
        self._prune_outward(u, v)
        self._prune_outward(v, u)
        new = lt.loglik()
        if self._accept(new - self.lnl, 0.0, 0.0):
            self.lnl = new
            return True
        adj_saved, length_saved = snap
        for k, nb in adj_saved.items():
            lt.adj[k] = nb
        lt.length.clear()
        lt.length.update(length_saved)
        lt.memo = saved_memo
        return False

    def _move_gnni(self):
        """NNI de Gibbs: num ramo interno u–v, calcula a verossimilhança das 3
        topologias possíveis (ab|cd, ac|bd, ad|cb, com os mesmos ramos) e sorteia
        uma com probabilidade ∝ L^β. Nunca rejeita; os outros ramos não mudam."""
        lt, rng = self.lt, self.rng
        internal = lt.internal_edges()
        if not internal:
            return False
        u, v = internal[rng.randrange(len(internal))]
        a, b = [x for x in lt.adj[u] if x != v]
        c, d = [x for x in lt.adj[v] if x != u]
        P = {x: lt.cl(x, u) for x in (a, b)}
        P.update({x: lt.cl(x, v) for x in (c, d)})
        T = {a: lt.L(u, a), b: lt.L(u, b), c: lt.L(v, c), d: lt.L(v, d)}
        t = lt.L(u, v)
        # (lado de u, lado de v); o 1º é a topologia atual
        configs = (((a, b), (c, d)), ((a, c), (b, d)), ((a, d), (c, b)))
        lnls, parts = [], []
        for (x1, x2), (y1, y2) in configs:
            X = lt._combine(P[x1], T[x1], P[x2], T[x2])
            Y = lt._combine(P[y1], T[y1], P[y2], T[y2])
            lnls.append(lt.edge_loglik(lt.edge_eval(X, Y), t))
            parts.append((X, Y))
        mx = max(lnls)
        w = [math.exp(self.beta * (x - mx)) for x in lnls]
        k = rng.choices(range(3), weights=w)[0]
        if k == 0:
            self.lnl = lnls[0]
            return False
        swap = c if k == 1 else d             # vai para o lado de u no lugar de b
        lt.adj[u][lt.adj[u].index(b)] = swap
        lt.adj[v][lt.adj[v].index(swap)] = b
        lt.adj[b][lt.adj[b].index(u)] = v
        lt.adj[swap][lt.adj[swap].index(v)] = u
        del lt.length[(u, b) if u < b else (b, u)]
        del lt.length[(v, swap) if v < swap else (swap, v)]
        lt.setL(v, b, T[b])
        lt.setL(u, swap, T[swap])
        memo = lt.memo
        for key in [key for key in memo if key[0] in (u, v) or key[1] in (u, v)]:
            del memo[key]
        self._prune_outward(u, v)
        self._prune_outward(v, u)
        memo[(u, v)], memo[(v, u)] = parts[k]
        self.lnl = lnls[k]
        return True

    def _edges_near(self, a, b, skip, radius):
        """Ramos a até `radius` passos do ramo a–b (sem ele e sem entrar em `skip`)."""
        adj = self.lt.adj
        dist = {a: 0, b: 0, skip: -1}
        frontier = [a, b]
        out = []
        for d in range(radius):
            if not frontier:
                break
            nxt = []
            for u in frontier:
                for w in adj[u]:
                    if w in dist:
                        continue
                    dist[w] = d + 1
                    out.append((u, w))
                    nxt.append(w)
            frontier = nxt
        return out

    def _move_gspr(self):
        """SPR global: reenxerta em qualquer ramo (salta entre regiões distantes
        da posterior que o SPR local só alcançaria passando por árvores ruins)."""
        return self._move_spr(radius=2 * self.n)

    def _move_spr(self, radius: int = SPR_RADIUS):
        """SPR local (como o eSPR do MrBayes): poda uma subárvore e a enxerta
        num ramo a até `radius` passos. Hastings = |S→|/|S←| · L_cd/(L_pa+L_pb)."""
        lt, rng = self.lt, self.rng
        adj = lt.adj
        if not self.internal_nodes:
            return False
        p = self.internal_nodes[rng.randrange(len(self.internal_nodes))]
        x = adj[p][rng.randrange(3)]
        a, b = [w for w in adj[p] if w != x]
        la, lb = lt.L(p, a), lt.L(p, b)
        if la + lb > MAX_BL:
            return False
        saved_memo = dict(lt.memo)
        saved_len = dict(lt.length)
        saved_adj = {k: list(adj[k]) for k in (p, a, b)}
        # poda p: a–b viram um só ramo
        del lt.length[(p, a) if p < a else (a, p)]
        del lt.length[(p, b) if p < b else (b, p)]
        adj[a][adj[a].index(p)] = b
        adj[b][adj[b].index(p)] = a
        adj[p] = [x]
        lt.length[(a, b) if a < b else (b, a)] = la + lb
        fwd = self._edges_near(a, b, p, radius)

        def undo():
            for k, nb in saved_adj.items():
                adj[k] = nb
            lt.length.clear()
            lt.length.update(saved_len)
            lt.memo = saved_memo

        if not fwd:
            undo()
            return False
        c, d = fwd[rng.randrange(len(fwd))]
        rev = self._edges_near(c, d, p, radius)
        lcd = lt.L(c, d)
        r = rng.random()
        lc, ld = r * lcd, (1.0 - r) * lcd
        if lc < MIN_BL or ld < MIN_BL:
            undo()
            return False
        # (se c ou d for a ou b, saved_adj já guarda o estado de antes da poda)
        saved_adj.update({k: list(adj[k]) for k in (c, d) if k not in saved_adj})
        del lt.length[(c, d) if c < d else (d, c)]
        adj[c][adj[c].index(d)] = p
        adj[d][adj[d].index(c)] = p
        adj[p] = [x, c, d]
        lt.length[(p, c) if p < c else (c, p)] = lc
        lt.length[(p, d) if p < d else (d, p)] = ld
        memo = lt.memo
        touched = (p, a, b, c, d)
        for k in [k for k in memo if k[0] in touched or k[1] in touched]:
            del memo[k]
        for u, v in ((a, b), (p, c), (p, d)):
            self._prune_outward(u, v)
            self._prune_outward(v, u)
        new = lt.loglik()
        log_h = math.log(len(fwd) / len(rev)) + math.log(lcd / (la + lb))
        if self._accept(new - self.lnl, 0.0, log_h):
            self.lnl = new
            return True
        undo()
        return False

    def _move_param(self):
        lt, m, rng = self.lt, self.model, self.rng
        names = list(m.params) + (['alpha'] if m.ncat > 1 else [])
        name = names[rng.randrange(len(names))]
        old = m.alpha if name == 'alpha' else m.params[name]
        key = 'param:' + name
        mult = _multiplier(rng, self.lam[key])
        new_v = old * mult
        lo, hi = ALPHA_BOUNDS if name == 'alpha' else PARAM_BOUNDS
        if not lo <= new_v <= hi:
            self._tuned(key, False)
            return False

        def setp(v):
            if name == 'alpha':
                m.alpha = v
            else:
                m.params[name] = v
            m.update()

        saved = lt.memo
        s_old = sum(m.params.values())
        setp(new_v)
        lt.memo = {}
        new = lt.loglik()
        if name == 'alpha':
            d_prior = -ALPHA_RATE * (new_v - old)
        else:
            d_prior = self.lp_rates(s_old - old + new_v) - self.lp_rates(s_old)
        ok = self._accept(new - self.lnl, d_prior, math.log(mult))
        self._tuned(key, ok)
        if ok:
            self.lnl = new
            return True
        setp(old)
        lt.memo = saved
        return False

    def _move_rscale(self):
        """Multiplica todas as razões de taxa pelo mesmo fator. Elas são medidas
        em relação a uma razão fixa (G↔T = 1, por exemplo) e por isso variam
        juntas na posterior (correlação ~0,5): mudar uma por vez anda devagar
        nessa direção. É a expansão/contração proporcional (Yang 2014, cap. 7;
        operador up-down do BEAST): Hastings = m^k para k razões."""
        lt, m, rng = self.lt, self.model, self.rng
        mult = _multiplier(rng, self.lam['rscale'])
        old = dict(m.params)
        lo, hi = PARAM_BOUNDS
        if any(not lo <= v * mult <= hi for v in old.values()):
            self._tuned('rscale', False)
            return False
        for k in old:
            m.params[k] = old[k] * mult
        m.update()
        saved = lt.memo
        lt.memo = {}
        new = lt.loglik()
        s_old = sum(old.values())
        d_prior = self.lp_rates(s_old * mult) - self.lp_rates(s_old)
        ok = self._accept(new - self.lnl, d_prior, len(old) * math.log(mult))
        self._tuned('rscale', ok)
        if ok:
            self.lnl = new
            return True
        m.params.update(old)
        m.update()
        lt.memo = saved
        return False

    def step(self):
        move = self.rng.choices(self.moves, weights=self.move_w)[0]
        if move == 'brlen':
            tried, acc = self._move_brlen()
            self.tried[move] += tried
            self.accepted[move] += acc
            return
        self.tried[move] += 1
        if getattr(self, '_move_' + move)():
            self.accepted[move] += 1

    def sample(self, gen: int = 0) -> tuple:
        """(lnL, comprimento total, {bipartição em bits: ramo}, ramos terminais, parâmetros, geração)."""
        lt = self.lt
        self.tl = sum(lt.length.values())     # ressincroniza a soma mantida por incrementos
        splits = {}
        for (u, v) in lt.internal_edges():
            mask = 0
            for i in lt.split_of(u, v):
                mask |= 1 << i
            splits[mask] = lt.L(u, v)
        term = [lt.L(i, lt.adj[i][0]) for i in range(self.n)]
        m = self.model
        params = dict(m.params)
        if m.ncat > 1:
            params['alpha'] = m.alpha
        return (self.lnl, self.tl, splits, term, params, gen)


# ─── Árvores iniciais ────────────────────────────────────────────────────────

def _start_tree(seqs, taxa, mname):
    n = len(taxa)
    if n <= 3:
        return _star_or_pair(n)
    d_taxa, d_mat, _ = compute_distance_matrix(seqs, _START_DIST[mname])
    adj, length = to_unrooted(bionj(d_taxa, d_mat), taxa)
    for k in length:
        length[k] = min(MAX_BL, max(1e-3, length[k]))
    return adj, length


def _random_tree(n, rng):
    """Árvore binária sem raiz aleatória (adição dos táxons em ordem sorteada,
    cada um num ramo sorteado), com todos os ramos em START_BRLEN. Folhas são
    0..n-1 e nós internos n..2n-3, como em to_unrooted."""
    if n <= 3:
        return _star_or_pair(n)
    order = list(range(n))
    rng.shuffle(order)
    a, b, c = order[:3]
    adj = {a: [n], b: [n], c: [n], n: [a, b, c]}
    nxt = n + 1
    for t in order[3:]:
        edges = [(u, v) for u in adj for v in adj[u] if u < v]
        u, v = edges[rng.randrange(len(edges))]
        w, nxt = nxt, nxt + 1
        adj[u][adj[u].index(v)] = w
        adj[v][adj[v].index(u)] = w
        adj[w] = [u, v, t]
        adj[t] = [w]
    return adj, {(u, v): START_BRLEN for u in adj for v in adj[u] if u < v}


# ─── Uma corrida (roda num processo próprio) ─────────────────────────────────

def _run_worker(cfg: Dict[str, Any], run_id: int, out_q, stop_ev):
    """Uma corrida independente, com `nchains` cadeias (MC³ se > 1). Envia
    ('progress', run, geração, lnL fria, amostras novas) e, no fim, ('done', ...)."""
    try:
        seqs, taxa = cfg['seqs'], cfg['taxa']
        n = len(taxa)
        rng = random.Random(cfg['seed'])
        data = PatternData(seqs, taxa)
        mname, gamma = cfg['mname'], cfg['gamma']
        # pontos de partida sobredispersos: a 1ª corrida parte da BioNJ (burn-in
        # curto); as outras, de árvores aleatórias diferentes
        if run_id == 0 or n <= 4:
            adj, length = _start_tree(seqs, taxa, mname)
        else:
            adj, length = _random_tree(n, rng)
        prior_only = cfg.get('prior_only', False)
        # ramos ajustados por ML antes de começar (encurta o burn-in)
        lt0 = LikelihoodTree(data, _make_model(data, mname, gamma), adj, length)
        if not prior_only:
            lt0.optimize_branches(max_passes=2, deadline=time.time() + 20)
        for k in lt0.length:                 # ramos zerados pela ML demoram a sair de perto de 0
            lt0.length[k] = max(lt0.length[k], 0.01)
        chains = []
        for i in range(max(1, cfg['nchains'])):
            a2 = {k: list(v) for k, v in lt0.adj.items()}
            l2 = dict(lt0.length)
            chains.append(_Chain(data, mname, gamma, a2, l2, random.Random(rng.random()),
                                 beta=1.0 / (1.0 + HEAT * i), brlen_prior=cfg.get('brlen_prior', 'gammadir'),
                                 prior_only=prior_only))
        swaps_tried = swaps_acc = 0
        G, sf = cfg['generations'], cfg['samplefreq']
        cold = chains[0]
        batch = [cold.sample(0)]
        last = time.time()
        gen = 0
        while gen < G:
            gen += 1
            for ch in chains:
                ch.step()
            if len(chains) > 1:
                i, j = rng.sample(range(len(chains)), 2)
                ci, cj = chains[i], chains[j]
                pi, pj = ci.lnl + ci.log_prior(), cj.lnl + cj.log_prior()
                swaps_tried += 1
                r = (ci.beta - cj.beta) * (pj - pi)
                if r >= 0 or rng.random() < math.exp(r):
                    ci.beta, cj.beta = cj.beta, ci.beta
                    swaps_acc += 1
                    cold = ci if ci.beta == 1.0 else cj if cj.beta == 1.0 else cold
            if gen % sf == 0:
                batch.append(cold.sample(gen))
                now = time.time()
                if now - last >= REPORT_EVERY:
                    out_q.put(('progress', run_id, gen, cold.lnl, batch))
                    batch = []
                    last = now
                    if stop_ev.is_set():
                        break
        tried = {k: sum(c.tried[k] for c in chains) for k in chains[0].tried}
        acc = {k: sum(c.accepted[k] for c in chains) for k in chains[0].tried}
        out_q.put(('done', run_id, gen, cold.lnl, batch,
                   {'tried': tried, 'accepted': acc, 'swaps_tried': swaps_tried, 'swaps_accepted': swaps_acc,
                    'lambda': {k: round(v, 4) for k, v in cold.lam.items()}}))
    except Exception:
        out_q.put(('error', run_id, traceback.format_exc()))


# ─── Diagnósticos ────────────────────────────────────────────────────────────

def _post(samples):
    return samples[int(len(samples) * BURNIN_FRAC):] or samples[-1:]


def _split_freqs(samples) -> Dict[int, float]:
    cnt: Dict[int, int] = {}
    for smp in samples:
        for s in smp[2]:
            cnt[s] = cnt.get(s, 0) + 1
    k = len(samples) or 1
    return {s: c / k for s, c in cnt.items()}


def _asdsf(freq_runs: List[Dict[int, float]]) -> Optional[float]:
    """Desvio padrão médio das frequências dos clados entre as corridas
    (clados com frequência ≥ 0,10 em alguma corrida)."""
    if len(freq_runs) < 2:
        return None
    m = len(freq_runs)
    sds = []
    for s in set().union(*freq_runs):
        fs = [f.get(s, 0.0) for f in freq_runs]
        if max(fs) < 0.10:
            continue
        mean = sum(fs) / m
        sds.append(math.sqrt(sum((x - mean) ** 2 for x in fs) / (m - 1)))
    return sum(sds) / len(sds) if sds else 0.0


def _psrf(series: List[List[float]]) -> Optional[float]:
    """Fator de redução de escala potencial (Gelman & Rubin 1992)."""
    k = min(len(s) for s in series)
    if k < 4 or len(series) < 2:
        return None
    series = [s[-k:] for s in series]
    means = [sum(s) / k for s in series]
    W = sum(sum((x - mu) ** 2 for x in s) / (k - 1) for s, mu in zip(series, means)) / len(series)
    gm = sum(means) / len(means)
    B_k = sum((mu - gm) ** 2 for mu in means) / (len(means) - 1)
    if W <= 0:
        return None
    V = (k - 1) / k * W + B_k
    return math.sqrt(V / W)


def _ess(series: List[List[float]]) -> Optional[float]:
    """Tamanho efetivo de amostra somando as corridas (estimador multi-cadeia
    de Gelman et al., BDA3, como no Stan), com a sequência monotônica inicial
    de Geyer para truncar as autocorrelações. Amostras vizinhas da MCMC são
    quase cópias: 4.000 amostras podem valer por 40 independentes."""
    if not series:
        return None
    m, k = len(series), min(len(s) for s in series)
    if k < 4:
        return None
    xs = [s[-k:] for s in series]
    means = [sum(s) / k for s in xs]
    W = sum(sum((x - mu) ** 2 for x in s) / (k - 1) for s, mu in zip(xs, means)) / m
    B_k = sum((mu - sum(means) / m) ** 2 for mu in means) / (m - 1) if m > 1 else 0.0
    var = (k - 1) / k * W + B_k
    if var <= 0:
        return float(m * k)                   # parâmetro constante: nada a estimar

    if HAVE_NUMPY:
        x = np.asarray(xs, dtype=float)
        xc = x - x.mean(axis=1, keepdims=True)
        f = np.fft.rfft(xc, 2 * k, axis=1)
        acov = (np.fft.irfft(np.abs(f) ** 2, axis=1)[:, :k] / k).mean(axis=0)

        def rho(t):
            return 1.0 - (W - float(acov[t])) / var
    else:
        cache: Dict[int, float] = {}

        def rho(t):
            if t not in cache:
                ac = sum(sum((s[i] - mu) * (s[i + t] - mu) for i in range(k - t)) / k
                         for s, mu in zip(xs, means)) / m
                cache[t] = 1.0 - (W - ac) / var
            return cache[t]

    # pares Γ_j = ρ_2j + ρ_2j+1 (ρ_0 = 1): soma enquanto positivos, forçando monotonia
    total, prev, t = 0.0, math.inf, 0
    while t + 1 < k:
        pair = rho(t) + rho(t + 1)
        if pair < 0:
            break
        pair = min(pair, prev)
        total += pair
        prev = pair
        t += 2
    tau = max(-1.0 + 2.0 * total, 1.0 / math.log10(max(m * k, 10)))
    return m * k / tau


def _param_names(posts) -> List[str]:
    first = next((p[0] for p in posts if p), None)
    return ['lnL', 'TL'] + (list(first[4]) if first else [])


def _param_series(posts, name) -> List[List[float]]:
    if name == 'lnL':
        return [[smp[0] for smp in p] for p in posts]
    if name == 'TL':
        return [[smp[1] for smp in p] for p in posts]
    return [[smp[4][name] for smp in p] for p in posts]


def _diagnostics(posts) -> Dict[str, Any]:
    """ESS e PSRF de cada parâmetro contínuo (lnL, comprimento da árvore e os
    parâmetros do modelo), e os piores valores."""
    out: Dict[str, Any] = {'params': {}, 'ess_min': None, 'psrf_max': None, 'worst_ess': None,
                           'worst_psrf': None}
    for name in _param_names(posts):
        series = _param_series(posts, name)
        e, r = _ess(series), _psrf(series)
        out['params'][name] = (e, r)
        if e is not None and (out['ess_min'] is None or e < out['ess_min']):
            out['ess_min'], out['worst_ess'] = e, name
        if r is not None and (out['psrf_max'] is None or r > out['psrf_max']):
            out['psrf_max'], out['worst_psrf'] = r, name
    return out


# ─── Coordenação ─────────────────────────────────────────────────────────────

def _start_workers(cfgs, parallel: bool):
    """Uma corrida por processo; se não der (ambiente sem multiprocessing),
    usa threads (funciona igual, só que sem ganho de velocidade)."""
    if parallel:
        try:
            ctx = mp.get_context('spawn')
            q, ev = ctx.Queue(), ctx.Event()
            procs = [ctx.Process(target=_run_worker, args=(cfg, i, q, ev), daemon=True)
                     for i, cfg in enumerate(cfgs)]
            for p in procs:
                p.start()
            return q, ev, procs, True
        except Exception:
            traceback.print_exc()
    q, ev = queue.Queue(), threading.Event()
    threads = [threading.Thread(target=_run_worker, args=(cfg, i, q, ev), daemon=True)
               for i, cfg in enumerate(cfgs)]
    for t in threads:
        t.start()
    return q, ev, threads, False


def _params_ok(diag) -> bool:
    """PSRF e ESS de todos os parâmetros nos alvos (não decide a parada)."""
    return (diag['ess_min'] is not None and diag['ess_min'] >= MIN_ESS
            and diag['psrf_max'] is not None and diag['psrf_max'] <= MAX_PSRF)


def default_runs() -> int:
    return 4 if (os.cpu_count() or 2) >= 4 else 2


def bayesian_tree(seqs: Dict[str, str], model: str = 'JC69', gamma: bool = False,
                  generations: int = 1000000, outgroup: Optional[str] = None,
                  nruns: Optional[int] = None, nchains: int = 1, stop_asdsf: Optional[float] = 0.01,
                  progress: Optional[Callable[[Dict[str, Any]], None]] = None,
                  stop_event: Optional[threading.Event] = None, max_seconds: Optional[float] = None,
                  parallel: bool = True, seed: Optional[int] = None,
                  brlen_prior: str = 'gammadir', prior_only: bool = False) -> TreeNode:
    """Consenso de maioria da posterior, com a probabilidade posterior de cada
    clado em metadata['support'].

    `generations` é o máximo; a análise para antes se o ASDSF ficar abaixo de
    `stop_asdsf` (None desliga), se `stop_event` for acionado ou se passar de
    `max_seconds`. `progress` recebe um resumo a cada ~1 s.

    `brlen_prior`: 'gammadir' (gama-Dirichlet, Rannala, Zhu & Yang 2012; padrão,
    como no MrBayes 3.2.10) ou 'exp' (ramos i.i.d. Exponencial(10)). `prior_only` roda a
    MCMC sem dados (verossimilhança constante): a amostra deve reproduzir a
    prior, o que testa o programa e mostra quanto os dados informam."""
    t_start = time.time()
    rng = random.Random(seed)
    taxa = list(seqs)
    n = len(taxa)
    data = PatternData(seqs, taxa)
    mname = resolve_model(model, data.nucleotide)
    brlen_prior = 'exp' if brlen_prior == 'exp' else 'gammadir'
    generations = max(1000, int(generations))
    samplefreq = SAMPLE_FREQ
    nruns = max(2, int(nruns or default_runs()))
    nchains = max(1, min(8, int(nchains or 1)))
    cfgs = [{'seqs': seqs, 'taxa': taxa, 'mname': mname, 'gamma': gamma, 'generations': generations,
             'samplefreq': samplefreq, 'nchains': nchains, 'seed': rng.getrandbits(32),
             'brlen_prior': brlen_prior, 'prior_only': bool(prior_only)} for _ in range(nruns)]

    q, ev, workers, in_procs = _start_workers(cfgs, parallel)
    runs = [{'samples': [], 'gen': 0, 'lnl': None, 'done': False, 'stats': None, 'every': samplefreq}
            for _ in range(nruns)]
    stop_reason = 'max'
    history: List[List[float]] = []
    asdsf = None
    diag: Dict[str, Any] = {'ess_min': None, 'psrf_max': None}
    last_report = last_diag = 0.0
    error = None
    frozen = False
    try:
        while not all(r['done'] for r in runs):
            try:
                msg = q.get(timeout=0.5)
            except queue.Empty:
                msg = None
                if in_procs:
                    for i, p in enumerate(workers):
                        if not runs[i]['done'] and not p.is_alive() and p.exitcode not in (0, None):
                            error = f'A corrida {i + 1} terminou inesperadamente (código {p.exitcode}).'
                    if error:
                        break
            if msg is not None:
                kind, i = msg[0], msg[1]
                if kind == 'error':
                    error = msg[2]
                    break
                r = runs[i]
                if not frozen:
                    # depois da parada por convergência, as amostras que ainda
                    # chegam são ignoradas: o resumo usa exatamente as amostras
                    # em que os critérios foram verificados
                    r['gen'], r['lnl'] = msg[2], msg[3]
                    every = r['every']
                    r['samples'].extend(x for x in msg[4] if x[5] % every == 0)
                    if len(r['samples']) > MAX_SAMPLES:      # rareia: mantém o intervalo regular
                        r['every'] = every = every * 2
                        r['samples'] = [x for x in r['samples'] if x[5] % every == 0]
                if kind == 'done':
                    r['done'], r['stats'] = True, msg[5]
            if not ev.is_set():
                if stop_event is not None and stop_event.is_set():
                    stop_reason = 'user'
                    ev.set()
                elif max_seconds and time.time() - t_start > max_seconds:
                    stop_reason = 'time'
                    ev.set()
            now = time.time()
            if not frozen and (now - last_report >= 1.0 or all(r['done'] for r in runs)):
                last_report = now
                posts = [_post(r['samples']) for r in runs]
                ready = all(len(r['samples']) > 1 for r in runs)
                asdsf = _asdsf([_split_freqs(p) for p in posts]) if ready else None
                gen_min = min(r['gen'] for r in runs)
                if asdsf is not None and gen_min > 0:
                    history.append([gen_min, round(asdsf, 5)])
                enough = ready and min(len(p) for p in posts) >= MIN_SAMPLES_STOP
                if enough and (now - last_diag >= DIAG_EVERY or all(r['done'] for r in runs)):
                    last_diag = now
                    diag = _diagnostics(posts)
                # parada como a do MrBayes (stoprule): só o ASDSF
                if stop_asdsf and asdsf is not None and not ev.is_set() and asdsf < stop_asdsf and enough:
                    if last_diag != now:             # diagnóstico das amostras usadas no resumo
                        last_diag = now
                        diag = _diagnostics(posts)
                    stop_reason = 'converged'
                    frozen = True
                    ev.set()
                if progress:
                    progress({
                        'generation': gen_min, 'generations': generations, 'runs': nruns, 'chains': nchains,
                        'asdsf': asdsf, 'target': stop_asdsf, 'samples': sum(len(p) for p in posts),
                        'lnl': [round(r['lnl'], 2) if r['lnl'] is not None else None for r in runs],
                        'elapsed': round(now - t_start, 1), 'stopping': ev.is_set(),
                        'history': history[-300:], 'parallel': in_procs,
                        'ess_min': round(diag['ess_min']) if diag['ess_min'] is not None else None,
                        'ess_target': MIN_ESS,
                        'psrf_max': round(diag['psrf_max'], 3) if diag['psrf_max'] is not None else None,
                        'psrf_target': MAX_PSRF,
                    })
    finally:
        ev.set()
        for w in workers:
            w.join(timeout=5)
            if in_procs and w.is_alive():
                w.terminate()
    if error:
        raise RuntimeError('Falha na MCMC: ' + error.strip().splitlines()[-1])

    return _summarize(runs, taxa, data, mname, gamma, generations, max(r['every'] for r in runs), nchains,
                      stop_reason, outgroup, time.time() - t_start, history, in_procs, brlen_prior, prior_only)


def _summarize(runs, taxa, data, mname, gamma, generations, samplefreq, nchains,
               stop_reason, outgroup, seconds, history, in_procs, brlen_prior='gammadir', prior_only=False) -> TreeNode:
    n = len(taxa)
    post = [_post(r['samples']) for r in runs]
    total = sum(len(p) for p in post)
    freq_runs = [_split_freqs(p) for p in post]
    pp: Dict[int, float] = {}
    for p, f in zip(post, freq_runs):
        for s, v in f.items():
            pp[s] = pp.get(s, 0.0) + v * len(p) / total
    asdsf = _asdsf(freq_runs) or 0.0

    def to_set(mask):
        return frozenset(i for i in range(n) if mask >> i & 1)

    split_len: Dict[int, List[float]] = {}
    for p in post:
        for smp in p:
            for s, t in smp[2].items():
                split_len.setdefault(s, []).append(t)

    # consenso de maioria (halfcompat) com comprimentos médios
    cons = [to_set(s) for s, f in pp.items() if f > 0.5]
    cons = [s for s in cons if 1 < len(s) < n - 1]
    tree = tree_from_splits(taxa, cons)
    mean_len = {to_set(s): sum(v) / len(v) for s, v in split_len.items()}
    term_mean = [sum(smp[3][i] for p in post for smp in p) / total for i in range(n)]
    idx = {t: i for i, t in enumerate(taxa)}
    for node in tree.preorder():
        if node.is_leaf():
            node.branch_length = term_mean[idx[node.name]]
    for node, s in node_splits(tree, taxa):
        node.branch_length = mean_len.get(s, 0.0)
    if outgroup:
        tree = reroot(tree, outgroup)
    attach_split_values(tree, taxa, {to_set(s): round(f, 2) for s, f in pp.items()}, 'support')

    lnls = [smp[0] for p in post for smp in p]
    mean_lnl = sum(lnls) / len(lnls)
    sd_lnl = math.sqrt(sum((x - mean_lnl) ** 2 for x in lnls) / max(1, len(lnls) - 1))
    psrf_tl = _psrf([[smp[1] for smp in p] for p in post])

    # parâmetros: média posterior
    m = _make_model(data, mname, gamma)
    for k in (post[0][0][4] if post[0] else {}):
        v = sum(smp[4][k] for p in post for smp in p) / total
        if k == 'alpha':
            m.alpha = v
        else:
            m.params[k] = v
    acc, sw_t, sw_a = {}, 0, 0
    stats = [r['stats'] for r in runs if r['stats']]
    for mv in (stats[0]['tried'] if stats else {}):
        tried = sum(s['tried'][mv] for s in stats)
        if tried:
            acc[mv] = round(100.0 * sum(s['accepted'][mv] for s in stats) / tried, 1)
    for s in stats:
        sw_t += s['swaps_tried']
        sw_a += s['swaps_accepted']
    gen = min(r['gen'] for r in runs)

    diag = _diagnostics(post)
    param_table = _param_table(post, diag)
    split_table = _split_table(post, pp, freq_runs, taxa, outgroup)
    topo = _topology_sets(post)
    ess_min, psrf_max = diag['ess_min'], diag['psrf_max']
    converged = asdsf <= 0.01                # critério do MrBayes: topologia
    params_ok = _params_ok(diag)             # PSRF e ESS: só aviso

    tree.metadata.update({
        'method': 'Bayesian Inference',
        'support_type': 'Probabilidade posterior',
        'ml_model': m.label(data.asc),
        'ml_params': _model_report(m),
        'bayes_generations': gen,
        'bayes_generations_requested': generations,
        'bayes_samplefreq': samplefreq,
        'bayes_samples': total,
        'bayes_burnin': BURNIN_FRAC,
        'bayes_runs': len(runs),
        'bayes_chains': nchains,
        'bayes_parallel': in_procs,
        'bayes_asdsf': round(asdsf, 4),
        'bayes_psrf_tl': round(psrf_tl, 3) if psrf_tl is not None else None,
        'bayes_mean_lnl': round(mean_lnl, 2),
        'bayes_sd_lnl': round(sd_lnl, 2),
        'bayes_acceptance': acc,
        'bayes_swap_rate': round(100.0 * sw_a / sw_t, 1) if sw_t else None,
        'bayes_stop_reason': stop_reason,
        'bayes_history': history[-300:],
        'bayes_seconds': round(seconds, 1),
        'bayes_ess_min': round(ess_min) if ess_min is not None else None,
        'bayes_ess_good': GOOD_ESS,
        'bayes_worst_ess': diag['worst_ess'],
        'bayes_psrf_max': round(psrf_max, 3) if psrf_max is not None else None,
        'bayes_worst_psrf': diag['worst_psrf'],
        'bayes_converged': converged,
        'bayes_params_ok': params_ok,
        'bayes_param_table': param_table,
        'bayes_split_table': split_table,
        'bayes_topologies': topo,
        'bayes_trace': _lnl_trace(runs),
        'bayes_brlen_prior': brlen_prior,
        'bayes_prior_only': bool(prior_only),
        'bayes_lambda': stats[0].get('lambda') if stats else None,
        'bayes_prior_check': _prior_check(post, n, brlen_prior, diag) if prior_only else None,
    })
    tree.metadata['bayes_note'] = _bayes_notes(stop_reason, gen, asdsf, diag, topo, converged)
    if prior_only:
        tree.metadata['bayes_note'] = ('Análise SEM DADOS (amostra da prior): a árvore e as probabilidades não '
                                       'dizem nada sobre os táxons. Compare os valores amostrados com os '
                                       'esperados pela prior. ' + tree.metadata['bayes_note'])
    return tree


def _prior_check(post, n, brlen_prior, diag) -> List[Dict[str, Any]]:
    """Sem dados, a MCMC deve reproduzir a prior. Compara a média amostrada de
    algumas quantidades com o valor exato esperado; |z| < 3, com o erro padrão
    da média calculado pelo ESS, indica concordância."""
    samples = [smp for p in post for smp in p]
    if not samples:
        return []
    m = 2 * n - 3
    rows = []

    def add(name, label, expected, series, ess):
        k = len(series)
        mean = sum(series) / k
        sd = math.sqrt(sum((x - mean) ** 2 for x in series) / max(1, k - 1))
        se = sd / math.sqrt(max(1.0, ess or k))
        z = (mean - expected) / se if se > 0 else 0.0
        rows.append({'name': name, 'label': label, 'expected': _round_sig(expected, 4),
                     'observed': _round_sig(mean, 4), 'z': round(z, 2), 'ok': abs(z) < 3})

    ess_of = {k: v[0] for k, v in diag.get('params', {}).items()}
    if brlen_prior == 'gammadir':
        a_t, b_t = GAMMADIR
        add('TL', 'Comprimento total da árvore, média (Gama(1; 0,1), com o teto de '
            f'{MAX_BL:g} por ramo)', _gammadir_tl_mean(m), [smp[1] for smp in samples], ess_of.get('TL'))
    else:
        add('TL', f'Comprimento total da árvore, média ({m} ramos × 1/{BRLEN_RATE:g})', m / BRLEN_RATE,
            [smp[1] for smp in samples], ess_of.get('TL'))
    names = list(samples[0][4])
    for k in names:
        series = [smp[4][k] for smp in samples]
        if k == 'alpha':
            lo, hi = ALPHA_BOUNDS             # Exponencial(1) truncada em [lo, hi]
            w = hi - lo
            add('alpha', 'Forma da gama α, média (Exponencial(1))', lo + 1 - w * math.exp(-w) / (1 - math.exp(-w)),
                series, ess_of.get('alpha'))
        else:
            # proporção da razão entre as k+1 normalizadas: Dirichlet(1) → 1/(k+1),
            # corrigida pelos limites PARAM_BOUNDS
            rates = [r for r in names if r != 'alpha']
            add(k, f'Razão {k} normalizada (soma 1), média (Dirichlet(1,…,1))', _dirichlet_mean(len(rates)),
                [smp[4][k] / (1 + sum(smp[4][r] for r in rates)) for smp in samples], ess_of.get(k))
    if n >= 4:
        # topologias uniformes: cada par de táxons é uma "cereja" com
        # probabilidade 1/(2n−5), logo o nº esperado de cerejas é C(n,2)/(2n−5)
        full = (1 << n) - 1
        cher = [sum(1 for s in smp[2] if bin(s).count('1') == 2 or bin(full ^ s).count('1') == 2)
                for smp in samples]
        if n == 4:
            cher = [2 * c for c in cher]      # com 4 táxons o único ramo interno separa 2 cerejas
        ess = _ess([cher[i:i + len(p)] for i, p in _offsets(post)])
        add('cherries', 'Nº de pares-irmãos ("cerejas"), média (topologias uniformes)',
            n * (n - 1) / 2 / (2 * n - 5), cher, ess)
    return rows


_DIR_MEAN: Dict[int, float] = {}


def _dirichlet_mean(k: int) -> float:
    """Média de x_i/(1+Σx) com (x, 1)/soma ~ Dirichlet(1,…,1) de k+1
    componentes, condicionada a todo x_i em PARAM_BOUNDS (Monte Carlo com
    semente fixa; sem os limites seria 1/(k+1))."""
    if k not in _DIR_MEAN:
        rng = random.Random(12345)
        lo, hi = PARAM_BOUNDS
        tot = cnt = 0
        for _ in range(200000):
            y = [rng.expovariate(1.0) for _ in range(k + 1)]
            ref = y[-1]
            if all(lo <= v / ref <= hi for v in y[:k]):
                tot += y[0] / sum(y)
                cnt += 1
        _DIR_MEAN[k] = tot / cnt
    return _DIR_MEAN[k]


def _gammadir_tl_mean(m: int) -> float:
    """Média de T ~ Gama(αT, βT) condicionada a nenhum dos m ramos (T vezes
    proporções Dirichlet(1)) passar de MAX_BL. P(todas as proporções ≤ x) =
    Σ_k (−1)^k C(m,k) (1 − kx)₊^(m−1); integra em T pela regra de Simpson. Com
    muitos ramos o teto quase não age e a média é αT/βT."""
    a_t, b_t = GAMMADIR
    if m > 60:
        return a_t / b_t

    def p_ok(t):
        x = MAX_BL / t
        if x >= 1:
            return 1.0
        tot, k = 0.0, 0
        while k <= m and 1 - k * x > 0:
            tot += (-1) ** k * math.comb(m, k) * (1 - k * x) ** (m - 1)
            k += 1
        return min(1.0, max(0.0, tot))

    hi, steps = 40.0 * a_t / b_t, 4000
    h = hi / steps
    num = den = 0.0
    for i in range(steps + 1):
        t = i * h
        w = 1 if i in (0, steps) else (4 if i % 2 else 2)
        if t > 0:
            f = t ** (a_t - 1) * math.exp(-b_t * t) * p_ok(t)
        else:
            f = 1.0 if a_t == 1 else 0.0
        num += w * t * f
        den += w * f
    return num / den if den > 0 else a_t / b_t


def _offsets(post):
    i = 0
    for p in post:
        yield i, p
        i += len(p)


def _dec(x: float) -> str:
    return f'{x:.3f}'.replace('.', ',')


def _bayes_notes(stop_reason, gen, asdsf, diag, topo, converged) -> str:
    """Aviso em linguagem clara sobre o que falta para confiar no resultado."""
    gfmt = f'{gen:,}'.replace(',', '.')
    notes = []
    if stop_reason == 'user':
        notes.append(f'MCMC interrompida na geração {gfmt}: o resultado usa as amostras feitas até ali.')
    elif stop_reason == 'time':
        notes.append(f'Tempo máximo atingido na geração {gfmt}.')
    elif stop_reason == 'max':
        notes.append(f'Máximo de gerações atingido ({gfmt}).')
    problems, warn = [], []
    if asdsf > 0.05:
        problems.append(f'as corridas discordam sobre a topologia (ASDSF {_dec(asdsf)}, acima de 0,05)')
    elif asdsf > 0.01:
        problems.append(f'a concordância entre as corridas é só aceitável (ASDSF {_dec(asdsf)}; o ideal é abaixo de 0,01)')
    ess, worst = diag['ess_min'], diag['worst_ess']
    if ess is not None and ess < MIN_ESS:
        warn.append(f'a amostra efetiva é pequena (ESS {round(ess)} em {worst}, abaixo de {MIN_ESS}): '
                        'as amostras são muito correlacionadas entre si')
    psrf, worst_p = diag['psrf_max'], diag['worst_psrf']
    if psrf is not None and psrf > MAX_PSRF:
        warn.append(f'as corridas ainda estimam valores diferentes para {worst_p} '
                        f'(PSRF {_dec(psrf)}, acima de {_dec(MAX_PSRF)})')
    if problems:
        notes.append('A análise NÃO convergiu: ' + '; '.join(problems + warn) + '. As probabilidades posteriores '
                     'são provisórias e podem estar infladas. Rode por mais gerações ou use cadeias aquecidas (MC³).')
    elif converged:
        notes.append('As corridas convergiram na topologia (ASDSF abaixo de 0,01, o critério de parada do '
                     'MrBayes). Isso é necessário, mas não prova a convergência (não existe regra automática '
                     'de parada confiável): confira se o traço da lnL das corridas oscila em torno do mesmo '
                     'nível, sem tendência.')
        if warn:
            notes.append('Atenção aos parâmetros: ' + '; '.join(warn) + '. As médias e os intervalos de 95% '
                         'dos parâmetros do modelo ficam aproximados; para estimá-los bem, rode mais '
                         'gerações (desligue a parada automática ou diminua o alvo do ASDSF).')
        elif ess is not None and ess < GOOD_ESS:
            good = f'{GOOD_ESS:,}'.replace(',', '.')
            notes.append(f'O ESS mínimo ({round(ess)}, em {worst}) basta para as médias, mas os intervalos de '
                         f'credibilidade de 95% ficam aproximados; para publicar, rode até ESS ≥ {good} '
                         '(desligue a parada automática ou aumente as gerações).')
    if topo and topo['samples'] and topo['distinct'] >= 0.9 * topo['samples']:
        notes.append('Quase todas as árvores amostradas são diferentes entre si: a probabilidade de topologias '
                     'inteiras não é confiável; use a probabilidade de cada clado.')
    return ' '.join(notes)


def _quantile(sorted_vals: List[float], q: float) -> float:
    """Quantil por interpolação linear (sorted_vals já ordenada)."""
    if len(sorted_vals) == 1:
        return sorted_vals[0]
    pos = q * (len(sorted_vals) - 1)
    lo = int(pos)
    hi = min(lo + 1, len(sorted_vals) - 1)
    return sorted_vals[lo] + (sorted_vals[hi] - sorted_vals[lo]) * (pos - lo)


def _round_sig(x: float, sig: int = 5) -> float:
    return 0.0 if x == 0 else round(x, max(0, sig - 1 - int(math.floor(math.log10(abs(x))))))


def _param_table(post, diag) -> List[Dict[str, Any]]:
    """Como o sump do MrBayes: média, variância, intervalo de credibilidade de
    95%, mediana, PSRF e ESS de cada parâmetro contínuo."""
    rows = []
    for name in _param_names(post):
        vals = sorted(v for s in _param_series(post, name) for v in s)
        if not vals:
            continue
        k = len(vals)
        mean = sum(vals) / k
        var = sum((v - mean) ** 2 for v in vals) / max(1, k - 1)
        e, r = diag['params'].get(name, (None, None))
        rows.append({
            'name': name, 'mean': _round_sig(mean), 'var': _round_sig(var, 3),
            'lo95': _round_sig(_quantile(vals, 0.025)), 'hi95': _round_sig(_quantile(vals, 0.975)),
            'median': _round_sig(_quantile(vals, 0.5)),
            'psrf': round(r, 3) if r is not None else None, 'ess': round(e) if e is not None else None,
        })
    return rows


def _split_table(post, pp, freq_runs, taxa, outgroup) -> List[Dict[str, Any]]:
    """Como o sumt do MrBayes: para os clados mais frequentes, a probabilidade
    posterior, o desvio padrão da frequência entre as corridas, em quantas
    corridas apareceu, o comprimento médio (e variância) do ramo e o PSRF dele."""
    n = len(taxa)
    og = {s.strip() for s in (outgroup or '').split(',') if s.strip()} & set(taxa)
    og_idx = {i for i, t in enumerate(taxa) if t in og}
    lens_runs: List[Dict[int, List[float]]] = []
    for p in post:
        d: Dict[int, List[float]] = {}
        for smp in p:
            for s, t in smp[2].items():
                d.setdefault(s, []).append(t)
        lens_runs.append(d)
    m = len(freq_runs)
    rows = []
    for s, f in sorted(pp.items(), key=lambda kv: -kv[1])[:SPLIT_TABLE_MAX]:
        side = {i for i in range(n) if s >> i & 1}
        other = set(range(n)) - side
        if og_idx:                                    # mostra o lado sem o outgroup
            show = other if side & og_idx and not other & og_idx else side
        else:
            show = side if len(side) <= len(other) else other
        fs = [fr.get(s, 0.0) for fr in freq_runs]
        mu = sum(fs) / m
        sd = math.sqrt(sum((x - mu) ** 2 for x in fs) / (m - 1)) if m > 1 else 0.0
        lens = [v for d in lens_runs for v in d.get(s, [])]
        lm = sum(lens) / len(lens) if lens else 0.0
        lv = sum((v - lm) ** 2 for v in lens) / max(1, len(lens) - 1) if lens else 0.0
        per_run = [d[s] for d in lens_runs if len(d.get(s, [])) >= 4]
        r = _psrf(per_run) if len(per_run) == m else None
        rows.append({
            'taxa': [taxa[i] for i in sorted(show)], 'pp': round(f, 4), 'sd': round(sd, 4),
            'nruns': sum(1 for x in fs if x > 0), 'brlen_mean': _round_sig(lm, 4),
            'brlen_var': _round_sig(lv, 3), 'psrf': round(r, 3) if r is not None else None,
        })
    return rows


def _topology_sets(post) -> Dict[str, Any]:
    """Conjuntos de credibilidade de topologias (Ronquist et al. 2009, 7.6):
    quantas árvores, das mais prováveis para as menos, somam 50%, 90% e 95% da
    probabilidade posterior."""
    cnt: Dict[frozenset, int] = {}
    for p in post:
        for smp in p:
            key = frozenset(smp[2])
            cnt[key] = cnt.get(key, 0) + 1
    total = sum(cnt.values())
    if not total:
        return {'samples': 0, 'distinct': 0, 'top_pp': None, 'cred50': None, 'cred90': None, 'cred95': None}
    probs = sorted((c / total for c in cnt.values()), reverse=True)
    out = {'samples': total, 'distinct': len(probs), 'top_pp': round(probs[0], 4)}
    for label, target in (('cred50', 0.5), ('cred90', 0.9), ('cred95', 0.95)):
        acc = 0.0
        for i, pr in enumerate(probs, 1):
            acc += pr
            if acc >= target - 1e-12:
                out[label] = i
                break
    return out


def _lnl_trace(runs) -> Dict[str, Any]:
    """lnL ao longo das gerações em cada corrida (com o burn-in), rareada para
    o gráfico: deve virar um "ruído branco" sem tendência depois do burn-in."""
    series, burnin = [], []
    for r in runs:
        smp = r['samples']
        step = max(1, len(smp) // TRACE_POINTS)
        series.append([[x[5], round(x[0], 2)] for x in smp[::step]])
        burnin.append(smp[int(len(smp) * BURNIN_FRAC)][5] if smp else 0)
    return {'series': series, 'burnin': burnin}
