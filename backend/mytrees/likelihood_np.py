"""Verossimilhança vetorizada com NumPy, para a MCMC Bayesiana.

Mesma interface e mesmos resultados de likelihood.LikelihoodTree (parciais
direcionais, reescalonamento e correção Mkv), mas cada parcial é um array
(categorias de taxa × estados × padrões): uma combinação vira duas
multiplicações de matrizes em lote em vez de laços em Python.

Se o NumPy não estiver instalado, HAVE_NUMPY é False e quem chama usa o
motor em Python puro.
"""

import math
from typing import Dict

from .likelihood import LikelihoodTree, MAX_BL, MIN_BL  # noqa: F401  (reexporta limites)

try:
    import numpy as np
    HAVE_NUMPY = True
except ImportError:            # pragma: no cover
    np = None
    HAVE_NUMPY = False

RESCALE_BELOW = 1e-150
PCACHE_MAX = 20000


class NumpyLikelihoodTree(LikelihoodTree):
    """Parciais como arrays (C, K, P), escala como array log por padrão."""

    def __init__(self, data, model, adj, length):
        super().__init__(data, model, adj, length)
        P = data.npat
        self.tip_partials = [(np.array(t, dtype=float).reshape(model.K, P), None) for t in data.tips]
        self._w = np.array(data.weights, dtype=float)
        self._npr = data.npat_real
        self._asc_N = float(sum(data.weights))
        self._model_ref = None
        self._refresh()

    def _refresh(self):
        """Relê os autovalores/vetores do modelo (depois de model.update())."""
        m = self.model
        self._model_ref = m._pcache
        self._V = np.array(m.V, dtype=float)
        self._W = np.array(m.W, dtype=float)
        self._lr = np.outer(np.array(m.rates, dtype=float), np.array(m.lam, dtype=float))   # (C, K)
        self._pi = np.array(m.freqs, dtype=float)[None, :, None]
        self._wc = 1.0 / m.ncat
        self._pc: Dict[float, 'np.ndarray'] = {}

    def pmats(self, t: float):
        """P(t·r_c) para todas as categorias: array (C, K, K)."""
        if self._model_ref is not self.model._pcache:
            self._refresh()
        P = self._pc.get(t)
        if P is None:
            if len(self._pc) > PCACHE_MAX:
                self._pc.clear()
            E = np.exp(self._lr * t)                         # (C, K)
            P = (self._V[None, :, :] * E[:, None, :]) @ self._W
            np.maximum(P, 0.0, out=P)
            self._pc[t] = P
        return P

    def _combine(self, A, tA, B, tB):
        pa, sa = A
        pb, sb = B
        X = (self.pmats(tA) @ pa) * (self.pmats(tB) @ pb)    # (C, K, P)
        if sa is None:
            s = None if sb is None else sb.copy()
        elif sb is None:
            s = sa.copy()
        else:
            s = sa + sb
        mx = X.max(axis=(0, 1))
        low = (mx < RESCALE_BELOW) & (mx > 0.0)
        if low.any():
            X[:, :, low] /= mx[low]
            if s is None:
                s = np.zeros(X.shape[2])
            s[low] += np.log(mx[low])
        return (X, s)

    def edge_eval(self, A, B):
        return (A, B)

    def _site_L(self, ev, t):
        (pa, sa), (pb, sb) = ev
        L = (self._pi * pa * (self.pmats(t) @ pb)).sum(axis=(0, 1)) * self._wc
        if sa is None:
            s = sb
        elif sb is None:
            s = sa
        else:
            s = sa + sb
        return L, s

    def edge_loglik(self, ev, t: float) -> float:
        L, s = self._site_L(ev, t)
        npr = self._npr
        Lr = np.maximum(L[:npr], 1e-300)
        f = float(self._w @ np.log(Lr))
        if s is not None:
            f += float(self._w @ s[:npr])
        if L.shape[0] > npr:                                 # Mkv: padrões constantes fictícios
            D = L[npr:] if s is None else L[npr:] * np.exp(s[npr:])
            f -= self._asc_N * math.log(max(1.0 - float(D.sum()), 1e-300))
        return f
