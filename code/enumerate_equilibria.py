#!/usr/bin/env python3
"""Exact enumeration of all independently mixed ex-post equilibria of a small
finite mechanism (seller types x buyer types). A second enumerator besides
equilibria.py, which can handle the larger examples of Sections 7 and 8 and also
returns the best equilibrium. Used by examples_all_equilibria.py.

Method: support enumeration with allowed (not exact) supports.
  x_theta in Delta(A_theta), every s in A_theta a best reply of theta against
  every y_j; y_j in Delta(D_j), every z in D_j a best reply of j against every
  x_theta.  For fixed supports the equilibrium set is a product of polytopes;
  the minimum (and maximum) of expected welfare is attained at vertices.
Pruning uses floating-point LPs whose constraints are relaxed by 1e-9, so a
support system is discarded only if even the relaxed system is infeasible;
every surviving polytope is then enumerated exactly with Fractions, so the
reported values are exact.
"""
from fractions import Fraction as F
from itertools import combinations, product
import numpy as np
from scipy.optimize import linprog

TOL = 1e-9


def nonempty_subsets(n):
    return [c for k in range(1, n + 1) for c in combinations(range(n), k)]


def lp_feasible(rows, support, n):
    """Is there x >= 0 supported on `support`, sum 1, row.x >= -TOL for all rows?"""
    d = len(support)
    if not rows:
        return True
    A = np.array([[-float(r[i]) for i in support] for r in rows])
    b = np.full(len(rows), TOL)
    res = linprog(np.zeros(d), A_ub=A, b_ub=b, A_eq=np.ones((1, d)), b_eq=[1.0],
                  bounds=[(0, None)] * d, method="highs")
    return res.status == 0


def solve(M, rhs):
    n = len(rhs)
    A = [list(r) + [y] for r, y in zip(M, rhs)]
    for i in range(n):
        p = next((k for k in range(i, n) if A[k][i] != 0), None)
        if p is None:
            return None
        A[i], A[p] = A[p], A[i]
        piv = A[i][i]
        A[i] = [v / piv for v in A[i]]
        for k in range(n):
            if k != i and A[k][i] != 0:
                f = A[k][i]
                A[k] = [a - f * b for a, b in zip(A[k], A[i])]
    return [A[i][-1] for i in range(n)]


def exact_vertices(rows, support, n):
    d = len(support)
    R = []
    seen = set()
    for r in rows:
        t = tuple(r[i] for i in support)
        if any(t) and t not in seen:
            seen.add(t)
            R.append(t)
    allrows = R + [tuple(F(int(i == j)) for i in range(d)) for j in range(d)]
    out = set()
    for act in combinations(allrows, d - 1):
        x = solve([tuple([F(1)] * d)] + list(act), [F(1)] + [F(0)] * (d - 1))
        if x is None:
            continue
        if any(v < 0 for v in x):
            continue
        if any(sum(a * b for a, b in zip(r, x)) < 0 for r in R):
            continue
        full = [F(0)] * n
        for i, v in zip(support, x):
            full[i] = v
        out.add(tuple(full))
    return sorted(out)


def enumerate_equilibria(U, V, W, pi, verbose=False):
    """U[t][s][z] seller payoff, V[j][s][z] buyer payoff, W[t][j][s][z] welfare,
    pi[t][j] prior.  Returns min and max expected welfare over all ex-post
    equilibria, witnesses, and counts."""
    nt, nj = len(U), len(V)
    ns, nb = len(U[0]), len(U[0][0])
    SS, BB = nonempty_subsets(ns), nonempty_subsets(nb)

    def buyer_rows(j, D):   # constraints on a seller mix x (indexed by s)
        return [[V[j][s][z] - V[j][s][zp] for s in range(ns)] for z in D for zp in range(nb)]

    def seller_rows(t, A):  # constraints on a buyer mix y (indexed by z)
        return [[U[t][s][z] - U[t][sp][z] for z in range(nb)] for s in A for sp in range(ns)]

    okP = {(A, j, D): lp_feasible(buyer_rows(j, D), A, ns) for A in SS for j in range(nj) for D in BB}
    okR = {(D, t, A): lp_feasible(seller_rows(t, A), D, nb) for D in BB for t in range(nt) for A in SS}

    best = {"min": None, "max": None, "argmin": None, "argmax": None}
    leaves = 0
    exact_nonempty = 0
    for Dprof in product(BB, repeat=nj):
        cand = [A for A in SS if all(okP[(A, j, Dprof[j])] for j in range(nj))]
        if not cand:
            continue
        rowsP = [r for j in range(nj) for r in buyer_rows(j, Dprof[j])]
        candP = [A for A in cand if lp_feasible(rowsP, A, ns)]
        per_type = [[A for A in candP if all(okR[(Dprof[j], t, A)] for j in range(nj))] for t in range(nt)]
        if any(not c for c in per_type):
            continue
        vcache = {}
        def dfs(t, rows, prefix):
            # depth-first over seller types; prune as soon as some buyer polytope is empty
            if t == nt:
                yield tuple(prefix), rows
                return
            for A in per_type[t]:
                rows2 = rows + seller_rows(t, A)
                if all(lp_feasible(rows2, Dprof[j], nb) for j in range(nj)):
                    yield from dfs(t + 1, rows2, prefix + [A])

        for Aprof, rowsR in dfs(0, [], []):
            leaves += 1
            X = []
            for A in Aprof:
                if A not in vcache:
                    vcache[A] = exact_vertices(rowsP, A, ns)
                X.append(vcache[A])
            if any(not v for v in X):
                continue
            Y = [exact_vertices(rowsR, Dprof[j], nb) for j in range(nj)]
            if any(not v for v in Y):
                continue
            exact_nonempty += 1
            for ys in product(*Y):
                def val(t, x):
                    return sum(pi[t][j] * x[s] * ys[j][z] * W[t][j][s][z]
                               for j in range(nj) for s in range(ns) if x[s]
                               for z in range(nb) if ys[j][z])
                lo = [min(X[t], key=lambda x: val(t, x)) for t in range(nt)]
                hi = [max(X[t], key=lambda x: val(t, x)) for t in range(nt)]
                vlo = sum(val(t, x) for t, x in enumerate(lo))
                vhi = sum(val(t, x) for t, x in enumerate(hi))
                if best["min"] is None or vlo < best["min"]:
                    best["min"], best["argmin"] = vlo, (lo, list(ys), Aprof, Dprof)
                if best["max"] is None or vhi > best["max"]:
                    best["max"], best["argmax"] = vhi, (hi, list(ys), Aprof, Dprof)
    best["leaves"] = leaves
    best["exact_nonempty_support_profiles"] = exact_nonempty
    return best


def build(types, buyer_prob, msgs, v):
    """types: list of (prob, costs); msgs[s][z] = (k or None, prob of trade, expected transfer T)
    where k is the service traded (None for no trade)."""
    nt, nj = len(types), len(buyer_prob)
    ns, nb = len(msgs), len(msgs[0])
    U = [[[msgs[s][z][2] - (types[t][1][msgs[s][z][0]] * msgs[s][z][1] if msgs[s][z][0] is not None else 0)
           for z in range(nb)] for s in range(ns)] for t in range(nt)]
    V = [[[(v[j] * msgs[s][z][1] if msgs[s][z][0] == j else 0) - msgs[s][z][2]
           for z in range(nb)] for s in range(ns)] for j in range(nj)]
    W = [[[[((v[j] if msgs[s][z][0] == j else 0) - types[t][1][msgs[s][z][0]]) * msgs[s][z][1]
            if msgs[s][z][0] is not None else F(0)
            for z in range(nb)] for s in range(ns)] for j in range(nj)] for t in range(nt)]
    pi = [[types[t][0] * buyer_prob[j] for j in range(nj)] for t in range(nt)]
    return U, V, W, pi
