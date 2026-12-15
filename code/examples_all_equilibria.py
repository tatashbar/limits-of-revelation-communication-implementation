#!/usr/bin/env python3
"""Exact checks of the finite examples of Sections 7 and 8 of "The Limits of Revelation"
over all independently mixed ex-post equilibria (enumerate_equilibria.py).

1. Proposition 7, deterministic part: formula (detcover) over every sign class of prices in
   (c_L, v] and every cover of at most four words; then all equilibria of the deterministic
   mechanism built on the optimal prices and cover.
2. Proposition 7, lottery part: all equilibria of the lottery mechanism.
3. Section 8 example: all equilibria without and with the two challenge messages
   (the seller pays the buyer's receipts).
Run from the folder code: python examples_all_equilibria.py   (about 1.5 minutes)
Writes ../results/examples_all_equilibria.json.
"""
import itertools, json, os, pathlib, sys
from fractions import Fraction as F
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from enumerate_equilibria import enumerate_equilibria, build

out = {}
V3 = [F(3)] * 3

# ---------------- Proposition 7: three-service lottery economy -----------------
TYPES = [("L", F(1, 5), [F(1, 5)] * 3), ("A", F(3, 10), [F(1), F(2), F(4)]),
         ("B", F(3, 10), [F(11, 10), F(4), F(4)]), ("C", F(1, 10), [F(4), F(2), F(4)]),
         ("H", F(1, 10), [F(4)] * 3)]
types = [(p, c) for _, p, c in TYPES]
uniform_buyer = [F(1, 3)] * 3


def classes(costs_col, v):
    """One price in every sign class of (c_L, v]: every cost tie and the midpoint of every open interval."""
    lo = min(costs_col)
    pts = sorted(set([c for c in costs_col if lo < c <= v] + [v]))
    reps, prev = [], lo
    for q in pts:
        reps.append((prev + q) / 2)
        reps.append(q)
        prev = q
    return sorted(set(reps))


def compat(cost, p, z):
    return all((c == q) or ((z >> j) & 1) == (1 if c < q else 0) for j, (c, q) in enumerate(zip(cost, p)))


def det_value(p, cover):
    tot = F(0)
    for _, w, c in TYPES:
        ws = [z for z in cover if compat(c, p, z)]
        if not ws:
            return None
        tot += min(sum(w * F(1, 3) * (3 - c[j]) * ((z >> j) & 1) for j in range(3)) for z in ws)
    return tot


best = (F(-1), None, None)
opts = [classes([c[j] for _, _, c in TYPES], F(3)) for j in range(3)]
for p in itertools.product(*opts):
    for r in range(1, 5):
        for cover in itertools.combinations(range(8), r):   # bit j of a word = service j+1
            val = det_value(p, cover)
            if val is not None and val > best[0]:
                best = (val, p, cover)
out["deterministic_formula_max"] = str(best[0])
out["deterministic_formula_argmax_prices"] = [str(x) for x in best[1]]
out["deterministic_formula_argmax_cover_bits"] = list(best[2])

# all equilibria of the deterministic mechanism at p = (3/2, 3/10, 1/2), cover {000, 111, 100}
p = [F(3, 2), F(3, 10), F(1, 2)]
cover = [0, 7, 1]
msgs = [[(z if (w >> z) & 1 else None, F(1) if (w >> z) & 1 else F(0), p[z] if (w >> z) & 1 else F(0))
         for z in range(3)] for w in cover]
U, Vb, W, pi = build(types, uniform_buyer, msgs, V3)
r = enumerate_equilibria(U, Vb, W, pi)
out["deterministic_mechanism_worst"] = str(r["min"])
out["deterministic_mechanism_best"] = str(r["max"])

# all equilibria of the lottery mechanism (messages F, A', B', R; buyer messages = the three services)
full = [(0, F(1), F(3, 2)), (1, F(1), F(2)), (2, F(1), F(3, 2))]
Am = [(0, F(1), F(3, 2)), (1, F(1), F(2)), (None, F(0), F(0))]
Bm = [(0, F(9, 10), F(9, 10) * F(31, 20)), (None, F(0), F(0)), (None, F(0), F(0))]
rej = [(None, F(0), F(0))] * 3
U, Vb, W, pi = build(types, uniform_buyer, [full, Am, Bm, rej], V3)
r = enumerate_equilibria(U, Vb, W, pi)
out["lottery_mechanism_worst"] = str(r["min"])
out["lottery_mechanism_best"] = str(r["max"])
out["lottery_worst_sellers_F_A'_B'_R"] = [[str(v) for v in x] for x in r["argmin"][0]]
out["lottery_worst_buyers"] = [[str(v) for v in y] for y in r["argmin"][1]]
out["first_best"] = str(sum(w * F(1, 3) * sum(max(F(0), 3 - cj) for cj in c) for _, w, c in TYPES))
assert best[0] == F(19, 20) and out["deterministic_mechanism_worst"] == "19/20"
assert out["lottery_mechanism_worst"] == out["lottery_mechanism_best"] == "1031/1000"

# ---------------- Section 8: three-service mixed-reference example ----------
types8 = [(F(1, 5), [F(1, 5)] * 3), (F(3, 5), [F(1), F(2), F(2)]), (F(1, 5), [F(4)] * 3)]
buyer8 = [F(1, 3), F(1, 2), F(1, 6)]
reg = {
    "reject": [(None, F(0), F(0))] * 3,
    "full": [(0, F(1), F(7, 5)), (1, F(1), F(2)), (2, F(1), F(2))],
    "A": [(0, F(4, 5), F(4, 5) * F(13, 8)), (1, F(1), F(2)), (None, F(0), F(0))],
    "B": [(0, F(4, 5), F(4, 5) * F(13, 8)), (None, F(0), F(0)), (2, F(1), F(2))],
}
order = ["reject", "full", "A", "B"]
U, Vb, W, pi = build(types8, buyer8, [reg[s] for s in order], V3)
r = enumerate_equilibria(U, Vb, W, pi)
out["section8_without_challenges_worst"] = str(r["min"])
out["section8_without_challenges_best"] = str(r["max"])
receipt2 = [F(-2), F(-1), F(1), F(-1)]   # buyer receipt against (reject, full, A, B); the buyer pays -receipt
receipt3 = [F(-2), F(-1), F(-1), F(1)]
msgs_ch = [reg[s] + [(None, F(0), -receipt2[i]), (None, F(0), -receipt3[i])] for i, s in enumerate(order)]
U, Vb, W, pi = build(types8, buyer8, msgs_ch, V3)
r = enumerate_equilibria(U, Vb, W, pi)
out["section8_with_challenges_worst"] = str(r["min"])
out["section8_with_challenges_best"] = str(r["max"])
out["section8_worst_sellers_reject_full_A_B"] = [[str(v) for v in x] for x in r["argmin"][0]]
out["section8_best_sellers_reject_full_A_B"] = [[str(v) for v in x] for x in r["argmax"][0]]
assert out["section8_without_challenges_worst"] == "49/50" and out["section8_with_challenges_worst"] == "157/150"

print(json.dumps(out, indent=1))
res = pathlib.Path(__file__).resolve().parents[1] / "results" / "examples_all_equilibria.json"
with open(res, "w", newline="\n") as fh:
    fh.write(json.dumps(out, indent=1) + "\n")
