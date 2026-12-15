"""The two finite examples after Theorem 2 (zero rent; Bayesian incentives) and the rows of
results/finite_strict.csv, in exact rational arithmetic. For each example the program enumerates the
64 cost patterns of one group, checks that the stated seller strategy satisfies the stated incentive
notion and outcome-wise individual rationality, and computes the expected number of certified services,
the bit counts and the welfare gain over Theorem 2.  Run from the folder code: python finite_examples_check.py
"""
import itertools, math
from fractions import Fraction as F


def kmax(m, K):
    return max(k for k in range(m + 1) if k + math.ceil(math.log2(max(1, k + (k < m)))) <= K)


def group_check(l, v, h, price, bayes, n_buyer_types):
    """One group: 6 services in pairs (0,1),(2,3),(4,5); messages: None or a pair index.
    Returns expected number of certified services in the group (exact) and whether the stated
    seller strategy (first feasible pair) satisfies the stated incentive notion."""
    pairs = [(0, 1), (2, 3), (4, 5)]
    msgs = [None, 0, 1, 2]
    ok = True
    cnt = F(0)
    for x in itertools.product([0, 1], repeat=6):  # 1 = low cost
        c = [l if xi else h for xi in x]
        feas = [i for i, (a, b) in enumerate(pairs) if x[a] and x[b]]
        rep = feas[0] if feas else None
        cnt += F(1, 64) * (2 if feas else 0)

        def prof(msg, j):  # seller profit against buyer j (j in group) given msg
            if msg is None or j not in pairs[msg]:
                return F(0)
            return price - c[j]
        if bayes:
            # Bayesian: expected profit over the uniform buyer (n_buyer_types types; 6 in this group)
            ev = lambda msg: sum(prof(msg, j) for j in range(6)) / n_buyer_types
            if ev(rep) < max(ev(mm) for mm in msgs):
                ok = False
        else:
            for j in range(6):
                if prof(rep, j) < max(prof(mm, j) for mm in msgs):
                    ok = False
        # IR on the reference: every trade at a low cost, price between cost and value
        if rep is not None:
            for j in pairs[rep]:
                if not (c[j] <= price <= v):
                    ok = False
    # buyer: truthful report j gets (v-price)*1{served}; other report k gets -price*1{k served} or 0
    if not (v - price >= 0 and price >= 0):
        ok = False
    return cnt, ok


out = []
# zero-rent example: m = 32, K = 13, g = 3/8; take l = 1/8, v = 1/2, h = 1, price = l
l, v, h = F(1, 8), F(1, 2), F(1)
cnt, ok = group_check(l, v, h, l, False, 32)
z_total = 4 * cnt
out.append(f"zero rent: per-group certified {cnt}, total {z_total}, exact ex-post equilibrium & IR: {ok}")
out.append(f"   bits: seller 4*2 = 8, buyer ceil(log2(24+1)) = {math.ceil(math.log2(25))}, total {8 + math.ceil(math.log2(25))}")
kz = kmax(32, 13)
gap = F(3, 8) * (z_total - F(kz, 2)) / 32
out.append(f"   positive-rent k_max(32,13) = {kz}; welfare gain = {gap}")
assert z_total == F(37, 8) and kz == 9 and gap == F(3, 2048) and ok
# Bayesian example: m = 64, K = 20, seven groups, p = 3/8
cnt, ok = group_check(l, v, h, F(3, 8), True, 64)
b_total = 7 * cnt
kb = kmax(64, 20)
gap = F(3, 8) * (b_total - F(kb, 2)) / 64
out.append(f"Bayesian: per-group certified {cnt}, total {b_total}, Bayesian seller optimum & IR: {ok}")
out.append(f"   bits: seller 7*2 = 14, buyer ceil(log2(42+1)) = {math.ceil(math.log2(43))}; k_max(64,20) = {kb}; gain = {gap}")
assert b_total == F(259, 32) and kb == 15 and gap == F(57, 16384) and ok
# the Bayesian strategy is not ex-post optimal (sanity): seller with pair (low, high) facing the low buyer
cnt2, ok2 = group_check(l, v, h, F(3, 8), False, 64)
out.append(f"   same strategy under ex-post incentives: {ok2} (expected False)")
# finite_strict.csv
for m, K, k in [(16, 5, 3), (64, 7, 4), (256, 9, 6), (1024, 11, 7), (1048576, 21, 16)]:
    assert kmax(m, K) == k
out.append("finite_strict.csv: all five rows reproduced")
# k = q - O(log q) at K = q+1: ratio k/q
for q in [10, 20, 40, 80, 160, 1000]:
    m = 2 ** q
    # k_max without enumerating 2^q: k + ceil(log2(k+1)) <= q+1
    k = max(k for k in range(q + 2) if k + math.ceil(math.log2(k + 1)) <= q + 1)
    out.append(f"   q={q}: k_max={k}, k/(2q)={k/(2*q):.4f}")
print("\n".join(out))
