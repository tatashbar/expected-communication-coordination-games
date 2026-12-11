"""Depth d = 2 hierarchy game: search for experiments with loss <= eps and smaller
worst-recipient Shannon entropy than the text's construction, and measure the
constants in the cut bounds (Lemma 1) on every experiment evaluated.

(a) grid over the tier count r_1 and the number m of main bridges plus one;
(b) random label merges for A and B (fewer, heavier labels), accepted when the exact
    least equilibrium still has loss <= eps and the maximum marginal entropy falls;
(c) for each experiment: Delta = 4p - payoff, f_1 = mass of F_1 atoms adopted in full,
    the largest incident fully adopted G,M mass at one A or B label divided by
    (Delta + f_1), and the largest incident full F_1 mass at one D_1 or A label divided
    by Delta.  The lemma says both ratios are bounded by a game constant C.

All incentives, equilibria and losses are exact rationals; entropies are floats.
Usage: python3 -I check_lower_bound_search.py
"""
import random, time, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # -I drops the script folder
from fractions import Fraction as Q
from collections import defaultdict
from math import log
from check_hierarchy_entropy import build, evaluate, least_equilibrium, value, Lit


def ratios(P, S, p, atoms):
    on, act, g = least_equilibrium(P, S, atoms)
    payoff = sum(x * value(S, s, act[k]) for k, (s, x, _) in enumerate(atoms))
    Delta = 4 * p - payoff
    full = [set(S[s][0]) <= act[k] for k, (s, x, _) in enumerate(atoms)]
    f1 = sum(x for k, (s, x, _) in enumerate(atoms) if s == "F1" and full[k])
    gm = defaultdict(Q)
    fl = defaultdict(Q)
    for k, (s, x, lab) in enumerate(atoms):
        if not full[k]:
            continue
        if s in ("G", "M"):
            for i in ("A", "B"):
                gm[(i, lab[i])] += x
        if s == "F1":
            for i in ("D1", "A"):
                fl[(i, lab[i])] += x
    r1 = max(gm.values()) / (Delta + f1) if gm else Q(0)
    r2 = max(fl.values()) / Delta if fl else Q(0)
    return Delta, f1, float(r1), float(r2)


def merged(atoms, i, a, b):
    out = []
    for s, x, lab in atoms:
        if lab.get(i) == b:
            lab = dict(lab)
            lab[i] = a
        out.append((s, x, lab))
    return out


def grid(eps_k):
    eps = Q(1, 10 ** eps_k)
    L1 = Lit(10.0 ** -eps_k, 1)
    r0 = round(1 / (10.0 ** -eps_k * L1))
    best = None
    rows = []
    for r1 in sorted({max(2, int(r0 * f)) for f in (0.25, 0.5, 1, 2, 4)}):
        for m in (2, 3, 4, 5, 6, 8, 10, 12, 16):
            n = r1 + m + 2
            delta = eps / (40 * n * n * r1)
            P, S, p, atoms, h = build(2, [r1], m, delta)
            ev = evaluate(P, S, p, atoms)
            ok = ev["ok_high"] and ev["ok_low"] and ev["loss"] <= eps
            D, f1, c1, c2 = ratios(P, S, p, atoms)
            rows.append((r1, m, ok, float(ev["loss"] / eps), ev["Hmax"], c1, c2))
            if ok and (best is None or ev["Hmax"] < best[0]):
                best = (ev["Hmax"], r1, m, atoms, P, S, p)
    return best, rows


def main():
    t0 = time.time()
    random.seed(20261211)
    maxc1 = maxc2 = 0.0
    for k in (3, 4):
        eps = Q(1, 10 ** k)
        best, rows = grid(k)
        p = 1 / 7
        L2 = Lit(10.0 ** -k, 2)
        print("eps=1e-%d: grid over (r1, m), feasible = least-equilibrium loss <= eps" % k)
        for r1, m, ok, le, H, c1, c2 in rows:
            maxc1 = max(maxc1, c1)
            maxc2 = max(maxc2, c2)
            print("  r1=%5d m=%2d loss/eps=%8.4f feasible=%d Emax=%.4f  GMratio=%.3f F1ratio=%.3f"
                  % (r1, m, le, ok, H, c1, c2))
        Hb, r1, m, atoms, P, S, pp = best
        print("  best grid point r1=%d m=%d Emax=%.4f; 2pL_2=%.4f; Emax-2pL_2=%.4f"
              % (r1, m, Hb, 2 * p * L2, Hb - 2 * p * L2))
        # (b) random merges of A or B labels
        cur = atoms
        curH = Hb
        tries = 60 if k == 3 else 25
        acc = 0
        for _ in range(tries):
            i = random.choice(("A", "B"))
            labs = sorted({lab[i] for _, _, lab in cur if i in lab})
            if len(labs) < 2:
                continue
            j = random.randrange(len(labs) - 1)
            cand = merged(cur, i, labs[j], labs[j + 1])
            ev = evaluate(P, S, pp, cand)
            D, f1, c1, c2 = ratios(P, S, pp, cand)
            maxc1 = max(maxc1, c1)
            maxc2 = max(maxc2, c2)
            if ev["ok_low"] and ev["loss"] <= eps and ev["Hmax"] < curH - 1e-12:
                cur, curH = cand, ev["Hmax"]
                acc += 1
        print("  merge search: %d tries, %d accepted, Emax %.4f -> %.4f" % (tries, acc, Hb, curH))
    print("largest GM ratio seen %.3f, largest F1 ratio seen %.3f (lemma: bounded by C)" % (maxc1, maxc2))
    print("time %.1fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
