"""Generic case (Theorem 2): polynomial kernel plus two-sided geometric start times on
20 random two-player games; does the worst-recipient entropy stay bounded as the
approximation error falls?

Each game: states G (prior p) and L (prior 1-p), players A, B with binary actions.
Gains of adopting: in G, g_i0 > 0 if the other is low and g_i1 > g_i0 if the other is
high; in L, l_i0 < 0 if the other is low and l_i1 > 0 if the other is high.
Target law: both adopt on all of G and on mass x1 + x2 of L, nobody adopts on the
rest of L, where three ordered atoms (G with order B,A mass p; L with order A,B mass
x1; L with order B,A mass x2) have zero aggregate gain for each player (binding rows).
Construction as in the text: kernel q(X) with M(X) q(X) = 0 and q(1) = 1 from the
adjugate of a 2x2 minor; convolution with rho_t ~ r^-|t|; truncation to |t| <= T;
the truncation's negative boundary gains are covered by moving a delta share of the
G mass onto pairs of existing labels (G gains are positive for both players).
Exact rationals for all incentives; the least equilibrium is computed from scratch
(start all low, switch strictly profitable types, repeat).  Entropy: natural log.
Usage: python3 -I check_generic_geometric.py
"""
import random, time
from fractions import Fraction as Q
from collections import defaultdict
from math import log


def padd(*ps):
    out = defaultdict(Q)
    for a in ps:
        for k, v in a.items():
            out[k] += v
    return {k: v for k, v in out.items() if v}


def pmul(a, b):
    out = defaultdict(Q)
    for i, v in a.items():
        for j, w in b.items():
            out[i + j] += v * w
    return {k: v for k, v in out.items() if v}


def psc(a, c):
    return {k: c * v for k, v in a.items() if c * v}


def random_game(rng):
    while True:
        p = Q(rng.randint(1, 4), 10)
        gA0, gB0 = Q(rng.randint(1, 10), 10), Q(rng.randint(1, 10), 10)
        gA1, gB1 = gA0 + Q(rng.randint(1, 10), 10), gB0 + Q(rng.randint(1, 10), 10)
        lA0, lB0 = -Q(rng.randint(5, 30), 10), -Q(rng.randint(5, 30), 10)
        lA1, lB1 = Q(rng.randint(1, 15), 10), Q(rng.randint(1, 15), 10)
        # A: p*gA1 + x1*lA0 + x2*lA1 = 0 ; B: p*gB0 + x1*lB1 + x2*lB0 = 0
        det = lA0 * lB0 - lA1 * lB1
        if det == 0:
            continue
        x1 = (-p * gA1 * lB0 + p * gB0 * lA1) / det
        x2 = (-lA0 * p * gB0 + lB1 * p * gA1) / det
        if x1 > 0 and x2 > 0 and x1 + x2 <= Q(9, 10) * (1 - p):
            return dict(p=p, g={("G", "A"): (gA0, gA1), ("G", "B"): (gB0, gB1),
                                ("L", "A"): (lA0, lA1), ("L", "B"): (lB0, lB1)},
                        x1=x1, x2=x2)


def gain(gm, s, i, other_high):
    return gm["g"][(s, i)][1 if other_high else 0]


def kernel(gm):
    states = ["G", "L", "L"]
    orders = [("B", "A"), ("A", "B"), ("B", "A")]
    masses = [gm["p"], gm["x1"], gm["x2"]]
    M = [[{orders[j].index(i): masses[j] * gain(gm, states[j], i, orders[j].index(i) == 1)}
          for j in range(3)] for i in ("A", "B")]
    assert all(sum(sum(P.values()) for P in row) == 0 for row in M)
    b0, b1 = M[0][1], M[0][2]
    c0, c1 = M[1][1], M[1][2]
    D = padd(pmul(b0, c1), psc(pmul(b1, c0), -1))
    D1 = sum(D.values())
    if D1 == 0:
        return None
    q = [psc(D, 1 / D1),
         psc(padd(pmul(b1, M[1][0]), psc(pmul(c1, M[0][0]), -1)), 1 / D1),
         psc(padd(pmul(c0, M[0][0]), psc(pmul(b0, M[1][0]), -1)), 1 / D1)]
    assert all(sum(f.values()) == 1 for f in q)
    assert not any(padd(*(pmul(x, y) for x, y in zip(row, q))) for row in M)
    return states, orders, masses, q


def least_eq(gm, atoms):
    """atoms: list of (state, mass, (tA, tB)); None is the low label."""
    types = defaultdict(list)
    for k, (s, m, ab) in enumerate(atoms):
        types[("A", ab[0])].append(k)
        types[("B", ab[1])].append(k)
    on = set()
    while True:
        new = set()
        for t, ks in types.items():
            if t in on:
                continue
            i = t[0]
            j = 1 if i == "A" else 0
            other = "B" if i == "A" else "A"
            v = sum(atoms[k][1] * gain(gm, atoms[k][0], i, (other, atoms[k][2][j]) in on)
                    for k in ks)
            if v > 0:
                new.add(t)
        if not new:
            return on
        on |= new


def experiment(gm, ker, T, r):
    states, orders, masses, q = ker
    p = gm["p"]
    rho = lambda t: (r - 1) / (r + 1) * r ** (-abs(t))
    law = defaultdict(Q)
    for j, (m, f) in enumerate(zip(masses, q)):
        seq = {t: sum(v * rho(t - k) for k, v in f.items()) for t in range(-T, T + 1)}
        if min(seq.values()) <= 0:
            return None
        z = sum(seq.values())
        for t, v in seq.items():
            ab = tuple(t + orders[j].index(i) for i in ("A", "B"))
            law[(states[j], ab)] += m * v / z
    law[("L", (None, None))] += 1 - sum(masses)
    # ordered gains (other earlier = high) and their deficits
    g = {"A": defaultdict(Q), "B": defaultdict(Q)}
    for (s, ab), v in law.items():
        if ab[0] is None:
            continue
        for x, i in enumerate(("A", "B")):
            g[i][ab[x]] += v * gain(gm, s, i, ab[1 - x] < ab[x])
    small = rho(T)
    gmin = {i: gm["g"][("G", i)][0] for i in g}   # smallest G gain, positive
    need = {i: {t: (max(Q(0), -v) + small / len(g[i])) / gmin[i] for t, v in g[i].items()}
            for i in g}
    delta = 4 * max(sum(need[i].values()) for i in need) / p
    if not (0 < delta < 1):
        return None
    pat = defaultdict(Q, {k: (1 - delta) * v for k, v in law.items()})
    pat[("L", (None, None))] += delta * (1 - p)
    # G mass delta*p on pairs of existing labels: each A label a gets an atom
    # (a, b*) of mass need_A[a], each B label b an atom (a*, b) of mass need_B[b]
    # (G gains are at least g_i0 > 0 whatever the other does); the rest at (a*, b*).
    a_star, b_star = min(need["A"]), min(need["B"])
    for a, x in need["A"].items():
        pat[("G", (a, b_star))] += x
    for b, y in need["B"].items():
        pat[("G", (a_star, b))] += y
    rest = delta * p - sum(need["A"].values()) - sum(need["B"].values())
    assert rest > 0
    pat[("G", (a_star, b_star))] += rest
    atoms = [(s, m, ab) for (s, ab), m in pat.items() if m]
    assert sum(m for _, m, _ in atoms) == 1
    on = least_eq(gm, atoms)
    # outcome law and its distance to the target
    out = defaultdict(Q)
    for s, m, ab in atoms:
        out[(s, ("A", ab[0]) in on, ("B", ab[1]) in on)] += m
    tgt = {("G", True, True): p, ("L", True, True): gm["x1"] + gm["x2"],
           ("L", False, False): 1 - p - gm["x1"] - gm["x2"]}
    tv = sum(abs(out.get(k, 0) - tgt.get(k, 0)) for k in set(out) | set(tgt)) / 2
    margA, margB, joint = defaultdict(Q), defaultdict(Q), defaultdict(Q)
    for s, m, ab in atoms:
        margA[ab[0]] += m; margB[ab[1]] += m; joint[ab] += m
    H = lambda d: -sum(float(v) * log(float(v)) for v in d.values() if v)
    return float(tv), max(H(margA), H(margB)), H(joint), max(len(margA), len(margB))


def main():
    import sys
    sys.stdout.reconfigure(line_buffering=True)
    t0 = time.time()
    rng = random.Random(20261211)
    done = 0
    bounded = 0
    while done < 20:
        gm = random_game(rng)
        ker = kernel(gm)
        if ker is None:
            continue
        res = None
        for r in (Q(3, 2), Q(6, 5), Q(11, 10), Q(21, 20)):
            rows = []
            scale = max(1, round(log(1.5) / log(float(r))))  # heavier tails need wider windows
            for T in (8 * scale, 16 * scale, 32 * scale, 48 * scale):
                e = experiment(gm, ker, T, r)
                if e is None:
                    rows = None
                    break
                rows.append((T,) + e)
            if rows:
                res = (r, rows)
                break
        if res is None:
            print("game skipped (no positive geometric smoothing found among r tried):",
                  {k: str(v) for k, v in gm.items() if k != "g"})
            continue
        done += 1
        r, rows = res
        neg = any(v < 0 for f in ker[3] for v in f.values())
        print("game %2d p=%s x1=%s x2=%s r=%s signed kernel=%s" %
              (done, gm["p"], gm["x1"], gm["x2"], r, neg))
        for T, tv, Hm, HJ, K in rows:
            print("   T=%2d TV error=%.3e Emax=%.4f EJ=%.4f labels=%d" % (T, tv, Hm, HJ, K))
        # entropy settles: last two windows differ by < 0.01 while the error falls
        if abs(rows[-1][2] - rows[-2][2]) < 0.01 and rows[-1][1] < rows[-2][1] < rows[0][1]:
            bounded += 1
    print("%d of 20 games: TV error falls with T and Emax settles (last two windows "
          "differ by < 0.01)" % bounded)
    print("time %.1fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
