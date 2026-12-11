"""Hierarchy game of depth d: low-entropy experiments, least equilibrium, loss, entropies.

The game is the payoff table of Section 4 (the same table as in the companion paper);
the code shares nothing with check_entropy_construction.py.  All masses, gains, the least equilibrium and the payoff loss are
exact rationals.  Entropies are floating-point natural logarithms of exact masses.

Part 1 builds finite strict experiments for d = 2 and d = 3 along the text's
Shannon schedule t_0 = eps, t_j = 1/L_j, r_j = ceil(t_j/t_{j-1}), m = ceil(C0 L_l),
and along the Renyi schedule of Theorem 4 (alpha = 1/2).  Strictness: the text
spends the fraction xi of incoming credit; here every chain step spends the incoming
credit minus a fixed rational delta (same idea, keeps denominators small).

Part 2 evaluates the weak (xi = 1) construction in closed form for very small eps
(log-space), to see whether E_max - 2 p L_d stays bounded.

Usage: python3 -I check_hierarchy_entropy.py
"""
from fractions import Fraction as Q
from collections import defaultdict
from math import log, ceil, exp, prod
import sys, time


# ---------------------------------------------------------------- the game
def game(d):
    l = d - 1
    P = ["A", "B"] + [x + str(j) for j in range(1, l + 1) for x in ("C", "D")]
    S = {"G": (["A", "B"], [1, 1], Q(1)),
         "M": (["B", "A"], [-1, -1], Q(3)),
         "H": (["A", "C1"], [-2, 1], Q(1, 2)),
         "W": (["B"], [-1], Q(1))}
    for j in range(1, l + 1):
        S["E%d" % j] = (["C%d" % j, "D%d" % j], [-1, 1], Q(1))
        if j < l:
            S["F%d" % j] = (["D%d" % j, "A", "C%d" % j, "C%d" % (j + 1)], [-1, -2, 1, 1], Q(1))
        else:
            S["F%d" % j] = (["D%d" % j, "A", "C%d" % j], [-1, -1, 1], Q(1))
        S["U%d" % j] = (["C%d" % j], [-1], Q(2))
    p = Q(1, 4 + 3 * l)
    assert len(S) == 4 + 3 * l
    return P, S, p


def gain(S, s, i, act):
    order, g, _ = S[s]
    if i not in order:
        return -10
    k = order.index(i)
    return g[k] - 10 * sum(1 for x in order[:k] if x not in act)


def value(S, s, act):
    order, _, v = S[s]
    return Q(len(act), 10) + ((v - Q(len(order), 10)) if all(x in act for x in order) else 0)


# ---------------------------------------------------------------- least equilibrium
def least_equilibrium(P, S, atoms):
    """atoms: list of (state, mass, {player: label>0}); label 0 is the pooled low label.
    Start all types at 0; switch any type whose expected gain (times probability) is
    strictly positive; repeat.  Indifferent types stay low.  Returns active sets."""
    rows = defaultdict(list)
    for k, (s, m, lab) in enumerate(atoms):
        for i in P:
            rows[(i, lab.get(i, 0))].append(k)
    act = [set() for _ in atoms]
    g = {t: sum(atoms[k][1] * gain(S, atoms[k][0], t[0], act[k]) for k in ks)
         for t, ks in rows.items()}
    on = set()
    stack = [t for t in g if g[t] > 0]
    while stack:
        t = stack.pop()
        if t in on or g[t] <= 0:
            continue
        on.add(t)
        i = t[0]
        for k in rows[t]:
            s, m, lab = atoms[k]
            old = set(act[k])
            act[k].add(i)
            for j in P:
                if j == i:
                    continue
                tj = (j, lab.get(j, 0))
                if tj in on:
                    continue
                dg = m * (gain(S, s, j, act[k]) - gain(S, s, j, old))
                if dg:
                    g[tj] += dg
                    if g[tj] > 0:
                        stack.append(tj)
    return on, act, g


# ---------------------------------------------------------------- construction
def build(d, rs, m, delta):
    """Flexible strict construction of the text, chain steps spend credit - delta."""
    P, S, p = game(d)
    l = d - 1
    a = {j: (2 if j < l else 1) for j in range(1, l + 1)}
    h = p / (m * (2 + sum(a[j] * prod(rs[:j]) for j in range(1, l + 1))))
    w = [h * prod(rs[:j]) for j in range(0, l + 1)]
    u = 2 * h + sum(a[j] * w[j] for j in range(1, l + 1))
    assert m * u == p
    cnt = defaultdict(int)
    atoms = []

    def lab(i):
        cnt[i] += 1
        return cnt[i]

    def add(s, mass, labels):
        assert mass > 0
        assert sorted(labels) == sorted(S[s][0])
        atoms.append((s, mass, dict(labels)))

    A0 = lab("A")
    openG = [(A0, 2 * h)]
    Hm = h - delta
    parents = []  # pending F_{j-1} packets: (mass, D label, A label, C_{j-1} label)
    for j in range(1, l + 1):
        C, D = "C%d" % j, "D%d" % j
        prevF = None
        Fs = []
        for r in range(rs[j - 1]):
            c = lab(C)
            if r == 0:
                if j == 1:
                    add("H", Hm, {"A": A0, C: c})
                    credit = Hm
                else:
                    credit = Q(0)
                    for (fm, dl, al, cl) in parents:
                        add("F%d" % (j - 1), fm, {"D%d" % (j - 1): dl, "A": al,
                                                  "C%d" % (j - 1): cl, C: c})
                        credit += fm
            else:
                credit = prevF[0]
                Fs.append((prevF[0], prevF[1], prevF[2], c))
            e = credit - delta
            dl = lab(D)
            add("E%d" % j, e, {C: c, D: dl})
            f = e - delta
            al = lab("A")
            openG.append((al, a[j] * w[j - 1]))
            prevF = (f, dl, al)
        tail = lab(C)
        Fs.append((prevF[0], prevF[1], prevF[2], tail))
        add("U%d" % j, prevF[0] - delta, {C: tail})
        parents = Fs
    for (fm, dl, al, cl) in parents:
        add("F%d" % l, fm, {"D%d" % l: dl, "A": al, "C%d" % l: cl})
    assert sum(x for _, x in openG) == u
    for k in range(m):
        b = lab("B")
        stock = Q(0)
        for (al, x) in openG:
            add("G", x, {"A": al, "B": b})
            stock += x
        if k < m - 1:
            al = lab("A")
            add("M", stock - delta, {"B": b, "A": al})
            openG = [(al, u)]
        else:
            add("W", stock - delta, {"B": b})
    tot = defaultdict(Q)
    for s, x, _ in atoms:
        tot[s] += x
    for s in S:
        assert tot[s] <= p, (s, float(tot[s]), float(p))
        if tot[s] < p:
            atoms.append((s, p - tot[s], {}))
    assert sum(x for _, x, _ in atoms) == 1
    return P, S, p, atoms, h


def evaluate(P, S, p, atoms):
    on, act, g = least_equilibrium(P, S, atoms)
    intended = {(i, t) for _, _, lab in atoms for i, t in lab.items()}
    # every intended high type is active, no low type is active
    ok_high = intended <= on
    ok_low = all(t[1] != 0 for t in on)
    payoff = sum(x * value(S, s, act[k]) for k, (s, x, _) in enumerate(atoms))
    loss = 4 * p - payoff
    marg = {i: defaultdict(Q) for i in P}
    joint = defaultdict(Q)
    for k, (s, x, lab) in enumerate(atoms):
        tup = tuple(lab.get(i, 0) for i in P)
        joint[tup] += x
        for i in P:
            marg[i][lab.get(i, 0)] += x

    def H(dist):
        return -sum(float(v) * log(float(v)) for v in dist.values() if v)

    def Hhalf(dist):
        return 2 * log(sum(float(v) ** 0.5 for v in dist.values() if v))
    Hm = {i: H(marg[i]) for i in P}
    return dict(ok_high=ok_high, ok_low=ok_low, loss=loss, Hmax=max(Hm.values()),
                argmax=max(Hm, key=Hm.get), Hsum=sum(Hm.values()), HJ=H(joint),
                Rhalf=max(Hhalf(marg[i]) for i in P),
                K=max(len(marg[i]) for i in P), HA=Hm["A"], HB=Hm["B"])


def Lit(eps, j):
    x = 1 / eps
    for _ in range(j):
        x = log(x)
    return x


def shannon_schedule(d, eps, C0=1):
    l = d - 1
    t = [eps] + [1 / Lit(eps, j) for j in range(1, l + 1)]
    rs = [ceil(t[j] / t[j - 1]) for j in range(1, l + 1)]
    m = ceil(C0 * Lit(eps, l))
    return rs, m


def renyi_schedule(d, eps, alpha, C0=1):
    l = d - 1
    r = 1 - alpha
    Sd = sum(r ** k for k in range(d))
    zeta = r ** d / Sd
    beta = [1.0]
    for j in range(1, l + 1):
        beta.append(r * beta[-1] - zeta)
    rs = [ceil(eps ** (beta[j] - beta[j - 1])) for j in range(1, l + 1)]
    m = ceil(C0 * eps ** (-beta[l]))
    return rs, m


def run_case(d, eps, rs, m):
    # delta small enough for the strict waste (order (sum r)^2 * delta) to fit eps/2
    n = sum(rs) + m + 2
    delta = eps / (40 * n * n * prod(rs))
    t0 = time.time()
    P, S, p, atoms, h = build(d, rs, m, delta)
    ev = evaluate(P, S, p, atoms)
    return h, ev, time.time() - t0


def part1():
    print("PART 1: finite strict experiments, exact least equilibrium and loss")
    for d, ks in ((2, (2, 3, 4, 5)), (3, (3, 4, 5))):
        _, _, p = game(d)
        print("d=%d  p=%s  (columns: eps, r_j, m, max labels, loss/eps, (3/2)h/eps, "
              "Emax, 2pL_d, Emax-2pL_d, Esum-4pL_d, EJ-2pL_d, Hhalf_max)" % (d, p))
        for k in ks:
            eps = Q(1, 10 ** k)
            rs, m = shannon_schedule(d, 10.0 ** -k)
            h, ev, dt = run_case(d, eps, rs, m)
            assert ev["ok_high"] and ev["ok_low"], ev
            assert 0 < ev["loss"] <= eps, float(ev["loss"] / eps)
            Ld = Lit(10.0 ** -k, d)
            pf = float(p)
            print("  eps=1e-%d r=%s m=%d K=%d loss/eps=%.4f 1.5h/eps=%.4f Emax=%.4f(%s) "
                  "2pLd=%.4f Emax-2pLd=%.4f Esum-4pLd=%.4f EJ-2pLd=%.4f Hhalf=%.4f [%.1fs]"
                  % (k, rs, m, ev["K"], float(ev["loss"] / eps), float(Q(3, 2) * h / eps),
                     ev["Hmax"], ev["argmax"], 2 * pf * Ld, ev["Hmax"] - 2 * pf * Ld,
                     ev["Hsum"] - 4 * pf * Ld, ev["HJ"] - 2 * pf * Ld, ev["Rhalf"], dt))
            sys.stdout.flush()
    print("PART 1b: Renyi order 1/2 schedule; coefficient r^(d-1)/S_d of log(1/eps)")
    for d, ks in ((2, (2, 3, 4, 5, 6)), (3, (3, 4, 5, 6))):
        r = 0.5
        coef = r ** (d - 1) / sum(r ** k for k in range(d))
        print("d=%d coefficient=%.6f" % (d, coef))
        for k in ks:
            eps = Q(1, 10 ** k)
            for C0 in (1, 2, 4, 8, 16):   # the text: "for large fixed C0"
                rs, m = renyi_schedule(d, 10.0 ** -k, 0.5, C0)
                h, ev, dt = run_case(d, eps, rs, m)
                if 0 < ev["loss"] <= eps:
                    break
            assert ev["ok_high"] and ev["ok_low"]
            assert 0 < ev["loss"] <= eps
            print("  eps=1e-%d C0=%d r=%s m=%d loss/eps=%.4f Hhalf_max=%.4f coef*log(1/eps)=%.4f "
                  "difference=%.4f  Shannon Emax=%.4f [%.1fs]"
                  % (k, C0, rs, m, float(ev["loss"] / eps), ev["Rhalf"], coef * k * log(10),
                     ev["Rhalf"] - coef * k * log(10), ev["Hmax"], dt))
            sys.stdout.flush()


# ---------------------------------------------------------------- closed form (weak)
def lse(xs):
    mx = max(xs)
    return mx + log(sum(exp(x - mx) for x in xs))


def weak_closed_form(d, logeps):
    """Weak construction (xi = 1), loss exactly (3/2)h.  Categories (count, log mass)."""
    l = d - 1
    p = 1.0 / (4 + 3 * l)
    L = [None, logeps]          # L_1 = log(1/eps) = -log eps ... logeps = log(1/eps)
    for j in range(2, d + 1):
        L.append(log(L[-1]))
    # log t_j: t_0 = eps, t_j = 1/L_j ; log r_j = log t_j - log t_{j-1} (ceil ignored)
    logt = [-logeps] + [-log(L[j]) for j in range(1, l + 1)]
    logr = [None] + [logt[j] - logt[j - 1] for j in range(1, l + 1)]
    r = [None] + [exp(x) if x < 700 else float("inf") for x in logr[1:]]
    m = max(2, ceil(L[l]))
    a = {j: (2 if j < l else 1) for j in range(1, l + 1)}
    logprod = [0.0]
    for j in range(1, l + 1):
        logprod.append(logprod[-1] + logr[j])
    logden = lse([log(2)] + [log(a[j]) + logprod[j] for j in range(1, l + 1)])
    logh = log(p) - log(m) - logden
    logw = [logh + logprod[j] for j in range(0, l + 1)]
    logu = log(p) - log(m)

    def ent(cats):  # cats: list of (log count, log mass per label); plus low remainder
        tot = 0.0
        H = 0.0
        for lc, lm in cats:
            mass = exp(lc + lm)
            tot += mass
            H += -mass * lm
        rest = 1 - tot
        if rest > 0:
            H += -rest * log(rest)
        return H, tot
    A = [(0.0, log(3) + logh)] + [(logr[j], log(a[j] + 1) + logw[j - 1]) for j in range(1, l + 1)] \
        + [(log(m - 1), log(2) + logu)]
    B = [(log(m), log(2) + logu)]
    out = {"A": ent(A)[0], "B": ent(B)[0]}
    for j in range(1, l + 1):
        Cc = [(log(exp(logr[j]) + 1) if logr[j] < 700 else logr[j], log(2) + logw[j - 1])]
        Dd = [(logr[j], log(2) + logw[j - 1])]
        out["C%d" % j] = ent(Cc)[0]
        out["D%d" % j] = ent(Dd)[0]
    Emax = max(out.values())
    return Emax, out["A"] + out["B"] + sum(v for k, v in out.items() if k not in "AB"), \
        2 * p * L[d], 1.5 * exp(logh + logeps), m


def part2():
    print("PART 2: weak construction in closed form (loss = (3/2)h), very small eps")
    for d in (2, 3, 4):
        print("d=%d  (eps given as 10^-k; columns: Emax, 2pL_d, Emax-2pL_d, Esum-4pL_d, loss/eps, m)" % d)
        # float resolution: log(1/eps) - log log(1/eps) must stay resolvable, so k <= 1e12
        for k in (5, 10, 30, 100, 10 ** 3, 10 ** 5, 10 ** 8, 10 ** 10, 10 ** 12):
            logeps = k * log(10)
            if d == 4 and k < 30:
                continue
            Emax, Esum, two_pL, loss_over_eps, m = weak_closed_form(d, logeps)
            print("  k=%-8s Emax=%.4f 2pLd=%.4f diff=%.4f Esum-4pLd=%.4f loss/eps=%.3f m=%d"
                  % (("1e%d" % (len(str(k)) - 1)) if k >= 10 ** 5 else k, Emax, two_pL,
                     Emax - two_pL, Esum - 2 * two_pL, loss_over_eps, m))


if __name__ == "__main__":
    t = time.time()
    part1()
    part2()
    print("total time %.1fs" % (time.time() - t))
