"""Independent diagnostics (not part of the proof).
1. Finite instance of Theorem 1: exact Bellman recursion with the true competitor law (jackpot included, no relaxation)
   and the exact expected maximum, in 40-digit arithmetic.
2. Poisson lower bound: for random rows of schedule.jsonl, random intensities s in [L,P] (controls clipped to s, as in
   Section 4) and random ranks p<=s, integrate the two-state equations directly (closed-form step solutions in 40-digit
   arithmetic, no bucket bookkeeping) and report the smallest slack of H_s(p)-g(1-e^{-p}) and of 1-V_s(1)-g."""
import sys, json, random
from mpmath import mp, mpf, exp, expm1
mp.dps = 40
EV = sys.argv[1]

def finite():
    n = 250000; M = 10**5; a = mpf(82221) / M
    pairs = [(123086, 1412), (123729, 1408), (124372, 1404), (125016, 1388), (125660, 1372), (126329, 1375), (127002, 1382), (127657, 1331), (128309, 1266), (128968, 1306), (129630, 1385), (130315, 1389), (131012, 1356), (131711, 1356), (132411, 1378), (133114, 1368), (133820, 1328), (134512, 1299), (135189, 1281), (135866, 1273), (136546, 1282), (137227, 1272), (137911, 1224), (138583, 1180), (139221, 1148), (139852, 1120), (140450, 1109), (141050, 1095), (141664, 1066), (142276, 1039), (142865, 1046), (143454, 1052)]
    xs = [mpf(x) / M for x, _ in pairs]; ps = [mpf(p) / M / n for _, p in pairs]
    J = mpf(n) ** 2; pj = mpf(1) / mpf(n) ** 3
    def T(z):  # E max(X, z), exact law
        return z + sum(p * (x - z) for x, p in zip(xs, ps) if x > z) + (pj * (J - z) if J > z else 0)
    A = mpf(0); W = a  # W_k: value with k competitors and the sure offer left
    for k in range(1, n + 1):
        A = T(A)
        W = (k * T(W) + max(a, A)) / (k + 1)
    # exact expected maximum: a + sum over gaps of (v-u) P(max >= v)
    levels = [a] + xs + [J]; tails = []
    for i in range(1, len(levels)):
        q = sum(ps[i - 1:]) + pj  # P(X >= levels[i]) for i<=32 ; for the jackpot only pj
        tails.append(q if i <= 32 else pj)
    D = a
    for i in range(1, len(levels)):
        D += (levels[i] - levels[i - 1]) * (1 - (1 - tails[i - 1]) ** n)
    print("finite instance: online", mp.nstr(W, 12), " prophet", mp.nstr(D, 12), " ratio", mp.nstr(W / D, 12))

def poisson(samples=40, seed=20261214):
    rows = open(EV + '/schedule.jsonl').read().splitlines()
    rng = random.Random(seed); g = mpf(72263) / 100000; worst = [mpf(1), mpf(1)]
    for _ in range(samples):
        L, P, steps = json.loads(rows[rng.randrange(len(rows))])
        L = mpf(L) / 10**9; P = mpf(P) / 10**9; h = P / 200
        s = L + (P - L) * mpf(rng.random()) if rng.random() < 0.8 else (L if rng.random() < 0.5 else P)
        if P == 4 and rng.random() < 0.3: s = mpf(4 + 10 * rng.random())   # beyond the cap: use the last row unchanged
        cap = min(s, P)
        ranks = sorted(set([min(cap, s) * mpf(rng.random()) for _ in range(6)] + [min(s, 4)]))
        U = mpf(1); V = mpf(0); T0 = mpf(0); H = [mpf(0)] * len(ranks)
        for end, i, j, d in steps:
            t = T0; y = mpf(end) / 10**12 - T0; T0 = mpf(end) / 10**12
            q = min(i * h, cap); r = min(j * h, cap)
            # closed forms on the step: U(t+u)=U e^{-qu}; V(t+u)=V e^{-ru}+d U (e^{-qu}-e^{-ru})/(r-q)
            def I(x): return y if x == 0 else -expm1(-x * y) / x
            def Jf(x): return y * y / 2 if x == 0 else (I(x) - y * exp(-x * y)) / x
            pre = U * ((1 - t) * I(q) - Jf(q))
            post = V * I(r) + d * U * ((I(q) - I(r)) / (r - q) if r != q else Jf(q))
            for k, p in enumerate(ranks):
                H[k] += pre * min(q, p) + post * min(r, p)
            V = V * exp(-r * y) + d * U * ((exp(-q * y) - exp(-r * y)) / (r - q) if r != q else y * exp(-q * y))
            U = U * exp(-q * y)
        worst[0] = min(worst[0], 1 - V - g)
        for k, p in enumerate(ranks):
            worst[1] = min(worst[1], H[k] - g * (1 - exp(-p)))
    print(f"Poisson spot check, {samples} (row, intensity) samples: smallest base slack", mp.nstr(worst[0], 6), " smallest rank slack", mp.nstr(worst[1], 6))

if __name__ == '__main__':
    poisson(int(sys.argv[2]) if len(sys.argv) > 2 else 40)
    finite()
