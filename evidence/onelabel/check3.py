"""Outward-rounded check of the pair inequality (Lemma 6) for the tabulated policy design3.npz (Theorem 5).

Usage: check3.py DESIGN C_NUM C_DEN [FSTART FEND] [--coarse]
Checks the constant c = C_NUM/C_DEN.  The policy is the one of verify2.c/check.py with two definitional details made
explicit: cell ends and node positions are the binary64 grid values nearest to the printed decimals (they agree to
1e-12 and are asserted to lie on the grid), and interpolation weights between cap nodes are the stored binary64 values.
The arithmetic is in verify3.c (see its header).  Refuses to run under python -O."""
import sys, os, time, ctypes, hashlib, platform, subprocess
if not __debug__:
    raise RuntimeError("Requires assertions")
from fractions import Fraction
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
BUILD = ['cc', '-O2', '-ffp-contract=off', '-fno-fast-math', '-shared', '-fPIC', 'verify3.c', '-o', 'libverify3.so', '-lm']
subprocess.run(BUILD, cwd=HERE, check=True)   # always rebuild from the shipped source with the required flags
lib = ctypes.CDLL(os.path.join(HERE, 'libverify3.so'))
CC = subprocess.run(['cc', '--version'], capture_output=True, text=True).stdout.splitlines()[0]
def sha(p): return hashlib.sha256(open(os.path.join(HERE, p), 'rb').read()).hexdigest()[:16]
DP = ctypes.POINTER(ctypes.c_double); FP = ctypes.POINTER(ctypes.c_float); IP = ctypes.POINTER(ctypes.c_int)
lib.verify3.restype = ctypes.c_int
lib.verify3.argtypes = [ctypes.c_int, ctypes.c_int, DP, DP, IP, IP, DP, ctypes.c_int, DP, DP, DP,
                        ctypes.c_double, ctypes.c_double, ctypes.c_int, DP, FP, FP, DP, DP, ctypes.c_int, ctypes.c_int, DP]
lib.paircheck3.restype = ctypes.c_long
lib.paircheck3.argtypes = [ctypes.c_int, ctypes.c_int, DP, FP, FP, DP, DP, DP, DP]
D = lambda x: x.ctypes.data_as(DP)


def grid(h1=2e-4, h2=1e-3):
    return np.concatenate([np.round(np.arange(0, 1.2, h1), 10), np.round(np.arange(1.2, 4.0 + h2 / 2, h2), 10)])


def fends(w1=0.01, w2=0.05, w0=0.002):
    return ([round(x, 6) for x in np.arange(0, 0.04 - 1e-9, w0)] + [round(x, 6) for x in np.arange(0.04, 1.0 - 1e-9, w1)]
            + [round(x, 6) for x in np.arange(1.0, 2.0 - 1e-9, w2)] + [2.0, 2.4, 3.0, 4.0, np.inf])


def snap(v, g):
    if np.isinf(v):
        return v
    i = int(np.argmin(abs(g - v)))
    assert abs(g[i] - v) < 1e-12, v
    return float(g[i])


def enclose(num, den):
    """binary64 interval [lo, hi] containing num/den exactly"""
    q = Fraction(num, den); x = float(q)
    lo = x if Fraction(x) <= q else float(np.nextafter(x, -np.inf))
    hi = x if Fraction(x) >= q else float(np.nextafter(x, np.inf))
    assert Fraction(lo) <= q <= Fraction(hi)
    return lo, hi


def main():
    design, cn, cd = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    g = np.ascontiguousarray(grid()); n = len(g) - 1
    d = np.load(design)
    s = slice(1, None) if d['nodes'][0] == 0 else slice(0, None)
    nodes = np.array([snap(x, g) for x in d['nodes'][s]])
    AC = np.ascontiguousarray(d['AC'][s, s], dtype=float); RC = np.ascontiguousarray(d['post'][s, s], dtype=float)
    q0 = np.asarray(d['q0'], float); K = d['pre'].shape[1]; BC = len(nodes)
    assert np.all(np.isfinite(AC)) and AC.min() >= 0 and np.all(np.isfinite(RC)) and RC.min() >= 0
    assert np.all(np.diff(nodes[np.isfinite(nodes)]) > 0) and np.isinf(nodes[-1])
    # tail premises used by the check beyond rank 4: at the node at infinity no post-arrival cutoff is a sentinel
    # or exceeds 4, and the offer is never accepted
    assert RC[:, -1, :].max() <= 4.0 and AC[:, -1].max() == 0.0
    fe = [snap(x, g) for x in fends()]; F = len(fe) - 1
    pre = np.ascontiguousarray([np.minimum(q0, fe[f + 1]) for f in range(F)])
    fin = nodes[:-1]
    a0 = np.zeros(F, np.int32); a1 = np.zeros(F, np.int32); tha = np.zeros(F)
    for f in range(F):
        cap = fe[f + 1]; i = int(np.searchsorted(fin, cap, side='left'))
        if np.isinf(cap) or i >= len(fin): a0[f] = a1[f] = BC - 1
        elif fin[i] == cap: a0[f] = a1[f] = i
        elif i == 0: a0[f] = a1[f] = 0
        else: a0[f] = i - 1; a1[f] = i; tha[f] = (cap - fin[i - 1]) / (fin[i] - fin[i - 1])
    assert np.all((tha >= 0) & (tha <= 1))
    fe_ = np.ascontiguousarray(np.where(np.isinf(fe), 1e300, fe)); repc = np.ascontiguousarray(np.where(np.isinf(nodes), 4.0, nodes))
    for e in list(fe_[:-1]) + list(repc):
        assert e in set(g.tolist()), e
    fs, fl = (int(sys.argv[4]), int(sys.argv[5])) if len(sys.argv) > 5 else (0, F)
    clo, chi = enclose(cn, cd)
    NF = fl - fs; GL = np.full(NF * F * n, np.inf, np.float32); GR = np.full(NF * F * n, np.inf, np.float32)
    TN = np.full(NF * F, 1e300); TC = np.full(NF * F, 1e300); st = np.zeros(2)
    t = time.time()
    r = lib.verify3(F, K, D(fe_), D(pre), a0.ctypes.data_as(IP), a1.ctypes.data_as(IP), D(tha), BC, D(repc), D(AC), D(RC),
                    clo, chi, n, D(g), GL.ctypes.data_as(FP), GR.ctypes.data_as(FP), D(TN), D(TC), fs, fl, D(st))
    assert r == 0, r
    h = hashlib.sha256(open(design, 'rb').read()).hexdigest()
    print(f"design {os.path.basename(design)} sha256 {h[:16]}  verify3.c {sha('verify3.c')}  check3.py {sha('check3.py')}  libverify3.so {sha('libverify3.so')}")
    print(f"built with: {' '.join(BUILD)}  [{CC}]  numpy {np.__version__}  {platform.machine()} {platform.system()}")
    if (fs, fl) != (0, F):
        sub = GL.reshape(NF, F, n)
        print(f"partial run branches {fs}..{fl-1}: finite entries {np.isfinite(sub).mean():.4f}, min stored {np.min(sub):.4e}, min A-c {st[0]:.4e}, {time.time()-t:.0f}s")
        return
    assert np.all(np.isfinite(GL)) and np.all(np.isfinite(GR)) and np.all(TC < 1e299), "uncovered (branch, cell, interval) entries"
    out = np.zeros(3); W = np.zeros(F * F)
    bad = lib.paircheck3(F, n, D(g), GL.ctypes.data_as(FP), GR.ctypes.data_as(FP), D(TN), D(TC), D(out), D(W))
    print(f"c={cn}/{cd}: cells {F}, pairs {F*(F+1)//2}, rank intervals {n}; failing sums {bad}; "
          f"slope margin at rank 0 {out[0]:.4e}, smallest margin on later intervals {out[1]:.4e}, tail {out[2]:.4e}, "
          f"smallest A-c {st[0]:.4e}")
    print(f"elapsed {time.time()-t:.0f} s", file=sys.stderr)
    print("PASS" if bad == 0 else "FAIL")
    if bad:
        sys.exit(1)


if __name__ == "__main__":
    main()
