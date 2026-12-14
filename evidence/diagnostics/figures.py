"""Figures for the manuscript (illustration only; nothing here certifies an inequality).
fig_bounds.pdf   : known bounds for prophet secretary on a number line.
fig_schedule.pdf : the certified schedule row with the smallest floating-point guarantee: cutoff paths and H(p)/(1-e^{-p}).
Usage: figures.py EVIDENCE_DIR OUTDIR"""
import sys, json, os
import numpy as np
import matplotlib
matplotlib.use('pdf')
matplotlib.rcParams.update({'font.size': 9, 'pdf.fonttype': 42, 'font.family': 'serif'})
import matplotlib.pyplot as plt

EV, OUT = sys.argv[1], sys.argv[2]


def bounds():
    fig, ax = plt.subplots(figsize=(6.3, 2.5))
    # (value, label, label x, label y)
    lo = [(0.6321, '$1-1/e$\n(2015)', 0.6321, -0.75), (0.669, '0.669\n(2020)', 0.6625, -0.75), (0.6724, '0.6724\n(2025)', 0.6775, -1.45),
          (0.688, '0.688\n(2025)', 0.690, -0.75), (0.7005, '0.7005\n(2026, preprint)', 0.7035, -1.45)]
    up = [(0.75, '0.75\n(2015)', 0.75, 0.65), (0.732, '0.732\n(2020)', 0.7405, 0.65), (0.7254, '0.7254\n(2023)', 0.7305, 1.35),
          (0.72349, '0.7235\n(2024)', 0.7248, 0.65)]
    ax.axhline(0, color='0.3', lw=0.8)
    ax.axvspan(0.7005, 0.722637, ymin=0.40, ymax=0.48, color='#d69e2e', alpha=0.35, lw=0)
    ax.text(0.7115, -0.75, 'open gap', fontsize=7, ha='center', color='#975a16')
    for x, l, lx, ly in lo:
        ax.plot([x], [0], 'o', color='#2b6cb0', ms=4, zorder=3)
        ax.annotate(l, (x, 0), (lx, ly), ha='center', va='top', fontsize=6.8, color='#2b6cb0',
                    arrowprops=dict(arrowstyle='-', color='#2b6cb0', lw=0.5))
    for x, l, lx, ly in up:
        ax.plot([x], [0], 's', color='#9b2c2c', ms=4, zorder=3)
        ax.annotate(l, (x, 0), (lx, ly), ha='center', va='bottom', fontsize=6.8, color='#9b2c2c',
                    arrowprops=dict(arrowstyle='-', color='#9b2c2c', lw=0.5))
    ax.plot([0.722637], [0], 'D', color='black', ms=5, zorder=4)
    ax.annotate('this paper: $C<0.722637$;\none-sure-offer family:\n$0.72263\\leq C_{\\rm P}<0.722637$', (0.722637, 0),
                (0.690, 0.65), fontsize=7, ha='center', va='bottom', arrowprops=dict(arrowstyle='->', lw=0.7))
    ax.set_xlim(0.622, 0.758); ax.set_ylim(-2.3, 2.5); ax.set_yticks([])
    for s in ['left', 'right', 'top']:
        ax.spines[s].set_visible(False)
    ax.set_xlabel('ratio of optimal online value to expected maximum (blue: lower bounds, red: upper bounds)')
    fig.tight_layout(); fig.savefig(os.path.join(OUT, 'fig_bounds.pdf'))
def evaluate(row, grid):
    L, P, steps = row; P = P / 1e9; h = P / 200
    U, V, T0 = 1.0, 0.0, 0.0; m = np.zeros(201); path = []
    for end, i, j, d in steps:
        t = T0; y = end / 1e12 - T0; T0 = end / 1e12; q, r = i * h, j * h
        I = lambda x: y if x == 0 else -np.expm1(-x * y) / x
        J = lambda x: y * y / 2 if x == 0 else (I(x) - y * np.exp(-x * y)) / x
        m[i] += U * ((1 - t) * I(q) - J(q))
        m[j] += V * I(r) + d * U * ((I(q) - I(r)) / (r - q) if j != i else J(q))
        V = V * np.exp(-r * y) + d * U * ((np.exp(-q * y) - np.exp(-r * y)) / (r - q) if j != i else y * np.exp(-q * y))
        U *= np.exp(-q * y); path.append((t, T0, q, r, d))
    H = np.array([np.sum(m * np.minimum(np.arange(201) * h, p)) for p in grid])
    return 1 - V, H, path, P


def schedule():
    rows = [json.loads(l) for l in open(os.path.join(EV, 'schedule.jsonl'))]
    best = None
    for k in range(0, len(rows), 7):
        P = rows[k][1] / 1e9; grid = np.linspace(P / 400, P, 120)
        base, H, path, _ = evaluate(rows[k], grid)
        g = min(base, np.min(H / (1 - np.exp(-grid))))
        if best is None or g < best[0]:
            best = (g, k)
    k = best[1]; P = rows[k][1] / 1e9; grid = np.linspace(P / 2000, P, 600)
    base, H, path, _ = evaluate(rows[k], grid)
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(6.3, 2.5))
    for (t0, t1, q, r, d) in path:
        a1.plot([t0, t1], [q, q], color='#2b6cb0', lw=1.2)
        a1.plot([t0, t1], [r, r], color='#9b2c2c', lw=1.2)
    tacc = min([t0 for (t0, t1, q, r, d) in path if d == 0] + [1.0])
    a1.axvline(tacc, color='0.5', ls=':', lw=0.8)
    a1.text(tacc + 0.02, 0.04 * P, 'sure offer\naccepted from here', fontsize=7, color='0.3')
    a1.plot([], [], color='#2b6cb0', label='before the sure offer, $q(t)$')
    a1.plot([], [], color='#9b2c2c', label='after rejecting it, $r(t)$')
    a1.set_xlabel('time $t$'); a1.set_ylabel('rank cutoff')
    a1.legend(fontsize=6.5, loc='center right', frameon=False); a1.set_xlim(0, 1); a1.set_ylim(0, P * 1.05)
    a2.plot(grid, H / (1 - np.exp(-grid)), color='black', lw=1)
    a2.axhline(0.72263, color='#d69e2e', lw=0.8, ls='--')
    a2.text(P * 0.45, 0.72263 + 0.00012, 'target 0.72263', fontsize=7, color='#975a16')
    a2.set_xlabel('rank width $p$'); a2.set_ylabel('$H(p)/(1-e^{-p})$')
    a2.set_ylim(0.7222, 0.7242)
    a2.set_title(f'base: $1-V(1)={base:.5f}$', fontsize=7.5)
    fig.suptitle(f'Schedule row {k+1} of {len(rows)} (total intensity {P:.4f}), the hardest of every seventh row', fontsize=8)
    fig.tight_layout(); fig.savefig(os.path.join(OUT, 'fig_schedule.pdf'))
    print(f"hardest sampled row {k+1}: intensity {P:.6f}, float guarantee {best[0]:.7f}, acceptance of sure offer from t={tacc:.4f}")


if __name__ == '__main__':
    bounds(); schedule()
