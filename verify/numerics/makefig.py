# Builds tab_map.tex and fig_region.pdf from postcheck.json (numerical thresholds) and the proved facts.
# Acceptance rule (stated in the paper): B-1 < 1e-5 at lambda_N - 0.01, and B-1 > max(2e-5, 3*(below)) at lambda_N + 0.01.
import json, sys, math
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
out = sys.argv[1]
P = json.load(open('postcheck.json'))['thresholds']
def acc(e):
    return e and e['below'] is not None and e['below'] < 1e-5 and e['above'] > max(2e-5, 3*e['below'])
thetas = sorted(P, key=float)
rows = []
for t in thetas:
    vals = {int(n): (e['lambda'] if acc(e) else None) for n, e in P[t].items() if e}
    rows.append((float(t), vals))
# table
L = ['\\begin{tabular}{@{}l' + 'r'*9 + '@{}}', '\\toprule', '$\\theta$ & ' + ' & '.join(f'$N={n}$' for n in range(2, 11)) + '\\\\', '\\midrule']
for t, v in rows:
    acc_vals = {n: x for n, x in v.items() if x is not None}
    m = min(acc_vals, key=acc_vals.get) if acc_vals else None
    cells = []
    for n in range(2, 11):
        x = v.get(n)
        if x is None: cells.append('--')
        else:
            s = f'{x:.3f}'
            cells.append('\\textbf{' + s + '}' if n == m else s)
    L.append(f'{t:g} & ' + ' & '.join(cells) + '\\\\')
L += ['\\bottomrule', '\\end{tabular}']
open(f'{out}/tab_map.tex', 'w').write('\n'.join(L) + '\n')
# figure
LS = 1.3966414523312320; TS = 2.8383882047717991
cols = {2: '#1b6ca8', 3: '#2a9d8f', 4: '#8ab17d', 5: '#e9a03b', 6: '#c8553d', 7: '#7b4f9d'}
fig, ax = plt.subplots(figsize=(6.6, 4.0))
ax.fill_between([0, 1], 0, LS, color='0.88', lw=0)
for n in range(2, 8):
    pts = [(t, v[n]) for t, v in rows if v.get(n) is not None and t <= 3.6]
    if len(pts) >= 2:
        ax.plot(*zip(*pts), color=cols[n], lw=1.3, marker='o', ms=2.5, label=f'$N={n}$ (numerical)')
ax.axhline(math.sqrt(2), color='k', ls='--', lw=0.8)
ax.text(3.55, math.sqrt(2)+0.012, r'$\lambda=\sqrt{2}$: fails for all $\theta$', ha='right', fontsize=8)
ax.plot([0, TS], [1, 1], color='k', lw=2.2)
ax.plot([1, 1], [0, LS], color='k', lw=0.8)
ax.plot([0, 1], [LS, LS], color='k', lw=0.8)
ax.plot([1], [LS], 'ko', ms=5); ax.plot([TS], [1], 'ko', ms=5)
ax.annotate(r'$(1,\lambda_*)$, $\lambda_*\approx1.39664$', (1, LS), (1.15, 1.47), fontsize=8, arrowprops=dict(arrowstyle='-', lw=0.6))
ax.annotate(r'$(\theta_*,1)$, $\theta_*\approx2.83839$', (TS, 1), (2.95, 1.12), fontsize=8, arrowprops=dict(arrowstyle='-', lw=0.6))
ax.text(0.5, 0.55, 'proved safe', ha='center', fontsize=8)
ax.set_xlim(0, 3.6); ax.set_ylim(0.5, 1.6)
ax.set_xlabel(r'$\theta=\gamma/\beta$'); ax.set_ylabel(r'relaxation $\lambda$')
ax.legend(fontsize=7, loc='lower left', frameon=False, ncol=2)
for s in ('top', 'right'): ax.spines[s].set_visible(False)
fig.tight_layout()
fig.savefig(f'{out}/fig_region.pdf', metadata={'Creator': None, 'Producer': None, 'CreationDate': None})
print('ok')
