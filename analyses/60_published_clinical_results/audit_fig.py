import csv, sys
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import relax, audit
matplotlib.rcParams.update({'pdf.fonttype': 42, 'font.size': 7, 'axes.linewidth': 0.5})
OI = {'MS': '#0072B2', 'SVD': '#D55E00', 'AD': '#009E73', 'MDD': '#CC79A7'}
MK = {'NAWM': 'o', 'lesion': 's', 'WMH': '^', 'WM-global': 'D', 'WM-other': 'v'}
rows = list(csv.DictReader(open('audit_table.csv')))
fig, ax = plt.subplots(figsize=(140/25.4, 90/25.4))
ax.axhspan(0.5, 2.8, color='#bbbbbb', alpha=0.45, lw=0)
ax.text(94, 1.7, 'reported bulk T2, MS NAWM 0.5-2.8 % (Bonnier 2014)', fontsize=6, va='center')
ax.axhline(9.84, color='#555555', lw=0.6, ls='--')
ax.text(94, 12, 'bulk T2, small-vessel disease NAWM 9.84 % (Brandhofe 2021)', fontsize=6)
ax.axhline(0, color='k', lw=0.4)
seen = set()
for r in rows:
    if not r['ext_pct'] or r['field_T'][:1] != '3' or r['status'] != 'included': continue
    y, x = float(r['ext_pct']), float(r['TE_ms'])
    med = r['flag'] == 'median_not_mean'
    key = (r['disease'], r['tissue_class'], med); lab = None
    if key not in seen:
        seen.add(key); lab = f"{r['disease']} {r['tissue_class']}" + (' (medians; not in main set)' if med else '')
    ax.scatter(x, y, marker=MK[r['tissue_class']], s=22, facecolor='none' if med else OI[r['disease']], edgecolor=OI[r['disease']], lw=0.8, label=lab, zorder=3)
for nm, dis, tc, te, c, p in audit.MANUSCRIPT_REF:
    if dis == 'MDD':
        y = relax.row(c, p, te)['ext_pct']; ax.scatter(te, y, marker='x', color='#777777', s=22, label='MDD skeleton (manuscript Table 3, not re-extracted)', zorder=3)
ax.set_yscale('symlog', linthresh=10); ax.set_ylim(-12, 250)
ax.set_xlabel('Echo time, ms'); ax.set_ylabel('Extra-neurite T2 lengthening needed, %')
ax.legend(fontsize=5.5, frameon=False, loc='lower right'); ax.set_xlim(60, 125)
for s in ('top', 'right'): ax.spines[s].set_visible(False)
fig.tight_layout(); fig.savefig('audit_fig.pdf'); fig.savefig('audit_fig.png', dpi=300)
