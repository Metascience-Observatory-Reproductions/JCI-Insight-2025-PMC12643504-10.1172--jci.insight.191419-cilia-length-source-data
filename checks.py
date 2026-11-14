"""Consistency checks on the Fig5B sheet that need no generator output beyond the seed-0 stream
used to describe the unreproduced rows. Run: python checks.py"""
import csv
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
DATA = HERE / 'JCI-Insight-2025-PMC12643504-10.1172--jci.insight.191419-cilia-length-source-data.csv'
raw = list(csv.DictReader(open(DATA, encoding='utf-8')))
COLS = ['Length_WT', 'Length_R652X_Het', 'Length_R652X homo', 'Length_R801X het', 'Length_R801X homo']
DENS = ['Density_WT', 'Density_R654X het', 'Density_R654X homo', 'Density_R801X het', 'Density_R801X homo']
text = {c: {int(r['sheet_row']): r[c] for r in raw if r[c] != ''} for c in COLS + DENS}
val = {c: {k: float(v) for k, v in d.items()} for c, d in text.items()}


def decimals(s):
    return len(s.split('.')[1]) if '.' in s else 0


# ---------------------------------------------------------------------------------------
print('1. Number of stored decimals by run of rows (a run = consecutive rows with the same'
      ' "digit class": >=9, 6-8, 4-5, 1-3)')
# 8 decimals can occur when a 9-decimal value ends in 0, so ">=8" counts as the 9-decimal class
def cls_text(s):
    d = decimals(s)
    return '9(8)' if d >= 8 else '6-7' if d >= 6 else '4-5' if d >= 4 else '1-3'

for c in COLS:
    rows_ = sorted(text[c])
    runs, start, cur = [], rows_[0], cls_text(text[c][rows_[0]])
    for a, b in zip(rows_, rows_[1:] + [None]):
        k = cls_text(text[c][b]) if b else None
        if k != cur:
            runs.append((start, a, cur))
            start, cur = b, k
    print(f'   {c}: ' + '; '.join(f'rows {a}-{b} [{k} dec, n={b - a + 1}]' for a, b, k in runs))

# ---------------------------------------------------------------------------------------
print('\n2. Reproduced vs other rows of the R801X columns (seed-0 recipe = rows reproduced by replay.py)')
z = np.random.RandomState(0).standard_normal(300)
het_rep = set(range(2, 152))
homo_rep = set(list(range(2, 21)) + list(range(38, 72)) + list(range(85, 118)) + list(range(193, 213)))
for name, c, rep in (('het', 'Length_R801X het', het_rep), ('homo', 'Length_R801X homo', homo_rep)):
    a = np.array([v for k, v in val[c].items() if k in rep])
    b = np.array([v for k, v in val[c].items() if k not in rep])
    print(f'   R801X {name}: reproduced rows n={len(a)} mean={a.mean():.3f} SD={a.std(ddof=1):.3f}; '
          f'other rows n={len(b)} mean={b.mean():.3f} SD={b.std(ddof=1):.3f}')
a = np.array([val['Length_R801X het'][r] for r in range(2, 152)])
print(f'   R801X het rows 2-151: (mean-4.2)/0.6 check -> sample mean {a.mean():.4f}, SD {a.std(ddof=1):.4f}'
      f' (generator parameters 4.2 and 0.6)')

# ---------------------------------------------------------------------------------------
print('\n3. R801X homo rows 2-117 sit in the seed-0 stream window (positions 184-299, row = position - 182)')
gen = {2 + i: 3.5 + 0.4 * z[184 + i] for i in range(116)}
off = [r for r in range(2, 118) if abs(val['Length_R801X homo'][r] - gen[r]) > 5e-10 + 1e-12]
print(f'   rows 2-117 not equal to the generated value: {len(off)} -> '
      f'rows {off[0]}-{off[16]} ({off[16] - off[0] + 1}) and {off[17]}-{off[-1]} ({off[-1] - off[17] + 1})')
for a_, b_ in ((21, 37), (72, 84)):
    pr = [val['Length_R801X homo'][r] for r in range(a_, b_ + 1)]
    gr = [gen[r] for r in range(a_, b_ + 1)]
    dd = [decimals(text['Length_R801X homo'][r]) for r in range(a_, b_ + 1)]
    print(f'   rows {a_}-{b_}: published mean {np.mean(pr):.3f} (min {min(pr):.3f}, max {max(pr):.3f}), '
          f'generated mean {np.mean(gr):.3f}; stored decimals {min(dd)}-{max(dd)}')
for a_, b_ in ((21, 37), (72, 84)):
    x = np.array([val['Length_R801X homo'][r] for r in range(a_, b_ + 1)])
    print(f'   rows {a_}-{b_}: correlation of the published values with the stream draws at the aligned '
          f'positions {182 + a_}-{182 + b_}: {np.corrcoef(x, z[182 + a_:183 + b_])[0, 1]:+.2f} '
          f'(n={len(x)}; a value computed from those draws would give +1 or -1)')
print(f'   stream positions 150-183 (34 draws between the het block and the homo block): '
      f'no sheet value equals 3.5+0.4z or 4.2+0.6z of them; their z-scores run {z[150]:+.3f} ... {z[183]:+.3f}')

# ---------------------------------------------------------------------------------------
print('\n4. Rows of the other Length columns: any value equal to the seed-0 or seed-42 stream at the same alignment?')
zz = np.random.RandomState(0).standard_normal(20000)
for c in COLS:
    arr = np.array([v for _, v in sorted(val[c].items())])
    if c in ('Length_R801X het', 'Length_R801X homo'):
        continue
    n = len(arr)
    best = max(abs(np.corrcoef(arr, zz[i:i + n])[0, 1]) for i in range(0, 20000 - n, 1))
    print(f'   {c}: n={n}, best |correlation| with any seed-0 normal window of 20000 draws = {best:.3f}'
          f' (chance level for this n is about {np.sqrt(2 * np.log(20000) / n):.2f})')

# ---------------------------------------------------------------------------------------
print('\n5. Sample sizes: sheet columns vs the numbers printed under the Figure 5B violins')
printed = {'Length_WT': 356, 'Length_R652X_Het': 289, 'Length_R652X homo': 91,
           'Length_R801X het': 278, 'Length_R801X homo': 210}
for c in COLS:
    print(f'   {c}: sheet n={len(val[c])}, figure label ({printed[c]})')
for c in DENS:
    print(f'   {c}: sheet n={len(val[c])}, figure label (34); all integers: '
          f'{all(float(v).is_integer() for v in val[c].values())}')

# ---------------------------------------------------------------------------------------
print('\n6. Statistics shown in Figure 5B recomputed from the sheet (cilia length)')
g = [np.array(list(val[c].values())) for c in COLS]
print('   per column  n / mean / SD: ' + '; '.join(f'{c} {len(x)} / {x.mean():.3f} / {x.std(ddof=1):.3f}'
                                                 for c, x in zip(COLS, g)))
F, p = stats.f_oneway(*g)
print(f'   1-way ANOVA over the 5 genotypes: F={F:.2f}, P={p:.2e}')
d = stats.dunnett(*g[1:], control=g[0])
print('   Dunnett vs WT (+/R652X, R652X/R652X, +/R801X, R801X/R801X): P = '
      + ', '.join('<1e-15' if x < 1e-15 else f'{x:.2e}' for x in d.pvalue))
for i, nm in zip(range(1, 5), ('+/R652X', 'R652X/R652X', '+/R801X', 'R801X/R801X')):
    t = stats.ttest_ind(g[0], g[i])
    print(f'   Student t WT vs {nm}: t={t.statistic:.2f}, P={t.pvalue:.2e}')
t = stats.ttest_ind(g[2], g[4])
print(f'   Student t R652X/R652X vs R801X/R801X: t={t.statistic:.2f}, P={t.pvalue:.2e}')
print('   (Figure 5B prints P values between P=0.001 and P<0.0001 above the four WT comparisons and '
      'P<0.0001 between the homozygous genotypes, read from the figure image. The sheet gives far smaller '
      'P for most comparisons; the paper does not say which post-hoc test or unit of analysis was used.)')

# Same tests with the reproduced rows removed, to show how much of each comparison rests on them
g2 = list(g)
g2[3] = np.array([v for k, v in val['Length_R801X het'].items() if k not in het_rep])
g2[4] = np.array([v for k, v in val['Length_R801X homo'].items() if k not in homo_rep])
print('   same, with the reproduced R801X rows removed (het n=%d, homo n=%d): ' % (len(g2[3]), len(g2[4]))
      + 'Student t WT vs +/R801X P=%.2e; WT vs R801X/R801X P=%.2e; R652X/R652X vs R801X/R801X P=%.2e'
      % (stats.ttest_ind(g[0], g2[3]).pvalue, stats.ttest_ind(g[0], g2[4]).pvalue,
         stats.ttest_ind(g[2], g2[4]).pvalue))
