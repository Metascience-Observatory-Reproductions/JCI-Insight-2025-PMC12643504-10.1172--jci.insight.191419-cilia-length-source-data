"""Regenerate the Fig5B 'Length_R801X het' and 'Length_R801X homo' cells of the JCI Insight
supplementary spreadsheet (jciinsight-10-191419-s083.xlsx) with NumPy only.

Recipe (one seed-0 legacy NumPy program, plus one PCG64 block):

    rs = np.random.RandomState(0)
    z  = rs.standard_normal(300)
    het  (sheet rows   2-151)           = 4.2 + 0.6 * z[0:150]
    homo (sheet rows   2-117, stream 184-299) = 3.5 + 0.4 * z[184:300]
          claimed rows: 2-20, 38-71, 85-117   (rows 21-37 and 72-84 hold other values)
    homo (sheet rows 193-212)           = 1.8064517 + 0.5806452 * default_rng(42).standard_normal(180)[160:180]

A cell counts as reproduced when the published value equals the generated value rounded to
the digits stored in the sheet (9 decimals for the seed-0 blocks, 6 for the PCG64 block),
i.e. |published - generated| <= half a unit of the last stored digit.
Writes compare.csv; exits non-zero unless every claimed cell is reproduced.
"""
import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / 'JCI-Insight-2025-PMC12643504-10.1172--jci.insight.191419-cilia-length-source-data.csv'
HET, HOMO = 'Length_R801X het', 'Length_R801X homo'

rows = {int(r['sheet_row']): r for r in csv.DictReader(open(DATA, encoding='utf-8'))}

# --- generate -----------------------------------------------------------------------
z = np.random.RandomState(0).standard_normal(300)          # legacy MT19937 seed 0, polar normals
gen_het = {2 + i: 4.2 + 0.6 * z[i] for i in range(150)}     # stream positions 0-149
gen_homo = {2 + i: 3.5 + 0.4 * z[184 + i] for i in range(116)}   # rows 2-117 <- positions 184-299
zp = np.random.default_rng(42).standard_normal(180)         # PCG64 seed 42
gen_pcg = {193 + i: 1.8064517 + 0.5806452 * zp[160 + i] for i in range(20)}   # rows 193-212

CLAIMED_HOMO = (list(range(2, 21)) + list(range(38, 72)) + list(range(85, 118)))   # seed 0
RECIPE_HOMO = {r: 'seed0:184+' for r in CLAIMED_HOMO}
RECIPE_HOMO.update({r: 'pcg64_42:160+' for r in gen_pcg})

# tolerance: half a unit of the last stored digit
HALF = {'seed0': 0.5e-9, 'pcg64_42': 0.5e-6}


def pub(r, col):
    return float(rows[r][col])


out, bad, n_ok = [], [], 0
tally = {'het (seed 0, positions 0-149)': [0, 0], 'homo (seed 0, positions 184+)': [0, 0],
         'homo (PCG64 seed 42, positions 160-179)': [0, 0]}
for r in sorted(rows):
    rec = {'sheet_row': r}
    for col, gens, claimed, kind in ((HET, gen_het, set(gen_het), 'seed0'),
                                     (HOMO, {**gen_homo, **gen_pcg}, set(RECIPE_HOMO), None)):
        if r in claimed:
            g = gens[r]
            p = pub(r, col)
            k = kind or ('pcg64_42' if r in gen_pcg else 'seed0')
            d = p - g
            rec[f'{col}_published'] = repr(p)
            rec[f'{col}_generated'] = repr(float(g))
            rec[f'{col}_diff'] = '0' if d == 0 else f'{d:.2e}'
            ok = abs(d) <= HALF[k] + 1e-12
            name = ('het (seed 0, positions 0-149)' if col == HET else
                    'homo (PCG64 seed 42, positions 160-179)' if k == 'pcg64_42' else
                    'homo (seed 0, positions 184+)')
            tally[name][1] += 1
            tally[name][0] += ok
            if not ok:
                bad.append((col, r, p, g))
        else:
            rec[f'{col}_published'] = rec[f'{col}_generated'] = rec[f'{col}_diff'] = ''
    rec['Length_R801X homo_recipe'] = RECIPE_HOMO.get(r, '')
    if any(rec[f'{c}_published'] for c in (HET, HOMO)):
        out.append(rec)

fields = ['sheet_row', f'{HET}_published', f'{HET}_generated', f'{HET}_diff',
          f'{HOMO}_published', f'{HOMO}_generated', f'{HOMO}_diff', 'Length_R801X homo_recipe']
with open(HERE / 'compare.csv', 'w', newline='', encoding='utf-8') as f:
    w = csv.DictWriter(f, fields)
    w.writeheader()
    w.writerows(out)

for k, (a, b) in tally.items():
    print(f'{k}: {a} of {b} cells reproduced')
n_ok = sum(a for a, _ in tally.values())
n = sum(b for _, b in tally.values())

# informational: rows inside the seed-0 homo stream window (rows 2-117) that do NOT equal it
off = [r for r in range(2, 118) if r not in RECIPE_HOMO]
print(f'homo rows 2-117 inside the seed-0 window but holding other values: {len(off)} '
      f'(rows {off[0]}-{off[16]} and {off[17]}-{off[-1]}); see checks.py')
for col, r, p, g in bad:
    print('MISMATCH', col, r, p, g)
print(f'\n{n_ok} of {n} cells reproduced.')
sys.exit(0 if n_ok == n else 1)
