"""Regenerate the BMI, Ferritin, Albumin, CRP, Creatinine and eGFR columns of Dataset S1
(sheet "Data") of Aksoy Gundogdu & Demiryurek, Diagnostics 2026, 16(15):2420, and compare every
cell with the published file (transcribed in dataset_s1_data.csv).

Recipe (NumPy legacy global generator, seed 42):
  draws 0-59    BMI         = 25  + 3   * z   (rows 6, 9, 14, 27 are printed as this + 10)
  draws 0-59    Ferritin    = 250 + 60  * z   (the same draws again, after reseeding)
  draws 60-119  Albumin     = 4.2 + 0.3 * z
  draws 120-179 CRP         = 2   + 1   * z
  draws 180-239 Creatinine  = 0.9 + 0.2 * z
  each rounded to 1 decimal; eGFR = 2021 CKD-EPI creatinine equation of the rounded creatinine,
  age and sex, rounded to 1 decimal.

Writes compare.csv and exits non-zero unless every cell is reproduced.
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
N = 60
BMI_PLUS_10_ROWS = [6, 9, 14, 27]   # 1-based data rows (MSA06, MSA09, MSA14, MSA27)

rows = list(csv.DictReader(open(HERE / 'dataset_s1_data.csv', encoding='utf-8')))
assert len(rows) == N

# --- the generator ------------------------------------------------------------------------
rs = np.random.RandomState(42)
bmi = rs.normal(25, 3, N)            # draws 0-59
rs = np.random.RandomState(42)       # reseeded: Ferritin uses draws 0-59 again
ferritin = rs.normal(250, 60, N)     # draws 0-59
albumin = rs.normal(4.2, 0.3, N)     # draws 60-119
crp = rs.normal(2, 1, N)             # draws 120-179
creatinine = rs.normal(0.9, 0.2, N)  # draws 180-239

offset = np.zeros(N)
for r in BMI_PLUS_10_ROWS:
    offset[r - 1] = 10.0


def ckd_epi_2021(scr, age, female):
    kappa = 0.7 if female else 0.9
    alpha = -0.241 if female else -0.302
    e = 142 * min(scr / kappa, 1) ** alpha * max(scr / kappa, 1) ** -1.2 * 0.9938 ** age
    return e * 1.012 if female else e


egfr = np.array([ckd_epi_2021(round(float(creatinine[i]), 1), int(rows[i]['Age']), rows[i]['Sex'] == 'Female')
                 for i in range(N)])

GEN = {'BMI': bmi, 'Ferritin': ferritin, 'Albumin': albumin, 'CRP': crp, 'Creatinine': creatinine, 'eGFR': egfr}
ADD = {'BMI': offset}

# --- compare ------------------------------------------------------------------------------
out = []
count = {c: [0, 0] for c in GEN}
plus10 = 0
for i, r in enumerate(rows):
    rec = {'sheet_row': i + 2, 'Participant_ID': r['Participant_ID'], 'Group': r['Group']}
    for col, g in GEN.items():
        pub = float(r[col])
        gen = float(g[i])
        add = float(ADD[col][i]) if col in ADD else 0.0
        # printed to 1 decimal: reproduced when the printed value is within half a step of the draw
        ok = abs(pub - (gen + add)) <= 0.05 + 1e-9
        count[col][0] += ok
        count[col][1] += 1
        plus10 += ok and add != 0
        d = pub - gen
        rec[f'{col}_published'] = r[col]
        rec[f'{col}_generated'] = repr(gen)
        rec[f'{col}_diff'] = '0' if d == 0 else f'{d:.2e}'
    out.append(rec)

with open(HERE / 'compare.csv', 'w', newline='', encoding='utf-8') as f:
    w = csv.DictWriter(f, list(out[0]))
    w.writeheader()
    w.writerows(out)

print('NumPy legacy RandomState(42), normal draws 0-239; Dataset S1, sheet "Data", 60 rows')
for col, (k, n) in count.items():
    note = ''
    if col == 'BMI':
        note = f' ({plus10} of them, rows {", ".join(map(str, BMI_PLUS_10_ROWS))}, as draw + 10)'
    if col == 'eGFR':
        note = ' (2021 CKD-EPI of the generated creatinine, age and sex)'
    print(f'  {col:<10} {k} of {n} cells reproduced{note}')
ok = sum(k for k, _ in count.values())
n = sum(n for _, n in count.values())
print(f'{ok} of {n} cells reproduced at the printed precision.')
sys.exit(0 if ok == n else 1)
