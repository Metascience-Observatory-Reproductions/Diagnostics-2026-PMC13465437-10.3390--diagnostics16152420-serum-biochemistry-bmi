"""Consistency checks on Dataset S1 that need no generator (python checks.py).

Reads dataset_s1_data.csv (the transcribed "Data" sheet) and compares it with Tables 1 and 2 of
the article, whose printed values are typed below from the article text.
"""

import csv
import json
from pathlib import Path

from decimal import ROUND_HALF_UP, Decimal

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
rows = list(csv.DictReader(open(HERE / 'dataset_s1_data.csv', encoding='utf-8')))


def col(name, group=None):
    return np.array([float(r[name]) for r in rows if (group is None or r['Group'] == group) and r[name] != ''])


def ms(x):
    return x.mean(), x.std(ddof=1)


n_obs = 0


def obs(text):
    global n_obs
    n_obs += 1
    print(f'\n{n_obs}. {text}')


# ---------------------------------------------------------------------------------------------
# Table 1, as printed: MSA mean, SD, control mean, SD, p (None = not reported for controls)
TABLE1 = {
    'Age': (62.73, 8.67, 62.93, 8.65, 0.929),
    'BMI': (25.76, 3.60, 24.64, 2.80, 0.182),
    'Ferritin': (238.72, 54.01, 242.72, 55.87, 0.779),
    'Albumin': (4.20, 0.30, 4.20, 0.27, 1.000),
    'CRP': (1.91, 1.02, 2.28, 0.95, 0.149),
    'Creatinine': (0.91, 0.21, 0.91, 0.20, 0.922),
    'eGFR': (83.6, 19.1, 82.5, 16.0, 0.814),
}
obs('Table 1 recomputed from Dataset S1 (mean ± SD by group; p from Student t, Welch t and '
    'Mann-Whitney U). Printed value in brackets.')
for v, (m1, s1, m2, s2, p) in TABLE1.items():
    a, c = col(v, 'MSA'), col(v, 'Control')
    dp = 1 if v == 'eGFR' else 2
    pt = stats.ttest_ind(a, c).pvalue
    pw = stats.ttest_ind(a, c, equal_var=False).pvalue
    pu = stats.mannwhitneyu(a, c).pvalue
    match = [k for k, q in (('t', pt), ('Welch', pw), ('Mann-Whitney', pu)) if round(q, 3) == p]
    print(f'   {v:<10} MSA {ms(a)[0]:.{dp}f} ± {ms(a)[1]:.{dp}f} [{m1} ± {s1}]   '
          f'controls {ms(c)[0]:.{dp}f} ± {ms(c)[1]:.{dp}f} [{m2} ± {s2}]   '
          f'p t={pt:.3f} Welch={pw:.3f} MW={pu:.3f} [{p}] -> printed p equals: {", ".join(match) or "none"}')

onset = col('Age', 'MSA') - col('Disease_Duration', 'MSA')
print('   MSA only: age at onset (Age - Disease_Duration) {:.2f} ± {:.2f} [56.77 ± 8.32]; '
      'disease duration {:.2f} ± {:.2f} [5.97 ± 1.69]'.format(*ms(onset), *ms(col('Disease_Duration', 'MSA'))))
print('   UMSARS Part I {:.2f} ± {:.2f} [29.67 ± 6.94]; Part II {:.2f} ± {:.2f} [38.73 ± 7.05]; '
      'Total {:.2f} ± {:.2f} [68.40 ± 13.60]'.format(*ms(col('UMSARS_Part_1', 'MSA')), *ms(col('UMSARS_Part_2', 'MSA')),
                                                     *ms(col('UMSARS_Total', 'MSA'))))
males = [sum(r['Sex'] == 'Male' for r in rows if r['Group'] == g) for g in ('MSA', 'Control')]
print(f'   Sex: {males[0]}/{30 - males[0]} MSA, {males[1]}/{30 - males[1]} controls male/female [16/14, 16/14]')

# ---------------------------------------------------------------------------------------------
obs('BMI and Ferritin use the same normal draws. Over the 56 rows not printed as draw + 10, '
    'Ferritin - 20 * BMI is close to a constant.')
bmi, fer = col('BMI'), col('Ferritin')
plus10 = [5, 8, 13, 26]                          # 0-based rows MSA06, MSA09, MSA14, MSA27
keep = np.setdiff1d(np.arange(60), plus10)
k = fer[keep] - 20 * bmi[keep]
print(f'   Pearson r(BMI, Ferritin) over those 56 rows = {np.corrcoef(bmi[keep], fer[keep])[0, 1]:.5f}; '
      f'over all 60 rows = {np.corrcoef(bmi, fer)[0, 1]:.5f}')
print(f'   Ferritin - 20 * BMI over the 56 rows: min {k.min():.2f}, max {k.max():.2f} '
      f'(250 - 20 * 25 = -250 plus rounding of the two printed values)')
for i in plus10:
    print(f'   {rows[i]["Participant_ID"]}: BMI {bmi[i]}, Ferritin {fer[i]}, '
          f'BMI implied by Ferritin (25 + (Ferritin - 250) / 20) = {25 + (fer[i] - 250) / 20:.2f}, '
          f'difference {bmi[i] - (25 + (fer[i] - 250) / 20):.2f}')
gm = [ms(bmi[:30]), ms(np.where(np.isin(np.arange(60), plus10), bmi - 10, bmi)[:30])]
print(f'   MSA BMI with the four cells as printed: {gm[0][0]:.2f} ± {gm[0][1]:.2f} (Table 1: 25.76 ± 3.60); '
      f'with 10 subtracted from them: {gm[1][0]:.2f} ± {gm[1][1]:.2f}')
a = np.where(np.isin(np.arange(60), plus10), bmi - 10, bmi)
print(f'   BMI MSA vs controls, Student t p: as printed {stats.ttest_ind(bmi[:30], bmi[30:]).pvalue:.3f}; '
      f'with 10 subtracted from the four cells {stats.ttest_ind(a[:30], a[30:]).pvalue:.3f}')

# ---------------------------------------------------------------------------------------------
obs('eGFR equals the 2021 race-free CKD-EPI creatinine equation of the printed Creatinine, Age and Sex.')


def ckd(scr, age, female):
    kappa, alpha = (0.7, -0.241) if female else (0.9, -0.302)
    return 142 * min(scr / kappa, 1) ** alpha * max(scr / kappa, 1) ** -1.2 * 0.9938 ** age * (1.012 if female else 1)


e = np.array([round(ckd(float(r['Creatinine']), int(r['Age']), r['Sex'] == 'Female'), 1) for r in rows])
print(f'   {int(np.sum(np.abs(e - col("eGFR")) < 1e-9))} of 60 eGFR cells equal it at 1 decimal')

# ---------------------------------------------------------------------------------------------
obs('The composite indices are computed from the metal columns as the Variable Dictionary says.')
m = {k: col(k) for k in ('Al', 'Pb', 'Cd', 'Mn', 'As')}
raw = np.round((m['Al'] + m['Pb'] + m['Cd'] + m['Mn'] + m['As']) / 5, 3)
alx = np.round((m['Pb'] + m['Cd'] + m['Mn'] + m['As']) / 4, 3)
nms = np.round(m['Pb'] + m['Cd'] + m['Mn'], 2)
z = np.mean([(v - v.mean()) / v.std(ddof=1) for v in m.values()], axis=0).round(3)
for name, calc in (('Raw_MBI', raw), ('Al_Excluded_Index', alx), ('NMS', nms), ('MBIz', z)):
    print(f'   {name:<18} {int(np.sum(np.abs(calc - col(name)) < 1e-9))} of 60 cells equal')

# ---------------------------------------------------------------------------------------------
TABLE2 = {'Al': (5.78, 0.47, 3.63, 0.64), 'As': (4.04, 0.77, 4.19, 0.82), 'Cd': (0.44, 0.07, 0.41, 0.06),
          'Co': (0.48, 0.08, 0.47, 0.08), 'Cr': (0.48, 0.08, 0.47, 0.09), 'Cu': (1156.17, 62.49, 948.80, 52.33),
          'Fe': (825.09, 98.37, 1176.17, 92.51), 'Mn': (8.88, 0.90, 8.94, 1.03), 'Ni': (0.98, 0.16, 1.01, 0.19),
          'Pb': (2.44, 0.43, 2.52, 0.41), 'Zn': (821.79, 58.59, 995.02, 42.14), 'Raw_MBI': (4.31, 0.26, 3.94, 0.29),
          'NMS': (11.75, 1.05, 11.87, 1.04)}
obs('Table 2 (metals and composites, not reproduced by the generator) recomputed from Dataset S1. '
    'Group means and SDs that differ from the printed value when rounded once to 2 decimals:')


def half_up(x, nd):
    return float(Decimal(repr(float(x))).quantize(Decimal(1).scaleb(-nd), ROUND_HALF_UP))


diffs = twice = 0
for v, printed in TABLE2.items():
    got = (*ms(col(v, 'MSA')), *ms(col(v, 'Control')))
    for g, p in zip(got, printed):
        if half_up(g, 2) != p:
            diffs += 1
            two = half_up(half_up(g, 3), 2)
            twice += two == p
            print(f'   {v}: recomputed {g:.4f}, printed {p}; rounded to 3 then 2 decimals: {two}')
print(f'   {52 - diffs} of 52 printed means and SDs equal the recomputed value rounded to 2 decimals; '
      f'the other {diffs} equal it rounded first to 3 and then to 2 decimals ({twice} of {diffs})')

# ---------------------------------------------------------------------------------------------
obs('Ages: control ages repeat the MSA ages row by row.')
am, ac = col('Age', 'MSA').astype(int), col('Age', 'Control').astype(int)
same = [i + 1 for i in range(30) if am[i] == ac[i]]
print(f'   {len(same)} of 30 controls have the same age as the MSA patient in the same position '
      f'(positions {same[0]}-{same[-1]})')
print(f'   CON04-CON09 ages {[int(x) for x in ac[3:9]]} equal MSA01-MSA06 ages {[int(x) for x in am[0:6]]}')
sex_same = sum(rows[i]['Sex'] == rows[30 + i]['Sex'] for i in range(30))
print(f'   Sex is the same in all positions: {sex_same} of 30')

# ---------------------------------------------------------------------------------------------
obs('Other columns screened with rngdetect screen (CPU, main index): one result file per input CSV '
    'in screen/out_*/; in_positive_control.csv holds two reproduced columns as a control.')
for f in sorted((HERE / 'screen').glob('out_*/*.json')):
    res = json.load(open(f, encoding='utf-8'))
    hits = res.get('hits') or []
    header = (HERE / 'screen' / ('in_' + f.parent.name[4:] + '.csv')).read_text().splitlines()[0]
    found = sorted({f"{h.get('family')} ({h.get('generator')}, seed {h.get('seed')}, draws {h.get('offset')}+)" for h in hits})
    print(f'   {f.parent.name[4:]:<16} columns {header}: {len(hits)} hit(s)'
          + (f' in {", ".join(found)}' if hits else '') + (f'; error: {res["error"]}' if res.get('error') else ''))
print('   window search of the first 200,000 seed-42 draws: '
      + (HERE / 'screen' / 'seed42_window_search.txt').read_text().splitlines()[-1])
print(f'\n{n_obs} observations.')
