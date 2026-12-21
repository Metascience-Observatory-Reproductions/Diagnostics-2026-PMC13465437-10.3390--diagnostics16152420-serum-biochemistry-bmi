# Reproducing data in "Serum Trace-Element Profiles and Exploratory Composite Indices in Multiple System Atrophy: A Case–Control Study" with a random number generator

**Summary**

- Five columns of the paper's participant-level Dataset S1 (sheet `Data`, all 60 participants), BMI, Ferritin, Albumin, CRP and Creatinine, equal normal draws from NumPy's legacy generator with seed 42, rounded to one decimal: 300 of 300 cells. Four of the 60 BMI cells (MSA06, MSA09, MSA14, MSA27) equal the draw plus 10.
- The eGFR column (60 of 60 cells) equals the 2021 CKD-EPI equation applied to the generated creatinine with each participant's age and sex, as the Methods describe.
- The paper presents these columns as the participants' routine biochemistry: Dataset S1 is the "De-identified participant-level dataset underlying the main analyses" (Supplementary Materials), and nothing in the article says any values were simulated.
- The group means, SDs and p values that Table 1 prints for BMI, ferritin, albumin, CRP, creatinine and eGFR are all recomputed exactly from these columns.
- BMI and Ferritin use the same 60 draws (`25 + 3z` and `250 + 60z`), so the two columns are almost perfectly correlated (r = 0.99995) everywhere except the four BMI cells that are 10 higher.

## Paper

Aslı Aksoy Gündoğdu, Bekir Enes Demiryürek. "Serum Trace-Element Profiles and Exploratory Composite Indices in Multiple System Atrophy: A Case–Control Study". *Diagnostics* 2026, 16(15), 2420. DOI: [10.3390/diagnostics16152420](https://doi.org/10.3390/diagnostics16152420). Europe PMC: [PMC13465437](https://europepmc.org/article/PMC/PMC13465437).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## How to reproduce

1. **Find the published values.** Open the article at <https://doi.org/10.3390/diagnostics16152420> and download its supplementary file `diagnostics-16-02420-s001.zip` (Supplementary Materials, <https://www.mdpi.com/article/10.3390/diagnostics16152420/s1>; also in the PMC Open Access copy of PMC13465437). Unzip it and open `Supplementary_Dataset_S1.xlsx`, sheet `Data`. The reproduced values are in columns P (`BMI`), Q (`Ferritin`), R (`Albumin`), S (`CRP`), T (`Creatinine`) and U (`eGFR`), rows 2-61 (participants MSA01-MSA30 then CON01-CON30). `dataset_s1_data.csv` in this repository is a transcription of the whole `Data` sheet, so you can check it against the original.
2. **Get the code.**
   ```
   git clone https://github.com/Metascience-Observatory-Reproductions/Diagnostics-2026-PMC13465437-10.3390--diagnostics16152420-serum-biochemistry-bmi.git
   cd Diagnostics-2026-PMC13465437-10.3390--diagnostics16152420-serum-biochemistry-bmi
   ```
3. **Install.** Python 3, then
   ```
   pip install -r requirements.txt
   ```
   The replay uses NumPy's legacy `RandomState` (the generator behind `np.random.seed` and `np.random.normal`), whose stream has not changed between NumPy versions. `replay.R` needs only base R.
4. **Run the replay.**
   ```
   python replay.py
   ```
   It prints:
   ```
   NumPy legacy RandomState(42), normal draws 0-239; Dataset S1, sheet "Data", 60 rows
     BMI        60 of 60 cells reproduced (4 of them, rows 6, 9, 14, 27, as draw + 10)
     Ferritin   60 of 60 cells reproduced
     Albumin    60 of 60 cells reproduced
     CRP        60 of 60 cells reproduced
     Creatinine 60 of 60 cells reproduced
     eGFR       60 of 60 cells reproduced (2021 CKD-EPI of the generated creatinine, age and sex)
   360 of 360 cells reproduced at the printed precision.
   ```
   Success is the last line `360 of 360 cells reproduced at the printed precision.` and exit status 0. It writes `compare.csv` with the published value, the exact generated value and their difference for every cell.
5. **Check it by hand, without this repository's code.** Paste into any Python session with NumPy:
   ```python
   import numpy as np
   rs = np.random.RandomState(42)
   print(np.round(rs.normal(250, 60, 3), 1))   # Ferritin, draws 0-2
   rs.normal(size=57)                          # skip to draw 60
   print(np.round(rs.normal(4.2, 0.3, 3), 1))  # Albumin, draws 60-62
   rs = np.random.RandomState(42)
   print(np.round(rs.normal(25, 3, 3), 1))     # BMI, draws 0-2
   ```
   It prints
   ```
   [279.8 241.7 288.9]
   [4.1 4.1 3.9]
   [26.5 24.6 26.9]
   ```
   These are the published cells Q2:Q4 (Ferritin of MSA01-MSA03: 279.8, 241.7, 288.9), R2:R4 (Albumin: 4.1, 4.1, 3.9) and P2:P4 (BMI: 26.5, 24.6, 26.9).
6. **The other language.** `Rscript replay.R` replays the same recipe in base R (it loads NumPy's seed-42 Mersenne Twister state from `mt19937_seed42_state.txt` into R's own Mersenne Twister) and ends with `360 of 360 cells reproduced at the printed precision.`

## Dataset

Dataset S1 has one row per participant (30 with multiple system atrophy, 30 controls) and 30 columns: age, sex, eleven serum metals, BMI, the routine biochemistry, clinical scores and four composite indices. Its second sheet, `Variable Dictionary`, describes the reproduced columns as "Body mass index" (kg/m²), "Serum ferritin concentration" (ng/mL), "Serum albumin concentration" (g/dL), "C-reactive protein concentration" (mg/L), "Serum creatinine concentration" (mg/dL) and "Estimated glomerular filtration rate calculated using CKD-EPI 2021".

What the article says about these values:

- Data Availability Statement: "De-identified participant-level data underlying the main analyses are provided in Dataset S1."
- Supplementary Materials: "Dataset S1: De-identified participant-level dataset underlying the main analyses, with a separate variable dictionary worksheet."
- Methods (2.3. Blood Sampling and Laboratory Analysis): "Routine biochemical parameters potentially relevant to metal metabolism or systemic confounding were also recorded, including ferritin, C-reactive protein, creatinine, estimated glomerular filtration rate (eGFR), and albumin. eGFR was calculated using the 2021 race-free CKD-EPI creatinine equation. These parameters were measured using routine accredited clinical chemistry procedures."
- Table 1 caption: "Demographic, clinical, and routine biochemical characteristics of the study population."
- Results (3.1): "The groups were comparable in age, sex distribution, ferritin, albumin, CRP, creatinine, eGFR, and BMI."

The only random procedures the article mentions are the laboratory run order ("Patient and control samples were analyzed in the same batch in randomized mixed order") and bootstrap confidence intervals. It does not say that any values were simulated.

## Finding

The complete program below writes every reproduced cell (it runs as it stands and writes `generated_columns.csv`):

```python
import csv

import numpy as np

N = 60   # rows MSA01-MSA30, then CON01-CON30

# Age and sex of each row, as published in Dataset S1 (not generated; needed for eGFR)
AGE = [62, 67, 71, 82, 66, 44, 56, 58, 53, 59, 61, 77, 60, 76, 72, 71, 56, 55, 58, 54, 59, 61, 59, 53, 56, 78, 64, 66, 61, 67,
       56, 58, 53, 62, 67, 71, 82, 66, 44, 65, 61, 77, 60, 76, 72, 71, 56, 55, 58, 54, 59, 61, 59, 53, 56, 78, 64, 66, 61, 67]
FEMALE = [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
          0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]

# BMI: draws 0-59
np.random.seed(42)
bmi = np.round(np.random.normal(25, 3, N), 1)

# Ferritin, Albumin, CRP, Creatinine: the seed is set again, so Ferritin reuses draws 0-59
np.random.seed(42)
ferritin = np.round(np.random.normal(250, 60, N), 1)     # draws 0-59
albumin = np.round(np.random.normal(4.2, 0.3, N), 1)     # draws 60-119
crp = np.round(np.random.normal(2, 1, N), 1)             # draws 120-179
creatinine = np.round(np.random.normal(0.9, 0.2, N), 1)  # draws 180-239

# Four BMI cells (MSA06, MSA09, MSA14, MSA27) are printed 10 higher than the draw
for row in [6, 9, 14, 27]:
    bmi[row - 1] = bmi[row - 1] + 10

# eGFR: 2021 race-free CKD-EPI creatinine equation of the rounded creatinine
egfr = []
for i in range(N):
    if FEMALE[i]:
        kappa, alpha, sex_factor = 0.7, -0.241, 1.012
    else:
        kappa, alpha, sex_factor = 0.9, -0.302, 1.0
    ratio = creatinine[i] / kappa
    value = 142 * min(ratio, 1) ** alpha * max(ratio, 1) ** -1.2 * 0.9938 ** AGE[i] * sex_factor
    egfr.append(round(value, 1))

with open('generated_columns.csv', 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(['BMI', 'Ferritin', 'Albumin', 'CRP', 'Creatinine', 'eGFR'])
    for i in range(N):
        w.writerow([round(bmi[i], 1), ferritin[i], albumin[i], crp[i], creatinine[i], egfr[i]])
```

- **Distributions.** Each column is a normal distribution with round constants: BMI mean 25, SD 3; ferritin 250, 60; albumin 4.2, 0.3; CRP 2, 1; creatinine 0.9, 0.2. All are rounded to one decimal, as printed. The same parameters are used for patients and controls: the 60 rows are one run of draws, MSA rows first.
- **Stream positions.** Ferritin, albumin, CRP and creatinine are draws 0-59, 60-119, 120-179 and 180-239 of one seed-42 stream, in column order. BMI is draws 0-59 again, so it was drawn from a fresh seed 42 (before or after the other four; the order cannot be told from the values).
- **BMI + 10.** In four MSA rows (MSA06, MSA09, MSA14, MSA27) the printed BMI is 10.0 higher than the draw. Without the +10 these participants' BMI would be 24.3, 23.6, 19.3 and 21.5; with it they are 34.3, 33.6, 29.3 and 31.5.
- **Derived column.** eGFR is computed from the rounded creatinine (60 of 60; with the unrounded creatinine none of the 60 agree), with the published age and sex.
- **Not reproduced.** Age, sex, the eleven metal columns, disease duration, UMSARS scores and LDED are not reproduced by any generator we tried (see "Not explained"). The composite indices (Raw_MBI, Al_Excluded_Index, MBIz, NMS) are computed from the metal columns exactly as the Variable Dictionary says.
- The paper does not say that these values were simulated.

To run the replay and check it against the published file, see "How to reproduce".

## Published vs generated values

First rows, the four BMI cells printed as draw + 10, and last rows (all 60 rows and the eGFR column are in `compare.csv`):

<table>
<tr><th rowspan="2">Participant_ID</th><th colspan="2">BMI</th><th colspan="2">Ferritin</th><th colspan="2">Albumin</th><th colspan="2">CRP</th><th colspan="2">Creatinine</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>MSA01</td><td>26.5</td><td>26.5</td><td>279.8</td><td>279.8</td><td>4.1</td><td>4.1</td><td>2.8</td><td>2.8</td><td>1</td><td>1.0</td></tr>
<tr><td>MSA02</td><td>24.6</td><td>24.6</td><td>241.7</td><td>241.7</td><td>4.1</td><td>4.1</td><td>1.1</td><td>1.1</td><td>0.7</td><td>0.7</td></tr>
<tr><td>MSA03</td><td>26.9</td><td>26.9</td><td>288.9</td><td>288.9</td><td>3.9</td><td>3.9</td><td>3.4</td><td>3.4</td><td>0.7</td><td>0.7</td></tr>
<tr><td>MSA06</td><td>34.3</td><td>24.3 + 10</td><td>236</td><td>236.0</td><td>4.6</td><td>4.6</td><td>4.2</td><td>4.2</td><td>1</td><td>1.0</td></tr>
<tr><td>MSA09</td><td>33.6</td><td>23.6 + 10</td><td>221.8</td><td>221.8</td><td>4.3</td><td>4.3</td><td>2.1</td><td>2.1</td><td>0.7</td><td>0.7</td></tr>
<tr><td>MSA14</td><td>29.3</td><td>19.3 + 10</td><td>135.2</td><td>135.2</td><td>4.7</td><td>4.7</td><td>2.5</td><td>2.5</td><td>0.7</td><td>0.7</td></tr>
<tr><td>MSA27</td><td>31.5</td><td>21.5 + 10</td><td>180.9</td><td>180.9</td><td>4.5</td><td>4.5</td><td>0.8</td><td>0.8</td><td>1</td><td>1.0</td></tr>
<tr><td>MSA30</td><td>24.1</td><td>24.1</td><td>232.5</td><td>232.5</td><td>4.4</td><td>4.4</td><td>2.3</td><td>2.3</td><td>1.7</td><td>1.7</td></tr>
<tr><td>CON01</td><td>23.2</td><td>23.2</td><td>213.9</td><td>213.9</td><td>4.2</td><td>4.2</td><td>2.3</td><td>2.3</td><td>1</td><td>1.0</td></tr>
<tr><td>CON29</td><td>26</td><td>26.0</td><td>269.9</td><td>269.9</td><td>4.5</td><td>4.5</td><td>1.7</td><td>1.7</td><td>0.8</td><td>0.8</td></tr>
<tr><td>CON30</td><td>27.9</td><td>27.9</td><td>308.5</td><td>308.5</td><td>4.4</td><td>4.4</td><td>4.7</td><td>4.7</td><td>1.1</td><td>1.1</td></tr>
</table>

## Supporting observations

From `python checks.py`:

1. **Table 1 is computed from these columns.** Every group mean ± SD that Table 1 prints for BMI (25.76 ± 3.60 vs 24.64 ± 2.80), ferritin (238.72 ± 54.01 vs 242.72 ± 55.87), albumin, CRP (1.91 ± 1.02 vs 2.28 ± 0.95), creatinine and eGFR (83.6 ± 19.1 vs 82.5 ± 16.0) is recomputed exactly from Dataset S1. The printed p values equal the Student t-test (BMI 0.182, ferritin 0.779, albumin 1.000, CRP 0.149, eGFR 0.814) or, for creatinine, the Mann–Whitney U test (0.922). Age, sex, age at onset, disease duration and the UMSARS scores in Table 1 also recompute exactly.
2. **BMI and Ferritin share their draws.** Over the 56 rows without the +10, r(BMI, Ferritin) = 0.99995 and Ferritin − 20 × BMI lies between −250.90 and −249.10. In the four other rows BMI is 9.95 to 10.04 above the value Ferritin implies. With the four cells as printed, the MSA mean BMI is 25.76 ± 3.60 (Table 1) and the group comparison gives p = 0.182; with 10 subtracted from them it would be 24.43 ± 2.69 and p = 0.772.
3. **eGFR** equals the 2021 CKD-EPI equation of the printed creatinine, age and sex in 60 of 60 rows.
4. **Composite indices** (Raw_MBI, Al_Excluded_Index, NMS, MBIz) equal their Variable Dictionary definitions computed from the metal columns in 60 of 60 rows each.
5. **Table 2** (metals, not generator output): 48 of the 52 printed group means and SDs equal the values recomputed from Dataset S1 rounded to two decimals; the other 4 (Co, Ni, Pb, Zn) equal them when rounded first to three and then to two decimals.
6. **Ages.** 20 of the 30 controls (positions 11-30) have the same age as the MSA patient in the same position, and the ages of CON04-CON09 equal those of MSA01-MSA06. Sex is the same in all 30 positions. The article says controls were "frequency matched to the MSA group to achieve comparable age and sex distributions at the group level" (2.1).
7. **Other columns screened.** Age, the eleven metals (each group's 30 values and the whole 60-value columns), disease duration, UMSARS Parts I and II and LDED were screened with `rngdetect screen` against the main index in 14 files: no hits. A control file with the Ferritin and Albumin columns gave both hits (NumPy seed 42, draws 0 and 60). The window search of the first 200,000 seed-42 draws found no correlation above 0.8329. Output is in `screen/`.

## Figure comparison

The reproduced columns are not plotted in any figure. Figure 1 shows Al, Cu, Fe and Zn and Figure S1 shows ROC curves for raw MBI, Cu and Al, none of which the generator reproduces, so there is no figure overlay.

## Not explained

- **The +10 in four BMI cells.** Rows MSA06, MSA09, MSA14 and MSA27 are 10.0 above the draw. Nothing in the file or the article marks these cells.
- **The other columns.** Age, sex, the eleven metals, disease duration, UMSARS Part I and II and LDED are not reproduced by any generator in the main index (`screen/`), nor by any 30-value window of the first 200,000 normal or uniform draws of NumPy seed 42 (`screen/seed42_window_search.py`: the largest |r| with any group's column is 0.8329, where a match gives 1). They may be measured values, or generated in another way.
- **Order of the two seed-42 runs.** BMI and Ferritin start from the same seed; which was drawn first cannot be told from the values.

## Open checks

- We did not search for an earlier version of this work (thesis, preprint or conference abstract); one could show whether the dataset changed.
- The four BMI cells could be compared with the paper's other analyses that use BMI, if any are reported in the supplementary tables.

## Status

- Found with `rngdetect` version 0.6.1 (PMC Open Access supplementary-spreadsheet screen, 2026-12-21).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Opus 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | Supplementary_Dataset_S1.xlsx [Data] Ferritin, Q2:Q61 | `np.random.seed(42)`, then `np.random.normal(250, 60, 60)` | — | 0–59 | 60 of 60 |
| F1B2 | Supplementary_Dataset_S1.xlsx [Data] Albumin, R2:R61 | `np.random.seed(42)`, then `np.random.normal(4.2, 0.3, 120)` | — | 60–119 | 60 of 60 |
| F1B3 | Supplementary_Dataset_S1.xlsx [Data] CRP, S2:S61 | `np.random.seed(42)`, then `np.random.normal(2, 1, 180)` | — | 120–179 | 60 of 60 |
| F1B4 | Supplementary_Dataset_S1.xlsx [Data] Creatinine, T2:T61 | `np.random.seed(42)`, then `np.random.normal(0.9, 0.2, 240)` | — | 180–239 | 60 of 60 |
| F1B5 | Supplementary_Dataset_S1.xlsx [Data] BMI, P29:P61 | `np.random.seed(42)`, then `np.random.normal(25, 3, 60)` | — | 27–59 | 33 of 33 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
- **Normal draws** count standard-normal values (NumPy's legacy polar method, generated in pairs).
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `README.md` | this description |
| `dataset_s1_data.csv` | transcription of Dataset S1, sheet `Data` (all 60 rows, all 30 columns) |
| `replay.py` | regenerates BMI, Ferritin, Albumin, CRP, Creatinine and eGFR with NumPy and compares every cell; writes `compare.csv` |
| `replay.R` | the same recipe in base R |
| `mt19937_seed42_state.txt` | NumPy's seed-42 Mersenne Twister state (624 words), read by `replay.R` |
| `checks.py` | recomputes Tables 1 and 2, derived columns and other consistency checks |
| `compare.csv` | published, generated and difference for every reproduced cell |
| `screen/` | `rngdetect screen` output for the columns not reproduced, the CSVs screened, and `seed42_window_search.py` with its output |
| `requirements.txt` | Python packages |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
Rscript replay.R
cd rngdetect_replay_kit && python replay.py
```

**Funding stated** (Funding). "This research received no external funding."
