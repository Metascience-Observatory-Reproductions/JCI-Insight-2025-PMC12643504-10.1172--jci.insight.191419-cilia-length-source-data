# Reproducing data in "Molecular pathology and cystogenic propensity of the ADPKD Taiwan founder variant" with a random number generator

**Summary**

- 256 cells of the sheet `Fig5B` in the supplementary "Supporting data values" spreadsheet equal the output of seeded NumPy generators: 150 cells of `Length_R801X het` (rows 2–151) and 106 cells of `Length_R801X homo` (86 in rows 2–117, 20 in rows 193–212).
- The recipe is `np.random.seed(0)` with normal draws, `4.2 + 0.6 z` for the heterozygous column and `3.5 + 0.4 z` (stream positions 184–299) for the homozygous column, plus 20 homozygous cells from `default_rng(42)`. `replay.py` prints `256 of 256 cells reproduced.`
- The paper presents these columns as the cilia lengths behind the Figure 5B violin plots ("Violin plots of renal primary cilia length and cilia density"). It does not say they were simulated.
- Inside the seed-0 window of the homozygous column, two runs of rows (21–37 and 72–84, 30 cells) hold other values with fewer decimals; the remaining 127 heterozygous and 105 homozygous cells do not match any generator tried.

## Paper

Louise F. Kimura, Orhi Esarte Palomero, Megan Larmore, Paul G. DeCaen, Thuy N. Vien. "Molecular pathology and cystogenic propensity of the ADPKD Taiwan founder variant". *JCI Insight* 2025, volume 10, issue 21, article e191419.
DOI: <https://doi.org/10.1172/jci.insight.191419> · Europe PMC: <https://europepmc.org/article/PMC/PMC12643504>

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## Table or Dataset

The values are in sheet `Fig5B` of `jciinsight-10-191419-s083.xlsx` (the paper's "Supporting data values"; the file is not redistributed here, see `sources/`). The sheet has five `Length_*` columns (356, 199, 91, 277 and 211 values) and five `Density_*` columns (36 values each). `JCI-Insight-2025-PMC12643504-10.1172--jci.insight.191419-cilia-length-source-data.csv` is a transcription of the whole sheet (non-breaking spaces in the headers written as ordinary spaces; one added `sheet_row` column).

What the paper says:

- Figure 5 legend, panel B: "(B) Violin plots of renal primary cilia length and cilia density. Horizontal red line indicates the average and cyan lines indicate the 25 and 75 percentiles of each data set. The sample size is indicated in the parentheses." Panel A is described as "Immunohistochemistry confocal images of embryonic kidney (E14–E16) sections from mice expressing PKD2 truncation alleles."
- Results: "We observed statistically fewer and shorter primary cilia from mice expressing either of the variant alleles, but the greatest impact was observed from the Pkd2R652X/R652X embryonic kidneys (Figure 5B)."
- Data availability: "Values associated with the main manuscript and supplement material, including values for all data points shown in graphs and values behind any reported means, are available in the Supporting Data Values file."
- Statistics (Methods): "electrophysiology and imaging datasets were analyzed (GraphPad or Origen) using 1-way ANOVA, paired 2-tailed Student’s t tests (equal sample sizes) or unpaired Student’s t tests (unequal sample sizes)."

The article text contains no sentence about simulated, random or synthetic values (searched for `simulat`, `random`, `synthetic`, `seed`, `hypothetical`, `illustrat`; the only hits are two reference titles).

## Finding

```python
import numpy as np
np.random.seed(0)                          # legacy MT19937, seed 0
het  = np.random.normal(4.2, 0.6, 150)     # draws   0-149  -> Length_R801X het,  rows 2-151
_    = np.random.normal(size=34)           # draws 150-183  -> no sheet value matches
homo = np.random.normal(3.5, 0.4, 116)     # draws 184-299  -> Length_R801X homo, rows 2-117 (30 of them overwritten)

z = np.random.default_rng(42).standard_normal(180)   # PCG64, seed 42
homo_b = 1.8064517 + 0.5806452 * z[160:180]          # -> Length_R801X homo, rows 193-212
```

- Het column: 150 consecutive cells, rows 2–151, equal `4.2 + 0.6 z` rounded to nine decimals (a normal with mean 4.2 and SD 0.6).
- Homo column: rows 2–117 follow one run of the same seed-0 stream with `3.5 + 0.4 z` (row = stream position − 182). 86 of those 116 cells equal the generated value rounded to nine decimals: rows 2–20, 38–71 and 85–117. Rows 21–37 and 72–84 hold other values (see Not explained).
- Homo rows 193–212 (20 cells, six decimals) equal `1.8064517 + 0.5806452 z` for PCG64 seed 42, positions 160–179. The two parameters are fixed only to about six digits by 20 values; the replay uses the roundest pair that reproduces them.
- A cell counts as reproduced when it equals the generated value rounded to the digits stored in the sheet (half a unit of the last digit). All differences are below 5·10⁻¹⁰ (seed 0) and 5·10⁻⁷ (seed 42).
- The paper does not say the values were simulated; the legend and Data availability statement present them as the plotted measurements.

Run `python replay.py`; it writes `compare.csv` and ends with:

```
256 of 256 cells reproduced.
```

## Published vs generated values

Built from `compare.csv` (first and last rows of each block; the rest is in the file).

<table>
<tr><th rowspan="2">sheet row</th><th colspan="2">Length_R801X het (seed 0, 4.2 + 0.6 z, positions 0&ndash;149)</th></tr>
<tr><th>published</th><th>generated (rounded as stored)</th></tr>
<tr><td>2</td><td>5.258431408</td><td>5.258431408</td></tr>
<tr><td>3</td><td>4.440094325</td><td>4.440094325</td></tr>
<tr><td>4</td><td>4.78724279</td><td>4.787242790</td></tr>
<tr><td colspan="3" align="center">&hellip;</td></tr>
<tr><td>150</td><td>3.410455554</td><td>3.410455554</td></tr>
<tr><td>151</td><td>3.923049237</td><td>3.923049237</td></tr>
</table>

<table>
<tr><th rowspan="2">sheet row</th><th colspan="2">Length_R801X homo, seed 0 (3.5 + 0.4 z, positions 184&ndash;299; rows 21&ndash;37 and 72&ndash;84 not reproduced)</th></tr>
<tr><th>published</th><th>generated (rounded as stored)</th></tr>
<tr><td>2</td><td>3.75009258</td><td>3.750092580</td></tr>
<tr><td>3</td><td>2.859176938</td><td>2.859176938</td></tr>
<tr><td colspan="3" align="center">&hellip;</td></tr>
<tr><td>20</td><td>3.939863838</td><td>3.939863838</td></tr>
<tr><td>38</td><td>3.117622</td><td>3.117622000</td></tr>
<tr><td>39</td><td>3.36160729</td><td>3.361607290</td></tr>
<tr><td colspan="3" align="center">&hellip;</td></tr>
<tr><td>71</td><td>3.372268633</td><td>3.372268633</td></tr>
<tr><td>85</td><td>3.535368835</td><td>3.535368835</td></tr>
<tr><td>86</td><td>3.375645531</td><td>3.375645531</td></tr>
<tr><td colspan="3" align="center">&hellip;</td></tr>
<tr><td>117</td><td>3.648022355</td><td>3.648022355</td></tr>
</table>

<table>
<tr><th rowspan="2">sheet row</th><th colspan="2">Length_R801X homo, PCG64 seed 42 (1.8064517 + 0.5806452 z, positions 160&ndash;179)</th></tr>
<tr><th>published</th><th>generated (rounded as stored)</th></tr>
<tr><td>193</td><td>1.246061</td><td>1.246061</td></tr>
<tr><td>194</td><td>1.385353</td><td>1.385353</td></tr>
<tr><td>195</td><td>3.042337</td><td>3.042337</td></tr>
<tr><td colspan="3" align="center">&hellip;</td></tr>
<tr><td>211</td><td>1.737565</td><td>1.737565</td></tr>
<tr><td>212</td><td>1.972415</td><td>1.972415</td></tr>
</table>

## Supporting observations (`python checks.py`)

1. **Stored precision changes in runs.** Het rows 2–151 are stored with nine decimals (eight or seven where a trailing zero was dropped); the rest of the sheet's length columns hold 1–3, 4–5 or 6–7 decimals, in runs (e.g. het rows 152–171 four to five, 172–233 one to three, 234–278 six to seven). In the homozygous column, the reproduced seed-0 rows (2–20, 38–71, 85–117) are stored with up to nine decimals (fewer where trailing zeros were dropped), rows 193–212 with six.
2. **Reproduced rows look different from the others.** Het, reproduced rows (n = 150): mean 4.275, SD 0.614; other rows (n = 127): mean 3.749, SD 2.099. Homo, reproduced rows (n = 106): mean 3.176, SD 0.793; other rows (n = 105): mean 3.582, SD 1.891.
3. **A seed-0 stream window with gaps.** Homo rows 2–117 line up with stream positions 184–299. Of those 116 rows, 30 (rows 21–37 and 72–84) are not the generated value. Their published means are 2.240 and 2.077 against generated 3.544 and 3.338, and their correlation with the draws at the aligned positions is −0.42 and +0.40 (n = 17 and 13), so they are not a transform of them.
4. **Sample sizes.** Sheet `Length_*` columns have 356, 199, 91, 277 and 211 values; the labels under the Figure 5B violins read (356), (289), (91), (278) and (210). The `Density_*` columns have 36 integers each; the labels read (34).
5. **Statistics recomputed from the sheet.** Column mean/SD: WT 4.961/2.013, +/R652X 3.148/1.611, R652X/R652X 1.935/0.607, +/R801X 4.034/1.511, R801X/R801X 3.378/1.458. One-way ANOVA F = 85.40, P = 2.1·10⁻⁶³; Student t, WT vs +/R801X P = 3.3·10⁻¹⁰, R652X/R652X vs R801X/R801X P = 1.3·10⁻¹⁷. The figure prints P values between P=0.001 and P<0.0001. Removing the reproduced R801X rows leaves those comparisons significant (P = 1.5·10⁻⁸, 9.4·10⁻¹⁰, 1.4·10⁻¹³ for WT vs +/R801X, WT vs R801X/R801X, R652X/R652X vs R801X/R801X).
6. **Other length columns.** `Length_WT`, `Length_R652X_Het` and `Length_R652X homo` have no seed-0 normal window with a correlation above chance level (best |r| 0.207, 0.275, 0.400 against about 0.24, 0.32, 0.47 expected by chance).

## Not explained

- **Het rows 152–278 (127 cells) and homo rows 21–37, 72–84, 118–192 (105 cells).** None equals a generator output. `rngdetect screen` (CPU, no `--deep`: ordered, sorted and trend matching against every seed of the main index) on twelve column blocks cut at the changes of stored precision, including these rows and all of `Length_WT`, `Length_R652X_Het` and `Length_R652X homo`, returned no hits (`screen/`). Short runs of two to five digits may be measured values, hand-entered values or values from a generator not in the index; this was not distinguished.
- **Draws 150–183 of the seed-0 stream** (34 values) and the draws after 299 appear in no column.
- **The two overwritten runs (rows 21–37, 72–84).** The sheet holds other values where the seed-0 stream would continue. Some have eight to ten decimals, so they are not simply rounded measurements; how they got there is not known.
- **Why the PCG64 block uses `1.8064517 + 0.5806452 z`.** Only the six-decimal values constrain the parameters.
- **P values and sample sizes** in observation 4 and 5 differ from the figure; the paper does not state the post-hoc test or the unit of analysis, so this is not a finding about the generated rows.
- **Naming.** The sheet's density columns say R654X, the figure says R652X, and the text uses both R654X and R652X; none of this affects the match.

## Open checks

- Whether the Figure 5B violins are drawn from these columns (no comparison of the plotted shapes with the sheet was made).
- The raw data in the Northwestern ARCH library (<https://doi.org/10.21985/n2-vqcr-ka87>, cited in the Data availability statement) was not downloaded; it may show what the per-cilium lengths were.
- No earlier version (preprint, thesis) was found: a Europe PMC preprint search for the title and for PKD2 R801X/R803X/R654X returned only the published article. Theses were not searched.
- Other sheets of the supplementary file were screened only by the original run (178 sequences, two findings, both in `Fig5B`); this repository did not re-screen them.

## Status

- Found with `rngdetect` version 0.1.0 (PMC Open Access supplementary-spreadsheet screen, 2026-11-13).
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
> this write-up were prepared with AI assistance (Claude Sonnet 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

## Technical notes

- `np.random.normal(loc, scale, n)` on the legacy `RandomState` is `loc + scale * standard_normal(n)`; the stream is the legacy MT19937 polar-method normal sequence with no leading single draw (`numpy_legacy:normal:even`). Positions above count normal draws, not 32-bit words.
- The het block is stream positions 0–149 and the homo block 184–299 of the same seed-0 stream, which is why one program is a plausible reading; the 34 draws between them are unaccounted for.
- The second block is `numpy_pcg64:normal`, seed 42, `default_rng(42).standard_normal`, positions 160–179.
- A cell is reproduced when |published − generated| ≤ half a unit of the last stored digit (5·10⁻¹⁰ for the nine-decimal blocks, 5·10⁻⁷ for the six-decimal block).

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | jciinsight-10-191419-s083.xlsx [Fig5B], column 'Length_R801X het' | `np.random.seed(0)`, then `np.random.normal(4.2, 0.6, 150)` | — | 0–149 | 150 of 150 |
| F1B2 | jciinsight-10-191419-s083.xlsx [Fig5B], column 'Length_R801X homo' | `np.random.seed(0)`, then `np.random.normal(3.5, 0.4, 254)` | — | 220–253 | 34 of 34 |
| F1B3 | jciinsight-10-191419-s083.xlsx [Fig5B], column 'Length_R801X homo' | `np.random.seed(0)`, then `np.random.normal(3.5, 0.4, 300)` | — | 267–299 | 33 of 33 |
| F1B4 | jciinsight-10-191419-s083.xlsx [Fig5B], column 'Length_R801X homo' | `np.random.seed(0)`, then `np.random.normal(3.5, 0.4, 203)` | — | 184–202 | 19 of 19 |
| F2B1 | jciinsight-10-191419-s083.xlsx [Fig5B], column 'Length_R801X homo' | `rng = np.random.default_rng(42)`, then `rng.normal(1.8064517, 0.5806452, 180)` | — | 160–179 | 20 of 20 |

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
| `README.md` | this write-up |
| `JCI-Insight-2025-PMC12643504-10.1172--jci.insight.191419-cilia-length-source-data.csv` | the whole sheet `Fig5B`, transcribed |
| `replay.py` | NumPy-only regeneration of the 256 cells; writes `compare.csv`; exits non-zero on a mismatch |
| `compare.csv` | published, generated (exact) and difference for the 256 cells |
| `checks.py` | the supporting observations above |
| `screen/` | `rngdetect screen` input, output and log for the unreproduced blocks |
| `requirements.txt` | `numpy`, `scipy` |
| `sources/` | the downloaded spreadsheet; gitignored, not pushed |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
cd rngdetect_replay_kit && python replay.py
```

**Funding stated** (Funding support). "Ruth L. Kirschstein NRSA individual postdoctoral fellowship (F32DK137477-01A1 to OEP). Northwestern University KUH training grants (U2CDK129917 and TL1DK132769 to OEP). National Institute of Diabetes and Digestive and Kidney Diseases (R01 DK123463-01 and R01 DK131118-01 to PGD). Sao Paulo Research Foundation (FAPESP-2019/26414-2 to LFK)."
