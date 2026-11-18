# Reproducing data in "Development and validation of an inflammatory-immune-nutritional integrated scoring system: a novel strategy for predicting postoperative survival in non-small cell lung cancer" with a random number generator

**Summary**

- In the supplementary dataset (Supplemental Information 1, sheet `raw data`), 13 consecutive rows (Excel rows 256–268, ID 255–267) hold, in 12 blood and tumour columns, exactly the values of R's `runif()` after `set.seed(123)`, each scaled to a round range (for example `WBC = 4 + 6u`, `PLT = 100 + 200u`), then rounded to the printed precision: 156 of 156 values.
- The `Age` column of the same rows equals `round(61 + 10z)` for R's `rnorm()` after `set.seed(123)` in 12 of 13 rows; nine derived index columns of these rows (117 values) equal the usual formulas applied to the rounded values. In all, `replay.py` reproduces 285 of 285 claimed values.
- The paper presents the file as "The full de-identified dataset (n = 473)" of measured patient data and does not mention simulated or generated values.
- Table 2's "Total (n = 473)" medians and quartiles equal the sheet's only when these 13 rows are included (57 of 57 numbers; 25 of 57 without them).

## Paper

Qing Huang, Nie Xu, Ke Xu. "Development and validation of an inflammatory-immune-nutritional integrated scoring system: a novel strategy for predicting postoperative survival in non-small cell lung cancer". *PeerJ* 14 (2026), article 21122.
DOI: [10.7717/peerj.21122](https://doi.org/10.7717/peerj.21122) · Europe PMC: [PMC13064673](https://europepmc.org/article/PMC/PMC13064673)

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## Dataset

A retrospective cohort of 473 patients with stage I–IIIA non-small cell lung cancer from two hospitals. Supplemental Information 1 (`peerj-14-21122-s001.xlsx`, one sheet of 473 rows × 48 columns) is described by its caption as:

> "Hematological Data of 473 NSCLC Patients Used for IINS Development and Validation. The full de-identified dataset (n = 473) used to develop and validate the Inflammatory-Immune-Nutritional Score (IINS) for postoperative prognostic assessment in non-small cell lung cancer (NSCLC)."

- Methods, *Data collection*: "Preoperative hematological parameters within one week before surgery were collected via electronic medical record systems, including WBC count, NEUT count, lymphocyte count, platelet count, albumin, CRP, lactate dehydrogenase (LDH), hydroxybutyrate dehydrogenase (HBDH), alkaline phosphatase (ALP), and total serum cholesterol."
- Methods, *Patients*: "all patient data were anonymized prior to analysis."
- Data Availability: "The full de-identified dataset of 473 NSCLC patients, including demographic variables (age, gender, smoking history, ECOG, BMI, FEV1/FVC)", and the listed hematological, calculated and outcome variables, "are available in the Supplemental File."

The sheet is transcribed in `PeerJ-2026-PMC13064673-10.7717--peerj.21122-nsclc-blood-markers.csv` (the paper's column names, plus `sheet_row`). The words "simulated", "synthetic", "hypothetical" and "seed" do not occur in the article XML; the only randomness it mentions ("randomly" twice) is the 7:3 split into training and validation sets, and the one "illustrated" refers to the workflow figure.

## Finding

```r
set.seed(123)
u <- runif(13602)                       # one stream
WBC  <- round(  4 +   6   * u[6768:6780], 2)    # sheet rows 256-268
NEUT <- round(  2 +   5   * u[7268:7280], 2)
LY   <- round(  1 +   2   * u[7768:7780], 2)
MOMO <- round(  0.2 + 0.6 * u[8268:8280], 2)
HGB  <- round(110 +  50   * u[8768:8780])
PLT  <- round(100 + 200   * u[9268:9280])
CRP  <- round(  0.1 + 9.9 * u[9768:9780], 2)
ALB  <- round( 35 +  15   * u[10268:10280])
CHO  <- round(150 + 100   * u[10768:10780])
HBDH <- round(100 + 150   * u[11768:11780])
ALP  <- round( 40 +  80   * u[12268:12280])
tumor_diameter <- round(1 + 14 * u[13590:13602], 1)

set.seed(123)
Age <- round(61 + 10 * rnorm(272)[260:272])     # 12 of 13 rows
```

- Twelve columns of the block are uniform draws over round ranges; the range is a round-number one that reproduces every printed value. Each is rounded to the precision printed in the sheet (two decimals for WBC, NEUT, LY, MOMO and CRP; one for tumor diameter; integers for the rest).
- Eleven of the twelve sit exactly 500 draws apart (offsets 6767, 7267, …, 12267, i.e. slots 13 to 24 of a 500-draw grid, with slot 22 unused by these columns); tumor diameter (13589) is off that grid. The column order in the stream (WBC, NEUT, LY, MOMO, HGB, PLT, CRP, ALB, CHO, …, HBDH, ALP) differs from the sheet's column order.
- `Age` comes from a separate run of the same seed through `rnorm()`, at normal-draw index 259. In 12 of 13 rows it equals `round(61 + 10z)`. ID 260 shows 82 where `61 + 10z` is 83.93 (not claimed; see "Not explained").
- NLR, PLR, LMR, SII, HALP, SIRI, CAR, PNI and AAPR of these rows are formulas of the **rounded** raw values (13 of 13 each, using the same formulas that fit the other 460 rows). With unrounded generated inputs far fewer match (`checks.py`, item 5).
- The paper does not say that any value was simulated or generated.

Run `python replay.py` (NumPy only; R's generator is implemented from its documented algorithm). It prints

```
285 of 285 claimed values reproduced (168 of 168 drawn, 117 of 117 derived).
```

`Rscript replay.R` gives `168 of 168 claimed values reproduced in R.`

## Published vs generated values

Sheet values and generated values (rounded as printed), for 10 of the 13 columns; `compare.csv` has all of them with the unrounded draws and differences. † = not claimed.

<table>
<tr><th rowspan="2">ID</th><th colspan="2">WBC</th><th colspan="2">NEUT</th><th colspan="2">LY</th><th colspan="2">PLT</th><th colspan="2">CRP</th><th colspan="2">HBDH</th><th colspan="2">tumor diameter</th><th colspan="2">Age</th><th colspan="2">HGB</th><th colspan="2">CHO</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>255</td><td>7.16</td><td>7.16</td><td>3.6</td><td>3.60</td><td>2.48</td><td>2.48</td><td>101</td><td>101</td><td>5.59</td><td>5.59</td><td>204</td><td>204</td><td>9.8</td><td>9.8</td><td>46</td><td>46</td><td>145</td><td>145</td><td>170</td><td>170</td></tr>
<tr><td>256</td><td>6.99</td><td>6.99</td><td>3.43</td><td>3.43</td><td>2.22</td><td>2.22</td><td>160</td><td>160</td><td>6.29</td><td>6.29</td><td>192</td><td>192</td><td>1.1</td><td>1.1</td><td>56</td><td>56</td><td>143</td><td>143</td><td>203</td><td>203</td></tr>
<tr><td>257</td><td>5.9</td><td>5.90</td><td>2.73</td><td>2.73</td><td>2.51</td><td>2.51</td><td>107</td><td>107</td><td>4.03</td><td>4.03</td><td>131</td><td>131</td><td>2.7</td><td>2.7</td><td>56</td><td>56</td><td>121</td><td>121</td><td>215</td><td>215</td></tr>
<tr><td>258</td><td>8.92</td><td>8.92</td><td>4.17</td><td>4.17</td><td>1.52</td><td>1.52</td><td>197</td><td>197</td><td>6.37</td><td>6.37</td><td>226</td><td>226</td><td>9.6</td><td>9.6</td><td>61</td><td>61</td><td>141</td><td>141</td><td>155</td><td>155</td></tr>
<tr><td>259</td><td>9.32</td><td>9.32</td><td>6.39</td><td>6.39</td><td>2.61</td><td>2.61</td><td>210</td><td>210</td><td>7.22</td><td>7.22</td><td>117</td><td>117</td><td>11.6</td><td>11.6</td><td>74</td><td>74</td><td>154</td><td>154</td><td>233</td><td>233</td></tr>
<tr><td>260</td><td>7.65</td><td>7.65</td><td>6.08</td><td>6.08</td><td>2.65</td><td>2.65</td><td>272</td><td>272</td><td>8.37</td><td>8.37</td><td>125</td><td>125</td><td>6.2</td><td>6.2</td><td>82</td><td>84†</td><td>125</td><td>125</td><td>191</td><td>191</td></tr>
<tr><td>261</td><td>5.71</td><td>5.71</td><td>4.72</td><td>4.72</td><td>1.37</td><td>1.37</td><td>101</td><td>101</td><td>3.36</td><td>3.36</td><td>234</td><td>234</td><td>11.1</td><td>11.1</td><td>76</td><td>76</td><td>128</td><td>128</td><td>193</td><td>193</td></tr>
<tr><td>262</td><td>7.37</td><td>7.37</td><td>5.77</td><td>5.77</td><td>1.05</td><td>1.05</td><td>300</td><td>300</td><td>6.51</td><td>6.51</td><td>226</td><td>226</td><td>2.4</td><td>2.4</td><td>60</td><td>60</td><td>122</td><td>122</td><td>189</td><td>189</td></tr>
<tr><td>263</td><td>7.96</td><td>7.96</td><td>6</td><td>6.00</td><td>1.68</td><td>1.68</td><td>101</td><td>101</td><td>5.96</td><td>5.96</td><td>146</td><td>146</td><td>3</td><td>3.0</td><td>43</td><td>43</td><td>145</td><td>145</td><td>165</td><td>165</td></tr>
<tr><td>264</td><td>6.71</td><td>6.71</td><td>3.03</td><td>3.03</td><td>2.03</td><td>2.03</td><td>237</td><td>237</td><td>2.58</td><td>2.58</td><td>139</td><td>139</td><td>6.3</td><td>6.3</td><td>57</td><td>57</td><td>122</td><td>122</td><td>158</td><td>158</td></tr>
<tr><td>265</td><td>7.78</td><td>7.78</td><td>3.37</td><td>3.37</td><td>2.99</td><td>2.99</td><td>297</td><td>297</td><td>7.55</td><td>7.55</td><td>179</td><td>179</td><td>6.7</td><td>6.7</td><td>62</td><td>62</td><td>115</td><td>115</td><td>151</td><td>151</td></tr>
<tr><td>266</td><td>7.93</td><td>7.93</td><td>5.13</td><td>5.13</td><td>1.83</td><td>1.83</td><td>246</td><td>246</td><td>2.2</td><td>2.20</td><td>200</td><td>200</td><td>9.1</td><td>9.1</td><td>69</td><td>69</td><td>120</td><td>120</td><td>168</td><td>168</td></tr>
<tr><td>267</td><td>9.21</td><td>9.21</td><td>3.15</td><td>3.15</td><td>1.81</td><td>1.81</td><td>225</td><td>225</td><td>5.82</td><td>5.82</td><td>225</td><td>225</td><td>11.2</td><td>11.2</td><td>71</td><td>71</td><td>147</td><td>147</td><td>164</td><td>164</td></tr>
</table>

## Supporting observations (`python checks.py`)

1. **Stream layout.** Eleven columns lie on offsets 267 + 500k (k = 13…24 except 22). The k = 22 slot (offset 11267) does not hold LDH (r = 0.59).
2. **Neighbouring rows.** The rows just before and after the block (ID 254, 268) agree with none of the 12 maps. Outside the block, a handful of rows per column agree by chance (0–10 of 460).
3. **Table 2 summaries.** For the 19 indicators of Table 2, the "Total (n = 473)" median, Q1 and Q3 (57 numbers) all equal the sheet's values computed over all 473 rows; computed without the 13 block rows only 25 of 57 agree (e.g. WBC median 6.58 with, 6.535 without).
4. **Table 1 counts.** Every "Total" count I recomputed equals the sheet (gender, smoking, ECOG, FEV1/FVC, resection and operation type, histopathology, differentiation, LVI, pleural invasion, complications, pT, pN, tumour ≤5 cm, positive and dissected nodes). The age row differs: the paper gives 306 patients "≤65", the sheet has 306 with age <65 and 329 with age ≤65.
5. **Derived columns.** On all 473 rows, NLR, PLR, LMR, SII and SIRI follow their formulas in every row; HALP, CAR, PNI and AAPR in every row except ID 216 and 221 (outside the block). In the block each reproduces 13 of 13 from the rounded raw values, but only 0–9 of 13 from the unrounded draws.
6. **Other columns.** None of the other block columns matches any 13-draw window of the first 20,000 draws except OS and DFS time (item 7); unrelated columns reach |r| of about 0.84–0.95 by chance. `screen/` holds the `rngdetect screen` run on the block (11 of the 12 uniform columns and Age flagged; ALB was found from the 500-draw spacing).
7. **OS time and DFS time** of the block are equal in all 13 rows (262 of 473 rows overall) and correlate with u[19711:19724] at r = 0.9986 (next best window: 0.85); `round(48 + 24u)` equals the sheet in 12 of 13 rows. Two nearly equal draws (0.5088 and 0.5073) are paired with 60 and 61, so no monotone map reproduces all 13. Reported as a near miss, not as reproduced.
8. **Cholesterol.** CHO is above 20 in 119 rows (IDs 248–331 and 439–473, including the block; values 151–233 in the block); the other rows lie between 2.11 and 11.91. Supplemental Information 3 gives the unit as "mmol/L".
9. **Age.** 4 rows have the maximum age, 82, the upper end of the range in the text ("range: 22–82").

## Not explained

- **LDH** and every other column of the block did not match this stream; LDH is a laboratory value like its neighbours, yet it is not at the slot between CHO and HBDH.
- **Why only these 13 rows**, and why IDs 255–267 hold the 268th–280th draw of each 500-draw slot, is unknown. The other 460 rows do not continue the stream (item 2); nothing here shows whether they are measured.
- **ID 260, Age** (82 versus 83.93): consistent with a cap at the cohort's maximum age, but that is a guess.
- **OS and DFS time**: 12 of 13 rows fit `round(48 + 24u)` at offset 19711, unlikely by chance, but the 13th row and the exact recipe are not explained.
- **CHO scale**: the block's values are on a different scale from the documented unit; Supplemental Information 3 says mmol/L. ALI is documented as BMI × ALB / NLR, but that formula reproduces only 275 of 473 rows anywhere in the sheet (item 5); GNRI and CONUT were not tested.
- **How or why the values entered the file.** Possible explanations include placeholder or test rows left in the dataset, or a data-preparation step not described in the article.

## Open checks

- Compare the 13 rows (IDs 255–267) with the hospitals' source records.
- Recompute the paper's models (Tables 3–6, figures) with and without these rows; `checks.py` covers only the Table 1 and 2 summaries, and the training/validation membership is not in the sheet.
- Test the ALI, GNRI and CONUT formulas given in Figure 2 (an image); look for an earlier version of the work by these authors (none was searched for).

## Status

- Found with `rngdetect` version 0.1.0 (PMC Open Access supplementary-spreadsheet screen, 2026-11-11).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- The repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

This repository documents one paper. A short script reproduces values that the paper presents as data or results exactly from a standard random-number generator with a well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the authors probably used that language), so you do not need to trust any detection tool: run them and compare the output with the published values.

The match was replayed independently and reviewed against the paper's text. The scripts and this write-up were prepared with AI assistance (Claude Sonnet 5.5); `replay.py` fails unless every cell it reports as reproduced equals the published value, and any published cell that does not reproduce is listed under "Not explained".

**Reading it.** A reproduced column shows that the published numbers equal a generator's output. It does not show how they got there. There can be innocent explanations, such as a placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed anonymisation. The sections above state what the paper says about the values and what is still unexplained.

## Technical notes

- R's default generator: Mersenne Twister, `set.seed(123)` scrambles the seed (50 + 625 steps of the LCG 69069·s + 1), and `runif()` is the 32-bit word × 2⁻³². Offsets in this repository are 0-based (offset 6767 is `u[6768]` in R).
- `rnorm()` uses inversion: two uniforms per normal, `qnorm((⌊2²⁷·u₁⌋ + u₂)/2²⁷)`. The Age block starts at normal index 259, i.e. after 518 uniforms, with no extra draw first (the detector's "even" alignment).
- Derived columns are rounded half up, as spreadsheet software does (CAR: 0.0645 → 0.065).

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | peerj-14-21122-s001.xlsx [raw data], column 'WBC' | — (R's generator) | R: `set.seed(123)`, then `runif(6780, 4, 10.0)` | 6767–6779 | 13 of 13 |
| F1B2 | peerj-14-21122-s001.xlsx [raw data], column 'NEUT' | — (R's generator) | R: `set.seed(123)`, then `runif(7280, 2, 7.0)` | 7267–7279 | 13 of 13 |
| F1B3 | peerj-14-21122-s001.xlsx [raw data], column 'CRP' | — (R's generator) | R: `set.seed(123)`, then `runif(9780, 0.1, 10.0)` | 9767–9779 | 13 of 13 |
| F1B4 | peerj-14-21122-s001.xlsx [raw data], column 'LY' | — (R's generator) | R: `set.seed(123)`, then `runif(7780, 1, 3.0)` | 7767–7779 | 13 of 13 |
| F1B5 | peerj-14-21122-s001.xlsx [raw data], column 'PLT' | — (R's generator) | R: `set.seed(123)`, then `runif(9280, 100, 300.0)` | 9267–9279 | 13 of 13 |
| F1B6 | peerj-14-21122-s001.xlsx [raw data], column 'HBDH' | — (R's generator) | R: `set.seed(123)`, then `runif(11780, 100, 250.0)` | 11767–11779 | 13 of 13 |
| F1B7 | peerj-14-21122-s001.xlsx [raw data], column 'tumor diameter' | — (R's generator) | R: `set.seed(123)`, then `runif(13602, 1, 15.0)` | 13589–13601 | 13 of 13 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py` and `replay.R`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `README.md` | this write-up |
| `PeerJ-2026-PMC13064673-10.7717--peerj.21122-nsclc-blood-markers.csv` | the sheet `raw data` of Supplemental Information 1, transcribed |
| `replay.py` | NumPy-only regeneration and comparison; writes `compare.csv` |
| `replay.R` | the same in base R (drawn columns and Age) |
| `compare.csv` | published, generated (exact) and difference for every claimed cell |
| `checks.py` | the supporting observations above |
| `screen/` | CSV of the 13-row block and the saved `rngdetect screen` output |
| `requirements.txt` | `numpy` |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.R`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
Rscript replay.R
cd rngdetect_replay_kit && python replay.py && Rscript replay.R
```

**Funding stated** (Funding statement). "This study was supported by Chengdu Science and Technology Bureau (Grant No. 2024-YF05-01283-SN), Scientific Research Project of Sichuan Medical Science and Technology Innovation Research Association (No. YCH-KY-YCZD2024-016). The funders had no role in study design, data collection and analysis, decision to publish, or preparation of the manuscript."
