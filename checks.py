"""Consistency checks for the supplementary dataset of PeerJ 2026, doi 10.7717/peerj.21122.

Needs only numpy and the transcription CSV. Block = Excel rows 256-268 (ID 255-267), the 13 rows
whose WBC ... tumor diameter values replay.py regenerates. Run: python checks.py
"""

import csv
import math
import re
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True      # keep the repository clean when replay.py is imported
from replay import AGE, COLUMNS, DERIVED, DATA, rnorm_std, round_half_up, runif_stream

HERE = Path(__file__).resolve().parent
rows = list(csv.DictReader(open(DATA, encoding="utf-8")))
HEAD = list(rows[0])
C = {h: np.array([float(r[h]) if r[h] != "" else np.nan for r in rows]) for h in HEAD}
N = len(rows)
B0, B1 = 254, 267                      # block = rows[B0:B1] (0-based), sheet rows 256-268
IN_BLOCK = np.zeros(N, bool)
IN_BLOCK[B0:B1] = True
U = runif_stream(123, 20000)
DRAWN = [c[0] for c in COLUMNS]
print(f"{N} rows, {len(HEAD) - 1} columns; block = IDs {int(C['ID'][B0])}-{int(C['ID'][B1 - 1])}\n")


def corr(a, b):
    return float(np.corrcoef(a, b)[0, 1])


# 1 ------------------------------------------------------------------------------------------
print("1. Where the 12 columns sit in the runif(123) stream (0-based offset of the 13-row block)")
for name, off, a, b, dec in COLUMNS:
    print(f"   {name:15s} offset {off:6d}   (offset - 267) / 500 = {(off - 267) / 500:6.2f}")
print("   Eleven columns sit exactly 500 draws apart, from slot 13 (WBC) to slot 24 (ALP), in the order")
print("   WBC NEUT LY MOMO HGB PLT CRP ALB CHO [slot 22] HBDH ALP. Slot 22 (offset 11267) is not LDH:")
ldh = C["LDH"][B0:B1]
print(f"   corr(LDH block, u[11267:11280]) = {corr(ldh, U[11267:11280]):.3f}. Tumor diameter is off the grid.")

# 2 ------------------------------------------------------------------------------------------
print("\n2. Do the neighbouring rows continue the stream? (printed value = round(a + b*u) at the same offset shifted by the row)")
print(f"   {'column':15s} rows ID 254 and 268         other rows outside the block (of {N - 13})")
for name, off, a, b, dec in COLUMNS:
    pred = np.array([round_half_up(a + b * U[off + (i - B0)], dec) if 0 <= off + (i - B0) < len(U) else np.nan
                     for i in range(N)])
    hit = np.abs(pred - C[name]) < 1e-9
    near = int(hit[B0 - 1]) + int(hit[B1])
    print(f"   {name:15s} {near} of 2                        {int(hit[~IN_BLOCK].sum())}")
print("   (a few chance agreements are expected for the coarse integer columns; none of the neighbouring rows continue the run.)")

# 3 ------------------------------------------------------------------------------------------
print("\n3. Table 2 'Total (n = 473)' median (Q1, Q3) against the sheet, all 473 rows vs the 460 rows without the block")
T2 = """WBC 6.58 (5.33, 8.19)
NEUT 4.32 (3.27, 5.83)
LY 1.59 (1.25, 2.05)
PLT 191.0 (154, 242)
ALB 42.2 (39.0, 45.0)
CRP 5.02 (2.52, 8.00)
LDH 182.0 (157, 198)
HBDH 145.0 (127, 170)
ALP 103.0 (83, 119)
NLR 2.65 (1.90, 3.72)
PLR 118.0 (88, 163)
LMR 3.93 (2.85, 5.36)
SII 514.0 (328, 806)
HALP 47.3 (32.5, 65.5)
ALI 386.0 (242, 543)
SIRI 1.06 (0.67, 1.72)
PNI 51.00 (47, 54)
GNRI 107 (101, 114.00)
AAPR 0.40 (0.35, 0.52)"""


def agree(printed, x):
    """x equals the printed number at the printed precision (|x - printed| <= half a unit of its last digit)."""
    dec = len(printed.split(".")[1]) if "." in printed else 0
    return abs(x - float(printed)) <= 0.5 * 10 ** -dec + 1e-9


tot_all = tot_out = tot_n = 0
for line in T2.splitlines():
    name, rest = line.split(" ", 1)
    toks = re.findall(r"[\d.]+", rest)
    res = []
    for sel in (np.ones(N, bool), ~IN_BLOCK):
        x = C[name][sel]
        got = [np.median(x), *np.percentile(x, [25, 75])]
        res.append(sum(agree(t, g) for t, g in zip(toks, got)))
    tot_all += res[0]
    tot_out += res[1]
    tot_n += 3
    print(f"   {name:5s} {rest:22s} numbers agreeing: {res[0]} of 3 (all rows), {res[1]} of 3 (without block)")
print(f"   total: {tot_all} of {tot_n} agree with all 473 rows; {tot_out} of {tot_n} without the 13 block rows")

# 4 ------------------------------------------------------------------------------------------
print("\n4. Table 1 'Total' counts against the sheet")
T1 = [("Gender", {0: 172, 1: 301}), ("Smoking history", {0: 212, 1: 261}), ("ECOG", {0: 172, 1: 301}),
      ("FEV1FVC", {0: 147, 1: 326}), ("Resection type", {1: 343, 2: 99, 3: 31}), ("Operation type", {1: 346, 2: 127}),
      ("histopathology", {0: 206, 1: 252, 2: 15}), ("differentiation", {1: 315, 2: 113, 3: 45}),
      ("LVI", {0: 222, 1: 251}), ("PI", {0: 195, 1: 278}), ("Postoperative complications", {0: 314, 1: 159}),
      ("pT", {1: 113, 2: 180, 3: 71, 4: 109}), ("pN", {0: 181, 1: 124, 2: 168})]
bad = 0
for name, want in T1:
    got = {int(k): int((C[name] == k).sum()) for k in want}
    bad += got != want
    print(f"   {name:28s} paper {want}  sheet {got}  {'ok' if got == want else 'DIFFERENT'}")
for label, got, want in [("Age <=65", int((C['Age'] <= 65).sum()), 306), ("Age <65", int((C['Age'] < 65).sum()), 306),
                         ("tumor diameter <=5 cm", int((C['tumor diameter'] <= 5).sum()), 254),
                         ("positive LNs <4", int((C['Number of positive LNs'] < 4).sum()), 333),
                         ("LNs dissected <16", int((C['Number of LNs dissected'] < 16).sum()), 192)]:
    print(f"   {label:28s} paper {want}  sheet {got}  {'ok' if got == want else 'DIFFERENT'}")
print(f"   Age: Table 1 reports 306 patients aged <=65; the sheet has {int((C['Age'] <= 65).sum())} (median {np.median(C['Age']):g}, "
      f"range {C['Age'].min():g}-{C['Age'].max():g}, matching the text).")

# 5 ------------------------------------------------------------------------------------------
print("\n5. Derived columns, recomputed from the printed raw columns (rounded half up)")
print(f"   {'column':6s} all 473   outside block (of 460)   block, printed inputs   block, unrounded generated inputs")
us = {name: a + b * U[off:off + 13] for name, off, a, b, dec in COLUMNS}
for name, (f, dec) in DERIVED.items():
    v = np.array([round_half_up(x, dec) for x in f(C)])
    ok = np.abs(v - C[name]) < 1e-9
    unr = np.array([round_half_up(x, dec) for x in f(us)])
    n_unr = int((np.abs(unr - C[name][B0:B1]) < 1e-9).sum())
    print(f"   {name:6s} {int(ok.sum()):4d}      {int(ok[~IN_BLOCK].sum()):4d}                  {int(ok[B0:B1].sum()):2d} of 13              {n_unr:2d} of 13")
fails = sorted({int(C['ID'][i]) for n_, (f_, d_) in DERIVED.items() for i in np.where(~(np.abs(np.array([round_half_up(x, d_) for x in f_(C)]) - C[n_]) < 1e-9))[0]})
print(f"   Rows where one of the nine columns above differs from its formula: ID {fails} (all outside the block; CAR is blank there).")
for label, v in (("ALI = BMI x ALB / (NEUT / LY)", C["BMI"] * C["ALB"] * C["LY"] / C["NEUT"]), ("ALI = BMI x ALB / printed NLR", C["BMI"] * C["ALB"] / C["NLR"])):
    ok = np.abs(np.array([round_half_up(x, 0) for x in v]) - C["ALI"]) < 1e-9
    print(f"   {label}: {int(ok.sum())} of {N} rows, {int(ok[B0:B1].sum())} of 13 in the block (the formula documented in Supplemental Information 3 reproduces few rows anywhere in the sheet)")
print("   GNRI and CONUT were not recomputed (GNRI needs body weight, which the sheet does not hold).")

# 6 ------------------------------------------------------------------------------------------
print("\n6. Other columns of the block against every 13-draw window of the first 20,000 draws (largest |r|)")
print("   (13 uniform-looking values against 20,000 windows: unrelated columns reach about 0.9; the 12 columns above reach 1.000)")
W = np.lib.stride_tricks.sliding_window_view(U, 13)
Wc = (W - W.mean(1, keepdims=True)) / W.std(1, keepdims=True)
for h in HEAD:
    if h in ("sheet_row", "ID", "Age") or h in DRAWN or h in DERIVED:
        continue
    x = C[h][B0:B1]
    if x.std() == 0:
        print(f"   {h:28s} constant in the block")
        continue
    r = Wc @ ((x - x.mean()) / x.std()) / 13
    i = int(np.argmax(np.abs(r)))
    print(f"   {h:28s} best window offset {i:6d}  r = {r[i]:+.4f}")
print("   pT (offset 13589) is the tumor-diameter window: T stage is defined by tumor size, so it correlates with that column. DFS/OS: see 7.")

# 7 ------------------------------------------------------------------------------------------
print("\n7. OS time and DFS time in the block: a near miss, not claimed as reproduced")
os_, dfs = C["OS time"][B0:B1], C["DFS time"][B0:B1]
w = U[19711:19724]
v = 48 + 24 * w
hit = np.array([round_half_up(x, 0) for x in v]) == os_
print(f"   DFS time equals OS time in {int((os_ == dfs).sum())} of 13 block rows ({int((C['OS time'] == C['DFS time']).sum())} of {N} rows overall)")
print(f"   corr(OS time, u[19711:19724]) = {corr(os_, w):.4f}; round(48 + 24u) equals OS time in {int(hit.sum())} of 13 rows")
j = int(np.argmin(hit))
print(f"   the exception is ID {int(C['ID'][B0 + j])}: OS time {os_[j]:g}, 48 + 24u = {v[j]:.3f}; the row before it has u = {w[j - 1]:.4f} -> OS time {os_[j - 1]:g}, "
      f"this row u = {w[j]:.4f} -> {os_[j]:g}")
print("   the two nearly equal u values map to 60 and 61, so no monotone function of u reproduces all 13 values.")
r_all = Wc @ ((os_ - os_.mean()) / os_.std()) / 13
print(f"   best window of the first 20,000 draws: offset {int(np.argmax(r_all))}, r = {r_all.max():.4f}; second best r = {np.sort(r_all)[-2]:.4f}")

# 8 ------------------------------------------------------------------------------------------
print("\n8. Cholesterol (CHO) is stored in two scales")
cho = C["CHO"]
hi = cho > 20
runs, start = [], None
for i, flag in enumerate(hi):
    if flag and start is None:
        start = i
    if not flag and start is not None:
        runs.append((start + 1, i))
        start = None
if start is not None:
    runs.append((start + 1, N))
print(f"   CHO > 20 in {int(hi.sum())} of {N} rows, in runs of IDs {runs}; other rows have CHO between {cho[~hi].min():g} and {cho[~hi].max():g}.")
print("   The block (IDs 255-267) lies inside the first run. Supplemental Information 3 (the data dictionary, sources/peerj-14-21122-s003.xlsx) describes CHO as")
print("   'The specifically measured total cholesterol value (mmol/L)'; the block's values (151-233) are outside the 2.11-11.91 range of the other rows.")
