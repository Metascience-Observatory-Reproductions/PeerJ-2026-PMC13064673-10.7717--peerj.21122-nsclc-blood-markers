"""Regenerate 168 published values (12 runif columns x 13 rows, plus 12 Age values) and 117 derived values of the supplementary dataset of PeerJ 2026,
https://doi.org/10.7717/peerj.21122, from R's set.seed(123); runif().

Paper: "Development and validation of an inflammatory-immune-nutritional integrated scoring system:
a novel strategy for predicting postoperative survival in non-small cell lung cancer"
(Huang, Xu, Xu), PeerJ 14, 2026.

Supplemental Information 1 (peerj-14-21122-s001.xlsx, sheet "raw data") is transcribed in
PeerJ-2026-PMC13064673-10.7717--peerj.21122-nsclc-blood-markers.csv (column `sheet_row` is the Excel row).
Rows 256-268 of the sheet (ID 255-267) hold, for 12 columns, the output of R's runif() stream:

    set.seed(123)
    u <- runif(13602)
    WBC <- 4 + 6 * u[6768:6780]          # 1-based R indices; 0-based offset 6767
    ...                                    # one line per column, see COLUMNS below

the Age column of the same rows holds, in 12 of 13 rows, round(61 + 10 * z) for z = rnorm()[260:272] after
set.seed(123) (the 13th, ID 260, prints 82 where 61 + 10 z = 83.93; it is reported but not claimed),
and nine derived columns (NLR, PLR, LMR, SII, HALP, SIRI, CAR, PNI, AAPR) of the same rows equal the
usual formulas applied to those *rounded* values.

R's generator is implemented here from its documented algorithm (set.seed scrambling, Mersenne
Twister, 32-bit word * 2^-32), so only NumPy is needed. `Rscript replay.R` gives the same numbers
from R itself.

Run:  python replay.py      (writes compare.csv; exits non-zero on any mismatch)
"""

import csv
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "PeerJ-2026-PMC13064673-10.7717--peerj.21122-nsclc-blood-markers.csv"

FIRST_SHEET_ROW, N_ROWS = 256, 13        # Excel rows 256-268 = ID 255-267

# column, 0-based stream offset, a, b (value = a + b * u), printed decimals
COLUMNS = [
    ("WBC", 6767, 4.0, 6.0, 2),
    ("NEUT", 7267, 2.0, 5.0, 2),
    ("LY", 7767, 1.0, 2.0, 2),
    ("MOMO", 8267, 0.2, 0.6, 2),
    ("HGB", 8767, 110.0, 50.0, 0),
    ("PLT", 9267, 100.0, 200.0, 0),
    ("CRP", 9767, 0.1, 9.9, 2),
    ("ALB", 10267, 35.0, 15.0, 0),
    ("CHO", 10767, 150.0, 100.0, 0),
    ("HBDH", 11767, 100.0, 150.0, 0),
    ("ALP", 12267, 40.0, 80.0, 0),
    ("tumor diameter", 13589, 1.0, 14.0, 1),
]
STREAM_LENGTH = 13602
AGE = ("Age", 259, 61.0, 10.0)      # rnorm(): 0-based index of the first normal, mean, sd

# derived column: (formula on the rounded generated values, printed decimals)
DERIVED = {
    "NLR": (lambda g: g["NEUT"] / g["LY"], 2),
    "PLR": (lambda g: g["PLT"] / g["LY"], 0),
    "LMR": (lambda g: g["LY"] / g["MOMO"], 2),
    "SII": (lambda g: g["PLT"] * g["NEUT"] / g["LY"], 0),
    "HALP": (lambda g: g["HGB"] * g["ALB"] * g["LY"] / g["PLT"], 2),
    "SIRI": (lambda g: g["NEUT"] * g["MOMO"] / g["LY"], 2),
    "CAR": (lambda g: g["CRP"] / g["ALB"], 3),
    "PNI": (lambda g: g["ALB"] + 5 * g["LY"], 0),
    "AAPR": (lambda g: g["ALB"] / g["ALP"], 9),
}


# ---------------------------------------------------------------- R's RNG, in NumPy -------
def r_set_seed(seed):
    """R's set.seed(seed) for the default Mersenne-Twister: scramble, then load the state."""
    s = seed & 0xFFFFFFFF
    for _ in range(50):
        s = (69069 * s + 1) & 0xFFFFFFFF
    words = []
    for _ in range(625):
        s = (69069 * s + 1) & 0xFFFFFFFF
        words.append(s)
    key = np.array(words[1:], dtype=np.uint32)   # words[0] is R's dummy[0] (mti), reset to 624
    rs = np.random.RandomState()
    rs.set_state(("MT19937", key, 624, 0, 0.0))
    return rs


def unif_rand(rs, n):
    """n uniforms in (0, 1) as R's unif_rand(): 32-bit word * 2^-32, nudged off 0 and 1."""
    w = rs.randint(0, 2**32, size=n, dtype=np.uint32).astype(np.float64)
    u = w * 2.3283064365386963e-10
    i32 = 2.328306437080797e-10
    return np.where(u <= 0.0, 0.5 * i32, np.where(1.0 - u <= 0.0, 1.0 - 0.5 * i32, u))


def runif_stream(seed=123, n=STREAM_LENGTH):
    """The first n values of runif(n) after set.seed(seed)."""
    return unif_rand(r_set_seed(seed), n)


def _poly(coefs, x):
    r = 0.0
    for c in reversed(coefs):
        r = r * x + c
    return r


def qnorm(p):
    """Wichura's AS241 (PPND16), as in R's qnorm()."""
    q = p - 0.5
    if abs(q) <= 0.425:
        r = 0.180625 - q * q
        return q * _poly([3.3871328727963666080, 1.3314166789178437745e+2, 1.9715909503065514427e+3,
                          1.3731693765509461125e+4, 4.5921953931549871457e+4, 6.7265770927008700853e+4,
                          3.3430575583588128105e+4, 2.5090809287301226727e+3], r) / \
            _poly([1.0, 4.2313330701600911252e+1, 6.8718700749205790830e+2, 5.3941960214247511077e+3,
                   2.1213794301586595867e+4, 3.9307895800092710610e+4, 2.8729085735721942674e+4,
                   5.2264952788528545610e+3], r)
    r = p if q < 0 else 1.0 - p
    r = np.sqrt(-np.log(r))
    if r <= 5.0:
        r -= 1.6
        val = _poly([1.42343711074968357734, 4.63033784615654529590, 5.76949722146069140550,
                     3.64784832476320460504, 1.27045825245236838258, 2.41780725177450611770e-1,
                     2.27238449892691845833e-2, 7.74545014278341407640e-4], r) / \
            _poly([1.0, 2.05319162663775882187, 1.67638483018380384940, 6.89767334985100004550e-1,
                   1.48103976427480074590e-1, 1.51986665636164571966e-2, 5.47593808499534494600e-4,
                   1.05075007164441684324e-9], r)
    else:
        r -= 5.0
        val = _poly([6.65790464350110377720, 5.46378491116411436990, 1.78482653991729133580,
                     2.96560571828504891230e-1, 2.65321895265761230930e-2, 1.24266094738807843860e-3,
                     2.71155556874348757815e-5, 2.01033439929228813265e-7], r) / \
            _poly([1.0, 5.99832206555887937690e-1, 1.36929880922735805310e-1, 1.48753612908506148525e-2,
                   7.86869131145613259100e-4, 1.84631831751005468180e-5, 1.42151175831644588870e-7,
                   2.04426310338993978564e-15], r)
    return -val if q < 0 else val


def rnorm_std(seed, n):
    """First n values of rnorm(n) after set.seed(seed): R's default 'Inversion', two uniforms per normal."""
    rs = r_set_seed(seed)
    big = 134217728.0
    out = np.empty(n)
    for k in range(n):
        u1, u2 = unif_rand(rs, 2)
        out[k] = qnorm((float(int(big * u1)) + u2) / big)
    return out


def round_half_up(x, decimals):
    """Excel-style rounding of a float to `decimals` places (the sheet's derived columns use it)."""
    return math.floor(x * 10 ** decimals + 0.5 + 1e-7) / 10 ** decimals


def main():
    stream = runif_stream()
    rows = list(csv.DictReader(open(DATA, encoding="utf-8")))
    sel = [r for r in rows if FIRST_SHEET_ROW <= int(r["sheet_row"]) < FIRST_SHEET_ROW + N_ROWS]
    assert len(sel) == N_ROWS

    out = [{"sheet_row": r["sheet_row"], "ID": r["ID"]} for r in sel]
    ok_raw = n_raw = ok_der = n_der = 0
    printed = [dict() for _ in sel]                  # generated values, rounded as printed
    for name, off, a, b, dec in COLUMNS:
        for i, r in enumerate(sel):
            pub = float(r[name])
            gen = float(a + b * stream[off + i])
            printed[i][name] = round_half_up(gen, dec)
            hit = abs(printed[i][name] - pub) < 1e-9
            ok_raw += hit
            n_raw += 1
            d = pub - gen
            out[i].update({f"{name}_published": r[name], f"{name}_generated": repr(gen),
                           f"{name}_diff": "0" if d == 0 else f"{d:.2e}"})
        n_ok = sum(abs(printed[i][name] - float(r[name])) < 1e-9 for i, r in enumerate(sel))
        print(f"{name}: {n_ok} of {N_ROWS} reproduced (stream offset {off}, {a:g} + {b:g} * u, {dec} decimals)")

    # Age: rnorm, a separate run of the same seed
    z = rnorm_std(123, AGE[1] + N_ROWS)[AGE[1]:]
    n_age = held = 0
    for i, r in enumerate(sel):
        pub = float(r["Age"])
        gen = float(AGE[2] + AGE[3] * z[i])
        hit = abs(round_half_up(gen, 0) - pub) < 1e-9
        if hit:
            n_age += 1
        else:
            held += 1
            print(f"   Age, ID {r['ID']}: published {r['Age']}, 61 + 10 z = {gen:.2f} (not claimed; 82 is the largest age in the sheet)")
        d = pub - gen
        out[i].update({"Age_published": r["Age"], "Age_generated": repr(gen), "Age_diff": "0" if d == 0 else f"{d:.2e}",
                       "Age_claimed": "1" if hit else "0"})
    print(f"Age: {n_age} of {N_ROWS} reproduced (rnorm stream index {AGE[1]}, 61 + 10 * z, rounded); {held} not claimed")
    ok_raw += n_age
    n_raw += n_age

    for name, (f, dec) in DERIVED.items():
        n_ok = 0
        for i, r in enumerate(sel):
            pub = float(r[name])
            gen = float(f(printed[i]))
            hit = abs(round_half_up(gen, dec) - pub) < 1e-9
            n_ok += hit
            d = pub - gen
            out[i].update({f"{name}_published": r[name], f"{name}_generated": repr(gen),
                           f"{name}_diff": "0" if d == 0 else f"{d:.2e}"})
        ok_der += n_ok
        n_der += N_ROWS
        print(f"{name} (derived from the rounded generated values): {n_ok} of {N_ROWS} reproduced")

    with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, list(out[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(out)

    ok, n = ok_raw + ok_der, n_raw + n_der
    print(f"\n{ok} of {n} claimed values reproduced ({ok_raw} of {n_raw} drawn, {ok_der} of {n_der} derived).")
    return 0 if ok == n else 1


if __name__ == "__main__":
    sys.exit(main())
