"""Score the smooth shell with its printable nozzle and the retuned crossover.

Run:  python design_smooth.py   (same needs as ../Design-V2/design_v2.py, which it runs first)
Lengths and bores must match build_nozzle.py.
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "Design-V2"))
from design_v2 import *

OUT = Path(__file__).resolve().parent
L_DD, L_BA, L_MEMS, SEG, POCKET = 8.29, 10.34, 7.38, 2.55, 1.65
R_DD, R_BA, C_BA, C_MEMS, R_SH, R_BA_PAR = 430, 47, 4.7e-6, 220e-9, 180, 6.8
D_DD, D_BA = 4.7e8, 6.8e7            # Knowles BF-3163 (4700) and BF-1988 (680); chosen in distortion.py
BA_MH = 7                            # taken from a similar Knowles BA; Bellsing publishes no impedance curve
tube = lambda l, d: a.circular_tube(F, l, d / 2)
b = mm.G["branches"]["DD"]; old = dict(b); b.update(length_mm=L_DD, bore_mm=1.14); DD_PATH = a.branch_matrix(F, "DD"); b.update(old)
PATH = (DD_PATH @ tube(SEG, 1.14), tube(L_BA, 1.14) @ tube(SEG, 1.14), tube(.64, 1.2) @ tube(L_MEMS, 1.2) @ tube(2 * SEG, 1.45))
FRONT = tube(POCKET, .9) @ tube(SEG - POCKET, 1.0)

def acoustic(kind, idx=ALL):
    idx = np.asarray(idx)
    Z = (mm.ZS if kind == "matched" else mm.ZA)[idx].copy(); P = (mm.PS if kind == "matched" else mm.PA)[idx]
    Z[:, 2] += 1 / (1j * mm.W * 30e-9 / (a.RHO * a.C0 ** 2)); den, out = 1 / mm.LOAD[idx], np.zeros_like(P)
    for j, m in enumerate(PATH):
        if j < 2:
            R = np.zeros((len(idx), len(F), 2, 2), complex); R[..., 0, 0] = R[..., 1, 1] = 1
            R[..., 0, 1] = (D_DD, D_BA)[j] * mm.DTOL[idx, j, None]; m = m @ R @ FRONT
        A, B, C, D = m[..., 0, 0], m[..., 0, 1], m[..., 1, 0], m[..., 1, 1]
        q = B + Z[:, j] * D; den = den + (A + Z[:, j] * C) / q; out[:, j] = P[:, j] / q
    return out / den[:, None, :]

def drive(z, src=.5):
    """Voltage at each driver per volt of source, and the input impedance."""
    dd, ba, me = z[..., 0, :], 1 / (1 / z[..., 1, :] + 1 / R_BA_PAR), 1 / (1 / z[..., 2, :] + 1 / R_SH)
    Zd, Zb, Zm = R_DD + dd, R_BA + 1 / (1j * mm.W * C_BA) + ba, 1 / (1j * mm.W * C_MEMS) + me
    zi = 1 / (1 / Zd + 1 / Zb + 1 / Zm); v = zi / (src + zi)
    return np.stack([v * dd / Zd, v * ba / Zb, v * me / Zm], axis=-2), zi

rows = []
for label, coupler, pb, pm, mH in (("smooth shell", "711", -1, 1, BA_MH), ("smooth shell", "hi-res", -1, 1, BA_MH), ("BA not reversed", "711", 1, 1, BA_MH),
        ("MEMS reversed", "711", -1, -1, BA_MH), ("BA inductance 4 mH", "711", -1, 1, 4), ("BA inductance 10 mH", "711", -1, 1, 10)):
    use_datasheets(coupler, pb, pm); mm.ZE[...] = ZE0; mm.ZE[:, 1] += 1j * mm.W * mH * 1e-3
    for kind in ("matched", "physical"):
        e, zi = drive(mm.ZE[ALL]); h = (acoustic(kind) * e).sum(-2); s = [metrics(F, db(v)) for v in h]; y = db(h[0]); pk = (F > 10500) & (F < 14500)
        q = lambda k, v: np.quantile([z[k] for z in s[1:]], v)
        rows.append(dict(case=label, coupler=coupler, source=kind, **s[0], p05_15_20k=q("mean_15_20k", .05), p95_15_20k=q("mean_15_20k", .95), p95_rms=q("rms_100_10k", .95),
                         peak_11_14k_re_1k=(y[pk] - y[mm.I1]).max(), spl_1k_per_V=y[mm.I1] + 93.98, z_min=abs(zi).min()))
assert max(r["rms_100_10k"] for r in rows[:4]) < 3, "design no longer meets its own target"
with open(OUT / "design_smooth_metrics.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, list(rows[0])); w.writeheader()
    for r in rows: w.writerow({k: v if isinstance(v, str) else round(float(v), 2) for k, v in r.items()})
print("\nSMOOTH"); [print(*(v if isinstance(v, str) else f"{k}={float(v):.1f}" for k, v in r.items())) for r in rows]
