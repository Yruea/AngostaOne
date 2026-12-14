"""Score the V3 draft: faceted-shell tube lengths, two-piece nozzle bores, BA inductance and retuned parts.

Run:  python design_v3.py   (same needs as ../Design-V2/design_v2.py, which it runs first)
Tube lengths and bores must match PATHS, BORE and TUBE in build_v3.py.
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "Design-V2"))
from design_v2 import *

OUT = Path(__file__).resolve().parent
L_DD, L_MEMS, L_BA, SEG, POCKET = 6.36, 4.93, 6.55, 4.4, 1.6
R_DD, R_BA, C_BA, C_MEMS, R_SH, R_BA_SH = 330, 33, 4.7e-6, 220e-9, 270, 10
D_DD, D_BA = 4.7e8, 2.2e8            # Knowles BF-3163 (4700) and BF-1995 (2200)
BA_MH = 7                            # taken from a similar Knowles BA; Bellsing publishes no impedance curve
tube = lambda l, d: a.circular_tube(F, l, d / 2)
b = mm.G["branches"]["DD"]; old = dict(b); b.update(length_mm=L_DD, bore_mm=1.5); DD_PATH = a.branch_matrix(F, "DD"); b.update(old)

def response3(kind, idx=ALL):
    idx = np.asarray(idx)
    Z = (mm.ZS if kind == "matched" else mm.ZA)[idx].copy(); P = (mm.PS if kind == "matched" else mm.PA)[idx]
    Z[:, 2] += 1 / (1j * mm.W * 30e-9 / (a.RHO * a.C0 ** 2))
    den, out = 1 / mm.LOAD[idx], np.zeros_like(P); front = tube(POCKET, .9) @ tube(SEG - POCKET, 1.0)
    for j in range(3):
        if j == 2: m = tube(.64, 1.4) @ tube(L_MEMS, 1.4) @ tube(2 * SEG, 1.5)
        else:
            R = np.zeros((len(idx), len(F), 2, 2), complex); R[..., 0, 0] = R[..., 1, 1] = 1
            R[..., 0, 1] = (D_DD, D_BA)[j] * mm.DTOL[idx, j, None]
            m = (DD_PATH if j == 0 else tube(L_BA, 1.0)) @ tube(SEG, 1.5) @ R @ front
        A, B, C, D = m[..., 0, 0], m[..., 0, 1], m[..., 1, 0], m[..., 1, 1]
        q = B + Z[:, j] * D; den = den + (A + Z[:, j] * C) / q; out[:, j] = P[:, j] / q
    return out / den[:, None, :]

def drive(z, src=.5):
    """Voltage at each driver per volt of source, and the input impedance."""
    dd, ba, me = z[..., 0, :], 1 / (1 / z[..., 1, :] + 1 / R_BA_SH), 1 / (1 / z[..., 2, :] + 1 / R_SH)
    Zd, Zb, Zm = R_DD + dd, R_BA + 1 / (1j * mm.W * C_BA) + ba, 1 / (1j * mm.W * C_MEMS) + me
    zi = 1 / (1 / Zd + 1 / Zb + 1 / Zm); v = zi / (src + zi)
    return np.stack([v * dd / Zd, v * ba / Zb, v * me / Zm], axis=-2), zi

rows3 = []
for label, coupler, pb, pm, mH in (("V3 draft", "711", -1, 1, BA_MH), ("V3 draft", "hi-res", -1, 1, BA_MH), ("BA not reversed", "711", 1, 1, BA_MH),
        ("MEMS reversed", "711", -1, -1, BA_MH), ("BA inductance 0 mH", "711", -1, 1, 0), ("BA inductance 4 mH", "711", -1, 1, 4), ("BA inductance 10 mH", "711", -1, 1, 10)):
    use_datasheets(coupler, pb, pm)
    mm.ZE[...] = ZE0; mm.ZE[:, 1] += 1j * mm.W * mH * 1e-3
    for kind in ("matched", "physical"):
        e, zi = drive(mm.ZE[ALL]); h = (response3(kind) * e).sum(-2); s = [metrics(F, db(v)) for v in h]
        q = lambda k, v: np.quantile([z[k] for z in s[1:]], v)
        rows3.append(dict(case=label, coupler=coupler, source=kind, **s[0], p05_15_20k=q("mean_15_20k", .05), p95_15_20k=q("mean_15_20k", .95),
                          p95_rms=q("rms_100_10k", .95), spl_1k_per_V=db(h[0, mm.I1]) + 93.98, z_min=abs(zi).min()))
assert max(r["rms_100_10k"] for r in rows3[:4]) < 3, "V3 draft no longer meets its own target"
with open(OUT / "design_v3_metrics.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, list(rows3[0])); w.writeheader()
    for r in rows3: w.writerow({k: v if isinstance(v, str) else round(float(v), 2) for k, v in r.items()})
print("\nV3"); [print({k: v if isinstance(v, str) else round(float(v), 1) for k, v in r.items()}) for r in rows3]
