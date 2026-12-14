"""Score the fully passive V2 draft: tip-loaded dampers and final stock part values.

Run:  python design_v2.py   (needs numpy, scipy, matplotlib, internet; reruns ../Benchmark-V1/benchmark_v1.py first)
Writes design_v2_metrics.csv next to this file.
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "Benchmark-V1"))
from benchmark_v1 import *   # runs the benchmark, then provides its solver and driver curves

OUT = Path(__file__).resolve().parent
PARTS = [270, 56, 10, 220, 270]      # R_DD, R_BA, C_BA uF, C_MEMS nF, R_shunt
DAMPER = 4.7e8                       # Knowles BF-3163, 4700 acoustic ohm, in both DD and BA
CUP_LENGTH, CUP_BORE = 1.41, .8      # mm; bore is an assumption, 0.6-0.95 changes results by under 0.6 dB

def response(kind, idx=ALL):
    idx = np.asarray(idx)
    Z = (mm.ZS if kind == "matched" else mm.ZA)[idx].copy(); P = (mm.PS if kind == "matched" else mm.PA)[idx]
    Z[:, 2] += 1 / (1j * mm.W * 30e-9 / (a.RHO * a.C0 ** 2))          # 30 mm3 MEMS rear chamber
    den, out, cup = 1 / mm.LOAD[idx], np.zeros_like(P), a.circular_tube(F, CUP_LENGTH, CUP_BORE / 2)
    for j, n in enumerate(mm.N):
        if n == "PZT": m = mm.mems_matrix((1.2, 1.3, 1.6, 5.933))
        else:
            R = np.zeros((len(idx), len(F), 2, 2), complex); R[..., 0, 0] = R[..., 1, 1] = 1
            R[..., 0, 1] = DAMPER * mm.DTOL[idx, j, None]
            m = M[n] @ mm.taper(mm.NOZ - CUP_LENGTH, *((1.8, 1.6) if n == "DD" else (.9, .9))) @ cup @ R
        A, B, C, D = m[..., 0, 0], m[..., 0, 1], m[..., 1, 0], m[..., 1, 1]
        q = B + Z[:, j] * D; den = den + (A + Z[:, j] * C) / q; out[:, j] = P[:, j] / q
    return out / den[:, None, :]

rows2, ZE0 = [], mm.ZE.copy()
for label, coupler, ba_pol, mems_pol, mH in (
        ("V2 draft", "711", 1, -1, 0), ("V2 draft", "hi-res", 1, -1, 0),
        ("MEMS polarity wrong", "711", 1, 1, 0), ("BA polarity wrong", "711", -1, -1, 0),
        ("BA inductance 0.5 mH", "711", 1, -1, .5), ("BA inductance 1 mH", "711", 1, -1, 1), ("BA inductance 2 mH", "711", 1, -1, 2)):
    use_datasheets(coupler, ba_pol, mems_pol)
    mm.ZE[...] = ZE0; mm.ZE[:, 1] += 1j * mm.W * mH * 1e-3
    for kind in ("matched", "physical"):
        m, h, p = mm.evaluate(response(kind), PARTS, ALL)
        s = [metrics(F, db(v)) for v in h]
        q = lambda k, v: np.quantile([z[k] for z in s[1:]], v)
        rows2.append(dict(case=label, coupler=coupler, source=kind, **s[0], p05_15_20k=q("mean_15_20k", .05), p95_15_20k=q("mean_15_20k", .95),
                          p95_rms=q("rms_100_10k", .95), spl_1k_per_V=db(h[0, mm.I1]) + 93.98, dd_mW_max=m["power"].max(), z_min=m["min_z"].min()))
assert mm.ZE.shape == ZE0.shape and rows2[0]["rms_100_10k"] < 3, "V2 draft no longer meets its own target"
with open(OUT / "design_v2_metrics.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, list(rows2[0])); w.writeheader()
    for r in rows2: w.writerow({k: v if isinstance(v, str) else round(float(v), 2) for k, v in r.items()})
print("\nV2"); [print({k: v if isinstance(v, str) else round(float(v), 1) for k, v in r.items()}) for r in rows2]
