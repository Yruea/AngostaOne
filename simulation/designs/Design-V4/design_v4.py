"""Score the V4 internals: printed sound channels, vented air behind the dynamic driver, final part values.

Run:  python design_v4.py   (runs ../Design-V3-smooth first; same needs)
Channel lengths, bores, necks and air volumes must match what build_internals.py prints.
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "Design-V3-smooth"))
import design_smooth as ds
import distortion as dist
from design_smooth import *

OUT = Path(__file__).resolve().parent
VALUES = dict(R_DD=510, R_BA=56, C_BA=4.7e-6, C_MEMS=220e-9, R_SH=110, R_BA_PAR=6.8); V3_VALUES = {k: getattr(ds, k) for k in VALUES}
LENGTH, NECK = dict(DD=5.35, BA=2.39, MEMS=6.33), dict(DD=.70, BA=.90, MEMS=1.06)
REAR_DD, REAR_MEMS, VENT = 972, 28.1, (.8, .5, 6.8e7)     # mm3, mm3, and the faceplate vent: hole mm, depth mm, Knowles BF-1988 damper (680 acoustic ohm)
neck = lambda big, d: tube(.5, (big + d) / 2) @ tube(1.3, d)                      # 0.5 mm taper, then to the nozzle insert
V3_PATH = ds.PATH; b = mm.G["branches"]["DD"]; old = dict(b); b.update(length_mm=LENGTH["DD"], bore_mm=1.14); dd_path = a.branch_matrix(F, "DD"); b.update(old)
ds.PATH = V4_PATH = (dd_path @ neck(1.14, NECK["DD"]) @ tube(SEG, 1.14), tube(LENGTH["BA"], 1.14) @ neck(1.14, NECK["BA"]) @ tube(SEG, 1.14), tube(LENGTH["MEMS"], 1.2) @ neck(1.2, NECK["MEMS"]) @ tube(2 * SEG, 1.45))
compliance = lambda mm3: 1 / (1j * mm.W * mm3 * 1e-9 / (a.RHO * a.C0 ** 2)); ZS0, ZA0, datasheets = mm.ZS.copy(), mm.ZA.copy(), use_datasheets

def sources(coupler, ba, mems, rear="vented"):
    """Datasheet sources first, with their own open backs; then the air this housing traps behind them."""
    mm.ZS[:], mm.ZA[:] = ZS0, ZA0; datasheets(coupler, ba, mems); z = compliance(REAR_DD)
    if rear == "vented":
        d, l, r = VENT; s = np.pi * (d * 5e-4) ** 2; z = 1 / (1 / z + 1 / (1j * mm.W * a.RHO * (l + .85 * d) * 1e-3 / s + 8 * a.ETA * l * 1e-3 / (np.pi * (d * 5e-4) ** 4) + r))
    for Z in (mm.ZS, mm.ZA): Z[:, 0] += z if rear != "open" else 0; Z[:, 2] += compliance(REAR_MEMS) - compliance(30)     # acoustic() adds 30 mm3

rows = []
for label, coupler, pb, pm, mH, rear, vals in (("V4", "711", -1, 1, 7, "vented", VALUES), ("V4", "hi-res", -1, 1, 7, "vented", VALUES), ("V3 part values", "711", -1, 1, 7, "vented", V3_VALUES), ("V3 part values", "hi-res", -1, 1, 7, "vented", V3_VALUES),
        ("V4 with the vent blocked", "711", -1, 1, 7, "sealed", VALUES), ("V4 with the vent blocked", "hi-res", -1, 1, 7, "sealed", VALUES), ("BA not reversed", "711", 1, 1, 7, "vented", VALUES), ("MEMS reversed", "711", -1, -1, 7, "vented", VALUES), ("BA inductance 4 mH", "711", -1, 1, 4, "vented", VALUES), ("BA inductance 10 mH", "711", -1, 1, 10, "vented", VALUES)):
    for k, v in vals.items(): setattr(ds, k, v)
    sources(coupler, pb, pm, rear); mm.ZE[...] = ZE0; mm.ZE[:, 1] += 1j * mm.W * mH * 1e-3
    for kind in ("matched", "physical"):
        e, zi = ds.drive(mm.ZE[ALL]); h = (ds.acoustic(kind) * e).sum(-2); s = [metrics(F, db(v)) for v in h]; y = db(h[0]); pk = (F > 10500) & (F < 14500); q = lambda k, v: np.quantile([z[k] for z in s[1:]], v)
        rows.append(dict(case=label, coupler=coupler, source=kind, **s[0], at_30_re_1k=np.interp(30, F, y) - y[mm.I1], at_50_re_1k=np.interp(50, F, y) - y[mm.I1], p05_15_20k=q("mean_15_20k", .05), p95_15_20k=q("mean_15_20k", .95), p95_rms=q("rms_100_10k", .95), peak_11_14k_re_1k=(y[pk] - y[mm.I1]).max(), spl_1k_per_V=y[mm.I1] + 93.98, z_min=abs(zi).min()))
with open(OUT / "design_v4_metrics.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, list(rows[0])); w.writeheader(); [w.writerow({k: v if isinstance(v, str) else round(float(v), 2) for k, v in r.items()}) for r in rows]
print("\nV4"); [print(*(v if isinstance(v, str) else f"{k}={float(v):.1f}" for k, v in r.items())) for r in rows]
dist.use_datasheets = lambda c, pb, pm: sources(c, pb, pm); parts = {**VALUES, "D_BA": ds.D_BA}; span = (F > 400) & (F < 9500); out = []
for label, level in (("94 dB", 94), ("1 Vrms", None)):
    got = [dist.thd(parts, c, k, level=level) for c in MEMS for k in ("matched", "physical")]; tot = np.max([d.sum(0) for d, _, _ in got], 0); v = max(g[1][1].max() for g in got)
    out.append(dict(condition=label, mean_400_9500=tot[span].mean(), max_400_9500=tot[span].max(), ba_headroom_db=20 * np.log10(dist.BA_MAX_V / v), dd_mW=max((g[1][0] ** 2 / 32).max() for g in got) * 1e3, source_volts=max(g[2] for g in got)))
print("\nDISTORTION"); [print(r["condition"], *(f"{k}={float(v):.2f}" for k, v in r.items() if k != "condition")) for r in out]
with open(OUT / "distortion_v4.csv", "w", newline="") as fh: w = csv.DictWriter(fh, list(out[0])); w.writeheader(); w.writerows({k: v if isinstance(v, str) else round(float(v), 3) for k, v in r.items()} for r in out)
assert max(r["rms_100_10k"] for r in rows[:2 * 2]) < 3, "V4 misses its 3 dB target"
