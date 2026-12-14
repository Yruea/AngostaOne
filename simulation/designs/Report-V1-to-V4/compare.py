"""Score V1, V2, V3 and V4 on the same driver curves, with and without BA inductance.

Run:  python compare.py   (same needs as ../Design-V4/design_v4.py, which it runs first along with V3)
V1 to V3 were designed as if the air behind the dynamic driver were free. They are scored that way, and again with
the air their closed shells trap ("sealed"). V4 always includes it, plus its vent.
Writes comparison.csv and comparison.png next to this file.
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "Design-V4"))
import design_v4 as v4
from design_smooth import *
ds = v4.ds

OUT = Path(__file__).resolve().parent
V1_PARTS = V1["x"]; ANY = [(1, 1), (1, -1), (-1, 1), (-1, -1)]      # V1 never fixed its polarity, so all four count
v1_air = lambda kind: mm.transfer_custom((1.2, 1.3, 1.6, 5.933), V1["dd"], V1["ba"], ALL, kind, rear_volume=30, dd_exit=1.6)
def old(air, parts):
    def run(kind):
        m, h, p = mm.evaluate(air(kind), parts, ALL); return h, m["power"][0], m["min_z"][0]
    return run
def now(kind):
    e, zi = drive(mm.ZE[ALL]); dd = mm.ZE[ALL][:, 0]
    return (acoustic(kind) * e).sum(-2), (abs(e[0, 0]) ** 2 * (1 / dd[0]).real).max() * 1e3, abs(zi[0]).min()
CASES = {"V1": (old(v1_air, V1_PARTS), ANY), "V1 + V2 electrical parts only": (old(v1_air, PARTS), [(1, -1)]),
         "V1 + V2 dampers only": (old(response, V1_PARTS), [(1, -1)]), "V2": (old(response, PARTS), [(1, -1)]), "V3": (now, [(-1, 1)]), "V4": (now, [(-1, 1)])}
def setup(name, coupler, pb, pm, air):
    for k, v in (v4.VALUES if name == "V4" else v4.V3_VALUES).items(): setattr(ds, k, v)
    ds.PATH = v4.V4_PATH if name == "V4" else v4.V3_PATH
    if name == "V4": return v4.sources(coupler, pb, pm, air)
    mm.ZS[:], mm.ZA[:] = v4.ZS0, v4.ZA0; use_datasheets(coupler, pb, pm)
    if air == "sealed":
        for Z in (mm.ZS, mm.ZA): Z[:, 0] += v4.compliance(v4.REAR_DD)     # V4's volume, because the free space in V1 to V3 was never measured
out, curves = [], {}
RUNS = [(n, mH, "vented" if n == "V4" else "open") for mH in (0, 7) for n in CASES] + [(n, 7, "sealed") for n in ("V1", "V2", "V3", "V4")]
for name, mH, air in RUNS:
    run, pols = CASES[name]
    got = []
    for coupler in MEMS:
        for pb, pm in pols:
            setup(name, coupler, pb, pm, air); mm.ZE[...] = ZE0; mm.ZE[:, 1] += 1j * mm.W * mH * 1e-3
            for kind in ("matched", "physical"):
                h, mw, zmin = run(kind); y = db(h[0]); got.append(dict(**metrics(F, y), spl_1k_per_V=y[mm.I1] + 93.98, dd_mW=float(np.max(mw)), z_min=float(np.min(zmin))))
                curves.setdefault((name, mH, air), []).append(y - y[mm.I1])
    r = dict(case=name, ba_mH=mH, dd_rear_air=air, n=len(got))
    for k in got[0]: r[k + "_lo"], r[k + "_hi"] = min(g[k] for g in got), max(g[k] for g in got)
    out.append(r); print(name, mH, air, {k: round(float(v), 2) for k, v in r.items() if k not in ("case", "ba_mH", "dd_rear_air")})
v2 = next(r for r in out if r["case"] == "V2" and r["ba_mH"] == 0)
v3, v4r = (next(r for r in out if (r["case"], r["ba_mH"], r["dd_rear_air"]) == k) for k in (("V3", 7, "open"), ("V4", 7, "vented")))
assert abs(v3["rms_20_100_hi"] - 2.22) < .02 and abs(v4r["rms_20_100_hi"] - v4.rows[0]["rms_20_100"]) < .05, "V3 or V4 no longer matches its own write-up"
assert abs(v2["rms_100_10k_lo"] - 1.47) < .05 and abs(v2["rms_100_10k_hi"] - 2.63) < .05, "published V2 no longer reproduces"
with open(OUT / "comparison.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, list(out[0])); w.writeheader()
    for r in out: w.writerow({k: v if isinstance(v, str) else round(float(v), 2) for k, v in r.items()})

import matplotlib.pyplot as plt
fig, ax = plt.subplots(figsize=(11, 5.8), facecolor="white")
ax.fill_between(BAND_ALL, C.min(0), C.max(0), color="#e7e7e7", lw=0, label="Five $150–190 IEMs, range (measured)")
ax.plot(BAND_ALL, harman(BAND_ALL), color="#666666", lw=1.6, ls="--", label="Harman 2019 target")
for name, col in (("V1", "#257de0"), ("V2", "#f47230"), ("V3", "#8a5bd1"), ("V4", "#00946f")):
    ax.plot(F, np.mean(curves[name, 7, "vented" if name == "V4" else "open"], 0), color=col, lw=2.6 if name == "V4" else 1.8, label=f"{name} (simulated)")
ax.set_xscale("log"); ax.set_xlim(20, 20000); ax.set_ylim(-40, 20); ax.set_xticks([20, 100, 1000, 10000, 20000], ["20", "100", "1k", "10k", "20k"]); ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
ax.grid(True, color="#e7e7e7", lw=.8); ax.set_axisbelow(True); ax.spines[["top", "right"]].set_visible(False); ax.spines[["left", "bottom"]].set_color("#c2c2c2"); ax.tick_params(colors="#666666", which="both", length=0)
ax.set_xlabel("Frequency (Hz)", color="#666666"); ax.set_ylabel("Level relative to 1 kHz (dB)", color="#666666")
ax.set_title("All four designs, 7 mH BA, average of modelled cases", loc="left", fontsize=13, color="#191919")
ax.legend(loc="lower left", frameon=False, labelcolor="#191919"); fig.tight_layout(); fig.savefig(OUT / "comparison.png", dpi=120)
