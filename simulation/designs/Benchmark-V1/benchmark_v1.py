"""Benchmark Angosta One V1 against measured non-piezo IEMs, using driver datasheet curves.

Needs numpy, scipy, matplotlib and internet access (competitor curves come from the AutoEq repo).
Run:  python benchmark_v1.py
Writes benchmark_metrics.csv and benchmark_response.png next to this file.

The solver is the repo's own model.py / mems_model.py, unchanged. Only the driver source curves differ.
"""
import csv, importlib, shutil, sys, tempfile, urllib.parse, urllib.request
from pathlib import Path
import numpy as np
from scipy.signal import hilbert

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
# model.py expects ../inputs/cad beside its own folder, a layout the repo does not have.
work = Path(tempfile.mkdtemp())
(work / "run").mkdir(); (work / "inputs/cad").mkdir(parents=True)
for n in ("model.py", "mems_model.py"): shutil.copy(ROOT / n, work / "run")
for n in ("simulate_acoustics.py", "acoustic_geometry.json", "Harman-IE-2019-AutoEq.csv"): shutil.copy(ROOT / n, work / "inputs/cad")
sys.path.insert(0, str(work / "run"))
mm = importlib.import_module("mems_model")
a, F, G, M, T, db, ALL = mm.a, mm.F, mm.G, mm.M, mm.T, mm.db, mm.ALL
mm.validate(); mm.validate_custom()

# ---- metrics, identical for simulated and measured curves ----
def interp(x, xp, y): return np.interp(np.log(x), np.log(xp), y)
def harman(x): return interp(x, T["frequency"], T["raw"]) - interp(1000, T["frequency"], T["raw"])
BAND, LOW, TREBLE = np.geomspace(100, 10000, 400), np.geomspace(20, 100, 60), np.geomspace(15000, 19900, 100)
def metrics(f, y):
    r = lambda x: interp(x, f, y) - interp(1000, f, y)
    return dict(rms_100_10k=np.sqrt(np.mean((r(BAND) - harman(BAND)) ** 2)), rms_20_100=np.sqrt(np.mean((r(LOW) - harman(LOW)) ** 2)),
                mean_15_20k=r(TREBLE).mean(), at_15k=r(15000), at_17k5=r(17500), at_19k9=r(19900))

# ---- competitors: $150-190, no piezo. One median per measurement rig, then median across rigs ----
IEMS = {
    "Sennheiser IE 200": ["Bakkwatan/Sennheiser IE 200", "Fahryst/Sennheiser IE 200", "Jaytiss/Sennheiser IE 200", "Kazi/Sennheiser IE 200 (long nozzle)", "Kazi/Sennheiser IE 200 (short nozzle)", "Super Review/Sennheiser IE 200 (AZLA Max eartips)", "Super Review/Sennheiser IE 200 (JVC Spiral Dot++ eartips)", "Super Review/Sennheiser IE 200 (SoftEars UC eartips)", "Super Review/Sennheiser IE 200 (long nozzle)", "Super Review/Sennheiser IE 200 (short nozzle)", "freeryder05/Sennheiser IE 200 (long nozzle)", "freeryder05/Sennheiser IE 200 (short nozzle)", "oratory1990/Sennheiser IE 200"],
    "Truthear Nova": ["Jaytiss/Truthear Nova", "Kazi/Truthear Nova", "Regan Cipher/Truthear Nova", "Super Review/Truthear Nova (black double flange eartips)", "Super Review/Truthear Nova (foam eartips)", "Super Review/Truthear Nova (silicone eartips)", "Super Review/Truthear Nova (white double flange eartips)", "oratory1990/Truthear Nova"],
    "Meze Alba": ["Filk/Meze Alba", "Jaytiss/Meze Alba", "Kazi/Meze Alba", "Super Review/Meze Alba"],
    "Letshuoer S12 / S12 Pro": ["Fahryst/Shuoer S12", "Harpo/Shuoer S12", "Hi End Portable/Shuoer S12 Pro", "Hi End Portable/Shuoer S12", "Jaytiss/Shuoer S12 Pro", "Kazi/Shuoer S12 Pro", "Super Review/Shuoer S12", "ToneDeafMonk/Shuoer S12", "oratory1990/Shuoer S12 Pro", "oratory1990/Shuoer S12"],
    "Moondrop Kato": ["Fahryst/Moondrop Kato (brass nozzle)", "Fahryst/Moondrop Kato (steel nozzle)", "RikudouGoku/Moondrop Kato (gold nozzle)", "RikudouGoku/Moondrop Kato (silver nozzle)", "Super Review/Moondrop Kato (gold nozzle)", "Super Review/Moondrop Kato (silver nozzle)"],
}
def fetch(p):
    src, name = p.split("/", 1)
    url = "https://raw.githubusercontent.com/jaakkopasanen/AutoEq/master/" + urllib.parse.quote(f"measurements/{src}/data/in-ear/{name}.csv")
    d = np.genfromtxt(urllib.request.urlopen(url, timeout=30).read().decode().splitlines(), delimiter=",", names=True)
    return src, d["frequency"], d["raw"]

# ---- driver curves from datasheets, dB SPL at 1 Vrms ----
ba = np.genfromtxt(HERE / "bellsing_brc310c90025_digitised.csv", delimiter=",", names=True)
assert np.abs(np.diff(ba["spl_db_at_85mVrms"])).max() < 8, "spike in digitised curve"
on_grid = lambda x, y: np.interp(np.log(F), np.log(x), y)
BA = on_grid(np.r_[20, ba["frequency_hz"], 40000], np.r_[ba["spl_db_at_85mVrms"][0], ba["spl_db_at_85mVrms"], 60]) - 20 * np.log10(.085)
# PUI AR01032MR-3, 1 mW into 32 ohm, IEC-318 ear. Plot ends at 50 Hz and 10 kHz; values outside are extrapolated.
DD = on_grid([20, 50, 60, 75, 100, 150, 200, 300, 370, 430, 500, 700, 1000, 1400, 1800, 2300, 3000, 4000, 5000, 6000, 8000, 9000, 10000, 20000, 40000],
             [122, 125.2, 126, 126.5, 126.3, 125.8, 125.8, 126.3, 126.2, 125.4, 123.8, 121, 117, 112.8, 111, 110, 107, 103.2, 101.5, 100.3, 98, 98, 97.3, 88, 78]) - 20 * np.log10(np.sqrt(.032))
# USound UA-C0503-3T Fig. 4, 2.5 Vrms + 10 VDC: standard 711 and GRAS hi-res couplers.
MF = [20, 1000, 2000, 3000, 4000, 5300, 7000, 9000, 10000, 11500, 12600, 14000, 15000, 17000, 19000, 20000, 30000, 40000]
MEMS = {"711": on_grid(MF, [91.5, 94, 98.5, 102, 106, 110, 106, 104.5, 106, 112, 119, 108, 105, 102, 102.8, 102.7, 103, 92.5]) - 20 * np.log10(2.5),
        "hi-res": on_grid(MF, [91.5, 94, 98.5, 102, 106, 109.3, 105, 103.5, 104, 106, 107, 105, 103.5, 101, 102, 104, 110, 105.5]) - 20 * np.log10(2.5)}

def phasor(level):
    """Minimum-phase pressure; the datasheets give magnitude only."""
    n, fs = 2 ** 17, 192000
    fr = np.fft.rfftfreq(n, 1 / fs); m = np.interp(np.log(np.maximum(fr, 1)), np.log(F), level) * np.log(10) / 20
    return 20e-6 * 10 ** (level / 20) * np.exp(-1j * np.interp(F, fr, np.imag(hilbert(np.r_[m, m[-2:0:-1]]))[:len(fr)]))

rng = np.random.default_rng(7)
GAIN = np.vstack([np.zeros(3), rng.uniform(-3, 3, (256, 3))]); SHIFT = np.r_[1, rng.uniform(.9, 1.1, 256)]
PUBLISHED = mm.PS.copy(), mm.PA.copy()
def use_published(): mm.PS[...], mm.PA[...] = PUBLISHED
def use_datasheets(coupler, ba_pol, mems_pol):
    zl, d, b, m = mm.fixture(), phasor(DD), phasor(BA) * ba_pol, phasor(MEMS[coupler]) * mems_pol
    tube = a.circular_tube(F, 10, .5)  # 10 x 1 mm tube Bellsing measured through, removed here
    for P, Z in ((mm.PS, mm.ZS), (mm.PA, mm.ZA)):
        for i in range(257):
            bi = np.interp(np.log(F / SHIFT[i]), np.log(F), b.real) + 1j * np.interp(np.log(F / SHIFT[i]), np.log(F), b.imag)
            g = 10 ** (GAIN[i] / 20)
            P[i, 0] = d * g[0] * (1 + Z[i, 0] / zl)
            for j, s, t in ((1, bi, tube), (2, m, mm.adapter)):
                P[i, j] = s * g[j] * (t[:, 0, 0] + t[:, 0, 1] / zl + Z[i, j] * (t[:, 1, 0] + t[:, 1, 1] / zl))

def v1_branch(name, length):
    b = G["branches"][name]; old, b["length_mm"] = b["length_mm"], length
    m = a.branch_matrix(F, name); b["length_mm"] = old; return m
M["DD"], M["BA"] = v1_branch("DD", 5.492), v1_branch("BA", 7.900)

V1 = dict(x=[100, 0, 4.7, 150, 470], dd=1.5e7, ba=0)                # R_DD, R_BA, C_BA uF, C_MEMS nF, R_shunt; damping Pa s/m3
V2 = dict(x=[300, 56, 10, 220, 180], dd=4.7e8, ba=4.7e8)            # starting point, not a final design
def simulate(c):
    for kind in ("matched", "physical"):
        H = mm.transfer_custom((1.2, 1.3, 1.6, 5.933), c["dd"], c["ba"], ALL, kind, rear_volume=30, dd_exit=1.6)
        m, h, p = mm.evaluate(H, c["x"], ALL)
        one_k = db(h[0, mm.I1]); s = [metrics(F, db(v)) for v in h]
        yield kind, db(h[0]) - one_k, dict(**s[0], p05=np.quantile([q["mean_15_20k"] for q in s[1:]], .05), p95=np.quantile([q["mean_15_20k"] for q in s[1:]], .95),
              no_mems_15_20k=db(p[0, 0] + p[0, 1])[mm.TRE].mean() - one_k, spl_1k_per_V=one_k + 93.98, dd_mW_max=m["power"].max(), z_min=m["min_z"][0])

rows, comp, sims = [], {}, {}
for name, paths in IEMS.items():
    rigs = {}
    for p in paths:
        src, f, y = fetch(p); rigs.setdefault(src, []).append((metrics(f, y), interp(BAND_ALL := np.geomspace(20, 19900, 600), f, y) - interp(1000, f, y)))
    per = [{k: np.mean([m[k] for m, _ in v]) for k in v[0][0]} for v in rigs.values()]
    comp[name] = np.median([np.mean([c for _, c in v], axis=0) for v in rigs.values()], axis=0)
    t = [m["mean_15_20k"] for m in per]
    rows.append(dict(item=name, kind=f"measured, {len(per)} rigs", **{k: np.median([m[k] for m in per]) for k in per[0]}, p05=min(t), p95=max(t)))
def add(label, c):
    for kind, curve, m in simulate(c):
        rows.append(dict(item=label, kind="simulated, " + kind, **m)); sims.setdefault(label.split(",")[0], []).append(curve)
use_published(); add("V1 as published", V1)
for coupler in MEMS:
    for bp in (1, -1):
        for mp in (1, -1):
            use_datasheets(coupler, bp, mp); add(f"V1 datasheet curves, {coupler}, BA{bp:+d} MEMS{mp:+d}", V1)
for coupler in MEMS:
    use_datasheets(coupler, 1, -1); add(f"V2 starting point, {coupler}", V2)

r = rows[len(IEMS)]
assert abs(r["rms_100_10k"] - 2.98) < .05 and abs(r["mean_15_20k"] - .87) < .1, "published V1 no longer reproduces"
keys = list(rows[len(IEMS)]); 
with open(HERE / "benchmark_metrics.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, keys + ["pct_of_1k_15_20k"]); w.writeheader()
    for q in rows:
        w.writerow({k: round(float(v), 2) if not isinstance(v, str) else v for k, v in q.items()} | {"pct_of_1k_15_20k": round(100 * 10 ** (q["mean_15_20k"] / 20))})
        print("%-52s %-22s rms %.1f low %.1f  15-20k %.1f (%.1f..%.1f) %.0f%%" % (q["item"], q["kind"], q["rms_100_10k"], q["rms_20_100"], q["mean_15_20k"], q["p05"], q["p95"], 100 * 10 ** (q["mean_15_20k"] / 20)))

import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": ["Segoe UI", "DejaVu Sans"], "font.size": 10})
fig, axes = plt.subplots(1, 2, figsize=(13, 5.6), gridspec_kw={"width_ratios": [1.5, 1]}, sharey=True, facecolor="white")
C = np.array(list(comp.values()))
for ax in axes:
    ax.fill_between(BAND_ALL, C.min(0), C.max(0), color="#e7e7e7", lw=0, label="Five $150–190 IEMs, range (measured)")
    ax.plot(BAND_ALL, np.median(C, 0), color="#666666", lw=2, label="Their median (measured)")
    for (label, curves), col, name in zip(sims.items(), ("#257de0", "#f47230", "#00b894"), ("V1 as published (simulated)", "V1, datasheet driver curves (simulated)", "V2 starting point (simulated)")):
        ax.plot(F, np.mean(curves, 0), color=col, lw=2, label=name)
    ax.set_xscale("log"); ax.set_ylim(-40, 20); ax.grid(True, which="major", color="#e7e7e7", lw=.8); ax.set_axisbelow(True)
    ax.spines[["top", "right"]].set_visible(False); ax.spines[["left", "bottom"]].set_color("#c2c2c2"); ax.tick_params(colors="#666666", which="both", length=0)
    ax.set_xlabel("Frequency (Hz)", color="#666666"); ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
axes[0].set_xlim(20, 20000); axes[0].set_xticks([20, 100, 1000, 10000, 20000], ["20", "100", "1k", "10k", "20k"]); axes[0].set_ylabel("Level relative to 1 kHz (dB)", color="#666666")
axes[1].set_xlim(8000, 20000); axes[1].set_xticks([8000, 10000, 12500, 15000, 20000], ["8k", "10k", "12.5k", "15k", "20k"]); axes[1].axvline(15000, color="#c2c2c2", lw=1); axes[1].set_title("Upper treble; target band starts at 15 kHz", loc="left", fontsize=10, color="#666666")
fig.suptitle("V1 loses its upper treble once real driver curves are used", x=.05, ha="left", fontsize=14, color="#191919")
fig.legend(*axes[0].get_legend_handles_labels(), loc="lower center", ncol=3, frameon=False, labelcolor="#191919"); fig.tight_layout(rect=(0, .1, 1, .97))
fig.savefig(HERE / "benchmark_response.png", dpi=130)
shutil.rmtree(work, ignore_errors=True)
