"""Estimate harmonic distortion at the ear, before and after the lower-distortion parts change.

Run:  python distortion.py   (runs design_smooth.py first)      Writes distortion.csv and distortion.png.
Not a measurement. Datasheet distortion is scaled to each driver's real voltage, carried through its tube and damper
to the ear, and added as if every driver's harmonics lined up. Harmonics above 20 kHz are ignored.
shortcut: 2nd or 3rd harmonic only, single tones; replace with measured THD and intermodulation when parts exist.
"""
import design_smooth as ds
from design_smooth import *

OUT = Path(__file__).resolve().parent
curve = lambda f, pct: on_grid(f, pct) / 100
# PUI plot, level not stated; taken as 1 mW (0.179 V) like its response plot. Below 100 Hz is extrapolated.
DD_THD = curve([20, 100, 130, 160, 200, 280, 350, 400, 450, 500, 560, 700, 1000, 2000, 4000, 6000, 7000, 8000, 9000, 10000, 40000], [3, 1.3, 1, .85, .6, .35, .32, .45, .85, 1.1, .15, .15, .17, .08, .12, .15, .4, .85, .1, .08, .08])
# USound Fig. 5, 2.5 Vrms + 10 V bias. We run it without bias, which USound does not publish.
MEMS_THD = curve([20, 400, 600, 800, 1300, 2000, 2600, 3500, 5000, 6000, 8000, 10000, 14000, 20000, 40000], [.8, .9, 1.3, 1.5, 1.4, 2.1, 2.9, 1.3, .7, .3, .4, .6, 1.4, .8, .8])
# Bellsing publishes none. Knowles RAQ-33985 limits: 5% at 0.115 V, 10% at 0.324 V, up to about 1.5 kHz; used at all frequencies.
ba_thd = lambda v: .05 * np.where(v < .115, v / .115, (np.maximum(v, 1e-9) / .115) ** (np.log(2) / np.log(.324 / .115)))
BA_MAX_V = .085 * 10 ** ((123 - 112.5) / 20)     # Bellsing: 123 dB maximum at the peak, which plots at about 112.5 dB for 85 mV
pa = lambda level: 20e-6 * 10 ** (level / 20)
OLD = dict(R_DD=330, R_BA=33, R_BA_PAR=10, R_SH=270, D_BA=2.2e8); NEW = {k: getattr(ds, k) for k in OLD}

def thd(parts, coupler, kind, level=None, mH=BA_MH, mems_factor=1):
    """Percent by driver at each frequency, and driver volts. level = dB SPL at 1 kHz, or None for a 1 Vrms source."""
    for k, v in parts.items(): setattr(ds, k, v)
    use_datasheets(coupler, -1, 1); mm.ZE[...] = ZE0; mm.ZE[:, 1] += 1j * mm.W * mH * 1e-3
    A, (e, zi) = ds.acoustic(kind, [0])[0], ds.drive(mm.ZE[0]); one = abs((A * e).sum(0)[mm.I1]) / 20e-6
    vs = 1 if level is None else 10 ** (level / 20) / one; V = abs(e) * vs; total = abs((A * e).sum(0)) * vs
    rate, ref = np.stack([DD_THD * V[0] / .179, ba_thd(V[1]), MEMS_THD * mems_factor * V[2] / 2.5]), [pa(DD), pa(BA), pa(MEMS[coupler])]
    worst = []
    for n in (2, 3):
        path = [np.interp(np.log(F * n), np.log(F), abs(A[j]) / ref[j]) for j in range(3)]
        worst.append(np.array([rate[j] * V[j] * ref[j] * path[j] / total * (F * n < 20000) for j in range(3)]) * 100)
    pick = np.argmax([w.sum(0) for w in worst], axis=0)
    return np.where(pick, worst[1], worst[0]), V, vs

SHOW, span, rows_d, plot = (50, 100, 500, 1000, 2000, 3000, 5000, 8000), (F > 400) & (F < 9500), [], {}
for label, parts in (("before", OLD), ("after", NEW)):
    for cond, kw in (("94 dB", dict(level=94)), ("1 Vrms source", {}), ("94 dB, BA 4 mH", dict(level=94, mH=4)), ("94 dB, BA 10 mH", dict(level=94, mH=10)), ("94 dB, MEMS distortion x5", dict(level=94, mems_factor=5))):
        got = [thd(parts, c, k, **kw) for c in MEMS for k in ("matched", "physical")]
        tot = np.max([d.sum(0) for d, _, _ in got], 0); by = np.max([d for d, _, _ in got], 0); V = np.max([v for _, v, _ in got], 0)
        if cond == "94 dB": plot[label] = tot, by
        rows_d.append(dict(parts=label, condition=cond, **{f"thd_{f}": np.interp(f, F, tot) for f in SHOW}, mean_400_9500=tot[span].mean(), max_400_9500=tot[span].max(),
            dd_max=by[0][F >= 50].max(), ba_max=by[1].max(), mems_max=by[2].max(), ba_volts_max=V[1].max(), ba_headroom_db=20 * np.log10(BA_MAX_V / V[1].max()), source_volts=max(g[2] for g in got)))
assert abs(ba_thd(np.array(.324)) - .10) < 1e-6 and rows_d[5]["mean_400_9500"] < rows_d[0]["mean_400_9500"], "parts change no longer lowers distortion"
with open(OUT / "distortion.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, list(rows_d[0])); w.writeheader()
    for r in rows_d: w.writerow({k: v if isinstance(v, str) else round(float(v), 3) for k, v in r.items()})
print("\nDISTORTION"); [print(*(v if isinstance(v, str) else f"{k}={float(v):.2f}" for k, v in r.items())) for r in rows_d]
fig, ax = plt.subplots(figsize=(10, 5), facecolor="white"); ok = (F >= 50) & (F < 9500)
ax.plot(F[ok], plot["before"][0][ok], color="#c2c2c2", lw=2, label="Total, before"); ax.plot(F[ok], plot["after"][0][ok], color="#191919", lw=2.4, label="Total, after")
for j, (n, c) in enumerate((("DD", "#257de0"), ("BA", "#f47230"), ("MEMS, with-bias data", "#00946f"))): ax.plot(F[ok], plot["after"][1][j][ok], color=c, lw=1.5, ls="--", label=f"{n}, after")
ax.set_xscale("log"); ax.set_xlim(50, 10000); ax.set_ylim(0, 4); ax.set_xticks([50, 100, 1000, 10000], ["50", "100", "1k", "10k"]); ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); ax.grid(True, color="#e7e7e7", lw=.8)
ax.spines[["top", "right"]].set_visible(False); ax.set_xlabel("Frequency (Hz)"); ax.set_ylabel("Estimated distortion (%)"); ax.set_title("Conservative estimate at 94 dB SPL; the BA sets almost all of it", loc="left"); ax.legend(frameon=False, loc="upper left"); fig.tight_layout(); fig.savefig(OUT / "distortion.png", dpi=120)
