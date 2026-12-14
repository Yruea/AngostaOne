# Simulation · Angosta One

The acoustic model behind every number on the [overview](../README.md). It's all Python, and it reruns from this folder.

## Run it

```bash
pip install -r requirements.txt
cd designs/Report-V1-to-V4
python compare.py          # scores V1–V4 on the same driver curves → comparison.csv, comparison.png
```

Each stage can also be run on its own (`designs/Design-V4/design_v4.py`, and so on). A full run takes about a minute. The benchmark step downloads competitor measurements from [AutoEq](https://github.com/jaakkopasanen/AutoEq), so it needs an internet connection.

## What's here

| Path | What it does |
|---|---|
| `simulate_acoustics.py` | Core solver: lossy transmission-line model of each sound channel, from driver to ear coupler |
| `model.py`, `mems_model.py` | Driver models, the crossover network and the piezo MEMS source |
| `acoustic_geometry.json` | Length, bore and path of each sound channel (mm) |
| `Harman-IE-2019-AutoEq.csv` | Target curve |
| `designs/Benchmark-V1/` | Re-scores V1 on datasheet curves, next to 5 measured commercial IEMs |
| `designs/Design-V2/` … `Design-V4/` | One script per design revision, each building on the one before |
| `designs/Design-V3-smooth/distortion.py` | Estimated distortion at equal loudness |
| `designs/Report-V1-to-V4/` | Head-to-head scorecard of all four revisions |

Each folder keeps the CSV its script wrote, so the results can be checked without running anything.

## How to read the results

- **Every result is a range:** two piezo MEMS source models × two ear couplers, plus driver and part tolerances where noted.
- **The drivers are modelled from manufacturer datasheets, not measured.** The model is best for comparing designs against each other. Absolute numbers will shift once a prototype is measured.
- **This is a 1-D model.** Effects above roughly 15 kHz depend on the real ear and how deeply the eartip sits. Treat that region as a trend, not a spec.

---
[← Back to overview](../README.md) · [CAD →](../cad/README.md) · [Boards →](../pcb/README.md)
