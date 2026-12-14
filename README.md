# Angosta One

**A three-driver hybrid in-ear monitor (dynamic + balanced armature + piezoelectric MEMS) with a fully passive crossover.** Designed in CAD and simulation at [Echelis Audio](https://echelisaudio.com), which I co-founded with Pranaav Makharia in July 2026. We now lead a team of six.

**Goal:** lead the $150–200 class of IEMs without a piezo tweeter on upper treble (15–20 kHz), without giving up tuning accuracy.

`Design V4` · `simulated, not yet built or measured` · `$10K R&D funding`

![Angosta One, exploded view of the V4 design](media/exploded.png)

---

## V4 at a glance

All Angosta figures are simulated. The comparison column is measured data for five commercial IEMs ($150–190).

| | Angosta One V4 | 5 commercial IEMs |
|---|---:|---:|
| Tuning error vs. Harman IE 2019, 100 Hz–10 kHz | **2.4–3.0 dB** | 1.0–2.8 dB |
| Upper treble, 15–20 kHz (mean, re 1 kHz) | **−5.7 to +1.9 dB** | −10.5 to −3.3 dB |
| Bass error, 20–100 Hz, in the closed shell | **2.6 dB** | 0.8–2.0 dB |
| Distortion at 94 dB SPL, 400 Hz–9.5 kHz (estimated) | 1.8% avg, 2.3% peak | not compared |
| Sensitivity at 1 kHz, 1 Vrms | 100 dB SPL | ~119–124 dB (rated) |
| Lowest impedance | 38 Ω | 15–32 Ω (rated) |

**Tradeoff:** a passive circuit can't make the MEMS tweeter louder, so the dynamic driver and BA are padded down to meet it. That costs about 20 dB of sensitivity compared with this class. With driver and part tolerances included, the 95th-percentile Harman error is 3.7–4.4 dB.

---

## Architecture

| Band | Driver | Crossover (V4) |
|---|---|---|
| Bass, lower mids | PUI Audio AR01032MR-3, Ø10 mm dynamic | R1 510 Ω series |
| Mids, upper mids | Bellsing BRC310C90025 balanced armature | R2 56 Ω + C1 4.7 µF series, R3 6.8 Ω shunt; **polarity reversed on purpose** |
| Treble, air | USound UA-C0503-3T piezo MEMS, Ø5 mm | C2 220 nF series, R4 110 Ω shunt; no bias voltage |

Each driver has its own sound channel to the nozzle. Two Knowles acoustic dampers tune the bass and BA paths, and a third sits behind a 0.8 mm faceplate vent.

<p>
  <img src="media/schematic.png" width="49%" alt="Crossover schematic, KiCad">
  <img src="media/pcb.png" width="49%" alt="Crossover and MEMS carrier boards rendered from Gerbers">
</p>

- **Two custom boards per ear, in KiCad:** a 7.1 × 9.9 mm, 0.6 mm crossover board and a 0.4 mm MEMS carrier. Both pass ERC and DRC with 0 errors and 0 unconnected pads.
- **Circuit read back from the board files:** the netlist is checked against the acoustic model in a script, for both ears.

![V4 internals: printed carrier, drivers, boards and 2-pin socket](media/internals.png)

- **One printed carrier** holds all three drivers, the three sound channels and the board shelf. It plugs into the nozzle insert, so there are no loose tubes.
- **42 valid solids per ear,** with zero interference in both build123d and Fusion. The carrier drops into the shell with ≥ 0.15 mm clearance.
- **Recessed 0.78 mm 2-pin socket,** so a broken cable is replaceable.

<img src="media/shell_fusion.png" width="420" align="right" alt="Shell and faceplate in Autodesk Fusion">

**Shell:** 21 × 24 mm resin body with a carbon-twill face, a dark-red polygon rim and a raised faceted dragon. The vent is the only change to the shell or faceplate since V3.

<br clear="right">

---

## How V1 became V4

The first design looked strong in simulation. Benchmarking it against manufacturer curves and measured competitors showed it wasn't.

![Scorecard, V1 to V4](media/scorecard.png)

| Version | What changed | What it fixed |
|---|---|---|
| **V1** | Tribrid layout, three separate bores, 100 Ω bass protection | Its treble came from a *guessed* BA curve. On datasheet curves, 15–20 kHz fell to **−30 to −12.5 dB** |
| **V2** | Padded the DD and BA down to the MEMS's level, added dampers, fixed polarity | Treble back in range. But it modelled the BA as a plain resistor, and the nozzle wall was 0.12 mm (unprintable) |
| **V3** | Modelled 7 mH of BA inductance, printable 0.5 mm nozzle, retuned for **25% less distortion** at equal loudness | Accurate mids and treble. Bass error was 5.1 dB once the air trapped in the shell was counted |
| **V4** | Buildable internals, real circuit boards, a damped faceplate vent | Bass error **5.4 → 2.6 dB**, with mids and treble unchanged |

![Simulated frequency response, V1 to V4](media/response.png)

---

## Method

- **Acoustics:** a lossy transmission-line model of each sound channel, coupled to a complex-impedance crossover network and swept from 20 Hz to 40 kHz. Driver curves come from manufacturer datasheets.
- **Benchmark:** five competitors (Sennheiser IE 200, Truthear Nova, Meze Alba, Letshuoer S12, Moondrop Kato), using multi-rig measurements from AutoEq.
- **Uncertainty:** each result is a range across two MEMS source models, two ear couplers and the driver and part tolerances, not a single number.
- **Tools:** Python (NumPy, SciPy), build123d, Autodesk Fusion, KiCad.

## Next

1. Print one ear, then check the 2-pin plug depth and the dynamic driver's pad positions against the model.
2. Measure the MEMS without bias voltage, and the BA's real inductance. These are the two biggest unknowns, for treble and for distortion.
3. Order the boards as a panel and assemble the first ear.

---

<sub>All Angosta One figures come from simulation and are not product specifications. Competitor figures are measured (AutoEq) or rated. CAD and board source files are kept private; this page shows renders only. · [echelisaudio.com](https://echelisaudio.com)</sub>
