# Angosta One

**A three-driver hybrid in-ear monitor (dynamic + balanced armature + piezoelectric MEMS) with a fully passive crossover.** Designed in CAD and simulation at [Echelis Audio](https://echelisaudio.com), which I co-founded with Pranaav Makharia in July 2026. We now lead a team of six.

**Goal:** lead the $150–200 class of IEMs without a piezo tweeter on upper treble (15–20 kHz), without giving up tuning accuracy.

`Design V4` · `simulated, not yet built or measured` · `$10K R&D funding`

![Angosta One V4, turning and exploding into its parts](media/turntable.gif)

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

Each driver has its own sound channel to the nozzle, and three Knowles dampers do the acoustic tuning. One printed carrier holds everything, with **42 valid solids per ear and zero interference**. Two custom KiCad boards per ear pass ERC and DRC with 0 errors.

<p>
  <img src="media/internals.png" width="49%" alt="V4 internals">
  <img src="media/pcb.png" width="49%" alt="Crossover and MEMS carrier boards">
</p>

---

## How V1 became V4

The first design looked strong in simulation. Benchmarking it against manufacturer curves and measured competitors showed it wasn't.

![X-ray renders of V1 to V4 from each version's CAD](media/evolution.png)

![Scorecard, V1 to V4](media/scorecard.png)

| Version | What changed | What it fixed |
|---|---|---|
| **V1** | Tribrid layout, three separate bores, 100 Ω bass protection | Its treble came from a *guessed* BA curve. On datasheet curves, 15–20 kHz fell to **−30 to −12.5 dB** |
| **V2** | Padded the DD and BA down to the MEMS's level, added dampers, fixed polarity | Treble back in range. But it modelled the BA as a plain resistor, and the nozzle wall was 0.12 mm (unprintable) |
| **V3** | Modelled 7 mH of BA inductance, printable 0.5 mm nozzle, retuned for **25% less distortion** at equal loudness | Accurate mids and treble. Bass error was 5.1 dB once the air trapped in the shell was counted |
| **V4** | Buildable internals, real circuit boards, a damped faceplate vent | Bass error **5.4 → 2.6 dB**, with mids and treble unchanged |

![Simulated frequency response, V1 to V4](media/response.png)

---

## Explore

| Folder | What's inside |
|---|---|
| [`cad/`](cad/README.md) | Turntable, exploded view, V1→V4 X-ray renders, Fusion shell |
| [`pcb/`](pcb/README.md) | Board renders, schematic, parts list, design checks |
| [`simulation/`](simulation/README.md) | The Python acoustic model, and its data. Rerun the whole V1→V4 scorecard with one command |

**Method in one line:** a lossy transmission-line model of each sound channel, coupled to a complex-impedance crossover. It is benchmarked against 5 commercial IEMs (Sennheiser IE 200, Truthear Nova, Meze Alba, Letshuoer S12, Moondrop Kato) using AutoEq measurements, and every result is a range rather than a single number.

## Next

1. Print one ear, then check the 2-pin plug depth and the dynamic driver's pad positions against the model.
2. Measure the MEMS without bias voltage, and the BA's real inductance. These are the two biggest unknowns, for treble and for distortion.
3. Order the boards as a panel and assemble the first ear.

---

<sub>All Angosta One figures come from simulation and are not product specifications. Competitor figures are measured (AutoEq) or rated. CAD and board source files are kept private and are shown as renders only. The simulation code and data are public. · [echelisaudio.com](https://echelisaudio.com)</sub>
