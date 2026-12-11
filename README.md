# Angosta One: Hybrid In-Ear Monitor

A three-driver hybrid in-ear monitor that I'm developing with my co-founder, Pranaav Makharia, at **Echelis Audio**, the two-person company we started in July 2026. The goal is an in-ear monitor good enough for performing musicians to trust on stage.

**Status:** in development · concept model, not the final design · $10,000 in R&D funding secured

<!-- TODO: one render of the Fusion model or a photo of a printed shell -->
<!-- ![Angosta One concept](media/angosta-one.jpg) -->

---

## Design

| | |
|---|---|
| Drivers (per side) | 1 dynamic (bass, lower mids) · 1 balanced armature (mids, upper mids) · 1 piezo (treble, air) |
| Crossover | Passive; values not fixed until the final drivers are chosen |
| Shell | 3D-printed biocompatible resin, nozzle printed in one piece with the shell, tinted resin faceplate |
| Connector | Recessed, detachable 0.78 mm 2-pin |
| Cable | Oxygen-free copper, 4-core braid · 3.5 mm (prototype), 4.4 mm balanced (later build) |
| Included | Silicone ear tips (S, M, L) · EVA zip case |
| CAD | Nearly complete Autodesk Fusion model with engineering drawings |

```mermaid
flowchart LR
    IN[Audio signal] --> X[Passive crossover]
    X -->|low| DD[Dynamic driver]
    X -->|mid| BA[Balanced armature]
    X -->|high| PZ[Piezo driver]
    DD --> N[Nozzle]
    BA --> N
    PZ --> N
```

## Decisions so far

**Detachable cable.** The cable is the part of an in-ear monitor most likely to fail, and on a fixed cable one broken wire ends the whole product. A recessed 0.78 mm 2-pin socket costs a little size and weight, but it lets an owner replace a cable instead of the monitors.

**Listen first, then measure.** Listening decides what we want; measurement confirms what we built and that each unit matches the last. Every tuning change needs both a listening note and a frequency measurement (bass placement, left/right match).

**Unconfirmed until measured.** Frequency response, impedance and sensitivity stay "to be confirmed" until we have repeatable numbers. No price, no ship date and no preorders until those exist.

## The crossover math

My IB Mathematics HL exploration, *Tuning the Handoff*, models the passive low-pass section of this crossover using complex impedance, differential equations and Laplace transforms, to predict how component values shape the handoff between drivers.

## What failed

Our first website's early-access and contact forms showed a success message but saved nothing: the site builder's export had dropped the form backend and fell back to code that always reported success. We rewired both forms to a real inbox with visible errors, removed a "percent reserved" counter that wasn't based on real numbers, and logged the mistake publicly.

<!-- TODO: add hardware failures as they happen (a print that didn't fit, a driver that didn't pair, etc.) -->

## Next

- Finalize drivers, then set crossover component values
- Settle nozzle length, angle and diameter by measurement
- Name the measurement rig when we publish numbers
