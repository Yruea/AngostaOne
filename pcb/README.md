# Boards · Angosta One

Two custom boards per ear, designed in KiCad. The images are rendered from the fab Gerbers.

![Crossover and MEMS carrier boards](../media/pcb.png)

| Board | Size | Job |
|---|---|---|
| Crossover | 7.1 × 9.9 mm, 0.6 mm, 2-layer | Splits the signal between the three drivers |
| MEMS carrier | 6.1 × 8.7 mm, 0.4 mm | Mounts the piezo MEMS driver and routes its two pads |

## Schematic

![Crossover schematic](../media/schematic.png)

| Ref | Value | Package | Role |
|---|---|---|---|
| R1 | 510 Ω 1% | 0402 | Pads the dynamic driver down to the MEMS's level |
| R2 | 56 Ω 1% | 0402 | Series pad for the BA |
| C1 | 4.7 µF (Murata GRM219R61E475MA73D) | 0805, 0.85 mm tall | Blocks bass from the BA |
| R3 | 6.8 Ω 1% | 0402 | Shunt across the BA |
| C2 | 220 nF X7R, ≥ 16 V | 0603, ≤ 0.95 mm tall | High-pass into the MEMS |
| R4 | 110 Ω 1% | 0402 | Shunt across the MEMS |

The BA is wired **reversed on purpose**: of the polarity combinations simulated, this one gives the lowest tuning error. It still needs confirming on the bench.

## Checks

- ERC and DRC pass with **0 errors and 0 unconnected pads**, on both ears.
- A script reads the netlist back from the board files and confirms it matches the circuit in the acoustic model.
- C1 and C2 are ordered with maximum part heights so the board fits inside the shell.

---
[← Back to overview](../README.md) · [CAD →](../cad/README.md) · [Simulation →](../simulation/README.md)
