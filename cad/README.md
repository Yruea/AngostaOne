# CAD · Angosta One

Modelled in Autodesk Fusion and build123d. Every image here is rendered from the design files, which stay private.

![V4 turning, then exploding into its parts](../media/turntable.gif)

## V1 → V4, inside the shell

Each version is rendered from its own STEP file, with the same camera and the shell made see-through.

![X-ray renders of V1, V2, V3 and V4](../media/evolution.png)

<sub>🟧 dynamic driver · 🟦 balanced armature · 🟩 piezo MEMS (teal) and PCB (green) · ⬜ sound channels and carrier · 🟫 copper wiring</sub>

| | What changed in the CAD |
|---|---|
| **V1** | Three separate sound tubes, a crossover board with loose parts, and a three-bore nozzle insert |
| **V2** | Same layout, with padded parts and acoustic dampers added. Its 0.12 mm nozzle wall could not be printed |
| **V3** | Printable 0.5 mm nozzle walls, with the drivers held by resin mounting tabs |
| **V4** | One printed carrier holds all three drivers, the sound channels and the board shelf. Real boards, a 2-pin socket block and a faceplate vent |

## V4

![V4 exploded](../media/exploded.png)

![V4 internals](../media/internals.png)

- **42 valid solids per ear.** Zero interference between parts, checked in both build123d and Fusion.
- **≥ 0.15 mm clearance** between the carrier and the shell. The carrier plugs into the nozzle insert, so there are no loose tubes.
- **Recessed 0.78 mm 2-pin socket** on its own printed block.
- **Two Knowles dampers in the sound paths,** and a third behind a 0.8 mm faceplate vent.

<img src="../media/shell_fusion.png" width="440" alt="Shell in Autodesk Fusion">

**Shell:** a 21 × 24 mm resin body with a carbon-twill face, a dark-red faceted rim and a raised dragon. It has been unchanged since V3 apart from the vent.

---
[← Back to overview](../README.md) · [Boards →](../pcb/README.md) · [Simulation →](../simulation/README.md)
