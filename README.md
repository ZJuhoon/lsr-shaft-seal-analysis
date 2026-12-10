# First Leak and Disc-Spring Re-Seal of a Triple V-Ring Shaft Seal

Coupled **structural (MAPDL) + CFD (Fluent)** study of the shaft seal of a liquid-silicone-rubber
(LSR) dosing unit. Three V-rings seal a Ø22 mm reciprocating/rotating shaft at 20 MPa medium
pressure. The work answers:

1. **At what wear depth does the seal path open** (first leak)?
2. **How far must the gland be advanced, and with how much force, to re-seal it** with the disc
   springs?
3. **How much leakage does a given wear state produce** — compared with a 10 mg / 1000-cycle
   detection line?

---

## 1. Operating conditions

| Item | Value |
|---|---|
| Shaft | Ø22 mm, radial interference 20 µm per side |
| Medium | LSR, 20 MPa gauge at inlet, 0 MPa gauge at outlet |
| Reference temperature | 40 °C, isothermal |
| Flow path | upstream screw groove → seal cavity → shaft / three-ring interface → outlet |
| Initial equivalent axial preload | 176.036 N (four disc springs) |
| Fluent operating pressure | 101 325 Pa (so the computed Δp is the 20 MPa gauge difference) |

**One cycle** = in-situ rotation while feeding (200 rpm, 7 s) → stop, advance for injection →
rotate while retracting. The earlier 65 s takt record was withdrawn and is not used.

New-part area-weighted lip contact pressure before medium pressure is applied:

| Ring | R1 | R2 | R3 |
|---|---:|---:|---:|
| Contact pressure | 7.79 MPa | 5.03 MPa | 3.67 MPa |

---

## 2. Structural model (ANSYS MAPDL)

- 2D axisymmetric submodel extracted from the STEP assembly; three lip rings with a prescribed
  uniform single-side wear depth on each lip (the wear state is an input, not a coupled result).
- ~50 000 nodes / 17 700 elements in the fine-grid cases (`h21p925`, `h21p965`).
- Contact status, gap and radial contact pressure are exported per contact element; the fluid
  penetration pressure (FPP) is used to decide whether the pressure front has crossed a ring —
  the criterion for "the path is open" is a **continuous path from inlet to outlet**, not a
  cosmetic flow threshold (0.1 µL/min is only a monitoring value).
- Four load steps map the three motion stages; the model is an equivalent axisymmetric
  representation, so split lines and eccentricity (3D parallel leak channels) are out of scope.

## 3. CFD model (ANSYS Fluent)

- Deformed annular gap imported as a **fixed** geometry from the structural result; the CFD
  pressure is not iterated back onto the structure.
- Mass-flow closure between inlet and outlet is < 10⁻⁶ relative for all rotation cases.
- Single-phase, fully flooded gap; no air phase, so the glue–air interface is not modelled.

---

## 4. Key results

### 4.1 Geometric first-leak interval

With the fine grid, the first leak occurs between **21.75 and 21.875 µm** of lip wear. At the
first open step all three lip radial contact pressures fall to **0 MPa** and the narrowest R3 gap
is ≈ 0.074 µm.

### 4.2 Re-seal with the disc springs

| Case | Result |
|---|---|
| First open step, static, force increased to 190 N | R3 contact closes the shaft-side path |
| Force increase vs. initial | **+13.964 N** |
| 22 µm wear case, retract then reload | still open at 190 N, re-contacts at 200 N |
| Full three-stage motion after re-seal | 230.241 N total axial preload at the end of retraction |

### 4.3 Leakage against a 10 mg / 1000-cycle detection line

| Medium | Below line | Above line | Estimated wear | Narrowest R3 gap |
|---|---|---|---|---|
| LSR 4350 | 21.925 µm → 6.38 mg/1000 | 21.965 µm → **10.49 mg/1000** | 21.96 µm | ≈ 0.155 µm |
| LSR 4370 | 21.875 µm → 5.02 mg/1000 | 21.925 µm → **11.08 mg/1000** | 21.92 µm | ≈ 0.113 µm |

Thresholds bracket the detection line by log-linear interpolation between adjacent Fluent runs;
the gaps are interpolated minima between adjacent MAPDL states. Example raw value: exit mass flow
`−1.4985449×10⁻⁹ kg/s` at 21.965 µm / LSR 4350 / 200 rpm → 10.49 mg per 1000 cycles.

### 4.4 Wear-based cycle counting

Using `k_s = 1.21×10⁻⁷ mm³/(N·m)` and `Δh = k_s Σ(p_i · s_i)` with 1.964 m slip per cycle, the
counts for all three rings to reach 21.75 µm along the common wear path are approximately
**47.5 k / 93.9 k / 88.9 k cycles** (one rate per ring, same geometric path).

Two honest caveats are recorded in the data:

- At low pressure (176.036 N only, no medium) the contact pressures are still 0.0047 / 0.1408 /
  0.1303 MPa, so wear continues at low load — the real fraction of slip at low pressure is
  unknown, so the sensitivity is reported as a single-ring contrast only.
- At 21.875 µm under 20 MPa the rings separate, contact pressure is 0 and the wear increment is
  zero; the integral therefore does not extrapolate to a service life without a measured
  pressure history.

---

## 5. Repository layout

```
figures/
  charts/              three-stage motion, per-stage leakage vs. gap, wear vs. narrowest gap,
                       screw-groove conveying, 10 mg/1000-cycle detection curve
  screenshots/         MAPDL / Fluent windows: meshes, boundary conditions, R3 re-seal
  micro_gap/           annular-gap leakage chart for the micro-gap sub-study
  micro_gap_shots/     APDL mesh, boundaries, velocity contours
data/
  mapdl/               per-stage gap and contact tables, contact-element exports,
                       first-leak and re-seal summaries, threshold interpolation,
                       low-pressure sensitivity
  micro_gap/           gap–leakage table, 5 µm mesh convergence, rheology inputs
input/
  apdl/                APDL decks (.inp), view macros (.mac), deck builder and publishing
                       scripts (Python)
docs/                  engineering notes, stage reports (PDF), the "read-me-first" index,
                       material parameters and literature sources
scripts/               summarize_leak_and_reseal.py, make_reseal_report.py
```

## 6. Reproducing the summary and figures

The summary tables and charts can be rebuilt from the committed raw data without starting ANSYS:

```bash
python scripts/summarize_leak_and_reseal.py .
python scripts/make_reseal_report.py .     # also needs reportlab + pillow
```

The solver databases (`.db`, `.rst`), the Fluent cases and the STEP geometry are **not** included.

## 7. Limitations stated in the work

- Equivalent axisymmetric model: no split-line or eccentric 3D parallel channels.
- Prescribed wear depth per lip; no coupled wear-contact evolution.
- Fixed deformed gap for CFD; no two-way pressure feedback.
- Single-phase flooded gap; air ingress and the glue–air interface are not modelled.
- Rheology is extrapolated at the very high local shear rates in the thin gap.

---

## Gallery

**Three-stage motion and the leakage per stage**.

![Three-stage motion](figures/gallery/stage_motion.png)

**Leakage vs. gap per stage**.

![Leakage vs. gap](figures/gallery/leakage_vs_gap.png)

**Wear, narrowest radial gap and the three lip contact pressures**.

![Wear vs. gap and pressure](figures/gallery/wear_vs_gap.png)

**Re-seal with the disc springs** — preload force vs. R3 re-closure.

![Re-seal with disc springs](figures/gallery/reseal.png)

**Detection line** — 10 mg per 1000 cycles against wear depth.

![Detection line](figures/gallery/detection_line.png)

**Fluent outlet mass flow at 21.965 µm wear / 200 rpm**.

![Fluent outlet flow](figures/gallery/fluent_flow.jpg)

*ANSYS MAPDL 2025 R2 + Fluent, post-processing in Python (NumPy / Matplotlib).*
