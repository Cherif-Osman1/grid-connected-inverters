# Grid-forming inverter: droop control and current limiting

Design and simulation of a 10 kW three-phase **grid-forming (GFM)** inverter, in PLECS and Python: droop control, damping, current limiting during a short circuit, and connection to the grid.

Student project, Master PIE R2ER, CentraleSupélec, Université Paris-Saclay. Work in progress.

![Power circuit in PLECS, with the fault switches and the grid](sources/report/plecs_gfm_grid.png)

## Why grid-forming?

Most inverters connected to the grid today are **grid-following (GFL)**: a PLL measures the angle of the grid voltage, and the inverter injects a chosen current. This is simple and fast, but it needs a voltage created by something else, usually synchronous generators.

As solar, wind and batteries replace these generators, some inverters must create the voltage themselves. This is what a **grid-forming** inverter does. The two controls were compared on the same circuit (Python model):

| Event | Grid-following | Grid-forming |
|---|---|---|
| **Loss of the grid**, 5 kW local load, after 200 ms | 162 V peak, 34 Hz and falling | 325 V peak, 49.94 Hz |
| **Grid frequency falls** by 0.1 Hz | power stays at 4 kW | power rises from 4 to 8 kW, which supports the grid |

![Loss of the grid: grid-following and grid-forming](sources/report/fig_cmp_loss.png)

These strengths have a price: a voltage source does not limit its own current, and it can lose synchronism. **This project works on these two problems.**

## How it works

![Controller of the grid-forming inverter](sources/report/dia_gfm-2.png)

There is no PLL. The inverter measures its output power and creates its own angle and voltage:

- **Active power sets the frequency:** ω = ω₀ − m<sub>p</sub>(P<sub>f</sub> − P₀). If the inverter is too far ahead of the grid, it sends more power, slows down, and the angle comes back. This is how a synchronous generator behaves.
- **Reactive power sets the voltage:** E = E₀ − n<sub>q</sub>(Q<sub>f</sub> − Q₀).
- **Power filter (5 Hz):** it removes the ripple and gives the inverter a virtual inertia.
- **Virtual resistance (1 Ω):** it reacts only to fast current variations, and damps the oscillations without changing the steady state.

![Voltage dip of 5 %, with and without the virtual resistance](sources/report/fig_gfm_rv.png)

*Grid voltage dip of 5 %: the virtual resistance removes the oscillation (Python model).*

## Current limiter

During a short circuit, the circuit decides the current, which can destroy the transistors. The limiter calculates the current that the voltage reference would produce, limits its amplitude to 30.7 A (1.5 times the rated current), then calculates the new voltage:

![The three operations of the current limiter](sources/report/dia_gfm-3.png)

It contains no integrator, so it cannot wind up, and it has no effect in normal operation.

**Three-phase short circuit of 0.25 Ω, without a grid:**

| | Without limiter | With limiter |
|---|---|---|
| Current, PLECS | about 585 A | about 30 A |
| Current, Python | 582 A | 30.4 A |

![Short circuit with the limiter in PLECS](sources/report/plecs_fault_lim.png)

*PLECS, with the limiter. Top: phase voltages. Bottom: output currents. The short pulse at the start is the discharge of the filter capacitor.*

## Connection to the grid

The starting angle matters. From 0°, the inverter synchronises and delivers 5 kW at 50 Hz. From 90°, the limiter saturates and the inverter never synchronises:

![Connection to the grid for two starting angles](sources/report/fig_gfm_start.png)

*Python model. The next step is therefore pre-synchronisation: aligning the inverter with the grid before closing the breaker.*

## Status

- [x] Droop control, power filter and virtual resistance in PLECS
- [x] Current limiter, first version tested with a short circuit
- [ ] Short-circuit test of the latest version of the limiter
- [ ] Pre-synchronisation before connecting to the grid
- [ ] Lower power setpoint during a fault, to keep synchronism
- [ ] Optimisation of the filter and control parameters

**Known issue:** `gfm.plecs` starts 90° away from the grid angle, so it does not synchronise. Until pre-synchronisation is added, set the phase of the `V_3ph` source to `pi/2`. This works in the Python model and is still to be confirmed in PLECS.

## Main parameters

| Element | Value |
|---|---|
| Inverter | two-level, 10 kW, V<sub>dc</sub> = 700 V, PWM at 10 kHz |
| Grid | 230 V rms per phase, 50 Hz |
| Filter | L = 1.684 mH, 0.053 Ω; C = 10 µF with 4 Ω in series |
| Line | 5 mH, 0.157 Ω |
| Droop | m<sub>p</sub> = 1.57 × 10⁻⁴ rad/s/W (0.5 % at rated power), n<sub>q</sub> = 1.63 × 10⁻³ V/var (5 %) |

## Files

| File | Content |
|---|---|
| [`gfm_report_v4.docx`](gfm_report_v4.docx) | **full report**: equations with demonstrations, PLECS model, results |
| [`gfm.plecs`](gfm.plecs) | grid-forming model, PLECS Standalone 4.9 |
| [`limit.py`](sources/report/limit.py) | current limiting during a short circuit (0.5 Ω by default) and a voltage dip |
| [`start.py`](sources/report/start.py) | effect of the starting angle on synchronisation |
| [`eig.py`](sources/report/eig.py) | stability of the grid-forming inverter (eigenvalues) |
| [`sim.py`](sources/report/sim.py) | load step, power step, and comparison with grid-following |
| [`gfl_report.docx`](gfl_report.docx), [`gfl.plecs`](gfl.plecs), [`gfl_block_diagram.png`](gfl_block_diagram.png) | the grid-following inverter, studied first as a reference |

To run the Python simulations:

```
pip install numpy scipy numba matplotlib
cd sources/report
python limit.py
```
