# Grid-forming inverter: droop control, current limiting and pre-synchronisation

Design and simulation of a 10 kW three-phase **grid-forming (GFM)** inverter, in PLECS and Python: droop control, damping, current limiting during a short circuit, connection to the grid, and synchronism during a fault.

**Full report: [gfm_report_v6.docx](gfm_report_v6.docx)**, with the equations, the demonstrations and the PLECS results.

Student project, Master PIE R2ER, CentraleSupélec, Université Paris-Saclay. Work in progress.

![Complete PLECS model: power stage, control and measurements](sources/report/plecs6_main.png)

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

![Voltage dip of 5 %, with and without the virtual resistance](sources/report/fig6_rv.png)

*Grid voltage dip of 5 % at 0.4 s: the virtual resistance removes the oscillation (PLECS).*

## Current limiter

During a short circuit, the circuit decides the current, which can destroy the transistors. The limiter calculates the current that the voltage reference would produce, limits its amplitude to 30.7 A (1.5 times the rated current), then calculates the new voltage:

![The three operations of the current limiter](sources/report/dia_gfm-3.png)

It contains no integrator, so it cannot wind up, and it has no effect in normal operation.

**Short circuit of 0.25 Ω on the grid, inverter at 5 kW (PLECS):**

| Fault | Highest current without limiter | With limiter |
|---|---|---|
| Three-phase | 596 A | 30.4 A |
| Two-phase | 283 A | 31.1 A |
| Single-phase | 152 A | 30.7 A |

Short overshoots remain at the start and at the end of a fault, up to 36.8 A during less than 1 ms at 10 kW.

![Three-phase short circuit without and with the limiter](sources/report/fig6_lim.png)

## Connection to the grid

If the breaker closes when the inverter is 90° away from the grid, the limiter holds the current but the inverter never synchronises. A pre-synchronisation therefore turns the inverter voltage towards the grid first, with a PI correction added to the droop. The breaker closes when the voltage across it stays below 10 V during 20 ms:

![Two functions of the pre-synchronisation](sources/report/dia_gfm-7.png)

![Connection 90° apart, with and without pre-synchronisation](sources/report/fig6_start.png)

*PLECS. From 90°, the breaker closes after 0.40 s and the current rises without a peak. It also works from 170° (0.47 s) and with a grid at 49.8 or 50.2 Hz.*

## Synchronism during a fault

During a fault the limited current cannot deliver the power setpoint, so the angle of the inverter drifts. The setpoint is now lowered with the measured voltage:

| Three-phase fault | Constant setpoint | Lower setpoint |
|---|---|---|
| 5 kW | recovers up to 0.4 s, lost at 0.5 s | recovers after 3 s, the longest fault tested |
| 10 kW | lost at 0.1 s, the shortest fault tested | recovers after 0.5 s, lost at 1 s |

![Three-phase short circuit with a constant and with a lower setpoint](sources/report/fig6_p0.png)

## Status

- [x] Droop control, power filter and virtual resistance
- [x] Current limiter, tested with three-phase, two-phase and single-phase faults
- [x] Pre-synchronisation before connecting to the grid
- [x] Lower power setpoint during a fault, to keep synchronism
- [ ] Optimisation of the filter and control parameters
- [ ] Comparison with a virtual synchronous machine and other methods such as LQR

**Known limits:** unstable on a very strong grid (line of 0.25 mH), long faults at full power, and overload if the grid frequency stays far from 50 Hz.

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
| [`gfm_report_v6.docx`](gfm_report_v6.docx) | **full report**: equations with demonstrations, PLECS model, results |
| [`gfm.plecs`](gfm.plecs) | grid-forming model, PLECS Standalone 4.9. The tests (fault, local load, angle and frequency of the grid) are chosen in the initialization commands |
| [`limit.py`](sources/report/limit.py) | current limiting during a short circuit (0.5 Ω by default) and a voltage dip |
| [`start.py`](sources/report/start.py) | effect of the starting angle on synchronisation |
| [`eig.py`](sources/report/eig.py) | stability of the grid-forming inverter (eigenvalues) |
| [`sim.py`](sources/report/sim.py) | load step, power step, and comparison with grid-following |
| [`gfl_report.docx`](gfl_report.docx), [`gfl.plecs`](gfl.plecs) | the grid-following inverter, studied first as a reference |

To run the Python simulations:

```
pip install numpy scipy numba matplotlib
cd sources/report
python limit.py
```
