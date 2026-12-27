# Grid-following and grid-forming inverters

Simulation and comparison of two ways to control a 10 kW three-phase inverter connected to the grid, in PLECS and Python.

- **Grid-following (GFL):** a PLL measures the angle of the grid voltage, and the inverter injects a chosen current. It needs an existing grid.
- **Grid-forming (GFM):** the inverter creates its own voltage and frequency with droop control. It can supply a load alone.

Student project, Master PIE R2ER, CentraleSupélec, Université Paris-Saclay. Work in progress.

![Grid-forming power circuit in PLECS](sources/report/plecs_gfm_grid.png)

## Main results

**Loss of the grid with a 5 kW local load** (Python model). The grid-forming inverter keeps the voltage and takes over the whole load. The grid-following inverter loses its reference.

| 200 ms after the loss | Grid-following | Grid-forming |
|---|---|---|
| Load voltage | 162 V peak (50 %) | 325 V peak (100 %) |
| Frequency | 34 Hz and falling | 49.94 Hz |
| Power to the load | 1.25 kW | 5 kW |

![Loss of the grid](sources/report/fig_cmp_loss.png)

**Three-phase short circuit (0.25 Ω) on the grid-forming inverter, without a grid.** The current limiter reduces the current from about 580 A to 30 A, in PLECS and in Python.

![Short circuit with the current limiter in PLECS](sources/report/plecs_fault_lim.png)

*PLECS, top: phase voltages, bottom: output currents. The short pulse at the start is the discharge of the filter capacitor.*

## Control

| | Grid-following | Grid-forming |
|---|---|---|
| Angle | PLL | droop: ω = ω₀ − m<sub>p</sub>(P − P₀) |
| Controlled quantity | dq currents, PI controllers | voltage: E = E₀ − n<sub>q</sub>(Q − Q₀) |
| Additions | decoupling and voltage feedforward | virtual resistance for damping, current limiter |

![Grid-following control](gfl_block_diagram.png)

## Main parameters

| Element | Value |
|---|---|
| Grid | 230 V rms per phase, 50 Hz |
| Inverter | two-level, 10 kW, V<sub>dc</sub> = 700 V, PWM at 10 kHz |
| Filter | 1.684 mH, 0.053 Ω |
| Added for grid-forming | capacitor 10 µF with 4 Ω in series, line 5 mH and 0.157 Ω |

## Files

| File | Content |
|---|---|
| [`gfl_report.docx`](gfl_report.docx) | grid-following report: PLL, current control, results |
| [`gfm_report_v4.docx`](gfm_report_v4.docx) | grid-forming report: droop, damping, current limiter with demonstrations |
| [`gfl.plecs`](gfl.plecs), [`gfm.plecs`](gfm.plecs) | PLECS Standalone 4.9 models |
| [`sim.py`](sources/report/sim.py) | both inverters on the same circuit: load step, power step, frequency step, loss of the grid |
| [`limit.py`](sources/report/limit.py) | current limiting during a short circuit (0.5 Ω by default) and a voltage dip |
| [`start.py`](sources/report/start.py) | effect of the starting angle on synchronisation |
| [`eig.py`](sources/report/eig.py) | stability of the grid-forming inverter (eigenvalues) |

To run the Python simulations:

```
pip install numpy scipy numba matplotlib
cd sources/report
python sim.py
```

## Status

- [x] Grid-following inverter in PLECS
- [x] Grid-forming inverter in PLECS: droop control and virtual resistance
- [x] Current limiter, first version tested with a short circuit
- [ ] Short-circuit test of the latest version of the limiter
- [ ] Pre-synchronisation before connecting to the grid
- [ ] Lower power setpoint during a fault
- [ ] Optimisation of the filter and control parameters

**Known issue:** `gfm.plecs` starts 90° away from the grid angle, so the limiter saturates and the inverter does not synchronise. Until pre-synchronisation is added, set the phase of the `V_3ph` source to `pi/2`. This gives synchronisation in the Python model and is still to be confirmed in PLECS.
