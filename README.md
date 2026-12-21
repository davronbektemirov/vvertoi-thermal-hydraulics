# Thermal-hydraulic design of a VVER-TOI core

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/davronbektemirov/vvertoi-thermal-hydraulics/blob/main/lecture.ipynb)

One-hour notebook lecture (Scientific Programming for Physics, final assignment, Route A). It rebuilds, in Python, the
thermophysical calculation of the course project *Design of a nuclear power unit with VVER-TOI reactor*: turbine-cycle
efficiency, hot-channel temperatures from the power shape, surface boiling, margin to DNB, pressure drop and pumping
power. Each result is compared with the number printed in the report; discrepancies are quantified and explained.

## How to run
- **Colab:** click the badge, then *Runtime -> Run all* (about 20 s). The first code cell clones this repository and installs `requirements.txt`.
- **Locally:** `pip install -r requirements.txt && jupyter lab lecture.ipynb`; tests: `python -m pytest -q tests`.
- Backup without Python: open `lecture_executed.html`.

## Layout
`lecture.ipynb` (outputs cleared) · `lecture_executed.html` · `src/vvertoi_th/` (parameters, cycle, core, dnb, hydraulics, pipeline) · `tests/` · `requirements.txt` (ranges, Colab-safe) · `requirements-lock.txt` (exact reference versions) · `REFLECTION.md`.
No external data: all inputs are the tables of the report, stored in `src/vvertoi_th/params.py`.

## Sources
- D. T. Temirov, *Design of a nuclear power unit with VVER-TOI reactor*, course project, MEPhI Tashkent branch, 2025 (thermal consultant Yu. A. Maslov): all inputs and the reference results.
- Correlations as cited in that report: Petukhov-Kirillov and Dittus-Boelter (heat transfer), Bezrukov (critical heat flux).
- Water/steam properties: IAPWS-IF97 through the `iapws` package (LGPL-3.0).

## Licence
Code: MIT (`LICENSE`). Report data and figures belong to the report's author. `iapws` is LGPL-3.0, used unmodified.

## AI-assistant declaration
Claude (Anthropic) was used to read the report, write the Python package, the tests and the notebook, and to draft this README and `REFLECTION.md`. All sections of the notebook were produced with this assistance; the author reviews and presents them.

## Prepared answers (Q&A)
- **Why a cosine?** Bare homogeneous reactor solution; real shapes are flatter, which is why `K_z` is an input and `H_eff` is extrapolated from it.
- **Why average two Nusselt correlations?** The report does; both agree within about 4 %, and the Petukhov-Kirillov range is slightly exceeded at this Reynolds number.
- **What does a temperature-dependent UO2 conductivity change?** Conductivity falls with temperature, so the centre temperature rises; the constant value used here is optimistic.
- **Why does the corrected model have more boiling?** Higher coolant temperature in the hot channel (energy balance, check 2 of the notebook).
