# UGRP Hydrocarbons — physics-first fuel-blend property prediction

Predict flash point, viscosity, density, freezing point, heat of combustion and smoke point of a hydrocarbon blend from its
composition, with a measured error margin on every number and an honest "no skill" label wherever a model does not beat a constant.
Full explanation: `docs/GUIDE.md`. Methodology: `Fuel_Blend_Methodology.pdf`. Latest changed values: `docs/CURRENT_NUMBERS.md`. All paper numbers: `docs/RESULTS_FOR_PAPER.md` (generated from `docs/final_numbers_v5.md` blends, `_v7` pure compounds, `_v8`, `_v9`, `_v10`). Current methods: `docs/methodology_v7.md`. Doc index: `docs/README.md`.

<p align="center">
  <img src="results/v5/final/figures/a_flash_parity_t2.png" alt="Flash point parity plot on 70 real T2 fuels, MAE 2.20 C" width="460" />
</p>
<p align="center"><em>Flash point on 70 real fuels: predicted vs measured, with the applied 2.21 °C one-sided margin.</em></p>

<p align="center">
  <img src="results/v5/final/figures/e_ml_before_after.png" alt="Physics baseline vs learned pair correction for viscosity and density" width="820" />
</p>
<p align="center"><em>Learned pair corrections vs physics baselines (viscosity, density): kept only where they pass the pre-declared gate.</em></p>

<p align="center">
  <img src="results/v5/final/figures/f_design_headroom.png" alt="Inverse design headroom against flash and freezing limits" width="820" />
</p>
<p align="center"><em>Inverse-design candidates: headroom against the flash and freezing limits (model-only certification).</em></p>

## Quick start (Windows, venv python)

```powershell
.venv\Scripts\python.exe -m pip install -r requirements.txt
.venv\Scripts\python.exe scripts/v5/base/reproduce_base.py        # rebuild scoreboard + BASE tests + hash check (minutes)
.venv\Scripts\python.exe -m pytest -q                              # full test suite (long)
```

Predict a blend (SMILES or InChIKey, mass fractions):

```python
from fuelblend.api.predict_route import predict_fuel          # run with PYTHONPATH=src
r = predict_fuel([("CCCCCCCCCCCC", .45), ("CCCCCCCCCCCCCC", .20), ("Cc1ccccc1", .15), ("CC1CCCCC1C", .20)], T_K=288.15, fuel_type="jet")
r["flash_point_C"]["value"], r["flash_point_C"]["method"], r["flash_point_C"]["in_domain"]
```

## Where things are

| Folder | What is in it |
|---|---|
| `src/fuelblend/baselines/` | the physics: Le Chatelier flash (`flash.py`), freezing, heat of combustion, smoke, D86, cetane, octane |
| `src/fuelblend/mixture/common.py` | ideal-volume density, Refutas viscosity, pure-property lookup |
| `src/fuelblend/eval/composition_route.py` | the **designated scoring route**: how a composition becomes every property |
| `src/fuelblend/ml/` | the learned corrections: pair viscosity, pair excess volume (kept); ML smoke/YSI (failed gate) |
| `src/fuelblend/uq/conformal.py` | the error margins (group-level conformal, one-sided) |
| `src/fuelblend/api/` | `predict_route.py` (`predict_fuel`) and `predict_blend.py` (`predict`) — the public entry points |
| `src/fuelblend/design/` | inverse design on the composition simplex (`engine_v4.py`, `library_route.py`) |
| `src/fuelblend/data/`, `splits/`, `features/` | loaders for each source, split definitions, descriptors |
| `scripts/v5/base/` | reproduces the frozen scoreboard (`reproduce_base.py`) and every `delta_*` experiment |
| `scripts/v5/run_design_userpool_v5.py`, `run_jet_designs_v5.py` | inverse design runs |
| `scripts/v4/` | earlier evidence pipeline that v5 builds on (kept because `src/` and tests use it) |
| `results/v5/BASE/` | frozen v5 evidence, one folder per experiment, protected by `SHA256SUMS_v5_base.txt` |
| `results/v4`, `results/t*`, `results/pairwise` | earlier results still read by code/tests |
| `data/`, `models/v5/` | unified measurements (`data/unified/`, v5), v9 additions (`data/unified_v9/`, gitignored, rebuild with `scripts/v9/build_unified_v9.py`), real-fuel tables, trained pair models |
| `scripts/v7` to `scripts/v10`, `scripts/paper/` | pure-compound and blend experiments, data acquisition, `build_paper_numbers.py` |
| `manuscript/` | LaTeX paper sources (`main.tex`, `references.bib`, `figures/`) |
| `docs/` | `README.md` (index), `RESULTS_FOR_PAPER.md`, `PROJECT_HANDOFF.md`, `GUIDE.md`, `methodology_v7.md`, `claims_register.md`, negative-results files |
| `tests/` | pytest suites (`test_base_*` guard the frozen scoreboard) |

## Status in one paragraph

Physics baselines are the backbone; two learned corrections (viscosity pair model, excess-volume pair model) passed pre-declared gates
and are used inside their domain. Freezing, smoke and diesel models show no skill over a constant on real fuels and are labelled so.
Inverse design returns 16 blends; 3 pass the certification test **under the model only** (no laboratory validation was done).
Failed approaches (neural mixture encoders, GNN flash activity, GCxGC models, ML YSI, ML DCN, ML-filled constants, v9 and v10 data acquisition for real-fuel freezing) are kept on purpose; see `docs/v5_negative_results.md` and `docs/v6_negative_results.md`. Pure-compound models (v7) are deployed in `predict_pure` with dev-CV (optimistic) errors.

The full pre-simplification repository is the git tag `v5-full-2026-11-16`.
