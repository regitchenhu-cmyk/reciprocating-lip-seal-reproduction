# Seal modelling reproducibility

## Reciprocating lip seals under intermittent inlet oil supply

[Download the Part C reproduction package](part-c-reproduction.zip).
It contains the Python scripts, published measurement transcriptions, inlet
histories and pinned dependencies for the numerical study of film depletion.
The workflow reconstructs the directional film thickness and regenerates six
figures and the numerical inputs for three tables.

Extract the archive, open the extracted directory and run with Python 3.14.

```sh
python -m pip install -r requirements.txt
python -B reproduce.py --out results
```

The package README documents the output files and the origin of the
benchmark measurements.

## Multiphysics phase-field model for composite-seal leakage

This repository contains the minimum MATLAB source set for the bonded-interface
(Plan A) calculations reported in the composite glyd-ring manuscript. Its
layout follows the authors' earlier source-only reproducibility release: core
finite-element classes, canonical drivers, and documentation are included;
generated results and submission documents are not.

### Included

- `run_seal_study.m`: one entry point for the public workflows.
- `main_seal.m`: coupled mechanics, diffusion, aging, fatigue, phase-field
  degradation, contact penalty, and leakage post-processing solver.
- Four principal drivers: baseline comparison, PTFE-thickness sweep,
  squeeze-ratio sweep, and pressure-temperature envelope.
- `run_PES_required_controls.m`: extended failure, fixed-NBR-thickness,
  long-aging, constitutive, mesh, time-step, parameter, and barrier controls.
- `run_diffusion_benchmark.m`: finite-slab diffusion verification.
- The finite-element infrastructure, material models, and element functions
  required by these drivers.

Generated result folders, frozen `.mat`/`.csv` files, manuscript files,
reviewer responses, Python artwork scripts, and the exploratory two-body
contact extension are intentionally excluded.

### Requirements

- MATLAB R2024b or a compatible recent release.
- Parallel Computing Toolbox is optional. The quick test runs without a pool.

### Quick verification

Open MATLAB in this repository and run:

```matlab
summary = run_seal_study("quick");
```

This executes three coarse four-step cases and writes
`outputs/matlab_smoke/minimal_reproduction_summary.csv`. It verifies the
solver paths only; it does not reproduce manuscript lifetimes.

### Principal studies

Run one study at a time:

```matlab
run_seal_study("baseline");
run_seal_study("thickness");
run_seal_study("squeeze");
run_seal_study("envelope");
```

To launch the four studies sequentially, use:

```matlab
results = run_seal_study("manuscript");
```

The drivers create their own result folders, summary tables, and MATLAB
figures. Reviewer-requested numerical controls can be run with:

```matlab
controls = run_seal_study("controls");
```

Because the full sweeps are computationally expensive, no generated outputs
are committed. Parameters can be reduced through each driver's documented
arguments for local testing.

### Interpretation boundary

Reported failure times are model-predicted equivalent lifetimes obtained with
literature-informed effective parameters. The model has not been calibrated
against a dedicated seal-leakage experiment and must not be used for
certification or absolute service-life qualification. The public code uses an
ideal bonded PTFE-NBR interface; preferential interfacial permeation,
debonding, and high-pressure extrusion are outside this release.

### License

The source code is released under the MIT License. See `LICENSE`.
