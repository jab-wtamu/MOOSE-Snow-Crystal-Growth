# MOOSE Snow Crystal Growth

Explore how seed geometry, interface anisotropy and nonlinear solver choice affect phase-field models of snow crystal growth. This collection contains eleven input files and eight C++ extensions to the MOOSE Phase Field module.

**Start with [Stock 2D](01-Stock-2D/)** to check your MOOSE environment. For the three-field model, begin with [Demange direct](03-Demange-No-Table/). Its shorter input has the smallest mesh and earliest end time in that family.

## Choose a model

| Case | What changes | Inputs |
| --- | --- | ---: |
| [01 · Stock 2D](01-Stock-2D/) | Upstream Kobayashi example with adaptive refinement | 1 |
| [02 · Modified 3D](02-Modified-3D/) | Slab thickness, seed shape and mesh with XY orientation | 4 |
| [03 · Demange direct](03-Demange-No-Table/) | Missing orientations calculated directly | 2 |
| [04 · Demange lookup table](04-Demange-Lookup-Table/) | Interpolated angular limits and finite differences | 2 |
| [05 · Demange hybrid](05-Demange-Hybrid/) | Analytic angular derivatives with a finite-difference fallback | 1 |
| [06 · Newton solver](06-Newton-Solver/) | Experimental assembled solver with an approximate Jacobian | 1 |

## Quick start

Follow the [installation guide](INSTALL.md) to prepare a dedicated MOOSE checkout. From the root of this repository, run

```bash
export MOOSE_DIR="$HOME/src/moose"
bash scripts/build.sh
bash scripts/run.sh --list
bash scripts/run.sh --check-all
bash scripts/run.sh 01-Stock-2D/snow.i Executioner/num_steps=1
```

The launcher runs one process and creates a fresh directory under `runs/` for each simulation. Omit the step limit to use the input's full time horizon. The extended lookup-table case requests 500,000 nominal steps before any time-step reductions.

## Read the implementation

- [Equations and field definitions](docs/Mathematical-Formulation.md)
- [Orientation and regularization](docs/Anisotropy-Models.md)
- [Time integration and linearization](docs/Numerical-Methods.md)
- [How to compare configurations](docs/Implementation-Comparison.md)
- [References and source attribution](docs/References.md)

The [kernels](src/kernels/) assemble the coupled residuals. The [materials](src/materials/) evaluate orientation-dependent coefficients. Their declarations live in [include](include/).

The inputs define numerical experiments. Check mesh and time-step sensitivity before interpreting a crystal shape. Several presets differ in both physics and resolution, so their default runtimes cannot isolate the cost of a single algorithm.
