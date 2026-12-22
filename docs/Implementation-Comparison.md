# Comparing implementations

[Overview](../README.md) · [Numerical methods](Numerical-Methods.md)

| Preset | Base elements | Initial u | Lsat | In-plane amplitude | End time |
| --- | --- | ---: | ---: | ---: | ---: |
| Direct | 20 × 40 × 40 | 0.7 | 1.0 | 0.2 | 0.01 or 0.1 |
| Table | 30 × 60 × 80 | 0.8 | 1.6 | 0.1 | 0.5 or 100 |
| Hybrid | 30 × 60 × 80 | 0.8 | 1.6 | 0.1 | 0.05 |
| Newton | 30 × 60 × 80 | 0.8 | 1.6 | 0.1 | 0.02 |

**Derivative evaluation.** Use the standard table and hybrid cases with identical end time and output cadence. Keep the same process count and hardware.

```bash
bash scripts/run.sh 04-Demange-Lookup-Table/demange_table.i Executioner/end_time=0.05 Outputs/time_step_interval=50 Outputs/checkpoint=false
bash scripts/run.sh 05-Demange-Hybrid/demange_hybrid.i
```

**Nonlinear solver.** Run the Newton input twice, once with `Executioner/solve_type=PJFNK` and once unchanged. This holds the material, mesh, output cadence and time horizon fixed.

**Direct versus tabulated angles.** Match the mesh, initial supersaturation, latent coupling, anisotropy amplitudes, tolerances and time horizon first. Measure setup separately from time stepping because table generation incurs a startup cost. Run each case in a separate process.

**Seed geometry.** Use the refined slab and spherical-seed variants together. Both have the same domain and base element counts. Compare the thin slab separately since its thickness and axial element count also change.
