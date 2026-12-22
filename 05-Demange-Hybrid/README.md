# Demange hybrid derivatives

[Overview](../README.md) · [Installation](../INSTALL.md) · [Comparison guide](../docs/Implementation-Comparison.md)

The hybrid material combines tabulated angular limits with analytic derivatives. Near switches, `deriv_angle_tol` controls the fallback to finite differences and `fd_step` sets the perturbation size. Both are 1e-6 here.

| Input | Base mesh | Configuration |
| --- | --- | --- |
| [demange_hybrid.i](demange_hybrid.i) | 30 × 60 × 80 | End time 0.05 |

## First step

Run from the repository root after building the module. Remove the step override to use the full time horizon.

```bash
bash scripts/run.sh 05-Demange-Hybrid/demange_hybrid.i Executioner/num_steps=1
```
