# Newton solver experiment

[Overview](../README.md) · [Installation](../INSTALL.md) · [Comparison guide](../docs/Implementation-Comparison.md)

This case pairs the lookup-table material with `NEWTON`. The assembled Jacobian omits some material and gradient derivatives. Compare against a second run of the same input with `Executioner/solve_type=PJFNK`. Check convergence at every accepted time step.

| Input | Base mesh | Configuration |
| --- | --- | --- |
| [demange_newton.i](demange_newton.i) | 30 × 60 × 80 | End time 0.02 |

## First step

Run from the repository root after building the module. Remove the step override to use the full time horizon.

```bash
bash scripts/run.sh 06-Newton-Solver/demange_newton.i Executioner/num_steps=1
```
