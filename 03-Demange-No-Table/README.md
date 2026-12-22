# Demange direct evaluation

[Overview](../README.md) · [Installation](../INSTALL.md) · [Comparison guide](../docs/Implementation-Comparison.md)

The material computes angular limits directly. Both inputs start with the same diffuse seed and supersaturation. The longer case starts from the initial condition and requires no previous state.

| Input | Base mesh | Configuration |
| --- | --- | --- |
| [demange_direct.i](demange_direct.i) | 20 × 40 × 40 | End time 0.01 |
| [demange_direct_extended.i](demange_direct_extended.i) | 20 × 40 × 40 | End time 0.1 |

## First step

Run from the repository root after building the module. Remove the step override to use the full time horizon.

```bash
bash scripts/run.sh 03-Demange-No-Table/demange_direct.i Executioner/num_steps=1
```
