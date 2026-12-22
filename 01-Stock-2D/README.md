# Stock 2D snow

[Overview](../README.md) · [Installation](../INSTALL.md) · [Comparison guide](../docs/Implementation-Comparison.md)

The upstream MOOSE example couples the order parameter `w` to temperature `T` on a 9 × 9 domain. Start here to check Phase Field, adaptive refinement and PETSc with hypre. This case uses built-in objects only.

| Input | Base mesh | Configuration |
| --- | --- | --- |
| [snow.i](snow.i) | 14 × 14 | Planar circular seed |

## First step

Run from the repository root after building the module. Remove the step override to use the full time horizon.

```bash
bash scripts/run.sh 01-Stock-2D/snow.i Executioner/num_steps=1
```
