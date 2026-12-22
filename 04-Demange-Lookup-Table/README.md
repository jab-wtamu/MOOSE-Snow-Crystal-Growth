# Demange lookup table

[Overview](../README.md) · [Installation](../INSTALL.md) · [Comparison guide](../docs/Implementation-Comparison.md)

The material builds two angular tables during initialization. Centered differences estimate angular derivatives. Use the shorter horizon first. The extended preset is computationally demanding and uses a larger output interval.

| Input | Base mesh | Configuration |
| --- | --- | --- |
| [demange_table.i](demange_table.i) | 30 × 60 × 80 | End time 0.5 |
| [demange_table_extended.i](demange_table_extended.i) | 30 × 60 × 80 | End time 100 |

## First step

Run from the repository root after building the module. Remove the step override to use the full time horizon.

```bash
bash scripts/run.sh 04-Demange-Lookup-Table/demange_table.i Executioner/num_steps=1
```
