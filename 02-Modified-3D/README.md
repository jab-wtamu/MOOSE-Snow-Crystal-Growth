# Modified 3D snow

[Overview](../README.md) · [Installation](../INSTALL.md) · [Comparison guide](../docs/Implementation-Comparison.md)

The custom orientation material measures the XY projection of the order-parameter gradient. The refined pair isolates the effect of `3D_spheres`. All four cases span 9 × 9 in the plane. The short slab has a single base element through its thickness before refinement.

| Input | Base mesh | Configuration |
| --- | --- | --- |
| [snow_3d_xy.i](snow_3d_xy.i) | 14 × 14 × 1 | Extruded seed, depth 0.4 |
| [snow_3d_refined.i](snow_3d_refined.i) | 20 × 20 × 6 | Extruded seed, depth 2 |
| [snow_3d_spherical_seed.i](snow_3d_spherical_seed.i) | 20 × 20 × 6 | Spherical seed, depth 2 |
| [snow_3d_thin_domain.i](snow_3d_thin_domain.i) | 20 × 20 × 4 | Spherical seed, depth 1.2 |

## First step

Run from the repository root after building the module. Remove the step override to use the full time horizon.

```bash
bash scripts/run.sh 02-Modified-3D/snow_3d_xy.i Executioner/num_steps=1
```
