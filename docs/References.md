# References and provenance

[Overview](../README.md)

- G. Demange, H. Zapolsky, R. Patte and M. Brunel (2017). [A phase field model for snow crystal growth in three dimensions](https://doi.org/10.1038/s41524-017-0015-1). *npj Computational Materials* **3**, 15. Physical background for the three-dimensional model. See [the implemented equations](Mathematical-Formulation.md) for the discrete formulation used here.
- [MOOSE Phase Field module](https://mooseframework.inl.gov/modules/phase_field/). Framework, finite-element kernels and materials.
- [Upstream snow example](https://github.com/idaholab/moose/blob/1b8439a7978ecc4ccd188bad4ab2866c91fd350d/modules/phase_field/examples/anisotropic_interfaces/snow.i). The 2D input is the stock example from the recorded MOOSE checkout. The 3D slab inputs adapt that example. See the upstream [copyright](https://github.com/idaholab/moose/blob/1b8439a7978ecc4ccd188bad4ab2866c91fd350d/COPYRIGHT) and [license](https://github.com/idaholab/moose/blob/1b8439a7978ecc4ccd188bad4ab2866c91fd350d/LICENSE) for MOOSE material.
- [PRISMS-PF](https://github.com/prisms-center/phaseField). Background for the snow-growth conversion and angular lookup tables. The supplied C++ objects build inside MOOSE.

For a reproducible citation, include the software revision, the MOOSE revision, the input filename and any command-line overrides. See [CITATION.cff](../CITATION.cff) for software metadata.
