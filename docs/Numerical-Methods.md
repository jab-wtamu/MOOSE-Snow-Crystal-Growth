# Numerical methods

[Overview](../README.md) · [Comparison guide](Implementation-Comparison.md)

All presets use transient BDF2 integration. The stock and slab inputs use iteration-based adaptive time stepping and spatial adaptivity on the two fields. Their listed element counts precede uniform refinement and adaptive changes.

The three-field cases use first-order Lagrange elements on HEX8 meshes. The nominal time increment is 0.0002. Solver cutbacks may increase the number of accepted steps. A time-step output interval therefore need not correspond to a uniform interval in model time.

## Nonlinear solve

**PJFNK** uses Jacobian-free products to represent the action of the nonlinear residual derivative. The assembled matrix serves as a preconditioner. Use this method as the reference for the three-field inputs.

**NEWTON** uses the assembled Jacobian. The [anisotropy flux kernel](../src/kernels/SNGAnisotropyFlux.C) returns zero for its derivative with respect to the phase field even though the flux depends on the phase gradient. Other kernels also hold material coefficients fixed during parts of the linearization. The assembled matrix is approximate. Treat the Newton input as experimental and examine nonlinear residuals and time-step cuts.

## Practical checks

1. Run `bash scripts/run.sh --check-all` after building.
2. Limit the first solve to one step with `Executioner/num_steps=1`.
3. Compare accepted times, residual tolerances and field extrema before increasing the time horizon.
4. Refine the mesh and reduce the time step independently to separate spatial and temporal effects.
