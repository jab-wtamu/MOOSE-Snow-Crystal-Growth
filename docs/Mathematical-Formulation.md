# Three-field formulation

[Overview](../README.md) · [Angular model](Anisotropy-Models.md)

The Demange cases use $\phi$ for the phase field, $u$ for reduced supersaturation and $\xi$ (input name `xi1`) for the auxiliary field. These equations describe the supplied kernels in model units. The stock and slab cases instead evolve `w` and `T`.

Define $g=\nabla\phi$, $n=-g/(|g|+r)$ with $r=10^{-10}$, $H=\mathrm{diag}(1,1,\Gamma)$ and $B=|Hn|$. The stored coefficient `sng_A2` is $a=A(n)^2+10^{-8}$. The material tensors are

$$
D=\widetilde D(1-\phi)H^2,\qquad K=\tfrac12 a H^2.
$$

For a scalar finite-element test function $v$, write $(f,v)$ for the domain integral of their product or dot product. The residuals with natural boundary terms set to zero are

$$
R_\phi=(a\partial_t\phi-\xi,v),
$$

$$
R_u=(\partial_tu+\tfrac{L_{sat}}{2}B\xi/a,v)+(D\nabla u,\nabla v),
$$

$$
R_\xi=(\xi-\phi+\phi^3-\lambda B(1-\phi^2)^2u,v)+(K\nabla\phi+F_A,\nabla v).
$$

Here $F_A=\tfrac12 |g|^2 H\nabla_g(A^2)$ uses regularized angular derivatives. The flux uses one factor of $H$ while the tensor $K$ uses two. The inputs set $\Gamma=0.5$, $\lambda=3$ and $\widetilde D=1.8801$.

## Initialization

The phase field starts from an oblate diffuse seed centered at $(50,150,150)$ with in-plane scale 15 and axial scale 4. The initial auxiliary field is zero. The domain spans $100\times300\times300$ in model coordinates.

## Source map

| Contribution | Implementation |
| --- | --- |
| Phase time derivative | [SNGPhiTime](../src/kernels/SNGPhiTime.C) |
| Latent coupling | [SNGULatentHeat](../src/kernels/SNGULatentHeat.C) |
| Local polynomial and coupling | [SNGXiLocalSource](../src/kernels/SNGXiLocalSource.C) |
| Orientation flux | [SNGAnisotropyFlux](../src/kernels/SNGAnisotropyFlux.C) |

The inputs combine these four objects with MOOSE time, diffusion, reaction and coupled-force kernels.
