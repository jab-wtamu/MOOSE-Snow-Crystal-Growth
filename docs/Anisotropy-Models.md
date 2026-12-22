# Orientation and regularization

[Overview](../README.md) · [Equations](Mathematical-Formulation.md)

## Projected orientation

[InterfaceOrientationMaterial3DXY](../src/materials/InterfaceOrientationMaterial3DXY.C) evaluates $\alpha=\operatorname{atan2}(w_y,w_x)$. For $w_x^2+w_y^2\leq10^{-14}$ it sets the angle and its gradient derivatives to zero. The interface coefficient is

$$
\epsilon=\bar\epsilon\left[1+\delta\cos\big(j(\alpha-\theta_0)\big)\right].
$$

The implementation converts the angular offset from degrees to radians. The phase field evolves in three dimensions while the in-plane angle alone sets the orientation coefficient.

## Three-dimensional orientation

The Demange materials measure azimuth $\theta$ and polar angle $\psi$ from the regularized normal. They map the angles into symmetry sectors and begin with

$$
A_{\mathrm{raw}}=1+\epsilon_{xy}\cos(6\theta)+\epsilon_z\cos(2\psi).
$$

The sixfold azimuthal and twofold polar terms have separate missing-orientation conditions. Read the branch selection in `evalRegularizedSnowA` before changing either amplitude.

| Material | Angular limits | Derivatives |
| --- | --- | --- |
| [Direct](../src/materials/SNGDemangeAnisotropyMaterial.C) | Solve for limiting angles during evaluation | Centered differences |
| [Table](../src/materials/SNGDemangeTableAnisotropyMaterial.C) | Two interpolated tables with 100,000 samples each | Centered differences |
| [Hybrid](../src/materials/SNGDemangeTableHybridAnisotropyMaterial.C) | Tabulated limits and local interpolation slopes | Analytic expressions away from switches, centered differences near kinks and for unsupported regimes |

Each table implementation caches its first parameter pair in process-local static storage. Use a fresh process for each anisotropy pair. Mixing amplitude pairs within one process can reuse an incompatible table. The hybrid fast path targets $\epsilon_{xy}=0.1$ and $\epsilon_z=0.05$.
