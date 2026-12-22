#include "SNGAnisotropyFlux.h"

registerMooseObject("PhaseFieldApp", SNGAnisotropyFlux);

InputParameters
SNGAnisotropyFlux::validParams()
{
  InputParameters params = Kernel::validParams();

  params.addClassDescription(
      "Adds the missing SNG Equation 1 anisotropy flux "
      "0.5 Gamma^T |grad(phi)|^2 "
      "partial(A^2)/partial(grad(phi)) "
      "to the xi1 weak residual.");

  params.addRequiredCoupledVar(
      "phi",
      "Phase-field variable on which the anisotropy flux depends.");

  params.addParam<MaterialPropertyName>(
      "flux_name",
      "sng_anisotropy_flux",
      "Name of the missing anisotropy vector material property.");

  return params;
}

SNGAnisotropyFlux::SNGAnisotropyFlux(
    const InputParameters & parameters)
  : Kernel(parameters),

    _anisotropy_flux(
        getMaterialProperty<RealVectorValue>(
            getParam<MaterialPropertyName>("flux_name"))),

    _phi_var(coupled("phi"))
{
}

Real
SNGAnisotropyFlux::computeQpResidual()
{
  /*
   * Strong residual contribution:
   *
   * -div(F_A)
   *
   * Weak residual contribution:
   *
   * +grad(test) dot F_A
   */
  return _grad_test[_i][_qp] *
         _anisotropy_flux[_qp];
}

Real
SNGAnisotropyFlux::computeQpJacobian()
{
  /*
   * This residual does not depend directly on xi1,
   * which is the Kernel variable.
   */
  return 0.0;
}

Real
SNGAnisotropyFlux::computeQpOffDiagJacobian(
    unsigned int jvar)
{
  /*
   * The residual depends nonlinearly on grad(phi).
   *
   * The full analytic off-diagonal Jacobian is not yet
   * implemented here. PJFNK can still evaluate the nonlinear
   * residual using Jacobian-free matrix-vector products.
   */
  if (jvar == _phi_var)
    return 0.0;

  return 0.0;
}
