#include "SNGULatentHeat.h"

registerMooseObject("PhaseFieldApp", SNGULatentHeat);

InputParameters
SNGULatentHeat::validParams()
{
  InputParameters params = Kernel::validParams();
  params.addClassDescription("Latent-heat/supersaturation coupling term for the raw SNG u equation.");
  params.addRequiredCoupledVar("xi1", "Auxiliary RHS variable for phi equation.");
  params.addParam<Real>("Lsat", 1.0, "Latent heat coefficient.");
  params.addParam<MaterialPropertyName>("A2_name", "sng_A2", "Material property A(n)^2.");
  params.addParam<MaterialPropertyName>("B_name", "sng_B", "Material property B(n).");
  return params;
}

SNGULatentHeat::SNGULatentHeat(const InputParameters & parameters)
  : Kernel(parameters),
    _Lsat(getParam<Real>("Lsat")),
    _A2(getMaterialProperty<Real>("A2_name")),
    _B(getMaterialProperty<Real>("B_name")),
    _xi1_var(coupled("xi1")),
    _xi1(coupledValue("xi1"))
{
}

Real
SNGULatentHeat::computeQpResidual()
{
  const Real coef = 0.5 * _Lsat * _B[_qp] / _A2[_qp];
  return coef * _xi1[_qp] * _test[_i][_qp];
}

Real
SNGULatentHeat::computeQpJacobian()
{
  return 0.0;
}

Real
SNGULatentHeat::computeQpOffDiagJacobian(unsigned int jvar)
{
  if (jvar == _xi1_var)
  {
    const Real coef = 0.5 * _Lsat * _B[_qp] / _A2[_qp];
    return coef * _phi[_j][_qp] * _test[_i][_qp];
  }

  return 0.0;
}
