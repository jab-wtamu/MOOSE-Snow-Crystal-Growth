#include "SNGPhiTime.h"

registerMooseObject("PhaseFieldApp", SNGPhiTime);

InputParameters
SNGPhiTime::validParams()
{
  InputParameters params = TimeKernel::validParams();
  params.addClassDescription("SNG phase-field time derivative kernel: A2 * dphi/dt.");
  params.addParam<MaterialPropertyName>("A2_name", "sng_A2", "Material property for A(n)^2.");
  return params;
}

SNGPhiTime::SNGPhiTime(const InputParameters & parameters)
  : TimeKernel(parameters),
    _A2(getMaterialProperty<Real>("A2_name"))
{
}

Real
SNGPhiTime::computeQpResidual()
{
  return _test[_i][_qp] * _A2[_qp] * _u_dot[_qp];
}

Real
SNGPhiTime::computeQpJacobian()
{
  return _test[_i][_qp] * _A2[_qp] * _phi[_j][_qp] * _du_dot_du[_qp];
}
