#include "SNGXiLocalSource.h"

registerMooseObject("PhaseFieldApp", SNGXiLocalSource);

InputParameters
SNGXiLocalSource::validParams()
{
  InputParameters params = Kernel::validParams();
  params.addClassDescription("Local source term for the raw SNG xi1 equation.");
  params.addRequiredCoupledVar("phi", "Phase-field variable.");
  params.addRequiredCoupledVar("u", "Reduced supersaturation variable.");
  params.addParam<Real>("lambda", 3.0, "SNG coupling constant lambda.");
  params.addParam<MaterialPropertyName>("B_name", "sng_B", "Material property B(n).");
  return params;
}

SNGXiLocalSource::SNGXiLocalSource(const InputParameters & parameters)
  : Kernel(parameters),
    _lambda(getParam<Real>("lambda")),
    _B(getMaterialProperty<Real>("B_name")),
    _phi_var(coupled("phi")),
    _u_var(coupled("u")),
    _phi_coupled(coupledValue("phi")),
    _u_coupled(coupledValue("u"))
{
}

Real
SNGXiLocalSource::computeQpResidual()
{
  const Real phi = _phi_coupled[_qp];
  const Real u = _u_coupled[_qp];

  const Real minus_fprime = phi - phi * phi * phi;
  const Real gprime = (1.0 - phi * phi) * (1.0 - phi * phi);

  const Real local = minus_fprime + _lambda * _B[_qp] * gprime * u;

  return -local * _test[_i][_qp];
}

Real
SNGXiLocalSource::computeQpJacobian()
{
  return 0.0;
}

Real
SNGXiLocalSource::computeQpOffDiagJacobian(unsigned int jvar)
{
  const Real phi = _phi_coupled[_qp];
  const Real u = _u_coupled[_qp];

  const Real gprime = (1.0 - phi * phi) * (1.0 - phi * phi);
  const Real dgprime_dphi = -4.0 * phi * (1.0 - phi * phi);

  if (jvar == _phi_var)
  {
    const Real dlocal_dphi = 1.0 - 3.0 * phi * phi + _lambda * _B[_qp] * u * dgprime_dphi;
    return -dlocal_dphi * _phi[_j][_qp] * _test[_i][_qp];
  }

  if (jvar == _u_var)
  {
    const Real dlocal_du = _lambda * _B[_qp] * gprime;
    return -dlocal_du * _phi[_j][_qp] * _test[_i][_qp];
  }

  return 0.0;
}
