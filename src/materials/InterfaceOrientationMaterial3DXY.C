#include "InterfaceOrientationMaterial3DXY.h"

#include <cmath>

registerMooseObject("PhaseFieldApp", InterfaceOrientationMaterial3DXY);

InputParameters
InterfaceOrientationMaterial3DXY::validParams()
{
  InputParameters params = Material::validParams();
  params.addClassDescription("3D slab x-y projected interfacial anisotropy for the Kobayashi snow model.");
  params.addParam<Real>("anisotropy_strength", 0.04, "Strength of the anisotropy.");
  params.addParam<unsigned int>("mode_number", 6, "Mode number for anisotropy.");
  params.addParam<Real>("reference_angle", 90, "Reference angle in degrees.");
  params.addParam<Real>("eps_bar", 0.01, "Average value of the interface parameter epsilon.");
  params.addRequiredCoupledVar("op", "Order parameter defining the solid phase.");
  return params;
}

InterfaceOrientationMaterial3DXY::InterfaceOrientationMaterial3DXY(const InputParameters & parameters)
  : Material(parameters),
    _delta(getParam<Real>("anisotropy_strength")),
    _j(getParam<unsigned int>("mode_number")),
    _theta0(getParam<Real>("reference_angle")),
    _eps_bar(getParam<Real>("eps_bar")),
    _eps(declareProperty<Real>("eps")),
    _deps(declareProperty<Real>("deps")),
    _depsdgrad_op(declareProperty<RealGradient>("depsdgrad_op")),
    _ddepsdgrad_op(declareProperty<RealGradient>("ddepsdgrad_op")),
    _grad_op(coupledGradient("op"))
{
  if (_mesh.dimension() != 3)
    mooseError("InterfaceOrientationMaterial3DXY is intended for a 3D mesh.");
}

void
InterfaceOrientationMaterial3DXY::computeQpProperties()
{
  const Real tol = 1e-14;

  const Real gx = _grad_op[_qp](0);
  const Real gy = _grad_op[_qp](1);

  const Real r2 = gx * gx + gy * gy;

  Real angle = 0.0;
  RealGradient dangle_dgrad(0.0, 0.0, 0.0);

  if (r2 > tol)
  {
    angle = std::atan2(gy, gx);
    dangle_dgrad(0) = -gy / r2;
    dangle_dgrad(1) =  gx / r2;
    dangle_dgrad(2) =  0.0;
  }

  const Real pi = 3.1415926535897932384626433832795;
  const Real theta0_rad = _theta0 * pi / 180.0;
  const Real arg = _j * (angle - theta0_rad);

  _eps[_qp] = _eps_bar * (1.0 + _delta * std::cos(arg));
  _deps[_qp] = -_eps_bar * _delta * _j * std::sin(arg);

  const Real d2eps = -_eps_bar * _delta * _j * _j * std::cos(arg);

  _depsdgrad_op[_qp] = _deps[_qp] * dangle_dgrad;
  _ddepsdgrad_op[_qp] = d2eps * dangle_dgrad;
}
