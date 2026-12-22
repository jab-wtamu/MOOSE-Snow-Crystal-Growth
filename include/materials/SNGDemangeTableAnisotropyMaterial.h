#pragma once

#include "Material.h"

class SNGDemangeTableAnisotropyMaterial : public Material
{
public:
  static InputParameters validParams();

  SNGDemangeTableAnisotropyMaterial(const InputParameters & parameters);

protected:
  virtual void computeQpProperties() override;

  const Real _eps_xy;
  const Real _eps_z;
  const Real _Gamma;
  const Real _D_tilde;
  const Real _regval;
  const Real _fd_step;

  MaterialProperty<Real> & _A2;
  MaterialProperty<Real> & _B;

  MaterialProperty<RealTensorValue> & _D_u;
  MaterialProperty<RealTensorValue> & _K_phi;

  MaterialProperty<RealVectorValue> & _anisotropy_flux;

  const VariableValue & _phi;
  const VariableGradient & _grad_phi;
};
