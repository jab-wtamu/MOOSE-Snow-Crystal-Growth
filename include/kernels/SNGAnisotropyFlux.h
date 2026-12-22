#pragma once

#include "Kernel.h"

class SNGAnisotropyFlux : public Kernel
{
public:
  static InputParameters validParams();

  SNGAnisotropyFlux(const InputParameters & parameters);

protected:
  virtual Real computeQpResidual() override;

  virtual Real computeQpJacobian() override;

  virtual Real computeQpOffDiagJacobian(
      unsigned int jvar) override;

  const MaterialProperty<RealVectorValue> & _anisotropy_flux;

  const unsigned int _phi_var;
};
