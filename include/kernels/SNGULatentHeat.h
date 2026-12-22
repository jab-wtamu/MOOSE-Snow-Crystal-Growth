#pragma once

#include "Kernel.h"

class SNGULatentHeat : public Kernel
{
public:
  static InputParameters validParams();

  SNGULatentHeat(const InputParameters & parameters);

protected:
  virtual Real computeQpResidual() override;
  virtual Real computeQpJacobian() override;
  virtual Real computeQpOffDiagJacobian(unsigned int jvar) override;

private:
  const Real _Lsat;

  const MaterialProperty<Real> & _A2;
  const MaterialProperty<Real> & _B;

  const unsigned int _xi1_var;
  const VariableValue & _xi1;
};
