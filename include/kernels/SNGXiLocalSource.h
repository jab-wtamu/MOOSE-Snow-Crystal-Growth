#pragma once

#include "Kernel.h"

class SNGXiLocalSource : public Kernel
{
public:
  static InputParameters validParams();

  SNGXiLocalSource(const InputParameters & parameters);

protected:
  virtual Real computeQpResidual() override;
  virtual Real computeQpJacobian() override;
  virtual Real computeQpOffDiagJacobian(unsigned int jvar) override;

private:
  const Real _lambda;

  const MaterialProperty<Real> & _B;

  const unsigned int _phi_var;
  const unsigned int _u_var;

  const VariableValue & _phi_coupled;
  const VariableValue & _u_coupled;
};
