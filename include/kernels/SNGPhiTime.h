#pragma once

#include "TimeKernel.h"

class SNGPhiTime : public TimeKernel
{
public:
  static InputParameters validParams();

  SNGPhiTime(const InputParameters & parameters);

protected:
  virtual Real computeQpResidual() override;
  virtual Real computeQpJacobian() override;

private:
  const MaterialProperty<Real> & _A2;
};
