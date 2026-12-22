#pragma once

#include "Material.h"

/**
 * 3D slab version of the Kobayashi snow anisotropy material.
 *
 * This computes the interface orientation angle from the x-y projection
 * of grad(op), so it allows the built-in snow model to run on a 3D mesh.
 *
 * This is not a full theta/psi 3D snow anisotropy. It is a 2D snowflake
 * anisotropy extruded into 3D.
 */
class InterfaceOrientationMaterial3DXY : public Material
{
public:
  static InputParameters validParams();

  InterfaceOrientationMaterial3DXY(const InputParameters & parameters);

protected:
  virtual void computeQpProperties() override;

private:
  Real _delta;
  unsigned int _j;
  Real _theta0;
  Real _eps_bar;

  MaterialProperty<Real> & _eps;
  MaterialProperty<Real> & _deps;
  MaterialProperty<RealGradient> & _depsdgrad_op;
  MaterialProperty<RealGradient> & _ddepsdgrad_op;

  const VariableGradient & _grad_op;
};
