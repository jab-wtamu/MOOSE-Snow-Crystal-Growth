#include "SNGDemangeTableAnisotropyMaterial.h"

#include <cmath>
#include <algorithm>
#include <vector>

registerMooseObject("PhaseFieldApp", SNGDemangeTableAnisotropyMaterial);

namespace SNGDemangeTableDetail
{
constexpr Real snow_pi = 3.14159265358979323846;

Real
mapThetaToPrincipalSector(const Real theta_raw)
{
  Real theta_local = std::remainder(theta_raw, snow_pi / 3.0);

  if (theta_local <= -snow_pi / 6.0)
    theta_local += snow_pi / 3.0;
  else if (theta_local > snow_pi / 6.0)
    theta_local -= snow_pi / 3.0;

  return theta_local;
}

Real
mapPsiToPrincipalSector(const Real psi_raw)
{
  Real psi_wrap = std::fmod(psi_raw, snow_pi);

  if (psi_wrap < 0.0)
    psi_wrap += snow_pi;

  return (psi_wrap <= snow_pi / 2.0) ? psi_wrap : (snow_pi - psi_wrap);
}

Real
rawSnowA(const Real theta_local,
         const Real psi_local,
         const Real eps_xy,
         const Real eps_z)
{
  return 1.0 + eps_xy * std::cos(6.0 * theta_local) +
         eps_z * std::cos(2.0 * psi_local);
}

constexpr unsigned int missing_angle_table_size = 100000;
constexpr Real missing_angle_eps_floor = 1.0e-14;

Real
clampValue(const Real value,
           const Real min_value,
           const Real max_value)
{
  if (value < min_value)
    return min_value;

  if (value > max_value)
    return max_value;

  return value;
}

Real
thetaRootFunction(const Real x,
                  const Real psi,
                  const Real eps_xy,
                  const Real eps_z)
{
  return eps_xy *
             (20.0 * x * x * x +
              24.0 * x * x -
              3.0 * x -
              6.0)
         -
         (1.0 + eps_z * std::cos(2.0 * psi));
}

Real
thetaRootDerivative(const Real x,
                    const Real eps_xy)
{
  return eps_xy *
         (60.0 * x * x +
          48.0 * x -
          3.0);
}

Real
solveThetaTableRoot(const Real psi,
                    const Real initial_guess,
                    const Real eps_xy,
                    const Real eps_z)
{
  if (std::abs(eps_xy) < missing_angle_eps_floor)
    return 2.0;

  Real left = -1.0;
  Real right = 1.0;

  Real f_left =
      thetaRootFunction(left, psi, eps_xy, eps_z);

  const Real f_right =
      thetaRootFunction(right, psi, eps_xy, eps_z);

  if (std::abs(f_left) < 1.0e-14)
    return left;

  if (std::abs(f_right) < 1.0e-14)
    return right;

  if (f_left * f_right > 0.0)
    return 2.0;

  Real x =
      clampValue(initial_guess, left, right);

  constexpr unsigned int max_iter = 100;
  constexpr Real tolerance = 1.0e-14;

  for (unsigned int iter = 0;
       iter < max_iter;
       ++iter)
  {
    const Real fx =
        thetaRootFunction(x, psi, eps_xy, eps_z);

    if (std::abs(fx) < tolerance)
      return x;

    if (f_left * fx <= 0.0)
      right = x;
    else
    {
      left = x;
      f_left = fx;
    }

    const Real dfx =
        thetaRootDerivative(x, eps_xy);

    Real x_new;

    if (std::abs(dfx) > 1.0e-14)
    {
      x_new = x - fx / dfx;

      if (!std::isfinite(x_new) ||
          x_new <= left ||
          x_new >= right)
        x_new = 0.5 * (left + right);
    }
    else
      x_new = 0.5 * (left + right);

    if (std::abs(x_new - x) < tolerance)
      return x_new;

    x = x_new;
  }

  return x;
}

Real
interpolateTable(const Real x_query,
                 const std::vector<Real> & x_table,
                 const std::vector<Real> & y_table)
{
  if (x_query <= x_table.front())
    return y_table.front();

  if (x_query >= x_table.back())
    return y_table.back();

  const auto upper =
      std::lower_bound(
          x_table.begin(),
          x_table.end(),
          x_query);

  const unsigned int i1 =
      static_cast<unsigned int>(
          upper - x_table.begin());

  const unsigned int i0 = i1 - 1;

  const Real x0 = x_table[i0];
  const Real x1 = x_table[i1];

  const Real y0 = y_table[i0];
  const Real y1 = y_table[i1];

  const Real weight =
      (x_query - x0) / (x1 - x0);

  return y0 +
         weight * (y1 - y0);
}

struct MissingOrientationTables
{
  std::vector<Real> theta_table;
  std::vector<Real> psi_m_table;

  std::vector<Real> psi_table;
  std::vector<Real> theta_m_table;

  MissingOrientationTables(const Real eps_xy,
                           const Real eps_z)
    : theta_table(missing_angle_table_size),
      psi_m_table(missing_angle_table_size, 0.0),
      psi_table(missing_angle_table_size),
      theta_m_table(missing_angle_table_size, 0.0)
  {
    // ========================================================
    // TABLE 1
    //
    // theta ---> psi_m
    //
    // Equivalent to PRISMS-PF phi_max_table.
    // ========================================================

    for (unsigned int i = 0;
         i < missing_angle_table_size;
         ++i)
    {
      const Real ratio =
          static_cast<Real>(i) /
          static_cast<Real>(
              missing_angle_table_size - 1);

      theta_table[i] =
          -snow_pi / 6.0 +
          ratio * (snow_pi / 3.0);

      if (std::abs(eps_z) >
          missing_angle_eps_floor)
      {
        const Real sol =
            (1.0 +
             eps_xy *
                 std::cos(
                     6.0 * theta_table[i])) /
                eps_z
            - 2.0;

        if (std::abs(sol) <= 1.0)
          psi_m_table[i] =
              0.5 *
              std::acos(
                  clampValue(
                      sol, -1.0, 1.0));
        else
          psi_m_table[i] = 0.0;
      }
      else
        psi_m_table[i] = 0.0;
    }

    // ========================================================
    // TABLE 2
    //
    // psi ---> theta_m
    //
    // Equivalent to PRISMS-PF theta_max_table.
    // ========================================================

    for (unsigned int i = 0;
         i < missing_angle_table_size;
         ++i)
    {
      const Real ratio =
          static_cast<Real>(i) /
          static_cast<Real>(
              missing_angle_table_size - 1);

      psi_table[i] =
          ratio * snow_pi;

      const Real psi =
          psi_table[i];

      if (std::abs(eps_xy) >
          missing_angle_eps_floor)
      {
        const Real root =
            solveThetaTableRoot(
                psi,
                snow_pi / 12.0,
                eps_xy,
                eps_z);

        if (std::abs(root) <= 1.0)
          theta_m_table[i] =
              0.5 *
              std::acos(
                  clampValue(
                      root, -1.0, 1.0));
        else
          theta_m_table[i] = 0.0;
      }
      else
        theta_m_table[i] = 0.0;
    }
  }

  Real
  lookupThetaM(const Real psi_query) const
  {
    return interpolateTable(
        psi_query,
        psi_table,
        theta_m_table);
  }

  Real
  lookupPsiM(const Real theta_query) const
  {
    return interpolateTable(
        theta_query,
        theta_table,
        psi_m_table);
  }
};

const MissingOrientationTables &
getMissingOrientationTables(const Real eps_xy,
                            const Real eps_z)
{
  // Build once and reuse for the entire simulation.
  static const MissingOrientationTables tables(
      eps_xy,
      eps_z);

  return tables;
}

Real
evalRegularizedSnowA(const Real theta_raw,
                     const Real psi_raw,
                     const Real eps_xy,
                     const Real eps_z)
{
  const Real small = 1.0e-12;

  const Real theta_local = mapThetaToPrincipalSector(theta_raw);
  const Real psi_local = mapPsiToPrincipalSector(psi_raw);
  const Real theta_abs = std::abs(theta_local);

  const Real A_raw = rawSnowA(theta_local, psi_local, eps_xy, eps_z);

  const Real eps_xy_m =
      (1.0 + eps_z * std::cos(2.0 * psi_local)) / 35.0;

  const Real eps_z_m =
      (1.0 + eps_xy * std::cos(6.0 * theta_local)) / 3.0;

  const bool theta_missing = eps_xy > eps_xy_m;
  const bool psi_missing = eps_z > eps_z_m;

  Real theta_m = 0.0;
  Real psi_m = 0.0;

  const MissingOrientationTables & missing_tables =
      getMissingOrientationTables(eps_xy, eps_z);

  if (theta_missing)
    theta_m =
        missing_tables.lookupThetaM(psi_local);

  if (psi_missing)
    psi_m =
        missing_tables.lookupPsiM(theta_abs);

  Real A_theta = A_raw;

  if (theta_missing && theta_m > 0.0)
  {
    const Real B1 =
        6.0 * eps_xy * std::sin(6.0 * theta_m) /
        (std::sin(theta_m) + small);

    const Real A1 =
        1.0 + eps_xy * std::cos(6.0 * theta_m) +
        eps_z * std::cos(2.0 * psi_local) -
        B1 * std::cos(theta_m);

    A_theta = A1 + B1 * std::cos(theta_local);
  }

  Real A_psi = A_raw;

  if (psi_missing && psi_m > 0.0)
  {
    const Real B2 =
        2.0 * eps_z * std::sin(2.0 * psi_m) /
        (std::sin(psi_m) + small);

    const Real A2 =
        1.0 + eps_xy * std::cos(6.0 * theta_local) +
        eps_z * std::cos(2.0 * psi_m) -
        B2 * std::cos(psi_m);

    A_psi = A2 + B2 * std::cos(psi_local);
  }

  if (theta_missing && psi_missing && theta_m > 0.0 && psi_m > 0.0)
  {
    if (theta_abs < theta_m && psi_local >= psi_m)
      return A_theta;
    else if (theta_abs >= theta_m && psi_local < psi_m)
      return A_psi;
    else if (theta_abs < theta_m && psi_local < psi_m)
    {
      const Real dtheta = theta_abs - theta_m;
      const Real dpsi = psi_local - psi_m;
      const Real denom = std::sqrt(dtheta * dtheta + dpsi * dpsi) + small;
      const Real alpha = std::abs(dtheta) / denom;

      return alpha * A_theta + (1.0 - alpha) * A_psi;
    }
    else
      return A_raw;
  }
  else if (theta_missing && theta_m > 0.0)
    return (theta_abs < theta_m) ? A_theta : A_raw;
  else if (psi_missing && psi_m > 0.0)
    return (psi_local < psi_m) ? A_psi : A_raw;

  return A_raw;
}
}

InputParameters
SNGDemangeTableAnisotropyMaterial::validParams()
{
  InputParameters params = Material::validParams();

  params.addClassDescription(
      "Demange lookup-table SNG anisotropy material. Computes regularized A(n), "
      "A^2, B, u diffusion tensor, phi interface tensor, and the supplemental "
      "missing-orientation anisotropy flux using precomputed theta_m and psi_m lookup tables.");

  params.addRequiredCoupledVar(
      "phi",
      "Phase-field variable used to calculate interface normal and anisotropy.");

  params.addParam<Real>("eps_xy", 0.2, "Basal-plane six-fold anisotropy strength.");
  params.addParam<Real>("eps_z", 0.05, "Vertical anisotropy strength.");
  params.addParam<Real>("Gamma", 0.5, "Metric/aspect anisotropy parameter.");
  params.addParam<Real>("D_tilde", 1.8801, "Reduced supersaturation diffusivity.");
  params.addParam<Real>("regval", 1.0e-10, "Regularization value.");
  params.addParam<Real>("fd_step", 1.0e-6, "Finite-difference step for dA/dtheta and dA/dpsi.");

  return params;
}

SNGDemangeTableAnisotropyMaterial::SNGDemangeTableAnisotropyMaterial(
    const InputParameters & parameters)
  : Material(parameters),
    _eps_xy(getParam<Real>("eps_xy")),
    _eps_z(getParam<Real>("eps_z")),
    _Gamma(getParam<Real>("Gamma")),
    _D_tilde(getParam<Real>("D_tilde")),
    _regval(getParam<Real>("regval")),
    _fd_step(getParam<Real>("fd_step")),
    _A2(declareProperty<Real>("sng_A2")),
    _B(declareProperty<Real>("sng_B")),
    _D_u(declareProperty<RealTensorValue>("sng_Du")),
    _K_phi(declareProperty<RealTensorValue>("sng_Kphi")),
    _anisotropy_flux(declareProperty<RealVectorValue>("sng_anisotropy_flux")),
    _phi(coupledValue("phi")),
    _grad_phi(coupledGradient("phi"))
{
  if (_mesh.dimension() != 3)
    mooseError("SNGDemangeTableAnisotropyMaterial currently requires a 3D mesh.");
}

void
SNGDemangeTableAnisotropyMaterial::computeQpProperties()
{
  const Real gx = _grad_phi[_qp](0);
  const Real gy = _grad_phi[_qp](1);
  const Real gz = _grad_phi[_qp](2);

  const Real grad_norm_sq = gx * gx + gy * gy + gz * gz;
  const Real grad_norm = std::sqrt(grad_norm_sq);

  const Real nx = -gx / (grad_norm + _regval);
  const Real ny = -gy / (grad_norm + _regval);
  const Real nz = -gz / (grad_norm + _regval);

  const Real rho_n = std::sqrt(nx * nx + ny * ny);

  const Real theta = std::atan2(ny, nx);
  const Real psi = std::atan2(rho_n, nz);

  const Real A =
      SNGDemangeTableDetail::evalRegularizedSnowA(theta, psi, _eps_xy, _eps_z);

  const Real A_theta_p =
      SNGDemangeTableDetail::evalRegularizedSnowA(theta + _fd_step, psi, _eps_xy, _eps_z);

  const Real A_theta_m =
      SNGDemangeTableDetail::evalRegularizedSnowA(theta - _fd_step, psi, _eps_xy, _eps_z);

  const Real A_psi_p =
      SNGDemangeTableDetail::evalRegularizedSnowA(theta, psi + _fd_step, _eps_xy, _eps_z);

  const Real A_psi_m =
      SNGDemangeTableDetail::evalRegularizedSnowA(theta, psi - _fd_step, _eps_xy, _eps_z);

  const Real dA_dtheta =
      (A_theta_p - A_theta_m) / (2.0 * _fd_step);

  const Real dA_dpsi =
      (A_psi_p - A_psi_m) / (2.0 * _fd_step);

  const Real dA2_dtheta = 2.0 * A * dA_dtheta;
  const Real dA2_dpsi = 2.0 * A * dA_dpsi;

  _A2[_qp] = A * A + 1.0e-8;

  _B[_qp] =
      std::sqrt(nx * nx + ny * ny + _Gamma * _Gamma * nz * nz);

  const Real q_phi = 1.0 - _phi[_qp];

  _D_u[_qp] =
      RealTensorValue(
          _D_tilde * q_phi, 0.0, 0.0,
          0.0, _D_tilde * q_phi, 0.0,
          0.0, 0.0, _D_tilde * q_phi * _Gamma * _Gamma);

  _K_phi[_qp] =
      RealTensorValue(
          0.5 * _A2[_qp], 0.0, 0.0,
          0.0, 0.5 * _A2[_qp], 0.0,
          0.0, 0.0, 0.5 * _A2[_qp] * _Gamma * _Gamma);

  const Real rho_sq = gx * gx + gy * gy;
  const Real rho = std::sqrt(rho_sq);

  RealVectorValue dtheta_dgrad(0.0, 0.0, 0.0);
  RealVectorValue dpsi_dgrad(0.0, 0.0, 0.0);

  const Real denom_theta = rho_sq + _regval;
  const Real denom_psi = grad_norm_sq + _regval;
  const Real safe_rho = rho + _regval;

  dtheta_dgrad(0) = -gy / denom_theta;
  dtheta_dgrad(1) = gx / denom_theta;
  dtheta_dgrad(2) = 0.0;

  dpsi_dgrad(0) = (-gz * gx) / (safe_rho * denom_psi);
  dpsi_dgrad(1) = (-gz * gy) / (safe_rho * denom_psi);
  dpsi_dgrad(2) = rho / denom_psi;

  RealVectorValue dA2_dgrad(0.0, 0.0, 0.0);

  dA2_dgrad(0) =
      dA2_dtheta * dtheta_dgrad(0) +
      dA2_dpsi * dpsi_dgrad(0);

  dA2_dgrad(1) =
      dA2_dtheta * dtheta_dgrad(1) +
      dA2_dpsi * dpsi_dgrad(1);

  dA2_dgrad(2) =
      dA2_dtheta * dtheta_dgrad(2) +
      dA2_dpsi * dpsi_dgrad(2);

  _anisotropy_flux[_qp] =
      RealVectorValue(
          0.5 * grad_norm_sq * dA2_dgrad(0),
          0.5 * grad_norm_sq * dA2_dgrad(1),
          0.5 * grad_norm_sq * _Gamma * dA2_dgrad(2));
}
