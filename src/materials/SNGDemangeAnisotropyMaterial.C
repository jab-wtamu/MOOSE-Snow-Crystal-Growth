#include "SNGDemangeAnisotropyMaterial.h"

#include <cmath>

registerMooseObject("PhaseFieldApp", SNGDemangeAnisotropyMaterial);

namespace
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

Real
solveThetaM(const Real psi_local,
            const Real eps_xy,
            const Real eps_z)
{
  const Real small = 1.0e-12;
  Real lo = 1.0e-10;
  Real hi = snow_pi / 6.0 - 1.0e-10;

  auto f_theta = [&](const Real th) -> Real {
    const Real lhs =
        6.0 * eps_xy * std::sin(6.0 * th) * std::cos(th) /
        (std::sin(th) + small);

    const Real rhs =
        1.0 + eps_xy * std::cos(6.0 * th) +
        eps_z * std::cos(2.0 * psi_local);

    return lhs - rhs;
  };

  Real flo = f_theta(lo);
  Real fhi = f_theta(hi);

  if (flo * fhi > 0.0)
    return 0.0;

  for (unsigned int iter = 0; iter < 80; ++iter)
  {
    const Real mid = 0.5 * (lo + hi);
    const Real fmid = f_theta(mid);

    if (flo * fmid <= 0.0)
    {
      hi = mid;
      fhi = fmid;
    }
    else
    {
      lo = mid;
      flo = fmid;
    }
  }

  return 0.5 * (lo + hi);
}

Real
solvePsiM(const Real theta_local,
          const Real eps_xy,
          const Real eps_z)
{
  const Real small = 1.0e-12;
  Real lo = 1.0e-10;
  Real hi = snow_pi / 2.0 - 1.0e-10;

  auto f_psi = [&](const Real ps) -> Real {
    const Real lhs =
        2.0 * eps_z * std::sin(2.0 * ps) * std::cos(ps) /
        (std::sin(ps) + small);

    const Real rhs =
        1.0 + eps_xy * std::cos(6.0 * theta_local) +
        eps_z * std::cos(2.0 * ps);

    return lhs - rhs;
  };

  Real flo = f_psi(lo);
  Real fhi = f_psi(hi);

  if (flo * fhi > 0.0)
    return 0.0;

  for (unsigned int iter = 0; iter < 80; ++iter)
  {
    const Real mid = 0.5 * (lo + hi);
    const Real fmid = f_psi(mid);

    if (flo * fmid <= 0.0)
    {
      hi = mid;
      fhi = fmid;
    }
    else
    {
      lo = mid;
      flo = fmid;
    }
  }

  return 0.5 * (lo + hi);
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

  if (theta_missing)
    theta_m = solveThetaM(psi_local, eps_xy, eps_z);

  if (psi_missing)
    psi_m = solvePsiM(theta_local, eps_xy, eps_z);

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
SNGDemangeAnisotropyMaterial::validParams()
{
  InputParameters params = Material::validParams();

  params.addClassDescription(
      "Demange no-table SNG anisotropy material. Computes regularized A(n), "
      "A^2, B, u diffusion tensor, phi interface tensor, and the supplemental "
      "missing-orientation anisotropy flux using on-the-fly theta_m and psi_m.");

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

SNGDemangeAnisotropyMaterial::SNGDemangeAnisotropyMaterial(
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
    mooseError("SNGDemangeAnisotropyMaterial currently requires a 3D mesh.");
}

void
SNGDemangeAnisotropyMaterial::computeQpProperties()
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
      evalRegularizedSnowA(theta, psi, _eps_xy, _eps_z);

  const Real A_theta_p =
      evalRegularizedSnowA(theta + _fd_step, psi, _eps_xy, _eps_z);

  const Real A_theta_m =
      evalRegularizedSnowA(theta - _fd_step, psi, _eps_xy, _eps_z);

  const Real A_psi_p =
      evalRegularizedSnowA(theta, psi + _fd_step, _eps_xy, _eps_z);

  const Real A_psi_m =
      evalRegularizedSnowA(theta, psi - _fd_step, _eps_xy, _eps_z);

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
