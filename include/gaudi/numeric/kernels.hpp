#ifndef GAUDI_NUMERIC_KERNELS_HPP
#define GAUDI_NUMERIC_KERNELS_HPP

#include <algorithm>
#include <cmath>

#include "gaudi/common.h"

namespace gaudi {
namespace numeric {

enum class radial_kernel {
  wendland_c2 = 0,
  wendland_c4,
  gaussian,
  super_gaussian,
  cosine_hann,
  cubic_bump,
  cauchy,
  inverse_distance,
  uniform
};

struct radial_kernel_config {
  radial_kernel type = radial_kernel::wendland_c2;
  real sigma_frac = real(0.5);
  real power = real(2.0);
};

inline const char *radial_kernel_name(radial_kernel k) {
  switch (k) {
  case radial_kernel::wendland_c2:
    return "wendland_c2";
  case radial_kernel::wendland_c4:
    return "wendland_c4";
  case radial_kernel::gaussian:
    return "gaussian";
  case radial_kernel::super_gaussian:
    return "super_gaussian";
  case radial_kernel::cosine_hann:
    return "cosine_hann";
  case radial_kernel::cubic_bump:
    return "cubic_bump";
  case radial_kernel::cauchy:
    return "cauchy";
  case radial_kernel::inverse_distance:
    return "inverse_distance";
  case radial_kernel::uniform:
    return "uniform";
  }
  return "unknown";
}

/// Normalized radial stencil falloff `k(q)` evaluated at `q = r / R >= 0`,
/// with `k(0) = 1`. Compactly supported kernels vanish smoothly at `q >= 1`.
inline real eval_radial_kernel(real q, const radial_kernel_config &cfg = {}) {
  if (!std::isfinite(q))
    return real(0);
  const real qr = std::max(q, real(0));
  constexpr real pi = static_cast<real>(M_PI);

  switch (cfg.type) {
  case radial_kernel::wendland_c2: {
    if (qr >= real(1))
      return real(0);
    const real omq = real(1) - qr;
    const real omq2 = omq * omq;
    return omq2 * omq2 * (real(1) + real(4) * qr);
  }
  case radial_kernel::wendland_c4: {
    if (qr >= real(1))
      return real(0);
    const real omq = real(1) - qr;
    const real omq2 = omq * omq;
    const real omq6 = omq2 * omq2 * omq2;
    return omq6 *
           (real(35) * qr * qr + real(18) * qr + real(3)) / real(3);
  }
  case radial_kernel::gaussian: {
    const real sig = std::max(cfg.sigma_frac, real(1e-4));
    const real z = qr / sig;
    return std::exp(real(-0.5) * z * z);
  }
  case radial_kernel::super_gaussian: {
    const real sig = std::max(cfg.sigma_frac, real(1e-4));
    const real p = std::max(cfg.power, real(1));
    const real z = qr / sig;
    return std::exp(-std::pow(z, p));
  }
  case radial_kernel::cosine_hann: {
    if (qr >= real(1))
      return real(0);
    return real(0.5) * (real(1) + std::cos(pi * qr));
  }
  case radial_kernel::cubic_bump: {
    if (qr >= real(1))
      return real(0);
    const real omq2 = real(1) - qr * qr;
    return omq2 * omq2 * omq2;
  }
  case radial_kernel::cauchy: {
    const real sig = std::max(cfg.sigma_frac, real(1e-4));
    const real z = qr / sig;
    return real(1) / (real(1) + z * z);
  }
  case radial_kernel::inverse_distance: {
    const real sig = std::max(cfg.sigma_frac, real(1e-4));
    const real p = std::max(cfg.power, real(0.5));
    const real sp = std::pow(sig, p);
    return sp / (std::pow(qr, p) + sp);
  }
  case radial_kernel::uniform: {
    if (qr >= real(1))
      return real(0);
    return real(1);
  }
  }
  return real(0);
}

/// Huber IRLS robust weight for residual magnitude `abs_r` and cutoff `c > 0`.
inline real huber_weight(real abs_r, real c) {
  const real ar = std::abs(abs_r);
  const real ct = std::max(c, real(1e-12));
  return (ar <= ct) ? real(1) : (ct / ar);
}

/// Tukey biweight IRLS weight for residual magnitude `abs_r` and cutoff `c > 0`.
inline real tukey_biweight(real abs_r, real c) {
  const real ar = std::abs(abs_r);
  const real ct = std::max(c, real(1e-12));
  if (ar >= ct)
    return real(0);
  const real u = ar / ct;
  const real t = real(1) - u * u;
  return t * t;
}

} // namespace numeric
} // namespace gaudi

#endif // GAUDI_NUMERIC_KERNELS_HPP
