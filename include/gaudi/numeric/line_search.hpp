#ifndef GAUDI_NUMERIC_LINE_SEARCH_HPP
#define GAUDI_NUMERIC_LINE_SEARCH_HPP

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <utility>

#include "gaudi/common.h"

namespace gaudi {
namespace numeric {

enum class line_search_method { bracket_bisect = 0, armijo, strong_wolfe };

struct line_search_config {
  line_search_method method = line_search_method::bracket_bisect;
  real shrink = real(0.5);
  real c1 = real(1e-4);
  real c2 = real(0.9);
  int max_backtracks = 32;
  int max_refine = 4;
};

struct line_search_result {
  real alpha = real(0);
  real E0 = real(0);
  real E_accepted = real(0);
  real dE_accepted = real(0);
  int n_evals = 0;
  int n_backtracks = 0;
  bool accepted = false;
};

/// Boyd & Vandenberghe geometric shrink from `alpha_max` followed by bracket
/// bisection around the lowest-energy sample. Accepts only when E < E0 + E_tol.
inline line_search_result bracket_bisect_search(
    real E0, real alpha_max, const std::function<real(real)> &eval_E,
    const line_search_config &cfg = {}, real E_tol = real(0),
    const std::function<void(int, real, real)> &on_probe = {}) {
  line_search_result out;
  out.E0 = E0;
  out.E_accepted = E0;

  const real amax = std::max(alpha_max, real(0));
  const real E_accept = E0 + std::max(E_tol, real(0));
  const real beta =
      (cfg.shrink > real(0) && cfg.shrink < real(1)) ? cfg.shrink : real(0.5);
  const int n_shrink = std::max(0, cfg.max_backtracks);
  const int n_refine = std::max(0, cfg.max_refine);

  int n_eval = 0;
  auto probe = [&](real alpha) -> real {
    const real E1 = eval_E(alpha);
    if (on_probe)
      on_probe(n_eval, alpha, E1);
    ++n_eval;
    return E1;
  };

  real a = amax;
  real best_a = real(0);
  real best_E = E0;
  bool have_best = false;
  real lo = real(0);
  real hi = amax;
  bool have_lo = false;
  bool have_hi = false;
  int geom_evals = 0;

  for (int k = 0; k <= n_shrink; ++k) {
    if (!(a > real(0)) || !std::isfinite(a))
      break;
    const real E = probe(a);
    ++geom_evals;
    const bool better = std::isfinite(E) && (!have_best || E < best_E);
    if (better) {
      if (have_best && best_a > a) {
        hi = best_a;
        have_hi = true;
      }
      best_a = a;
      best_E = E;
      have_best = true;
      have_lo = false;
    } else if (have_best && best_E < E_accept && a < best_a) {
      lo = a;
      have_lo = true;
      break;
    }
    const real next = a * beta;
    if (!(next < a))
      break;
    a = next;
  }

  out.n_backtracks = std::max(0, geom_evals - 1);
  if (!have_best || !(best_E < E_accept)) {
    out.n_evals = n_eval;
    out.alpha = real(0);
    out.E_accepted = E0;
    out.accepted = false;
    return out;
  }

  if (!have_hi)
    hi = std::max(best_a, amax);
  if (!have_lo)
    lo = best_a * beta;
  if (!(lo < best_a))
    lo = real(0);
  if (!(hi > best_a))
    hi = best_a;

  real aL = lo;
  real aR = hi;
  real aM = best_a;
  real EM = best_E;
  for (int r = 0; r < n_refine && aR > aL; ++r) {
    const real gapL = aM - aL;
    const real gapR = aR - aM;
    if (!(gapL > real(0)) && !(gapR > real(0)))
      break;
    const real aC = (gapL >= gapR) ? real(0.5) * (aL + aM)
                                   : real(0.5) * (aM + aR);
    if (!(aC > aL) || !(aC < aR))
      break;
    const real EC = probe(aC);
    const bool c_left = aC < aM;
    if (std::isfinite(EC) && EC < EM) {
      if (c_left)
        aR = aM;
      else
        aL = aM;
      aM = aC;
      EM = EC;
    } else if (c_left) {
      aL = aC;
    } else {
      aR = aC;
    }
  }

  out.alpha = aM;
  out.E_accepted = EM;
  out.n_evals = n_eval;
  out.accepted = true;
  return out;
}

/// Armijo geometric backtracking from `alpha_max`.
inline line_search_result armijo_backtrack_search(
    real E0, real g_dot_d, real alpha_max,
    const std::function<real(real)> &eval_E, const line_search_config &cfg = {}) {
  line_search_result out;
  out.E0 = E0;
  out.E_accepted = E0;

  const real amax = std::max(alpha_max, real(0));
  if (!(amax > real(0)) || !std::isfinite(amax))
    return out;

  const real beta =
      (cfg.shrink > real(0) && cfg.shrink < real(1)) ? cfg.shrink : real(0.5);
  const real c1 = std::clamp(cfg.c1, real(0), real(0.5));
  const int n_shrink = std::max(0, cfg.max_backtracks);

  real a = amax;
  for (int k = 0; k <= n_shrink; ++k) {
    if (!(a > real(0)) || !std::isfinite(a))
      break;
    const real E1 = eval_E(a);
    ++out.n_evals;
    const bool ok = std::isfinite(E1) &&
                    ((g_dot_d < real(0)) ? (E1 <= E0 + c1 * a * g_dot_d)
                                         : (E1 < E0));
    if (ok) {
      out.alpha = a;
      out.E_accepted = E1;
      out.n_backtracks = k;
      out.accepted = true;
      return out;
    }
    const real next = a * beta;
    if (!(next < a))
      break;
    a = next;
  }
  out.n_backtracks = std::max(0, out.n_evals - 1);
  return out;
}

/// Nocedal & Wright zoom strong-Wolfe line search bounded in (0, alpha_max].
inline line_search_result strong_wolfe_search(
    real E0, real g_dot_d, real alpha_max,
    const std::function<std::pair<real, real>(real)> &eval_E_dE,
    const line_search_config &cfg = {}) {
  line_search_result out;
  out.E0 = E0;
  out.E_accepted = E0;

  const real amax = std::max(alpha_max, real(0));
  if (!(amax > real(0)) || !(g_dot_d < real(0)))
    return out;

  const real c1 = std::clamp(cfg.c1, real(1e-6), real(0.49));
  const real c2 = std::clamp(cfg.c2, c1 + real(1e-4), real(0.999));
  const int max_it = std::max(4, cfg.max_backtracks);

  real best_armijo_a = real(0);
  real best_armijo_E = E0;
  real best_armijo_dE = g_dot_d;
  bool have_armijo = false;

  auto record_armijo = [&](real a, real E, real dE) {
    if (std::isfinite(E) && E <= E0 + c1 * a * g_dot_d) {
      if (!have_armijo || E < best_armijo_E) {
        best_armijo_a = a;
        best_armijo_E = E;
        best_armijo_dE = dE;
        have_armijo = true;
      }
    }
  };

  auto zoom = [&](real alo, real ahi, real Elo, real Ehi, real dElo) -> bool {
    for (int it = 0; it < max_it; ++it) {
      if (std::abs(ahi - alo) <= real(1e-14) * std::max(real(1), alo + ahi))
        break;
      const real aj = real(0.5) * (alo + ahi);
      const auto [Ej, dEj] = eval_E_dE(aj);
      ++out.n_evals;
      if (!std::isfinite(Ej) || !std::isfinite(dEj)) {
        ahi = aj;
        Ehi = Ej;
        continue;
      }
      record_armijo(aj, Ej, dEj);
      if (Ej > E0 + c1 * aj * g_dot_d || Ej >= Elo) {
        ahi = aj;
        Ehi = Ej;
      } else {
        if (std::abs(dEj) <= -c2 * g_dot_d) {
          out.alpha = aj;
          out.E_accepted = Ej;
          out.dE_accepted = dEj;
          out.accepted = true;
          return true;
        }
        if (dEj * (ahi - alo) >= real(0)) {
          ahi = alo;
          Ehi = Elo;
        }
        alo = aj;
        Elo = Ej;
        dElo = dEj;
      }
      (void)Ehi;
      (void)dElo;
    }
    return false;
  };

  real a_prev = real(0);
  real E_prev = E0;
  real dE_prev = g_dot_d;
  real a = std::isfinite(amax) ? std::min(real(1), amax) : real(1);

  for (int it = 0; it < max_it; ++it) {
    const auto [Ei, dEi] = eval_E_dE(a);
    ++out.n_evals;
    out.n_backtracks = it;
    if (!std::isfinite(Ei) || !std::isfinite(dEi)) {
      if (zoom(a_prev, a, E_prev, Ei, dE_prev))
        return out;
      break;
    }
    record_armijo(a, Ei, dEi);

    if (Ei > E0 + c1 * a * g_dot_d || (it > 0 && Ei >= E_prev)) {
      if (zoom(a_prev, a, E_prev, Ei, dE_prev))
        return out;
      break;
    }
    if (std::abs(dEi) <= -c2 * g_dot_d) {
      out.alpha = a;
      out.E_accepted = Ei;
      out.dE_accepted = dEi;
      out.accepted = true;
      return out;
    }
    if (dEi >= real(0)) {
      if (zoom(a, a_prev, Ei, E_prev, dEi))
        return out;
      break;
    }
    if (std::isfinite(amax) && a >= amax - real(1e-14) * std::max(real(1), amax)) {
      // Cannot expand past CCD/trust bound alpha_max; accept Armijo at boundary.
      out.alpha = a;
      out.E_accepted = Ei;
      out.dE_accepted = dEi;
      out.accepted = true;
      return out;
    }

    a_prev = a;
    E_prev = Ei;
    dE_prev = dEi;
    const real next_a = real(2) * a;
    a = std::isfinite(amax) ? std::min(next_a, amax) : next_a;
  }

  if (have_armijo) {
    out.alpha = best_armijo_a;
    out.E_accepted = best_armijo_E;
    out.dE_accepted = best_armijo_dE;
    out.accepted = true;
    return out;
  }

  // Fallback geometric Armijo if slope condition stalled on noisy objective.
  const line_search_result arm = armijo_backtrack_search(
      E0, g_dot_d, amax, [&](real alpha) { return eval_E_dE(alpha).first; },
      cfg);
  if (arm.accepted) {
    out.alpha = arm.alpha;
    out.E_accepted = arm.E_accepted;
    out.n_evals += arm.n_evals;
    out.n_backtracks += arm.n_backtracks;
    out.accepted = true;
  }
  return out;
}

} // namespace numeric
} // namespace gaudi

#endif // GAUDI_NUMERIC_LINE_SEARCH_HPP
