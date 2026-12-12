#ifndef GAUDI_NUMERIC_KRYLOV_HPP
#define GAUDI_NUMERIC_KRYLOV_HPP

#include <Eigen/Core>
#include <Eigen/IterativeLinearSolvers>
#include <unsupported/Eigen/IterativeSolvers>

#include <algorithm>
#include <cmath>
#include <functional>
#include <vector>

#include "gaudi/common.h"

namespace gaudi {
namespace numeric {

enum class krylov_method {
  restarted_gmres = 0,
  eigen_gmres,
  eigen_minres,
  eigen_bicgstab,
  eigen_cg,
  pcg
};

struct krylov_config {
  krylov_method method = krylov_method::restarted_gmres;
  int max_iters = 480;
  int restart = 80;
  real tol = real(1e-6);
};

struct krylov_result {
  int iters = 0;
  real rel_res = real(0);
  bool converged = false;
};

using linear_op_fn = std::function<void(const vecX &, vecX &)>;

class eigen_matfree_op;

} // namespace numeric
} // namespace gaudi

namespace Eigen {
namespace internal {

template <>
struct traits<gaudi::numeric::eigen_matfree_op>
    : public Eigen::internal::traits<Eigen::SparseMatrix<gaudi::real>> {};

} // namespace internal
} // namespace Eigen

namespace gaudi {
namespace numeric {

/// Eigen matrix-free operator adapter (`Eigen::EigenBase`) usable with
/// `Eigen::GMRES`, `Eigen::MINRES`, `Eigen::BiCGSTAB`, `Eigen::ConjugateGradient`,
/// and `Spectra` operators.
class eigen_matfree_op : public Eigen::EigenBase<eigen_matfree_op> {
public:
  using Scalar = real;
  using RealScalar = real;
  using StorageIndex = int;

  enum {
    ColsAtCompileTime = Eigen::Dynamic,
    MaxColsAtCompileTime = Eigen::Dynamic,
    IsRowMajor = false
  };

  eigen_matfree_op(int n, linear_op_fn apply_fn)
      : n_(n), apply_(std::move(apply_fn)) {}

  Eigen::Index rows() const { return n_; }
  Eigen::Index cols() const { return n_; }

  void apply(const vecX &x, vecX &y) const {
    y.resize(n_);
    apply_(x, y);
  }

  template <typename Rhs>
  Eigen::Product<eigen_matfree_op, Rhs, Eigen::AliasFreeProduct>
  operator*(const Eigen::MatrixBase<Rhs> &x) const {
    return Eigen::Product<eigen_matfree_op, Rhs, Eigen::AliasFreeProduct>(
        *this, x.derived());
  }

private:
  int n_ = 0;
  linear_op_fn apply_;
};

} // namespace numeric
} // namespace gaudi

namespace Eigen {
namespace internal {

template <typename Rhs>
struct generic_product_impl<gaudi::numeric::eigen_matfree_op, Rhs, SparseShape,
                            DenseShape, GemvProduct>
    : generic_product_impl_base<
          gaudi::numeric::eigen_matfree_op, Rhs,
          generic_product_impl<gaudi::numeric::eigen_matfree_op, Rhs,
                               SparseShape, DenseShape, GemvProduct>> {
  using Scalar = typename Rhs::Scalar;

  template <typename Dest>
  static void scaleAndAddTo(Dest &dest,
                            const gaudi::numeric::eigen_matfree_op &mat,
                            const Rhs &rhs, const Scalar &alpha) {
    gaudi::vecX x_in(rhs.size());
    for (Eigen::Index i = 0; i < rhs.size(); ++i)
      x_in[i] = static_cast<gaudi::real>(rhs[i]);
    gaudi::vecX y_out;
    mat.apply(x_in, y_out);
    dest.noalias() += static_cast<gaudi::real>(alpha) * y_out;
  }
};

} // namespace internal
} // namespace Eigen

namespace gaudi {
namespace numeric {

/// Matrix-free restarted GMRES(k) with double modified Gram-Schmidt
/// re-orthogonalization, Givens rotations, and optional right preconditioner.
inline krylov_result
restarted_gmres_solve(int n, const linear_op_fn &apply_A, const vecX &b,
                      vecX &x, const krylov_config &cfg = {},
                      const linear_op_fn *apply_M_inv = nullptr) {
  krylov_result res;
  if (n <= 0) {
    x.resize(0);
    res.converged = true;
    return res;
  }
  if (x.size() != n)
    x = vecX::Zero(n);

  const real b_norm = b.norm();
  if (!(b_norm > real(1e-30))) {
    x.setZero();
    res.converged = true;
    return res;
  }
  const real b_denom = b_norm;
  const int max_it = std::max(cfg.max_iters, 1);
  const int k_restart = std::max(1, std::min({cfg.restart, max_it, n}));
  const real tol = std::max(cfg.tol, real(0));
  const bool has_precond = (apply_M_inv != nullptr && bool(*apply_M_inv));

  vecX Ax(n), r(n), z_tmp(n);
  std::vector<vecX> V(static_cast<size_t>(k_restart + 1), vecX(n));
  matX H = matX::Zero(k_restart + 1, k_restart);
  std::vector<real> cs(static_cast<size_t>(k_restart), real(0));
  std::vector<real> sn(static_cast<size_t>(k_restart), real(0));
  vecX g_vec(k_restart + 1);

  int total_it = 0;
  real rel_res = real(1);

  while (total_it < max_it) {
    apply_A(x, Ax);
    r = b - Ax;
    const real beta = r.norm();
    rel_res = beta / b_denom;
    if (rel_res <= tol)
      break;

    V[0] = r / beta;
    g_vec.setZero();
    g_vec[0] = beta;
    H.setZero();

    int j = 0;
    for (; j < k_restart && total_it < max_it; ++j) {
      vecX w(n);
      if (has_precond) {
        (*apply_M_inv)(V[static_cast<size_t>(j)], z_tmp);
        apply_A(z_tmp, w);
      } else {
        apply_A(V[static_cast<size_t>(j)], w);
      }
      ++total_it;

      for (int i = 0; i <= j; ++i) {
        const real hij = w.dot(V[static_cast<size_t>(i)]);
        H(i, j) = hij;
        w -= hij * V[static_cast<size_t>(i)];
      }
      // Double modified Gram-Schmidt re-orthogonalization for Krylov stability.
      for (int i = 0; i <= j; ++i) {
        const real dh = w.dot(V[static_cast<size_t>(i)]);
        H(i, j) += dh;
        w -= dh * V[static_cast<size_t>(i)];
      }
      const real h_next = w.norm();
      H(j + 1, j) = h_next;
      if (h_next > real(1e-30))
        V[static_cast<size_t>(j + 1)] = w / h_next;
      else
        V[static_cast<size_t>(j + 1)].setZero();

      for (int i = 0; i < j; ++i) {
        const real tmp =
            cs[static_cast<size_t>(i)] * H(i, j) +
            sn[static_cast<size_t>(i)] * H(i + 1, j);
        H(i + 1, j) = -sn[static_cast<size_t>(i)] * H(i, j) +
                      cs[static_cast<size_t>(i)] * H(i + 1, j);
        H(i, j) = tmp;
      }
      const real hjj = H(j, j);
      const real hjp = H(j + 1, j);
      const real denom = std::hypot(hjj, hjp);
      if (denom > real(1e-30)) {
        cs[static_cast<size_t>(j)] = hjj / denom;
        sn[static_cast<size_t>(j)] = hjp / denom;
      } else {
        cs[static_cast<size_t>(j)] = real(1);
        sn[static_cast<size_t>(j)] = real(0);
      }
      H(j, j) =
          cs[static_cast<size_t>(j)] * hjj + sn[static_cast<size_t>(j)] * hjp;
      H(j + 1, j) = real(0);

      const real gj = g_vec[j];
      g_vec[j] = cs[static_cast<size_t>(j)] * gj;
      g_vec[j + 1] = -sn[static_cast<size_t>(j)] * gj;

      rel_res = std::abs(g_vec[j + 1]) / b_denom;
      if (rel_res <= tol) {
        ++j;
        break;
      }
    }

    vecX y_sol = vecX::Zero(j);
    for (int row = j - 1; row >= 0; --row) {
      real s = g_vec[row];
      for (int col = row + 1; col < j; ++col)
        s -= H(row, col) * y_sol[col];
      y_sol[row] = (std::abs(H(row, row)) > real(1e-30))
                       ? (s / H(row, row))
                       : real(0);
    }
    if (has_precond) {
      vecX dx = vecX::Zero(n);
      for (int col = 0; col < j; ++col)
        dx += y_sol[col] * V[static_cast<size_t>(col)];
      (*apply_M_inv)(dx, z_tmp);
      x += z_tmp;
    } else {
      for (int col = 0; col < j; ++col)
        x += y_sol[col] * V[static_cast<size_t>(col)];
    }

    if (rel_res <= tol)
      break;
  }

  apply_A(x, Ax);
  res.iters = total_it;
  res.rel_res = (b - Ax).norm() / b_denom;
  res.converged = (res.rel_res <= tol);
  return res;
}

/// Matrix-free Preconditioned Conjugate Gradient for SPD operators.
inline krylov_result
pcg_solve(int n, const linear_op_fn &apply_A, const vecX &b, vecX &x,
          const krylov_config &cfg = {},
          const linear_op_fn *apply_M_inv = nullptr) {
  krylov_result res;
  if (n <= 0) {
    x.resize(0);
    res.converged = true;
    return res;
  }
  if (x.size() != n)
    x = vecX::Zero(n);

  const real b_norm = b.norm();
  if (!(b_norm > real(1e-30))) {
    x.setZero();
    res.converged = true;
    return res;
  }
  const real tol = std::max(cfg.tol, real(0));
  const int max_it = std::max(cfg.max_iters, 1);
  const bool has_precond = (apply_M_inv != nullptr && bool(*apply_M_inv));

  vecX r(n), z(n), p(n), Ap(n);
  apply_A(x, Ap);
  r = b - Ap;
  real rel_res = r.norm() / b_norm;
  if (rel_res <= tol) {
    res.rel_res = rel_res;
    res.converged = true;
    return res;
  }

  if (has_precond)
    (*apply_M_inv)(r, z);
  else
    z = r;
  p = z;
  real rz = r.dot(z);

  int it = 0;
  for (; it < max_it; ++it) {
    apply_A(p, Ap);
    const real pAp = p.dot(Ap);
    if (!(std::abs(pAp) > real(1e-30)))
      break;
    const real alpha = rz / pAp;
    x += alpha * p;
    r -= alpha * Ap;
    rel_res = r.norm() / b_norm;
    if (rel_res <= tol) {
      ++it;
      break;
    }
    if (has_precond)
      (*apply_M_inv)(r, z);
    else
      z = r;
    const real rz_new = r.dot(z);
    if (!(std::abs(rz) > real(1e-30)))
      break;
    const real beta = rz_new / rz;
    p = z + beta * p;
    rz = rz_new;
  }

  res.iters = it;
  res.rel_res = rel_res;
  res.converged = (rel_res <= tol);
  return res;
}

/// Unified matrix-free Krylov solver entry point dispatching between native
/// restarted GMRES/PCG and vendored Eigen matrix-free solvers (`GMRES`, `MINRES`,
/// `BiCGSTAB`, `ConjugateGradient`).
inline krylov_result
krylov_solve(int n, const linear_op_fn &apply_A, const vecX &b, vecX &x,
             const krylov_config &cfg = {},
             const linear_op_fn *apply_M_inv = nullptr) {
  if (cfg.method == krylov_method::restarted_gmres)
    return restarted_gmres_solve(n, apply_A, b, x, cfg, apply_M_inv);
  if (cfg.method == krylov_method::pcg)
    return pcg_solve(n, apply_A, b, x, cfg, apply_M_inv);

  krylov_result res;
  if (n <= 0) {
    x.resize(0);
    res.converged = true;
    return res;
  }
  if (x.size() != n)
    x = vecX::Zero(n);

  const real b_norm = b.norm();
  if (!(b_norm > real(1e-30))) {
    x.setZero();
    res.converged = true;
    return res;
  }
  const int max_it = std::max(cfg.max_iters, 1);
  const real tol = std::max(cfg.tol, real(0));

  eigen_matfree_op op(n, apply_A);

  switch (cfg.method) {
  case krylov_method::eigen_gmres: {
    Eigen::GMRES<eigen_matfree_op, Eigen::IdentityPreconditioner> solver;
    solver.setMaxIterations(max_it);
    solver.setTolerance(tol);
    solver.set_restart(std::max(1, std::min({cfg.restart, max_it, n})));
    solver.compute(op);
    x = solver.solveWithGuess(b, x);
    res.iters = static_cast<int>(solver.iterations());
    break;
  }
  case krylov_method::eigen_minres: {
    Eigen::MINRES<eigen_matfree_op, Eigen::Lower | Eigen::Upper,
                  Eigen::IdentityPreconditioner>
        solver;
    solver.setMaxIterations(max_it);
    solver.setTolerance(tol);
    solver.compute(op);
    x = solver.solveWithGuess(b, x);
    res.iters = static_cast<int>(solver.iterations());
    break;
  }
  case krylov_method::eigen_bicgstab: {
    Eigen::BiCGSTAB<eigen_matfree_op, Eigen::IdentityPreconditioner> solver;
    solver.setMaxIterations(max_it);
    solver.setTolerance(tol);
    solver.compute(op);
    x = solver.solveWithGuess(b, x);
    res.iters = static_cast<int>(solver.iterations());
    break;
  }
  case krylov_method::eigen_cg: {
    Eigen::ConjugateGradient<eigen_matfree_op, Eigen::Lower | Eigen::Upper,
                             Eigen::IdentityPreconditioner>
        solver;
    solver.setMaxIterations(max_it);
    solver.setTolerance(tol);
    solver.compute(op);
    x = solver.solveWithGuess(b, x);
    res.iters = static_cast<int>(solver.iterations());
    break;
  }
  default:
    return restarted_gmres_solve(n, apply_A, b, x, cfg, apply_M_inv);
  }

  vecX Ax(n);
  apply_A(x, Ax);
  res.rel_res = (b - Ax).norm() / b_norm;
  res.converged = (res.rel_res <= tol);
  return res;
}

} // namespace numeric
} // namespace gaudi

#endif // GAUDI_NUMERIC_KRYLOV_HPP
