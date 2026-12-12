#ifndef GAUDI_ALBERS_KNOT_LIGHTFIELD_MC_HPP
#define GAUDI_ALBERS_KNOT_LIGHTFIELD_MC_HPP

/// Knot lightfield evaluator & marching-cubes visualizer emitting translucent
/// triangles via `geometry_logger::tri` and magnetic field lines via
/// `geometry_logger::line`.
///
/// Modes:
///   0. `clebsch_knotted_field` (Kedia, Foster, Dennis, Irvine 2016, *Weaving
///      Knotted Vector Fields with Tunable Helicity*, PRL 117, 274501): true 3D
///      volumetric divergence-free magnetic field B = ∇ρ × (p ∇θ - q ∇φ_lon)
///      built directly from ANY live dynamic knot/link γ(t), with smooth-min
///      nested translucent purple knotted tori ρ(x) = c_k and exact continuous
///      RK4 cobalt-blue (p,q)-winding magnetic field lines.
///   1. `kedia_irvine_hopf` (Kedia, Bialynicki-Birula, Peralta-Salas, Irvine
///      2013, *Tying Knots in Light Fields*, PRL 111, 150404, arXiv:1302.0342,
///      Fig. 2): exact analytic Bateman potentials α(x,t), β(x,t) on S³ → ℝ³
///      for (p,q) torus knots/links.
///   2. `hopf_torus_foliation`: analytic swept nested purple knotted tori +
///      Seifert zero-linking (Tw = -Wr, Dennis & Hannay 2005) winding lines.
///   3. `magnetic_envelope`: Biot–Savart / harmonic Φ(x) envelope + RK4 field
///      lines (B_BS + twist * A).
///   4. `seifert_surface`: harmonic Seifert surface Ω(x) ≡ φ0 (mod 4π) using
///      `calder::fast_winding` (Barill et al. 2018,
///      `reference/fast-winding-numbers-for-soups-and-clouds-siggraph-2018-barill-et-al.pdf`),
///      per-tetrahedron crossing-edge branch-cut filtering, boundary-to-knot
///      stitching post-pass, and Taubin smoothing.
///   5. `biot_savart_intensity`: closed isosurface of |B(x)| colored by Seifert
///      phase Ω(x).
///   6. `harmonic_channel`: closed isosurface of Φ(x) = Σ w_i / |x - m_i|
///      colored by Seifert phase Ω(x).

#include "gaudi/albers/conformal_seifert_energy.hpp"
#include "gaudi/albers/dupin_field.hpp"
#include "gaudi/arp/arp.h"
#include "gaudi/calder/integrators.hpp"
#include "gaudi/common.h"
#include "gaudi/geometry_logger.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdint>
#include <limits>
#include <numeric>
#include <unordered_map>
#include <utility>
#include <vector>

namespace gaudi {
namespace albers {

enum class knot_lightfield_mode {
  /// Volumetric Clebsch / Kedia–Foster–Dennis–Irvine (2016) knotted magnetic
  /// field B = ∇ρ × (p ∇θ - q ∇φ_lon) built directly on ANY live knot/link γ(t).
  clebsch_knotted_field = 0,
  /// Exact Kedia–Irvine (2013) Fig. 2 analytic Bateman–Hopf (p,q) lightfield:
  /// orange (p,q) core(s), nested purple knotted tori Re(α^p β^q) = c_k,
  /// and exact RK4 cobalt-blue B-field lines winding on the inner torus.
  kedia_irvine_hopf = 1,
  /// Generalized Hopf-torus foliation around any live dynamic knot/link γ(t):
  /// clearance-safe nested purple knotted tori + sweeping cobalt-blue (p,q)
  /// winding lines locked to the zero-linking Seifert frame (Tw = -Wr).
  hopf_torus_foliation = 2,
  /// Biot–Savart / harmonic Φ(x) envelope + RK4 helical B_BS + twist*A lines.
  magnetic_envelope = 3,
  /// Harmonic Seifert surface Ω(x) ≡ phase_offset (mod 4π), colored by |B(x)|,
  /// with per-tet branch-cut filtering + wire-attachment stitch + Taubin smooth.
  seifert_surface = 4,
  /// Closed isosurface of Biot-Savart intensity |B(x)| = iso_value, colored by
  /// cyclic Seifert lightfield phase Ω(x) ∈ [0, 4π).
  biot_savart_intensity = 5,
  /// Closed isosurface of positive harmonic channel Φ(x) = Σ w_i / |x - m_i|,
  /// colored by cyclic Seifert lightfield phase Ω(x) ∈ [0, 4π).
  harmonic_channel = 6,
  /// Minimal-saddle Darboux cyclide zero set f(x) = P(x)^T H(x) P(x) = 0
  /// (direct Shepard or 3D biharmonic Δ²f = 0 seeded by Lie-sphere foot quadrics).
  darboux_cyclide_surface = 7,
};

enum class darboux_surface_field {
  biharmonic = 0,     ///< Lie-sphere BH Δ²f - τ²Δf = 0 (bubbly Willmore sheet)
  shepard = 1,        ///< Lie-sphere BH Shepard blend of foot quadrics Pᵀ H_i P = 0
  closed_cyclide = 2, ///< Watertight Seifert-bounded Darboux cyclide slab
};

struct knot_lightfield_mc_config {
  bool enable = true;
  knot_lightfield_mode mode = knot_lightfield_mode::clebsch_knotted_field;
  int grid_res = 56;              ///< marching cubes resolution per axis (N^3 voxels)
  real bbox_pad = real(0.32);     ///< padding fraction of knot bbox extent
  int max_curve_edges = 180;      ///< subsample dense rods to <= this many edges for fast viz
  real phase_offset = real(0.0);  ///< Seifert level-set angle φ0 ∈ [0, 4π)
  bool dual_phase_sheets = false; ///< also draw orthogonal φ0 + π Seifert sheet
  real iso_value = real(0.0);     ///< >0: explicit iso; <=0: auto-calibrated quantile
  real core_a = real(0.055);      ///< Biot-Savart / harmonic core softening
  real bh_eps = real(0.40);       ///< Barnes-Hut opening parameter for field eval
  real wire_clip_radius = real(0.0); ///< >0: clip Seifert triangles inside rod tube
  real color_gain = real(1.0);    ///< intensity / phase colormap gain
  real alpha = real(0.36);        ///< primary translucent shell alpha in [0, 1]
  int nested_shells = 2;          ///< max shells from `shell_fracs` (<=0 uses all; if `shell_fracs` empty, evenly spaces this many)
  /// Normalized shell distance intervals in (0, 1) from core (0) to outer Hopf
  /// lobe (1). Used across clebsch_knotted_field, kedia_irvine_hopf,
  /// hopf_torus_foliation, and magnetic_envelope.
  std::vector<real> shell_fracs = {real(0.34), real(0.62), real(0.82)};
  int num_field_lines = 8;        ///< helical blue magnetic field lines (envelope mode)
  int field_line_steps = 900;     ///< RK4 integration steps per field line
  real field_line_twist = real(1.35);  ///< toroidal/poloidal helical pitch (envelope mode)
  real field_line_radius = real(0.005); ///< line tube radius for Vermeer debug lines
  int smooth_iters = 2;           ///< Taubin smoothing iterations on welded MC mesh
  bool attach_seifert_boundary = true; ///< stitch Seifert open boundary flush onto knot

  // Option A — exact Kedia–Irvine (2013) Bateman–Hopf (p, q) parameters:
  //   (2, 3) = trefoil (Fig. 2a-c), (2, 5) = cinquefoil (Fig. 2d-f),
  //   (2, 2) = 4-Hopf linked rings (Fig. 2g-i).
  int kedia_p = 2;
  int kedia_q = 3;
  bool kedia_show_dual_cores = false; ///< also show -M dual core(s); auto-on when gcd(p,q)>1
  real kedia_time = real(0.0);        ///< vacuum Maxwell time t >= 0 (0 = Fig. 2)
  real kedia_time_step = real(0.0);   ///< >0: advance Maxwell time t += dt * sim_frame
  real kedia_scale = real(0.45);      ///< world scale factor for stereographic S^3 coords
  real kedia_core_radius = real(0.016); ///< orange core line radius in world units
  int kedia_lines_per_core = 1;       ///< exact RK4 B-field lines per core on inner torus

  // Option B — generalized Hopf-torus foliation on arbitrary live knot γ(t):
  int hopf_wind_p = 2;                ///< toroidal laps before closing
  int hopf_wind_q = 9;                ///< poloidal winds per `hopf_wind_p` laps
  int hopf_lines_per_core = 2;        ///< distinct blue winding lines per knot component
  int hopf_torus_pol_res = 24;        ///< poloidal resolution around each swept knotted torus

  // Volumetric Clebsch / Kedia-2016 field B = ∇ρ_S3 × (p ∇θ - q ∇φ_lon) on live γ(t):
  int clebsch_p = 2;                  ///< toroidal winding count p
  int clebsch_q = 5;                  ///< poloidal winding count q (exact q/p ratio)
  int clebsch_lines_per_core = 3;     ///< RK4 magnetic field lines seeded across inner/outer lobes
  real clebsch_smooth_sharpness = real(6.0); ///< S^3 chordal smooth-min β_S3
  real clebsch_lobe_scale = real(1.0); ///< scales S^3 Hopf-lobe inflation (1.0 = classic Möbius lobes)
  bool clebsch_use_quat_field = true; ///< true: S^3 quaternionic Hopf field ∩ {ρ_S3=c}; false: Clebsch ∇ρ×(p∇θ-q∇φ)
  real quat_field_power = real(3.0);  ///< S^3 quaternionic Hopf kernel exponent p in W(q) = Σ ω_j / (|q-q_j|^2+a^2)^(p/2)
  real quat_field_tilt = real(0.0);   ///< Hodge-star helical tilt angle (rad) inside T_q S^3 ∩ T_q{ρ_S3=c}
  bool quat_lock_to_iso = true;       ///< true: exact intersection with ρ_S3=c + S^3 Newton projection; false: free 3D Hopf flow

  // Darboux / Lie-sphere cyclide surface extraction:
  darboux_surface_field darboux_field =
      darboux_surface_field::biharmonic; ///< BH field: biharmonic / shepard / closed_cyclide
  bool darboux_use_biharmonic = true;    ///< legacy toggle: false forces shepard when field == biharmonic
  real darboux_tension = real(0.0);      ///< >0: membrane tension τ in Δ²f - τ²Δf = 0 (0 = bubbly Willmore)
  real darboux_farfield_v = real(0.0);   ///< >0: outer basin +V closure so Δ²f=0 closes on itself with interior tension=0
  real darboux_farfield_scale = real(1.22); ///< closure basin scale / fitted knot extent
  real darboux_farfield_slope = real(0.35); ///< Hermite outward slope ∂_n f > 0 on closure boundary
  dupin_farfield_shape darboux_farfield_shape =
      dupin_farfield_shape::auto_fit;    ///< auto_fit, sphere, torus, ellipsoid, mobius_inversion, rolling, none
  real darboux_clip_radius = real(0.0);  ///< >0: clip MC cells farther than this from the knot curve
  real darboux_shepard_p = real(3.0);    ///< Shepard power p for darboux_field == shepard
  real darboux_gravity = real(0.0);      ///< >0: vertical surface load curvature/envelope sag; <0: Isler arch
  bool darboux_floor_enable = false;     ///< compliant surface floor reaction at n_floor·x = floor_d
  bool darboux_floor_auto = true;        ///< auto-seat floor beneath knot min(x·n_floor)
  real darboux_floor_d = real(0.0);      ///< explicit plane offset when !darboux_floor_auto
  real darboux_floor_clearance = real(0.0);
  real darboux_floor_stiffness = real(25.0);
  vec3 darboux_floor_normal = vec3(0, 0, 1);
  bool darboux_analytic_normals = true;  ///< use analytic ∇f normals on MC vertices (non-closed Dupin fields)
  dupin_local_fit_config darboux_local_fit{};
  dupin_probe_config darboux_probes{};
  dupin_willmore_config darboux_willmore{};
};

struct knot_lightfield_mc_stats {
  int triangles_emitted = 0;
  int field_line_segments = 0;
  int boundary_stitched_tris = 0;
  int boundary_edges = 0;
  int non_manifold_edges = 0;
  int non_manifold_vertices = 0;
  real max_curve_dist = 0;
  real curve_cover_frac = 0;
  real iso_used = 0;
  real field_min = 0;
  real field_max = 0;
};

namespace detail_lf {

/// Build spanning-cone triangle soup `arp::T3` for a set of closed loops so
/// `calder::fast_winding` computes Barill et al. 2018 fast solid angles Ω(x).
inline arp::T3::ptr
build_spanning_cone_tree(const std::vector<std::vector<vec3>> &loops) {
  vec3 apex = vec3::Zero();
  size_t total_v = 0;
  for (const auto &lp : loops) {
    for (const auto &p : lp) {
      apex += p;
      ++total_v;
    }
  }
  if (total_v < 3)
    return nullptr;
  apex /= static_cast<real>(total_v);

  std::vector<vec3> verts;
  std::vector<index_t> face_vert_ids;
  verts.reserve(total_v + 1);
  face_vert_ids.reserve(total_v * 3);
  verts.push_back(apex); // index 0 = shared cone apex

  for (const auto &lp : loops) {
    const size_t m = lp.size();
    if (m < 3)
      continue;
    const index_t base = static_cast<index_t>(verts.size());
    for (size_t i = 0; i < m; ++i)
      verts.push_back(lp[i]);
    for (size_t i = 0; i < m; ++i) {
      const index_t v0 = base + static_cast<index_t>(i);
      const index_t v1 = base + static_cast<index_t>((i + 1) % m);
      const vec3 &a = verts[static_cast<size_t>(v0)];
      const vec3 &b = verts[static_cast<size_t>(v1)];
      if ((a - apex).cross(b - apex).squaredNorm() < real(1e-24))
        continue;
      face_vert_ids.push_back(0);
      face_vert_ids.push_back(v0);
      face_vert_ids.push_back(v1);
    }
  }
  if (face_vert_ids.size() < 3)
    return nullptr;
  return arp::T3::create(face_vert_ids, verts, 16);
}

/// Evaluate harmonic solid-angle potential Ω(x) ∈ (-2π, 2π] at `queries` via
/// `calder::fast_winding` (Barill et al. 2018 monopole BVH + `va::solidAngle`).
inline std::vector<real>
eval_solid_angle_calder(const std::vector<std::vector<vec3>> &loops,
                        const std::vector<vec3> &queries, real bh_eps = 0.25) {
  std::vector<real> omega(queries.size(), real(0));
  auto cone_tree = build_spanning_cone_tree(loops);
  if (!cone_tree || queries.empty())
    return omega;
  const std::vector<real> w =
      calder::fast_winding(cone_tree, queries, real(1), bh_eps);
  const real four_pi = real(4) * real(M_PI);
  for (size_t i = 0; i < omega.size(); ++i)
    omega[i] = four_pi * w[i];
  return omega;
}

/// Boundary-only Antipodal phase θ(p) = ½ Ω(p) mod 2π (Martens–Trettner–Bessmeltsev 2026 Eq. 9):
/// drops the integer ray intersection χ(x0) ∈ ℤ so cos(θ), sin(θ), and 2π-periodic
/// `phase_color` match Barill solid-angle winding identically at O(|∂M|) with zero cone BVH.
inline real eval_antipodal_half_omega_pt(
    const vec3 &p, const std::vector<std::pair<vec3, vec3>> &segs) {
  static const vec3 x1(-real(0.3713906763541037), -real(0.5570860145311556),
                       -real(0.7427813527082074)); // -x0
  real half_area = 0;
  for (const auto &seg : segs) {
    const vec3 da = seg.first - p;
    const vec3 db = seg.second - p;
    const real la2 = da.squaredNorm();
    const real lb2 = db.squaredNorm();
    if (la2 < real(1e-24) || lb2 < real(1e-24))
      continue;
    const vec3 A = da / std::sqrt(la2);
    const vec3 B = db / std::sqrt(lb2);
    const real num = A.dot(B.cross(x1));
    const real den = real(1) + A.dot(B) + A.dot(x1) + B.dot(x1);
    half_area += std::atan2(num, den);
  }
  return half_area;
}

/// Arc-length subsample closed loops when total edge count exceeds `max_edges`.
inline std::vector<std::vector<vec3>>
subsample_loops(const std::vector<std::vector<vec3>> &loops, int max_edges) {
  if (max_edges <= 0)
    return loops;
  size_t total = 0;
  for (const auto &lp : loops)
    total += lp.size();
  if (static_cast<int>(total) <= max_edges)
    return loops;

  std::vector<std::vector<vec3>> out;
  out.reserve(loops.size());
  for (const auto &lp : loops) {
    const size_t m = lp.size();
    if (m < 4)
      continue;
    const int target = std::max(
        8, static_cast<int>(std::round(real(max_edges) * real(m) / real(total))));
    if (static_cast<int>(m) <= target) {
      out.push_back(lp);
      continue;
    }
    std::vector<real> cum(m + 1, real(0));
    for (size_t i = 0; i < m; ++i)
      cum[i + 1] = cum[i] + (lp[(i + 1) % m] - lp[i]).norm();
    const real L = cum[m];
    if (L < real(1e-12)) {
      out.push_back(lp);
      continue;
    }
    std::vector<vec3> res;
    res.reserve(static_cast<size_t>(target));
    size_t seg = 0;
    for (int k = 0; k < target; ++k) {
      const real s = L * real(k) / real(target);
      while (seg + 1 < m && cum[seg + 1] < s)
        ++seg;
      const real seg_l = std::max(cum[seg + 1] - cum[seg], real(1e-15));
      const real t = std::clamp((s - cum[seg]) / seg_l, real(0), real(1));
      res.push_back((real(1) - t) * lp[seg] + t * lp[(seg + 1) % m]);
    }
    out.push_back(std::move(res));
  }
  return out;
}

/// Closest point on the curve loops to `q` and its Euclidean distance.
inline std::pair<vec3, real>
closest_point_on_loops(const vec3 &q,
                       const std::vector<std::vector<vec3>> &loops) {
  real best2 = std::numeric_limits<real>::infinity();
  vec3 best_p = q;
  for (const auto &lp : loops) {
    const size_t m = lp.size();
    for (size_t i = 0; i < m; ++i) {
      const vec3 &a = lp[i];
      const vec3 &b = lp[(i + 1) % m];
      const vec3 ab = b - a;
      const real ab2 = ab.squaredNorm();
      const real t =
          (ab2 > real(1e-16))
              ? std::clamp((q - a).dot(ab) / ab2, real(0), real(1))
              : real(0);
      const vec3 cp = a + t * ab;
      const real d2 = (q - cp).squaredNorm();
      if (d2 < best2) {
        best2 = d2;
        best_p = cp;
      }
    }
  }
  return {best_p, std::isfinite(best2) ? std::sqrt(best2) : real(1e9)};
}

inline real min_dist_to_loops(const vec3 &q,
                              const std::vector<std::vector<vec3>> &loops) {
  return closest_point_on_loops(q, loops).second;
}

/// Smooth cyclic cosine palette for lightfield phase θ ∈ [0, 2π).
inline vec4 phase_color(real phase_rad, real alpha = real(0.40)) {
  const real t = phase_rad;
  const real r = real(0.52) + real(0.45) * std::cos(t);
  const real g = real(0.52) + real(0.45) * std::cos(t - real(2.0943951));
  const real b = real(0.55) + real(0.42) * std::cos(t - real(4.1887902));
  const real a = std::clamp(alpha, real(0), real(1));
  return vec4(std::clamp(r, real(0), real(1)), std::clamp(g, real(0), real(1)),
              std::clamp(b, real(0), real(1)), a);
}

/// Luminous teal-cyan / amber colormap for |B(x)| intensity on Seifert sheets.
inline vec4 seifert_intensity_color(real norm_intensity, bool second_sheet,
                                    real alpha = real(0.42)) {
  const real u = std::clamp(norm_intensity, real(0), real(1));
  const real a = std::clamp(alpha, real(0), real(1));
  if (!second_sheet) {
    const real r = real(0.08) + real(0.85) * u * u;
    const real g = real(0.35) + real(0.60) * std::sqrt(u);
    const real b = real(0.58) + real(0.38) * (real(1) - real(0.3) * u);
    return vec4(r, g, b, a);
  }
  const real r = real(0.55) + real(0.43) * std::sqrt(u);
  const real g = real(0.28) + real(0.58) * u;
  const real b = real(0.10) + real(0.45) * u * u;
  return vec4(r, g, b, a);
}

/// Resolve the active normalized shell distance fractions in (0, 1) from config.
inline std::vector<real>
resolve_shell_fracs(const knot_lightfield_mc_config &cfg) {
  std::vector<real> out;
  if (!cfg.shell_fracs.empty()) {
    const size_t limit =
        (cfg.nested_shells > 0)
            ? std::min(static_cast<size_t>(cfg.nested_shells),
                       cfg.shell_fracs.size())
            : cfg.shell_fracs.size();
    out.reserve(limit);
    for (size_t i = 0; i < limit; ++i)
      out.push_back(std::clamp(cfg.shell_fracs[i], real(0.02), real(0.96)));
    return out;
  }
  const int n = std::clamp(cfg.nested_shells, 1, 8);
  out.reserve(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i) {
    const real t = (n == 1) ? real(0.45) : real(i) / real(n - 1);
    out.push_back(real(0.25) + t * real(0.60));
  }
  return out;
}

/// Kedia–Irvine Fig. 2 translucent purple knotted-torus palette modulated by |B|.
inline vec4 knotted_torus_color(real norm_b, int shell_idx, real base_alpha) {
  const real u = std::clamp(norm_b, real(0), real(1));
  // Inner shell: richer royal purple; outer shells: smoothly softer lavender
  const real fade = std::pow(real(0.58), real(std::max(shell_idx, 0)));
  const real shift = std::min(real(shell_idx), real(4));
  const real r = real(0.46) + real(0.30) * u + real(0.05) * shift;
  const real g = real(0.16) + real(0.22) * u + real(0.06) * shift;
  const real b = real(0.76) + real(0.20) * std::sqrt(u);
  return vec4(std::clamp(r, real(0), real(1)), std::clamp(g, real(0), real(1)),
              std::clamp(b, real(0), real(1)),
              std::clamp(base_alpha * fade, real(0.04), real(0.95)));
}

/// Welded indexed triangle mesh built from marching-cubes output so we can run
/// boundary stitching and Taubin fairing before emitting to `geometry_logger`.
struct welded_mesh {
  std::vector<vec3> verts;
  std::vector<vec4> colors;
  std::vector<vec3> normals;
  std::vector<std::array<int, 3>> tris;
  std::vector<uint8_t> pinned;

  struct key_t {
    int64_t x, y, z;
    bool operator==(const key_t &o) const {
      return x == o.x && y == o.y && z == o.z;
    }
  };
  struct key_hash {
    size_t operator()(const key_t &k) const {
      size_t h = static_cast<size_t>(k.x) * 73856093u;
      h ^= static_cast<size_t>(k.y) * 19349663u;
      h ^= static_cast<size_t>(k.z) * 83492791u;
      return h;
    }
  };

  real inv_tol = real(1e4);
  std::unordered_map<key_t, int, key_hash> vmap;

  explicit welded_mesh(real weld_tol = real(1e-4))
      : inv_tol(real(1) / std::max(weld_tol, real(1e-9))) {}

  int get_or_add(const vec3 &p, const vec4 &c, bool pin = false) {
    const key_t k{static_cast<int64_t>(std::llround(p[0] * inv_tol)),
                  static_cast<int64_t>(std::llround(p[1] * inv_tol)),
                  static_cast<int64_t>(std::llround(p[2] * inv_tol))};
    auto it = vmap.find(k);
    if (it != vmap.end()) {
      if (pin)
        pinned[static_cast<size_t>(it->second)] = 1;
      return it->second;
    }
    const int id = static_cast<int>(verts.size());
    verts.push_back(p);
    colors.push_back(c);
    pinned.push_back(pin ? 1 : 0);
    vmap.emplace(k, id);
    return id;
  }

  void add_tri(const vec3 &p0, const vec3 &p1, const vec3 &p2, const vec4 &c0,
               const vec4 &c1, const vec4 &c2) {
    const int i0 = get_or_add(p0, c0);
    const int i1 = get_or_add(p1, c1);
    const int i2 = get_or_add(p2, c2);
    if (i0 == i1 || i1 == i2 || i2 == i0)
      return;
    tris.push_back({i0, i1, i2});
  }

  /// Attach open boundary edges near `loops` directly onto the knot curve so
  /// Seifert surfaces meet the knot wire cleanly without a voxel-staircase gap.
  int stitch_boundary_to_loops(const std::vector<std::vector<vec3>> &loops,
                               real voxel_h) {
    if (tris.empty() || loops.empty())
      return 0;

    auto edge_key = [](int a, int b) -> uint64_t {
      return (static_cast<uint64_t>(static_cast<uint32_t>(a)) << 32) |
             static_cast<uint64_t>(static_cast<uint32_t>(b));
    };

    std::unordered_map<uint64_t, int> half_edges;
    half_edges.reserve(tris.size() * 3);
    for (const auto &t : tris) {
      half_edges[edge_key(t[0], t[1])] += 1;
      half_edges[edge_key(t[1], t[2])] += 1;
      half_edges[edge_key(t[2], t[0])] += 1;
    }

    // Collect open boundary half-edges (no opposite half-edge)
    std::vector<std::pair<int, int>> b_edges;
    std::vector<uint8_t> is_bvert(verts.size(), 0);
    for (const auto &kv : half_edges) {
      if (kv.second != 1)
        continue;
      const int a = static_cast<int>(kv.first >> 32);
      const int b = static_cast<int>(kv.first & 0xffffffffu);
      if (half_edges.find(edge_key(b, a)) != half_edges.end())
        continue;
      b_edges.emplace_back(a, b);
      is_bvert[static_cast<size_t>(a)] = 1;
      is_bvert[static_cast<size_t>(b)] = 1;
    }
    if (b_edges.empty())
      return 0;

    const real snap_r = real(0.60) * voxel_h;
    const real stitch_r = real(2.60) * voxel_h;

    std::vector<vec3> curve_cp(verts.size(), vec3::Zero());
    std::vector<real> curve_dist(verts.size(), real(1e9));
    std::vector<int> curve_vid(verts.size(), -1);

    for (size_t i = 0; i < verts.size(); ++i) {
      if (!is_bvert[i])
        continue;
      auto [cp, d] = closest_point_on_loops(verts[i], loops);
      curve_cp[i] = cp;
      curve_dist[i] = d;
      if (d <= snap_r) {
        // Already right next to the wire: snap directly onto the curve!
        verts[i] = cp;
        pinned[i] = 1;
        curve_vid[i] = static_cast<int>(i);
      } else if (d <= stitch_r) {
        curve_vid[i] = get_or_add(cp, colors[i], /*pin=*/true);
      }
    }

    int added = 0;
    for (const auto &[a, b] : b_edges) {
      const size_t ia = static_cast<size_t>(a);
      const size_t ib = static_cast<size_t>(b);
      if (curve_dist[ia] > stitch_r || curve_dist[ib] > stitch_r)
        continue;
      const int qa = curve_vid[ia];
      const int qb = curve_vid[ib];
      if (qa < 0 || qb < 0)
        continue;
      // Neighboring quad across half-edge (a -> b) traverses (b -> a -> qa -> qb)
      if (qa != a && qa != b && a != b) {
        tris.push_back({b, a, qa});
        ++added;
      }
      if (qb != b && qb != qa && b != qa) {
        tris.push_back({b, qa, qb});
        ++added;
      }
    }
    return added;
  }

  /// Volume-preserving Taubin (λ, μ) smoothing on unpinned vertices.
  void taubin_smooth(int iters, real lam = real(0.45), real mu = real(-0.48)) {
    if (iters <= 0 || verts.empty() || tris.empty())
      return;
    const size_t nv = verts.size();
    std::vector<std::vector<int>> adj(nv);
    for (const auto &t : tris) {
      for (int e = 0; e < 3; ++e) {
        const int u = t[static_cast<size_t>(e)];
        const int v = t[static_cast<size_t>((e + 1) % 3)];
        adj[static_cast<size_t>(u)].push_back(v);
        adj[static_cast<size_t>(v)].push_back(u);
      }
    }
    for (auto &nbrs : adj) {
      std::sort(nbrs.begin(), nbrs.end());
      nbrs.erase(std::unique(nbrs.begin(), nbrs.end()), nbrs.end());
    }

    std::vector<vec3> tmp(nv);
    auto step = [&](real w) {
      for (size_t i = 0; i < nv; ++i) {
        if (pinned[i] || adj[i].empty()) {
          tmp[i] = verts[i];
          continue;
        }
        vec3 avg = vec3::Zero();
        for (int j : adj[i])
          avg += verts[static_cast<size_t>(j)];
        avg /= static_cast<real>(adj[i].size());
        tmp[i] = verts[i] + w * (avg - verts[i]);
      }
      verts.swap(tmp);
    };

    for (int it = 0; it < iters; ++it) {
      step(lam);
      step(mu);
    }
  }

  void add_tri_indexed(int i0, int i1, int i2) {
    if (i0 == i1 || i1 == i2 || i2 == i0)
      return;
    tris.push_back({i0, i1, i2});
  }

  void topology_stats(int &boundary_edges, int &non_manifold_edges,
                      int &non_manifold_vertices) const {
    boundary_edges = 0;
    non_manifold_edges = 0;
    non_manifold_vertices = 0;
    auto make_ukey = [](int a, int b) -> uint64_t {
      const int lo = std::min(a, b);
      const int hi = std::max(a, b);
      return (static_cast<uint64_t>(static_cast<uint32_t>(lo)) << 32) |
             static_cast<uint64_t>(static_cast<uint32_t>(hi));
    };
    std::unordered_map<uint64_t, int> uedges;
    uedges.reserve(tris.size() * 2);
    std::vector<std::vector<int>> vtris(verts.size());
    for (int ti = 0; ti < static_cast<int>(tris.size()); ++ti) {
      const auto &t = tris[static_cast<size_t>(ti)];
      for (int e = 0; e < 3; ++e) {
        const int a = t[static_cast<size_t>(e)];
        const int b = t[static_cast<size_t>((e + 1) % 3)];
        uedges[make_ukey(a, b)] += 1;
        vtris[static_cast<size_t>(a)].push_back(ti);
      }
    }
    for (const auto &kv : uedges) {
      if (kv.second == 1)
        ++boundary_edges;
      else if (kv.second > 2)
        ++non_manifold_edges;
    }
    // Verify each vertex has a single edge-connected umbrella of incident triangles.
    std::vector<int> vis(tris.size(), -1);
    std::vector<int> q;
    for (int v = 0; v < static_cast<int>(verts.size()); ++v) {
      const auto &vt = vtris[static_cast<size_t>(v)];
      if (vt.empty())
        continue;
      int comps = 0;
      for (int start_ti : vt) {
        if (vis[static_cast<size_t>(start_ti)] == v)
          continue;
        ++comps;
        q.clear();
        q.push_back(start_ti);
        vis[static_cast<size_t>(start_ti)] = v;
        for (size_t head = 0; head < q.size(); ++head) {
          const auto &ta = tris[static_cast<size_t>(q[head])];
          int a_other[2] = {-1, -1};
          int ao = 0;
          for (int k = 0; k < 3; ++k)
            if (ta[static_cast<size_t>(k)] != v)
              a_other[ao++] = ta[static_cast<size_t>(k)];
          for (int nb_ti : vt) {
            if (vis[static_cast<size_t>(nb_ti)] == v)
              continue;
            const auto &tb = tris[static_cast<size_t>(nb_ti)];
            bool shares_edge = false;
            for (int k = 0; k < 3; ++k)
              if (tb[static_cast<size_t>(k)] == a_other[0] ||
                  tb[static_cast<size_t>(k)] == a_other[1])
                shares_edge = true;
            if (shares_edge) {
              vis[static_cast<size_t>(nb_ti)] = v;
              q.push_back(nb_ti);
            }
          }
        }
      }
      if (comps > 1)
        ++non_manifold_vertices;
    }
  }

  int emit_to_logger() const {
    int count = 0;
    const bool use_vertex_normals = (normals.size() == verts.size());
    for (const auto &t : tris) {
      const size_t i0 = static_cast<size_t>(t[0]);
      const size_t i1 = static_cast<size_t>(t[1]);
      const size_t i2 = static_cast<size_t>(t[2]);
      const vec3 &p0 = verts[i0];
      const vec3 &p1 = verts[i1];
      const vec3 &p2 = verts[i2];
      const vec3 cross_n = (p1 - p0).cross(p2 - p0);
      const real area2 = cross_n.squaredNorm();
      if (area2 < real(1e-22))
        continue;
      if (use_vertex_normals) {
        const vec3 fn = cross_n / std::sqrt(area2);
        auto pick_n = [&](size_t idx) -> vec3 {
          const vec3 &vn = normals[idx];
          const real n2 = vn.squaredNorm();
          if (vn.allFinite() && n2 > real(1e-12))
            return vn / std::sqrt(n2);
          return fn;
        };
        geometry_logger::tri(p0, p1, p2, colors[i0], colors[i1], colors[i2],
                             pick_n(i0), pick_n(i1), pick_n(i2));
      } else {
        geometry_logger::tri(p0, p1, p2, colors[i0], colors[i1], colors[i2]);
      }
      ++count;
    }
    return count;
  }
};

/// Emit 0, 1, or 2 triangles for a single positively-oriented tetrahedron
/// `(v0, v1, v2, v3)` with scalar values `f` and colors `col` at iso-level `iso`.
/// Inside: f < iso; Outside: f >= iso. Outward normals point along +∇f.
template <class EmitTri>
inline void march_tetrahedron(const std::array<vec3, 4> &p,
                              const std::array<real, 4> &f,
                              const std::array<vec4, 4> &c, real iso,
                              EmitTri &&emit) {
  int in_idx[4], out_idx[4];
  int n_in = 0, n_out = 0;
  for (int i = 0; i < 4; ++i) {
    if (f[static_cast<size_t>(i)] < iso)
      in_idx[n_in++] = i;
    else
      out_idx[n_out++] = i;
  }
  if (n_in == 0 || n_in == 4)
    return;

  auto interp = [&](int i, int j, vec3 &po, vec4 &co) {
    const real fi = f[static_cast<size_t>(i)];
    const real fj = f[static_cast<size_t>(j)];
    const real den = fj - fi;
    const real t =
        (std::abs(den) > real(1e-14))
            ? std::clamp((iso - fi) / den, real(0), real(1))
            : real(0.5);
    po = (real(1) - t) * p[static_cast<size_t>(i)] +
         t * p[static_cast<size_t>(j)];
    co = (real(1) - t) * c[static_cast<size_t>(i)] +
         t * c[static_cast<size_t>(j)];
  };

  auto perm_positive = [](int a, int b, int c, int d) -> bool {
    const int arr[4] = {a, b, c, d};
    int inv = 0;
    for (int i = 0; i < 4; ++i)
      for (int j = i + 1; j < 4; ++j)
        if (arr[i] > arr[j])
          ++inv;
    return (inv % 2) == 0;
  };

  if (n_in == 1) {
    int a = in_idx[0];
    int b = out_idx[0], cc = out_idx[1], d = out_idx[2];
    if (!perm_positive(a, b, cc, d))
      std::swap(cc, d);
    vec3 p0, p1, p2;
    vec4 c0, c1, c2;
    interp(a, b, p0, c0);
    interp(a, cc, p1, c1);
    interp(a, d, p2, c2);
    emit(p0, p1, p2, c0, c1, c2);
  } else if (n_in == 3) {
    int a = out_idx[0];
    int b = in_idx[0], cc = in_idx[1], d = in_idx[2];
    if (!perm_positive(a, b, cc, d))
      std::swap(cc, d);
    vec3 p0, p1, p2;
    vec4 c0, c1, c2;
    interp(a, b, p0, c0);
    interp(a, d, p1, c1);
    interp(a, cc, p2, c2);
    emit(p0, p1, p2, c0, c1, c2);
  } else {
    int a = in_idx[0], b = in_idx[1];
    int cc = out_idx[0], d = out_idx[1];
    if (!perm_positive(a, b, cc, d))
      std::swap(cc, d);
    vec3 pac, pad, pbc, pbd;
    vec4 cac, cad, cbc, cbd;
    interp(a, cc, pac, cac);
    interp(a, d, pad, cad);
    interp(b, cc, pbc, cbc);
    interp(b, d, pbd, cbd);
    emit(pac, pad, pbd, cac, cad, cbd);
    emit(pac, pbd, pbc, cac, cbd, cbc);
  }
}

/// 6 positively-oriented Kuhn tetrahedra partitioning a unit voxel cube
/// (corner index = ix | (iy << 1) | (iz << 2)).
inline constexpr int kKuhnTets[6][4] = {
    {0, 1, 3, 7}, {0, 3, 2, 7}, {0, 2, 6, 7},
    {0, 6, 4, 7}, {0, 4, 5, 7}, {0, 5, 1, 7},
};

/// Trilinear scalar + central-difference gradient sampler on a regular N^3 grid.
struct regular_grid_3d {
  vec3 bmin;
  vec3 bmax;
  vec3 step;
  vec3 inv_step;
  int N;

  regular_grid_3d(const vec3 &mn, const vec3 &mx, int n)
      : bmin(mn), bmax(mx),
        step((mx[0] - mn[0]) / real(n - 1), (mx[1] - mn[1]) / real(n - 1),
             (mx[2] - mn[2]) / real(n - 1)),
        inv_step(real(n - 1) / std::max(mx[0] - mn[0], real(1e-12)),
                 real(n - 1) / std::max(mx[1] - mn[1], real(1e-12)),
                 real(n - 1) / std::max(mx[2] - mn[2], real(1e-12))),
        N(n) {}

  size_t idx(int ix, int iy, int iz) const {
    return static_cast<size_t>((iz * N + iy) * N + ix);
  }

  bool in_bounds(const vec3 &p, real margin = real(1.2)) const {
    for (int d = 0; d < 3; ++d) {
      const real u = (p[d] - bmin[d]) * inv_step[d];
      if (u < margin || u > real(N - 1) - margin)
        return false;
    }
    return true;
  }

  template <typename T>
  T sample(const std::vector<T> &field, const vec3 &p) const {
    real fx = std::clamp((p[0] - bmin[0]) * inv_step[0], real(0), real(N - 1));
    real fy = std::clamp((p[1] - bmin[1]) * inv_step[1], real(0), real(N - 1));
    real fz = std::clamp((p[2] - bmin[2]) * inv_step[2], real(0), real(N - 1));
    const int ix = std::min(static_cast<int>(fx), N - 2);
    const int iy = std::min(static_cast<int>(fy), N - 2);
    const int iz = std::min(static_cast<int>(fz), N - 2);
    const real tx = fx - real(ix);
    const real ty = fy - real(iy);
    const real tz = fz - real(iz);
    const real wx0 = real(1) - tx, wy0 = real(1) - ty, wz0 = real(1) - tz;
    T v00 = wx0 * field[idx(ix, iy, iz)] + tx * field[idx(ix + 1, iy, iz)];
    T v10 = wx0 * field[idx(ix, iy + 1, iz)] + tx * field[idx(ix + 1, iy + 1, iz)];
    T v01 = wx0 * field[idx(ix, iy, iz + 1)] + tx * field[idx(ix + 1, iy, iz + 1)];
    T v11 = wx0 * field[idx(ix, iy + 1, iz + 1)] +
            tx * field[idx(ix + 1, iy + 1, iz + 1)];
    return wz0 * (wy0 * v00 + ty * v10) + tz * (wy0 * v01 + ty * v11);
  }

  vec3 sample_grad(const std::vector<real> &field, const vec3 &p) const {
    const vec3 h = real(0.5) * step;
    const real gx = (sample(field, p + vec3(h[0], 0, 0)) -
                     sample(field, p - vec3(h[0], 0, 0))) /
                    (real(2) * h[0]);
    const real gy = (sample(field, p + vec3(0, h[1], 0)) -
                     sample(field, p - vec3(0, h[1], 0))) /
                    (real(2) * h[1]);
    const real gz = (sample(field, p + vec3(0, 0, h[2])) -
                     sample(field, p - vec3(0, 0, h[2]))) /
                    (real(2) * h[2]);
    return vec3(gx, gy, gz);
  }
};

/// Trace cobalt-blue helical magnetic field lines confined to the knotted torus
/// level set `phi(x) = iso` using RK4 on the tangential helical field
/// `proj_{T torus}(B_hat + twist * A_hat)` + Newton projection onto `phi = iso`.
inline int trace_torus_field_lines(
    const std::vector<std::vector<vec3>> &loops, const regular_grid_3d &grid,
    const std::vector<real> &phi, const std::vector<vec3> &B_grid,
    const std::vector<vec3> &A_grid, real iso,
    const knot_lightfield_mc_config &cfg) {
  if (cfg.num_field_lines <= 0 || cfg.field_line_steps <= 1 || loops.empty())
    return 0;

  const real voxel_h =
      (grid.step[0] + grid.step[1] + grid.step[2]) / real(3);
  const real ds = real(0.55) * voxel_h;

  auto project_to_surface = [&](vec3 p, int max_it) -> std::pair<vec3, bool> {
    for (int it = 0; it < max_it; ++it) {
      if (!grid.in_bounds(p))
        return {p, false};
      const real val = grid.sample(phi, p) - iso;
      if (std::abs(val) < real(1e-4) * std::max(std::abs(iso), real(1)))
        return {p, true};
      const vec3 g = grid.sample_grad(phi, p);
      const real g2 = g.squaredNorm();
      if (g2 < real(1e-14))
        return {p, false};
      vec3 delta = (val / g2) * g;
      const real max_d = real(1.5) * voxel_h;
      const real dn = delta.norm();
      if (dn > max_d)
        delta *= max_d / dn;
      p -= delta;
    }
    const real err = std::abs(grid.sample(phi, p) - iso);
    return {p, grid.in_bounds(p) &&
                   err < real(0.08) * std::max(std::abs(iso), real(1))};
  };

  auto tangent_field = [&](const vec3 &p) -> vec3 {
    const vec3 g = grid.sample_grad(phi, p);
    const real g2 = g.squaredNorm();
    if (g2 < real(1e-14))
      return vec3::Zero();
    const vec3 n = g / std::sqrt(g2);
    vec3 B = grid.sample(B_grid, p);
    vec3 A = grid.sample(A_grid, p);
    const real bn = B.norm();
    const real an = A.norm();
    if (bn > real(1e-10))
      B /= bn;
    if (an > real(1e-10))
      A /= an;
    vec3 v = B + cfg.field_line_twist * A;
    // Project strictly onto the tangent plane of the knotted torus
    v -= v.dot(n) * n;
    const real vn = v.norm();
    if (vn > real(1e-10))
      return v / vn;
    return vec3::Zero();
  };

  // Pick seed points evenly around the core loops, pushed radially out onto
  // the knotted torus `phi(x) = iso`
  std::vector<vec3> seeds;
  const int n_lines = std::clamp(cfg.num_field_lines, 1, 32);
  size_t total_verts = 0;
  for (const auto &lp : loops)
    total_verts += lp.size();
  if (total_verts < 3)
    return 0;

  for (int k = 0; k < n_lines; ++k) {
    const size_t global_idx =
        (static_cast<size_t>(k) * total_verts) / static_cast<size_t>(n_lines);
    size_t acc = 0;
    vec3 base_p = loops[0][0];
    vec3 tang = vec3(1, 0, 0);
    for (const auto &lp : loops) {
      if (global_idx < acc + lp.size()) {
        const size_t i = global_idx - acc;
        const size_t m = lp.size();
        base_p = lp[i];
        tang = (lp[(i + 1) % m] - lp[(i + m - 1) % m]);
        if (tang.norm() > real(1e-12))
          tang.normalize();
        break;
      }
      acc += lp.size();
    }
    // Build orthonormal radial direction rotated by golden angle per seed
    vec3 up = (std::abs(tang[2]) < real(0.9)) ? vec3(0, 0, 1) : vec3(0, 1, 0);
    vec3 u = tang.cross(up).normalized();
    vec3 w = tang.cross(u).normalized();
    const real ang = real(k) * real(2.399963229728653); // golden angle
    const vec3 radial = std::cos(ang) * u + std::sin(ang) * w;

    // March outward from the core wire to find the first crossing of `iso`
    vec3 seed = base_p + real(1.2) * voxel_h * radial;
    for (int r_step = 1; r_step <= 18; ++r_step) {
      const vec3 cand = base_p + (real(r_step) * real(0.45) * voxel_h) * radial;
      if (!grid.in_bounds(cand))
        break;
      if (grid.sample(phi, cand) <= iso) {
        seed = cand;
        break;
      }
      seed = cand;
    }
    auto [proj, ok] = project_to_surface(seed, 10);
    if (ok)
      seeds.push_back(proj);
  }

  int segments = 0;
  for (size_t si = 0; si < seeds.size(); ++si) {
    vec3 p = seeds[si];
    const vec3 p_start = p;
    // Slight blue-cyan hue variation across individual magnetic field lines
    const real hue_t = (seeds.size() > 1)
                           ? real(si) / real(seeds.size() - 1)
                           : real(0.5);
    const vec4 line_col(real(0.10) + real(0.16) * hue_t,
                        real(0.48) + real(0.32) * (real(1) - hue_t),
                        real(0.96), real(1.0));

    for (int step_i = 0; step_i < cfg.field_line_steps; ++step_i) {
      if (!grid.in_bounds(p))
        break;
      const vec3 k1 = tangent_field(p);
      if (k1.squaredNorm() < real(1e-12))
        break;
      const vec3 k2 = tangent_field(p + real(0.5) * ds * k1);
      const vec3 k3 = tangent_field(p + real(0.5) * ds * k2);
      const vec3 k4 = tangent_field(p + ds * k3);
      vec3 dir = (k1 + real(2) * k2 + real(2) * k3 + k4) / real(6);
      const real dn = dir.norm();
      if (dn < real(1e-10))
        break;
      vec3 p_next = p + (ds / dn) * dir;
      auto [p_proj, ok] = project_to_surface(p_next, 3);
      if (!ok)
        break;
      if ((p_proj - p).norm() > real(3.0) * ds)
        break;
      geometry_logger::line(p, p_proj, line_col, cfg.field_line_radius);
      ++segments;
      p = p_proj;
      // Close cleanly when returning to start after a full orbit
      if (step_i > 24 && (p - p_start).norm() < real(1.3) * ds) {
        geometry_logger::line(p, p_start, line_col, cfg.field_line_radius);
        ++segments;
        break;
      }
    }
  }
    return segments;
}

// ===========================================================================
// Option A: Exact Kedia–Irvine (2013) Bateman–Hopf (p, q) Lightfield
// ===========================================================================

using cplx = std::complex<real>;

inline cplx cpow_int(cplx z, int n) {
  cplx res(real(1), real(0));
  while (n > 0) {
    if (n & 1)
      res *= z;
    z *= z;
    n >>= 1;
  }
  return res;
}

/// Exact Bateman potentials α(x,t), β(x,t) and their spatial gradients
/// (Kedia et al., PRL 111, 150404, 2013, arXiv:1302.0342).
inline void kedia_alpha_beta_grad(const vec3 &x, real t, cplx &alpha,
                                  cplx &beta, std::array<cplx, 3> &ga,
                                  std::array<cplx, 3> &gb) {
  const real r2 = x.squaredNorm();
  const cplx tmi(t, real(-1));
  const cplx D = cplx(r2, real(0)) - tmi * tmi;
  const cplx invD = cplx(real(1), real(0)) / D;
  const cplx invD2 = invD * invD;
  const cplx num_a(r2 - t * t - real(1), real(2) * x[2]);
  const cplx num_b(real(2) * x[0], real(-2) * x[1]);
  alpha = num_a * invD;
  beta = num_b * invD;
  const cplx gr[3] = {cplx(real(2) * x[0], real(0)),
                      cplx(real(2) * x[1], real(0)),
                      cplx(real(2) * x[2], real(0))};
  ga[0] = gr[0] * invD - num_a * gr[0] * invD2;
  ga[1] = gr[1] * invD - num_a * gr[1] * invD2;
  ga[2] = (gr[2] + cplx(real(0), real(2))) * invD - num_a * gr[2] * invD2;
  gb[0] = cplx(real(2), real(0)) * invD - num_b * gr[0] * invD2;
  gb[1] = cplx(real(0), real(-2)) * invD - num_b * gr[1] * invD2;
  gb[2] = -num_b * gr[2] * invD2;
}

/// Fast scalar evaluation of the exact conserved knotted-torus flux function
/// Ψ_B(x, t) = Re(α^p β^q) (satisfies B · ∇Ψ_B ≡ 0 for all t ≥ 0).
inline real kedia_psi_B(const vec3 &x, int p, int q, real t) {
  const real r2 = x.squaredNorm();
  const cplx tmi(t, real(-1));
  const cplx invD = cplx(real(1), real(0)) / (cplx(r2, real(0)) - tmi * tmi);
  const cplx alpha = cplx(r2 - t * t - real(1), real(2) * x[2]) * invD;
  const cplx beta = cplx(real(2) * x[0], real(-2) * x[1]) * invD;
  return std::real(cpow_int(alpha, p) * cpow_int(beta, q));
}

/// Evaluate exact magnetic field B = Im(∇(α^p) × ∇(β^q)), conserved flux
/// Ψ_B = Re(α^p β^q), and ∇Ψ_B at `(x, t)`.
inline void kedia_eval_B_psi(const vec3 &x, int p, int q, real t, vec3 &B_out,
                             real &psi_out, vec3 &grad_psi_out) {
  cplx a, b;
  std::array<cplx, 3> ga, gb;
  kedia_alpha_beta_grad(x, t, a, b, ga, gb);
  const cplx apm1 = cpow_int(a, p - 1);
  const cplx bqm1 = cpow_int(b, q - 1);
  const cplx ap = apm1 * a;
  const cplx bq = bqm1 * b;
  psi_out = std::real(ap * bq);

  const cplx pref = cplx(real(p * q), real(0)) * apm1 * bqm1;
  const std::array<cplx, 3> cross_ab = {
      ga[1] * gb[2] - ga[2] * gb[1],
      ga[2] * gb[0] - ga[0] * gb[2],
      ga[0] * gb[1] - ga[1] * gb[0],
  };
  for (int d = 0; d < 3; ++d) {
    B_out[d] = std::imag(pref * cross_ab[static_cast<size_t>(d)]);
    const cplx g_ab = cplx(real(p), real(0)) * apm1 * bq * ga[static_cast<size_t>(d)] +
                      cplx(real(q), real(0)) * ap * bqm1 * gb[static_cast<size_t>(d)];
    grad_psi_out[d] = std::real(g_ab);
  }
}

/// Inverse stereographic map S³ → ℝ³ matching α = (r²-1+2iz)/(r²+1), β = 2(x-iy)/(r²+1).
inline vec3 kedia_s3_to_r3(const cplx &u, const cplx &v) {
  const real denom = std::max(real(1) - std::real(u), real(1e-8));
  return vec3(std::real(v) / denom, -std::imag(v) / denom, std::imag(u) / denom);
}

/// Peak value M_{p,q} = max_{S³} |α|^p |β|^q = (p/(p+q))^{p/2} (q/(p+q))^{q/2}.
inline real kedia_peak_M(int p, int q) {
  const real rp = real(p) / real(p + q);
  const real rq = real(q) / real(p + q);
  return std::pow(rp, real(0.5) * real(p)) * std::pow(rq, real(0.5) * real(q));
}

/// Emit exact Kedia–Irvine (2013) Fig. 2 lightfield: orange (p,q) core(s),
/// nested translucent purple knotted tori Re(α^p β^q) = ±c_k, and exact RK4
/// cobalt-blue B-field lines winding around the core(s) on the inner torus.
inline knot_lightfield_mc_stats
emit_kedia_irvine_hopf(const knot_lightfield_mc_config &cfg, real time_t) {
  knot_lightfield_mc_stats stats;
  const int p = std::max(cfg.kedia_p, 1);
  const int q = std::max(cfg.kedia_q, 1);
  const int g = std::gcd(p, q);
  const real M = kedia_peak_M(p, q);
  const real scale = std::max(cfg.kedia_scale, real(1e-3));
  const bool use_dual = cfg.kedia_show_dual_cores || (g > 1);

  stats.field_min = -M;
  stats.field_max = M;

  const std::vector<real> fracs = resolve_shell_fracs(cfg);
  const int n_shells = static_cast<int>(fracs.size());
  std::vector<real> ratios(static_cast<size_t>(n_shells));
  for (int s = 0; s < n_shells; ++s)
    ratios[static_cast<size_t>(s)] =
        std::clamp(real(1) - fracs[static_cast<size_t>(s)], real(0.04), real(0.95));
  const real inner_c = ratios[0] * M;
  stats.iso_used = inner_c;

  // Choose stereographic bounding box sized to enclose the wide outer Hopf lobe
  const real R_box = (g > 1) ? real(4.8) : real(4.0);
  const vec3 bmin(-R_box, -R_box, -real(0.62) * R_box);
  const vec3 bmax(R_box, R_box, real(0.62) * R_box);

  const int N = std::clamp(cfg.grid_res, 16, 160);
  const size_t npts = static_cast<size_t>(N) * static_cast<size_t>(N) *
                      static_cast<size_t>(N);
  const vec3 step((bmax[0] - bmin[0]) / real(N - 1),
                  (bmax[1] - bmin[1]) / real(N - 1),
                  (bmax[2] - bmin[2]) / real(N - 1));
  const real voxel_h = (step[0] + step[1] + step[2]) / real(3);

  std::vector<real> psi_grid(npts);
  std::vector<real> bmag_grid(npts);
#pragma omp parallel for schedule(static)
  for (int idx_i = 0; idx_i < static_cast<int>(npts); ++idx_i) {
    const int ix = idx_i % N;
    const int iy = (idx_i / N) % N;
    const int iz = idx_i / (N * N);
    const vec3 x = bmin + vec3(real(ix) * step[0], real(iy) * step[1],
                               real(iz) * step[2]);
    vec3 B, gpsi;
    real psi;
    kedia_eval_B_psi(x, p, q, time_t, B, psi, gpsi);
    psi_grid[static_cast<size_t>(idx_i)] = psi;
    bmag_grid[static_cast<size_t>(idx_i)] = B.norm();
  }

  real b_max = real(1e-6);
  for (real v : bmag_grid)
    b_max = std::max(b_max, v);
  const real b_ref = real(0.30) * b_max;

  // 1) Extract nested translucent purple knotted tori Re(α^p β^q) = +c_s (and -c_s)
  std::vector<real> field_buf(npts);
  std::vector<vec4> col_buf(npts);
  const std::vector<int> signs = use_dual ? std::vector<int>{+1, -1}
                                          : std::vector<int>{+1};
  for (int sgn : signs) {
    for (size_t i = 0; i < npts; ++i)
      field_buf[i] = -real(sgn) * psi_grid[i];
    for (int s = 0; s < n_shells; ++s) {
      const real c_iso = ratios[static_cast<size_t>(s)] * M;
      for (size_t i = 0; i < npts; ++i) {
        const real bn =
            std::log1p(cfg.color_gain * bmag_grid[i] / b_ref) / std::log(real(4));
        col_buf[i] = knotted_torus_color(bn, s, cfg.alpha);
      }
      welded_mesh mesh(real(1e-3) * voxel_h);
      const vec3 bmin_w = scale * bmin;
      const vec3 bmax_w = scale * bmax;
      // March directly in world-scaled coordinates!
      const vec3 step_w((bmax_w[0] - bmin_w[0]) / real(N - 1),
                        (bmax_w[1] - bmin_w[1]) / real(N - 1),
                        (bmax_w[2] - bmin_w[2]) / real(N - 1));
      auto gidx = [N](int ix, int iy, int iz) -> size_t {
        return static_cast<size_t>((iz * N + iy) * N + ix);
      };
      for (int iz = 0; iz + 1 < N; ++iz) {
        for (int iy = 0; iy + 1 < N; ++iy) {
          for (int ix = 0; ix + 1 < N; ++ix) {
            std::array<vec3, 8> cp;
            std::array<real, 8> cf;
            std::array<vec4, 8> cc;
            bool any_lo = false, any_hi = false;
            for (int c = 0; c < 8; ++c) {
              const int dx = (c & 1), dy = (c >> 1) & 1, dz = (c >> 2) & 1;
              const size_t id = gidx(ix + dx, iy + dy, iz + dz);
              const real val = field_buf[id];
              cf[static_cast<size_t>(c)] = val;
              if (val < -c_iso)
                any_lo = true;
              else
                any_hi = true;
              cp[static_cast<size_t>(c)] =
                  bmin_w + vec3(real(ix + dx) * step_w[0],
                                real(iy + dy) * step_w[1],
                                real(iz + dz) * step_w[2]);
              cc[static_cast<size_t>(c)] = col_buf[id];
            }
            if (!any_lo || !any_hi)
              continue;
            for (int t = 0; t < 6; ++t) {
              std::array<vec3, 4> tp;
              std::array<real, 4> tf;
              std::array<vec4, 4> tc;
              for (int k = 0; k < 4; ++k) {
                const size_t ci = static_cast<size_t>(kKuhnTets[t][k]);
                tp[static_cast<size_t>(k)] = cp[ci];
                tf[static_cast<size_t>(k)] = cf[ci];
                tc[static_cast<size_t>(k)] = cc[ci];
              }
              march_tetrahedron(
                  tp, tf, tc, -c_iso,
                  [&](const vec3 &p0, const vec3 &p1, const vec3 &p2,
                      const vec4 &c0, const vec4 &c1, const vec4 &c2) {
                    mesh.add_tri(p0, p1, p2, c0, c1, c2);
                  });
            }
          }
        }
      }
      if (cfg.smooth_iters > 0)
        mesh.taubin_smooth(cfg.smooth_iters);
      stats.triangles_emitted += mesh.emit_to_logger();
    }
  }

  // 2) Draw exact orange (p, q) core magnetic field line(s) (Fig. 2a,d,g)
  const real ru = std::sqrt(real(p) / real(p + q));
  const real rv = std::sqrt(real(q) / real(p + q));
  const real twopi = real(2) * real(M_PI);
  const vec4 core_col(real(0.98), real(0.48), real(0.10), real(1.0));
  const int n_core_pts = 180;

  for (int sgn : signs) {
    for (int k = 0; k < g; ++k) {
      const real theta0 =
          ((sgn > 0) ? (twopi * real(k))
                     : (real(M_PI) * real(2 * k + 1))) /
          real(q);
      std::vector<vec3> core_pts(static_cast<size_t>(n_core_pts));
      for (int i = 0; i < n_core_pts; ++i) {
        const real tau = twopi * real(i) / real(n_core_pts);
        const real phi1 = real(q / g) * tau;
        const real phi2 = theta0 - real(p / g) * tau;
        const cplx u(ru * std::cos(phi1), ru * std::sin(phi1));
        const cplx v(rv * std::cos(phi2), rv * std::sin(phi2));
        core_pts[static_cast<size_t>(i)] = scale * kedia_s3_to_r3(u, v);
      }
      if (std::abs(time_t) < real(1e-6)) {
        for (int i = 0; i < n_core_pts; ++i) {
          geometry_logger::line(
              core_pts[static_cast<size_t>(i)],
              core_pts[static_cast<size_t>((i + 1) % n_core_pts)], core_col,
              cfg.kedia_core_radius);
          ++stats.field_line_segments;
        }
      }
    }
  }

  // 3) Trace exact RK4 cobalt-blue magnetic field lines on the inner torus
  //    Re(α^p β^q) = ±inner_c (Fig. 2b,e,h).
  // Solve cos(χ)^p sin(χ)^q = inner_c for χ < χ* by bisection.
  const real chi_star = std::atan(std::sqrt(real(q) / real(p)));
  real lo = real(0.02), hi = chi_star;
  for (int it = 0; it < 44; ++it) {
    const real mid = real(0.5) * (lo + hi);
    const real val =
        std::pow(std::cos(mid), real(p)) * std::pow(std::sin(mid), real(q));
    if (val < inner_c)
      lo = mid;
    else
      hi = mid;
  }
  const real chi_seed = real(0.5) * (lo + hi);
  const int n_steps = std::clamp(cfg.field_line_steps, 60, 2400);
  const int lines_per = std::clamp(cfg.kedia_lines_per_core, 1, 4);
  const real ds = real(0.035);

  auto rhs_B = [&](const vec3 &x) -> vec3 {
    vec3 B, gpsi;
    real psi;
    kedia_eval_B_psi(x, p, q, time_t, B, psi, gpsi);
    const real bn = B.norm();
    if (bn > real(1e-12))
      return B / bn;
    return vec3::Zero();
  };

  auto project_psi = [&](vec3 x, real target_psi, int iters) -> vec3 {
    for (int it = 0; it < iters; ++it) {
      vec3 B, gpsi;
      real psi;
      kedia_eval_B_psi(x, p, q, time_t, B, psi, gpsi);
      const real err = psi - target_psi;
      const real g2 = gpsi.squaredNorm();
      if (g2 < real(1e-16) || std::abs(err) < real(1e-9))
        break;
      x -= (err / g2) * gpsi;
    }
    return x;
  };

  for (int sgn : signs) {
    const real target_psi = real(sgn) * inner_c;
    for (int k = 0; k < g; ++k) {
      const real theta0_base =
          ((sgn > 0) ? (twopi * real(k))
                     : (real(M_PI) * real(2 * k + 1))) /
          real(q);
      for (int li = 0; li < lines_per; ++li) {
        const real tau0 = twopi * real(li) / real(lines_per);
        const real phi1 = real(q / g) * tau0;
        const real phi2 = theta0_base - real(p / g) * tau0;
        const cplx u(std::cos(chi_seed) * std::cos(phi1),
                     std::cos(chi_seed) * std::sin(phi1));
        const cplx v(std::sin(chi_seed) * std::cos(phi2),
                     std::sin(chi_seed) * std::sin(phi2));
        vec3 pt = project_psi(kedia_s3_to_r3(u, v), target_psi, 8);
        const vec3 pt_start = pt;
        const vec4 line_col(real(0.10) + real(0.12) * real(li),
                            real(0.48) + real(0.16) * real(li % 2), real(0.98),
                            real(1.0));
        for (int step_i = 0; step_i < n_steps; ++step_i) {
          const vec3 k1 = rhs_B(pt);
          if (k1.squaredNorm() < real(1e-12))
            break;
          const vec3 k2 = rhs_B(pt + real(0.5) * ds * k1);
          const vec3 k3 = rhs_B(pt + real(0.5) * ds * k2);
          const vec3 k4 = rhs_B(pt + ds * k3);
          vec3 dir = (k1 + real(2) * k2 + real(2) * k3 + k4) / real(6);
          const real dn = dir.norm();
          if (dn < real(1e-10))
            break;
          vec3 pt_next = project_psi(pt + (ds / dn) * dir, target_psi, 2);
          if (pt_next.norm() > real(1.35) * R_box)
            break;
          geometry_logger::line(scale * pt, scale * pt_next, line_col,
                                cfg.field_line_radius);
          ++stats.field_line_segments;
          pt = pt_next;
          if (step_i > 80 && (pt - pt_start).norm() < real(1.3) * ds) {
            geometry_logger::line(scale * pt, scale * pt_start, line_col,
                                  cfg.field_line_radius);
            ++stats.field_line_segments;
            break;
          }
        }
      }
    }
  }
  return stats;
}

// ===========================================================================
// Option B: Generalized Hopf-Torus Foliation on Any Dynamic Knot/Link γ(t)
// ===========================================================================

/// Compute exact discrete Gauss writhe Wr(γ) of a closed polyline.
inline real closed_loop_writhe(const std::vector<vec3> &lp) {
  const size_t m = lp.size();
  if (m < 4)
    return real(0);
  std::vector<vec3> mid(m), dvec(m);
  for (size_t i = 0; i < m; ++i) {
    const vec3 &a = lp[i];
    const vec3 &b = lp[(i + 1) % m];
    mid[i] = real(0.5) * (a + b);
    dvec[i] = b - a;
  }
  real sum = real(0);
  for (size_t i = 0; i < m; ++i) {
    for (size_t j = i + 2; j < m; ++j) {
      if (i == 0 && j == m - 1)
        continue;
      const vec3 r = mid[i] - mid[j];
      const real r2 = r.squaredNorm();
      if (r2 < real(1e-18))
        continue;
      const real inv_r3 = real(1) / (r2 * std::sqrt(r2));
      sum += dvec[i].cross(dvec[j]).dot(r) * inv_r3;
    }
  }
  // Factor 2 for (i,j) + (j,i), divided by 4π => 1/(2π)
  return sum / (real(2) * real(M_PI));
}

/// Minimum non-adjacent strand clearance d_min across all loops.
inline real min_strand_clearance(const std::vector<std::vector<vec3>> &loops) {
  real d2_min = std::numeric_limits<real>::infinity();
  for (size_t li = 0; li < loops.size(); ++li) {
    const auto &A = loops[li];
    const size_t ma = A.size();
    for (size_t lj = li; lj < loops.size(); ++lj) {
      const auto &B = loops[lj];
      const size_t mb = B.size();
      for (size_t i = 0; i < ma; ++i) {
        const size_t j_start = (li == lj) ? (i + 1) : 0;
        for (size_t j = j_start; j < mb; ++j) {
          if (li == lj) {
            const size_t diff = std::min(j - i, ma - (j - i));
            if (diff <= 4)
              continue;
          }
          const real d2 = (A[i] - B[j]).squaredNorm();
          if (d2 < d2_min)
            d2_min = d2;
        }
      }
    }
  }
  return std::isfinite(d2_min) ? std::sqrt(d2_min) : real(0.3);
}

/// Emit generalized Hopf-torus foliation around any live dynamic knot/link:
/// clearance-safe nested translucent purple knotted tori + sweeping cobalt-blue
/// (p, q) Hopf-winding magnetic field lines locked to the Călugăreanu
/// zero-linking Seifert frame (Tw = -Wr, Dennis & Hannay 2005).
inline knot_lightfield_mc_stats
emit_hopf_torus_foliation(const std::vector<std::vector<vec3>> &raw_loops,
                          const knot_lightfield_mc_config &cfg) {
  knot_lightfield_mc_stats stats;
  if (raw_loops.empty())
    return stats;

  const auto loops = subsample_loops(raw_loops, cfg.max_curve_edges);
  if (loops.empty())
    return stats;

  vec3 bmin = vec3::Constant(std::numeric_limits<real>::infinity());
  vec3 bmax = vec3::Constant(-std::numeric_limits<real>::infinity());
  for (const auto &lp : loops) {
    for (const auto &p : lp) {
      bmin = bmin.cwiseMin(p);
      bmax = bmax.cwiseMax(p);
    }
  }
  const real max_span =
      std::max({bmax[0] - bmin[0], bmax[1] - bmin[1], bmax[2] - bmin[2], real(1e-3)});
  const real d_min = min_strand_clearance(loops);
  const real r_max =
      std::clamp(real(0.42) * d_min, real(0.032), real(0.20) * max_span);

  const std::vector<real> fracs = resolve_shell_fracs(cfg);
  const int n_shells = static_cast<int>(fracs.size());
  std::vector<real> r_ratios(static_cast<size_t>(n_shells));
  for (int s = 0; s < n_shells; ++s)
    r_ratios[static_cast<size_t>(s)] = real(1.6) * fracs[static_cast<size_t>(s)];
  const int n_pol = std::clamp(cfg.hopf_torus_pol_res, 10, 48);
  const int wp = std::max(cfg.hopf_wind_p, 1);
  const int wq = std::max(cfg.hopf_wind_q, 1);
  const int lines_per = std::clamp(cfg.hopf_lines_per_core, 1, 8);
  const real twopi = real(2) * real(M_PI);

  stats.iso_used = r_ratios[0] * r_max;
  stats.field_min = real(0);
  stats.field_max = r_max;

  for (const auto &lp : loops) {
    const size_t m = lp.size();
    if (m < 4)
      continue;

    // Arc lengths & unit tangents
    std::vector<real> cum_s(m + 1, real(0));
    std::vector<vec3> T(m);
    for (size_t i = 0; i < m; ++i) {
      cum_s[i + 1] = cum_s[i] + (lp[(i + 1) % m] - lp[i]).norm();
      vec3 ti = lp[(i + 1) % m] - lp[(i + m - 1) % m];
      const real tn = ti.norm();
      T[i] = (tn > real(1e-12)) ? (ti / tn) : vec3(1, 0, 0);
    }
    const real L = std::max(cum_s[m], real(1e-9));

    // Bishop parallel-transported frame around closed loop
    std::vector<vec3> e1B(m), e2B(m);
    vec3 up = (std::abs(T[0][2]) < real(0.9)) ? vec3(0, 0, 1) : vec3(0, 1, 0);
    e1B[0] = (up - up.dot(T[0]) * T[0]).normalized();
    e2B[0] = T[0].cross(e1B[0]).normalized();

    auto transport = [](const vec3 &v, const vec3 &t0, const vec3 &t1) -> vec3 {
      const vec3 axis = t0.cross(t1);
      const real s = axis.norm();
      const real c = std::clamp(t0.dot(t1), real(-1), real(1));
      if (s < real(1e-12))
        return (c < real(0)) ? -v : v;
      const vec3 k = axis / s;
      // Rodrigues rotation of v around k by atan2(s, c)
      return v * c + k.cross(v) * s + k * (k.dot(v) * (real(1) - c));
    };

    for (size_t i = 0; i + 1 < m; ++i) {
      vec3 u = transport(e1B[i], T[i], T[i + 1]);
      u -= u.dot(T[i + 1]) * T[i + 1];
      e1B[i + 1] = u.normalized();
      e2B[i + 1] = T[i + 1].cross(e1B[i + 1]).normalized();
    }
    vec3 e1_end = transport(e1B[m - 1], T[m - 1], T[0]);
    e1_end -= e1_end.dot(T[0]) * T[0];
    e1_end.normalize();
    const real holonomy = std::atan2(e1_end.dot(e2B[0]), e1_end.dot(e1B[0]));

    // Călugăreanu zero-linking Seifert frame: Tw_0 = -holonomy/(2π),
    // integer linking number n0 = round(Tw_0 + Wr) => subtract 2π n0 to get Lk = 0.
    const real wr = closed_loop_writhe(lp);
    const real tw0 = -holonomy / twopi;
    const real n0 = std::round(tw0 + wr);
    const real total_rot = -holonomy - twopi * n0;

    std::vector<vec3> e1S(m), e2S(m);
    for (size_t i = 0; i < m; ++i) {
      const real ang = total_rot * (cum_s[i] / L);
      const real ca = std::cos(ang), sa = std::sin(ang);
      e1S[i] = ca * e1B[i] + sa * e2B[i];
      e2S[i] = -sa * e1B[i] + ca * e2B[i];
    }

    // 1) Sweep nested translucent purple knotted tori around this loop
    for (int s = 0; s < n_shells; ++s) {
      const real R = r_ratios[static_cast<size_t>(s)] * r_max;
      for (size_t i = 0; i < m; ++i) {
        const size_t in = (i + 1) % m;
        // Subtle curvature-modulated purple intensity along the tube
        const real bend = std::min((T[in] - T[i]).norm() * real(2.5), real(1));
        const vec4 col = knotted_torus_color(real(0.35) + real(0.55) * bend, s,
                                             cfg.alpha);
        for (int j = 0; j < n_pol; ++j) {
          const int jn = (j + 1) % n_pol;
          const real a0 = twopi * real(j) / real(n_pol);
          const real a1 = twopi * real(jn) / real(n_pol);
          const real c0 = std::cos(a0), s0 = std::sin(a0);
          const real c1 = std::cos(a1), s1 = std::sin(a1);

          const vec3 p00 = lp[i] + R * (c0 * e1S[i] + s0 * e2S[i]);
          const vec3 p01 = lp[i] + R * (c1 * e1S[i] + s1 * e2S[i]);
          const vec3 p10 = lp[in] + R * (c0 * e1S[in] + s0 * e2S[in]);
          const vec3 p11 = lp[in] + R * (c1 * e1S[in] + s1 * e2S[in]);

          geometry_logger::tri(p00, p10, p11, col, col, col);
          geometry_logger::tri(p00, p11, p01, col, col, col);
          stats.triangles_emitted += 2;
        }
      }
    }

    // 2) Trace sweeping cobalt-blue (wp, wq) Hopf-winding magnetic field lines
    //    locked to the Seifert-framed inner knotted torus (radius R0).
    const real R0 = r_ratios[0] * r_max * real(1.015);
    const int samples_per_lap = std::max(static_cast<int>(m) * 2, 160);
    const int total_samples = wp * samples_per_lap;
    const real q_over_p = real(wq) / real(wp);

    auto eval_torus_pt = [&](real u_frac, real theta) -> vec3 {
      const real f = u_frac - std::floor(u_frac);
      const real s_target = f * L;
      auto it = std::upper_bound(cum_s.begin(), cum_s.end(), s_target);
      size_t seg =
          (it == cum_s.begin())
              ? 0
              : std::min(static_cast<size_t>(it - cum_s.begin() - 1), m - 1);
      const size_t seg_n = (seg + 1) % m;
      const real seg_l = std::max(cum_s[seg + 1] - cum_s[seg], real(1e-12));
      const real t = std::clamp((s_target - cum_s[seg]) / seg_l, real(0), real(1));
      const vec3 pos = (real(1) - t) * lp[seg] + t * lp[seg_n];
      vec3 e1 = (real(1) - t) * e1S[seg] + t * e1S[seg_n];
      vec3 e2 = (real(1) - t) * e2S[seg] + t * e2S[seg_n];
      const real n1 = e1.norm(), n2 = e2.norm();
      if (n1 > real(1e-12))
        e1 /= n1;
      if (n2 > real(1e-12))
        e2 /= n2;
      return pos + R0 * (std::cos(theta) * e1 + std::sin(theta) * e2);
    };

    for (int li = 0; li < lines_per; ++li) {
      const real theta0 = twopi * real(li) / real(lines_per);
      const real ht =
          (lines_per > 1) ? real(li) / real(lines_per - 1) : real(0.5);
      const vec4 line_col(real(0.10) + real(0.14) * ht,
                          real(0.46) + real(0.30) * (real(1) - ht), real(0.98),
                          real(1.0));
      vec3 prev = eval_torus_pt(real(0), theta0);
      for (int k = 1; k <= total_samples; ++k) {
        const real u = real(wp) * real(k) / real(total_samples);
        const real theta = theta0 + twopi * q_over_p * u;
        const vec3 cur = eval_torus_pt(u, theta);
        geometry_logger::line(prev, cur, line_col, cfg.field_line_radius);
        ++stats.field_line_segments;
        prev = cur;
      }
    }
  }
  return stats;
}

// ===========================================================================
// Volumetric S³ Conformal Clebsch / Kedia–Foster–Dennis–Irvine (2016) Field
//   Lift γ(t) ⊂ ℝ³ stereographically to S³ ⊂ ℝ⁴ so ρ_S3(x) = const yields
//   sweeping Möbius-sphere / Dupin-cyclide Hopf lobes (exact Clifford/Hopf
//   tori |β| = const when γ unknots to a circle!), with exact divergence-free
//   magnetic field:
//     B(x) = ∇ρ_S3(x) × (p ∇θ(x) - q ∇φ_lon(x)).
// ===========================================================================

struct clebsch_curve_field {
  struct seg_t {
    vec4 Pa, Pb, Pab; // stereographic S³ segment endpoints & chord
    real Pab2;
    vec4 qmid;        // normalized S³ segment midpoint q_j ∈ S³
    vec4 omega;       // left-trivialized Lie-algebra tangent ω_j = q̄_j · (Pb - Pa) ∈ Im(ℍ)
    vec3 mid, T;      // normalized ℝ³ segment midpoint & unit tangent (for Biot–Savart ∇θ)
    real len;
    real phi0;        // 2π * s_a / L_loop
    real dphi;        // 2π * len / L_loop
  };

  vec3 center = vec3::Zero();
  real R_rms = real(1.0);
  real inv_R = real(1.0);
  std::vector<seg_t> segs;
  real beta_s3 = real(6.0);
  real core_a2 = real(1e-3);

  /// Quaternion product in (x, y, z, w) layout matching `lift_s3` (w = scalar).
  static vec4 qmul_xyzw(const vec4 &a, const vec4 &b) {
    const vec3 av = a.head<3>();
    const vec3 bv = b.head<3>();
    const real aw = a[3];
    const real bw = b[3];
    const vec3 v = aw * bv + bw * av + av.cross(bv);
    return vec4(v[0], v[1], v[2], aw * bw - av.dot(bv));
  }

  /// Quaternion conjugate in (x, y, z, w) layout.
  static vec4 qconj_xyzw(const vec4 &a) {
    return vec4(-a[0], -a[1], -a[2], a[3]);
  }

  /// Stereographic lift ℝ³ → S³ ⊂ ℝ⁴: P(u) = (2u/(|u|²+1), (|u|²-1)/(|u|²+1)).
  static vec4 lift_s3(const vec3 &u) {
    const real r2 = u.squaredNorm();
    const real inv = real(1) / (r2 + real(1));
    return vec4(real(2) * u[0] * inv, real(2) * u[1] * inv,
                real(2) * u[2] * inv, (r2 - real(1)) * inv);
  }

  /// Inverse stereographic projection S³ → ℝ³: u(q) = q.xyz / (1 - q.w).
  static vec3 proj_s3(const vec4 &q) {
    const real denom = std::max(real(1) - q[3], real(1e-6));
    return q.head<3>() / denom;
  }

  /// Stereographic lift P(u) and its 4×3 Jacobian dP/du.
  static void lift_s3_jac(const vec3 &u, vec4 &P, Eigen::Matrix<real, 4, 3> &J) {
    const real r2 = u.squaredNorm();
    const real inv = real(1) / (r2 + real(1));
    const real inv2 = inv * inv;
    P = vec4(real(2) * u[0] * inv, real(2) * u[1] * inv,
             real(2) * u[2] * inv, (r2 - real(1)) * inv);
    J.topRows<3>() =
        real(2) * inv * mat3::Identity() - real(4) * inv2 * (u * u.transpose());
    J.row(3) = real(4) * inv2 * u.transpose();
  }

  void build(const std::vector<std::vector<vec3>> &loops, real beta_in,
             real core_a_norm) {
    segs.clear();
    beta_s3 = std::max(beta_in, real(1.0));
    core_a2 = core_a_norm * core_a_norm;

    // Normalize loops around centroid with unit RMS radius so the knot sits on
    // the equator of S³ (where stereographic projection creates classic Hopf lobes!)
    vec3 c_acc = vec3::Zero();
    size_t n_tot = 0;
    for (const auto &lp : loops) {
      for (const auto &p : lp) {
        c_acc += p;
        ++n_tot;
      }
    }
    if (n_tot < 3)
      return;
    center = c_acc / static_cast<real>(n_tot);
    real r2_acc = real(0);
    for (const auto &lp : loops) {
      for (const auto &p : lp)
        r2_acc += (p - center).squaredNorm();
    }
    R_rms = std::max(std::sqrt(r2_acc / static_cast<real>(n_tot)), real(1e-4));
    inv_R = real(1) / R_rms;

    const real twopi = real(2) * real(M_PI);
    for (const auto &lp : loops) {
      const size_t m = lp.size();
      if (m < 3)
        continue;
      std::vector<vec3> npts(m);
      for (size_t i = 0; i < m; ++i)
        npts[i] = (lp[i] - center) * inv_R;
      std::vector<real> cum(m + 1, real(0));
      for (size_t i = 0; i < m; ++i)
        cum[i + 1] = cum[i] + (npts[(i + 1) % m] - npts[i]).norm();
      const real L = cum[m];
      if (L < real(1e-12))
        continue;
      for (size_t i = 0; i < m; ++i) {
        const vec3 &pa = npts[i];
        const vec3 &pb = npts[(i + 1) % m];
        const vec3 ab = pb - pa;
        const real len = ab.norm();
        if (len < real(1e-12))
          continue;
        const vec4 Pa = lift_s3(pa);
        const vec4 Pb = lift_s3(pb);
        const vec4 Pab = Pb - Pa;
        const real Pab2 = Pab.squaredNorm();
        if (Pab2 < real(1e-16))
          continue;
        vec4 qmid = Pa + Pb;
        const real qmn = qmid.norm();
        qmid = (qmn > real(1e-12)) ? (qmid / qmn) : Pa;
        vec4 omega = qmul_xyzw(qconj_xyzw(qmid), Pab);
        omega[3] = real(0);
        segs.push_back({Pa, Pb, Pab, Pab2, qmid, omega, real(0.5) * (pa + pb),
                        ab / len, len, twopi * cum[i] / L, twopi * len / L});
      }
    }
  }

  vec3 to_norm(const vec3 &x_world) const { return (x_world - center) * inv_R; }
  vec3 to_world(const vec3 &u_norm) const { return center + R_rms * u_norm; }

  /// Fast scalar S³ conformal radial field ρ_S3(u) + Biot–Savart |∇θ(u)| in
  /// normalized coordinates `u = (x - center) / R_rms`.
  void eval_rho_and_bmag_norm(const vec3 &u, real &rho_out,
                              real &bmag_out) const {
    const size_t ns = segs.size();
    if (ns == 0) {
      rho_out = real(0);
      bmag_out = real(0);
      return;
    }
    const vec4 Pu = lift_s3(u);
    real dmin = std::numeric_limits<real>::infinity();
    std::vector<real> ds(ns);
    vec3 gtheta = vec3::Zero();
    for (size_t j = 0; j < ns; ++j) {
      const auto &sg = segs[j];
      const real t = std::clamp((Pu - sg.Pa).dot(sg.Pab) / sg.Pab2, real(0), real(1));
      const vec4 diff = Pu - (sg.Pa + t * sg.Pab);
      const real d = std::sqrt(diff.squaredNorm() + real(1e-12));
      ds[j] = d;
      if (d < dmin)
        dmin = d;
      const vec3 r = u - sg.mid;
      const real s = r.squaredNorm() + core_a2;
      gtheta += (real(0.5) * sg.len / (s * std::sqrt(s))) * sg.T.cross(r);
    }
    real sum_e = real(0);
    for (size_t j = 0; j < ns; ++j)
      sum_e += std::exp(-beta_s3 * (ds[j] - dmin));
    rho_out = dmin - std::log(std::max(sum_e, real(1e-30))) / beta_s3;
    bmag_out = gtheta.norm();
  }

  /// World-coordinate convenience wrapper (used by tests).
  void eval_rho_and_bmag(const vec3 &x_world, real &rho_out,
                         real &bmag_out) const {
    eval_rho_and_bmag_norm(to_norm(x_world), rho_out, bmag_out);
  }

  /// Exact continuous volumetric S³-conformal Clebsch magnetic field in
  /// normalized coordinates `u`:
  ///   B(u) = ∇ρ_S3(u) × (p ∇θ(u) - q ∇φ_lon(u)),
  /// satisfying B · ∇ρ_S3 ≡ 0 identically to machine precision.
  void eval_B_rho_grad_norm(const vec3 &u, real p_w, real q_w, vec3 &B_out,
                            real &rho_out, vec3 &grad_rho_out,
                            vec3 *grad_theta_out = nullptr,
                            vec3 *grad_phi_out = nullptr) const {
    const size_t ns = segs.size();
    if (ns == 0) {
      B_out = vec3::Zero();
      rho_out = real(0);
      grad_rho_out = vec3::Zero();
      return;
    }

    vec4 Pu;
    Eigen::Matrix<real, 4, 3> Ju;
    lift_s3_jac(u, Pu, Ju);

    std::vector<real> d_arr(ns), t_arr(ns), phi_arr(ns);
    std::vector<vec4> gd_P_arr(ns);
    real dmin = std::numeric_limits<real>::infinity();
    vec3 grad_theta = vec3::Zero();

    for (size_t j = 0; j < ns; ++j) {
      const auto &sg = segs[j];
      const real t = std::clamp((Pu - sg.Pa).dot(sg.Pab) / sg.Pab2, real(0), real(1));
      const vec4 diff = Pu - (sg.Pa + t * sg.Pab);
      const real d = std::sqrt(diff.squaredNorm() + real(1e-12));
      d_arr[j] = d;
      t_arr[j] = t;
      phi_arr[j] = sg.phi0 + t * sg.dphi;
      gd_P_arr[j] = diff / d;
      if (d < dmin)
        dmin = d;

      const vec3 r = u - sg.mid;
      const real s = r.squaredNorm() + core_a2;
      grad_theta += (real(0.5) * sg.len / (s * std::sqrt(s))) * sg.T.cross(r);
    }

    std::vector<real> w_arr(ns);
    real sum_e = real(0);
    for (size_t j = 0; j < ns; ++j) {
      const real e = std::exp(-beta_s3 * (d_arr[j] - dmin));
      w_arr[j] = e;
      sum_e += e;
    }
    const real inv_sum = real(1) / std::max(sum_e, real(1e-30));
    rho_out = dmin - std::log(std::max(sum_e, real(1e-30))) / beta_s3;

    vec4 grad_rho_P = vec4::Zero();
    cplx Z(real(0), real(0));
    for (size_t j = 0; j < ns; ++j) {
      const real w = w_arr[j] * inv_sum;
      w_arr[j] = w;
      grad_rho_P += w * gd_P_arr[j];
      if (w > real(1e-14))
        Z += cplx(w * std::cos(phi_arr[j]), w * std::sin(phi_arr[j]));
    }

    // Exact analytic ∇_P Z in ℝ⁴ -> pulled back via Juᵀ to ℝ³
    std::array<cplx, 4> grad_Z_P = {cplx(0, 0), cplx(0, 0), cplx(0, 0),
                                    cplx(0, 0)};
    for (size_t j = 0; j < ns; ++j) {
      const real w = w_arr[j];
      if (w <= real(1e-14))
        continue;
      const auto &sg = segs[j];
      const cplx eip(std::cos(phi_arr[j]), std::sin(phi_arr[j]));
      const cplx ieip(-eip.imag(), eip.real());
      const vec4 dw_P = (-beta_s3 * w) * (gd_P_arr[j] - grad_rho_P);
      const bool interior =
          (t_arr[j] > real(1e-12) && t_arr[j] < real(1) - real(1e-12));
      const vec4 dphi_dP =
          interior ? vec4((sg.dphi / sg.Pab2) * sg.Pab) : vec4::Zero();
      for (int k = 0; k < 4; ++k) {
        grad_Z_P[static_cast<size_t>(k)] +=
            dw_P[k] * eip + (w * dphi_dP[k]) * ieip;
      }
    }

    vec4 grad_phi_P = vec4::Zero();
    const real Z2 = std::norm(Z);
    if (Z2 > real(1e-14)) {
      const cplx invZ = std::conj(Z) / Z2;
      for (int k = 0; k < 4; ++k)
        grad_phi_P[k] = std::imag(grad_Z_P[static_cast<size_t>(k)] * invZ);
    }

    grad_rho_out = Ju.transpose() * grad_rho_P;
    const vec3 grad_phi = Ju.transpose() * grad_phi_P;
    B_out = grad_rho_out.cross(p_w * grad_theta - q_w * grad_phi);
    if (grad_theta_out)
      *grad_theta_out = grad_theta;
    if (grad_phi_out)
      *grad_phi_out = grad_phi;
  }

  /// World-coordinate wrapper (gradients scaled by 1/R_rms).
  void eval_B_rho_grad(const vec3 &x_world, real p_w, real q_w, vec3 &B_out,
                       real &rho_out, vec3 &grad_rho_out) const {
    eval_B_rho_grad_norm(to_norm(x_world), p_w, q_w, B_out, rho_out,
                         grad_rho_out);
    grad_rho_out *= inv_R;
    B_out *= inv_R * inv_R;
  }

  /// Evaluate S³ chordal smooth-min ρ_S3(q) and its intrinsic tangent gradient
  /// n_s3 = ∇_S3 ρ_S3(q) ∈ T_q S³ (zero heap allocations).
  void eval_rho_and_n_s3(const vec4 &q, real &rho_out, vec4 &n_s3_out) const {
    const size_t ns = segs.size();
    if (ns == 0) {
      rho_out = real(0);
      n_s3_out = vec4::Zero();
      return;
    }
    real dmin = std::numeric_limits<real>::infinity();
    for (size_t j = 0; j < ns; ++j) {
      const auto &sg = segs[j];
      const real t =
          std::clamp((q - sg.Pa).dot(sg.Pab) / sg.Pab2, real(0), real(1));
      const vec4 diff = q - (sg.Pa + t * sg.Pab);
      const real d = std::sqrt(diff.squaredNorm() + real(1e-12));
      if (d < dmin)
        dmin = d;
    }
    real sum_e = real(0);
    vec4 g4 = vec4::Zero();
    for (size_t j = 0; j < ns; ++j) {
      const auto &sg = segs[j];
      const real t =
          std::clamp((q - sg.Pa).dot(sg.Pab) / sg.Pab2, real(0), real(1));
      const vec4 diff = q - (sg.Pa + t * sg.Pab);
      const real d = std::sqrt(diff.squaredNorm() + real(1e-12));
      const real e = std::exp(-beta_s3 * (d - dmin));
      sum_e += e;
      g4 += (e / d) * diff;
    }
    const real inv_sum = real(1) / std::max(sum_e, real(1e-30));
    rho_out = dmin - std::log(std::max(sum_e, real(1e-30))) / beta_s3;
    g4 *= inv_sum;
    n_s3_out = g4 - g4.dot(q) * q;
  }

  /// Pure-imaginary quaternionic Hopf Lie-algebra field on S³ ≅ Sp(1):
  ///   W(q) = Σ_j ω_j / (||q - q_mid,j||² + a²)^(p/2) ∈ Im(ℍ).
  /// Reduces to constant W ∝ -k (exact Villarceau Hopf circles) on a circle!
  vec4 eval_quat_hopf_W(const vec4 &q, real p_pow) const {
    vec4 W = vec4::Zero();
    const real half_p = real(0.5) * p_pow;
    for (const auto &sg : segs) {
      const real r2 = (q - sg.qmid).squaredNorm() + core_a2;
      const real wt = std::pow(r2, -half_p);
      W += wt * sg.omega;
    }
    W[3] = real(0);
    return W;
  }

  /// Unit tangent in T_q S³ obtained by intersecting the S³ quaternionic Hopf
  /// field v_Hopf(q) = q · W(q) with the level set {ρ_S3(q) = const}, with
  /// optional Hodge-star helical tilt angle `tilt` inside T_q S³ ∩ T_q{ρ_S3=c}.
  vec4 eval_quat_iso_tangent(const vec4 &q_in, real p_pow, real tilt,
                             bool lock_to_iso) const {
    const real qn = q_in.norm();
    if (qn < real(1e-12) || segs.empty())
      return vec4::Zero();
    const vec4 q = q_in / qn;
    const vec4 W = eval_quat_hopf_W(q, p_pow);
    vec4 v = qmul_xyzw(q, W);
    v -= v.dot(q) * q;
    if (!lock_to_iso) {
      const real vn = v.norm();
      return (vn > real(1e-12)) ? vec4(v / vn) : vec4::Zero();
    }
    real rho_val = real(0);
    vec4 n_s3 = vec4::Zero();
    eval_rho_and_n_s3(q, rho_val, n_s3);
    const real nn = n_s3.norm();
    if (nn < real(1e-12)) {
      const real vn = v.norm();
      return (vn > real(1e-12)) ? vec4(v / vn) : vec4::Zero();
    }
    const vec4 n_hat = n_s3 / nn;
    vec4 v_tan = v - v.dot(n_hat) * n_hat;
    v_tan -= v_tan.dot(q) * q;
    real vn = v_tan.norm();
    if (vn < real(1e-12)) {
      // Degenerate alignment fallback: pick orthogonal tangent in T_q S³ ∩ T_q{ρ=c}
      const vec3 an = qmul_xyzw(qconj_xyzw(q), n_hat).head<3>();
      vec3 ref = (std::abs(an[2]) < real(0.9)) ? vec3(0, 0, 1) : vec3(1, 0, 0);
      vec3 cr = an.cross(ref);
      v_tan = qmul_xyzw(q, vec4(cr[0], cr[1], cr[2], real(0)));
      v_tan -= v_tan.dot(q) * q;
      v_tan -= v_tan.dot(n_hat) * n_hat;
      vn = v_tan.norm();
      if (vn < real(1e-12))
        return vec4::Zero();
    }
    vec4 v1 = v_tan / vn;
    if (std::abs(tilt) > real(1e-12)) {
      const vec3 an = qmul_xyzw(qconj_xyzw(q), n_hat).head<3>();
      const vec3 av = qmul_xyzw(qconj_xyzw(q), v1).head<3>();
      const vec3 cr = an.cross(av);
      vec4 v2 = qmul_xyzw(q, vec4(cr[0], cr[1], cr[2], real(0)));
      v2 -= v2.dot(q) * q;
      v2 -= v2.dot(n_hat) * n_hat;
      const real v2n = v2.norm();
      if (v2n > real(1e-12)) {
        v2 /= v2n;
        v1 = std::cos(tilt) * v1 + std::sin(tilt) * v2;
        v1 -= v1.dot(q) * q;
        v1 -= v1.dot(n_hat) * n_hat;
        const real v1n = v1.norm();
        if (v1n > real(1e-12))
          v1 /= v1n;
      }
    }
    return v1;
  }

  /// Intrinsic S³ Newton projection onto the isosurface {ρ_S3(q) = target_rho}.
  std::pair<vec4, bool> project_iso_s3(vec4 q, real target_rho,
                                       int iters = 4) const {
    const real qn0 = q.norm();
    if (qn0 < real(1e-12))
      return {vec4(0, 0, 0, 1), false};
    q /= qn0;
    for (int it = 0; it < iters; ++it) {
      real rv = real(0);
      vec4 n_s3 = vec4::Zero();
      eval_rho_and_n_s3(q, rv, n_s3);
      const real err = rv - target_rho;
      if (std::abs(err) < real(1e-6))
        return {q, true};
      const real g2 = n_s3.squaredNorm();
      if (g2 < real(1e-14))
        return {q, false};
      vec4 delta = (err / g2) * n_s3;
      const real dn = delta.norm();
      if (dn > real(0.25))
        delta *= real(0.25) / dn;
      q = (q - delta).normalized();
    }
    real rv = real(0);
    vec4 n_s3 = vec4::Zero();
    eval_rho_and_n_s3(q, rv, n_s3);
    return {q, std::abs(rv - target_rho) < real(0.05)};
  }
};

/// Emit volumetric S³-conformal Clebsch / Kedia-2016 knotted magnetic field
/// directly on ANY live dynamic knot/link γ(t):
///   - nested translucent purple Möbius-sphere / Dupin-cyclide Hopf lobes
///     ρ_S3(x) = c_k (pinched tight through the core, ballooning outward into
///     sweeping Hopf lobes — exact Clifford/Hopf tori when γ unknots to a circle!),
///   - continuous 3D RK4 cobalt-blue magnetic field lines of
///     B(x) = ∇ρ_S3(x) × (p ∇θ(x) - q ∇φ_lon(x)) sweeping around both the inner
///     knotted lobe and the wide outer Möbius-sphere Hopf lobe!
inline knot_lightfield_mc_stats
emit_clebsch_knotted_field(const std::vector<std::vector<vec3>> &raw_loops,
                           const knot_lightfield_mc_config &cfg) {
  knot_lightfield_mc_stats stats;
  if (raw_loops.empty())
    return stats;

  const auto loops = subsample_loops(raw_loops, cfg.max_curve_edges);
  if (loops.empty())
    return stats;

  clebsch_curve_field field;
  const real beta_s3 = std::clamp(cfg.clebsch_smooth_sharpness, real(2.0), real(20.0));
  field.build(loops, beta_s3, real(0.035));
  if (field.segs.empty())
    return stats;

  // Measure ρ_S3 on the core knot vs the S³ dual axis (origin & outer poles)
  // so our nested shells span from conformal inner knotted lobes all the way
  // out to sweeping Möbius-sphere Hopf lobes!
  std::vector<real> curve_rhos;
  for (const auto &lp : loops) {
    const size_t stride = std::max<size_t>(1, lp.size() / 24);
    for (size_t i = 0; i < lp.size(); i += stride) {
      real rv, bv;
      field.eval_rho_and_bmag_norm(field.to_norm(lp[i]), rv, bv);
      curve_rhos.push_back(rv);
    }
  }
  if (curve_rhos.empty())
    return stats;
  std::nth_element(curve_rhos.begin(), curve_rhos.begin() + curve_rhos.size() / 2,
                   curve_rhos.end());
  const real rho_curve = curve_rhos[curve_rhos.size() / 2];

  // Probe the S³ funnel / dual-axis ceiling (origin + 6 axis probes at r=1.5)
  real rho_ref = rho_curve + real(0.65);
  {
    const std::array<vec3, 7> axis_probes = {
        vec3(0, 0, 0),       vec3(0, 0, 1.4),  vec3(0, 0, -1.4),
        vec3(0, 1.4, 0),     vec3(0, -1.4, 0), vec3(1.4, 0, 0),
        vec3(-1.4, 0, 0),
    };
    real best = rho_curve + real(0.35);
    for (const vec3 &pr : axis_probes) {
      real rv, bv;
      field.eval_rho_and_bmag_norm(pr, rv, bv);
      best = std::max(best, rv);
    }
    rho_ref = best;
  }
  const real rho_span = std::max(rho_ref - rho_curve, real(0.25));

  // Nested conformal Hopf-lobe fractions of [rho_curve, rho_ref] from config `shell_fracs`.
  const std::vector<real> fracs = resolve_shell_fracs(cfg);
  const int n_shells = static_cast<int>(fracs.size());
  const real lobe_s = std::clamp(cfg.clebsch_lobe_scale, real(0.4), real(1.45));
  std::vector<real> isos(static_cast<size_t>(n_shells));
  real max_f = real(0.35);
  for (int s = 0; s < n_shells; ++s) {
    const real f = std::clamp(fracs[static_cast<size_t>(s)] * lobe_s,
                              real(0.04), real(0.94));
    max_f = std::max(max_f, f);
    isos[static_cast<size_t>(s)] = rho_curve + f * rho_span;
  }
  stats.iso_used = isos[0];

  // Size the normalized ℝ³ marching-cubes box generously from the widest shell
  // so outer Möbius-sphere Hopf lobes fit completely without clipping!
  const real box_half_norm =
      std::clamp(real(1.45) + real(2.5) * max_f, real(1.9), real(3.8));
  const vec3 umin(-box_half_norm, -box_half_norm, -real(0.85) * box_half_norm);
  const vec3 umax(box_half_norm, box_half_norm, real(0.85) * box_half_norm);

  const int N = std::clamp(cfg.grid_res, 16, 160);
  const size_t npts = static_cast<size_t>(N) * static_cast<size_t>(N) *
                      static_cast<size_t>(N);
  const vec3 ustep((umax[0] - umin[0]) / real(N - 1),
                   (umax[1] - umin[1]) / real(N - 1),
                   (umax[2] - umin[2]) / real(N - 1));
  const real voxel_h_world =
      field.R_rms * (ustep[0] + ustep[1] + ustep[2]) / real(3);

  std::vector<real> rho_grid(npts);
  std::vector<real> bmag_grid(npts);
#pragma omp parallel for schedule(static)
  for (int idx_i = 0; idx_i < static_cast<int>(npts); ++idx_i) {
    const int ix = idx_i % N;
    const int iy = (idx_i / N) % N;
    const int iz = idx_i / (N * N);
    const vec3 u = umin + vec3(real(ix) * ustep[0], real(iy) * ustep[1],
                               real(iz) * ustep[2]);
    real rv, bv;
    field.eval_rho_and_bmag_norm(u, rv, bv);
    rho_grid[static_cast<size_t>(idx_i)] = rv;
    bmag_grid[static_cast<size_t>(idx_i)] = bv;
  }

  real rmin = std::numeric_limits<real>::infinity();
  real rmax = -std::numeric_limits<real>::infinity();
  real bmax_val = real(1e-6);
  for (size_t i = 0; i < npts; ++i) {
    rmin = std::min(rmin, rho_grid[i]);
    rmax = std::max(rmax, rho_grid[i]);
    bmax_val = std::max(bmax_val, bmag_grid[i]);
  }
  stats.field_min = rmin;
  stats.field_max = rmax;
  const real b_ref = real(0.25) * bmax_val;

  // 1) Extract nested translucent purple Möbius-sphere Hopf lobes ρ_S3(u) = isos[s]
  std::vector<vec4> cols(npts);
  auto gidx = [N](int ix, int iy, int iz) -> size_t {
    return static_cast<size_t>((iz * N + iy) * N + ix);
  };
  for (int s = 0; s < n_shells; ++s) {
    const real c_iso = isos[static_cast<size_t>(s)];
    for (size_t i = 0; i < npts; ++i) {
      const real bn =
          std::log1p(cfg.color_gain * bmag_grid[i] / b_ref) / std::log(real(4));
      cols[i] = knotted_torus_color(bn, s, cfg.alpha);
    }
    welded_mesh mesh(real(1e-3) * voxel_h_world);
    for (int iz = 0; iz + 1 < N; ++iz) {
      for (int iy = 0; iy + 1 < N; ++iy) {
        for (int ix = 0; ix + 1 < N; ++ix) {
          std::array<vec3, 8> cp;
          std::array<real, 8> cf;
          std::array<vec4, 8> cc;
          bool any_lo = false, any_hi = false;
          for (int c = 0; c < 8; ++c) {
            const int dx = (c & 1), dy = (c >> 1) & 1, dz = (c >> 2) & 1;
            const size_t id = gidx(ix + dx, iy + dy, iz + dz);
            const real val = rho_grid[id];
            cf[static_cast<size_t>(c)] = val;
            if (val < c_iso)
              any_lo = true;
            else
              any_hi = true;
            const vec3 uc = umin + vec3(real(ix + dx) * ustep[0],
                                        real(iy + dy) * ustep[1],
                                        real(iz + dz) * ustep[2]);
            cp[static_cast<size_t>(c)] = field.to_world(uc);
            cc[static_cast<size_t>(c)] = cols[id];
          }
          if (!any_lo || !any_hi)
            continue;
          for (int t = 0; t < 6; ++t) {
            std::array<vec3, 4> tp;
            std::array<real, 4> tf;
            std::array<vec4, 4> tc;
            for (int k = 0; k < 4; ++k) {
              const size_t ci = static_cast<size_t>(kKuhnTets[t][k]);
              tp[static_cast<size_t>(k)] = cp[ci];
              tf[static_cast<size_t>(k)] = cf[ci];
              tc[static_cast<size_t>(k)] = cc[ci];
            }
            march_tetrahedron(
                tp, tf, tc, c_iso,
                [&](const vec3 &p0, const vec3 &p1, const vec3 &p2,
                    const vec4 &c0, const vec4 &c1, const vec4 &c2) {
                  mesh.add_tri(p0, p1, p2, c0, c1, c2);
                });
          }
        }
      }
    }
    if (cfg.smooth_iters > 0)
      mesh.taubin_smooth(cfg.smooth_iters);
    stats.triangles_emitted += mesh.emit_to_logger();
  }

  // 2) Trace continuous 3D magnetic field lines across the nested S³ Hopf lobes:
  //    - Default (`clebsch_use_quat_field = true`): intrinsic S³ quaternionic
  //      Hopf field v_Hopf(q) = q · W(q) intersected with {ρ_S3(q) = c_s}
  //      (exact Villarceau Hopf circles on the unknot; smooth Möbius-lobe
  //      streamlines with zero Biot-Savart / φ_lon branch singularities).
  //    - Legacy (`clebsch_use_quat_field = false`): volumetric Clebsch field
  //      B(u) = ∇ρ_S3(u) × (p ∇θ(u) - q ∇φ_lon(u)).
  const real p_w = real(std::max(cfg.clebsch_p, 1));
  const real q_w = real(std::max(cfg.clebsch_q, 1));
  const int lines_per = std::clamp(cfg.clebsch_lines_per_core, 1, 24);
  const int n_steps = std::clamp(cfg.field_line_steps, 100, 2000);
  const real ds_norm = real(0.045);

  auto shell_line_color = [&](int shell_pick) -> vec4 {
    if (n_shells <= 1)
      return vec4(real(0.16), real(0.68), real(1.00), real(1.0));
    const real t =
        static_cast<real>(shell_pick) / static_cast<real>(n_shells - 1);
    return vec4(real(0.16) - real(0.04) * t, real(0.72) - real(0.38) * t,
                real(1.00) - real(0.04) * t, real(1.0));
  };

  auto rhs_B = [&](const vec3 &u) -> vec3 {
    vec3 B, gr;
    real rv;
    field.eval_B_rho_grad_norm(u, p_w, q_w, B, rv, gr);
    const real bn = B.norm();
    if (bn > real(1e-12))
      return B / bn;
    return vec3::Zero();
  };

  auto project_rho = [&](vec3 u, real target_rho,
                         int iters) -> std::pair<vec3, bool> {
    for (int it = 0; it < iters; ++it) {
      vec3 B, gr;
      real rv;
      field.eval_B_rho_grad_norm(u, p_w, q_w, B, rv, gr);
      const real err = rv - target_rho;
      if (std::abs(err) < real(1e-5))
        return {u, true};
      const real g2 = gr.squaredNorm();
      if (g2 < real(1e-14))
        return {u, false};
      vec3 delta = (err / g2) * gr;
      const real dn = delta.norm();
      if (dn > real(0.35))
        delta *= real(0.35) / dn;
      u -= delta;
    }
    real rv, bv;
    field.eval_rho_and_bmag_norm(u, rv, bv);
    return {u, std::abs(rv - target_rho) < real(0.08)};
  };

  for (const auto &lp : loops) {
    const size_t m = lp.size();
    if (m < 4)
      continue;
    for (int li = 0; li < lines_per; ++li) {
      const int shell_pick = (n_shells > 0) ? (li % n_shells) : 0;
      const real target_rho = isos[static_cast<size_t>(shell_pick)];

      const size_t idx0 =
          (static_cast<size_t>(li) * m) / static_cast<size_t>(lines_per);
      const vec3 base_u = field.to_norm(lp[idx0]);
      // Push outward radially from the origin/center so outer-lobe seeds land
      // cleanly on the big sweeping Möbius-sphere lobe!
      vec3 out_dir = base_u;
      if (out_dir.norm() < real(0.1))
        out_dir = vec3(1, 0, 0);
      out_dir.normalize();
      vec3 tang = field.to_norm(lp[(idx0 + 1) % m]) -
                  field.to_norm(lp[(idx0 + m - 1) % m]);
      if (tang.norm() > real(1e-12)) {
        tang.normalize();
        out_dir -= out_dir.dot(tang) * tang;
        if (out_dir.norm() > real(1e-6))
          out_dir.normalize();
        else
          out_dir = tang.cross(vec3(0, 0, 1)).normalized();
      }

      // March radially outward from the knot until ρ_S3 crosses target_rho
      vec3 guess = base_u + real(0.035) * out_dir;
      for (int rs = 1; rs <= 64; ++rs) {
        const vec3 cand = base_u + (real(rs) * real(0.035)) * out_dir;
        real rv, bv;
        field.eval_rho_and_bmag_norm(cand, rv, bv);
        guess = cand;
        if (rv >= target_rho)
          break;
      }

      const vec4 line_col = shell_line_color(shell_pick);

      if (cfg.clebsch_use_quat_field) {
        const real q_pow = std::clamp(cfg.quat_field_power, real(1.0), real(8.0));
        const real q_tilt = cfg.quat_field_tilt;
        const bool lock_iso = cfg.quat_lock_to_iso;
        const real h_s3 = real(0.05);

        auto [q_pt, ok_q] =
            field.project_iso_s3(clebsch_curve_field::lift_s3(guess),
                                 target_rho, 12);
        if (!ok_q)
          continue;
        const vec4 q_start = q_pt;

        auto rhs_q = [&](const vec4 &qs) -> vec4 {
          return field.eval_quat_iso_tangent(qs, q_pow, q_tilt, lock_iso);
        };
        auto q_visible = [&](const vec4 &qs, vec3 &u_out) -> bool {
          if (real(1) - qs[3] < real(0.06))
            return false;
          u_out = clebsch_curve_field::proj_s3(qs);
          return u_out.norm() <= real(1.45) * box_half_norm;
        };

        for (int step_i = 0; step_i < n_steps; ++step_i) {
          const vec4 k1 = rhs_q(q_pt);
          if (k1.squaredNorm() < real(1e-12))
            break;
          const vec4 k2 = rhs_q((q_pt + real(0.5) * h_s3 * k1).normalized());
          const vec4 k3 = rhs_q((q_pt + real(0.5) * h_s3 * k2).normalized());
          const vec4 k4 = rhs_q((q_pt + h_s3 * k3).normalized());
          vec4 dq = (k1 + real(2) * k2 + real(2) * k3 + k4) / real(6);
          dq -= dq.dot(q_pt) * q_pt;
          const real dqn = dq.norm();
          if (dqn < real(1e-10))
            break;
          vec4 q_next = (q_pt + (h_s3 / dqn) * dq).normalized();
          if (lock_iso) {
            auto [q_proj, ok_step] =
                field.project_iso_s3(q_next, target_rho, 2);
            if (!ok_step)
              break;
            q_next = q_proj;
          }

          vec3 u_cur, u_next;
          if (q_visible(q_pt, u_cur) && q_visible(q_next, u_next) &&
              (u_next - u_cur).norm() < real(0.75) * box_half_norm) {
            geometry_logger::line(field.to_world(u_cur),
                                  field.to_world(u_next), line_col,
                                  cfg.field_line_radius);
            ++stats.field_line_segments;
          }

          q_pt = q_next;
          if (step_i > 24 && (q_pt - q_start).norm() < real(1.35) * h_s3) {
            vec3 u_end, u_beg;
            if (q_visible(q_pt, u_end) && q_visible(q_start, u_beg) &&
                (u_beg - u_end).norm() < real(0.75) * box_half_norm) {
              geometry_logger::line(field.to_world(u_end),
                                    field.to_world(u_beg), line_col,
                                    cfg.field_line_radius);
              ++stats.field_line_segments;
            }
            break;
          }
        }
      } else {
        auto [u_pt, ok] = project_rho(guess, target_rho, 12);
        if (!ok)
          continue;
        const vec3 u_start = u_pt;

        for (int step_i = 0; step_i < n_steps; ++step_i) {
          const vec3 k1 = rhs_B(u_pt);
          if (k1.squaredNorm() < real(1e-12))
            break;
          const vec3 k2 = rhs_B(u_pt + real(0.5) * ds_norm * k1);
          const vec3 k3 = rhs_B(u_pt + real(0.5) * ds_norm * k2);
          const vec3 k4 = rhs_B(u_pt + ds_norm * k3);
          vec3 dir = (k1 + real(2) * k2 + real(2) * k3 + k4) / real(6);
          const real dn = dir.norm();
          if (dn < real(1e-10))
            break;
          auto [u_next, ok_step] =
              project_rho(u_pt + (ds_norm / dn) * dir, target_rho, 2);
          if (!ok_step || (u_next - u_pt).norm() > real(3.5) * ds_norm ||
              u_next.norm() > real(1.35) * box_half_norm)
            break;
          geometry_logger::line(field.to_world(u_pt), field.to_world(u_next),
                                line_col, cfg.field_line_radius);
          ++stats.field_line_segments;
          u_pt = u_next;
          if (step_i > 60 && (u_pt - u_start).norm() < real(1.4) * ds_norm) {
            geometry_logger::line(field.to_world(u_pt),
                                  field.to_world(u_start), line_col,
                                  cfg.field_line_radius);
            ++stats.field_line_segments;
            break;
          }
        }
      }
    }
  }
  return stats;
}

} // namespace detail_lf

/// Generic watertight marching-cubes extractor over a regular 3D grid `[bmin, bmax]`.
/// `grid_f` and `grid_col` are flattened with index `(iz * ny + iy) * nx + ix`.
/// Optional `cell_valid(ix, iy, iz)` predicate skips branch-cut or clipped cubes.
template <class CellValid, class EmitTri>
inline int march_cubes_grid(const vec3 &bmin, const vec3 &bmax, int nx, int ny,
                            int nz, const std::vector<real> &grid_f,
                            const std::vector<vec4> &grid_col, real iso,
                            CellValid &&cell_valid, EmitTri &&emit) {
  if (nx < 2 || ny < 2 || nz < 2)
    return 0;
  const vec3 step((bmax[0] - bmin[0]) / real(nx - 1),
                  (bmax[1] - bmin[1]) / real(ny - 1),
                  (bmax[2] - bmin[2]) / real(nz - 1));
  auto gidx = [nx, ny](int ix, int iy, int iz) -> size_t {
    return static_cast<size_t>((iz * ny + iy) * nx + ix);
  };
  int count = 0;
  for (int iz = 0; iz + 1 < nz; ++iz) {
    for (int iy = 0; iy + 1 < ny; ++iy) {
      for (int ix = 0; ix + 1 < nx; ++ix) {
        if (!cell_valid(ix, iy, iz))
          continue;
        std::array<vec3, 8> cp;
        std::array<real, 8> cf;
        std::array<vec4, 8> cc;
        bool any_lo = false, any_hi = false;
        for (int c = 0; c < 8; ++c) {
          const int dx = (c & 1);
          const int dy = (c >> 1) & 1;
          const int dz = (c >> 2) & 1;
          const size_t id = gidx(ix + dx, iy + dy, iz + dz);
          const real val = grid_f[id];
          cf[static_cast<size_t>(c)] = val;
          if (val < iso)
            any_lo = true;
          else
            any_hi = true;
          cp[static_cast<size_t>(c)] =
              bmin + vec3(real(ix + dx) * step[0], real(iy + dy) * step[1],
                          real(iz + dz) * step[2]);
          cc[static_cast<size_t>(c)] =
              grid_col.empty() ? vec4::Zero() : grid_col[id];
        }
        if (!any_lo || !any_hi)
          continue;
        for (int t = 0; t < 6; ++t) {
          std::array<vec3, 4> tp;
          std::array<real, 4> tf;
          std::array<vec4, 4> tc;
          for (int k = 0; k < 4; ++k) {
            const size_t ci = static_cast<size_t>(detail_lf::kKuhnTets[t][k]);
            tp[static_cast<size_t>(k)] = cp[ci];
            tf[static_cast<size_t>(k)] = cf[ci];
            tc[static_cast<size_t>(k)] = cc[ci];
          }
          detail_lf::march_tetrahedron(
              tp, tf, tc, iso,
              [&](const vec3 &p0, const vec3 &p1, const vec3 &p2,
                  const vec4 &c0, const vec4 &c1, const vec4 &c2) {
                emit(p0, p1, p2, c0, c1, c2);
                ++count;
              });
        }
      }
    }
  }
  return count;
}

/// Combinatorial 2-manifold Kuhn-tetrahedra Marching Cubes keyed strictly by
/// undirected grid-edge `(min(gidA, gidB), max(gidA, gidB))` with SoS perturbation
/// away from `iso` so zero crossings never collapse onto grid corners.
template <class CellValid>
inline int march_cubes_grid_manifold(const vec3 &bmin, const vec3 &bmax, int nx,
                                     int ny, int nz,
                                     const std::vector<real> &grid_f,
                                     const std::vector<vec4> &grid_col,
                                     real iso, CellValid &&cell_valid,
                                     detail_lf::welded_mesh &mesh) {
  if (nx < 2 || ny < 2 || nz < 2)
    return 0;
  const vec3 step((bmax[0] - bmin[0]) / real(nx - 1),
                  (bmax[1] - bmin[1]) / real(ny - 1),
                  (bmax[2] - bmin[2]) / real(nz - 1));
  auto gidx = [nx, ny](int ix, int iy, int iz) -> size_t {
    return static_cast<size_t>((iz * ny + iy) * nx + ix);
  };
  real fscale = real(1);
  for (real v : grid_f)
    fscale = std::max(fscale, std::abs(v - iso));
  const real eps_iso = real(1e-10) * fscale;
  auto sos_val = [&](size_t id) -> real {
    const real d = grid_f[id] - iso;
    if (std::abs(d) < eps_iso)
      return iso + (d >= real(0) ? eps_iso : -eps_iso);
    return grid_f[id];
  };

  std::unordered_map<uint64_t, int> edge_vmap;
  edge_vmap.reserve(static_cast<size_t>(nx) * static_cast<size_t>(ny) * 8u);

  auto get_edge_vid = [&](size_t gidA, size_t gidB, const vec3 &pA,
                          const vec3 &pB, real fA, real fB, const vec4 &cA,
                          const vec4 &cB) -> int {
    const uint64_t lo = static_cast<uint64_t>(std::min(gidA, gidB));
    const uint64_t hi = static_cast<uint64_t>(std::max(gidA, gidB));
    const uint64_t key = (lo << 32) | hi;
    auto it = edge_vmap.find(key);
    if (it != edge_vmap.end())
      return it->second;
    const real den = fB - fA;
    const real t =
        (std::abs(den) > real(1e-14))
            ? std::clamp((iso - fA) / den, real(1e-5), real(1) - real(1e-5))
            : real(0.5);
    const vec3 pos = (real(1) - t) * pA + t * pB;
    const vec4 col =
        grid_col.empty() ? vec4::Zero() : vec4((real(1) - t) * cA + t * cB);
    const int vid = static_cast<int>(mesh.verts.size());
    mesh.verts.push_back(pos);
    mesh.colors.push_back(col);
    mesh.pinned.push_back(0);
    edge_vmap.emplace(key, vid);
    return vid;
  };

  auto perm_positive = [](int a, int b, int c, int d) -> bool {
    const int arr[4] = {a, b, c, d};
    int inv = 0;
    for (int i = 0; i < 4; ++i)
      for (int j = i + 1; j < 4; ++j)
        if (arr[i] > arr[j])
          ++inv;
    return (inv % 2) == 0;
  };

  int count = 0;
  for (int iz = 0; iz + 1 < nz; ++iz) {
    for (int iy = 0; iy + 1 < ny; ++iy) {
      for (int ix = 0; ix + 1 < nx; ++ix) {
        if (!cell_valid(ix, iy, iz))
          continue;
        std::array<size_t, 8> cg;
        std::array<vec3, 8> cp;
        std::array<real, 8> cf;
        std::array<vec4, 8> cc;
        bool any_lo = false, any_hi = false;
        for (int c = 0; c < 8; ++c) {
          const int dx = (c & 1);
          const int dy = (c >> 1) & 1;
          const int dz = (c >> 2) & 1;
          const size_t id = gidx(ix + dx, iy + dy, iz + dz);
          const real val = sos_val(id);
          cg[static_cast<size_t>(c)] = id;
          cf[static_cast<size_t>(c)] = val;
          if (val < iso)
            any_lo = true;
          else
            any_hi = true;
          cp[static_cast<size_t>(c)] =
              bmin + vec3(real(ix + dx) * step[0], real(iy + dy) * step[1],
                          real(iz + dz) * step[2]);
          cc[static_cast<size_t>(c)] =
              grid_col.empty() ? vec4::Zero() : grid_col[id];
        }
        if (!any_lo || !any_hi)
          continue;

        for (int t = 0; t < 6; ++t) {
          std::array<size_t, 4> tg;
          std::array<vec3, 4> tp;
          std::array<real, 4> tf;
          std::array<vec4, 4> tc;
          int in_idx[4], out_idx[4];
          int n_in = 0, n_out = 0;
          for (int k = 0; k < 4; ++k) {
            const size_t ci = static_cast<size_t>(detail_lf::kKuhnTets[t][k]);
            tg[static_cast<size_t>(k)] = cg[ci];
            tp[static_cast<size_t>(k)] = cp[ci];
            tf[static_cast<size_t>(k)] = cf[ci];
            tc[static_cast<size_t>(k)] = cc[ci];
            if (tf[static_cast<size_t>(k)] < iso)
              in_idx[n_in++] = k;
            else
              out_idx[n_out++] = k;
          }
          if (n_in == 0 || n_in == 4)
            continue;
          auto cross_vid = [&](int i, int j) -> int {
            return get_edge_vid(
                tg[static_cast<size_t>(i)], tg[static_cast<size_t>(j)],
                tp[static_cast<size_t>(i)], tp[static_cast<size_t>(j)],
                tf[static_cast<size_t>(i)], tf[static_cast<size_t>(j)],
                tc[static_cast<size_t>(i)], tc[static_cast<size_t>(j)]);
          };
          if (n_in == 1) {
            int a = in_idx[0], b = out_idx[0], cc_i = out_idx[1], d = out_idx[2];
            if (!perm_positive(a, b, cc_i, d))
              std::swap(cc_i, d);
            mesh.add_tri_indexed(cross_vid(a, b), cross_vid(a, cc_i),
                                 cross_vid(a, d));
            ++count;
          } else if (n_in == 3) {
            int a = out_idx[0], b = in_idx[0], cc_i = in_idx[1], d = in_idx[2];
            if (!perm_positive(a, b, cc_i, d))
              std::swap(cc_i, d);
            mesh.add_tri_indexed(cross_vid(a, b), cross_vid(a, d),
                                 cross_vid(a, cc_i));
            ++count;
          } else {
            int a = in_idx[0], b = in_idx[1], cc_i = out_idx[0], d = out_idx[1];
            if (!perm_positive(a, b, cc_i, d))
              std::swap(cc_i, d);
            const int vac = cross_vid(a, cc_i);
            const int vad = cross_vid(a, d);
            const int vbc = cross_vid(b, cc_i);
            const int vbd = cross_vid(b, d);
            mesh.add_tri_indexed(vac, vad, vbd);
            mesh.add_tri_indexed(vac, vbd, vbc);
            count += 2;
          }
        }
      }
    }
  }
  return count;
}

/// Evaluate the knot lightfield on a 3D grid around `loops`, run marching cubes
/// (+ optional boundary stitch / Taubin fairing / RK4 magnetic field lines),
inline dupin_field build_darboux_field_for_lightfield(
    const std::vector<std::vector<vec3>> &raw_loops,
    const knot_lightfield_mc_config &cfg) {
  dupin_field df;
  const auto loops =
      detail_lf::subsample_loops(raw_loops, cfg.max_curve_edges);
  if (loops.empty())
    return df;

  std::vector<vec3> flat_x;
  int n0 = 0;
  std::vector<int> loop_sizes;
  loop_sizes.reserve(loops.size());
  for (size_t li = 0; li < loops.size(); ++li) {
    if (li == 1)
      n0 = static_cast<int>(flat_x.size());
    loop_sizes.push_back(static_cast<int>(loops[li].size()));
    for (const vec3 &p : loops[li])
      flat_x.push_back(p);
  }
  const curve_components comps = curve_components::from_sizes(loop_sizes);
  if (flat_x.size() < 4)
    return df;

  darboux_surface_field surf_kind = cfg.darboux_field;
  if (surf_kind == darboux_surface_field::biharmonic &&
      !cfg.darboux_use_biharmonic) {
    surf_kind = darboux_surface_field::shepard;
  }

  conformal_seifert_config cs_cfg{};
  cs_cfg.core_a = cfg.core_a;
  cs_cfg.bh_eps = cfg.bh_eps;
  df.mode = (surf_kind == darboux_surface_field::shepard)
                ? dupin_field_mode::darboux_sheet
                : dupin_field_mode::darboux_biharmonic;
  if (surf_kind == darboux_surface_field::closed_cyclide &&
      !cfg.darboux_use_biharmonic) {
    df.mode = dupin_field_mode::darboux_sheet;
  }
  df.core_eps = cfg.core_a;
  df.shepard_p = cfg.darboux_shepard_p;
  df.bh_eps = cfg.bh_eps;
  df.tension = cfg.darboux_tension;
  df.local_fit = cfg.darboux_local_fit;
  df.probes = cfg.darboux_probes;
  df.willmore = cfg.darboux_willmore;
  if (cfg.darboux_farfield_v != real(0.0))
    df.farfield_v = cfg.darboux_farfield_v;
  if (cfg.darboux_farfield_scale != real(1.22))
    df.farfield_r_scale = cfg.darboux_farfield_scale;
  if (cfg.darboux_farfield_slope != real(0.35))
    df.farfield_slope = cfg.darboux_farfield_slope;
  if (cfg.darboux_farfield_shape != dupin_farfield_shape::auto_fit)
    df.farfield_shape = cfg.darboux_farfield_shape;
  df.gravity = cfg.darboux_gravity;
  df.floor_enable = cfg.darboux_floor_enable;
  df.floor_auto = cfg.darboux_floor_auto;
  df.floor_d = cfg.darboux_floor_d;
  df.floor_clearance = cfg.darboux_floor_clearance;
  df.floor_stiffness = cfg.darboux_floor_stiffness;
  df.floor_normal = cfg.darboux_floor_normal;
  df.build(flat_x, cs_cfg, n0, nullptr, nullptr, &comps);
  return df;
}

/// and emit triangles via `geometry_logger::tri` + lines via `geometry_logger::line`.
inline knot_lightfield_mc_stats
emit_knot_lightfield_mc(const std::vector<std::vector<vec3>> &raw_loops,
                        const knot_lightfield_mc_config &cfg,
                        int sim_frame = 0,
                        const dupin_field *cached_df_prev = nullptr,
                        const dupin_field *cached_df_curr = nullptr,
                        real field_blend_t = real(0)) {
  knot_lightfield_mc_stats stats;
  if (!cfg.enable)
    return stats;

  // Option A: Exact Kedia–Irvine (2013) Bateman–Hopf (p,q) lightfield (analytic,
  // does not require input rod loops).
  if (cfg.mode == knot_lightfield_mode::kedia_irvine_hopf) {
    const real t = cfg.kedia_time + cfg.kedia_time_step * real(sim_frame);
    return detail_lf::emit_kedia_irvine_hopf(cfg, t);
  }

  if (raw_loops.empty())
    return stats;

  // Volumetric Clebsch / Kedia-2016 knotted magnetic field on ANY live γ(t)
  if (cfg.mode == knot_lightfield_mode::clebsch_knotted_field) {
    return detail_lf::emit_clebsch_knotted_field(raw_loops, cfg);
  }

  // Option B: Generalized Hopf-torus foliation around any live dynamic knot/link
  if (cfg.mode == knot_lightfield_mode::hopf_torus_foliation) {
    return detail_lf::emit_hopf_torus_foliation(raw_loops, cfg);
  }

  // Foot-extracted Darboux/Dupin fields via Lie-sphere BH:
  //   - biharmonic:     Δ²f - τ²Δf = 0 seeded by H_i (bubbly Willmore sheet)
  //   - shepard:        Lie-sphere BH 1/r^p blend of H_i (Pᵀ H(x) P = 0)
  //   - closed_cyclide: watertight Seifert-bounded Darboux cyclide slab
  if (cfg.mode == knot_lightfield_mode::darboux_cyclide_surface) {
    const auto loops =
        detail_lf::subsample_loops(raw_loops, cfg.max_curve_edges);
    if (loops.empty())
      return stats;

    std::vector<vec3> flat_x;
    std::vector<std::pair<vec3, vec3>> segs;
    int n0 = 0;
    for (size_t li = 0; li < loops.size(); ++li) {
      if (li == 1)
        n0 = static_cast<int>(flat_x.size());
      const size_t m = loops[li].size();
      for (size_t k = 0; k < m; ++k) {
        flat_x.push_back(loops[li][k]);
        segs.emplace_back(loops[li][k], loops[li][(k + 1) % m]);
      }
    }
    if (flat_x.size() < 4 || segs.empty())
      return stats;

    darboux_surface_field surf_kind = cfg.darboux_field;
    if (surf_kind == darboux_surface_field::biharmonic &&
        !cfg.darboux_use_biharmonic) {
      surf_kind = darboux_surface_field::shepard;
    }

    const bool use_blend_cache =
        (cached_df_prev != nullptr && cached_df_curr != nullptr &&
         !cached_df_prev->pts.empty() && !cached_df_curr->pts.empty());
    dupin_field local_df;
    const dupin_field *df_curr_ptr = cached_df_curr;
    const dupin_field *df_prev_ptr = cached_df_prev;
    if (!use_blend_cache) {
      local_df = build_darboux_field_for_lightfield(raw_loops, cfg);
      df_curr_ptr = &local_df;
      df_prev_ptr = &local_df;
    }
    const dupin_field &df = *df_curr_ptr;
    const dupin_field &df_prev = *df_prev_ptr;
    const real s_blend =
        use_blend_cache ? std::clamp(field_blend_t, real(0), real(1)) : real(1);

    vec3 bmin = vec3::Constant(std::numeric_limits<real>::infinity());
    vec3 bmax = vec3::Constant(-std::numeric_limits<real>::infinity());
    for (const vec3 &p : flat_x) {
      bmin = bmin.cwiseMin(p);
      bmax = bmax.cwiseMax(p);
    }
    vec3 span = bmax - bmin;
    const real max_span = std::max({span[0], span[1], span[2], real(1e-3)});
    const real min_axis = real(0.45) * max_span;
    const vec3 center = real(0.5) * (bmin + bmax);
    for (int d = 0; d < 3; ++d)
      span[d] = std::max(span[d], min_axis);
    const vec3 pad = cfg.bbox_pad * max_span * vec3::Ones();
    bmin = center - real(0.5) * span - pad;
    bmax = center + real(0.5) * span + pad;
    if ((df.farfield_active() || df_prev.farfield_active()) &&
        surf_kind != darboux_surface_field::closed_cyclide) {
      auto expand_box = [&](const dupin_field &f_ref) {
        for (const vec3 &bp : f_ref.bih_pts) {
          bmin = bmin.cwiseMin(bp - vec3::Constant(real(0.1) * f_ref.knot_r_rms));
          bmax = bmax.cwiseMax(bp + vec3::Constant(real(0.1) * f_ref.knot_r_rms));
        }
        if (f_ref.bih_pts.empty()) {
          const real R_box = real(1.12) * f_ref.farfield_shell_r();
          bmin = bmin.cwiseMin(f_ref.knot_mean - vec3::Constant(R_box));
          bmax = bmax.cwiseMax(f_ref.knot_mean + vec3::Constant(R_box));
        }
      };
      expand_box(df);
      if (use_blend_cache)
        expand_box(df_prev);
    }
    if (df.floor_enable || df_prev.floor_enable) {
      auto pad_floor = [&](const dupin_field &f_ref) {
        if (!f_ref.floor_enable)
          return;
        const vec3 p_f =
            f_ref.knot_mean +
            (f_ref.resolved_floor_d - real(0.18) * f_ref.knot_r_rms -
             f_ref.knot_mean.dot(f_ref.resolved_floor_normal)) *
                f_ref.resolved_floor_normal;
        bmin = bmin.cwiseMin(p_f);
        bmax = bmax.cwiseMax(p_f);
      };
      pad_floor(df);
      if (use_blend_cache)
        pad_floor(df_prev);
    }

    const int N = std::clamp(cfg.grid_res, 8, 160);
    const size_t npts =
        static_cast<size_t>(N) * static_cast<size_t>(N) * static_cast<size_t>(N);
    const detail_lf::regular_grid_3d grid(bmin, bmax, N);
    const real voxel_h =
        (grid.step[0] + grid.step[1] + grid.step[2]) / real(3);

    std::vector<real> field_f;
    if (!use_blend_cache || s_blend >= real(1) - real(1e-6)) {
      df.eval_f_grid(bmin, grid.step, N, field_f, false, real(1));
    } else if (s_blend <= real(1e-6)) {
      df_prev.eval_f_grid(bmin, grid.step, N, field_f, false, real(1));
    } else {
      df_prev.eval_f_grid(bmin, grid.step, N, field_f, false, real(1) - s_blend);
      df.eval_f_grid(bmin, grid.step, N, field_f, true, s_blend);
    }

    const real surf_alpha = std::clamp(cfg.alpha, real(0), real(1));
    const bool closed_mode =
        (surf_kind == darboux_surface_field::closed_cyclide);
    const bool gain_is_unit =
        (std::abs(cfg.color_gain - real(1)) < real(1e-6));

    std::vector<vec4> cols;
    std::vector<real> omega_grid;
    if (closed_mode) {
      cols.resize(npts);
      if (!gain_is_unit) {
        std::vector<vec3> grid_pts(npts);
        for (int iz = 0; iz < N; ++iz)
          for (int iy = 0; iy < N; ++iy)
            for (int ix = 0; ix < N; ++ix)
              grid_pts[grid.idx(ix, iy, iz)] =
                  bmin + vec3(real(ix) * grid.step[0], real(iy) * grid.step[1],
                              real(iz) * grid.step[2]);
        omega_grid =
            detail_lf::eval_solid_angle_calder(loops, grid_pts, cfg.bh_eps);
      }
    }

    const real r_rms = std::max(df.knot_r_rms, real(1e-4));
    const real h_s = std::max(real(2.0) * voxel_h, real(0.045) * r_rms);
    const real r_rim = std::max(real(1.35) * voxel_h, real(0.03) * r_rms);
    const real L_D = std::max(real(0.25) * r_rms, real(2.5) * r_rim);
    const real inv_hs2 = real(1) / (h_s * h_s);
    const real inv_2rim2 = real(1) / (real(2) * r_rim * r_rim);
    const real inv_2LD2 = real(1) / (real(2) * L_D * L_D);
    const real clip_r = std::max(cfg.darboux_clip_radius, real(0));

    if (closed_mode) {
#pragma omp parallel for schedule(static)
      for (int id_i = 0; id_i < static_cast<int>(npts); ++id_i) {
        const size_t id = static_cast<size_t>(id_i);
        const int ix = id_i % N;
        const int iy = (id_i / N) % N;
        const int iz = id_i / (N * N);
        const vec3 q = bmin + vec3(real(ix) * grid.step[0],
                                   real(iy) * grid.step[1],
                                   real(iz) * grid.step[2]);
        const real f_D = field_f[id];
        real d2_curve = std::numeric_limits<real>::infinity();
        for (const auto &seg : segs) {
          const vec3 ab = seg.second - seg.first;
          const real ab2 = ab.squaredNorm();
          const real t =
              (ab2 > real(1e-24))
                  ? std::clamp((q - seg.first).dot(ab) / ab2, real(0), real(1))
                  : real(0);
          const vec3 cp = seg.first + t * ab;
          d2_curve = std::min(d2_curve, (q - cp).squaredNorm());
        }
        const real w_D = std::exp(-d2_curve * inv_2LD2);
        const real theta_half = gain_is_unit
                                    ? detail_lf::eval_antipodal_half_omega_pt(q, segs)
                                    : (real(0.5) * omega_grid[id]);
        const real c_om = std::cos(theta_half);
        const real rim = real(0.45) * std::exp(-d2_curve * inv_2rim2);
        real val = w_D * (f_D * f_D * inv_hs2) + (c_om + real(0.08)) - rim;
        if (clip_r > real(0)) {
          const real d_curve = std::sqrt(d2_curve);
          if (d_curve > clip_r) {
            const real ex = (d_curve - clip_r) / r_rim;
            val += ex * ex;
          }
        }
        field_f[id] = val;
        cols[id] = detail_lf::phase_color(theta_half * cfg.color_gain, surf_alpha);
      }
    }

    if (closed_mode) {
      // Ensure outermost voxel boundary faces stay outside (> iso) for watertight closure.
      const real wall_min = cfg.iso_value + real(0.05);
      for (int iz = 0; iz < N; ++iz) {
        for (int iy = 0; iy < N; ++iy) {
          for (int ix = 0; ix < N; ++ix) {
            if (ix == 0 || ix == N - 1 || iy == 0 || iy == N - 1 ||
                iz == 0 || iz == N - 1) {
              const size_t id = grid.idx(ix, iy, iz);
              if (field_f[id] < wall_min)
                field_f[id] = wall_min;
            }
          }
        }
      }
    }

    real fmin = std::numeric_limits<real>::infinity();
    real fmax = -std::numeric_limits<real>::infinity();
    for (real v : field_f) {
      fmin = std::min(fmin, v);
      fmax = std::max(fmax, v);
    }
    stats.field_min = fmin;
    stats.field_max = fmax;
    stats.iso_used = cfg.iso_value;

    const real clip_r2 = (!closed_mode && clip_r > real(0)) ? (clip_r * clip_r)
                                                            : real(0);
    const real wire_r2 =
        (!closed_mode && cfg.wire_clip_radius > real(0))
            ? (cfg.wire_clip_radius * cfg.wire_clip_radius)
            : real(0);

    detail_lf::welded_mesh mesh(real(1e-3) * voxel_h);
    march_cubes_grid_manifold(
        bmin, bmax, N, N, N, field_f, cols, cfg.iso_value,
        [&](int ix, int iy, int iz) {
          if (clip_r2 <= real(0) && wire_r2 <= real(0))
            return true;
          const vec3 c =
              bmin + vec3((real(ix) + real(0.5)) * grid.step[0],
                          (real(iy) + real(0.5)) * grid.step[1],
                          (real(iz) + real(0.5)) * grid.step[2]);
          real d2_min = std::numeric_limits<real>::infinity();
          for (const vec3 &kp : flat_x)
            d2_min = std::min(d2_min, (c - kp).squaredNorm());
          if (clip_r2 > real(0) && d2_min > clip_r2)
            return false;
          if (wire_r2 > real(0) && d2_min < wire_r2)
            return false;
          return true;
        },
        mesh);
    if (cfg.smooth_iters > 0)
      mesh.taubin_smooth(cfg.smooth_iters);
    if (!closed_mode && cfg.darboux_analytic_normals && !mesh.verts.empty()) {
      std::vector<vec3> grads;
      if (!use_blend_cache || s_blend >= real(1) - real(1e-6)) {
        df.eval_grad_points(mesh.verts, grads, false, real(1));
      } else if (s_blend <= real(1e-6)) {
        df_prev.eval_grad_points(mesh.verts, grads, false, real(1));
      } else {
        df_prev.eval_grad_points(mesh.verts, grads, false, real(1) - s_blend);
        df.eval_grad_points(mesh.verts, grads, true, s_blend);
      }
      mesh.normals.assign(mesh.verts.size(), vec3::Zero());
      for (size_t v = 0; v < mesh.verts.size(); ++v) {
        const vec3 &g = grads[v];
        if (!g.allFinite())
          continue;
        const real gn = g.norm();
        if (gn > real(1e-12))
          mesh.normals[v] = g / gn;
      }
    }
    if (!closed_mode && !mesh.verts.empty()) {
      const size_t nv = mesh.verts.size();
      mesh.colors.resize(nv);
      if (gain_is_unit) {
#pragma omp parallel for schedule(static)
        for (int vi = 0; vi < static_cast<int>(nv); ++vi) {
          const size_t v = static_cast<size_t>(vi);
          const real theta_half =
              detail_lf::eval_antipodal_half_omega_pt(mesh.verts[v], segs);
          mesh.colors[v] = detail_lf::phase_color(theta_half, surf_alpha);
        }
      } else {
        const std::vector<real> v_omega =
            detail_lf::eval_solid_angle_calder(loops, mesh.verts, cfg.bh_eps);
        for (size_t v = 0; v < nv; ++v) {
          mesh.colors[v] = detail_lf::phase_color(
              real(0.5) * v_omega[v] * cfg.color_gain, surf_alpha);
        }
      }
    }
    mesh.topology_stats(stats.boundary_edges, stats.non_manifold_edges,
                        stats.non_manifold_vertices);
    if (!mesh.verts.empty() && !flat_x.empty()) {
      const real thresh = std::max(real(2.5) * voxel_h, real(1.8) * r_rim);
      int covered = 0;
      real max_d2 = 0;
      for (const vec3 &kp : flat_x) {
        real d2 = std::numeric_limits<real>::infinity();
        for (const vec3 &mv : mesh.verts)
          d2 = std::min(d2, (kp - mv).squaredNorm());
        max_d2 = std::max(max_d2, d2);
        if (d2 <= thresh * thresh)
          ++covered;
      }
      stats.max_curve_dist = std::sqrt(max_d2);
      stats.curve_cover_frac =
          real(covered) / static_cast<real>(flat_x.size());
    }
    stats.triangles_emitted = mesh.emit_to_logger();
    return stats;
  }

  const auto loops = detail_lf::subsample_loops(raw_loops, cfg.max_curve_edges);
  if (loops.empty())
    return stats;

  // Compute knot bounding box
  vec3 bmin = vec3::Constant(std::numeric_limits<real>::infinity());
  vec3 bmax = vec3::Constant(-std::numeric_limits<real>::infinity());
  for (const auto &lp : loops) {
    for (const auto &p : lp) {
      bmin = bmin.cwiseMin(p);
      bmax = bmax.cwiseMax(p);
    }
  }
  vec3 span = bmax - bmin;
  const real max_span = std::max({span[0], span[1], span[2], real(1e-3)});
  const real min_axis = real(0.45) * max_span;
  const vec3 center = real(0.5) * (bmin + bmax);
  for (int d = 0; d < 3; ++d)
    span[d] = std::max(span[d], min_axis);
  const vec3 pad = cfg.bbox_pad * max_span * vec3::Ones();
  bmin = center - real(0.5) * span - pad;
  bmax = center + real(0.5) * span + pad;

  const int N = std::clamp(cfg.grid_res, 8, 160);
  const size_t npts = static_cast<size_t>(N) * static_cast<size_t>(N) *
                      static_cast<size_t>(N);
  const detail_lf::regular_grid_3d grid(bmin, bmax, N);
  const real voxel_h =
      (grid.step[0] + grid.step[1] + grid.step[2]) / real(3);

  // Build flat curve edge arrays for Biot-Savart / vector-potential / harmonic BH
  std::vector<vec3> em, eT;
  std::vector<real> ew;
  for (const auto &lp : loops) {
    const size_t m = lp.size();
    for (size_t i = 0; i < m; ++i) {
      const vec3 &p0 = lp[i];
      const vec3 &p1 = lp[(i + 1) % m];
      const vec3 e = p1 - p0;
      const real len = e.norm();
      if (len < real(1e-12))
        continue;
      em.push_back(real(0.5) * (p0 + p1));
      ew.push_back(len);
      eT.push_back(e / len);
    }
  }
  if (em.empty())
    return stats;

  conformal_seifert_tree edge_tree;
  const bool use_bh = cfg.bh_eps > real(0) && em.size() > 24;
  if (use_bh)
    edge_tree.build(em, ew, eT, {});

  // Build grid coordinates once (reused by `calder::fast_winding` when needed)
  std::vector<vec3> grid_pts(npts);
  for (int iz = 0; iz < N; ++iz) {
    for (int iy = 0; iy < N; ++iy) {
      for (int ix = 0; ix < N; ++ix) {
        grid_pts[grid.idx(ix, iy, iz)] =
            bmin + vec3(real(ix) * grid.step[0], real(iy) * grid.step[1],
                        real(iz) * grid.step[2]);
      }
    }
  }

  const real a2 = cfg.core_a * cfg.core_a;
  const real inv_4pi = real(1) / (real(4) * real(M_PI));
  const bool need_vec_fields =
      (cfg.mode == knot_lightfield_mode::magnetic_envelope);
  const bool need_omega = (cfg.mode != knot_lightfield_mode::magnetic_envelope);

  std::vector<real> bmag(npts, real(0));
  std::vector<real> phi(npts, real(0));
  std::vector<vec3> B_grid;
  std::vector<vec3> A_grid;
  if (need_vec_fields) {
    B_grid.resize(npts, vec3::Zero());
    A_grid.resize(npts, vec3::Zero());
  }

  // Parallel Barnes-Hut evaluation of B(x), A(x), and Φ(x) across the 3D grid
#pragma omp parallel for schedule(static)
  for (int idx_i = 0; idx_i < static_cast<int>(npts); ++idx_i) {
    const size_t id = static_cast<size_t>(idx_i);
    const vec3 &q = grid_pts[id];
    vec3 B = vec3::Zero();
    vec3 A = vec3::Zero();
    real ph = real(0);
    if (!use_bh) {
      for (size_t j = 0; j < em.size(); ++j) {
        const vec3 r = q - em[j];
        const real s = r.squaredNorm() + a2;
        const real inv_s12 = real(1) / std::sqrt(s);
        const real inv_s32 = inv_s12 / s;
        ph += ew[j] * inv_s12;
        B += (inv_4pi * inv_s32 * ew[j]) * eT[j].cross(r);
        if (need_vec_fields)
          A += (inv_4pi * inv_s12 * ew[j]) * eT[j];
      }
    } else {
      edge_tree.traverse_safe(
          q, cfg.bh_eps, [](index_t) { return true; },
          [&](index_t node_id) {
            const size_t nid = static_cast<size_t>(node_id);
            const real Mc = edge_tree.tree.mass(node_id);
            if (Mc <= real(1e-30))
              return;
            const vec3 r = q - edge_tree.m_sum[nid] / Mc;
            const real s = r.squaredNorm() + a2;
            const real inv_s12 = real(1) / std::sqrt(s);
            const real inv_s32 = inv_s12 / s;
            ph += Mc * inv_s12;
            B += (inv_4pi * inv_s32) * edge_tree.T_sum[nid].cross(r);
            if (need_vec_fields)
              A += (inv_4pi * inv_s12) * edge_tree.T_sum[nid];
          },
          [&](index_t /*leaf_id*/, index_t j_idx) {
            const size_t j = static_cast<size_t>(j_idx);
            const vec3 r = q - em[j];
            const real s = r.squaredNorm() + a2;
            const real inv_s12 = real(1) / std::sqrt(s);
            const real inv_s32 = inv_s12 / s;
            ph += ew[j] * inv_s12;
            B += (inv_4pi * inv_s32 * ew[j]) * eT[j].cross(r);
            if (need_vec_fields)
              A += (inv_4pi * inv_s12 * ew[j]) * eT[j];
          });
    }
    bmag[id] = B.norm();
    phi[id] = ph;
    if (need_vec_fields) {
      B_grid[id] = B;
      A_grid[id] = A;
    }
  }

  real b_max = 0;
  for (real v : bmag)
    b_max = std::max(b_max, v);

  // -------------------------------------------------------------------------
  // Mode 0: Kedia–Irvine Fig. 2 nested purple knotted tori + blue field lines
  // -------------------------------------------------------------------------
  if (cfg.mode == knot_lightfield_mode::magnetic_envelope) {
    real fmin = std::numeric_limits<real>::infinity();
    real fmax = -std::numeric_limits<real>::infinity();
    for (real v : phi) {
      fmin = std::min(fmin, v);
      fmax = std::max(fmax, v);
    }
    stats.field_min = fmin;
    stats.field_max = fmax;

    const std::vector<real> fracs = detail_lf::resolve_shell_fracs(cfg);
    const int n_shells = static_cast<int>(fracs.size());
    std::vector<real> sorted_phi = phi;
    std::vector<real> isos(static_cast<size_t>(n_shells));
    if (cfg.iso_value > real(0)) {
      for (int s = 0; s < n_shells; ++s)
        isos[static_cast<size_t>(s)] =
            cfg.iso_value * std::pow(real(0.76), real(s));
    } else {
      for (int s = 0; s < n_shells; ++s) {
        const real q_frac = std::clamp(
            real(1) - real(0.24) * fracs[static_cast<size_t>(s)], real(0.55),
            real(0.99));
        const size_t qidx =
            static_cast<size_t>(q_frac * real(sorted_phi.size() - 1));
        std::nth_element(sorted_phi.begin(), sorted_phi.begin() + qidx,
                         sorted_phi.end());
        isos[static_cast<size_t>(s)] = sorted_phi[qidx];
      }
    }
    stats.iso_used = isos[0];

    std::vector<real> neg_phi(npts);
    for (size_t id = 0; id < npts; ++id)
      neg_phi[id] = -phi[id];

    const real b_ref = std::max(real(0.35) * b_max, real(1e-6));
    std::vector<vec4> cols(npts);

    for (int s = 0; s < n_shells; ++s) {
      for (size_t id = 0; id < npts; ++id) {
        const real bn =
            std::log1p(cfg.color_gain * bmag[id] / b_ref) / std::log(real(4));
        cols[id] = detail_lf::knotted_torus_color(bn, s, cfg.alpha);
      }
      detail_lf::welded_mesh mesh(real(1e-3) * voxel_h);
      march_cubes_grid(
          bmin, bmax, N, N, N, neg_phi, cols, -isos[static_cast<size_t>(s)],
          [](int, int, int) { return true; },
          [&](const vec3 &p0, const vec3 &p1, const vec3 &p2, const vec4 &c0,
              const vec4 &c1, const vec4 &c2) {
            mesh.add_tri(p0, p1, p2, c0, c1, c2);
          });
      if (cfg.smooth_iters > 0)
        mesh.taubin_smooth(cfg.smooth_iters);
      stats.triangles_emitted += mesh.emit_to_logger();
    }

    // Trace cobalt-blue helical magnetic field lines pinned to the inner torus
    stats.field_line_segments = detail_lf::trace_torus_field_lines(
        loops, grid, phi, B_grid, A_grid, isos[0], cfg);
    return stats;
  }

  // Remaining modes use `calder::fast_winding` for solid angle Ω(x)
  std::vector<real> omega;
  if (need_omega) {
    omega = detail_lf::eval_solid_angle_calder(loops, grid_pts, cfg.bh_eps);
  }

  // -------------------------------------------------------------------------
  // Mode 1: High-res Seifert surface with per-tet branch-cut filter + stitch
  // -------------------------------------------------------------------------
  if (cfg.mode == knot_lightfield_mode::seifert_surface) {
    const real b_ref = std::max(real(0.35) * b_max, real(1e-6));
    const real clip_r = std::max(cfg.wire_clip_radius, real(0));
    const int n_sheets = cfg.dual_phase_sheets ? 2 : 1;
    const real sheet_alpha = std::clamp(cfg.alpha, real(0), real(1));

    for (int sheet = 0; sheet < n_sheets; ++sheet) {
      const real phi0 = cfg.phase_offset + real(sheet) * real(M_PI);
      std::vector<real> sin_a(npts), cos_a(npts);
      std::vector<vec4> col(npts);
      for (size_t id = 0; id < npts; ++id) {
        const real half_ang = real(0.5) * (omega[id] - phi0);
        sin_a[id] = std::sin(half_ang);
        cos_a[id] = std::cos(half_ang);
        const real intensity =
            std::log1p(cfg.color_gain * bmag[id] / b_ref) / std::log(real(4));
        col[id] = detail_lf::seifert_intensity_color(intensity, sheet == 1,
                                                     sheet_alpha);
      }

      detail_lf::welded_mesh mesh(real(1e-3) * voxel_h);

      // Per-tetrahedron crossing-edge branch-cut check: an edge (i,j) with
      // sin(α_i)*sin(α_j) <= 0 crosses α = 0 (not α = ±π) iff cos(α_i)+cos(α_j) > 0.
      for (int iz = 0; iz + 1 < N; ++iz) {
        for (int iy = 0; iy + 1 < N; ++iy) {
          for (int ix = 0; ix + 1 < N; ++ix) {
            std::array<vec3, 8> cp;
            std::array<real, 8> cs, cc_ang;
            std::array<vec4, 8> ccol;
            bool any_lo = false, any_hi = false;
            for (int c = 0; c < 8; ++c) {
              const size_t id =
                  grid.idx(ix + (c & 1), iy + ((c >> 1) & 1), iz + ((c >> 2) & 1));
              const real sv = sin_a[id];
              cs[static_cast<size_t>(c)] = sv;
              cc_ang[static_cast<size_t>(c)] = cos_a[id];
              if (sv < real(0))
                any_lo = true;
              else
                any_hi = true;
              cp[static_cast<size_t>(c)] = grid_pts[id];
              ccol[static_cast<size_t>(c)] = col[id];
            }
            if (!any_lo || !any_hi)
              continue;

            for (int t = 0; t < 6; ++t) {
              std::array<vec3, 4> tp;
              std::array<real, 4> ts, tc_ang;
              std::array<vec4, 4> tcol;
              for (int k = 0; k < 4; ++k) {
                const size_t ci = static_cast<size_t>(detail_lf::kKuhnTets[t][k]);
                tp[static_cast<size_t>(k)] = cp[ci];
                ts[static_cast<size_t>(k)] = cs[ci];
                tc_ang[static_cast<size_t>(k)] = cc_ang[ci];
                tcol[static_cast<size_t>(k)] = ccol[ci];
              }
              // Reject only if a sign-changing edge crosses the antipodal cut ±π
              bool has_cut = false;
              for (int i = 0; i < 4 && !has_cut; ++i) {
                for (int j = i + 1; j < 4; ++j) {
                  if ((ts[static_cast<size_t>(i)] < real(0)) !=
                      (ts[static_cast<size_t>(j)] < real(0))) {
                    if (tc_ang[static_cast<size_t>(i)] +
                            tc_ang[static_cast<size_t>(j)] <=
                        real(0.02)) {
                      has_cut = true;
                      break;
                    }
                  }
                }
              }
              if (has_cut)
                continue;

              detail_lf::march_tetrahedron(
                  tp, ts, tcol, real(0),
                  [&](const vec3 &p0, const vec3 &p1, const vec3 &p2,
                      const vec4 &c0, const vec4 &c1, const vec4 &c2) {
                    if (clip_r > real(0)) {
                      const vec3 cen = (p0 + p1 + p2) / real(3);
                      if (detail_lf::min_dist_to_loops(cen, loops) < clip_r)
                        return;
                    }
                    mesh.add_tri(p0, p1, p2, c0, c1, c2);
                  });
            }
          }
        }
      }

      // Post-pass: attach open boundary edges flush onto the knot curve, then
      // Taubin-smooth interior vertices to remove voxel staircasing.
      if (cfg.attach_seifert_boundary && clip_r <= real(0)) {
        stats.boundary_stitched_tris +=
            mesh.stitch_boundary_to_loops(loops, voxel_h);
      }
      if (cfg.smooth_iters > 0)
        mesh.taubin_smooth(cfg.smooth_iters);
      stats.triangles_emitted += mesh.emit_to_logger();
    }
    stats.iso_used = cfg.phase_offset;
    stats.field_min = real(-1);
    stats.field_max = real(1);
    return stats;
  }

  // -------------------------------------------------------------------------
  // Modes 2 & 3: Closed |B(x)| or Φ(x) isosurface colored by Seifert phase Ω
  // -------------------------------------------------------------------------
  const std::vector<real> &raw_field =
      (cfg.mode == knot_lightfield_mode::biot_savart_intensity) ? bmag : phi;

  real fmin = std::numeric_limits<real>::infinity();
  real fmax = -std::numeric_limits<real>::infinity();
  for (real v : raw_field) {
    fmin = std::min(fmin, v);
    fmax = std::max(fmax, v);
  }
  stats.field_min = fmin;
  stats.field_max = fmax;

  real iso = cfg.iso_value;
  if (!(iso > real(0))) {
    std::vector<real> sorted = raw_field;
    const size_t qidx =
        static_cast<size_t>(real(0.92) * real(sorted.size() - 1));
    std::nth_element(sorted.begin(), sorted.begin() + qidx, sorted.end());
    iso = sorted[qidx];
  }
  stats.iso_used = iso;

  const real surf_alpha = std::clamp(cfg.alpha, real(0), real(1));
  std::vector<real> neg_f(npts);
  std::vector<vec4> cols(npts);
  for (size_t id = 0; id < npts; ++id) {
    neg_f[id] = -raw_field[id];
    cols[id] = detail_lf::phase_color(real(0.5) * omega[id] * cfg.color_gain,
                                      surf_alpha);
  }

  detail_lf::welded_mesh mesh(real(1e-3) * voxel_h);
  march_cubes_grid(
      bmin, bmax, N, N, N, neg_f, cols, -iso,
      [](int, int, int) { return true; },
      [&](const vec3 &p0, const vec3 &p1, const vec3 &p2, const vec4 &c0,
          const vec4 &c1, const vec4 &c2) {
        mesh.add_tri(p0, p1, p2, c0, c1, c2);
      });
  if (cfg.smooth_iters > 0)
    mesh.taubin_smooth(cfg.smooth_iters);
  stats.triangles_emitted = mesh.emit_to_logger();
  return stats;
}

} // namespace albers
} // namespace gaudi

#endif // GAUDI_ALBERS_KNOT_LIGHTFIELD_MC_HPP
