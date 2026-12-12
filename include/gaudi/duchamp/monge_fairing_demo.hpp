#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <memory>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "gaudi/asawa/primitive_objects.hpp"
#include "gaudi/asawa/shell/asset_loader.hpp"
#include "gaudi/asawa/shell/datum_x.hpp"
#include "gaudi/asawa/shell/dynamic.hpp"
#include "gaudi/asawa/shell/operations.hpp"
#include "gaudi/duchamp/fields.hpp"
#include "gaudi/geometry_logger.hpp"
#include "gaudi/hepworth/block/contact_net_gn.hpp"
#include "gaudi/hepworth/block/contact_projection.hpp"
#include "gaudi/hepworth/block/flat_growth.hpp"
#include "gaudi/hepworth/block/quaternionic_chiral.hpp"
#include "gaudi/hepworth/block/quaternionic_writhe.hpp"
#include "gaudi/hepworth/block/quaternionic_cmc.hpp"
#include "gaudi/hepworth/block/quaternionic_shape_projection.hpp"
#include "gaudi/hepworth/block/quaternionic_dupin.hpp"
#include "gaudi/hepworth/block/quaternionic_hopf.hpp"
#include "gaudi/hepworth/block/quaternionic_loxodrome.hpp"
#include "gaudi/hepworth/block/quaternionic_twist_bifurcation.hpp"
#include "gaudi/hepworth/block/quaternionic_willmore.hpp"
#include "gaudi/hepworth/block/quaternionic_gradtl.hpp"
#include "gaudi/hepworth/block/quaternionic_frank.hpp"
#include "gaudi/hepworth/block/quaternionic_kappa_max.hpp"
#include "gaudi/hepworth/block/quaternionic_shape_memory.hpp"
#include "gaudi/hepworth/block/frame_rows.hpp"
#include "gaudi/hepworth/block/generic_constraints.hpp"
#include "gaudi/hepworth/block/osculating_torus_ring.hpp"
#include "gaudi/hepworth/block/shape_objectives.hpp"
#include "gaudi/hepworth/block/shape_projection.hpp"
#include "gaudi/hepworth/block/sector_arap.hpp"
#include "gaudi/hepworth/block/sector_shape.hpp"
#include "gaudi/hepworth/block/shell_constraints_init.hpp"
#include "gaudi/hepworth/block/solver_composition.hpp"
#include "gaudi/hepworth/block/weingarten_gn.hpp"
#include "gaudi/hepworth/blocks/shell_e3_block.hpp"
#include "gaudi/hepworth/blocks/shell_position_block.hpp"
#include "gaudi/hepworth/nodes/solver_builder.hpp"

namespace gaudi {
namespace duchamp {

struct fairing_step {
  real h = 0.1;
  real damping = 1.0;
  int iterations = 20;
  /// Gauss–Newton rows keep their factor this many iterates (fresh gradient
  /// every iterate); 1 refactors every iterate, 0 only on ascent.
  int gn_refresh_every = 100;
  /// ADMM dual on the projection rows (solver.projection_duals). Probe A/B.
  bool projection_duals = true;
  /// Carry each frame's turn about the normal into the next frame's seed.
  /// Off reseeds the tangent from a fixed axis every frame. Probe `gauge=0|1`.
  bool carry_gauge = true;
  /// Step halvings when an iterate raises the energy (0: full GN steps).
  /// Stiff curvature rows diverge without it.
  int gn_backtracks = 1;
  /// On an iterate that raises the energy, refactor at the previous iterate
  /// and keep going (true), or stop the step there with an imperfect solve
  /// and no refactor (false). Either way the step returns its best iterate.
  bool gn_refresh_on_ascent = true;
  /// With `gn_refresh_on_ascent`: a step from a fresh factor that still goes
  /// uphill ends the frame at its best iterate (the Gauss-Newton model is
  /// wrong there; more steps compound it).
  bool gn_stop_on_fresh_ascent = true;
  /// With `gn_refresh_on_ascent`: refactors on ascent per frame; past it an
  /// ascent ends the frame at its best iterate (bounds the frame at about
  /// `iterations / gn_refresh_every + 1 + this` factorizations). Negative: no
  /// cap.
  int gn_max_ascent_refreshes = 1;
  /// Relative energy rise an iterate may take before it counts as an
  /// ascent. A frozen factor converges to its model's minimum in a few
  /// iterates and then wobbles a few percent; this keeps iterating through
  /// that (the step still returns its best iterate). 0 stops on any rise.
  real gn_ascent_tol = 0.1;
  /// Log which constraints minimize an energy at the start of each step
  /// (`hepworth::block::audit_variational`); slow, for diagnosis.
  bool audit_variational = false;
  /// The step: `ldlt` (the factored solve) or `modal` (the same with the
  /// low-mode Newton / buckling correction, configured by `modal`).
  hepworth::block::step_preconditioner preconditioner = hepworth::block::step_preconditioner::ldlt;
  /// The iterate corrector after each global step (`projection_solver::accel`):
  /// `none` (default), `anderson`, `chebyshev`, `anderson_chebyshev`
  /// (Chebyshev only while Anderson's history is short). A corrected iterate
  /// is taken only if it does not raise the energy. Measured on the probe it
  /// did not change the frames and doubled the time of the stateful couplings
  /// (MATH.md 19.12), so it is off. `anderson_m` the window, `cheb_delay` /
  /// `cheb_window` when and over how many iterates Chebyshev estimates its
  /// rate.
  hepworth::block::step_accel accel = hepworth::block::step_accel::anderson;
  int anderson_m = 5;
  int cheb_delay = 10;
  int cheb_window = 5;
  /// The buckling preconditioner, fields in order: `modes` (smallest
  /// generalized eigenvalues corrected per step), `ncv`, `lambda_max` (Newton
  /// step below it), `lambda_neg` (negative curvature at or below it),
  /// `tau` (negative-mode step: lowers the model by `tau` times the energy),
  /// `fd_eps`, `max_iterations`.
  hepworth::block::modal_config modal{
      .modes = 4,             // smallest generalized eigenvalues corrected per step
      .ncv = 0,               // Lanczos subspace (0: max(2 modes + 1, 20))
      .lambda_max = 0.9,      // Newton step below this
      .lambda_neg = 1e-3,     // negative / vanishing curvature at or below this
      .tau = 0.05,            // negative-mode trust radius (relative P-norm)
      .fd_eps = 1e-6,         // central-difference step for H v
      .max_iterations = 200,  // Lanczos restarts
  };
};

/// The frame-start charts the position rows read (`shell_e3_block`), drawn
/// after `relax` and before remesh: red the tight principal direction, green
/// the loose one, blue the normal.
struct fairing_draw {
  bool frames = true;
  /// Scale red/green by raw `|κ|` (half-length `nscale * |κ|`); off keeps
  /// fixed `nscale` on both.
  bool curvature = false;
  /// Axis half-length in mean edge lengths (`nscale = length * mean_edge`).
  real length = 1.5;
};

/// The curvature solver.
///  off         — no curvature rows.
///  contact_net — the principal contact element net on vertex quaternion
///                frames (MATH.md 19.10 to 19.12, 19.21 E3): positions and one
///                quaternion `Y` per vertex solved together as Gauss-Newton
///                rows in the projection solver; the normal is
///                `Y e3 conj(Y) / |Y|^2` and the curvature is the frames' own
///                (no edge store). Each directed spoke's tangency reads the
///                frames' normal curvature. Quaternionic catalog energies act
///                on the same frames; `position_distortion` acts on positions.
enum class curvature_solver { off, contact_net };

enum class contact_rows { gn, projection };

/// `w_coupling` is the contact net's row weight between positions and frames:
/// quaternionic catalog residuals act on the frames, `position_distortion`
/// rows on the positions, and the coupling keeps the two in sync. Keep it at
/// or above the position rows that hold curvature (`w_bend`) for shape edits
/// to show in the mesh.
struct curvature_config {
  /// `curvature_solver::off` or `curvature_solver::contact_net`.
  curvature_solver kind = curvature_solver::contact_net;
  real w_coupling = 0.5;
  /// Frames' mass per unit vertex dual area: a pull toward the frame-start
  /// frames that damps steps on a stale factor (0: none).
  real contact_normal_mass = 0.0;
  /// `gn` keeps the contact net's Gauss-Newton rows. `projection` replaces
  /// them with one tangency projection per edge and one frame projection per
  /// vertex (MATH.md section 21). Probe `cnetproj=1`.
  contact_rows rows = contact_rows::gn;
};

/// Frames ↔ positions (contact net coupling only).
struct shape_project {
  curvature_config curvature{
      .kind = curvature_solver::contact_net,   // off, contact_net
      .w_coupling = 0.5,                        // positions <-> frames
      .contact_normal_mass = 0.0,               // frames' mass per unit dual area
  };
};

/// Rows whose weight is nonzero, 2026-11-20. A snapshot of the blocks below;
/// the structs there are what the demo runs.
/// struct on {
///   step { .h = 0.1, .damping = 1, .iterations = 20, .gn_refresh_every = 100, .gn_backtracks = 1 };
///   curvature { .w_coupling = 0.5 };
///   position {
///     .w_axis_ratio = 0.78, .axis_ratio = {.ratio = 0.5, .area = {1, 1}},
///     .w_shear = 1, .shear = {.shear = 0.3, .winding = {1, 5, 1}, .area = {1, 1}},
///     .w_bend = 0.1, .bend = {.rest = true},
///     .w_center = 0.5,
///   };
///   quaternionic {
///     .w_willmore = 0.0, .willmore = {.pinch = huber},
///     .w_cmc = 1e-2, .cmc = {.mode = mean, .H0 = 3, .H_star = 1,
///         .axis = anisotropic, .aniso = 1.0},
///     .w_dupin = 0.5, .dupin = {.channel = k0, .umbilic = 1},
///     .w_gradtl = 0.5, .gradtl = {.winding = {0, 0, 1}},
///     .shape_sector = {.w = 0.05, .order = 3},
///   };
/// };

/// Position-space rows: osculating-torus landing, visco-elastic metrics,
/// ring axis ratio / shear, flat growth, and the centroid pin.
struct position_distortion {
  /// Osculating-torus ring landing. Foot curvatures from E3 charts
  /// (`Y` → `fit_vertex_tensor`). The 1-ring / 2-ring fit pose (offset, tilt);
  /// points land on that posed torus. Fan volume (`.volume.corotational`) is
  /// the tube companion to `w_length` — not enclosed `w_volume`. Probe
  /// `wotorus=`. 0 is off.
  real w_osculating_torus = 0.0;
  /// Row scale (`two_ring`), pose iterations, and pose prior. `.volume`
  /// `corotational` keeps each one-ring fan prism's rest volume (to its
  /// tube-axis points) while landing; `off` lands only.
  hepworth::block::osculating_torus_ring_config osculating_torus{
      .two_ring = 1.0,          // 2-ring row scale against the 1-ring
      .iterations = 4,          // pose Gauss-Newton iterations per projection
      .prior = 1e-3,            // pull of the pose toward the chart pose
      .relative = false,        // target the frame-start fit plus the change since
      .store_gain = 1.0,        // scale on that change under `relative`
      .closest_point = false,   // land on the closest torus point (10x cost)
      .volume =
          {
              .mode = hepworth::block::ring_volume_mode::corotational,   // off, corotational
              .apex_cap = 10.0,                                          // farthest tube-axis point, in ring reaches
              .foot_weight = 1.0,                                        // the foot's absolute row
              .corotational =
                  {
                      .w_proj = 1.0,            // each point onto its landing
                      .w_rest = 0.0,            // to its corotated rest position
                      .w_stay = 0.0,            // to where it is now
                      .w_volume = 5.0e-1,       // each fan prism to its rest volume
                      .w_spine = 1.0,           // tube-axis points in the Procrustes fit
                      .iterations = 3,          // volume Gauss-Newton steps
                      .foot_stiffness = -1.0,   // negative: the ring's size
                      .persistent = false,      // rest volumes from the persistent depth
                  },
          },
  };
  /// Locks each one ring's covariant anisotropy: spoke rms along the tight
  /// principal tangent over that along the other held at `ratio` (1 is
  /// round). Area, skew and rotation are free, so it composes with `area`.
  /// Comment a line to drop it. `w_axis_ratio` scales every entry; 0 leaves
  /// the row off.
  std::vector<hepworth::block::axis_ratio_target> axis_ratio{
      hepworth::block::axis_ratio_target{
          .ratio = 0.5,                       // tight over loose spoke rms (1 round)
          .area = {.lo = 1.0, .hi = 1.0},       // ring area band against the frame start
      },
  };
  real w_axis_ratio = 0.0;
  /// Shears each one ring every frame: stretch by `1 + shear` along `.angle`
  /// (radians from the axis; NaN is the 45-degree bisector) and `1 - shear`
  /// across, against the frame-start ring. Only that ratio is held; area,
  /// skew and rotation are free. `.winding` sets the angle at startup on the
  /// fitted torus. Demo path uses only `.shear`, `.angle` / `.winding`,
  /// `.area` (uniform shear; curvature-weighted policies live in quaternionic
  /// energies). Comment a line to drop it; `w_shear` 0 leaves the row off.
  std::vector<hepworth::block::shear_target> shear{
      hepworth::block::shear_target{
          .shear = 0.3,
          .angle = std::numeric_limits<real>::quiet_NaN(),
          .winding = {.ring = 1, .tube = 5, .handedness = 1},
          .area = {.lo = 1.0, .hi = 1.0},
      },
  };
  real w_shear = 0.0;
  /// One ring projection onto a rest that grows like `directed_stretch`:
  /// `tangent` along a direction `angle` from the tight tangent, `bitangent`
  /// along the perpendicular, plus `skew` (that term does not change the
  /// axis ratio). `w` 0 leaves the row off. `shear` above is unchanged.
  /// Probe `wmetric=` `mtan=` `mbit=` `mskew=` `mangle=` `mwind=` `mcreep=` `mlag=`.
  hepworth::block::metric_ring_config metric_ring{
      .w = 0.0,                                              // the one row; 0 off
      .angle = 0.0,                                          // radians from tight toward loose
      .winding = {.ring = 1, .tube = 5, .handedness = 1},    // replaces angle on the torus
      .tangent = 0.0,                                        // fraction per frame along the tangent
      .bitangent = 0.01,                                      // fraction per frame along the bitangent
      .skew = 0.2,                                           // extra skew per frame; axis ratio unchanged
      .creep = 0.0,                                          // 0 stacks the drive; 1 keeps one frame of it
      .lag = 0.0,                                            // cap on the unmet backlog before the drive; 0 uncapped
  };
  /// n-fold stretch follow about the inertia axis. The image of each vertex
  /// under 2π/n lands on a triangle; the target is the barycentric blend of
  /// that triangle's spoke stretches, turned back onto this vertex's tangent
  /// plane. The landing is frozen each frame; columns are the follower's
  /// positions. `w` 0 leaves it off. Probe `wsector=` `sorder=`.
  hepworth::block::sector_arap_config sector{
      .w = 0.0,
      .order = 3,
  };
  /// Length cross ratio of each interior edge. Baseline `c★ = 1`
  /// (conformal); `stretch`/`shear` warp `log c★` in the chart frame at
  /// `angle` (NaN → 0 = k_hi). `winding` replaces `angle` on the torus.
  /// Probe `wcr=` `crstretch=` `crshear=` `crangle=` `crwind=`.
  hepworth::block::cross_ratio_config cross_ratio{
      .stretch = 0,
      .shear = 0,
      .angle = std::numeric_limits<real>::quiet_NaN(),
      .winding = {.ring = 0, .tube = 0, .handedness = 1},
  };
  real w_cr = 0.3;
  /// Area-preserving stretch of each triangle along the chart direction.
  /// Rotation is free. `triangle_conformal` (`w_conformal`) pulls that
  /// stretch back toward a similarity. Probe `wtshear=` `cshear=` `wconf=`.
  std::vector<hepworth::block::triangle_shear_target> triangle_shear{
      hepworth::block::triangle_shear_target{
          .g = 0.125,
          .angle = std::numeric_limits<real>::quiet_NaN(),
          .winding = {.ring = 1, .tube = 5, .handedness = 1},
      },
  };
  real w_triangle_shear = 1.0;
  /// Closest similarity of each triangle (Eigensatz 2010): scale and
  /// rotation free, only shear pays. Probe `wconf=`.
  real w_conformal = 0.0;
  /// Visco-elastic edge lengths: bake `l0` from the metric carrier when
  /// `length.rest`. Probe `wlength=` (alias `wrest=`).
  hepworth::block::length_config length{.rest = true};
  real w_length = 0.0;
  /// Visco-elastic per-triangle area: `area.rest` bakes from the carrier;
  /// `.band` is the free range. Probe `warea=` `areaband=`.
  hepworth::block::area_config area{
      .rest = true,
      .band = {.lo = 0.9, .hi = 1.1},
  };
  real w_area = 0.0e-1;
  /// Visco-elastic cotangent bend: bake MCV from the carrier when `bend.rest`.
  /// Probe `wbend=` / `bend=`.
  hepworth::block::bend_config bend{.rest = true};
  real w_bend = 1.0e-1;
  /// Soft enclosed volume √w (V − V0); `volume.rest` bakes V0 once. Probe
  /// `wvol=`. Fan-prism volume is under `osculating_torus.volume` above.
  hepworth::block::volume_config volume{.rest = true};
  real w_volume = 0.0;
  /// Directional growth with a curvature policy (`flat_growth.hpp`): per
  /// edge, goal length `l0 (1 + g w ((1 - iso) (dhat0 . a)^2 + iso))`.
  /// Where: `w = flatness^power`, or `(m / mean m)^power` for the other
  /// measures, `m` the `.measure` of the frame charts' tensor (`power` 0
  /// grows everywhere alike):
  ///   flatness        1 - |k_lo| / |k_hi|: 1 where one curvature vanishes
  ///                   (power 8 on the torus: top 1, outer 0.09, inner 0.004)
  ///   mean_curvature  |H| (negative power favours flatter regions)
  ///   anisotropy      |z|
  ///   k_lo            |k_lo| (negative power favours a flat loose direction)
  /// Along what: `a` at `.angle` radians from the loose principal direction
  /// toward the tight one (0 the loose direction, pi / 2 the tight one) or
  /// from `.winding` (a closed line on the fitted torus, as the shear's).
  /// `.iso` mixes in direction-free growth (iso 1 with power 0: a plain
  /// uniform scale growth). With flatness and the loose direction the top
  /// and bottom of the torus tube lengthen along the hoop and ruffle.
  /// Fields in order: `.g`, `.measure`, `.power`, `.angle`, `.winding`,
  /// `.iso`.
  hepworth::block::flat_growth_target flat_growth{
      .g = 0.05,                                              // length added per frame at full weight
      .measure = hepworth::block::growth_measure::flatness,   // flatness, mean_curvature, anisotropy, k_lo
      .power = 0.0,                                           // 0: uniform; high: only the extremes grow
      .angle = 0.0,                                           // 0 loose direction, pi / 2 tight direction
      .winding = {.ring = 0, .tube = 0, .handedness = 1},     // {ring, tube} replaces angle on the torus
      .iso = 0.0,                                             // 0 directional, 1 direction-free
  };
  real w_flat_growth = 0.0;
  /// Holds the area-weighted centroid where the scene started (translation
  /// only; shape and rotation are free). 0 is off.
  real w_center = 0.5;
  /// After each step, move the mesh back so its centroid is exactly where it
  /// started, and remove the mean velocity. Exact and free, outside the solve.
  bool recenter = false;
};

/// Quaternionic catalog energies on E3 frames (MATH.md 19.24). Each energy is
/// a soft GN residual on edge omega / vertex H; the mesh follows through
/// `project.curvature.w_coupling`. **No nest `.rest`** — metric hold lives on
/// per-metric `position` configs (`length`/`area`/`bend`/`volume`). Probe:
/// `wlox=` `warmon=` `wbifur=` `whopf=` `wwill=` `wcmc=` `wdupin=` `wgradtl=` `wfrank=` `wshape=`
/// `wkmax=` `wsmem=`
/// plus `ak0=` `teff=` `wlength=` `wvol=`.
struct quaternionic_config {
  /// Soft loxodrome weight. 0 off. Start ~1 with absolute + kappa0~2; hold
  /// metric with `position.w_length` so the tube cannot shrink under kappa0.
  real w_loxodrome = 0.0;
  hepworth::block::loxodrome_target loxodrome{
      .kappa0 = 3.0,   // absolute amplitude; idle at 0
      .psi = 0.6 * M_PI, // pitch mix; ~pi/4 is balanced
      .winding = {.ring = 1, .tube = 5, .handedness = 1}, // guide alpha
      .residual = hepworth::block::loxodrome_residual::absolute, // absolute|phase|hopf|trace_free
  };
  /// Soft Armon E_S+E_B weight (= w_B). 0 off. Needs |chiral.k0| > 0.
  /// Realized (κ,τ) vs saddle; E_S from t_eff = ℓ_hl √(w_B/w_S). Probe `teff=`.
  real w_chiral = 0.0;
  hepworth::block::chiral_armon_target chiral{
      .k0 = 4.0, // saddle on the frame-0 tensor; sign = handedness
      .angle = real(0),
      .opening = real(0.25 * M_PI), // Armon 45 deg principals
      .t_eff = real(0.04), // E_S : E_B ; 0 = bend-only
      .winding = {.ring = 1, .tube = 5, .handedness = 1},
  };
  /// Soft pitchfork weight (`twist_bifurcation`). 0 off. Geometry-aware:
  ///   a_e = mu τ_c,e² (1 − drive²),  V(s) = (a/2) s² + (λ/4) s⁴
  /// with per-edge τ_c from local |κ| and channel `s` from `bifur=`:
  ///   michell / perversion — s = tau_g; von_karman — s = kappa_n;
  ///   pearling — s = kappa_n − H0_e (H0_e baked). Probe `bdrive=` `mgamma=`.
  real w_twist_bifurcation = 0.01;
  hepworth::block::twist_bifurcation_target twist_bifurcation{
      .kind = hepworth::block::twist_bifurcation_kind::michell,
      .drive = 1.01, // slightly supercritical; |drive|<1 sub
      .michell_gamma = std::sqrt(real(3)),
      .mu = 0.1,
      .lambda = 0.02,
      .H0 = 0.0, // additive on baked pearling H0_e
      .gamma = 0.1, // reserved perversion domain-wall weight
      .winding = {.ring = 1, .tube = 5, .handedness = 1},
  };
  /// Soft Hopf / Clifford structure weight. 0 off. Pins (kappa_n, tau_g) to
  /// (H0, zabs) with phase. Start ~1 with H0=2.5, zabs=1.5; use
  /// `position.w_length` if it shrinks.
  real w_hopf = 0.0;
  hepworth::block::hopf_target hopf{
      .H0 = 0.0,   // mean curvature target
      .zabs = 0.5, // |z| anisotropy target
      .psi = real(0.25 * M_PI), // Hopf phase offset
      .winding = {.ring = 1, .tube = 8, .handedness = 1},
  };
  /// Soft Willmore proxy weight. 0 off. Pinch via `willmore.pinch`
  /// (`huber` | `cross`). Pair with `position.w_length` / `w_volume`.
  real w_willmore = 0.0e-5; // 0 off
  hepworth::block::willmore_target willmore{
      .pinch = hepworth::block::willmore_pinch::cross,
      .r_min = 0.0, // >0 → κ_max = 1/r_min; 0 = plain quadratic under huber
  };
  /// Soft CMC / surface tension. 0 off. One curvature of H(Y) → κ★
  /// (`constant` uses `H0`, `mean` rebakes the average of that curvature).
  /// `isotropic` is H. `anisotropic` is H + (1−2b) cos(2θ) s disc, θ off the
  /// larger-|κ| principal (Dupin k0 / red; `aniso.angle`, or the winding),
  /// b the across-axis share.
  /// Pair with `position.w_length` / `w_volume`.
  real w_cmc = 0.0e-2; // soft |κ−κ★|; 0 off
  hepworth::block::cmc_target cmc{
      .mode = hepworth::block::cmc_mode::mean,
      .H0 = 3.0,
      .H_star = 1.0,
      .axis = hepworth::block::cmc_axis::anisotropic,
      .aniso = {
          .angle = 0, // radians off larger-|κ| (k0 / red); 0 is k0
          .winding = {.ring = 0, .tube = 0, .handedness = 1},
          .binormal = 1.0, // 0 along θ, 0.5 mean, 1 across (k1 at θ = 0)
      },
  };
  /// Projection rows for Armon and CMC. Off: the Gauss-Newton block stays.
  /// Probe `armonproj=1` `cmcproj=1`. A projection hits the constraint; the
  /// Gauss-Newton row is the soft penalty, so the two are not the same balance.
  bool chiral_projection = false;
  bool cmc_projection = false;
  /// Soft Dupin energy. 0 off. E_D = ½∫((D_e1 κ1)²+(D_e2 κ2)²)dA on
  /// fit_vertex_tensor principals. Pair with `position.w_length`.
  /// `dupin.channel`: `k0`, `k1`, or `both` (each principal along its own line).
  /// `dupin.umbilic` fades the row as disc → 0. 0 leaves it on through the umbilic.
  real w_dupin = 0.0e0;
  hepworth::block::characteristic_target dupin{
      .channel = hepworth::block::characteristic_channel::k0, // k0, k1, both
      .umbilic = 1.0,
  };
  /// Soft traceless Dirichlet on z (spin-2 field fairing). 0 off.
  /// Restores CR-style H¹ smoothness beside local Willmore/Dupin/CMC.
  real w_gradtl = 0.5;
  hepworth::block::gradtl_target gradtl{
      .winding = {.ring = 0, .tube = 0, .handedness = 1},
  };
  /// Frank energy of the curvature-line direction only (phase of z). 0 off.
  /// Does not match |z|, so it smooths the lines without pulling their strength down.
  /// `frank.umbilic` is the same fade width as Dupin.
  real w_frank = 0.0;
  hepworth::block::frank_target frank{
      .umbilic = 0.25,
  };
  /// n-fold shape follow. The image under 2π/`order` lands on a triangle; the
  /// target is the blend of that triangle's shape tensors, turned back onto
  /// this vertex's tangent plane. Columns are the follower's frame and its
  /// spoke-foot frames. `w` 0 leaves it off. Probe `wshape=` `shorder=`.
  hepworth::block::sector_shape_config shape_sector{
      .w = 0.0,
      .order = 3,
  };
  /// Softplus spoke barrier on `|κ|_max = |H| + disc`:
  /// e = ½(k_v+k_w)−κ★, r = √(w A) ℓ softplus(β e)/β. `r_min` → κ★ = 1/r_min;
  /// else `kappa_max`. `w` and `β` baked; softplus live. Weight 0 leaves it
  /// off. Probe `wkmax=` `kmrmin=` / `kmkmax=` `kmbeta=` (Willmore keeps
  /// `rmin=` / `kmax=`).
  real w_kappa_max = 0.0;
  hepworth::block::kappa_max_target kappa_max{
      .r_min = 0.15,
      .kappa_max = 0,
      .beta = 8,
  };
  /// Visco-elastic shape memory. Rest chart tensor creeps toward the live
  /// fit; residual matches by `mode`. `creep` 0 is elastic, 1 forgets each
  /// frame. Weight 0 leaves it off. Probe `wsmem=` `smode=` `screep=`.
  real w_shape_memory = 0.0;
  hepworth::block::shape_memory_target shape_memory{
      .mode = hepworth::block::shape_memory_mode::full,
      .creep = 0.1,
  };
  /// Soft writhe cross. 0 off. β = 0 holds a surface of revolution;
  /// nonzero tilts ∇κ₂ off the tight principal. Probe `wbeta=` `beta=`.
  real w_writhe = 0.0;
  hepworth::block::writhe_target writhe{};
  /// ADMM dual step size (Python first; C++ reserved). Start 1.
  real rho = 1;
  /// Enable dual ascent bookkeeping when wired. Off leaves soft-only solves.
  bool duals = true;
};

struct monge_fairing_demo_config {
  /// Empty builds a torus. `.obj` and ASCII `.ply` load from this path.
  std::string mesh_path;
  /// The built torus's vertex counts around the ring and around the tube.
  int torus_ring = 48;
  int torus_tube = 24;
  /// Normal offset applied once at startup, in mean edge lengths. 0 is off.
  /// Each live vertex draws a uniform sample in [-1, 1] along its normal.
  real perturb = 0.0;
  fairing_step step{};
  fairing_draw draw{};
  shape_project project{};
  position_distortion position{};
  quaternionic_config quaternionic{};
  /// The remesher's element QC (`asawa::shell::qc_config`, fields in order):
  /// `datum`, `q_warn` (repair triangles below this quality), `q_min` (hard
  /// failure), `val_lo` / `val_hi` (interior valence band), `rounds`,
  /// `enabled`. Example: `.qc = {.q_warn = 0.15, .val_hi = 7}`.
  asawa::shell::qc_config qc{
      .datum = 0,         // vertex vec3 datum the metric reads
      .q_warn = 0.1,      // repair faces below this quality
      .q_min = 1e-4,      // hard failures below this
      .val_lo = 4,        // interior valence band
      .val_hi = 8,
      .rounds = 3,        // repair rounds per remesh step
      .enabled = true,
  };
  /// Write bad triangles to `dump/bad_triangles.log` and an OBJ of their
  /// neighborhood: after each solve those below the solver's degenerate
  /// quality (the worst few when the solve blew up or did not converge), and
  /// after each remesh those the QC left below `qc.q_warn`. Off leaves the
  /// frames quiet.
  bool dump_bad_triangles = false;
  /// New and surviving vertices of a split / collapse go on the surface (the
  /// curved edge point from the vertex normals) instead of the chord midpoint,
  /// which lies inside a curved surface and cut it a little on every op. Applies
  /// to the positions and the rest-position carrier. Off is the linear mix.
  /// Probe `linmid`.
  bool curved_midpoints = true;
};

inline const monge_fairing_demo_config k_monge_fairing_demo_default{};

/// The fairing demo on the E3 contact net: positions and one quaternion frame
/// per vertex, native curvature rows on the frames, and a few position rows.
class monge_fairing_demo {
public:
  using ptr = std::shared_ptr<monge_fairing_demo>;

  static ptr create(const monge_fairing_demo_config &cfg = k_monge_fairing_demo_default) {
    return std::make_shared<monge_fairing_demo>(cfg);
  }

  explicit monge_fairing_demo(const monge_fairing_demo_config &cfg = {}) : _cfg(cfg) { reset_scene(); }

  void reset_scene() {
    __M = make_mesh(_cfg.mesh_path, _cfg.torus_ring, _cfg.torus_tube);
    asawa::shell::triangulate(*__M);
    std::vector<vec3> &x = asawa::get_vec_data(*__M, 0);
    asawa::center(x);
    perturb_vertices_noise(*__M, x, _cfg.perturb);
    _center0 = area_centroid(x);
    _volume_ref = std::numeric_limits<real>::quiet_NaN();
    _torus_fit = fit_torus(x, _torus_R, _torus_r);
    asawa::init_vert_datum<vec3>(*__M, vec3::Zero());
    // Persistent one-ring medial depth for the torus row's volume term,
    // carried through the remesher (NaN until first seen).
    _torus_depth_slot = asawa::init_vert_datum<real>(*__M, std::numeric_limits<real>::quiet_NaN());
    // Position-space metric carrier: frame-0 / remesh rest positions (NaN until
    // first seen). Shared by length rest, area, bend, volume.
    _metric_x_slot = asawa::init_vert_datum<vec3>(*__M, vec3::Constant(std::numeric_limits<real>::quiet_NaN()));
    _metric_N_slot = asawa::init_vert_datum<vec3>(*__M, vec3::Constant(std::numeric_limits<real>::quiet_NaN()));
    // Ring-metric rest map G = (d_g, a_g, s_g). Zero is the carrier itself.
    _metric_g_slot = asawa::init_vert_datum<vec3>(*__M, vec3::Zero());
    // Shape-memory rest chart tensor (s11, s12, s22). Zero means "bake next".
    _shape_memory_slot = asawa::init_vert_datum<vec3>(*__M, vec3::Zero());
    if (_cfg.curved_midpoints) {
      auto surface_point = [](const asawa::shell::shell &M, const std::vector<vec3> &xs, index_t a, index_t b,
                              real s) { return asawa::shell::edge_point_curved(M, xs, a, b, s); };
      for (const index_t slot : {index_t(0), static_cast<index_t>(_metric_x_slot)}) {
        auto &pool = __M->get_data();
        if (slot < 0 || static_cast<size_t>(slot) >= pool.size())
          continue;
        if (auto d = std::dynamic_pointer_cast<asawa::datum_t<vec3>>(pool[static_cast<size_t>(slot)]))
          d->edge_point = surface_point;
      }
    }
    _shape_rest_frame = -1;
    auto xs = std::make_shared<shell_vert_positions>(__M, 0);
    auto vs = std::make_shared<shell_vert_velocities>(__M, 1);
    _shell = std::make_shared<hepworth::block::shell_position_block>(__M, xs, vs);
    _e3 = std::make_shared<hepworth::block::shell_e3_block>(__M);
    _e3->frame_mass_scale = _cfg.project.curvature.contact_normal_mass;
    real C = 3.0;
    const real l0 = asawa::shell::avg_length(*__M, xs->get());
    __surf = asawa::shell::dynamic::create(__M, C * l0, real(1.5) * C * l0, C * real(1.0) * l0);
    __surf->set_qc(_cfg.qc);
    __surf->set_qc_handler([this](asawa::shell::shell &, const asawa::shell::qc_report &rep) {
      if (!rep.bad_faces.empty())
        dump_bad_triangles("qc_left", false, 8, _cfg.qc.q_warn);
    });

    namespace hb = hepworth::block;
    _solver_config =
        hb::block_solver_builder<hb::shell_position_block, hb::shell_e3_block>::create()
            .with_blocks(_shell, _e3)
            .with_recompute([this](hb::solver_context &ctx) {
              if (!(_cfg.position.w_area > 0.0) || !__M->verts_are_dense_packed())
                return;
              ctx.shell_mesh = __M.get();
              const std::vector<vec3> &x = _shell->xs->get();
              const std::vector<vec3> *x0 = metric_carrier(x);
              hb::init_area(*__M, ctx.constraints, x, _cfg.position.area, _cfg.position.w_area,
                            hb::select_blocks<0>(ctx), hb::area_mode::rest, x0);
            })
            .with_recompute([this](hb::solver_context &ctx) {
              if (!(_cfg.position.w_conformal > 0.0) || !__M->verts_are_dense_packed())
                return;
              const std::vector<vec3> &x = _shell->xs->get();
              hb::init_triangle_conformal(*__M, ctx.constraints, x, _cfg.position.w_conformal,
                                          hb::select_blocks<0>(ctx));
            })
            .with_recompute([this](hb::solver_context &ctx) {
              if (!(_cfg.position.w_center > 0.0) || !__M->verts_are_dense_packed())
                return;
              const std::vector<vec3> &x = _shell->xs->get();
              std::vector<index_t> ids(x.size());
              for (size_t i = 0; i < x.size(); ++i)
                ids[i] = static_cast<index_t>(i);
              ctx.constraints.push_back(hb::centroid_pin::create(ids, vertex_areas(x), _center0,
                                                                 _cfg.position.w_center, hb::select_blocks<0>(ctx)));
            })
            .with_recompute([this](hb::solver_context &ctx) {
              if (!(_cfg.position.w_bend > 0.0) || !__M->verts_are_dense_packed())
                return;
              ctx.shell_mesh = __M.get();
              const std::vector<vec3> &x = _shell->xs->get();
              const std::vector<vec3> *x0 =
                  _cfg.position.bend.rest ? metric_carrier(x) : nullptr;
              hb::init_bending(*__M, ctx.constraints, x, _cfg.position.w_bend, hb::select_blocks<0>(ctx), x0);
            })
            .with_recompute([this](hb::solver_context &ctx) { push_position_rows(ctx); })
            .with_recompute([this](hb::solver_context &ctx) { push_curvature(ctx); })
            .with_recompute([this](hb::solver_context &ctx) {
              if (!(_cfg.position.w_osculating_torus > 0.0) || !_e3 || ctx.blocks.empty() ||
                  !__M->verts_are_dense_packed())
                return;
              ctx.shell_mesh = __M.get();
              // Refresh quat-derived charts so foot κ_hi/κ_lo track live Y.
              _e3->update_charts(_shell->xs->get());
              hb::init_osculating_torus_ring(*__M, ctx.constraints, _cfg.position.w_osculating_torus, {ctx.blocks[0]},
                                             &_e3->vertex_frames, nullptr, _cfg.position.osculating_torus,
                                             &asawa::get_real_data(*__M, _torus_depth_slot));
            })
            .dt(_cfg.step.h)
            .damping(_cfg.step.damping)
            .iterations(_cfg.step.iterations)
            .build();
  }

  /// One solver pass. Does not remesh.
  void relax() {
    _solver_config.dt = _cfg.step.h;
    _solver_config.damping = _cfg.step.damping;
    _solver_config.iterations = _cfg.step.iterations;
    _solver.gn_refresh_every = _cfg.step.gn_refresh_every;
    _solver.projection_duals = _cfg.step.projection_duals;
    _solver.gn_backtracks = _cfg.step.gn_backtracks;
    _solver.gn_ascent_tol = _cfg.step.gn_ascent_tol;
    _solver.gn_stop_on_fresh_ascent = _cfg.step.gn_stop_on_fresh_ascent;
    _solver.gn_max_ascent_refreshes = _cfg.step.gn_max_ascent_refreshes;
    _solver.run_variational_audit = _cfg.step.audit_variational;
    _solver.preconditioner = _cfg.step.preconditioner;
    _solver.modal = _cfg.step.modal;
    _solver.accel = _cfg.step.accel;
    _solver.anderson_m = _cfg.step.anderson_m;
    _solver.cheb_delay = _cfg.step.cheb_delay;
    _solver.cheb_window = _cfg.step.cheb_window;
    _solver.gn_on_ascent = _cfg.step.gn_refresh_on_ascent
                               ? hepworth::block::projection_solver::ascent_policy::refresh
                               : hepworth::block::projection_solver::ascent_policy::stop;
    hepworth::block::run_solver_step(_solver_config, _solver);
    if (_e3 && _cfg.step.carry_gauge)
      _e3->commit_gauge();
  }

  void step(int frame, bool remesh = true) {
    _frame = frame;
    relax();
    recenter_mesh();
    draw_solved_frames();
    // A solve that blew up, went non-finite or stopped short of converging
    // dumps its worst triangles even when none is below the threshold.
    const auto &r = _solver.last_step;
    dump_bad_triangles("after_solve", !std::isfinite(r.E_last) ||
                                          r.E_last > real(1e3) * std::max(r.E_first, real(1e-30)) ||
                                          r.dq_last > real(1e-3) * r.q_norm);
    if (!remesh)
      return;
    for (int i = 0; i < 2; ++i)
      __surf->step(true);
    if (!_cfg.qc.enabled)
      dump_bad_triangles("after_remesh");
  }

  /// Faces below `q_below` (quality `4 sqrt3 A / sum l^2`; default the
  /// solver's degenerate threshold), or the `n_worst` worst when `force`: one
  /// block per call
  /// appended to `dump/bad_triangles.log` (frame, stage, face, vertex ids,
  /// positions, edge lengths, area, quality), and
  /// `dump/bad_triangles_f<frame>_<stage>.obj` with those faces (group
  /// `bad`) and every face sharing a vertex with one (group `ring`). Off with
  /// `monge_fairing_demo_config::dump_bad_triangles`. Returns the number
  /// below the threshold.
  int dump_bad_triangles(const char *stage, bool force = false, int n_worst = 8,
                         real q_below = kusama::weingarten::k_degenerate_quality) {
    if (!_cfg.dump_bad_triangles || !__M)
      return 0;
    const std::vector<vec3> &x = asawa::const_get_vec_data(*__M, 0);
    struct tri {
      int f;
      std::array<int, 3> v;
      real q;
    };
    std::vector<tri> all;
    for (auto fi : __M->get_face_range()) {
      const asawa::shell::FaceId fid = asawa::shell::face_id(fi);
      if (__M->fsize(fid) != 3)
        continue;
      const auto t = __M->get_tri(fid);
      const std::array<int, 3> v{static_cast<int>(t[0]), static_cast<int>(t[1]), static_cast<int>(t[2])};
      if (v[0] < 0 || v[1] < 0 || v[2] < 0 || static_cast<size_t>(v[0]) >= x.size() ||
          static_cast<size_t>(v[1]) >= x.size() || static_cast<size_t>(v[2]) >= x.size())
        continue;
      all.push_back(
          {static_cast<int>(fi), v,
           kusama::weingarten::face_quality(x[static_cast<size_t>(v[0])], x[static_cast<size_t>(v[1])],
                                            x[static_cast<size_t>(v[2])])});
    }
    std::sort(all.begin(), all.end(), [](const tri &a, const tri &b) { return a.q < b.q; });
    int n_bad = 0;
    while (n_bad < static_cast<int>(all.size()) && !(all[static_cast<size_t>(n_bad)].q >= q_below))
      ++n_bad;
    const int n_out = force ? std::max(n_bad, std::min(n_worst, static_cast<int>(all.size()))) : n_bad;
    if (n_out == 0)
      return 0;
    std::error_code ec;
    std::filesystem::create_directories("dump", ec);
    std::ofstream log("dump/bad_triangles.log", std::ios::app);
    log << "frame " << _frame << " " << stage << ": " << n_bad << " of " << all.size()
        << " faces below quality " << q_below
        << (force ? " (solve blew up or did not converge: worst faces)" : "") << "\n";
    std::vector<char> hot(x.size(), 0);
    for (int i = 0; i < n_out; ++i) {
      const tri &t = all[static_cast<size_t>(i)];
      const vec3 &a = x[static_cast<size_t>(t.v[0])], &b = x[static_cast<size_t>(t.v[1])],
                 &c = x[static_cast<size_t>(t.v[2])];
      log << "  face " << t.f << " quality " << t.q << " area " << real(0.5) * (b - a).cross(c - a).norm()
          << " verts " << t.v[0] << " " << t.v[1] << " " << t.v[2] << " lengths " << (b - a).norm() << " "
          << (c - b).norm() << " " << (a - c).norm() << " x (" << a.transpose() << ") (" << b.transpose()
          << ") (" << c.transpose() << ")\n";
      for (int k : t.v)
        hot[static_cast<size_t>(k)] = 1;
    }
    const std::string obj =
        "dump/bad_triangles_f" + std::to_string(_frame) + "_" + std::string(stage) + ".obj";
    std::ofstream out(obj);
    std::vector<int> local(x.size(), -1);
    int nv = 0;
    auto vid = [&](int v) {
      if (local[static_cast<size_t>(v)] < 0) {
        local[static_cast<size_t>(v)] = ++nv;
        out << "v " << x[static_cast<size_t>(v)].transpose() << "\n";
      }
      return local[static_cast<size_t>(v)];
    };
    std::vector<char> is_bad(all.size(), 0);
    for (int i = 0; i < n_out; ++i)
      is_bad[static_cast<size_t>(i)] = 1;
    std::ostringstream bad_faces, ring_faces;
    for (size_t i = 0; i < all.size(); ++i) {
      const tri &t = all[i];
      if (!is_bad[i] && !hot[static_cast<size_t>(t.v[0])] && !hot[static_cast<size_t>(t.v[1])] &&
          !hot[static_cast<size_t>(t.v[2])])
        continue;
      std::ostringstream &o = is_bad[i] ? bad_faces : ring_faces;
      o << "f " << vid(t.v[0]) << " " << vid(t.v[1]) << " " << vid(t.v[2]) << "\n";
    }
    out << "g bad\n" << bad_faces.str() << "g ring\n" << ring_faces.str();
    log << "  wrote " << obj << "\n";
    std::cout << "[monge] frame " << _frame << " " << stage << ": " << n_bad << " triangle(s) below "
              << q_below << ", wrote dump/bad_triangles.log and " << obj << std::endl;
    return n_bad;
  }

  /// The frame-start charts (red tight, green loose, blue normal).
  void draw_solved_frames() {
    if (!_cfg.draw.frames || !_e3 || !__M || !__M->verts_are_dense_packed())
      return;
    const std::vector<vec3> &x = asawa::const_get_vec_data(*__M, 0);
    const int nV = __M->vert_count();
    if (static_cast<int>(x.size()) < nV)
      return;
    const std::vector<hepworth::block::vertex_chart> &frames = _e3->vertex_frames;
    if (frames.empty())
      return;
    const real l0 = asawa::shell::avg_length(*__M, x);
    const real nscale = std::max(l0 * _cfg.draw.length, real(1e-3));
    const vec4 red(1, 0, 0, 1);
    const vec4 green(0, 1, 0, 1);
    const vec4 blue(0, 0, 1, 1);
    for (int vi = 0; vi < nV; ++vi) {
      if (static_cast<size_t>(vi) >= frames.size())
        continue;
      const hepworth::block::vertex_chart &c = frames[static_cast<size_t>(vi)];
      hepworth::block::shape_w W;
      vec3 T, B, N;
      if (!hepworth::block::vertex_chart_at(&frames, vi, W, T, B, N))
        continue;
      const vec3 &xi = x[static_cast<size_t>(vi)];
      if (!xi.allFinite())
        continue;
      N = N.normalized();
      geometry_logger::line(xi - nscale * N, xi + nscale * N, blue);
      hepworth::block::shape_w axes = hepworth::block::shape_with_axes(W);
      if (!axes.ok) {
        geometry_logger::line(xi - nscale * T, xi + nscale * T, red);
        geometry_logger::line(xi - nscale * B, xi + nscale * B, green);
        continue;
      }
      auto draw_principal = [&](real ex, real ey, real k, const vec4 &col) {
        vec3 e = ex * T + ey * B;
        e -= N * e.dot(N);
        if (!(e.squaredNorm() > real(1e-16)) || !e.allFinite())
          return;
        e.normalize();
        real half = nscale;
        if (_cfg.draw.curvature) {
          const real ak = std::abs(k);
          if (!std::isfinite(ak))
            return;
          half = nscale * ak;
        }
        if (!(half > real(0)))
          return;
        geometry_logger::line(xi - half * e, xi + half * e, col);
      };
      draw_principal(axes.e1x, axes.e1y, axes.k1, red);
      draw_principal(axes.e2x, axes.e2y, axes.k2, green);
    }
  }

  const hepworth::block::shell_e3_block::ptr &e3() const { return _e3; }
  /// Convergence of the last solver step (iterates, energies, last step).
  const hepworth::block::projection_solver::step_report &last_solve() const { return _solver.last_step; }
  /// Range of the last frame's Moebius log-scale `u` (0 when off).
  asawa::shell::shell::ptr __M;
  asawa::shell::dynamic::ptr __surf;

private:
  /// The ring axis ratio and shear, and the two growths, on the frame charts.
  void push_position_rows(hepworth::block::solver_context &ctx) {
    namespace hb = hepworth::block;
    if (!_e3 || ctx.blocks.empty() || !__M->verts_are_dense_packed())
      return;
    const std::vector<vec3> &x = _shell->xs->get();
    if (_e3->vertex_frames.size() != x.size() || _e3->table.n_verts != static_cast<int>(x.size()))
      return;
    ctx.shell_mesh = __M.get();
    const position_distortion &p = _cfg.position;
    const std::vector<char> live(x.size(), 1);
    hb::init_axis_ratio(*__M, ctx.constraints, x, live, {ctx.blocks[0]}, p.w_axis_ratio, p.axis_ratio,
                        &_e3->vertex_frames);
    hb::init_shear(*__M, ctx.constraints, x, live, {ctx.blocks[0]}, p.w_shear, shear_now(), &_e3->vertex_frames);
    if (p.sector.w > real(0) && p.sector.order >= 2)
      hb::init_sector_arap(*__M, ctx.constraints, x, live, {ctx.blocks[0]}, p.sector);
    if (p.metric_ring.w > real(0)) {
      if (const std::vector<vec3> *x0 = metric_carrier(x)) {
        hb::metric_ring_config mr = p.metric_ring;
        mr.angle = winding_angle(mr.winding, mr.angle);
        std::vector<vec3> &G = asawa::get_vec_data(*__M, _metric_g_slot);
        hb::advance_metric_ring(*__M, x, *x0, live, mr, G, &_e3->vertex_frames);
        hb::init_metric_ring(*__M, ctx.constraints, x, *x0, live, {ctx.blocks[0]}, mr, G, &_e3->vertex_frames);
      }
    }
    hb::cross_ratio_config cr = p.cross_ratio;
    cr.angle = winding_angle(cr.winding, cr.angle);
    hb::init_cross_ratio(*__M, ctx.constraints, x, p.w_cr, cr, {ctx.blocks[0]},
                         &_e3->vertex_frames);
    hb::init_triangle_shear(*__M, ctx.constraints, x, p.w_triangle_shear, triangle_shear_now(),
                            &_e3->vertex_frames, {ctx.blocks[0]});
    hb::flat_growth_target fg = p.flat_growth;
    // A winding gives the angle from the tight direction; the growth axis is
    // measured from the loose one.
    if (_torus_fit && (fg.winding.ring != 0 || fg.winding.tube != 0))
      fg.angle = real(0.5 * M_PI) - winding_angle(fg.winding, real(0));
    hb::init_flat_growth(_e3->table, x, _e3->vertex_frames, fg, p.w_flat_growth, ctx.constraints,
                         hb::select_blocks<0>(ctx));
    // Per-metric visco-elastic length + enclosed volume.
    if (p.length.rest && p.w_length > 0)
      push_rest_metric(ctx, x, p.w_length);
    if (p.volume.rest && p.w_volume > 0)
      push_enclosed_volume(ctx, x, p.w_volume);
  }

  /// Contact net + quaternionic catalog (no shape-space frame_rows / memory).
  void push_curvature(hepworth::block::solver_context &ctx) {
    namespace hb = hepworth::block;
    const curvature_config &c = _cfg.project.curvature;
    if (c.kind != curvature_solver::contact_net || !(c.w_coupling > 0.0) || !_e3 || !_shell ||
        ctx.blocks.empty() || !_e3->frame_dof() || !__M->verts_are_dense_packed() || _e3->table.n_edges <= 0)
      return;
    const std::vector<vec3> &x = _shell->xs->get();
    if (static_cast<int>(x.size()) != _e3->table.n_verts || _e3->normal.size() != x.size())
      return;
    ctx.shell_mesh = __M.get();
    hepworth::sim_block::ptr pos = ctx.blocks[0];
    if (c.rows == contact_rows::projection) {
      for (const auto &row : hb::make_contact_projection(&_e3->table, x, _e3->frame, c.w_coupling,
                                                         {pos, _e3->frame_dof()}))
        ctx.constraints.push_back(row);
    } else {
      ctx.constraints.push_back(hb::contact_net_gn::create(&_e3->table, x, _e3->normal, std::vector<vec3>{},
                                                           c.w_coupling,
                                                           std::vector<hepworth::sim_block::ptr>{pos, _e3->frame_dof()}));
    }
    push_loxodrome(ctx);
    push_chiral_armon(ctx);
    push_writhe(ctx);
    push_twist_bifurcation(ctx);
    push_hopf(ctx);
    push_willmore(ctx);
    push_cmc(ctx);
    push_dupin(ctx);
    push_gradtl(ctx);
    push_frank(ctx);
    push_sector_shape(ctx);
    push_kappa_max(ctx);
    push_shape_memory(ctx);
  }

  /// Softplus spoke barrier on excess `|κ|_max` (frames + positions).
  void push_kappa_max(hepworth::block::solver_context &ctx) {
    namespace hb = hepworth::block;
    const quaternionic_config &qcfg = _cfg.quaternionic;
    const std::vector<vec3> &x = _shell->xs->get();
    if (!_e3->frame_dof() || _e3->frame.size() != x.size() || ctx.blocks.empty())
      return;
    if (!(qcfg.w_kappa_max > real(0)))
      return;
    hb::init_kappa_max(_e3->table, x, _e3->frame, ctx.constraints,
                       {ctx.blocks[0], _e3->frame_dof()}, qcfg.kappa_max, qcfg.w_kappa_max);
  }

  /// Visco-elastic shape memory on frames (creeps the rest datum first).
  void push_shape_memory(hepworth::block::solver_context &ctx) {
    namespace hb = hepworth::block;
    const quaternionic_config &qcfg = _cfg.quaternionic;
    const std::vector<vec3> &x = _shell->xs->get();
    if (!_e3->frame_dof() || _e3->frame.size() != x.size() || ctx.blocks.empty())
      return;
    if (!(qcfg.w_shape_memory > real(0)) || _shape_memory_slot < 0)
      return;
    std::vector<vec3> &S_rest = asawa::get_vec_data(*__M, _shape_memory_slot);
    hb::init_shape_memory(_e3->table, x, _e3->frame, S_rest, ctx.constraints,
                          {ctx.blocks[0], _e3->frame_dof()}, qcfg.shape_memory, qcfg.w_shape_memory);
  }

  /// Shape-tensor follow of the sector landing (frames of the follower ring).
  void push_sector_shape(hepworth::block::solver_context &ctx) {
    namespace hb = hepworth::block;
    const auto &shape_sector = _cfg.quaternionic.shape_sector;
    const std::vector<vec3> &x = _shell->xs->get();
    if (!_e3->frame_dof() || _e3->frame.size() != x.size() || ctx.blocks.empty())
      return;
    if (!(shape_sector.w > real(0)) || shape_sector.order < 2)
      return;
    hb::init_sector_shape(*__M, _e3->table, x, _e3->frame, ctx.constraints,
                          {ctx.blocks[0], _e3->frame_dof()}, shape_sector);
  }

  /// Frank energy on the principal direction (MATH.md 19.24).
  void push_frank(hepworth::block::solver_context &ctx) {
    namespace hb = hepworth::block;
    const quaternionic_config &qcfg = _cfg.quaternionic;
    const std::vector<vec3> &x = _shell->xs->get();
    if (!_e3->frame_dof() || _e3->frame.size() != x.size() || ctx.blocks.empty())
      return;
    if (!(qcfg.w_frank > 0))
      return;
    ctx.constraints.push_back(hb::frank_quat::create(
        &_e3->table, x, _e3->frame, qcfg.frank, qcfg.w_frank,
        std::vector<hepworth::sim_block::ptr>{ctx.blocks[0], _e3->frame_dof()}));
  }

  /// Soft traceless Dirichlet on frames (MATH.md 19.24).
  void push_gradtl(hepworth::block::solver_context &ctx) {
    namespace hb = hepworth::block;
    const quaternionic_config &qcfg = _cfg.quaternionic;
    const std::vector<vec3> &x = _shell->xs->get();
    if (!_e3->frame_dof() || _e3->frame.size() != x.size() || ctx.blocks.empty())
      return;
    if (!(qcfg.w_gradtl > 0))
      return;
    ctx.constraints.push_back(hb::gradtl_quat::create(
        &_e3->table, x, qcfg.gradtl, qcfg.w_gradtl,
        std::vector<hepworth::sim_block::ptr>{ctx.blocks[0], _e3->frame_dof()}));
  }

  /// Soft Willmore proxy on frames (MATH.md 19.24).
  void push_willmore(hepworth::block::solver_context &ctx) {
    namespace hb = hepworth::block;
    const quaternionic_config &qcfg = _cfg.quaternionic;
    const std::vector<vec3> &x = _shell->xs->get();
    if (!_e3->frame_dof() || _e3->frame.size() != x.size() || ctx.blocks.empty())
      return;
    if (qcfg.w_willmore > 0) {
      std::vector<real> guide(x.size());
      for (size_t v = 0; v < x.size(); ++v)
        guide[v] = winding_angle(qcfg.willmore.winding, real(0));
      ctx.constraints.push_back(hb::willmore_quat::create(
          &_e3->table, guide, qcfg.willmore, qcfg.w_willmore,
          std::vector<hepworth::sim_block::ptr>{ctx.blocks[0], _e3->frame_dof()}));
    }
  }

  /// Soft CMC on frames: vertex mean curvature H(Y) → H★.
  void push_cmc(hepworth::block::solver_context &ctx) {
    namespace hb = hepworth::block;
    namespace fd = hb::frame_detail;
    const quaternionic_config &qcfg = _cfg.quaternionic;
    const std::vector<vec3> &x = _shell->xs->get();
    if (!_e3->frame_dof() || _e3->frame.size() != x.size() || ctx.blocks.empty())
      return;
    if (!(qcfg.w_cmc > 0))
      return;
    hb::cmc_target spec = qcfg.cmc;
    if (spec.axis == hb::cmc_axis::anisotropic)
      spec.aniso.angle = winding_angle(spec.aniso.winding, spec.aniso.angle);
    // The projection row lands the ring-operator H. A directed curvature
    // stays on the Gauss-Newton row.
    if (qcfg.cmc_projection && spec.axis == hb::cmc_axis::isotropic) {
      real Hstar = spec.H0;
      if (spec.mode == hb::cmc_mode::mean) {
        std::vector<vec3> N(x.size());
        for (size_t i = 0; i < x.size(); ++i)
          N[i] = hb::loxodrome_detail::frame_N(_e3->frame[i]);
        const auto rings = hb::build_rings(_e3->table, x, N, 0);
        real Hm = 0, At = 0;
        for (const auto &rg : rings) {
          Hm += rg.A0 * rg.H0;
          At += rg.A0;
        }
        Hstar = At > real(0) ? Hm / At : real(0);
      }
      auto rows = hb::make_cmc_projection(_e3->table, x, _e3->frame, Hstar, qcfg.w_cmc,
                                          std::vector<hepworth::sim_block::ptr>{ctx.blocks[0], _e3->frame_dof()});
      for (auto &row : rows)
        ctx.constraints.push_back(std::move(row));
      return;
    }
    if (spec.mode == hb::cmc_mode::mean) {
      const auto tp = kusama::contact_net::build_topology(_e3->table);
      const size_t nv = x.size();
      std::vector<fd::frame3> F(nv);
      for (size_t i = 0; i < nv; ++i)
        F[i] = fd::frame_of(_e3->frame[i]);
      std::vector<real> A(nv, 0);
      for (const auto &tr : tp.tris) {
        const vec3 &a = x[static_cast<size_t>(tr[0])];
        const vec3 &b = x[static_cast<size_t>(tr[1])];
        const vec3 &c = x[static_cast<size_t>(tr[2])];
        const real At3 = real(0.5) * (b - a).cross(c - a).norm();
        if (!(At3 > real(0)))
          continue;
        for (int k = 0; k < 3; ++k)
          A[static_cast<size_t>(tr[static_cast<size_t>(k)])] += At3 / real(3);
      }
      real Hm = 0, At = 0;
      for (size_t v = 0; v < nv; ++v) {
        Hm += A[v] * hb::axis_curvature(fd::fit_vertex_tensor(tp, static_cast<int>(v), x, F), spec.axis, spec.aniso);
        At += A[v];
      }
      spec.H_star = At > real(0) ? Hm / At : real(0);
    }
    ctx.constraints.push_back(hb::cmc::create(
        &_e3->table, spec, qcfg.w_cmc,
        std::vector<hepworth::sim_block::ptr>{ctx.blocks[0], _e3->frame_dof()}));
  }

  /// Soft Dupin energy on frames (MATH.md 19.24).
  void push_dupin(hepworth::block::solver_context &ctx) {
    namespace hb = hepworth::block;
    const quaternionic_config &qcfg = _cfg.quaternionic;
    const std::vector<vec3> &x = _shell->xs->get();
    if (!_e3->frame_dof() || _e3->frame.size() != x.size() || ctx.blocks.empty())
      return;
    if (!(qcfg.w_dupin > 0))
      return;
    ctx.constraints.push_back(hb::dupin_quat::create(
        &_e3->table, x, _e3->frame, qcfg.dupin, qcfg.w_dupin,
        std::vector<hepworth::sim_block::ptr>{ctx.blocks[0], _e3->frame_dof()}));
  }

  /// Soft Hopf structure on frames (MATH.md 19.24).
  void push_hopf(hepworth::block::solver_context &ctx) {
    namespace hb = hepworth::block;
    const quaternionic_config &qcfg = _cfg.quaternionic;
    const std::vector<vec3> &x = _shell->xs->get();
    if (!_e3->frame_dof() || _e3->frame.size() != x.size() || ctx.blocks.empty())
      return;
    if (qcfg.w_hopf > 0) {
      std::vector<real> guide(x.size());
      for (size_t v = 0; v < x.size(); ++v)
        guide[v] = winding_angle(qcfg.hopf.winding, real(0));
      ctx.constraints.push_back(hb::hopf::create(
          &_e3->table, guide, qcfg.hopf, qcfg.w_hopf,
          std::vector<hepworth::sim_block::ptr>{ctx.blocks[0], _e3->frame_dof()}));
    }
  }

  /// Soft twist pitchfork on frames (MATH.md 19.24).
  void push_twist_bifurcation(hepworth::block::solver_context &ctx) {
    namespace hb = hepworth::block;
    const quaternionic_config &qcfg = _cfg.quaternionic;
    const std::vector<vec3> &x = _shell->xs->get();
    if (!_e3->frame_dof() || _e3->frame.size() != x.size() || ctx.blocks.empty())
      return;
    if (qcfg.w_twist_bifurcation > 0) {
      std::vector<real> guide(x.size());
      for (size_t v = 0; v < x.size(); ++v)
        guide[v] = winding_angle(qcfg.twist_bifurcation.winding, real(0));
      ctx.constraints.push_back(hb::twist_bifurcation::create(
          &_e3->table, guide, x, _e3->frame, qcfg.twist_bifurcation, qcfg.w_twist_bifurcation,
          std::vector<hepworth::sim_block::ptr>{ctx.blocks[0], _e3->frame_dof()}));
    }
  }

  /// Soft Armon E_S+E_B on immersion (MATH.md 19.24; paper-faithful).
  void push_chiral_armon(hepworth::block::solver_context &ctx) {
    namespace hb = hepworth::block;
    const quaternionic_config &qcfg = _cfg.quaternionic;
    const std::vector<vec3> &x = _shell->xs->get();
    if (!_e3->frame_dof() || _e3->frame.size() != x.size() || ctx.blocks.empty())
      return;
    if (qcfg.w_chiral > 0 && std::abs(qcfg.chiral.k0) > 0) {
      const std::vector<vec3> *x0 = nullptr;
      const std::vector<vec3> *N0 = nullptr;
      if (!shape_rest(x, _e3->normal, x0, N0))
        return;
      if (qcfg.chiral_projection) {
        real len = 0;
        int nl = 0;
        for (int f = 0; f < _e3->table.n_faces; ++f) {
          const auto &id = _e3->table.ids[static_cast<size_t>(f)];
          for (int i = 0; i < 3; ++i) {
            const int a = id[static_cast<size_t>(i)];
            const int b = id[static_cast<size_t>((i + 1) % 3)];
            const real L = (x[static_cast<size_t>(b)] - x[static_cast<size_t>(a)]).norm();
            if (L > real(0)) {
              len += L;
              ++nl;
            }
          }
        }
        const real hl = nl > 0 ? len / real(nl) : real(1);
        const real te = std::max(qcfg.chiral.t_eff, real(1e-12));
        const real w_S = qcfg.w_chiral * (hl / te) * (hl / te);
        auto rows = hb::make_armon_projection(
            _e3->table, *x0, *N0, x, _e3->frame, qcfg.chiral.k0, qcfg.chiral.angle, qcfg.w_chiral, w_S,
            std::vector<hepworth::sim_block::ptr>{ctx.blocks[0], _e3->frame_dof()});
        for (auto &row : rows)
          ctx.constraints.push_back(std::move(row));
        return;
      }
      ctx.constraints.push_back(hb::chiral_armon::create(
          &_e3->table, *x0, *N0, qcfg.chiral, qcfg.w_chiral,
          std::vector<hepworth::sim_block::ptr>{ctx.blocks[0], _e3->frame_dof()}));
    }
  }

  /// ∇κ₂ crossed with the tight principal direction (MATH.md 19.24).
  void push_writhe(hepworth::block::solver_context &ctx) {
    namespace hb = hepworth::block;
    const quaternionic_config &qcfg = _cfg.quaternionic;
    const std::vector<vec3> &x = _shell->xs->get();
    if (!_e3->frame_dof() || _e3->frame.size() != x.size() || ctx.blocks.empty())
      return;
    if (!(qcfg.w_writhe > 0))
      return;
    const std::vector<vec3> *x0 = nullptr;
    const std::vector<vec3> *N0 = nullptr;
    if (!shape_rest(x, _e3->normal, x0, N0))
      return;
    ctx.constraints.push_back(hb::writhe_cross::create(
        &_e3->table, *x0, *N0, qcfg.writhe, qcfg.w_writhe,
        std::vector<hepworth::sim_block::ptr>{ctx.blocks[0], _e3->frame_dof()}));
  }

  /// Frame-0 positions and normals. Filled from the live mesh where NaN, then
  /// crept by `chiral.r_g` / `r_c` once per frame.
  bool shape_rest(const std::vector<vec3> &x, const std::vector<vec3> &N, const std::vector<vec3> *&x0,
                  const std::vector<vec3> *&N0) {
    if (_metric_x_slot < 0 || _metric_N_slot < 0)
      return false;
    std::vector<vec3> &X0 = asawa::get_vec_data(*__M, _metric_x_slot);
    std::vector<vec3> &n0 = asawa::get_vec_data(*__M, _metric_N_slot);
    if (X0.size() != x.size() || n0.size() != N.size())
      return false;
    const bool step = _shape_rest_frame != _frame;
    if (step)
      _shape_rest_frame = _frame;
    const real rg = step ? _cfg.quaternionic.chiral.r_g : real(0);
    const real rc = step ? _cfg.quaternionic.chiral.r_c : real(0);
    for (size_t i = 0; i < x.size(); ++i) {
      if (!X0[i].allFinite())
        X0[i] = x[i];
      else if (rg > real(0))
        X0[i] += rg * (x[i] - X0[i]);
      if (!n0[i].allFinite())
        n0[i] = N[i];
      else if (rc > real(0)) {
        n0[i] += rc * (N[i] - n0[i]);
        if (n0[i].norm() > real(0))
          n0[i].normalize();
      }
    }
    x0 = &X0;
    N0 = &n0;
    return true;
  }

  /// Soft loxodrome GN residual on frames (MATH.md 19.24).
  void push_loxodrome(hepworth::block::solver_context &ctx) {
    namespace hb = hepworth::block;
    const quaternionic_config &qcfg = _cfg.quaternionic;
    const std::vector<vec3> &x = _shell->xs->get();
    if (!_e3->frame_dof() || _e3->frame.size() != x.size() || ctx.blocks.empty())
      return;
    const bool abs_on = qcfg.loxodrome.residual == hb::loxodrome_residual::absolute &&
                        std::abs(qcfg.loxodrome.kappa0) > 0;
    const bool null_on = qcfg.loxodrome.residual != hb::loxodrome_residual::absolute;
    const bool soft_on = qcfg.w_loxodrome > 0 && (abs_on || null_on);
    if (soft_on) {
      std::vector<real> guide(x.size());
      for (size_t v = 0; v < x.size(); ++v)
        guide[v] = winding_angle(qcfg.loxodrome.winding, real(0));
      ctx.constraints.push_back(hb::loxodrome::create(
          &_e3->table, guide, qcfg.loxodrome, qcfg.w_loxodrome,
          std::vector<hepworth::sim_block::ptr>{ctx.blocks[0], _e3->frame_dof()}));
    }
  }

  void push_enclosed_volume(hepworth::block::solver_context &ctx, const std::vector<vec3> &x, real w) {
    namespace hb = hepworth::block;
    if (!(w > 0.0) || !_e3 || ctx.blocks.empty())
      return;
    if (!std::isfinite(_volume_ref))
      _volume_ref = enclosed_volume(x);
    ctx.constraints.push_back(hb::enclosed_volume_hold::create(
        &_e3->table, _volume_ref, w, std::vector<hepworth::sim_block::ptr>{ctx.blocks[0]}));
  }

  /// Fill NaNs on the metric carrier from live `x`; return pointer or null.
  const std::vector<vec3> *metric_carrier(const std::vector<vec3> &x) {
    if (_metric_x_slot < 0)
      return nullptr;
    std::vector<vec3> &x0 = asawa::get_vec_data(*__M, _metric_x_slot);
    if (x0.size() != x.size())
      return nullptr;
    for (size_t i = 0; i < x.size(); ++i)
      if (!x0[i].allFinite())
        x0[i] = x[i];
    return &x0;
  }

  /// Frame-0 edge lengths from the shared metric carrier.
  void push_rest_metric(hepworth::block::solver_context &ctx, const std::vector<vec3> &x, real w) {
    namespace hb = hepworth::block;
    if (!(w > 0.0) || !_e3)
      return;
    const std::vector<vec3> *x0p = metric_carrier(x);
    if (!x0p)
      return;
    const std::vector<vec3> &x0 = *x0p;
    for (int e = 0; e < _e3->table.n_edges; ++e) {
      const std::array<int, 2> v = hb::growth_detail::edge_ends(_e3->table, e);
      if (v[0] < 0)
        continue;
      const real l0 = (x0[static_cast<size_t>(v[1])] - x0[static_cast<size_t>(v[0])]).norm();
      if (!(l0 > real(0)))
        continue;
      auto row = hb::edge_strain::create(std::vector<index_t>{v[0], v[1]}, x, w, hb::select_blocks<0>(ctx));
      row->set_goal_length(l0);
      ctx.constraints.push_back(row);
    }
  }

  real enclosed_volume(const std::vector<vec3> &x) const {
    real v = 0;
    for (const auto &id : _e3->table.ids)
      v += x[static_cast<size_t>(id[0])].dot(x[static_cast<size_t>(id[1])].cross(x[static_cast<size_t>(id[2])])) /
           real(6);
    return v;
  }

  /// The config's shear list with each `winding` entry's angle set from the
  /// startup torus.
  std::vector<hepworth::block::triangle_shear_target> triangle_shear_now() const {
    std::vector<hepworth::block::triangle_shear_target> out = _cfg.position.triangle_shear;
    for (hepworth::block::triangle_shear_target &s : out)
      s.angle = winding_angle(s.winding, s.angle);
    return out;
  }

  std::vector<hepworth::block::shear_target> shear_now() const {
    std::vector<hepworth::block::shear_target> out = _cfg.position.shear;
    for (hepworth::block::shear_target &s : out) {
      s.angle = winding_angle(s.winding, s.angle);
      // Demo basics: uniform shear (ignore measure/power/axis policy knobs).
      s.power = 0;
      s.measure = hepworth::block::growth_measure::off_umbilic;
      s.axis = hepworth::block::shear_axis::principal;
      s.axis_q = 0;
    }
    return out;
  }

  /// One normal wave. Normals are taken before any vertex moves.
  static void perturb_vertices(asawa::shell::shell &M, std::vector<vec3> &x, real amp_edges) {
    if (!(std::abs(amp_edges) > real(0)))
      return;
    const real l0 = asawa::shell::avg_length(M, x);
    const real amp = amp_edges * l0;
    const int n = static_cast<int>(x.size());
    std::vector<vec3> off(static_cast<size_t>(std::max(n, 0)), vec3::Zero());
    for (int i = 0; i < n; ++i) {
      if (static_cast<int>(M.vbegin(asawa::shell::vert_id(i))) < 0)
        continue;
      vec3 nrm = asawa::shell::vert_normal(M, asawa::shell::vert_id(i), x);
      if (!nrm.allFinite() || !(nrm.squaredNorm() > real(1e-16)))
        continue;
      nrm.normalize();
      const vec3 &p = x[static_cast<size_t>(i)];
      const real wave = std::sin(real(3) * p.x()) * std::cos(real(2) * p.y()) * std::sin(real(5) * p.z());
      off[static_cast<size_t>(i)] = amp * nrm;
    }
    for (int i = 0; i < n; ++i)
      x[static_cast<size_t>(i)] += off[static_cast<size_t>(i)];
  }

  /// Independent normal offset. Normals are taken before any vertex moves.
  static void perturb_vertices_noise(asawa::shell::shell &M, std::vector<vec3> &x, real amp_edges) {
    if (!(std::abs(amp_edges) > real(0)))
      return;
    const real l0 = asawa::shell::avg_length(M, x);
    const real amp = amp_edges * l0;
    const int n = static_cast<int>(x.size());
    std::vector<vec3> off(static_cast<size_t>(std::max(n, 0)), vec3::Zero());
    std::mt19937 rng{std::random_device{}()};
    std::uniform_real_distribution<real> pick(real(-1), real(1));
    for (int i = 0; i < n; ++i) {
      if (static_cast<int>(M.vbegin(asawa::shell::vert_id(i))) < 0)
        continue;
      vec3 nrm = asawa::shell::vert_normal(M, asawa::shell::vert_id(i), x);
      if (!nrm.allFinite() || !(nrm.squaredNorm() > real(1e-16)))
        continue;
      nrm.normalize();
      off[static_cast<size_t>(i)] = amp * pick(rng) * nrm;
    }
    for (int i = 0; i < n; ++i)
      x[static_cast<size_t>(i)] += off[static_cast<size_t>(i)];
  }

  static bool ends_with(const std::string &s, const std::string &suf) {
    return s.size() >= suf.size() && s.compare(s.size() - suf.size(), suf.size(), suf) == 0;
  }

  static asawa::shell::shell::ptr mesh_from_tables(std::vector<vec3> vertices,
                                                   std::vector<std::vector<int>> faces) {
    std::vector<index_t> corners_next, corners_vert, corners_face;
    asawa::assemble_table(vertices, faces, corners_next, corners_vert, corners_face);
    asawa::shell::shell::ptr M = asawa::shell::shell::create(corners_next, corners_vert, corners_face);
    auto vdata = asawa::datum_t<vec3>::create(asawa::prim_type::VERTEX, vertices);
    M->insert_datum(vdata);
    return M;
  }

  static asawa::shell::shell::ptr load_ascii_ply(const std::string &path) {
    std::ifstream in(path);
    if (!in)
      throw std::runtime_error("PLY asset '" + path + "' did not open");
    std::string line;
    std::getline(in, line);
    int nvert = 0;
    int nface = 0;
    int vert_props = 0;
    bool in_vert = false;
    while (std::getline(in, line)) {
      if (line == "end_header")
        break;
      if (line.rfind("element vertex", 0) == 0) {
        nvert = std::stoi(line.substr(std::string("element vertex").size()));
        in_vert = true;
      } else if (line.rfind("element face", 0) == 0) {
        nface = std::stoi(line.substr(std::string("element face").size()));
        in_vert = false;
      } else if (in_vert && line.rfind("property", 0) == 0) {
        ++vert_props;
      }
    }
    if (nvert <= 0 || nface <= 0 || vert_props < 3)
      throw std::runtime_error("PLY asset '" + path + "' has no triangles");
    std::vector<vec3> vertices;
    vertices.reserve(static_cast<size_t>(nvert));
    for (int i = 0; i < nvert; ++i) {
      double x = 0, y = 0, z = 0;
      in >> x >> y >> z;
      for (int p = 3; p < vert_props; ++p) {
        double skip = 0;
        in >> skip;
      }
      vertices.emplace_back(x, y, z);
    }
    std::vector<std::vector<int>> faces;
    faces.reserve(static_cast<size_t>(nface));
    for (int i = 0; i < nface; ++i) {
      int n = 0;
      in >> n;
      std::vector<int> f(static_cast<size_t>(std::max(n, 0)));
      for (int k = 0; k < n; ++k)
        in >> f[static_cast<size_t>(k)];
      if (n >= 3)
        faces.push_back(std::move(f));
    }
    if (!in)
      throw std::runtime_error("PLY asset '" + path + "' ended early");
    return mesh_from_tables(std::move(vertices), std::move(faces));
  }

  static asawa::shell::shell::ptr make_mesh(const std::string &path, int ring = 48, int tube = 24) {
    if (path.empty()) {
      const real R = 1.0;
      const real r = 0.33;
      auto M = asawa::shell::load_torus(R, r, std::max(ring, 3), std::max(tube, 3));
      return M;
    }
    if (ends_with(path, ".ply") || ends_with(path, ".PLY"))
      return load_ascii_ply(path);
    return asawa::shell::load_obj(path);
  }

  /// Per-vertex dual areas (a third of each incident face) and their
  /// area-weighted centroid.
  std::vector<real> vertex_areas(const std::vector<vec3> &x) const {
    std::vector<real> a(x.size(), real(0));
    for (auto fi : __M->get_face_range()) {
      const asawa::shell::FaceId fid = asawa::shell::face_id(fi);
      if (__M->fsize(fid) != 3)
        continue;
      const auto t = __M->get_tri(fid);
      const real A = asawa::shell::face_area(*__M, fid, x) / real(3);
      for (int k = 0; k < 3; ++k) {
        const int vi = static_cast<int>(t[k]);
        if (vi >= 0 && static_cast<size_t>(vi) < a.size())
          a[static_cast<size_t>(vi)] += A;
      }
    }
    return a;
  }

  vec3 area_centroid(const std::vector<vec3> &x) const {
    const std::vector<real> a = vertex_areas(x);
    vec3 c = vec3::Zero();
    real A = 0;
    for (size_t i = 0; i < x.size(); ++i) {
      c += a[i] * x[i];
      A += a[i];
    }
    return A > real(0) ? vec3(c / A) : c;
  }

  /// `position_distortion::recenter`: translate back to `_center0` and drop
  /// the area-weighted mean velocity.
  void recenter_mesh() {
    if (!_cfg.position.recenter || !__M)
      return;
    std::vector<vec3> &x = asawa::get_vec_data(*__M, 0);
    std::vector<vec3> &v = asawa::get_vec_data(*__M, 1);
    const std::vector<real> a = vertex_areas(x);
    vec3 c = vec3::Zero(), vm = vec3::Zero();
    real A = 0;
    for (size_t i = 0; i < x.size(); ++i) {
      c += a[i] * x[i];
      if (i < v.size())
        vm += a[i] * v[i];
      A += a[i];
    }
    if (!(A > real(0)))
      return;
    const vec3 d = c / A - _center0;
    vm /= A;
    for (vec3 &p : x)
      p -= d;
    for (vec3 &u : v)
      u -= vm;
  }

  /// Torus of revolution through `x`: axis the least-spread direction about
  /// the centroid, `R` and `r` from the distances to it. False unless
  /// `0 < r < R`.
  static bool fit_torus(const std::vector<vec3> &x, real &R, real &r) {
    if (x.size() < 8)
      return false;
    vec3 c = vec3::Zero();
    for (const vec3 &p : x)
      c += p;
    c /= real(x.size());
    mat3 C = mat3::Zero();
    for (const vec3 &p : x)
      C += (p - c) * (p - c).transpose();
    Eigen::SelfAdjointEigenSolver<mat3> es(C);
    const vec3 axis = es.eigenvectors().col(0).normalized();
    real lo = std::numeric_limits<real>::max(), hi = 0;
    for (const vec3 &p : x) {
      const vec3 d = p - c;
      const real rho = (d - axis * d.dot(axis)).norm();
      lo = std::min(lo, rho);
      hi = std::max(hi, rho);
    }
    R = real(0.5) * (hi + lo);
    r = real(0.5) * (hi - lo);
    return r > real(0) && r < R;
  }

  /// The angle from the tube circle (the tight tangent) of a line winding
  /// `w` on the startup torus, `handedness * atan2(ring * sqrt(R^2 - r^2),
  /// tube * r)`; `fallback` without a fit or windings.
  real winding_angle(const hepworth::block::stretch_winding &w, real fallback) const {
    if (!_torus_fit)
      return fallback;
    return hepworth::block::loxodrome_angle(w, _torus_R, _torus_r, fallback);
  }



  monge_fairing_demo_config _cfg;
  /// First frame's enclosed volume (`position.volume` reference).
  real _volume_ref = std::numeric_limits<real>::quiet_NaN();
  /// Vertex datum holding the torus row's persistent one-ring medial depth.
  index_t _torus_depth_slot = -1;
  /// Position-space metric carrier (frame-0 / remesh rest positions).
  index_t _metric_x_slot = -1;
  index_t _metric_N_slot = -1;
  /// Ring-metric rest map, `(d_g, a_g, s_g)` per vertex.
  index_t _metric_g_slot = -1;
  index_t _shape_memory_slot = -1;
  int _shape_rest_frame = -1;
  /// Range of the last frame's Moebius log-scale `u` (0 when off).
  bool _torus_fit = false;
  real _torus_R = 0, _torus_r = 0;
  vec3 _center0 = vec3::Zero();
  int _frame = 0;
  hepworth::block::shell_position_block::ptr _shell;
  hepworth::block::shell_e3_block::ptr _e3;
  hepworth::block::block_solver_config<hepworth::block::shell_position_block, hepworth::block::shell_e3_block>
      _solver_config;
  hepworth::block::projection_solver _solver;
};

} // namespace duchamp
} // namespace gaudi
