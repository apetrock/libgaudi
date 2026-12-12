#include <algorithm>
#include <cstdio>
#include <array>
#include <chrono>
#include <cstdlib>
#include <iostream>
#include <string>

#include "gaudi/duchamp/monge_fairing_demo.hpp"
#include "gaudi/hepworth/block/edge_shape_goals.hpp"
#include "gaudi/hepworth/block/shape_det_conserve.hpp"
#include "gaudi/hepworth/block/edge_shape_fair.hpp"
#include "gaudi/kusama/principal_curvature_solver.hpp"

// Runs the monge fairing demo headless with the curvature solver and prints,
// per frame: mean / max |dx|, the fitted torus ring and tube radii, the
// principal-curvature roughness (mean |H_i - H_j| over edges), the angular
// momentum of the vertex velocities, the vertex count, and wall time.
//
//   principal_curvature_probe [frames] [label] [w] [pd iterations]
//                   [remesh] [linmid] [nodrive] [refresh=K] [backtracks=K] [areafree] [areaband=lo:hi] [warea=W]
//                   [solver=contact_net|off] [nmass=C]
//                   [wotorus=W] [aratio=W] [wshear=W] [samt=S] [swind=ring:tube[:hand]]
//                   [wmetric=W] [mtan=X] [mbit=Y] [mskew=S] [mangle=RAD] [mwind=ring:tube[:hand]] [mcreep=C] [mlag=L]
//                   [wsector=W] [sorder=N] [wshape=W] [shorder=N]
//                   [nmass=M] [cnetproj=0|1] [wcr=W] [crstretch=S] [crshear=G] [crangle=A] [crwind=r:t[:h]] [wtshear=W] [cshear=G] [wconf=W]
//                   [wflat=W] [fg=G] [fmeasure=flat|mean|aniso|klo|offumb] [fpow=P] [fiso=I] [fangle=DEG] [fwind=ring:tube[:hand]]
//                   [wlox=W] [k0=K] [psi=RAD] [lwind=ring:tube[:hand]] [qrho=R]
//                   [loxo=absolute|phase|hopf|trace_free|B0|N1|N2|N3]
//                   [warmon=W] [ak0=K] [aangle=RAD] [aopen=RAD] [teff=T] [awind=ring:tube[:hand]]
//                   [wbeta=W] [beta=RAD]
//                   [wbifur=W] [bifur=michell|perversion|von_karman|pearling]
//                   [bdrive=D] [mgamma=G] [bmu=M] [blam=L] [bH0=H] [bgamma=G]
//                   (legacy: tau0=/tauc= → drive=tau0/tauc)
//                   [rel=0|1] [whopf=W] [H0=H] [zabs=Z] [hpsi=RAD]
//                   [wwill=W] [wpinch=huber|cross] [rmin=R] [kmax=K]
//                   [wcmc=W] [cmcmode=constant|mean] [cmch0=H] [cmcaxis=isotropic|anisotropic|k0|k1|both]
//                   [cmcb=B] [cmcangle=RAD] [cmwind=ring:tube[:hand]] [cmcproj=0|1] [armonproj=0|1]
//                   [duals=0|1] (ADMM dual on projection rows; default 1)
//                   [wdupin=W] (alias dupin=) [dchan=k0|k1|both] [dumbilic=E] [wgradtl=W] [wfrank=W] [fumbilic=E]
//                   [wkmax=W] [kmrmin=R] [kmkmax=K] [kmbeta=B] [wsmem=W] [smode=full|aniso|mean] [screep=C]
//                   [wlength=W] [wvol=W]   (aliases: wrest/lrest/…→wlength; qvol→wvol)
//                   [accel=anderson|chebyshev|anderson_chebyshev|none] [freshstop=0|1] [maxascent=K]
//                   [dump=K] [res=ring:tube] [perturb=P] [wcenter=W] [recenter] [bend=W] [damp=D] [memory=W]
//                   [qcwarn=Q] [noqc] [ascentrefresh] [ascenttol=T] [audit] [modes=K] [tau=T] [lmax=L]
//
// Each frame also prints the mean log ratio and anisotropy q of the live edge
// readings, elliptic and saddle edges apart, and the mean turn of their
// principal axes since the previous frame. `label` is printed only; `w` is
// the coupling weight.

namespace gaudi {

/// Standalone solver timing on the 48 x 24 torus with the x1.2 targets, for
/// each `analytic` / `prefactor` pair: mean per-phase seconds per iterate and
/// iterations to converge.
int principal_curvature_bench() {
  std::vector<vec3> x0;
  std::vector<std::vector<int>> faces;
  asawa::make_torus(x0, faces, 1.0, 0.33, 48, 24);
  std::vector<kusama::tri3> tris;
  for (const auto &f : faces)
    tris.push_back({f[0], f[1], f[2]});
  std::vector<vec2> kh(x0.size());
  for (size_t i = 0; i < x0.size(); ++i) {
    const real phi = 2.0 * M_PI * real(static_cast<int>(i) % 24) / 24.0;
    kh[i] = vec2(1.0 / 0.396, std::cos(phi) / (1.2 + 0.396 * std::cos(phi)));
  }
  for (const bool analytic : {false, true})
    for (const bool prefactor : {false, true}) {
      kusama::principal_curvature_solver s;
      s.analytic = analytic;
      s.prefactor = prefactor;
      s.reset(static_cast<int>(x0.size()), tris, x0);
      std::vector<vec3> x = x0;
      kusama::principal_curvature_timing sum;
      int its = 0, stalls = 0;
      const real e0 = s.energy(x, kh);
      real e = e0;
      for (; its < 400 && stalls < 4; ++its) {
        const kusama::principal_curvature_report rep = s.iterate(x, kh);
        sum.jacobian += s.last_timing.jacobian;
        sum.factor += s.last_timing.factor;
        sum.solve += s.last_timing.solve;
        sum.energy += s.last_timing.energy;
        sum.total += s.last_timing.total;
        if (!rep.accepted) {
          ++stalls;
          continue;
        }
        stalls = 0;
        e = rep.energy1;
        if (rep.energy0 - rep.energy1 <= 1e-12 * rep.energy0)
          break;
      }
      const double n = std::max(its, 1);
      std::cout << "analytic " << analytic << " prefactor " << prefactor
                << "  its " << its << "  energy " << e0 << " -> " << e
                << "  per-iterate ms: jacobian " << 1e3 * sum.jacobian / n
                << " factor " << 1e3 * sum.factor / n << " solve "
                << 1e3 * sum.solve / n << " energy " << 1e3 * sum.energy / n
                << " total " << 1e3 * sum.total / n << "  wall ms "
                << 1e3 * sum.total << "\n";
    }
  return 0;
}

int principal_curvature_probe_main(int argc, char **argv) {
  if (argc > 1 && std::string(argv[1]) == "bench")
    return principal_curvature_bench();
  const int frames = argc > 1 ? std::atoi(argv[1]) : 10;
  const std::string target = argc > 2 ? argv[2] : "delta";
  gaudi::duchamp::monge_fairing_demo_config cfg{};
  auto &eig = cfg.project.curvature;
  if (argc > 3)
    eig.w_coupling = std::atof(argv[3]);
  if (argc > 4)
    cfg.step.iterations = std::atoi(argv[4]);
  bool remesh = false;
  int dump_every = 0;
  for (int a = 5; a < argc; ++a) {
    const std::string flag = argv[a];
    if (flag == "remesh") {
      remesh = true;
    } else if (flag == "linmid") {
      // Old behaviour: split / collapse at the chord midpoint (A/B for the curved midpoint).
      cfg.curved_midpoints = false;
    } else if (flag == "nodrive") {
      cfg.quaternionic.w_loxodrome = 0;
      cfg.quaternionic.w_chiral = 0;
      cfg.quaternionic.w_writhe = 0;
      cfg.quaternionic.w_twist_bifurcation = 0;
      cfg.quaternionic.w_hopf = 0;
      cfg.quaternionic.w_willmore = 0;
      cfg.quaternionic.w_cmc = 0;
      cfg.quaternionic.w_dupin = 0;
      cfg.quaternionic.w_gradtl = 0;
      cfg.quaternionic.w_frank = 0;
      cfg.quaternionic.shape_sector.w = 0;
      cfg.quaternionic.w_kappa_max = 0;
      cfg.quaternionic.w_shape_memory = 0;
      cfg.position.w_flat_growth = 0;
      cfg.position.w_osculating_torus = 0;
      std::cout << "drives off\n";
    } else if (flag.rfind("gauge=", 0) == 0) {
      cfg.step.carry_gauge = std::atoi(flag.c_str() + 6) != 0;
    } else if (flag.rfind("duals=", 0) == 0) {
      cfg.step.projection_duals = std::atoi(flag.c_str() + 6) != 0;
    } else if (flag.rfind("refresh=", 0) == 0) {
      cfg.step.gn_refresh_every = std::atoi(flag.c_str() + 8);
    } else if (flag.rfind("areaband=", 0) == 0) {
      // lo:hi on the triangle area rows.
      const std::string v = flag.substr(9);
      const size_t c = v.find(':');
      auto &band = cfg.position.area.band;
      band.lo = std::atof(v.substr(0, c).c_str());
      band.hi = c == std::string::npos ? band.lo : std::atof(v.substr(c + 1).c_str());
    } else if (flag.rfind("warea=", 0) == 0) {
      cfg.position.w_area = std::atof(flag.c_str() + 6);
    } else if (flag == "areafree") {
      // The axis-ratio rows' area free, as before the band.
      for (auto &e : cfg.position.axis_ratio)
        e.area = hepworth::block::area_band::free();
    } else if (flag.rfind("wotorus=", 0) == 0) {
      cfg.position.w_osculating_torus = std::atof(flag.c_str() + 8);
    } else if (flag.rfind("wcenter=", 0) == 0) {
      cfg.position.w_center = std::atof(flag.c_str() + 8);
    } else if (flag == "recenter") {
      cfg.position.recenter = true;
    } else if (flag == "shearfree") {
      // The shear entries' ring-area band free (areafree frees the axis ratio's).
      for (auto &e : cfg.position.shear)
        e.area = hepworth::block::area_band::free();
    } else if (flag.rfind("solver=", 0) == 0) {
      const std::string v = flag.substr(7);
      using cs = gaudi::duchamp::curvature_solver;
      eig.kind = v == "off" ? cs::off : cs::contact_net;
    } else if (flag.rfind("accel=", 0) == 0) {
      const std::string a = flag.substr(6);
      using sa = gaudi::hepworth::block::step_accel;
      cfg.step.accel = a == "none"                 ? sa::none
                       : a == "chebyshev"          ? sa::chebyshev
                       : a == "anderson_chebyshev" ? sa::anderson_chebyshev
                                                   : sa::anderson;
    } else if (flag.rfind("nmass=", 0) == 0) {
      eig.contact_normal_mass = std::atof(flag.c_str() + 6);
    } else if (flag.rfind("cnetproj=", 0) == 0) {
      eig.rows = std::atoi(flag.c_str() + 9) != 0 ? gaudi::duchamp::contact_rows::projection
                                                  : gaudi::duchamp::contact_rows::gn;
    } else if (flag.rfind("wshear=", 0) == 0) {
      cfg.position.w_shear = std::atof(flag.c_str() + 7);
    } else if (flag.rfind("wshape=", 0) == 0) {
      cfg.quaternionic.shape_sector.w = std::atof(flag.c_str() + 7);
    } else if (flag.rfind("shorder=", 0) == 0) {
      cfg.quaternionic.shape_sector.order = std::atoi(flag.c_str() + 8);
    } else if (flag.rfind("wsector=", 0) == 0) {
      cfg.position.sector.w = std::atof(flag.c_str() + 8);
    } else if (flag.rfind("sorder=", 0) == 0) {
      cfg.position.sector.order = std::atoi(flag.c_str() + 7);
    } else if (flag.rfind("wmetric=", 0) == 0) {
      cfg.position.metric_ring.w = std::atof(flag.c_str() + 8);
    } else if (flag.rfind("mtan=", 0) == 0) {
      cfg.position.metric_ring.tangent = std::atof(flag.c_str() + 5);
    } else if (flag.rfind("mbit=", 0) == 0) {
      cfg.position.metric_ring.bitangent = std::atof(flag.c_str() + 5);
    } else if (flag.rfind("mskew=", 0) == 0) {
      cfg.position.metric_ring.skew = std::atof(flag.c_str() + 6);
    } else if (flag.rfind("mangle=", 0) == 0) {
      cfg.position.metric_ring.angle = std::atof(flag.c_str() + 7);
    } else if (flag.rfind("mwind=", 0) == 0) {
      auto &w = cfg.position.metric_ring.winding;
      const std::string v = flag.substr(6);
      const size_t a = v.find(':'), b = a == std::string::npos ? a : v.find(':', a + 1);
      w.ring = std::atoi(v.substr(0, a).c_str());
      w.tube = a == std::string::npos ? 0 : std::atoi(v.substr(a + 1, b - a - 1).c_str());
      if (b != std::string::npos)
        w.handedness = std::atoi(v.substr(b + 1).c_str());
    } else if (flag.rfind("mcreep=", 0) == 0) {
      cfg.position.metric_ring.creep = std::atof(flag.c_str() + 7);
    } else if (flag.rfind("mlag=", 0) == 0) {
      cfg.position.metric_ring.lag = std::atof(flag.c_str() + 5);
    } else if (flag.rfind("wcr=", 0) == 0) {
      cfg.position.w_cr = std::atof(flag.c_str() + 4);
    } else if (flag.rfind("crstretch=", 0) == 0) {
      cfg.position.cross_ratio.stretch = std::atof(flag.c_str() + 10);
    } else if (flag.rfind("crshear=", 0) == 0) {
      cfg.position.cross_ratio.shear = std::atof(flag.c_str() + 8);
    } else if (flag.rfind("crangle=", 0) == 0) {
      cfg.position.cross_ratio.angle = std::atof(flag.c_str() + 8);
    } else if (flag.rfind("crwind=", 0) == 0) {
      auto &w = cfg.position.cross_ratio.winding;
      const std::string v = flag.substr(7);
      const size_t a = v.find(':'), b = a == std::string::npos ? a : v.find(':', a + 1);
      w.ring = std::atoi(v.substr(0, a).c_str());
      w.tube = a == std::string::npos ? 0 : std::atoi(v.substr(a + 1, b - a - 1).c_str());
      if (b != std::string::npos)
        w.handedness = std::atoi(v.substr(b + 1).c_str());
    } else if (flag.rfind("wtshear=", 0) == 0) {
      cfg.position.w_triangle_shear = std::atof(flag.c_str() + 8);
    } else if (flag.rfind("cshear=", 0) == 0) {
      for (auto &e : cfg.position.triangle_shear)
        e.g = std::atof(flag.c_str() + 7);
    } else if (flag.rfind("wconf=", 0) == 0) {
      cfg.position.w_conformal = std::atof(flag.c_str() + 6);
    } else if (flag.rfind("samt=", 0) == 0) {
      for (auto &e : cfg.position.shear)
        e.shear = std::atof(flag.c_str() + 5);
    } else if (flag.rfind("swind=", 0) == 0) {
      // ring:tube[:handedness] on the first shear entry.
      auto &w = cfg.position.shear.at(0).winding;
      const std::string v = flag.substr(6);
      const size_t a = v.find(':'), b = a == std::string::npos ? a : v.find(':', a + 1);
      w.ring = std::atoi(v.substr(0, a).c_str());
      w.tube = a == std::string::npos ? 0 : std::atoi(v.substr(a + 1, b - a - 1).c_str());
      w.handedness = b == std::string::npos ? 1 : std::atoi(v.substr(b + 1).c_str());
    } else if (flag.rfind("wflat=", 0) == 0) {
      cfg.position.w_flat_growth = std::atof(flag.c_str() + 6);
    } else if (flag.rfind("fg=", 0) == 0) {
      cfg.position.flat_growth.g = std::atof(flag.c_str() + 3);
    } else if (flag.rfind("fmeasure=", 0) == 0) {
      const std::string v = flag.substr(9);
      using gm = hepworth::block::growth_measure;
      cfg.position.flat_growth.measure = v == "mean"    ? gm::mean_curvature
                                         : v == "aniso" ? gm::anisotropy
                                         : v == "klo"   ? gm::k_lo
                                         : v == "offumb" ? gm::off_umbilic
                                                        : gm::flatness;
    } else if (flag.rfind("fiso=", 0) == 0) {
      cfg.position.flat_growth.iso = std::atof(flag.c_str() + 5);
    } else if (flag.rfind("fpow=", 0) == 0) {
      cfg.position.flat_growth.power = std::atof(flag.c_str() + 5);
    } else if (flag.rfind("fangle=", 0) == 0) {
      cfg.position.flat_growth.angle = std::atof(flag.c_str() + 7) * real(M_PI) / real(180);
    } else if (flag.rfind("fwind=", 0) == 0) {
      // ring:tube[:handedness] for the flat growth's axis.
      auto &w = cfg.position.flat_growth.winding;
      const std::string v = flag.substr(6);
      const size_t a = v.find(':'), b = a == std::string::npos ? a : v.find(':', a + 1);
      w.ring = std::atoi(v.substr(0, a).c_str());
      w.tube = a == std::string::npos ? 0 : std::atoi(v.substr(a + 1, b - a - 1).c_str());
      w.handedness = b == std::string::npos ? 1 : std::atoi(v.substr(b + 1).c_str());
    } else if (flag.rfind("cwrest=", 0) == 0) {
      // Legacy spoke-chiral rest → position length hold.
      cfg.position.w_length = std::max(cfg.position.w_length, std::atof(flag.c_str() + 7));
    } else if (flag.rfind("freshstop=", 0) == 0) {
      cfg.step.gn_stop_on_fresh_ascent = std::atoi(flag.c_str() + 10) != 0;
    } else if (flag.rfind("maxascent=", 0) == 0) {
      cfg.step.gn_max_ascent_refreshes = std::atoi(flag.c_str() + 10);
    } else if (flag.rfind("dump=", 0) == 0) {
      dump_every = std::atoi(flag.c_str() + 5);
    } else if (flag.rfind("res=", 0) == 0) {
      // ring:tube vertex counts of the built torus.
      const std::string v = flag.substr(4);
      const size_t c = v.find(':');
      cfg.torus_ring = std::atoi(v.substr(0, c).c_str());
      if (c != std::string::npos)
        cfg.torus_tube = std::atoi(v.substr(c + 1).c_str());
    } else if (flag.rfind("perturb=", 0) == 0) {
      cfg.perturb = std::atof(flag.c_str() + 8);
    } else if (flag.rfind("aratio=", 0) == 0) {
      cfg.position.w_axis_ratio = std::atof(flag.c_str() + 7);
    } else if (flag.rfind("bend=", 0) == 0 || flag.rfind("wbend=", 0) == 0) {
      const size_t eq = flag.find('=');
      cfg.position.w_bend = std::atof(flag.c_str() + eq + 1);
    } else if (flag.rfind("damp=", 0) == 0) {
      cfg.step.damping = std::atof(flag.c_str() + 5);
    } else if (flag.rfind("memory=", 0) == 0) {
      // Shape-space / dirichlet memory removed; ignore.
      (void)flag;
    } else if (flag.rfind("backtracks=", 0) == 0) {
      cfg.step.gn_backtracks = std::atoi(flag.c_str() + 11);
    } else if (flag.rfind("qcwarn=", 0) == 0) {
      cfg.qc.q_warn = std::atof(flag.c_str() + 7);
    } else if (flag == "noqc") {
      cfg.qc.enabled = false;
    } else if (flag.rfind("ascenttol=", 0) == 0) {
      cfg.step.gn_ascent_tol = std::atof(flag.c_str() + 10);
    } else if (flag.rfind("wdupin=", 0) == 0) {
      cfg.quaternionic.w_dupin = std::atof(flag.c_str() + 7);
    } else if (flag.rfind("dupin=", 0) == 0) {
      // Alias → quaternionic Dupin energy (not shape-space frame_rows).
      cfg.quaternionic.w_dupin = std::atof(flag.c_str() + 6);
    } else if (flag.rfind("dchan=", 0) == 0) {
      // Characteristic channel: k0 | k1 | both.
      const std::string v = flag.substr(6);
      using C = gaudi::hepworth::block::characteristic_channel;
      cfg.quaternionic.dupin.channel = v == "k0" ? C::k0 : v == "k1" ? C::k1 : C::both;
    } else if (flag.rfind("dumbilic=", 0) == 0) {
      cfg.quaternionic.dupin.umbilic = std::atof(flag.c_str() + 9);
    } else if (flag.rfind("wfrank=", 0) == 0) {
      cfg.quaternionic.w_frank = std::atof(flag.c_str() + 7);
    } else if (flag.rfind("fumbilic=", 0) == 0) {
      cfg.quaternionic.frank.umbilic = std::atof(flag.c_str() + 9);
    } else if (flag.rfind("modes=", 0) == 0) {
      cfg.step.preconditioner = hepworth::block::step_preconditioner::modal;
      cfg.step.modal.modes = std::atoi(flag.c_str() + 6);
    } else if (flag.rfind("tau=", 0) == 0) {
      cfg.step.modal.tau = std::atof(flag.c_str() + 4);
    } else if (flag.rfind("lmax=", 0) == 0) {
      cfg.step.modal.lambda_max = std::atof(flag.c_str() + 5);
    } else if (flag == "audit") {
      cfg.step.audit_variational = true;
    } else if (flag == "ascentrefresh") {
      cfg.step.gn_refresh_on_ascent = true;
    } else if (flag.rfind("rel=", 0) == 0) {
      // Elastic targets: loxodrome absolute and Hopf read from frame-start (k, tau).
      const bool on = std::atoi(flag.c_str() + 4) != 0;
      cfg.quaternionic.loxodrome.relative = on;
      cfg.quaternionic.hopf.relative = on;
    } else if (flag.rfind("wlox=", 0) == 0) {
      cfg.quaternionic.w_loxodrome = std::atof(flag.c_str() + 5);
    } else if (flag.rfind("k0=", 0) == 0) {
      cfg.quaternionic.loxodrome.kappa0 = std::atof(flag.c_str() + 3);
    } else if (flag.rfind("psi=", 0) == 0) {
      cfg.quaternionic.loxodrome.psi = std::atof(flag.c_str() + 4);
    } else if (flag.rfind("lwind=", 0) == 0) {
      auto &w = cfg.quaternionic.loxodrome.winding;
      const std::string v = flag.substr(6);
      const size_t a = v.find(':'), b = a == std::string::npos ? a : v.find(':', a + 1);
      w.ring = std::atoi(v.substr(0, a).c_str());
      w.tube = a == std::string::npos ? 0 : std::atoi(v.substr(a + 1, b - a - 1).c_str());
      w.handedness = b == std::string::npos ? 1 : std::atoi(v.substr(b + 1).c_str());
    } else if (flag.rfind("qrho=", 0) == 0) {
      cfg.quaternionic.rho = std::atof(flag.c_str() + 5);
    } else if (flag.rfind("wlength=", 0) == 0 || flag.rfind("wrest=", 0) == 0 ||
               flag.rfind("lrest=", 0) == 0 || flag.rfind("crest=", 0) == 0 ||
               flag.rfind("brest=", 0) == 0 || flag.rfind("hrest=", 0) == 0 ||
               flag.rfind("wlrest=", 0) == 0 || flag.rfind("cmcrest=", 0) == 0) {
      const size_t eq = flag.find('=');
      cfg.position.w_length = std::atof(flag.c_str() + eq + 1);
    } else if (flag.rfind("wvol=", 0) == 0 || flag.rfind("qvol=", 0) == 0) {
      const size_t eq = flag.find('=');
      cfg.position.w_volume = std::atof(flag.c_str() + eq + 1);
    } else if (flag.rfind("loxo=", 0) == 0) {
      const std::string v = flag.substr(5);
      using R = gaudi::hepworth::block::loxodrome_residual;
      if (v == "absolute" || v == "B0" || v == "b0")
        cfg.quaternionic.loxodrome.residual = R::absolute;
      else if (v == "phase" || v == "N1" || v == "n1")
        cfg.quaternionic.loxodrome.residual = R::phase;
      else if (v == "hopf" || v == "N2" || v == "n2")
        cfg.quaternionic.loxodrome.residual = R::hopf;
      else if (v == "trace_free" || v == "N3" || v == "n3")
        cfg.quaternionic.loxodrome.residual = R::trace_free;
    } else if (flag.rfind("wbeta=", 0) == 0) {
      cfg.quaternionic.w_writhe = std::atof(flag.c_str() + 6);
    } else if (flag.rfind("beta=", 0) == 0) {
      cfg.quaternionic.writhe.beta = std::atof(flag.c_str() + 5);
    } else if (flag.rfind("warmon=", 0) == 0) {
      cfg.quaternionic.w_chiral = std::atof(flag.c_str() + 7);
    } else if (flag.rfind("ak0=", 0) == 0) {
      cfg.quaternionic.chiral.k0 = std::atof(flag.c_str() + 4);
    } else if (flag.rfind("aangle=", 0) == 0) {
      cfg.quaternionic.chiral.angle = std::atof(flag.c_str() + 7);
    } else if (flag.rfind("aopen=", 0) == 0) {
      cfg.quaternionic.chiral.opening = std::atof(flag.c_str() + 6);
    } else if (flag.rfind("teff=", 0) == 0) {
      cfg.quaternionic.chiral.t_eff = std::atof(flag.c_str() + 5);
    } else if (flag.rfind("awind=", 0) == 0) {
      auto &w = cfg.quaternionic.chiral.winding;
      const std::string v = flag.substr(6);
      const size_t a = v.find(':'), b = a == std::string::npos ? a : v.find(':', a + 1);
      w.ring = std::atoi(v.substr(0, a).c_str());
      w.tube = a == std::string::npos ? 0 : std::atoi(v.substr(a + 1, b - a - 1).c_str());
      w.handedness = b == std::string::npos ? 1 : std::atoi(v.substr(b + 1).c_str());
    } else if (flag.rfind("wbifur=", 0) == 0) {
      cfg.quaternionic.w_twist_bifurcation = std::atof(flag.c_str() + 7);
    } else if (flag.rfind("bifur=", 0) == 0) {
      const std::string v = flag.substr(6);
      using K = gaudi::hepworth::block::twist_bifurcation_kind;
      if (v == "michell" || v == "twist")
        cfg.quaternionic.twist_bifurcation.kind = K::michell;
      else if (v == "perversion")
        cfg.quaternionic.twist_bifurcation.kind = K::perversion;
      else if (v == "von_karman" || v == "vonkarman" || v == "karman")
        cfg.quaternionic.twist_bifurcation.kind = K::von_karman;
      else if (v == "pearling" || v == "pearl")
        cfg.quaternionic.twist_bifurcation.kind = K::pearling;
    } else if (flag.rfind("bdrive=", 0) == 0) {
      cfg.quaternionic.twist_bifurcation.drive = std::atof(flag.c_str() + 7);
    } else if (flag.rfind("mgamma=", 0) == 0) {
      cfg.quaternionic.twist_bifurcation.michell_gamma = std::atof(flag.c_str() + 7);
    } else if (flag.rfind("tau0=", 0) == 0) {
      // Legacy: drive = tau0 / tauc.
      cfg.quaternionic.twist_bifurcation.tau0 = std::atof(flag.c_str() + 5);
      const real tc = std::max(std::abs(cfg.quaternionic.twist_bifurcation.tau_c), 1e-12);
      cfg.quaternionic.twist_bifurcation.drive = cfg.quaternionic.twist_bifurcation.tau0 / tc;
    } else if (flag.rfind("tauc=", 0) == 0) {
      cfg.quaternionic.twist_bifurcation.tau_c = std::atof(flag.c_str() + 5);
      const real tc = std::max(std::abs(cfg.quaternionic.twist_bifurcation.tau_c), 1e-12);
      cfg.quaternionic.twist_bifurcation.drive = cfg.quaternionic.twist_bifurcation.tau0 / tc;
    } else if (flag.rfind("bmu=", 0) == 0) {
      cfg.quaternionic.twist_bifurcation.mu = std::atof(flag.c_str() + 4);
    } else if (flag.rfind("blam=", 0) == 0) {
      cfg.quaternionic.twist_bifurcation.lambda = std::atof(flag.c_str() + 5);
    } else if (flag.rfind("bH0=", 0) == 0) {
      cfg.quaternionic.twist_bifurcation.H0 = std::atof(flag.c_str() + 4);
    } else if (flag.rfind("bgamma=", 0) == 0) {
      cfg.quaternionic.twist_bifurcation.gamma = std::atof(flag.c_str() + 7);
    } else if (flag.rfind("whopf=", 0) == 0) {
      cfg.quaternionic.w_hopf = std::atof(flag.c_str() + 6);
    } else if (flag.rfind("H0=", 0) == 0) {
      cfg.quaternionic.hopf.H0 = std::atof(flag.c_str() + 3);
    } else if (flag.rfind("zabs=", 0) == 0) {
      cfg.quaternionic.hopf.zabs = std::atof(flag.c_str() + 5);
    } else if (flag.rfind("hpsi=", 0) == 0) {
      cfg.quaternionic.hopf.psi = std::atof(flag.c_str() + 5);
    } else if (flag.rfind("wwill=", 0) == 0) {
      cfg.quaternionic.w_willmore = std::atof(flag.c_str() + 6);
    } else if (flag.rfind("wpinch=", 0) == 0) {
      const std::string v = flag.substr(7);
      using P = gaudi::hepworth::block::willmore_pinch;
      if (v == "huber")
        cfg.quaternionic.willmore.pinch = P::huber;
      else if (v == "cross" || v == "lcr" || v == "cetm")
        cfg.quaternionic.willmore.pinch = P::cross;
    } else if (flag.rfind("rmin=", 0) == 0) {
      cfg.quaternionic.willmore.r_min = std::atof(flag.c_str() + 5);
    } else if (flag.rfind("kmax=", 0) == 0) {
      cfg.quaternionic.willmore.kappa_max = std::atof(flag.c_str() + 5);
    } else if (flag.rfind("wkmax=", 0) == 0) {
      cfg.quaternionic.w_kappa_max = std::atof(flag.c_str() + 6);
    } else if (flag.rfind("kmrmin=", 0) == 0) {
      cfg.quaternionic.kappa_max.r_min = std::atof(flag.c_str() + 7);
    } else if (flag.rfind("kmkmax=", 0) == 0) {
      cfg.quaternionic.kappa_max.kappa_max = std::atof(flag.c_str() + 7);
    } else if (flag.rfind("kmbeta=", 0) == 0) {
      cfg.quaternionic.kappa_max.beta = std::atof(flag.c_str() + 7);
    } else if (flag.rfind("wsmem=", 0) == 0) {
      cfg.quaternionic.w_shape_memory = std::atof(flag.c_str() + 6);
    } else if (flag.rfind("smode=", 0) == 0) {
      const std::string v = flag.substr(6);
      using M = gaudi::hepworth::block::shape_memory_mode;
      if (v == "full")
        cfg.quaternionic.shape_memory.mode = M::full;
      else if (v == "aniso" || v == "anisotropy")
        cfg.quaternionic.shape_memory.mode = M::anisotropy;
      else if (v == "mean" || v == "h")
        cfg.quaternionic.shape_memory.mode = M::mean;
    } else if (flag.rfind("screep=", 0) == 0) {
      cfg.quaternionic.shape_memory.creep = std::atof(flag.c_str() + 7);
    } else if (flag.rfind("wcmc=", 0) == 0) {
      cfg.quaternionic.w_cmc = std::atof(flag.c_str() + 5);
    } else if (flag.rfind("cmcmode=", 0) == 0) {
      const std::string v = flag.substr(8);
      using M = gaudi::hepworth::block::cmc_mode;
      if (v == "constant" || v == "const")
        cfg.quaternionic.cmc.mode = M::constant;
      else if (v == "mean")
        cfg.quaternionic.cmc.mode = M::mean;
    } else if (flag.rfind("cmch0=", 0) == 0) {
      cfg.quaternionic.cmc.H0 = std::atof(flag.c_str() + 6);
    } else if (flag.rfind("cmcb=", 0) == 0) {
      cfg.quaternionic.cmc.axis = gaudi::hepworth::block::cmc_axis::anisotropic;
      cfg.quaternionic.cmc.aniso.binormal = std::atof(flag.c_str() + 5);
    } else if (flag.rfind("cmcangle=", 0) == 0) {
      cfg.quaternionic.cmc.axis = gaudi::hepworth::block::cmc_axis::anisotropic;
      cfg.quaternionic.cmc.aniso.angle = std::atof(flag.c_str() + 9);
    } else if (flag.rfind("cmwind=", 0) == 0) {
      cfg.quaternionic.cmc.axis = gaudi::hepworth::block::cmc_axis::anisotropic;
      auto &w = cfg.quaternionic.cmc.aniso.winding;
      const std::string v = flag.substr(7);
      const size_t a = v.find(':'), b = a == std::string::npos ? a : v.find(':', a + 1);
      w.ring = std::atoi(v.substr(0, a).c_str());
      w.tube = a == std::string::npos ? 0 : std::atoi(v.substr(a + 1, b - a - 1).c_str());
      w.handedness = b == std::string::npos ? 1 : std::atoi(v.substr(b + 1).c_str());
    } else if (flag.rfind("cmcaxis=", 0) == 0) {
      const std::string v = flag.substr(8);
      using A = gaudi::hepworth::block::cmc_axis;
      auto &cmc = cfg.quaternionic.cmc;
      if (v == "k0") {
        cmc.axis = A::anisotropic;
        cmc.aniso.angle = 0;
        cmc.aniso.binormal = 0;
      } else if (v == "k1") {
        cmc.axis = A::anisotropic;
        cmc.aniso.angle = 0;
        cmc.aniso.binormal = 1;
      } else if (v == "aniso" || v == "anisotropic") {
        cmc.axis = A::anisotropic;
      } else {
        cmc.axis = A::isotropic;
      }
    } else if (flag.rfind("cmcproj=", 0) == 0) {
      cfg.quaternionic.cmc_projection = std::atoi(flag.c_str() + 8) != 0;
    } else if (flag.rfind("armonproj=", 0) == 0) {
      cfg.quaternionic.chiral_projection = std::atoi(flag.c_str() + 10) != 0;
    } else if (flag.rfind("wgradtl=", 0) == 0) {
      cfg.quaternionic.w_gradtl = std::atof(flag.c_str() + 8);
    }
  }
  std::cout << "target " << target << "  w_coupling " << eig.w_coupling << "  backtracks " << cfg.step.gn_backtracks << "  refresh "
            << cfg.step.gn_refresh_every << "  pd iterations "
            << cfg.step.iterations << "  remesh " << remesh << "\n";

  auto demo = gaudi::duchamp::monge_fairing_demo::create(cfg);
  std::vector<vec3> h_prev;
  std::vector<real> ring_k_prev;
  for (int f = 0; f < frames; ++f) {
    const std::vector<vec3> before =
        gaudi::asawa::const_get_vec_data(*demo->__M, 0);
    const auto t0 = std::chrono::steady_clock::now();
    demo->step(f, remesh);
    const double wall =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - t0)
            .count();
    const std::vector<vec3> &x = gaudi::asawa::const_get_vec_data(*demo->__M, 0);
    real dmax = 0, dmean = 0;
    if (before.size() == x.size()) {
      for (size_t i = 0; i < x.size(); ++i) {
        const real d = (x[i] - before[i]).norm();
        dmax = std::max(dmax, d);
        dmean += d;
      }
      dmean /= real(x.size());
    }
    // Spin: angular momentum of the vertex velocities about the centroid.
    const std::vector<vec3> &vel =
        gaudi::asawa::const_get_vec_data(*demo->__M, 1);
    vec3 cx = vec3::Zero();
    for (const vec3 &p : x)
      cx += p;
    cx /= real(x.size());
    vec3 Lmom = vec3::Zero();
    for (size_t i = 0; i < x.size() && i < vel.size(); ++i)
      Lmom += (x[i] - cx).cross(vel[i]);

    real rho_min = 1e30, rho_max = 0;
    for (const vec3 &p : x) {
      const real rho = std::hypot(p[0], p[1]);
      rho_min = std::min(rho_min, rho);
      rho_max = std::max(rho_max, rho);
    }
    const real Rc = 0.5 * (rho_min + rho_max);
    real tube = 0;
    for (const vec3 &p : x)
      tube += std::hypot(std::hypot(p[0], p[1]) - Rc, p[2]);
    tube /= real(x.size());
    // Total area, and the part on the inner (saddle) side of the ring.
    // Area-weighted centroid too (|center|: drift from the origin).
    real area = 0, area_in = 0;
    vec3 center = vec3::Zero();
    for (auto fi : demo->__M->get_face_range()) {
      const asawa::shell::FaceId fid = asawa::shell::face_id(fi);
      if (demo->__M->fsize(fid) != 3)
        continue;
      const real a = asawa::shell::face_area(*demo->__M, fid, x);
      area += a;
      const auto t = demo->__M->get_tri(fid);
      const vec3 c = (x[t[0]] + x[t[1]] + x[t[2]]) / real(3);
      center += a * c;
      if (std::hypot(c[0], c[1]) < Rc)
        area_in += a;
    }
    if (area > 0)
      center /= area;
    // Symmetry breaking: spread of the mean tube radius over 24 sectors
    // around the ring, relative to the mean (0 on an axisymmetric torus).
    real asym = 0;
    {
      std::array<real, 24> sum{}, cnt{};
      for (const vec3 &p : x) {
        const real phi = std::atan2(p[1], p[0]) + real(M_PI);
        const int b = std::min(23, static_cast<int>(phi / (2 * M_PI) * 24));
        sum[static_cast<size_t>(b)] += std::hypot(std::hypot(p[0], p[1]) - Rc, p[2]);
        cnt[static_cast<size_t>(b)] += 1;
      }
      real m = 0, m2 = 0;
      int nb = 0;
      for (int b = 0; b < 24; ++b)
        if (cnt[static_cast<size_t>(b)] > 0) {
          const real t = sum[static_cast<size_t>(b)] / cnt[static_cast<size_t>(b)];
          m += t;
          m2 += t * t;
          ++nb;
        }
      if (nb > 0) {
        m /= nb;
        asym = std::sqrt(std::max(m2 / nb - m * m, real(0))) / std::max(m, real(1e-12));
      }
    }
    // Writhe of the core: rms height of the 24 sectors' mean z (0 while the
    // ring stays planar; Michell's figure-eight lifts it).
    real corez = 0;
    {
      std::array<real, 24> sz{}, cnt{};
      for (const vec3 &p : x) {
        const real phi = std::atan2(p[1], p[0]) + real(M_PI);
        const int b = std::min(23, static_cast<int>(phi / (2 * M_PI) * 24));
        sz[static_cast<size_t>(b)] += p[2];
        cnt[static_cast<size_t>(b)] += 1;
      }
      int nb = 0;
      for (int b = 0; b < 24; ++b)
        if (cnt[static_cast<size_t>(b)] > 0) {
          const real z = sz[static_cast<size_t>(b)] / cnt[static_cast<size_t>(b)];
          corez += z * z;
          ++nb;
        }
      corez = nb > 0 ? std::sqrt(corez / nb) : real(0);
    }

    std::vector<kusama::tri3> tris;
    for (auto fi : demo->__M->get_face_range()) {
      const asawa::shell::FaceId fid = asawa::shell::face_id(fi);
      if (demo->__M->fsize(fid) != 3)
        continue;
      const auto t = demo->__M->get_tri(fid);
      tris.push_back({static_cast<int>(t[0]), static_cast<int>(t[1]), static_cast<int>(t[2])});
    }
    // Mode spectrum of the normal offset from the fitted torus: per vertex
    // `d = |p - ring point| - tube` at ring angle `phi` and tube angle
    // `theta`, area-weighted Fourier amplitudes `2 |A(m, n)|` for m (ring)
    // 0..12 and n (tube) -6..6, relative to the tube radius. A buckle is a few
    // low modes that grow; noise is a flat spread at high m and n.
    struct mode_amp {
      int m = 0, n = 0;
      real a = 0;
    };
    std::vector<mode_amp> modes;
    real na_rms = 0, axi_best = 0;
    int axi_n = 0;
    if (tube > real(0) && Rc > tube) {
      std::vector<real> va(x.size(), real(0));
      for (const auto &t : tris) {
        const real a = real(0.5) * (x[static_cast<size_t>(t[1])] - x[static_cast<size_t>(t[0])])
                                       .cross(x[static_cast<size_t>(t[2])] - x[static_cast<size_t>(t[0])])
                                       .norm();
        for (int k = 0; k < 3; ++k)
          va[static_cast<size_t>(t[k])] += a / real(3);
      }
      std::vector<real> ph(x.size()), th(x.size()), d(x.size());
      real wsum = 0;
      for (size_t i = 0; i < x.size(); ++i) {
        const vec3 &p = x[i];
        const real rho = std::hypot(p[0], p[1]);
        ph[i] = std::atan2(p[1], p[0]);
        th[i] = std::atan2(p[2], rho - Rc);
        d[i] = std::hypot(rho - Rc, p[2]) - tube;
        wsum += va[i];
      }
      for (int m = 0; m <= 12; ++m)
        for (int n = -6; n <= 6; ++n) {
          if (m == 0 && n <= 0)
            continue;
          real re = 0, im = 0;
          for (size_t i = 0; i < x.size(); ++i) {
            const real arg = m * ph[i] + n * th[i];
            re += va[i] * d[i] * std::cos(arg);
            im -= va[i] * d[i] * std::sin(arg);
          }
          const real amp = real(2) * std::hypot(re, im) / std::max(wsum, real(1e-30)) / tube;
          if (m == 0) {
            if (n >= 2 && amp > axi_best) {
              axi_best = amp;
              axi_n = n;
            }
            continue;
          }
          na_rms += real(0.5) * amp * amp;
          modes.push_back({m, n, amp});
        }
      na_rms = std::sqrt(na_rms);
      std::sort(modes.begin(), modes.end(),
                [](const mode_amp &a, const mode_amp &b) { return a.a > b.a; });
      if (modes.size() > 3)
        modes.resize(3);
    }
    if (dump_every > 0 && ((f + 1) % dump_every == 0 || f + 1 == frames)) {
      char path[64];
      std::snprintf(path, sizeof(path), "/tmp/probe_f%02d.obj", f);
      if (FILE *o = std::fopen(path, "w")) {
        for (const vec3 &p : x)
          std::fprintf(o, "v %.9g %.9g %.9g\n", p[0], p[1], p[2]);
        for (const auto &t : tris)
          std::fprintf(o, "f %d %d %d\n", t[0] + 1, t[1] + 1, t[2] + 1);
        std::fclose(o);
      }
    }

    real rough = 0;
    int ne = 0;
    {
      gaudi::kusama::principal_curvature_solver s;
      s.reset(static_cast<int>(x.size()), tris, x);
      const std::vector<vec2> k = s.principal(x);
      for (const auto &t : tris)
        for (int a = 0; a < 3; ++a) {
          const int i = t[a], j = t[(a + 1) % 3];
          if (i < j && k[i].allFinite() && k[j].allFinite()) {
            rough += std::abs((k[i][0] + k[i][1]) - (k[j][0] + k[j][1]));
            ++ne;
          }
        }
      rough /= std::max(ne, 1);
    }
    // Live edge readings on the solved shape: mean log ratio log(|k_hi| /
    // |k_lo|) (capped at log 1000) and anisotropy q in [0, 1] on elliptic
    // (k0 k1 > 0) and saddle edges, and the mean turn of the principal axes
    // since the previous frame.
    real rho_ell = 0, rho_sad = 0, an_ell = 0, an_sad = 0, turn = 0, turn2 = 0, skew = 0;
    real kdrift = std::numeric_limits<real>::quiet_NaN();
    int n_ell = 0, n_sad = 0, nt = 0;
    const auto &tb = demo->e3()->table;
    if (tb.n_verts == static_cast<int>(x.size())) {
      const std::vector<vec3> h = kusama::weingarten::edge_readings(tb, x);
      {
        // RMS of the per-face, per-axis curvature gradients along their own
        // lines (the Dupin rows' residual on the live read-out).
        std::vector<vec3> hm(h.size(), vec3::Ones()), hz(h.size(), vec3::Zero());
        std::vector<vec3> hh = h;
        auto blk = hepworth::vec3_block::create(hm, hh, hz, hz);
        auto row = hepworth::block::edge_shape_fair::create(
            &tb, x, hepworth::block::edge_fair_rows::dupin, real(1),
            std::vector<hepworth::sim_block::ptr>{blk}, hepworth::block::goal_zero(), real(1), &h);
        index_t id0 = 0;
        std::vector<trip> trips;
        row->fill_A(id0, trips);
        vecX qh;
        blk->map_to_x(qh);
        vecX r = vecX::Zero(id0);
        for (const trip &t : trips)
          r[t.row()] += t.value() * qh[t.col()];
        skew = id0 > 0 ? r.norm() / std::sqrt(real(id0)) : real(0);
      }
      {
        // Each ring's sum K dA on the live read-out, against the last frame's.
        const std::vector<real> c = kusama::weingarten::coupling_factor(tb, x);
        const auto rings = hepworth::block::vertex_edge_rings(tb);
        std::vector<real> ring_k(rings.size(), real(0));
        for (size_t v = 0; v < rings.size(); ++v)
          for (const index_t e : rings[v])
            ring_k[v] += c[static_cast<size_t>(e)] *
                         (h[static_cast<size_t>(e)][0] * h[static_cast<size_t>(e)][2] -
                          h[static_cast<size_t>(e)][1] * h[static_cast<size_t>(e)][1]);
        if (ring_k_prev.size() == ring_k.size()) {
          real num = 0, den = 0;
          for (size_t v = 0; v < ring_k.size(); ++v) {
            num += std::abs(ring_k[v] - ring_k_prev[v]);
            den += std::abs(ring_k_prev[v]);
          }
          kdrift = den > real(0) ? num / den : real(0);
        }
        ring_k_prev = ring_k;
      }
      for (size_t e = 0; e < h.size(); ++e) {
        const auto p = hepworth::block::principals_of(h[e]);
        real k0, k1;
        hepworth::block::signed_principals(h[e], k0, k1);
        const real rho = hepworth::block::curvature_measure(
            hepworth::block::curvature_metric::log_ratio, k0, k1);
        const real an = hepworth::block::curvature_measure(
            hepworth::block::curvature_metric::aniso, k0, k1);
        if (k0 * k1 > 0) {
          rho_ell += rho;
          an_ell += an;
          ++n_ell;
        } else {
          rho_sad += rho;
          an_sad += an;
          ++n_sad;
        }
        if (h_prev.size() == h.size()) {
          const auto q = hepworth::block::principals_of(h_prev[e]);
          if (p.ok && q.ok && std::abs(q.k_hi) > real(1.2) * std::abs(q.k_lo)) {
            const real t = std::remainder(std::atan2(p.hy, p.hx) - std::atan2(q.hy, q.hx), real(M_PI));
            turn += t;
            turn2 += t * t;
            ++nt;
          }
        }
      }
      h_prev = h;
    }
    std::cout << "frame " << f << "  |dx| mean " << dmean << " max " << dmax
              << "  R " << Rc << " tube " << tube << "  area " << area << " (inner " << area_in
              << ")  |center| " << center.norm() << "  rough " << rough
              << "  log r ell " << rho_ell / std::max(n_ell, 1) << " sad "
              << rho_sad / std::max(n_sad, 1) << "  aniso ell " << an_ell / std::max(n_ell, 1)
              << " sad " << an_sad / std::max(n_sad, 1) << " (" << n_ell << "/" << n_sad << ")"
              << "  skew " << skew << "  kdrift " << kdrift << "  turn " << turn / std::max(nt, 1) << " sd "
              << std::sqrt(std::max(turn2 / std::max(nt, 1) -
                                        std::pow(turn / std::max(nt, 1), 2),
                                    real(0)))
              << "  asym " << asym << "  corez " << corez
              << "  |L| " << Lmom.norm() << "  verts " << x.size()
              << "  wall " << wall << " s"
              << "  solve its " << demo->last_solve().its << " E " << demo->last_solve().E_first
              << " -> " << demo->last_solve().E_last << " |dq| " << demo->last_solve().dq_last
              << "  lambda_min " << demo->last_solve().lambda_min << " neg "
              << demo->last_solve().modal_negative << " accepted "
              << demo->last_solve().modal_accepted << "/" << demo->last_solve().modal_tried
              << "  refactors " << demo->last_solve().refreshes << "  accel " << demo->last_solve().accel_taken
              << "/" << demo->last_solve().accel_tried << "\n";
    std::cout << "  modes: non-axisymmetric rms " << na_rms << "  top";
    for (const mode_amp &md : modes)
      std::cout << " (" << md.m << "," << md.n << ") " << md.a;
    std::cout << "  axisymmetric n=" << axi_n << " " << axi_best << "\n";
    if (remesh && cfg.qc.enabled) {
      const asawa::shell::qc_report &qc = demo->__surf->last_qc();
      std::cout << "  qc after flip f " << qc.flip.faces << " v " << qc.flip.val_lo << "/"
                << qc.flip.val_hi << "  fixed c/f/d/t " << qc.collapsed << "/" << qc.flipped << "/"
                << qc.dissolved << "/" << qc.retriangulated << "  left f " << qc.final.faces
                << " hard " << qc.final.hard << " v " << qc.final.val_lo << "/" << qc.final.val_hi
                << " worst " << qc.final.worst_q << "\n";
    }
  }
  return 0;
}

} // namespace gaudi

int main(int argc, char **argv) {
  return gaudi::principal_curvature_probe_main(argc, argv);
}
