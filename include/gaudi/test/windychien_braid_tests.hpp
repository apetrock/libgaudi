#ifndef GAUDI_TEST_WINDYCHIEN_BRAID_TESTS_HPP
#define GAUDI_TEST_WINDYCHIEN_BRAID_TESTS_HPP

#include "gaudi/duchamp/braid_planar_demo.hpp"
#include "gaudi/duchamp/braid_planar_rod.hpp"
#include "gaudi/duchamp/braid_sphere_rod.hpp"
#include "gaudi/duchamp/braid_wrap_tween.hpp"
#include "gaudi/test/test.hpp"
#include "gaudi/windychien/braid.hpp"
#include "gaudi/windychien/catalog.hpp"
#include "gaudi/windychien/knot_config.hpp"
#include "gaudi/windychien/layout.hpp"
#include "gaudi/windychien/planar_rod.hpp"
#include "gaudi/windychien/wrap.hpp"

#include <cmath>
#include <vector>

namespace gaudi {
namespace test {

GAUDI_TEST(windychien_catalog_loads_full_table) {
  const auto cat = windychien::load_braid_catalog();
  GAUDI_EXPECT(cat.size() >= 2977);
  const windychien::braid b = windychien::find_braid(cat, "3_1");
  GAUDI_EXPECT(b.strands == 2);
  GAUDI_EXPECT(b.word.size() == 3);
  GAUDI_EXPECT(std::abs(b.word[0]) == 1 && std::abs(b.word[1]) == 1 &&
               std::abs(b.word[2]) == 1);

  const windychien::braid t = windychien::find_braid(cat, "T8_7");
  GAUDI_EXPECT(t.strands == 7);
  GAUDI_EXPECT(t.word.size() == 48);
}

GAUDI_TEST(windychien_rejects_bad_generator) {
  windychien::braid b;
  b.name = "bad";
  b.strands = 2;
  b.word = {2};
  bool threw = false;
  try {
    windychien::validate_braid(b);
  } catch (const std::exception &) {
    threw = true;
  }
  GAUDI_EXPECT(threw);
}

GAUDI_TEST(duchamp_braid_planar_crossing_mids_separated) {
  // Coplanar columns + ±eps beads; beads share XY with opposite z.
  for (const char *name : {"3_1", "4_1", "T8_7", "12_477"}) {
    const windychien::braid b = windychien::load_braid(name);
    duchamp::braid_planar_params p;
    p.center = false;
    p.close = false;
    p.eps_z = 0.05;
    p.dx = 1.0;
    p.dy = 1.0;
    const asawa::rod::rod::ptr R = duchamp::braid_to_planar_rod(b, p);
    GAUDI_EXPECT(R != nullptr);

    const int L = static_cast<int>(b.word.size());
    GAUDI_EXPECT(static_cast<int>(R->x().size()) ==
                 b.strands * (L + 1) + 2 * L);

    // Pair opposite beads at the same XY midpoint.
    int pairs = 0;
    std::vector<char> used(R->x().size(), 0);
    for (size_t i = 0; i < R->x().size(); ++i) {
      if (used[i] || std::abs(std::abs(R->x()[i][2]) - p.eps_z) > 1e-12) {
        continue;
      }
      for (size_t j = i + 1; j < R->x().size(); ++j) {
        if (used[j] || std::abs(std::abs(R->x()[j][2]) - p.eps_z) > 1e-12) {
          continue;
        }
        const vec3 &a = R->x()[i];
        const vec3 &bpt = R->x()[j];
        if (std::hypot(a[0] - bpt[0], a[1] - bpt[1]) > 1e-9) {
          continue;
        }
        GAUDI_EXPECT(a[2] * bpt[2] < 0.0);
        used[i] = used[j] = 1;
        ++pairs;
        break;
      }
    }
    GAUDI_EXPECT(pairs == L);
  }
}

GAUDI_TEST(duchamp_braid_planar_rod_3_1_open) {
  const windychien::braid b = windychien::load_braid("3_1");
  duchamp::braid_planar_params p;
  p.center = false;
  p.close = false;
  p.eps_z = 0.05;
  const asawa::rod::rod::ptr R = duchamp::braid_to_planar_rod(b, p);
  GAUDI_EXPECT(R != nullptr);

  const int L = static_cast<int>(b.word.size());
  GAUDI_EXPECT(static_cast<int>(R->x().size()) == b.strands * (L + 1) + 2 * L);

  int open_starts = 0;
  for (size_t i = 0; i < R->corner_count(); ++i) {
    if (R->prev(asawa::rod::corner_id(static_cast<int>(i))) < 0) {
      ++open_starts;
    }
  }
  GAUDI_EXPECT(open_starts == b.strands);
}

GAUDI_TEST(duchamp_braid_planar_rod_3_1_closed) {
  const windychien::braid b = windychien::load_braid("3_1");
  duchamp::braid_planar_params p;
  p.close = true;
  p.center = false;
  const asawa::rod::rod::ptr R = duchamp::braid_to_planar_rod(b, p);
  GAUDI_EXPECT(R != nullptr);

  const int L = static_cast<int>(b.word.size());
  GAUDI_EXPECT(static_cast<int>(R->x().size()) == b.strands * L + 2 * L);

  int open_ends = 0;
  for (size_t i = 0; i < R->corner_count(); ++i) {
    const auto ci = asawa::rod::corner_id(static_cast<int>(i));
    if (R->prev(ci) < 0 || R->next(ci) < 0) {
      ++open_ends;
    }
  }
  GAUDI_EXPECT(open_ends == 0);
  // Closure of (σ1 σ2)^3 is one knot component (3-cycle braid perm).
  GAUDI_EXPECT(windychien::planar_detail::collect_strand_paths(*R, true).size() == 1);
}

GAUDI_TEST(duchamp_braid_planar_rod_T8_7_closed_one_component) {
  const windychien::braid b = windychien::load_braid("T8_7");
  duchamp::braid_planar_params p;
  p.close = true;
  p.center = false;
  const asawa::rod::rod::ptr R = duchamp::braid_to_planar_rod(b, p);
  GAUDI_EXPECT(R != nullptr);
  int open_ends = 0;
  for (size_t i = 0; i < R->corner_count(); ++i) {
    const auto ci = asawa::rod::corner_id(static_cast<int>(i));
    if (R->prev(ci) < 0 || R->next(ci) < 0) {
      ++open_ends;
    }
  }
  GAUDI_EXPECT(open_ends == 0);
  // T(8,7) = closure of (σ1…σ6)^8; gcd(8,7)=1 → single knot.
  GAUDI_EXPECT(windychien::planar_detail::collect_strand_paths(*R, true).size() == 1);
}

GAUDI_TEST(duchamp_braid_closed_wrap_bead_on_seam) {
  // Wrap crossing beads must sit at x = (L - 1/2)*dx, not mid-chart.
  const windychien::braid b = windychien::load_braid("3_1");
  duchamp::braid_planar_params p;
  p.close = true;
  p.center = false;
  p.dx = 1.0;
  p.dy = 1.0;
  p.eps_z = 0.05;
  const asawa::rod::rod::ptr R = duchamp::braid_to_planar_rod(b, p);
  const int L = static_cast<int>(b.word.size());
  const real seam_x = p.dx * (real(L) - 0.5);
  int seam_beads = 0;
  for (const vec3 &q : R->x()) {
    if (std::abs(std::abs(q[2]) - p.eps_z) > 1e-12) {
      continue;
    }
    if (std::abs(q[0] - seam_x) < 1e-12) {
      ++seam_beads;
    }
  }
  GAUDI_EXPECT(seam_beads == 2); // over + under on the wrap generator
}

GAUDI_TEST(duchamp_braid_planar_slide_crosses_several_rows) {
  windychien::braid b;
  b.name = "slide";
  b.strands = 4;
  b.word = {1, 2, 3};
  b.layer_counts = {3};
  duchamp::braid_planar_params p;
  p.center = false;
  p.close = false;
  p.dx = 1.0;
  p.dy = 1.0;
  p.eps_z = 0.05;
  const asawa::rod::rod::ptr R = duchamp::braid_to_planar_rod(b, p);
  GAUDI_EXPECT(static_cast<int>(R->x().size()) == 4 * 2 + 2 * 3);

  int over = 0;
  real y_prev = -1.0;
  for (const vec3 &q : R->x()) {
    if (std::abs(q[2] - p.eps_z) > 1e-12) {
      continue;
    }
    GAUDI_EXPECT(q[1] > y_prev);
    y_prev = q[1];
    ++over;
  }
  GAUDI_EXPECT(over == 3);
  GAUDI_EXPECT(y_prev > 2.0);

  // One weave in the middle of the upward pass: the middle crossing is under.
  b.word = {1, -2, 3};
  const asawa::rod::rod::ptr woven = duchamp::braid_to_planar_rod(b, p);
  GAUDI_EXPECT(static_cast<int>(woven->x().size()) == 4 * 2 + 2 * 3);
  int woven_over = 0;
  int woven_under = 0;
  for (const vec3 &q : woven->x()) {
    if (std::abs(std::abs(q[2]) - p.eps_z) > 1e-12) {
      continue;
    }
    if (q[2] > 0.0) {
      ++woven_over;
    } else {
      ++woven_under;
    }
  }
  GAUDI_EXPECT(woven_over == 3);
  GAUDI_EXPECT(woven_under == 3);
}

GAUDI_TEST(duchamp_braid_sphere_rod_3_1) {
  const windychien::braid b = windychien::load_braid("3_1");
  duchamp::braid_sphere_params sp;
  sp.radius = 1.0;
  sp.n_lat = 32;
  const asawa::rod::rod::ptr R = duchamp::braid_to_sphere_rod(b, {}, sp);
  GAUDI_EXPECT(R != nullptr);
  // Closed + chart-subdivided: denser than the raw crossing skeleton.
  GAUDI_EXPECT(static_cast<int>(R->x().size()) >= b.strands * sp.n_lat / 2);

  int open_ends = 0;
  real r_min = 1e9;
  real r_max = -1e9;
  for (size_t i = 0; i < R->corner_count(); ++i) {
    const auto ci = asawa::rod::corner_id(static_cast<int>(i));
    if (R->prev(ci) < 0 || R->next(ci) < 0) {
      ++open_ends;
    }
    const real rn = R->x()[i].norm();
    r_min = std::min(r_min, rn);
    r_max = std::max(r_max, rn);
  }
  GAUDI_EXPECT(open_ends == 0);
  // Chart-subdivide then project: samples stay near r = R + gain·z.
  GAUDI_EXPECT(std::isfinite(r_min) && std::isfinite(r_max));
  GAUDI_EXPECT(r_min > 0.9);
  GAUDI_EXPECT(r_max < 1.1);
}

GAUDI_TEST(windychien_make_knot_weave_or_catalog) {
  const windychien::braid weave =
      windychien::make_knot({.name = "plain_weave", .strands = 4, .frames = 3});
  const windychien::braid plain = windychien::make_plain_weave(4, 3);
  GAUDI_EXPECT(weave.strands == plain.strands);
  GAUDI_EXPECT(weave.word == plain.word);
  GAUDI_EXPECT(weave.layer_counts == plain.layer_counts);

  const windychien::braid alias =
      windychien::make_knot({.name = "plane_weave", .strands = 4, .frames = 3});
  GAUDI_EXPECT(alias.word == plain.word);

  const windychien::braid cat = windychien::make_knot({.name = "3_1"});
  const windychien::braid loaded = windychien::load_braid("3_1");
  GAUDI_EXPECT(cat.strands == loaded.strands);
  GAUDI_EXPECT(cat.word == loaded.word);

  const windychien::braid kt = windychien::make_knot({.name = "K11n42"});
  GAUDI_EXPECT(kt.strands == 4);
  GAUDI_EXPECT(kt.word.size() == 13u);
  const windychien::braid conway = windychien::load_braid("K11n34");
  GAUDI_EXPECT(conway.strands == 4);
  GAUDI_EXPECT(conway.word.size() == 11u);

  // spherogram braid of the Knot Atlas DT code, not a Stoimenov serial index.
  const windychien::braid k11a17 = windychien::load_braid("K11a17");
  GAUDI_EXPECT(k11a17.strands == 6);
  GAUDI_EXPECT(windychien::braid_component_count(k11a17) == 1);

  const windychien::braid rnd =
      windychien::make_knot({.name = "random", .strands = 8, .frames = 24, .seed = 3});
  const windychien::braid again = windychien::make_random_braid(8, 24, 3);
  GAUDI_EXPECT(rnd.word == again.word);
  GAUDI_EXPECT(rnd.strands == 8);
  // 8 strands need an odd crossing count for one component, so 24 becomes 25.
  GAUDI_EXPECT(rnd.word.size() == 25u);
  GAUDI_EXPECT(!rnd.layer_counts.empty());
  int layer_sum = 0;
  int mid_spans = 0;
  std::vector<char> span_seen(8, 0);
  for (int c : rnd.layer_counts) {
    GAUDI_EXPECT(c >= 1 && c <= 7);
    span_seen[static_cast<size_t>(c)] = 1;
    layer_sum += c;
    if (c >= 2 && c <= 6) {
      ++mid_spans;
    }
  }
  int distinct = 0;
  for (char s : span_seen) {
    if (s) {
      ++distinct;
    }
  }
  GAUDI_EXPECT(layer_sum == static_cast<int>(rnd.word.size()));
  GAUDI_EXPECT(distinct >= 3);
  GAUDI_EXPECT(mid_spans >= 1);
  GAUDI_EXPECT(windychien::braid_component_count(rnd) == 1);
  std::vector<char> used(7, 0);
  for (int g : rnd.word) {
    const int i = std::abs(g);
    GAUDI_EXPECT(i >= 1 && i <= 7);
    used[static_cast<size_t>(i - 1)] = 1;
  }
  for (char u : used) {
    GAUDI_EXPECT(u == 1);
  }
  const windychien::braid other = windychien::make_random_braid(8, 24, 4);
  GAUDI_EXPECT(other.word != rnd.word);

  int off = 0;
  for (int c : rnd.layer_counts) {
    if (c >= 2) {
      bool pos = false;
      bool neg = false;
      for (int k = 0; k < c; ++k) {
        if (rnd.word[static_cast<size_t>(off + k)] > 0) {
          pos = true;
        } else {
          neg = true;
        }
      }
      GAUDI_EXPECT(pos && neg);
    }
    std::vector<int> inv(static_cast<size_t>(c));
    for (int k = 0; k < c; ++k) {
      inv[static_cast<size_t>(k)] =
          -rnd.word[static_cast<size_t>(off + c - 1 - k)];
    }
    int off2 = 0;
    for (int c2 : rnd.layer_counts) {
      if (c2 == c && off2 != off) {
        bool same = true;
        for (int k = 0; k < c; ++k) {
          if (rnd.word[static_cast<size_t>(off2 + k)] != inv[static_cast<size_t>(k)]) {
            same = false;
            break;
          }
        }
        GAUDI_EXPECT(!same);
      }
      off2 += c2;
    }
    off += c;
  }
}

GAUDI_TEST(duchamp_braid_sphere_rod_T8_7) {
  const asawa::rod::rod::ptr R = duchamp::load_braid_sphere_rod("T8_7");
  GAUDI_EXPECT(R != nullptr);
  GAUDI_EXPECT(R->x().size() > 7 * 48);

  int open_ends = 0;
  for (size_t i = 0; i < R->corner_count(); ++i) {
    const auto ci = asawa::rod::corner_id(static_cast<int>(i));
    if (R->prev(ci) < 0 || R->next(ci) < 0) {
      ++open_ends;
    }
  }
  GAUDI_EXPECT(open_ends == 0);
}

GAUDI_TEST(windychien_torus_rational_pretzel_and_alexander) {
  // 1. Torus generator: T(3, 8) matches catalog T8_3
  const windychien::braid t38 = windychien::make_torus_braid(3, 8);
  const windychien::braid cat_t83 = windychien::load_braid("T8_3");
  GAUDI_EXPECT(t38.strands == 3);
  GAUDI_EXPECT(t38.word.size() == 16u);
  GAUDI_EXPECT(windychien::braid_component_count(t38) == 1);
  GAUDI_EXPECT(windychien::braid_equivalent_invariants(t38, cat_t83));
  GAUDI_EXPECT(windychien::make_knot({.name = "T(3,8)"}).word == t38.word);
  GAUDI_EXPECT(windychien::make_knot({.name = "torus", .strands = 3, .frames = 8})
                   .word == t38.word);
  // T(4, 6) has gcd(4, 6) == 2 components
  GAUDI_EXPECT(windychien::braid_component_count(windychien::make_torus_braid(4, 6)) == 2);

  // 2. Rational 2-bridge knots M/N match Rolfsen Alexander polynomials
  const auto expect_same_knot = [](const windychien::braid &gen,
                                   const std::string &cat_name) {
    GAUDI_EXPECT(windychien::braid_component_count(gen) == 1);
    const windychien::braid cat = windychien::load_braid(cat_name);
    GAUDI_EXPECT(windychien::braid_equivalent_invariants(gen, cat));
  };
  expect_same_knot(windychien::make_rational_braid(3, 2), "3_1");
  expect_same_knot(windychien::make_rational_braid(5, 2), "4_1");
  expect_same_knot(windychien::make_rational_braid(7, 2), "5_2");
  expect_same_knot(windychien::make_rational_braid(9, 2), "6_1");
  expect_same_knot(windychien::make_rational_braid(11, 4), "6_2");
  expect_same_knot(windychien::make_rational_braid(17, 2), "10_1");
  GAUDI_EXPECT(windychien::make_knot({.name = "17/2"}).word ==
               windychien::make_rational_braid(17, 2).word);
  GAUDI_EXPECT(
      windychien::make_knot({.name = "rational", .strands = 9, .frames = 2})
          .word == windychien::make_rational_braid(9, 2).word);

  // 3. Pretzel knots match catalog entries
  expect_same_knot(windychien::make_pretzel_braid(3, -3, 2), "8_20");
  expect_same_knot(windychien::make_pretzel_braid(-2, 3, 5), "10_124");
  GAUDI_EXPECT(windychien::make_knot({.name = "P(3,-3,2)"}).word ==
               windychien::make_pretzel_braid(3, -3, 2).word);
  const windychien::braid p357 = windychien::make_pretzel_braid(3, 5, 7);
  GAUDI_EXPECT(windychien::braid_component_count(p357) == 1);
  GAUDI_EXPECT(windychien::braid_determinant(p357) == 71);
  // Multi-component pretzel link P(4,-6,8) -> 3 linked components
  const windychien::braid p468 = windychien::make_knot("P(4,-6,8)");
  GAUDI_EXPECT(windychien::braid_component_count(p468) == 3);
  GAUDI_EXPECT(
      windychien::make_knot({.name = "pretzel", .twists = {4, -6, 8}}).word ==
      p468.word);
  GAUDI_EXPECT(
      windychien::make_knot({.name = "pretzel", .twists = {4, -6, 7}})
          .word == windychien::make_pretzel_braid(4, -6, 7).word);
  GAUDI_EXPECT(
      windychien::make_knot({.name = "torus", .strands = 3, .frames = 8, .sign = -1})
          .word == windychien::make_torus_braid(3, 8, -1).word);
  GAUDI_EXPECT(
      windychien::make_knot({.name = "braid", .strands = 3, .word = {-1, 2, -1, 2}})
          .word == (std::vector<int>{-1, 2, -1, 2}));

  // Unified string parser forms
  GAUDI_EXPECT(windychien::make_knot("W(4,3)").word ==
               windychien::make_plain_weave(4, 3).word);
  GAUDI_EXPECT(windychien::make_knot("R(8,24,3)").word ==
               windychien::make_random_braid(8, 24, 3).word);
  GAUDI_EXPECT(windychien::make_knot("T(3,8,1)").word == t38.word);
  GAUDI_EXPECT(windychien::make_knot("B(3: -1, 2, -1, 2)").word ==
               (std::vector<int>{-1, 2, -1, 2}));

  // 4. Reduced Burau Alexander polynomial & duplicate detection
  const windychien::braid k11n42 = windychien::load_braid("K11n42");
  GAUDI_EXPECT(windychien::braid_alexander_polynomial(k11n42) ==
               (std::vector<std::int64_t>{1}));
  const windychien::braid t15_14 = windychien::load_braid("T15_14");
  GAUDI_EXPECT(windychien::braid_determinant(t15_14) == 15);

  const std::vector<windychien::braid> sample = {
      windychien::load_braid("3_1"),    windychien::load_braid("5_1"),
      windychien::load_braid("T5_2"),   windychien::load_braid("10_1"),
      windychien::load_braid("10_124"), windychien::make_pretzel_braid(-2, 3, 5)};
  const auto eq_10_1 =
      windychien::find_equivalent_braids(windychien::make_rational_braid(17, 2), sample);
  GAUDI_EXPECT(eq_10_1.size() == 1u && eq_10_1[0] == "10_1");
  const auto dups = windychien::find_catalog_duplicates(sample);
  GAUDI_EXPECT(dups.size() == 2u);
}

namespace braid_layout_test_detail {

inline real closed_gauss_linking(const std::vector<vec3> &A,
                                 const std::vector<vec3> &B) {
  constexpr real pi = static_cast<real>(M_PI);
  real sum = real(0);
  const size_t na = A.size();
  const size_t nb = B.size();
  for (size_t i = 0; i < na; ++i) {
    const vec3 &a0 = A[i];
    const vec3 &a1 = A[(i + 1) % na];
    const vec3 da = a1 - a0;
    const vec3 am = real(0.5) * (a0 + a1);
    for (size_t j = 0; j < nb; ++j) {
      const vec3 &b0 = B[j];
      const vec3 &b1 = B[(j + 1) % nb];
      const vec3 db = b1 - b0;
      const vec3 r = am - real(0.5) * (b0 + b1);
      const real dist = r.norm();
      if (dist > real(1e-12)) {
        sum += r.dot(da.cross(db)) / (dist * dist * dist);
      }
    }
  }
  return sum / (real(4) * pi);
}

inline std::vector<std::vector<vec3>>
extract_closed_loops(const asawa::rod::rod &R) {
  std::vector<std::vector<vec3>> loops;
  std::vector<char> seen(R.corner_count(), 0);
  for (size_t i = 0; i < R.corner_count(); ++i) {
    if (seen[i])
      continue;
    const auto start = asawa::rod::corner_id(static_cast<int>(i));
    if (R.next(start) < asawa::rod::corner_id(0))
      continue;
    std::vector<vec3> loop;
    auto c = start;
    do {
      const size_t idx = static_cast<size_t>(c);
      if (seen[idx])
        break;
      seen[idx] = 1;
      loop.push_back(R.x()[idx]);
      c = R.next(c);
    } while (c >= asawa::rod::corner_id(0) && c != start);
    if (!loop.empty())
      loops.push_back(std::move(loop));
  }
  return loops;
}

inline void expect_strictly_alternating(const windychien::braid &b) {
  const int n = b.strands;
  std::vector<int> row_to_strand(static_cast<size_t>(n));
  std::iota(row_to_strand.begin(), row_to_strand.end(), 0);
  std::vector<std::vector<int>> strand_over_seq(static_cast<size_t>(n));
  for (int g : b.word) {
    const int r = std::abs(g) - 1;
    const int s_lo = row_to_strand[static_cast<size_t>(r)];
    const int s_hi = row_to_strand[static_cast<size_t>(r + 1)];
    const int lo_over = (g > 0) ? 1 : -1;
    strand_over_seq[static_cast<size_t>(s_lo)].push_back(lo_over);
    strand_over_seq[static_cast<size_t>(s_hi)].push_back(-lo_over);
    std::swap(row_to_strand[static_cast<size_t>(r)],
              row_to_strand[static_cast<size_t>(r + 1)]);
  }
  for (int s = 0; s < n; ++s) {
    const auto &seq = strand_over_seq[static_cast<size_t>(s)];
    GAUDI_EXPECT(!seq.empty());
    GAUDI_EXPECT(seq.size() % 2u == 0u);
    for (size_t k = 0; k < seq.size(); ++k) {
      GAUDI_EXPECT(seq[k] == -seq[(k + 1) % seq.size()]);
    }
  }
}

} // namespace braid_layout_test_detail

GAUDI_TEST(windychien_triangle_braid_alternating_and_cyclic) {
  const windychien::braid b4 = windychien::make_triangle_braid(4, 4);
  GAUDI_EXPECT(b4.strands == 4);
  GAUDI_EXPECT(b4.word == (std::vector<int>{1, -2, 1, -2, 3, -2,
                                             1, -2, 1, -2, 3, -2}));
  GAUDI_EXPECT(windychien::braid_component_count(b4) == 4);
  GAUDI_EXPECT(windychien::make_knot({.name = "triangles", .strands = 4, .frames = 4}).word == b4.word);
  GAUDI_EXPECT(windychien::make_knot("TR(4,4)").word == b4.word);
  braid_layout_test_detail::expect_strictly_alternating(b4);

  // 3 strands x 2 triangles = Borromean rings (6_2^3, 3 components)
  const windychien::braid b3 = windychien::make_triangle_braid(3, 2);
  GAUDI_EXPECT(b3.strands == 3);
  GAUDI_EXPECT(b3.word == (std::vector<int>{1, -2, 1, -2, 1, -2}));
  GAUDI_EXPECT(windychien::braid_component_count(b3) == 3);
  braid_layout_test_detail::expect_strictly_alternating(b3);

  // 5 strands x 4 triangles ping-pong across all 3 adjacent triples
  const windychien::braid b5 = windychien::make_triangle_braid(5, 4);
  GAUDI_EXPECT(b5.strands == 5);
  GAUDI_EXPECT(b5.word == (std::vector<int>{1, -2, 1, -2, 3, -2,
                                             3, -4, 3, -2, 3, -2}));
  braid_layout_test_detail::expect_strictly_alternating(b5);
}

GAUDI_TEST(duchamp_braid_layouts_preserve_topology_and_wrap_endpoints) {
  const windychien::braid b = windychien::make_triangle_braid(4, 4);
  windychien::planar_params planar{};
  planar.eps_z = 0.02;

  // Backward-compatible sphere_circle equivalence (duchamp shim vs windychien)
  {
    duchamp::braid_sphere_params sp{};
    sp.n_lat = 96;
    const auto r_sp = duchamp::braid_to_sphere_rod(b, planar, sp);
    const auto lp = windychien::layout_params::from_sphere(sp);
    const auto r_lp = windychien::to_layout_rod(b, planar, lp);
    GAUDI_EXPECT(r_sp->x().size() == r_lp->x().size());
    real max_diff = 0;
    for (size_t i = 0; i < r_sp->x().size(); ++i) {
      max_diff = std::max(max_diff, (r_sp->x()[i] - r_lp->x()[i]).norm());
    }
    GAUDI_EXPECT(max_diff < real(1e-12));
  }

  const std::array<windychien::layout_type, 10> types = {
      windychien::layout_type::sphere_circle,
      windychien::layout_type::baseball_seam,
      windychien::layout_type::saddle,
      windychien::layout_type::torus_sleeve,
      windychien::layout_type::stadium,
      windychien::layout_type::planar_annulus,
      windychien::layout_type::arc_grid,
      windychien::layout_type::arc_sphere,
      windychien::layout_type::arc_cylinder,
      windychien::layout_type::arc_book,
  };
  const std::array<windychien::wrap_style, 3> styles = {
      windychien::wrap_style::strip_then_mobius,
      windychien::wrap_style::mobius_stereographic,
      windychien::wrap_style::isometric_curl,
  };

  // Validate Cromwell arc/grid diagram invariants on the 4x4 triangle braid
  {
    const windychien::arc_grid_diagram gd =
        windychien::braid_to_arc_grid_diagram(b);
    GAUDI_EXPECT(gd.size == static_cast<int>(b.word.size()) + 2 * b.strands);
    GAUDI_EXPECT(gd.loops.size() == 4u);
    std::vector<int> row_hits(static_cast<size_t>(gd.size), 0);
    std::vector<int> col_hits(static_cast<size_t>(gd.size), 0);
    for (const auto &loop : gd.loops) {
      GAUDI_EXPECT(loop.size() >= 4u);
      GAUDI_EXPECT(loop.size() % 2u == 0u);
      for (size_t i = 0; i < loop.size(); ++i) {
        const auto &c = loop[i];
        const auto &n = loop[(i + 1u) % loop.size()];
        const auto &nn = loop[(i + 2u) % loop.size()];
        GAUDI_EXPECT(c.first >= 0 && c.first < gd.size);
        GAUDI_EXPECT(c.second >= 0 && c.second < gd.size);
        row_hits[static_cast<size_t>(c.second)] += 1;
        col_hits[static_cast<size_t>(c.first)] += 1;
        const bool seg1_v = (c.first == n.first) && (c.second != n.second);
        const bool seg1_h = (c.second == n.second) && (c.first != n.first);
        const bool seg2_v = (n.first == nn.first) && (n.second != nn.second);
        const bool seg2_h = (n.second == nn.second) && (n.first != nn.first);
        GAUDI_EXPECT(seg1_v || seg1_h);
        GAUDI_EXPECT((seg1_v && seg2_h) || (seg1_h && seg2_v));
      }
    }
    for (int i = 0; i < gd.size; ++i) {
      GAUDI_EXPECT(col_hits[static_cast<size_t>(i)] == 2);
      GAUDI_EXPECT(row_hits[static_cast<size_t>(i)] == 2);
    }
  }

  // Validate nested windychien::knot_config bundle helpers
  {
    windychien::knot_config kcfg{
        .spec = {.name = "triangles", .strands = 4, .frames = 4},
        .layout = {.type = windychien::layout_type::arc_book, .n_lat = 128},
        .wrap = {.frames = 60, .style = windychien::wrap_style::strip_then_mobius},
    };
    const windychien::braid kb = windychien::make_knot(kcfg);
    GAUDI_EXPECT(kb.word == b.word);
    const auto krod = windychien::to_layout_rod(kcfg, planar);
    windychien::wrap_state kws =
        windychien::make_wrap_state(kcfg, planar, real(0.015));
    GAUDI_EXPECT(kws.valid());
    kws.evaluate(real(1), kcfg.wrap.style);
    GAUDI_EXPECT(kws.rod->x().size() == krod->x().size());
    real kdiff = 0;
    for (size_t i = 0; i < krod->x().size(); ++i) {
      kdiff = std::max(kdiff, (kws.rod->x()[i] - krod->x()[i]).norm());
    }
    GAUDI_EXPECT(kdiff < real(1e-12));

    // Per-loop multi-color palette & golden-angle fallback check
    const std::vector<vec3> palette = {
        vec3(0.95, 0.55, 0.15),
        vec3(0.22, 0.72, 0.92),
    };
    const auto ccols = duchamp::braid_color_detail::assign_loop_colors(
        *krod, palette, palette[0]);
    const duchamp::mesh_snapshot snap = duchamp::make_rod_mesh_snapshot(
        *krod, ccols, palette[0], /*section_count=*/8);
    GAUDI_EXPECT(snap.colors.size() == snap.positions.size());
    std::vector<vec3> uniq;
    for (const vec3 &c : snap.colors) {
      GAUDI_EXPECT(c.allFinite());
      GAUDI_EXPECT(c.minCoeff() >= real(0) && c.maxCoeff() <= real(1));
      bool seen = false;
      for (const vec3 &u : uniq) {
        if ((u - c).norm() < real(1e-4)) {
          seen = true;
          break;
        }
      }
      if (!seen)
        uniq.push_back(c);
    }
    GAUDI_EXPECT(uniq.size() == 4u);
    GAUDI_EXPECT((uniq[0] - palette[0]).norm() < real(1e-6));
    GAUDI_EXPECT((uniq[1] - palette[1]).norm() < real(1e-6));
  }

  for (windychien::layout_type t : types) {
    windychien::layout_params layout{};
    layout.type = t;
    layout.n_lat = 128;

    const bool is_arc_layout = (t == windychien::layout_type::arc_grid ||
                                t == windychien::layout_type::arc_sphere ||
                                t == windychien::layout_type::arc_cylinder ||
                                t == windychien::layout_type::arc_book);

    // alpha = 0 on homotopy matches sphere_circle
    if (!is_arc_layout) {
      windychien::layout_params sp = layout;
      sp.type = windychien::layout_type::sphere_circle;
      const vec3 p0 = windychien::eval_layout_homotopy(
          real(0.4), real(-0.3), real(0.02), layout, real(0));
      const vec3 ps = windychien::eval_layout_point(
          real(0.4), real(-0.3), real(0.02), sp);
      GAUDI_EXPECT((p0 - ps).norm() < real(1e-12));
    }

    // Build closed layout rod & verify Gauss linking preservation (0-twist)
    const auto rod = windychien::to_layout_rod(b, planar, layout);

    // All 3 wrap styles land identically on the target layout at tau = 1
    for (windychien::wrap_style ws : styles) {
      if (!is_arc_layout) {
        const vec3 p_wrap = windychien::eval_wrap_point(
            real(-0.7), real(0.5), real(-0.02), layout, real(1), ws);
        const vec3 p_target = windychien::eval_layout_point(
            real(-0.7), real(0.5), real(-0.02), layout);
        GAUDI_EXPECT((p_wrap - p_target).norm() < real(1e-12));
      }

      windychien::wrap_state st = windychien::make_wrap_state(
          b, planar, layout, ws, real(0.015));
      GAUDI_EXPECT(st.valid());
      st.evaluate(real(0), ws);
      st.evaluate(real(0.5), ws);
      st.evaluate(real(1), ws);
      for (const vec3 &q : st.rod->x()) {
        GAUDI_EXPECT(q.allFinite());
      }
      if (t == windychien::layout_type::arc_sphere ||
          t == windychien::layout_type::arc_cylinder) {
        st.evaluate(real(0), ws);
        for (const vec3 &q0 : st.rod->x()) {
          GAUDI_EXPECT(std::abs(q0[2]) <= real(0.05));
        }
        st.evaluate(real(1), ws);
      }
      if (is_arc_layout) {
        GAUDI_EXPECT(st.rod->x().size() == rod->x().size());
        real max_diff = 0;
        for (size_t i = 0; i < rod->x().size(); ++i) {
          max_diff = std::max(max_diff, (st.rod->x()[i] - rod->x()[i]).norm());
        }
        GAUDI_EXPECT(max_diff < real(1e-12));
      }
    }

    const auto loops = braid_layout_test_detail::extract_closed_loops(*rod);
    GAUDI_EXPECT(loops.size() == 4u);

    std::vector<real> abs_lks;
    for (size_t i = 0; i < loops.size(); ++i) {
      for (size_t j = i + 1; j < loops.size(); ++j) {
        abs_lks.push_back(std::abs(
            braid_layout_test_detail::closed_gauss_linking(loops[i], loops[j])));
      }
    }
    std::sort(abs_lks.begin(), abs_lks.end());
    GAUDI_EXPECT(abs_lks.size() == 6u);
    const std::array<real, 6> expected = {0, 0, 0, 0, 1, 1};
    for (size_t k = 0; k < 6u; ++k) {
      GAUDI_EXPECT(std::abs(abs_lks[k] - expected[k]) < real(0.05));
    }

    // Sanity-check distinct geometry of non-sphere layouts
    if (t == windychien::layout_type::baseball_seam ||
        t == windychien::layout_type::saddle) {
      real z_min = 1e9, z_max = -1e9;
      for (int s = 0; s < 64; ++s) {
        const real u = -static_cast<real>(M_PI) +
                       real(2) * static_cast<real>(M_PI) * real(s) / real(64);
        const vec3 c = windychien::eval_layout_point(u, real(0), real(0), layout);
        z_min = std::min(z_min, c[2]);
        z_max = std::max(z_max, c[2]);
      }
      GAUDI_EXPECT(z_max - z_min > real(0.2));
    } else if (t == windychien::layout_type::stadium) {
      real x_min = 1e9, x_max = -1e9, y_min = 1e9, y_max = -1e9;
      for (int s = 0; s < 128; ++s) {
        const real u = -static_cast<real>(M_PI) +
                       real(2) * static_cast<real>(M_PI) * real(s) / real(128);
        const vec3 c = windychien::eval_layout_point(u, real(0), real(0), layout);
        x_min = std::min(x_min, c[0]);
        x_max = std::max(x_max, c[0]);
        y_min = std::min(y_min, c[1]);
        y_max = std::max(y_max, c[1]);
      }
      GAUDI_EXPECT((x_max - x_min) / std::max(y_max - y_min, real(1e-6)) > real(1.4));
    } else if (t == windychien::layout_type::planar_annulus ||
               t == windychien::layout_type::arc_grid) {
      for (const vec3 &q : rod->x()) {
        GAUDI_EXPECT(std::abs(q[2]) <= real(0.05));
      }
    } else if (t == windychien::layout_type::arc_sphere) {
      real z_min = 1e9, z_max = -1e9;
      for (const vec3 &q : rod->x()) {
        GAUDI_EXPECT(std::abs(q.norm() - layout.radius) <= real(0.05));
        z_min = std::min(z_min, q[2]);
        z_max = std::max(z_max, q[2]);
      }
      GAUDI_EXPECT(z_max - z_min > real(0.8));
    } else if (t == windychien::layout_type::arc_cylinder) {
      real y_min = 1e9, y_max = -1e9, z_min = 1e9, z_max = -1e9;
      for (const vec3 &q : rod->x()) {
        y_min = std::min(y_min, q[1]);
        y_max = std::max(y_max, q[1]);
        z_min = std::min(z_min, q[2]);
        z_max = std::max(z_max, q[2]);
      }
      GAUDI_EXPECT(z_max - z_min > real(0.5));
      GAUDI_EXPECT(y_max - y_min > real(1.5));
    } else if (t == windychien::layout_type::arc_book) {
      real z_min = 1e9, z_max = -1e9;
      for (const vec3 &q : rod->x()) {
        z_min = std::min(z_min, q[2]);
        z_max = std::max(z_max, q[2]);
      }
      GAUDI_EXPECT(z_max - z_min > real(0.8));
    }
  }
}

GAUDI_TEST(duchamp_braid_loop_colors_survive_remesh) {
  const std::vector<vec3> palette = {
      vec3(0.95, 0.55, 0.15),
      vec3(0.22, 0.72, 0.92),
  };

  auto check_demo_colors = [&](const duchamp::braid_planar_demo &demo) {
    const asawa::rod::rod &rod = demo.rod();
    const duchamp::mesh_snapshot snap = demo.make_display_rod_mesh();
    const size_t n = rod.corner_count();
    GAUDI_EXPECT(n > 0);
    GAUDI_EXPECT(!snap.colors.empty());
    GAUDI_EXPECT(snap.colors.size() == snap.positions.size());
    GAUDI_EXPECT(snap.colors.size() % n == 0);
    const size_t sec = snap.colors.size() / n;

    // Verify all mesh colors are finite, bounded in [0, 1], and match per-loop expectation.
    std::vector<uint8_t> visited(n, 0);
    std::vector<vec3> loop_cols;
    for (size_t i = 0; i < n; ++i) {
      if (visited[i])
        continue;
      const vec3 loop_c = snap.colors[i * sec];
      GAUDI_EXPECT(loop_c.allFinite());
      GAUDI_EXPECT(loop_c.minCoeff() >= real(0) && loop_c.maxCoeff() <= real(1));
      int cur = static_cast<int>(i);
      for (size_t s = 0; s < n; ++s) {
        if (cur < 0 || visited[static_cast<size_t>(cur)])
          break;
        const size_t idx = static_cast<size_t>(cur);
        visited[idx] = 1;
        for (size_t j = 0; j < sec; ++j) {
          const vec3 &vc = snap.colors[idx * sec + j];
          GAUDI_EXPECT(vc.allFinite());
          GAUDI_EXPECT((vc - loop_c).norm() < real(1e-12));
        }
        cur = static_cast<int>(rod.next(asawa::rod::corner_id(cur)));
      }
      loop_cols.push_back(loop_c);
    }

    GAUDI_EXPECT(loop_cols.size() == 4u);
    std::array<bool, 4> matched = {false, false, false, false};
    for (size_t k = 0; k < 4u; ++k) {
      const vec3 expected =
          duchamp::braid_color_detail::loop_color(k, palette, palette[0]);
      bool found = false;
      for (size_t j = 0; j < 4u; ++j) {
        if (!matched[j] && (loop_cols[j] - expected).norm() < real(1e-6)) {
          matched[j] = true;
          found = true;
          break;
        }
      }
      GAUDI_EXPECT(found);
    }
  };

  windychien::planar_params planar_cfg{};
  planar_cfg.close = true;
  planar_cfg.center = false;

  // Case 1: force edge splits during initial remesh (__Rd->step()).
  {
    duchamp::braid_planar_demo_config cfg{};
    cfg.knot.spec = {.name = "triangles", .strands = 4, .frames = 4};
    cfg.knot.layout.n_lat = 64;
    cfg.knot.wrap.frames = 0;
    cfg.rod_colors = palette;
    cfg.rod_color = palette[0];
    cfg.remesh.target_len = real(0.02);
    cfg.remesh.split_ratio = real(1.15);

    const auto base_rod = windychien::to_layout_rod(
        windychien::make_knot(cfg.knot), planar_cfg, cfg.knot.layout);
    const size_t n_before = base_rod->corner_count();

    duchamp::braid_planar_demo demo(cfg);
    GAUDI_EXPECT(demo.rod().corner_count() > n_before);
    check_demo_colors(demo);
  }

  // Case 2: force edge collapses + pack during initial remesh (__Rd->step()).
  {
    duchamp::braid_planar_demo_config cfg{};
    cfg.knot.spec = {.name = "triangles", .strands = 4, .frames = 4};
    cfg.knot.layout.n_lat = 64;
    cfg.knot.wrap.frames = 0;
    cfg.rod_colors = palette;
    cfg.rod_color = palette[0];
    cfg.remesh.target_len = real(0.25);
    cfg.remesh.split_ratio = real(4.0);

    const auto base_rod = windychien::to_layout_rod(
        windychien::make_knot(cfg.knot), planar_cfg, cfg.knot.layout);
    const size_t n_before = base_rod->corner_count();

    duchamp::braid_planar_demo demo(cfg);
    GAUDI_EXPECT(demo.rod().corner_count() < n_before);
    check_demo_colors(demo);
  }
}

GAUDI_TEST(windychien_arc_sphere_pretzel_grid_and_clearance) {
  const windychien::knot_spec spec{
      .name = "pretzel",
      .twists = {-3, -2, 5, 13, 1, -8, -11},
  };
  const windychien::braid b = windychien::make_knot(spec);
  const windychien::arc_grid_diagram gd =
      windychien::braid_to_arc_grid_diagram(b);
  GAUDI_EXPECT(gd.size == static_cast<int>(b.word.size()) + 2 * b.strands);
  GAUDI_EXPECT(gd.loops.size() == 2u);

  std::vector<int> row_hits(static_cast<size_t>(gd.size), 0);
  std::vector<int> col_hits(static_cast<size_t>(gd.size), 0);
  for (const auto &loop : gd.loops) {
    GAUDI_EXPECT(loop.size() >= 4u);
    GAUDI_EXPECT(loop.size() % 2u == 0u);
    for (size_t i = 0; i < loop.size(); ++i) {
      const auto &c = loop[i];
      const auto &n = loop[(i + 1u) % loop.size()];
      const auto &nn = loop[(i + 2u) % loop.size()];
      row_hits[static_cast<size_t>(c.second)] += 1;
      col_hits[static_cast<size_t>(c.first)] += 1;
      const bool seg1_v = (c.first == n.first) && (c.second != n.second);
      const bool seg1_h = (c.second == n.second) && (c.first != n.first);
      const bool seg2_v = (n.first == nn.first) && (n.second != nn.second);
      const bool seg2_h = (n.second == nn.second) && (n.first != nn.first);
      GAUDI_EXPECT(seg1_v || seg1_h);
      GAUDI_EXPECT((seg1_v && seg2_h) || (seg1_h && seg2_v));
    }
  }
  for (int i = 0; i < gd.size; ++i) {
    GAUDI_EXPECT(col_hits[static_cast<size_t>(i)] == 2);
    GAUDI_EXPECT(row_hits[static_cast<size_t>(i)] == 2);
  }

  windychien::planar_params planar{};
  planar.close = true;
  planar.center = false;
  planar.eps_z = real(0.015) * real(1.1);
  windychien::layout_params layout{};
  layout.type = windychien::layout_type::arc_sphere;
  layout.n_lat = 256;

  auto R = windychien::to_layout_rod(b, planar, layout);
  R->_r = real(0.015);
  GAUDI_EXPECT(R->corner_count() < 4000u);

  auto min_nonadj_dist = [](const asawa::rod::rod &rod) {
    const auto &x = rod.x();
    const auto edges = duchamp::rod_extract_active_edges(rod);
    real dmin = real(1e9);
    for (size_t i = 0; i < edges.size(); ++i) {
      const vec3 &a0 = x[static_cast<size_t>(edges[i].i0)];
      const vec3 &a1 = x[static_cast<size_t>(edges[i].i1)];
      const vec3 alo = a0.cwiseMin(a1);
      const vec3 ahi = a0.cwiseMax(a1);
      for (size_t j = i + 1; j < edges.size(); ++j) {
        if (duchamp::rod_edges_share_vertex(edges[i], edges[j]))
          continue;
        const vec3 &b0 = x[static_cast<size_t>(edges[j].i0)];
        const vec3 &b1 = x[static_cast<size_t>(edges[j].i1)];
        const vec3 blo = b0.cwiseMin(b1);
        const vec3 bhi = b0.cwiseMax(b1);
        if ((bhi.array() + dmin < alo.array()).any() ||
            (blo.array() - dmin > ahi.array()).any())
          continue;
        dmin = std::min(dmin,
                        duchamp::segment_segment_closest(a0, a1, b0, b1).dist);
      }
    }
    return dmin;
  };

  const real dmin_before = min_nonadj_dist(*R);
  GAUDI_EXPECT(dmin_before > real(0.005));

  const real l_remesh = real(2) * R->lavg();
  auto Rd = asawa::rod::dynamic::create(R, l_remesh, real(2) * l_remesh,
                                        real(0.25) * l_remesh);
  Rd->step();
  const real dmin_after = min_nonadj_dist(*R);
  GAUDI_EXPECT(dmin_after > real(0.005));
}

} // namespace test
} // namespace gaudi

#endif
