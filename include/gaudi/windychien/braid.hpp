#ifndef GAUDI_WINDYCHIEN_BRAID_HPP
#define GAUDI_WINDYCHIEN_BRAID_HPP

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <random>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace gaudi {
namespace windychien {

/// Overloaded DOM knot/link configuration. `name` selects the source:
/// - `"plain_weave"` / `"plane_weave"` (or `"W(strands,frames)"`): `strands`, `frames`
/// - `"triangles"` (or `"TR(strands,count[,sign])"`): `strands`, `frames`, `sign`
/// - `"random"` (or `"R(strands,crossings[,seed])"`): `strands`, `frames`, `seed`
/// - `"torus"` (or `"T(M,N[,sign])"`): `strands`, `frames`, `sign`
/// - `"rational"` (or `"M/N"`): `strands` (M), `frames` (N) or `twists = {M, N}`
/// - `"pretzel"` (or `"P(p,q,...)"`): `twists` (or `strands`, `frames`, `int(seed)`)
/// - `"braid"` (or `"B(k: g1,g2,...)"`): `strands`, `word`
/// - Catalog / preset name (`"K11a359"`, `"3_1"`, `"T8_7"`, `"bowline"`, …).
struct knot_spec {
  std::string name = "K11a359";
  int strands = 50;
  int frames = 50;
  std::uint32_t seed = 1;
  int sign = 1;
  std::vector<int> twists{};
  std::vector<int> word{};
};

inline bool knot_is_plain_weave(const std::string &name) {
  return name == "plain_weave" || name == "plane_weave";
}

/// KnotTheory-style braid representative BR[k, l]:
///   strands = k
///   word[j] = ±i  → crossing between strands i and i+1 (1-based);
///              + = right-handed, - = left-handed.
/// Optional layer_counts: partition word into simultaneous crossing frames
/// (one planar/sphere column per layer). Empty ⇒ one generator per column.
struct braid {
  std::string name;
  int strands = 0;
  std::vector<int> word;
  std::vector<int> layer_counts;
};

inline int braid_n_columns(const braid &b) {
  if (b.layer_counts.empty()) {
    return static_cast<int>(b.word.size());
  }
  return static_cast<int>(b.layer_counts.size());
}

inline void validate_braid(const braid &b) {
  if (b.strands < 2) {
    throw std::runtime_error("windychien::braid: need strands >= 2 (got " +
                             std::to_string(b.strands) + ")");
  }
  for (int g : b.word) {
    const int i = std::abs(g);
    if (i < 1 || i >= b.strands) {
      throw std::runtime_error(
          "windychien::braid '" + b.name + "': generator " + std::to_string(g) +
          " invalid for " + std::to_string(b.strands) + " strands");
    }
  }
  if (!b.layer_counts.empty()) {
    int sum = 0;
    for (int c : b.layer_counts) {
      if (c < 0) {
        throw std::runtime_error("windychien::braid '" + b.name +
                                 "': negative layer_counts entry");
      }
      sum += c;
    }
    if (sum != static_cast<int>(b.word.size())) {
      throw std::runtime_error(
          "windychien::braid '" + b.name +
          "': layer_counts sum != word size");
    }
  }
}

/// Plain / tabby weave: n_frames axial steps; even frames cross pairs
/// (0,1),(2,3),… ; odd frames cross (1,2),(3,4),… . Signs checkerboard.
inline braid make_plain_weave(int strands, int n_frames,
                              bool checkerboard_signs = true) {
  if (strands < 2) {
    throw std::runtime_error("make_plain_weave: strands >= 2");
  }
  if (n_frames < 1) {
    throw std::runtime_error("make_plain_weave: n_frames >= 1");
  }
  braid b;
  b.name = "plain_weave_" + std::to_string(strands) + "x" +
           std::to_string(n_frames);
  b.strands = strands;
  b.word.reserve(static_cast<size_t>(n_frames) *
                 static_cast<size_t>((strands + 1) / 2));
  b.layer_counts.reserve(static_cast<size_t>(n_frames));

  for (int f = 0; f < n_frames; ++f) {
    // Even frame: generators 1,3,5,… (pairs 0-1, 2-3, …)
    // Odd frame:  generators 2,4,6,… (pairs 1-2, 3-4, …)
    const int g0 = (f % 2 == 0) ? 1 : 2;
    int k = 0;
    const size_t before = b.word.size();
    for (int g = g0; g < strands; g += 2) {
      int sign = 1;
      if (checkerboard_signs) {
        sign = ((f + k) % 2 == 0) ? 1 : -1;
      }
      b.word.push_back(sign * g);
      ++k;
    }
    b.layer_counts.push_back(static_cast<int>(b.word.size() - before));
  }
  validate_braid(b);
  return b;
}

/// Chain `count` alternating cyclic (Borromean) 3-strand triangles across
/// adjacent triples of rows. Generator parity signs (`odd = +*sgn`, `even = -*sgn`)
/// ensure every triangle has cyclic rock-paper-scissors dominance (no single
/// strand over or under both neighbors) and the full word remains globally
/// alternating across seams.
/// For `strands == 4`, triangles alternate cleanly between rows (1,2,3) and (2,3,4).
inline braid make_triangle_braid(int strands, int count, int sign = 1) {
  if (strands < 3) {
    throw std::runtime_error("make_triangle_braid: strands >= 3");
  }
  if (count < 1) {
    throw std::runtime_error("make_triangle_braid: count >= 1");
  }
  if (sign == 0) {
    throw std::runtime_error("make_triangle_braid: sign != 0");
  }
  const int sgn = (sign > 0) ? 1 : -1;
  auto gen_sign = [sgn](int g) { return ((g % 2 == 1) ? 1 : -1) * sgn; };

  braid b;
  b.name =
      "triangles_" + std::to_string(strands) + "x" + std::to_string(count);
  b.strands = strands;
  b.word.reserve(static_cast<size_t>(count) * 3u);

  for (int t = 0; t < count; ++t) {
    if (strands == 3) {
      if (t % 2 == 0) {
        b.word.push_back(gen_sign(1) * 1);
        b.word.push_back(gen_sign(2) * 2);
        b.word.push_back(gen_sign(1) * 1);
      } else {
        b.word.push_back(gen_sign(2) * 2);
        b.word.push_back(gen_sign(1) * 1);
        b.word.push_back(gen_sign(2) * 2);
      }
    } else {
      const int n_triples = strands - 2;
      const int period = 2 * (n_triples - 1);
      const int m = t % period;
      const int r = 1 + ((m < n_triples) ? m : (period - m));
      b.word.push_back(gen_sign(r) * r);
      b.word.push_back(gen_sign(r + 1) * (r + 1));
      b.word.push_back(gen_sign(r) * r);
    }
  }
  validate_braid(b);
  return b;
}

/// After the word, pos[s] = row occupied by starting strand s (0-based).
/// If `mobius_close` is true, applies the 0 <-> (n-1) seam reversal at closure.
inline std::vector<int> braid_end_rows(const braid &b,
                                       bool mobius_close = false) {
  validate_braid(b);
  std::vector<int> pos(static_cast<size_t>(b.strands));
  for (int s = 0; s < b.strands; ++s) {
    pos[static_cast<size_t>(s)] = s;
  }
  for (int g : b.word) {
    const int a = std::abs(g) - 1;
    const int b_row = a + 1;
    for (int s = 0; s < b.strands; ++s) {
      int &r = pos[static_cast<size_t>(s)];
      if (r == a) {
        r = b_row;
      } else if (r == b_row) {
        r = a;
      }
    }
  }
  if (mobius_close) {
    for (int &r : pos) {
      r = b.strands - 1 - r;
    }
  }
  return pos;
}

/// Append algebraic cyclic strand rotations delta_n^{cyclic_shift} and Garside
/// half-twists Delta_n^{half_twists} to a braid word before standard closure.
///   cyclic_shift > 0: right-handed shift i -> (i + 1) mod n via +(n-1)...+1
///   cyclic_shift < 0: inverse shift      i -> (i - 1) mod n via -1...-(n-1)
///   half_twists  > 0: right-handed 180° ribbon twist (0 <-> n-1)
///   half_twists  < 0: left-handed  180° ribbon twist (exact inverse)
inline braid apply_closure_twist(braid b, int half_twists,
                                 int cyclic_shift = 0) {
  validate_braid(b);
  if (half_twists == 0 && cyclic_shift == 0) {
    return b;
  }
  const int n = b.strands;
  const bool track_layers = !b.layer_counts.empty();
  auto push_gen = [&](int g) {
    b.word.push_back(g);
    if (track_layers) {
      b.layer_counts.push_back(1);
    }
  };

  if (cyclic_shift > 0) {
    for (int k = 0; k < cyclic_shift; ++k) {
      for (int g = n - 1; g >= 1; --g) {
        push_gen(g);
      }
    }
  } else if (cyclic_shift < 0) {
    for (int k = 0; k < -cyclic_shift; ++k) {
      for (int g = 1; g <= n - 1; ++g) {
        push_gen(-g);
      }
    }
  }

  if (half_twists > 0) {
    for (int k = 0; k < half_twists; ++k) {
      for (int m = n - 1; m >= 1; --m) {
        for (int g = 1; g <= m; ++g) {
          push_gen(g);
        }
      }
    }
  } else if (half_twists < 0) {
    for (int k = 0; k < -half_twists; ++k) {
      for (int m = 1; m <= n - 1; ++m) {
        for (int g = m; g >= 1; --g) {
          push_gen(-g);
        }
      }
    }
  }

  validate_braid(b);
  return b;
}

/// Link components of the closure. Signs do not matter: a generator only swaps
/// the two strands in its rows.
inline int braid_component_count(const braid &b) {
  const std::vector<int> row = braid_end_rows(b);
  std::vector<char> seen(static_cast<size_t>(b.strands), 0);
  int cycles = 0;
  for (int s = 0; s < b.strands; ++s) {
    if (seen[static_cast<size_t>(s)]) {
      continue;
    }
    ++cycles;
    int j = s;
    do {
      seen[static_cast<size_t>(j)] = 1;
      j = row[static_cast<size_t>(j)];
    } while (j != s);
  }
  return cycles;
}

/// Irregular braid. `n_crossings` is the requested number of crossings.
/// Each column is one slide: the number of rows it crosses is chosen
/// uniformly from a single pair up to the whole stack, and the slide can
/// sit anywhere in the stack. Up-and-over is never paired with down-and-over
/// (same for under): one chirality ties direction to side, and a slide that
/// crosses at least two rows weaves the other way at one or two crossings.
/// Every adjacent pair is used, and the closure is a single component. A
/// single n-cycle needs the same parity as `strands - 1`, so one crossing
/// is added when the request has the other parity. Same `seed` repeats the
/// word.
inline braid make_random_braid(int strands, int n_crossings,
                               std::uint32_t seed = 1) {
  if (strands < 2) {
    throw std::runtime_error("make_random_braid: strands >= 2");
  }
  if (n_crossings < strands - 1) {
    throw std::runtime_error(
        "make_random_braid: need at least strands-1 crossings so every pair "
        "is used");
  }
  // Each generator is a transposition, so the closure permutation has sign
  // (-1)^{n_crossings}. An n-cycle has sign (-1)^{strands-1}.
  if ((n_crossings % 2) != ((strands - 1) % 2)) {
    ++n_crossings;
  }

  std::mt19937 rng(seed);
  std::uniform_int_distribution<int> coin(0, 1);

  // lo, hi are inclusive 0-based rows. `up` sends the strand at lo to hi.
  // `weave[i]` flips over/under at that crossing along the slide.
  const auto push_slide = [](std::vector<int> &col, int lo, int hi, bool up,
                             bool over, const std::vector<char> &weave) {
    int which = 0;
    const auto emit = [&](int g) {
      const bool woven = weave[static_cast<size_t>(which)] != 0;
      const bool side_over = woven ? !over : over;
      const int sign = (up == side_over) ? 1 : -1;
      col.push_back(sign * g);
      ++which;
    };
    if (up) {
      for (int g = lo + 1; g <= hi; ++g) {
        emit(g);
      }
    } else {
      for (int g = hi; g >= lo + 1; --g) {
        emit(g);
      }
    }
  };

  constexpr int k_max_attempts = 4096;
  for (int attempt = 0; attempt < k_max_attempts; ++attempt) {
    std::vector<std::vector<int>> columns;
    std::vector<std::vector<int>> built_cols;
    bool undone = false;
    int left = n_crossings;
    // Up-over cancels down-over, and up-under cancels down-under.
    // Tie the side to the direction so a return trip is not the inverse.
    const bool up_is_over = coin(rng) != 0;

    const auto column_is_inverse = [&](const std::vector<int> &col) {
      for (const std::vector<int> &prev : built_cols) {
        if (prev.size() != col.size()) {
          continue;
        }
        bool inv = true;
        for (size_t i = 0; i < col.size(); ++i) {
          if (col[i] != -prev[prev.size() - 1 - i]) {
            inv = false;
            break;
          }
        }
        if (inv) {
          return true;
        }
      }
      return false;
    };

    const auto take_slide = [&](std::vector<int> &col, int lo, int hi) {
      const int steps = hi - lo;
      int n_weave = 0;
      if (steps >= 2) {
        n_weave = 1;
        if (steps >= 3 && coin(rng) != 0) {
          n_weave = 2;
        }
        if (n_weave > steps - 1) {
          n_weave = steps - 1;
        }
      }
      std::vector<int> slots(static_cast<size_t>(steps));
      std::iota(slots.begin(), slots.end(), 0);
      bool kept = false;
      for (int try_i = 0; try_i < 8; ++try_i) {
        const bool up = coin(rng) != 0;
        const bool over = up ? up_is_over : !up_is_over;
        std::shuffle(slots.begin(), slots.end(), rng);
        std::vector<char> weave(static_cast<size_t>(steps), 0);
        for (int w = 0; w < n_weave; ++w) {
          weave[static_cast<size_t>(slots[static_cast<size_t>(w)])] = 1;
        }
        col.clear();
        push_slide(col, lo, hi, up, over, weave);
        if (!column_is_inverse(col)) {
          kept = true;
          break;
        }
      }
      if (!kept) {
        undone = true;
      }
      built_cols.push_back(col);
      left -= steps;
    };

    while (left > 0) {
      const int max_steps = std::min(strands - 1, left);
      std::uniform_int_distribution<int> step_dist(1, max_steps);
      const int steps = step_dist(rng);
      const int slack = strands - (steps + 1);
      std::uniform_int_distribution<int> off_dist(0, std::max(slack, 0));
      const int lo = off_dist(rng);
      std::vector<int> col;
      take_slide(col, lo, lo + steps);
      columns.push_back(std::move(col));
    }

    braid b;
    b.name = "random_" + std::to_string(strands) + "x" +
             std::to_string(n_crossings);
    b.strands = strands;
    b.layer_counts.reserve(columns.size());
    for (const std::vector<int> &col : columns) {
      b.word.insert(b.word.end(), col.begin(), col.end());
      b.layer_counts.push_back(static_cast<int>(col.size()));
    }
    if (undone || static_cast<int>(b.word.size()) != n_crossings) {
      continue;
    }
    std::vector<char> covered(static_cast<size_t>(strands - 1), 0);
    for (int g : b.word) {
      covered[static_cast<size_t>(std::abs(g) - 1)] = 1;
    }
    if (std::find(covered.begin(), covered.end(), 0) != covered.end()) {
      continue;
    }
    validate_braid(b);
    if (braid_component_count(b) == 1) {
      return b;
    }
  }
  throw std::runtime_error(
      "make_random_braid: no single-component braid in " +
      std::to_string(k_max_attempts) + " draws (strands " +
      std::to_string(strands) + ", crossings " + std::to_string(n_crossings) +
      ", seed " + std::to_string(seed) + ")");
}

/// Torus braid `(σ_1^s σ_2^s … σ_{strands-1}^s)^{n_twists}` where `s = sign`.
/// Produces a single-component torus knot T(strands, n_twists) iff
/// `gcd(strands, n_twists) == 1`. Each twist forms one axial slide layer.
inline braid make_torus_braid(int strands, int n_twists, int sign = 1) {
  if (strands < 2) {
    throw std::runtime_error("make_torus_braid: strands >= 2");
  }
  if (n_twists < 1) {
    throw std::runtime_error("make_torus_braid: n_twists >= 1");
  }
  if (sign != 1 && sign != -1) {
    throw std::runtime_error("make_torus_braid: sign must be +1 or -1");
  }
  braid b;
  b.name = "torus_" + std::to_string(strands) + "_" + std::to_string(n_twists);
  b.strands = strands;
  b.word.reserve(static_cast<size_t>(n_twists) *
                 static_cast<size_t>(strands - 1));
  b.layer_counts.assign(static_cast<size_t>(n_twists), strands - 1);
  for (int t = 0; t < n_twists; ++t) {
    for (int g = 1; g < strands; ++g) {
      b.word.push_back(sign * g);
    }
  }
  validate_braid(b);
  return b;
}

/// Free + cyclic cancellations and outer/inner Markov destabilizations.
inline braid simplify_braid(braid b) {
  validate_braid(b);
  std::vector<int> &w = b.word;
  bool changed = true;
  while (changed) {
    changed = false;
    std::vector<int> nw;
    nw.reserve(w.size());
    for (int g : w) {
      if (!nw.empty() && nw.back() == -g) {
        nw.pop_back();
        changed = true;
      } else {
        nw.push_back(g);
      }
    }
    w = std::move(nw);
    while (w.size() >= 2 && w.front() == -w.back()) {
      w.erase(w.begin());
      w.pop_back();
      changed = true;
    }
    if (b.strands > 2 && !w.empty()) {
      const int top_g = b.strands - 1;
      int cnt_top = 0;
      int cnt_bot = 0;
      for (int g : w) {
        if (std::abs(g) == top_g) {
          ++cnt_top;
        }
        if (std::abs(g) == 1) {
          ++cnt_bot;
        }
      }
      if (cnt_top == 1) {
        w.erase(std::remove_if(w.begin(), w.end(),
                               [top_g](int g) { return std::abs(g) == top_g; }),
                w.end());
        --b.strands;
        changed = true;
        continue;
      }
      if (cnt_bot == 1) {
        std::vector<int> shifted;
        shifted.reserve(w.size() - 1);
        for (int g : w) {
          if (std::abs(g) != 1) {
            const int sgn = (g > 0) ? 1 : -1;
            shifted.push_back(sgn * (std::abs(g) - 1));
          }
        }
        w = std::move(shifted);
        --b.strands;
        changed = true;
        continue;
      }
    }
  }
  b.layer_counts.clear();
  validate_braid(b);
  return b;
}

namespace detail {

struct plat_crossing {
  int gen = 0; // twists columns `gen` and `gen + 1` (0-based)
  int sgn = 1; // +1: BL->TR over BR->TL; -1: BR->TL over BL->TR
};

/// Combinatorial Vogel braiding of any 1-component planar twist-plat diagram
/// (`n_cols` vertical strands, adjacent `(gen, sgn)` crossings, and bottom/top
/// disjoint pair caps). Zero floating-point geometry.
inline braid tangle_plat_to_braid(
    const std::string &name, int n_cols,
    const std::vector<plat_crossing> &seq,
    const std::vector<std::pair<int, int>> &bot_caps,
    const std::vector<std::pair<int, int>> &top_caps) {
  const int C = static_cast<int>(seq.size());
  if (C == 0) {
    return braid{name, 2, {1}, {}};
  }
  // Corner indices per crossing c: BL=0, BR=1, TL=2, TR=3.
  // Geometric CCW order around c: [TR(3), TL(2), BL(0), BR(1)].
  // Crossing pairs inside c: 0<->3 (BL<->TR) and 1<->2 (BR<->TL).
  std::vector<int> partner(static_cast<size_t>(4 * C), -1);
  std::vector<int> first_bot(static_cast<size_t>(n_cols), -1);
  std::vector<int> last_top(static_cast<size_t>(n_cols), -1);
  for (int c = 0; c < C; ++c) {
    const int g = seq[static_cast<size_t>(c)].gen;
    const int bL = 4 * c + 0;
    const int bR = 4 * c + 1;
    const int tL = 4 * c + 2;
    const int tR = 4 * c + 3;
    if (first_bot[g] < 0) {
      first_bot[g] = bL;
    } else {
      partner[last_top[g]] = bL;
      partner[bL] = last_top[g];
    }
    if (first_bot[g + 1] < 0) {
      first_bot[g + 1] = bR;
    } else {
      partner[last_top[g + 1]] = bR;
      partner[bR] = last_top[g + 1];
    }
    last_top[g] = tL;
    last_top[g + 1] = tR;
  }

  // Wire caps (contracting unused pass-through columns).
  // Terminal encoding: bot col i = i, top col i = n_cols + i.
  const int T = 2 * n_cols;
  std::vector<std::vector<int>> cap_adj(static_cast<size_t>(T));
  for (const auto &uv : bot_caps) {
    cap_adj[uv.first].push_back(uv.second);
    cap_adj[uv.second].push_back(uv.first);
  }
  for (const auto &uv : top_caps) {
    cap_adj[n_cols + uv.first].push_back(n_cols + uv.second);
    cap_adj[n_cols + uv.second].push_back(n_cols + uv.first);
  }
  for (int col = 0; col < n_cols; ++col) {
    if (first_bot[col] < 0) {
      cap_adj[col].push_back(n_cols + col);
      cap_adj[n_cols + col].push_back(col);
    }
  }
  auto corner_at_term = [&](int term) -> int {
    return (term < n_cols) ? first_bot[term] : last_top[term - n_cols];
  };
  for (int term = 0; term < T; ++term) {
    const int ca = corner_at_term(term);
    if (ca < 0 || partner[ca] >= 0) {
      continue;
    }
    int prev = term;
    int cur = cap_adj[term][0];
    while (corner_at_term(cur) < 0) {
      const auto &nbrs = cap_adj[cur];
      const int nxt = (nbrs[0] != prev) ? nbrs[0] : nbrs[1];
      prev = cur;
      cur = nxt;
    }
    const int cb = corner_at_term(cur);
    partner[ca] = cb;
    partner[cb] = ca;
  }

  // Trace all closed link components (each crossing corner belongs to one).
  constexpr std::array<int, 4> opp_corner = {3, 2, 1, 0};
  std::vector<int> edge_from;
  std::vector<int> edge_to;
  std::vector<int> out_dart(static_cast<size_t>(4 * C), -1);
  for (int c_start = 0; c_start < 4 * C; ++c_start) {
    if (out_dart[c_start] >= 0) {
      continue;
    }
    int cur_in_corner = c_start;
    do {
      const int cur_out_corner =
          4 * (cur_in_corner / 4) + opp_corner[cur_in_corner % 4];
      const int next_in_corner = partner[cur_out_corner];
      if (next_in_corner < 0) {
        throw std::runtime_error(
            "tangle_plat_to_braid: open strand in diagram");
      }
      const int eid = static_cast<int>(edge_from.size());
      edge_from.push_back(cur_out_corner / 4);
      edge_to.push_back(next_in_corner / 4);
      out_dart[cur_out_corner] = 2 * eid;     // leaves crossing along eid
      out_dart[next_in_corner] = 2 * eid + 1; // enters next crossing along eid
      cur_in_corner = next_in_corner;
    } while (cur_in_corner != c_start);
  }

  // Build CCW dart slots [TR(3), TL(2), BL(0), BR(1)] and oriented crossing signs.
  std::vector<std::array<int, 4>> ccw_slots(static_cast<size_t>(C));
  std::vector<int> c_sign(static_cast<size_t>(C), 1);
  for (int c = 0; c < C; ++c) {
    ccw_slots[c] = {out_dart[4 * c + 3], out_dart[4 * c + 2],
                    out_dart[4 * c + 0], out_dart[4 * c + 1]};
    // BL->TR incoming iff corner 0 is an incoming dart (odd).
    const bool bl_in = (out_dart[4 * c + 0] & 1) == 1;
    const bool br_in = (out_dart[4 * c + 1] & 1) == 1;
    const int ax = bl_in ? 1 : -1;
    const int ay = bl_in ? 1 : -1;
    const int bx = br_in ? -1 : 1;
    const int by = br_in ? 1 : -1;
    const int det = (seq[static_cast<size_t>(c)].sgn > 0)
                        ? (ax * by - ay * bx)
                        : (bx * ay - by * ax);
    c_sign[c] = (det > 0) ? 1 : -1;
  }

  // Vogel's Seifert-circle nesting moves (R-II pushes on shared faces).
  std::vector<int> edge_circle;
  std::vector<std::vector<int>> circles;
  std::vector<int> dart_face;
  std::vector<std::vector<int>> faces;

  auto rebuild_seifert_and_faces = [&]() {
    const int num_e = static_cast<int>(edge_from.size());
    const int num_d = 2 * num_e;
    const int num_c = static_cast<int>(ccw_slots.size());
    std::vector<int> seifert_next(static_cast<size_t>(num_e), -1);
    std::vector<std::pair<int, int>> slot_of(static_cast<size_t>(num_d));
    for (int c = 0; c < num_c; ++c) {
      const auto &sl = ccw_slots[c];
      for (int k = 0; k < 4; ++k) {
        slot_of[sl[k]] = {c, k};
        if ((sl[k] & 1) == 1) {
          const int c1 = sl[(k + 1) & 3];
          const int c2 = sl[(k + 3) & 3];
          const int out_d = ((c1 & 1) == 0) ? c1 : c2;
          seifert_next[sl[k] >> 1] = out_d >> 1;
        }
      }
    }
    edge_circle.assign(static_cast<size_t>(num_e), -1);
    circles.clear();
    for (int e0 = 0; e0 < num_e; ++e0) {
      if (edge_circle[e0] != -1) {
        continue;
      }
      const int cid_s = static_cast<int>(circles.size());
      std::vector<int> cyc;
      int cur = e0;
      while (edge_circle[cur] == -1) {
        edge_circle[cur] = cid_s;
        cyc.push_back(cur);
        cur = seifert_next[cur];
      }
      circles.push_back(std::move(cyc));
    }

    std::vector<int> face_next(static_cast<size_t>(num_d));
    for (int d = 0; d < num_d; ++d) {
      const auto &sk = slot_of[d ^ 1];
      face_next[d] = ccw_slots[sk.first][(sk.second + 3) & 3];
    }
    dart_face.assign(static_cast<size_t>(num_d), -1);
    faces.clear();
    for (int d0 = 0; d0 < num_d; ++d0) {
      if (dart_face[d0] != -1) {
        continue;
      }
      const int fid = static_cast<int>(faces.size());
      std::vector<int> fd;
      int cur = d0;
      while (dart_face[cur] == -1) {
        dart_face[cur] = fid;
        fd.push_back(cur);
        cur = face_next[cur];
      }
      faces.push_back(std::move(fd));
    }
  };

  for (int step = 0; step < 4096; ++step) {
    rebuild_seifert_and_faces();
    const int num_sc = static_cast<int>(circles.size());
    std::vector<int> f_order(faces.size());
    std::iota(f_order.begin(), f_order.end(), 0);
    std::sort(f_order.begin(), f_order.end(), [&](int a, int b) {
      return faces[a].size() < faces[b].size();
    });

    int d1 = -1;
    int d2 = -1;
    for (int fid : f_order) {
      const auto &fd = faces[fid];
      const int flen = static_cast<int>(fd.size());
      std::vector<std::pair<int, int>> pos_list;
      std::vector<std::pair<int, int>> neg_list;
      std::vector<int> seen_pos(static_cast<size_t>(num_sc), 0);
      std::vector<int> seen_neg(static_cast<size_t>(num_sc), 0);
      for (int idx = 0; idx < flen; ++idx) {
        const int d = fd[idx];
        const int sc = edge_circle[d >> 1];
        if ((d & 1) == 0) {
          if (!seen_pos[sc]) {
            seen_pos[sc] = 1;
            pos_list.emplace_back(idx, d);
          }
        } else {
          if (!seen_neg[sc]) {
            seen_neg[sc] = 1;
            neg_list.emplace_back(idx, d);
          }
        }
      }
      int best_dist = flen + 1;
      for (const auto *lst : {&pos_list, &neg_list}) {
        if (lst->size() < 2) {
          continue;
        }
        for (size_t i = 0; i < lst->size(); ++i) {
          for (size_t j = i + 1; j < lst->size(); ++j) {
            const int diff = std::abs((*lst)[i].first - (*lst)[j].first);
            const int dist = std::min(diff, flen - diff);
            if (dist < best_dist) {
              best_dist = dist;
              d1 = (*lst)[i].second;
              d2 = (*lst)[j].second;
            }
          }
        }
      }
      if (d1 >= 0) {
        break;
      }
    }
    if (d1 < 0) {
      break;
    }

    const int e1 = d1 >> 1;
    const int e2 = d2 >> 1;
    const bool same_fwd = ((d1 & 1) == 0);
    const int num_e = static_cast<int>(edge_from.size());
    const int num_c = static_cast<int>(ccw_slots.size());
    const int vA = num_c;
    const int vB = num_c + 1;
    const int e1_m = num_e;
    const int e1_b = num_e + 1;
    const int e2_m = num_e + 2;
    const int e2_b = num_e + 3;
    const int u1 = edge_from[e1];
    const int w1 = edge_to[e1];
    const int u2 = edge_from[e2];
    const int w2 = edge_to[e2];
    edge_from.resize(static_cast<size_t>(num_e + 4));
    edge_to.resize(static_cast<size_t>(num_e + 4));
    ccw_slots.resize(static_cast<size_t>(num_c + 2));

    auto replace_dart = [&](int c_node, int old_d, int new_d) {
      for (int k = 0; k < 4; ++k) {
        if (ccw_slots[c_node][k] == old_d) {
          ccw_slots[c_node][k] = new_d;
          return;
        }
      }
    };

    if (same_fwd) {
      edge_from[e1] = u1;   edge_to[e1] = vA;
      edge_from[e1_m] = vA; edge_to[e1_m] = vB;
      edge_from[e1_b] = vB; edge_to[e1_b] = w1;
      edge_from[e2] = u2;   edge_to[e2] = vB;
      edge_from[e2_m] = vB; edge_to[e2_m] = vA;
      edge_from[e2_b] = vA; edge_to[e2_b] = w2;
      replace_dart(w1, 2 * e1 + 1, 2 * e1_b + 1);
      replace_dart(w2, 2 * e2 + 1, 2 * e2_b + 1);
      ccw_slots[vA] = {2 * e1_m, 2 * e2_b, 2 * e1 + 1, 2 * e2_m + 1};
      ccw_slots[vB] = {2 * e1_m + 1, 2 * e2_m, 2 * e1_b, 2 * e2 + 1};
      c_sign.push_back(1);
      c_sign.push_back(-1);
    } else {
      edge_from[e1] = u1;   edge_to[e1] = vB;
      edge_from[e1_m] = vB; edge_to[e1_m] = vA;
      edge_from[e1_b] = vA; edge_to[e1_b] = w1;
      edge_from[e2] = u2;   edge_to[e2] = vA;
      edge_from[e2_m] = vA; edge_to[e2_m] = vB;
      edge_from[e2_b] = vB; edge_to[e2_b] = w2;
      replace_dart(w1, 2 * e1 + 1, 2 * e1_b + 1);
      replace_dart(w2, 2 * e2 + 1, 2 * e2_b + 1);
      ccw_slots[vA] = {2 * e1_m + 1, 2 * e2 + 1, 2 * e1_b, 2 * e2_m};
      ccw_slots[vB] = {2 * e1_m, 2 * e2_m + 1, 2 * e1 + 1, 2 * e2_b};
      c_sign.push_back(1);
      c_sign.push_back(-1);
    }
  }

  // Extract braid strands and crossing order from coherently nested Seifert circles.
  const int num_circles = static_cast<int>(circles.size());
  std::vector<int> parent(static_cast<size_t>(num_circles), -1);
  std::vector<int> child(static_cast<size_t>(num_circles), -1);
  for (const auto &fd : faces) {
    int p_c = -1;
    int n_c = -1;
    for (int d : fd) {
      const int sc = edge_circle[d >> 1];
      if ((d & 1) == 0) {
        p_c = sc;
      } else {
        n_c = sc;
      }
    }
    if (p_c >= 0 && n_c >= 0) {
      child[p_c] = n_c;
      parent[n_c] = p_c;
    }
  }
  int root = -1;
  for (int i = 0; i < num_circles; ++i) {
    if (child[i] == -1) {
      root = i;
      break;
    }
  }
  std::vector<int> order;
  order.reserve(static_cast<size_t>(num_circles));
  for (int cur = root; cur != -1; cur = parent[cur]) {
    order.push_back(cur);
  }
  std::vector<int> circle_rank(static_cast<size_t>(num_circles), 0);
  for (int r = 0; r < num_circles; ++r) {
    circle_rank[order[r]] = r;
  }

  std::vector<int> cut_edges;
  cut_edges.reserve(static_cast<size_t>(num_circles));
  cut_edges.push_back(circles[order[0]][0]);
  for (int idx = 0; idx + 1 < num_circles; ++idx) {
    const int e_in = cut_edges.back();
    const int f_out = dart_face[2 * e_in + 1];
    int next_e = -1;
    for (int d : faces[f_out]) {
      if ((d & 1) == 0 && edge_circle[d >> 1] == order[idx + 1]) {
        next_e = d >> 1;
        break;
      }
    }
    cut_edges.push_back(next_e);
  }

  const int num_c = static_cast<int>(ccw_slots.size());
  std::vector<std::vector<int>> adj_c(static_cast<size_t>(num_c));
  std::vector<int> indeg(static_cast<size_t>(num_c), 0);
  for (int r = 0; r < num_circles; ++r) {
    const auto &cyc = circles[order[r]];
    const int klen = static_cast<int>(cyc.size());
    int pos_cut = 0;
    while (cyc[pos_cut] != cut_edges[r]) {
      ++pos_cut;
    }
    int prev_c = -1;
    for (int s = 0; s < klen; ++s) {
      const int e = cyc[(pos_cut + s) % klen];
      const int c_node = edge_to[e];
      if (prev_c >= 0) {
        adj_c[prev_c].push_back(c_node);
        ++indeg[c_node];
      }
      prev_c = c_node;
    }
  }

  std::vector<int> c_gen(static_cast<size_t>(num_c), 0);
  for (int c = 0; c < num_c; ++c) {
    int r0 = -1;
    int r1 = -1;
    for (int d : ccw_slots[c]) {
      if ((d & 1) == 0) {
        const int rk = circle_rank[edge_circle[d >> 1]];
        if (r0 < 0) {
          r0 = rk;
        } else {
          r1 = rk;
        }
      }
    }
    c_gen[c] = std::min(r0, r1) + 1;
  }

  std::vector<int> q;
  for (int c = 0; c < num_c; ++c) {
    if (indeg[c] == 0) {
      q.push_back(c);
    }
  }
  braid b;
  b.name = name;
  b.strands = num_circles;
  b.word.reserve(static_cast<size_t>(num_c));
  while (!q.empty()) {
    const int u = q.back();
    q.pop_back();
    b.word.push_back(c_sign[u] * c_gen[u]);
    for (int v : adj_c[u]) {
      if (--indeg[v] == 0) {
        q.push_back(v);
      }
    }
  }
  return simplify_braid(std::move(b));
}

} // namespace detail

/// Rational (2-bridge) knot `m / n` via even continued fraction + Vogel braiding.
/// Requires odd `m >= 3` with `gcd(m, |n|) == 1` (even `m` is a 2-component link).
/// Automatically covers all twist knots `(2k+1)/2`, `(2, m)` torus knots `m/1`,
/// and general double-twist / rational knots.
inline braid make_rational_braid(int m, int n) {
  if (m < 3 || (m % 2) == 0) {
    throw std::runtime_error(
        "make_rational_braid: numerator m must be odd >= 3");
  }
  if (std::gcd(m, std::abs(n)) != 1) {
    throw std::runtime_error(
        "make_rational_braid: m and n must be coprime");
  }
  const std::string name =
      "rational_" + std::to_string(m) + "_" + std::to_string(n);
  int q = ((n % (2 * m)) + 2 * m) % (2 * m);
  if (q > m) {
    q -= 2 * m;
  }
  if ((q % 2) != 0) {
    q = (q > 0) ? (q - m) : (q + m);
  }
  std::vector<int> cf;
  int a = m;
  int b = q;
  while (b != 0) {
    int c2 = 2 * static_cast<int>(std::llround(static_cast<double>(a) /
                                               (2.0 * static_cast<double>(b))));
    if (c2 == 0) {
      c2 = ((a > 0) == (b > 0)) ? 2 : -2;
    }
    const int r = a - c2 * b;
    cf.push_back(c2);
    a = b;
    b = r;
  }

  std::vector<detail::plat_crossing> seq;
  for (size_t idx = 0; idx < cf.size(); ++idx) {
    const int val = cf[idx];
    const int gen = (idx % 2 == 0) ? 1 : 0;
    const int sgn = ((val > 0) ? 1 : -1) * ((idx % 2 == 0) ? 1 : -1);
    for (int k = 0; k < std::abs(val); ++k) {
      seq.push_back({gen, sgn});
    }
  }
  return detail::tangle_plat_to_braid(name, 4, seq, {{0, 1}, {2, 3}},
                                      {{1, 2}, {0, 3}});
}

/// Pretzel knot or link `P(twists[0], twists[1], ..., twists[k-1])` via Vogel
/// braiding. Yields a single-component knot when all entries are odd or at
/// most one is even, and a multi-component pretzel link otherwise.
inline braid make_pretzel_braid(const std::vector<int> &twists) {
  if (twists.size() < 2) {
    throw std::runtime_error("make_pretzel_braid: need >= 2 twist bands");
  }
  const int k = static_cast<int>(twists.size());
  for (int t : twists) {
    if (t == 0) {
      throw std::runtime_error(
          "make_pretzel_braid: twist counts must be nonzero");
    }
  }
  std::string name = "P(";
  for (int i = 0; i < k; ++i) {
    if (i > 0) {
      name += ",";
    }
    name += std::to_string(twists[static_cast<size_t>(i)]);
  }
  name += ")";

  std::vector<detail::plat_crossing> seq;
  for (int i = 0; i < k; ++i) {
    const int tw = twists[static_cast<size_t>(i)];
    const int sgn = (tw > 0) ? 1 : -1;
    for (int j = 0; j < std::abs(tw); ++j) {
      seq.push_back({2 * i, sgn});
    }
  }
  std::vector<std::pair<int, int>> caps;
  caps.reserve(static_cast<size_t>(k));
  caps.emplace_back(0, 2 * k - 1);
  for (int i = 0; i + 1 < k; ++i) {
    caps.emplace_back(2 * i + 1, 2 * i + 2);
  }
  return detail::tangle_plat_to_braid(name, 2 * k, seq, caps, caps);
}

/// Convenience 3-tine pretzel knot `P(p, q, r)`.
inline braid make_pretzel_braid(int p, int q, int r) {
  return make_pretzel_braid(std::vector<int>{p, q, r});
}

/// Exact normalized Alexander polynomial `Delta(t)` of a closed braid via the
/// Reduced Burau representation `(n-1)x(n-1)` determinant over Z[t, t^-1]
/// (reconstructed via 2-prime CRT modular determinant interpolation).
/// Returns ascending polynomial coefficients `[c_0, ..., c_d]` with `c_0 != 0`
/// and `c_d > 0` (`{1}` for the unknot, `{}` if multi-component link / 0).
inline std::vector<std::int64_t> braid_alexander_polynomial(const braid &b) {
  validate_braid(b);
  if (b.word.empty()) {
    return {};
  }
  const int n = b.strands;
  const int m = n - 1;

  struct sparse_laurent {
    int min_e = 0;
    std::vector<std::int64_t> c;
    bool empty() const { return c.empty(); }
    int max_e() const { return min_e + static_cast<int>(c.size()) - 1; }
  };

  auto trim = [](sparse_laurent &p) {
    size_t i0 = 0;
    while (i0 < p.c.size() && p.c[i0] == 0) {
      ++i0;
    }
    if (i0 == p.c.size()) {
      p.c.clear();
      p.min_e = 0;
      return;
    }
    size_t i1 = p.c.size();
    while (i1 > i0 && p.c[i1 - 1] == 0) {
      --i1;
    }
    if (i0 > 0 || i1 < p.c.size()) {
      p.min_e += static_cast<int>(i0);
      p.c = std::vector<std::int64_t>(p.c.begin() + static_cast<std::ptrdiff_t>(i0),
                                      p.c.begin() + static_cast<std::ptrdiff_t>(i1));
    }
  };

  auto add_shifted = [&](sparse_laurent &dst, const sparse_laurent &src,
                         int shift, std::int64_t scale) {
    if (src.empty() || scale == 0) {
      return;
    }
    const int s_lo = src.min_e + shift;
    const int s_hi = src.max_e() + shift;
    if (dst.empty()) {
      dst.min_e = s_lo;
      dst.c.assign(src.c.size(), 0);
      for (size_t i = 0; i < src.c.size(); ++i) {
        dst.c[i] = scale * src.c[i];
      }
      trim(dst);
      return;
    }
    const int lo = std::min(dst.min_e, s_lo);
    const int hi = std::max(dst.max_e(), s_hi);
    std::vector<std::int64_t> out(static_cast<size_t>(hi - lo + 1), 0);
    for (size_t i = 0; i < dst.c.size(); ++i) {
      out[static_cast<size_t>(dst.min_e - lo + static_cast<int>(i))] += dst.c[i];
    }
    for (size_t i = 0; i < src.c.size(); ++i) {
      out[static_cast<size_t>(s_lo - lo + static_cast<int>(i))] += scale * src.c[i];
    }
    dst.min_e = lo;
    dst.c = std::move(out);
    trim(dst);
  };

  std::vector<std::vector<sparse_laurent>> M(
      static_cast<size_t>(m), std::vector<sparse_laurent>(static_cast<size_t>(m)));
  for (int i = 0; i < m; ++i) {
    M[i][i] = {0, {1}};
  }
  for (int g : b.word) {
    const int j = std::abs(g) - 1;
    const bool pos = (g > 0);
    std::vector<sparse_laurent> col(static_cast<size_t>(m));
    for (int r = 0; r < m; ++r) {
      add_shifted(col[r], M[r][j], pos ? 1 : -1, -1);
      if (j > 0) {
        add_shifted(col[r], M[r][j - 1], pos ? 1 : 0, 1);
      }
      if (j + 1 < m) {
        add_shifted(col[r], M[r][j + 1], pos ? 0 : -1, 1);
      }
    }
    for (int r = 0; r < m; ++r) {
      M[r][j] = std::move(col[r]);
    }
  }
  for (int i = 0; i < m; ++i) {
    add_shifted(M[i][i], sparse_laurent{0, {1}}, 0, -1);
  }

  int lo_d = 0;
  int hi_d = 0;
  for (int r = 0; r < m; ++r) {
    bool any = false;
    int r_lo = 0;
    int r_hi = 0;
    for (int c = 0; c < m; ++c) {
      if (!M[r][c].empty()) {
        if (!any) {
          r_lo = M[r][c].min_e;
          r_hi = M[r][c].max_e();
          any = true;
        } else {
          r_lo = std::min(r_lo, M[r][c].min_e);
          r_hi = std::max(r_hi, M[r][c].max_e());
        }
      }
    }
    lo_d += r_lo;
    hi_d += r_hi;
  }
  if (hi_d < lo_d) {
    return {};
  }
  const int n_pts = hi_d - lo_d + 1;

  auto mod_pow = [](std::int64_t base, std::int64_t exp, std::int64_t P) {
    std::int64_t res = 1;
    base %= P;
    if (base < 0) {
      base += P;
    }
    while (exp > 0) {
      if (exp & 1) {
        res = static_cast<std::int64_t>((__int128)res * base % P);
      }
      base = static_cast<std::int64_t>((__int128)base * base % P);
      exp >>= 1;
    }
    return res;
  };

  auto interp_mod = [&](std::int64_t P) -> std::vector<std::int64_t> {
    std::vector<std::int64_t> dd(static_cast<size_t>(n_pts), 0);
    std::vector<std::vector<std::int64_t>> A(
        static_cast<size_t>(m), std::vector<std::int64_t>(static_cast<size_t>(m)));
    for (int x_idx = 0; x_idx < n_pts; ++x_idx) {
      const std::int64_t x = x_idx + 1;
      const std::int64_t ix = mod_pow(x, P - 2, P);
      for (int r = 0; r < m; ++r) {
        for (int c = 0; c < m; ++c) {
          const auto &cell = M[r][c];
          std::int64_t val = 0;
          if (!cell.empty()) {
            std::int64_t pw =
                (cell.min_e >= 0) ? mod_pow(x, cell.min_e, P)
                                  : mod_pow(ix, -cell.min_e, P);
            for (std::int64_t coef : cell.c) {
              const std::int64_t cm = ((coef % P) + P) % P;
              val = (val + static_cast<std::int64_t>((__int128)cm * pw % P)) % P;
              pw = static_cast<std::int64_t>((__int128)pw * x % P);
            }
          }
          A[r][c] = val;
        }
      }
      std::int64_t det = 1;
      for (int i = 0; i < m; ++i) {
        int piv = -1;
        for (int r = i; r < m; ++r) {
          if (A[r][i] != 0) {
            piv = r;
            break;
          }
        }
        if (piv < 0) {
          det = 0;
          break;
        }
        if (piv != i) {
          std::swap(A[i], A[piv]);
          det = (det == 0) ? 0 : (P - det);
        }
        const std::int64_t pv = A[i][i];
        det = static_cast<std::int64_t>((__int128)det * pv % P);
        const std::int64_t inv_pv = mod_pow(pv, P - 2, P);
        for (int r = i + 1; r < m; ++r) {
          if (A[r][i] != 0) {
            const std::int64_t f =
                static_cast<std::int64_t>((__int128)A[r][i] * inv_pv % P);
            for (int c = i; c < m; ++c) {
              const std::int64_t sub =
                  static_cast<std::int64_t>((__int128)f * A[i][c] % P);
              A[r][c] = (A[r][c] - sub + P) % P;
            }
          }
        }
      }
      const std::int64_t shift_fac =
          (-lo_d >= 0) ? mod_pow(x, -lo_d, P) : mod_pow(ix, lo_d, P);
      dd[x_idx] = static_cast<std::int64_t>((__int128)det * shift_fac % P);
    }

    std::vector<std::int64_t> coeffs(static_cast<size_t>(n_pts), 0);
    std::vector<std::int64_t> basis(static_cast<size_t>(n_pts + 1), 0);
    basis[0] = 1;
    for (int i = 0; i < n_pts; ++i) {
      for (int j = n_pts - 1; j > i; --j) {
        const std::int64_t dx = ((j + 1) - (j - i) + P) % P;
        const std::int64_t inv_dx = mod_pow(dx, P - 2, P);
        const std::int64_t diff = (dd[j] - dd[j - 1] + P) % P;
        dd[j] = static_cast<std::int64_t>((__int128)diff * inv_dx % P);
      }
      for (int k = 0; k <= i; ++k) {
        const std::int64_t add =
            static_cast<std::int64_t>((__int128)dd[i] * basis[k] % P);
        coeffs[k] = (coeffs[k] + add) % P;
      }
      if (i + 1 < n_pts) {
        const std::int64_t xi = i + 1;
        for (int k = i + 1; k >= 1; --k) {
          const std::int64_t sub =
              static_cast<std::int64_t>((__int128)xi * basis[k] % P);
          basis[k] = (basis[k - 1] - sub + P) % P;
        }
        basis[0] = static_cast<std::int64_t>(
            (P - (__int128)xi * basis[0] % P) % P);
      }
    }
    return coeffs;
  };

  constexpr std::int64_t P1 = 998244353LL;
  constexpr std::int64_t P2 = 1004535809LL;
  const std::vector<std::int64_t> c1 = interp_mod(P1);
  const std::vector<std::int64_t> c2 = interp_mod(P2);
  const std::int64_t inv_p1_p2 = mod_pow(P1, P2 - 2, P2);
  const __int128 mod12 = static_cast<__int128>(P1) * P2;

  std::vector<std::int64_t> raw(static_cast<size_t>(n_pts));
  for (int i = 0; i < n_pts; ++i) {
    const std::int64_t k = static_cast<std::int64_t>(
        ((__int128)((c2[i] - c1[i] + P2) % P2) * inv_p1_p2) % P2);
    __int128 v = static_cast<__int128>(c1[i]) + static_cast<__int128>(P1) * k;
    if (v > mod12 / 2) {
      v -= mod12;
    }
    raw[i] = static_cast<std::int64_t>(v);
  }
  while (!raw.empty() && raw.back() == 0) {
    raw.pop_back();
  }
  if (static_cast<int>(raw.size()) < n) {
    return {};
  }
  if (n > 1) {
    std::vector<std::int64_t> q(raw.size() - static_cast<size_t>(n) + 1, 0);
    for (int i = static_cast<int>(raw.size()) - n; i >= 0; --i) {
      const std::int64_t coef = raw[static_cast<size_t>(i + n - 1)];
      q[static_cast<size_t>(i)] = coef;
      for (int j = 0; j < n; ++j) {
        raw[static_cast<size_t>(i + j)] -= coef;
      }
    }
    for (std::int64_t r : raw) {
      if (r != 0) {
        return {};
      }
    }
    raw = std::move(q);
  }
  size_t i0 = 0;
  while (i0 < raw.size() && raw[i0] == 0) {
    ++i0;
  }
  size_t i1 = raw.size();
  while (i1 > i0 && raw[i1 - 1] == 0) {
    --i1;
  }
  if (i0 == i1) {
    return {};
  }
  std::vector<std::int64_t> out(
      raw.begin() + static_cast<std::ptrdiff_t>(i0),
      raw.begin() + static_cast<std::ptrdiff_t>(i1));
  if (out.back() < 0) {
    for (std::int64_t &v : out) {
      v = -v;
    }
  }
  return out;
}

/// Knot determinant `|Delta(-1)|`.
inline std::int64_t braid_determinant(const braid &b) {
  const std::vector<std::int64_t> delta = braid_alexander_polynomial(b);
  std::int64_t s = 0;
  for (size_t i = 0; i < delta.size(); ++i) {
    s += ((i & 1) == 0 ? 1 : -1) * delta[i];
  }
  return std::abs(s);
}

/// Discrete Cromwell grid diagram / arc presentation of a closed braid:
/// orthogonal corner loops on a size x size grid where every vertical segment
/// passes OVER every horizontal segment.
struct arc_grid_diagram {
  int size = 0;
  std::vector<std::vector<std::pair<int, int>>> loops;
};

/// Convert an Artin braid closure into an exact orientation-preserving
/// Cromwell arc/grid diagram of dimension G x G (G = |word| + 2 * strands).
inline arc_grid_diagram braid_to_arc_grid_diagram(const braid &b) {
  validate_braid(b);
  const int n = b.strands;
  if (b.word.empty()) {
    throw std::runtime_error("braid_to_arc_grid_diagram: empty word");
  }

  std::vector<int> row_order(static_cast<size_t>(n));
  std::vector<int> init_row(static_cast<size_t>(n));
  std::vector<int> cur_row(static_cast<size_t>(n));
  std::vector<int> slot_path(static_cast<size_t>(n));
  for (int k = 0; k < n; ++k) {
    row_order[static_cast<size_t>(k)] = k;
    init_row[static_cast<size_t>(k)] = k;
    cur_row[static_cast<size_t>(k)] = k;
    slot_path[static_cast<size_t>(k)] = k;
  }

  std::vector<std::vector<std::pair<int, int>>> paths(static_cast<size_t>(n));
  int next_row_id = n;
  int next_col_id = 1;

  for (int g : b.word) {
    const int i = std::abs(g) - 1;
    const int r_lo = cur_row[static_cast<size_t>(i)];
    const int r_hi = cur_row[static_cast<size_t>(i + 1)];
    const int x1 = next_col_id++;
    const int p_lo = slot_path[static_cast<size_t>(i)];
    const int p_hi = slot_path[static_cast<size_t>(i + 1)];

    std::swap(slot_path[static_cast<size_t>(i)],
              slot_path[static_cast<size_t>(i + 1)]);

    if (g > 0) {
      // Lower strand p_lo steps UP & OVER upper strand p_hi at x1; p_hi stays on r_hi.
      const int r_above = next_row_id++;
      auto it_hi = std::find(row_order.begin(), row_order.end(), r_hi);
      row_order.insert(std::next(it_hi), r_above);
      paths[static_cast<size_t>(p_lo)].emplace_back(x1, r_lo);
      paths[static_cast<size_t>(p_lo)].emplace_back(x1, r_above);
      cur_row[static_cast<size_t>(i)] = r_hi;
      cur_row[static_cast<size_t>(i + 1)] = r_above;
    } else {
      // Upper strand p_hi steps DOWN & OVER lower strand p_lo at x1; p_lo stays on r_lo.
      const int r_below = next_row_id++;
      auto it_lo = std::find(row_order.begin(), row_order.end(), r_lo);
      row_order.insert(it_lo, r_below);
      paths[static_cast<size_t>(p_hi)].emplace_back(x1, r_hi);
      paths[static_cast<size_t>(p_hi)].emplace_back(x1, r_below);
      cur_row[static_cast<size_t>(i)] = r_below;
      cur_row[static_cast<size_t>(i + 1)] = r_lo;
    }
  }

  // Symmetric top/bottom braid closure.
  std::vector<int> x_right(static_cast<size_t>(n), 0);
  std::vector<int> x_left(static_cast<size_t>(n), 0);
  std::vector<int> r_wrap(static_cast<size_t>(n), 0);
  const int mid = n / 2;
  int next_left_col = 0;

  for (int k = 0; k < mid; ++k) {
    x_right[static_cast<size_t>(k)] = next_col_id++;
    r_wrap[static_cast<size_t>(k)] = next_row_id++;
    row_order.insert(row_order.begin(), r_wrap[static_cast<size_t>(k)]);
    x_left[static_cast<size_t>(k)] = --next_left_col;
  }
  for (int k = n - 1; k >= mid; --k) {
    x_right[static_cast<size_t>(k)] = next_col_id++;
    r_wrap[static_cast<size_t>(k)] = next_row_id++;
    row_order.push_back(r_wrap[static_cast<size_t>(k)]);
    x_left[static_cast<size_t>(k)] = --next_left_col;
  }

  std::vector<int> next_path(static_cast<size_t>(n), -1);
  for (int k = 0; k < n; ++k) {
    const int p_exit = slot_path[static_cast<size_t>(k)];
    auto &pk = paths[static_cast<size_t>(p_exit)];
    pk.emplace_back(x_right[static_cast<size_t>(k)],
                    cur_row[static_cast<size_t>(k)]);
    pk.emplace_back(x_right[static_cast<size_t>(k)],
                    r_wrap[static_cast<size_t>(k)]);
    pk.emplace_back(x_left[static_cast<size_t>(k)],
                    r_wrap[static_cast<size_t>(k)]);
    pk.emplace_back(x_left[static_cast<size_t>(k)],
                    init_row[static_cast<size_t>(k)]);
    next_path[static_cast<size_t>(p_exit)] = k;
  }

  // Walk cycles of next_path and rank-compress raw row/col IDs to [0, G-1].
  std::unordered_map<int, int> row_rank;
  row_rank.reserve(row_order.size());
  for (size_t idx = 0; idx < row_order.size(); ++idx) {
    row_rank[row_order[idx]] = static_cast<int>(idx);
  }

  std::vector<int> all_cols;
  all_cols.reserve(row_order.size());
  for (const auto &pk : paths) {
    for (const auto &pt : pk) {
      all_cols.push_back(pt.first);
    }
  }
  std::sort(all_cols.begin(), all_cols.end());
  all_cols.erase(std::unique(all_cols.begin(), all_cols.end()), all_cols.end());

  std::unordered_map<int, int> col_rank;
  col_rank.reserve(all_cols.size());
  for (size_t idx = 0; idx < all_cols.size(); ++idx) {
    col_rank[all_cols[idx]] = static_cast<int>(idx);
  }

  if (all_cols.size() != row_order.size()) {
    throw std::runtime_error(
        "braid_to_arc_grid_diagram: column/row count mismatch");
  }

  arc_grid_diagram gd;
  gd.size = static_cast<int>(row_order.size());
  std::vector<char> seen(static_cast<size_t>(n), 0);
  for (int start = 0; start < n; ++start) {
    if (seen[static_cast<size_t>(start)]) {
      continue;
    }
    std::vector<std::pair<int, int>> loop;
    int p = start;
    do {
      seen[static_cast<size_t>(p)] = 1;
      for (const auto &pt : paths[static_cast<size_t>(p)]) {
        loop.emplace_back(col_rank.at(pt.first), row_rank.at(pt.second));
      }
      p = next_path[static_cast<size_t>(p)];
    } while (p >= 0 && p != start && !seen[static_cast<size_t>(p)]);
    if (!loop.empty()) {
      gd.loops.push_back(std::move(loop));
    }
  }
  return gd;
}

} // namespace windychien
} // namespace gaudi

#endif
