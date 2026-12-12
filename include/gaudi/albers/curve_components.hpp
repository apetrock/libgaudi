#ifndef GAUDI_ALBERS_CURVE_COMPONENTS_HPP
#define GAUDI_ALBERS_CURVE_COMPONENTS_HPP

#include <algorithm>
#include <cmath>
#include <utility>
#include <vector>

namespace gaudi {
namespace albers {

/// General K-component closed-loop partition of a flattened vertex/edge array.
/// `offsets` holds cumulative component boundaries `{0, n_0, n_0+n_1, ..., n}`.
/// Empty `offsets` (size < 2) falls back to a single closed component `[0, n)`.
struct curve_components {
  std::vector<int> offsets;

  bool empty() const { return offsets.size() < 2; }

  int count() const {
    return (offsets.size() >= 2) ? static_cast<int>(offsets.size()) - 1 : 1;
  }

  std::pair<int, int> range(int c, int n) const {
    if (offsets.size() < 2)
      return {0, n};
    const int cc = std::clamp(c, 0, count() - 1);
    return {offsets[static_cast<size_t>(cc)],
            offsets[static_cast<size_t>(cc + 1)]};
  }

  int find_component(int i, int /*n*/) const {
    if (offsets.size() < 2)
      return 0;
    const int k = count();
    for (int c = 0; c < k; ++c) {
      if (i < offsets[static_cast<size_t>(c + 1)])
        return c;
    }
    return k - 1;
  }

  static curve_components from_n0(int n, int n0) {
    curve_components cc;
    if (n0 > 0 && n0 < n)
      cc.offsets = {0, n0, n};
    else
      cc.offsets = {0, n};
    return cc;
  }

  static curve_components from_sizes(const std::vector<int> &sizes) {
    curve_components cc;
    cc.offsets.reserve(sizes.size() + 1);
    cc.offsets.push_back(0);
    int acc = 0;
    for (int sz : sizes) {
      acc += std::max(sz, 0);
      cc.offsets.push_back(acc);
    }
    return cc;
  }

  static curve_components resolve(int n, int n0,
                                  const curve_components *comps) {
    if (comps && !comps->empty())
      return *comps;
    return from_n0(n, n0);
  }

  void build_next_prev(int n, std::vector<int> &nxt,
                       std::vector<int> &prv) const {
    nxt.resize(static_cast<size_t>(n));
    prv.resize(static_cast<size_t>(n));
    const int k = count();
    for (int c = 0; c < k; ++c) {
      const auto r = range(c, n);
      const int c0 = r.first;
      const int c1 = r.second;
      const int m = c1 - c0;
      if (m <= 0)
        continue;
      for (int idx = 0; idx < m; ++idx) {
        nxt[static_cast<size_t>(c0 + idx)] = c0 + ((idx + 1) % m);
        prv[static_cast<size_t>(c0 + idx)] = c0 + ((idx + m - 1) % m);
      }
    }
  }

  bool same_comp_skip(int i, int j, int n, int skip) const {
    if (i == j)
      return true;
    if (skip <= 0)
      return false;
    const int ci = find_component(i, n);
    const int cj = find_component(j, n);
    if (ci != cj)
      return false;
    const auto r = range(ci, n);
    const int m = r.second - r.first;
    if (m <= 0)
      return false;
    const int diff = std::abs(i - j);
    const int cyc = std::min(diff, m - diff);
    return cyc <= skip;
  }

  bool is_incident_edge(int vi, int ej, int n, int skip_extra = 0) const {
    const int ci = find_component(vi, n);
    const int cj = find_component(ej, n);
    if (ci != cj)
      return false;
    const auto r = range(ci, n);
    const int c0 = r.first;
    const int m = r.second - c0;
    if (m <= 0)
      return false;
    const int li = vi - c0;
    const int lj = ej - c0;
    for (int off = -1 - skip_extra; off <= skip_extra; ++off) {
      if (((li + off) % m + m) % m == lj)
        return true;
    }
    return false;
  }
};

} // namespace albers
} // namespace gaudi

#endif
