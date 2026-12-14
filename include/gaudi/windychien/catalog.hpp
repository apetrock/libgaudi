#ifndef GAUDI_WINDYCHIEN_CATALOG_HPP
#define GAUDI_WINDYCHIEN_CATALOG_HPP

#include "gaudi/paths.hpp"
#include "gaudi/windychien/braid.hpp"

#include <nlohmann/json.hpp>

#include <filesystem>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace gaudi {
namespace windychien {

inline std::vector<braid> load_braid_catalog(const std::string &path_name =
                                                "assets/knots/braids.json") {
  const std::filesystem::path path = gaudi::resolve_path(path_name);
  std::ifstream in(path);
  if (!in) {
    throw std::runtime_error("windychien: cannot open braid catalog '" +
                             path.string() + "'");
  }

  nlohmann::json root;
  in >> root;
  if (!root.contains("knots") || !root["knots"].is_array()) {
    throw std::runtime_error("windychien: catalog missing 'knots' array");
  }

  std::vector<braid> out;
  out.reserve(root["knots"].size());
  for (const auto &item : root["knots"]) {
    braid b;
    b.name = item.at("name").get<std::string>();
    b.strands = item.at("strands").get<int>();
    b.word = item.at("word").get<std::vector<int>>();
    validate_braid(b);
    out.push_back(std::move(b));
  }
  return out;
}

inline braid find_braid(const std::vector<braid> &catalog,
                        const std::string &name) {
  for (const braid &b : catalog) {
    if (b.name == name) {
      return b;
    }
  }
  throw std::runtime_error("windychien: braid '" + name + "' not in catalog");
}

inline braid load_braid(const std::string &name,
                        const std::string &path_name =
                            "assets/knots/braids.json") {
  return find_braid(load_braid_catalog(path_name), name);
}

namespace detail {

inline std::vector<int> parse_int_list(const std::string &s, char sep) {
  std::vector<int> out;
  std::stringstream ss(s);
  std::string tok;
  while (std::getline(ss, tok, sep)) {
    size_t b = tok.find_first_not_of(" \t");
    size_t e = tok.find_last_not_of(" \t");
    if (b == std::string::npos) {
      throw std::runtime_error("windychien: empty integer token in '" + s +
                               "'");
    }
    size_t pos = 0;
    const std::string sub = tok.substr(b, e - b + 1);
    const int val = std::stoi(sub, &pos);
    if (pos != sub.size()) {
      throw std::runtime_error("windychien: invalid integer '" + sub + "'");
    }
    out.push_back(val);
  }
  return out;
}

} // namespace detail

/// True when `a` and `b` share component count and Alexander polynomial.
inline bool braid_equivalent_invariants(const braid &a, const braid &b) {
  if (braid_component_count(a) != braid_component_count(b)) {
    return false;
  }
  return braid_alexander_polynomial(a) == braid_alexander_polynomial(b);
}

/// Return names in `catalog` sharing `(component_count, Delta(t))` with `b`.
inline std::vector<std::string>
find_equivalent_braids(const braid &b, const std::vector<braid> &catalog) {
  const int comps = braid_component_count(b);
  const std::vector<std::int64_t> delta = braid_alexander_polynomial(b);
  std::vector<std::string> matches;
  for (const braid &entry : catalog) {
    if (braid_component_count(entry) == comps &&
        braid_alexander_polynomial(entry) == delta) {
      matches.push_back(entry.name);
    }
  }
  return matches;
}

/// Group catalog entries sharing `(component_count, Delta(t))` when >= 2 share
/// the same key (useful to detect duplicates or mirror/flype pairs in catalogs).
inline std::vector<std::vector<std::string>>
find_catalog_duplicates(const std::vector<braid> &catalog) {
  using inv_key = std::pair<int, std::vector<std::int64_t>>;
  std::map<inv_key, std::vector<std::string>> groups;
  for (const braid &entry : catalog) {
    groups[{braid_component_count(entry), braid_alexander_polynomial(entry)}]
        .push_back(entry.name);
  }
  std::vector<std::vector<std::string>> dups;
  for (auto &kv : groups) {
    if (kv.second.size() >= 2) {
      dups.push_back(std::move(kv.second));
    }
  }
  return dups;
}

/// Unified knot / link parser & dispatcher. Supports string specs:
/// - `"W(strands,frames)"` / `"plain_weave"` / `"plane_weave"`
/// - `"TR(strands,count[,sign])"` / `"triangles"`
/// - `"R(strands,crossings[,seed])"` / `"random"`
/// - `"T(M,N[,sign])"` / `"torus"`
/// - `"M/N"` / `"rational"`
/// - `"P(p,q,...)"` / `"pretzel"` (both knots and multi-component links)
/// - `"B(strands: g1,g2,...)"` (explicit Artin braid word)
/// - `"bowline"` / `"bowline_8_20"`, `"bowline_6_3"`
/// - Any catalog entry in `assets/knots/braids.json` (`"K11a359"`, `"10_137"`, …).
/// When `"plain_weave"`, `"random"`, `"torus"`, `"rational"`, or `"pretzel"` is
/// passed bare without arguments, falls back to `spec.strands`, `spec.frames`,
/// and `spec.seed`.
inline braid make_knot(const knot_spec &spec,
                       const std::string &path_name =
                           "assets/knots/braids.json") {
  const std::string &s = spec.name;
  auto match_paren = [&](const std::string &prefix, std::string &inner) {
    if (s.size() > prefix.size() + 2 && s.rfind(prefix + "(", 0) == 0 &&
        s.back() == ')') {
      inner = s.substr(prefix.size() + 1, s.size() - prefix.size() - 2);
      return true;
    }
    return false;
  };

  if (knot_is_plain_weave(s))
    return make_plain_weave(spec.strands, spec.frames);
  if (s == "triangles" || s == "triangle_chain" || s == "borromean_chain")
    return make_triangle_braid(spec.strands, spec.frames, spec.sign);
  if (s == "random")
    return make_random_braid(spec.strands, spec.frames, spec.seed);
  if (s == "torus")
    return make_torus_braid(spec.strands, spec.frames, spec.sign);
  if (s == "rational") {
    if (spec.twists.size() == 2)
      return make_rational_braid(spec.twists[0], spec.twists[1]);
    return make_rational_braid(spec.strands, spec.frames);
  }
  if (s == "pretzel") {
    if (!spec.twists.empty())
      return make_pretzel_braid(spec.twists);
    return make_pretzel_braid(spec.strands, spec.frames,
                              static_cast<int>(spec.seed));
  }
  if (s == "braid") {
    braid b{"braid", spec.strands, spec.word, {}};
    validate_braid(b);
    return b;
  }

  std::string inner;
  if (match_paren("W", inner) || match_paren("weave", inner)) {
    const std::vector<int> args = detail::parse_int_list(inner, ',');
    if (args.size() != 2)
      throw std::runtime_error("make_knot: expected W(strands,frames)");
    return make_plain_weave(args[0], args[1]);
  }
  if (match_paren("TR", inner) || match_paren("triangles", inner)) {
    const std::vector<int> args = detail::parse_int_list(inner, ',');
    if (args.size() != 2 && args.size() != 3)
      throw std::runtime_error(
          "make_knot: expected TR(strands,count[,sign])");
    return make_triangle_braid(args[0], args[1],
                               args.size() == 3 ? args[2] : spec.sign);
  }
  if (match_paren("R", inner) || match_paren("random", inner)) {
    const std::vector<int> args = detail::parse_int_list(inner, ',');
    if (args.size() != 2 && args.size() != 3)
      throw std::runtime_error(
          "make_knot: expected R(strands,crossings[,seed])");
    const std::uint32_t seed =
        (args.size() == 3) ? static_cast<std::uint32_t>(args[2]) : spec.seed;
    return make_random_braid(args[0], args[1], seed);
  }
  if (match_paren("T", inner) || match_paren("torus", inner)) {
    const std::vector<int> args = detail::parse_int_list(inner, ',');
    if (args.size() != 2 && args.size() != 3)
      throw std::runtime_error("make_knot: expected T(M,N[,sign])");
    return make_torus_braid(args[0], args[1], args.size() == 3 ? args[2] : 1);
  }
  if (match_paren("P", inner) || match_paren("pretzel", inner)) {
    return make_pretzel_braid(detail::parse_int_list(inner, ','));
  }
  if (match_paren("B", inner) || match_paren("braid", inner)) {
    const size_t colon = inner.find(':');
    if (colon == std::string::npos)
      throw std::runtime_error("make_knot: expected B(strands: g1,g2,...)");
    const int k = std::stoi(inner.substr(0, colon));
    braid b{s, k, detail::parse_int_list(inner.substr(colon + 1), ','), {}};
    validate_braid(b);
    return b;
  }
  if (s.find('/') != std::string::npos) {
    const std::vector<int> args = detail::parse_int_list(s, '/');
    if (args.size() != 2) {
      throw std::runtime_error("make_knot: expected M/N, got '" + s + "'");
    }
    return make_rational_braid(args[0], args[1]);
  }
  if (s == "bowline" || s == "bowline_8_20")
    return braid{"bowline", 3, {-1, -1, -1, 2, 1, 1, 1, 2}};
  if (s == "bowline_6_3")
    return braid{"bowline_6_3", 3, {-1, 2, 2, -1, -1, 2}};
  return load_braid(s, path_name);
}

inline braid make_knot(const std::string &spec,
                       const std::string &path_name =
                           "assets/knots/braids.json") {
  return make_knot(knot_spec{.name = spec}, path_name);
}

} // namespace windychien
} // namespace gaudi

#endif
