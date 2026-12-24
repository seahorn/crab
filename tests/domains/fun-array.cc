// Tests for the fun_array domain on whole programs: each test builds a CFG
// and runs the Crab fixpoint on it. Single operations are tested in
// unittests-fun-array.cc.
//
// The loops are Fig. 2 (initialization) and Fig. 3 (partial
// initialization) of P. Cousot, R. Cousot, F. Logozzo, "A Parametric
// Segmentation Functor for Fully Automatic and Scalable Array Content
// Analysis", POPL 2011. Segmentations here have no array length: the
// paper's last bound ({A.Length}) becomes the implicit +oo end.
//
// Nothing is printed to standard output unless --print-invariants is given:
// the Boost.Test log goes to stderr (tests/run_tests.sh diffs stdout against
// a golden file) and ctest checks the exit code.
#define BOOST_TEST_MODULE fun_array_fixpoint
#define BOOST_TEST_ALTERNATIVE_INIT_API
#define BOOST_TEST_NO_MAIN
#include <boost/test/included/unit_test.hpp>

#include "../crab_lang.hpp"
#include <crab/analysis/fwd_analyzer.hpp>
#include <crab/domains/fun_array.hpp>
#include <crab/domains/flat_boolean_domain.hpp>
#include <crab/domains/fun_array/affine_equivalent_expressions.hpp>
#include <crab/domains/split_dbm.hpp>
#include <crab/support/os.hpp>

#include <algorithm>
#include <initializer_list>
#include <iterator>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <vector>

using namespace crab::cfg;
using namespace crab::cfg_impl;
using namespace crab::domains;
using namespace ikos;

namespace {
using scalar_t = split_dbm_domain<z_number, varname_t>;
using dom_t    = fun_array<scalar_t>;
using seg_t    = dom_t::segmentation_t;
using bound_t  = seg_t::bound_t;
using expr_t   = dom_t::expression_t;
using var_t    = dom_t::variable_t;
using lin_t    = dom_t::linear_expression_t;
using cst_t    = dom_t::linear_constraint_t;

// The bound of an index also gets the expressions the index is defined as
using affine_dom_t =
    fun_array<scalar_t, bound_t, seg_t::value_t, FunArrayDefaultParams,
              fun_array_impl::affine_equivalent_expressions<expr_t, scalar_t>>;

// Set by --print-invariants
bool print_invariants = false;

template <class Dom> void print(const std::string &name, const Dom &d) {
  if (print_invariants) {
    crab::outs() << name << " = " << d << "\n";
  }
}

lin_t k(int x) { return lin_t(z_number(x)); }

bound_t B(std::initializer_list<lin_t> es) {
  bound_t res;
  for (auto const &e : es) {
    res.add(*expr_t::make(e));
  }
  return res;
}

bool same_bound(const bound_t &x, const bound_t &y) {
  return x <= y && y <= x;
}

// The bounds and ? marks of s are bounds and maybe_empty
void check_bounds(const seg_t &s, const std::vector<bound_t> &bounds,
                  const std::vector<bool> &maybe_empty) {
  BOOST_TEST_REQUIRE(!s.is_bottom());
  BOOST_TEST_REQUIRE(s.size() == bounds.size());
  for (std::size_t n = 0; n < bounds.size(); ++n) {
    BOOST_TEST(same_bound(s.bound(n), bounds[n]), "bound " << n);
    BOOST_TEST(s.maybe_empty(n) == maybe_empty[n], "? after bound " << n);
  }
}

// x := A[idx] in a copy of d, with the constraints csts on idx, entails
// x == val
bool loads(const dom_t &d, const var_t &x, const var_t &A, const var_t &idx,
           std::vector<cst_t> csts, int val) {
  dom_t t(d);
  for (auto const &c : csts) {
    t += c;
  }
  t.array_load(x, A, k(1), idx);
  return t.entails(cst_t(lin_t(x) - val, cst_t::EQUALITY));
}

// x := A[i] with elements of size bytes in a copy of d, with the
// constraints csts, entails x == val
bool loads_bytes(const dom_t &d, const var_t &x, const var_t &A, int size,
                 const lin_t &i, std::vector<cst_t> csts, int val) {
  dom_t t(d);
  for (auto const &c : csts) {
    t += c;
  }
  t.array_load(x, A, k(size), i);
  return t.entails(cst_t(lin_t(x) - val, cst_t::EQUALITY));
}

struct fixture {
  variable_factory_t vfac;
  var_t A, C, i, j, n, t, x, idx;
  fixture()
      : A(vfac["A"], crab::ARR_INT_TYPE, 8), C(vfac["C"], crab::ARR_INT_TYPE, 8),
        i(vfac["i"], crab::INT_TYPE, 8), j(vfac["j"], crab::INT_TYPE, 8),
        n(vfac["n"], crab::INT_TYPE, 8), t(vfac["t"], crab::INT_TYPE, 8),
        x(vfac["x"], crab::INT_TYPE, 8), idx(vfac["idx"], crab::INT_TYPE, 8) {}

  // The invariants of each block: "b" at its entry, "b.post" at its exit
  template <class Dom = dom_t>
  std::map<std::string, Dom> analyze(z_cfg_t &cfg) {
    if (print_invariants) {
      crab::outs() << cfg << "\n";
    }
    using analyzer_t = crab::analyzer::intra_fwd_analyzer<z_cfg_ref_t, Dom>;
    z_cfg_ref_t cfg_ref(cfg);
    crab::fixpoint_parameters params;
    analyzer_t a(cfg_ref, Dom(), nullptr, params);
    typename analyzer_t::assumption_map_t assumptions;
    a.run(cfg.entry(), Dom(), assumptions);
    std::map<std::string, Dom> res;
    for (auto const &bb : cfg) {
      res.emplace(bb.label(), a.get_pre(bb.label()));
      res.emplace(bb.label() + ".post", a.get_post(bb.label()));
    }
    return res;
  }
};
} // namespace

BOOST_FIXTURE_TEST_SUITE(paper_figures, fixture)

// Fig. 2:  i := 0; while (i < n) { A[i] := 0; i := i + 1; }
// At the exit A is {0} 0 {i}? T, so A[k] == 0 for every 0 <= k < n.
BOOST_AUTO_TEST_CASE(fig2_initialization) {
  auto cfg = std::make_unique<z_cfg_t>("entry", "exit");
  BB(cfg, entry);
  BB(cfg, head);
  BB(cfg, body);
  BB(cfg, exit);
  entry >> head;
  head >> body;
  body >> head;
  head >> exit;
  entry.assign(i, 0);
  body.assume(lin_t(i) <= lin_t(n) - 1);
  body.array_store(A, i, 0, 1);
  body.add(i, i, 1);
  exit.assume(lin_t(i) >= lin_t(n));

  auto inv = analyze(*cfg);
  print("fig 2 head", inv.at("head"));
  print("fig 2 exit", inv.at("exit.post"));

  check_bounds(inv.at("head").segmentation_of(A), {B({k(0)}), B({i})},
               {false, true});
  const dom_t &out = inv.at("exit.post");
  check_bounds(out.segmentation_of(A), {B({k(0)}), B({i})}, {false, true});
  BOOST_TEST(loads(out, x, A, idx,
                   {cst_t(-lin_t(idx), cst_t::INEQUALITY),
                    cst_t(lin_t(idx) - n + 1, cst_t::INEQUALITY)},
                   0));
  // nothing is known at or after i
  BOOST_TEST(!loads(out, x, A, idx,
                    {cst_t(lin_t(i) - idx, cst_t::INEQUALITY)}, 0));
}

// Fig. 3:  i := 0; j := 0;
//          while (i < n) { t := A[i]; if (*) { C[j] := 1; j := j + 1; }
//                          i := i + 1; }
// At the exit C is {0} 1 {j}? T, so C[k] == 1 for every 0 <= k < j.
BOOST_AUTO_TEST_CASE(fig3_partial_initialization) {
  auto cfg = std::make_unique<z_cfg_t>("entry", "exit");
  BB(cfg, entry);
  BB(cfg, head);
  BB(cfg, body);
  BB(cfg, then_);
  BB(cfg, else_);
  BB(cfg, inc);
  BB(cfg, exit);
  entry >> head;
  head >> body;
  body >> then_;
  body >> else_;
  then_ >> inc;
  else_ >> inc;
  inc >> head;
  head >> exit;
  entry.assign(i, 0);
  entry.assign(j, 0);
  body.assume(lin_t(i) <= lin_t(n) - 1);
  body.array_load(t, A, i, 1);
  then_.array_store(C, j, 1, 1);
  then_.add(j, j, 1);
  inc.add(i, i, 1);
  exit.assume(lin_t(i) >= lin_t(n));

  auto inv = analyze(*cfg);
  print("fig 3 head", inv.at("head"));
  print("fig 3 exit", inv.at("exit.post"));

  const dom_t &out = inv.at("exit.post");
  check_bounds(out.segmentation_of(C), {B({k(0)}), B({j})}, {false, true});
  BOOST_TEST(loads(out, x, C, idx,
                   {cst_t(-lin_t(idx), cst_t::INEQUALITY),
                    cst_t(lin_t(idx) - j + 1, cst_t::INEQUALITY)},
                   1));
}

// Fig. 4, which initializes the array backwards from its length:
//   [A[n] := 7;] i := n; while (0 < i) { i := i - 1; A[i] := 0; }
// with n either unknown and non-negative or 10. The state at the exit.
dom_t backward_initialization(fixture &f, bool constant_n, bool bound_at_n,
                              const std::string &name) {
  auto cfg = std::make_unique<z_cfg_t>("entry", "exit");
  BB(cfg, entry);
  BB(cfg, head);
  BB(cfg, body);
  BB(cfg, exit);
  entry >> head;
  head >> body;
  body >> head;
  head >> exit;
  if (constant_n) {
    entry.assign(f.n, 10);
  } else {
    entry.assume(lin_t(f.n) >= 0);
  }
  if (bound_at_n) {
    entry.array_store(f.A, f.n, 7, 1);
  }
  entry.assign(f.i, f.n);
  body.assume(lin_t(f.i) >= 1);
  body.sub(f.i, f.i, 1);
  body.array_store(f.A, f.i, 0, 1);
  exit.assume(lin_t(f.i) <= 0);

  auto inv = f.analyze(*cfg);
  print(name + " head", inv.at("head"));
  print(name + " exit", inv.at("exit.post"));
  return inv.at("exit.post");
}

// Without a length, nothing records n before the loop: the entry is
// {0} T, and no join creates a bound that neither input has. Nothing is
// known about A at the exit, even with n == 10.
BOOST_AUTO_TEST_CASE(fig4_without_bound_at_start) {
  for (bool constant_n : {false, true}) {
    dom_t out = backward_initialization(*this, constant_n, false,
                                        "fig 4 without bound");
    BOOST_TEST(!loads(out, x, A, idx,
                      {cst_t(-lin_t(idx), cst_t::INEQUALITY),
                       cst_t(lin_t(idx) - n + 1, cst_t::INEQUALITY)},
                      0),
               "constant n: " << constant_n);
  }
}

// A[n] := 7 gives the bound {n} that the paper's length would: at the exit
// A is {0 i} 0 {n}? 7 {n+1} T, so A[k] == 0 for every 0 <= k < n.
BOOST_AUTO_TEST_CASE(fig4_with_bound_at_start) {
  for (bool constant_n : {false, true}) {
    dom_t out = backward_initialization(*this, constant_n, true,
                                        "fig 4 with bound");
    BOOST_TEST(loads(out, x, A, idx,
                     {cst_t(-lin_t(idx), cst_t::INEQUALITY),
                      cst_t(lin_t(idx) - n + 1, cst_t::INEQUALITY)},
                     0),
               "constant n: " << constant_n);
    BOOST_TEST(loads(out, x, A, n, {}, 7), "constant n: " << constant_n);
  }
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_FIXTURE_TEST_SUITE(byte_offsets, fixture)

// Fig. 2 with 4-byte elements:
//   i := 0; while (i < n) { A[i] := 0 (4 bytes); i := i + 4; }
// At the exit A is {0} 0 {i}? T, so A[4*q] == 0 for every 0 <= 4*q < i:
// e.g., with n >= 8, A[0] and A[4].
BOOST_AUTO_TEST_CASE(initialization_every_4_bytes) {
  auto cfg = std::make_unique<z_cfg_t>("entry", "exit");
  BB(cfg, entry);
  BB(cfg, head);
  BB(cfg, body);
  BB(cfg, exit);
  entry >> head;
  head >> body;
  body >> head;
  head >> exit;
  entry.assign(i, 0);
  body.assume(lin_t(i) <= lin_t(n) - 1);
  body.array_store(A, i, 0, 4);
  body.add(i, i, 4);
  exit.assume(lin_t(i) >= lin_t(n));

  auto inv = analyze(*cfg);
  print("every 4 bytes head", inv.at("head"));
  print("every 4 bytes exit", inv.at("exit.post"));

  check_bounds(inv.at("head").segmentation_of(A), {B({k(0)}), B({i})},
               {false, true});
  const dom_t &out = inv.at("exit.post");
  cst_t n_ge_8(-lin_t(n) + 8, cst_t::INEQUALITY);
  BOOST_TEST(loads_bytes(out, x, A, 4, k(0), {n_ge_8}, 0));
  BOOST_TEST(loads_bytes(out, x, A, 4, k(4), {n_ge_8}, 0));
  // nothing is known at or after i
  BOOST_TEST(!loads_bytes(out, x, A, 4, lin_t(i), {}, 0));
}

// The same with 8-byte elements, stored up to a constant end:
//   i := 0; while (i < 64) { A[i] := 1 (8 bytes); i := i + 8; }
// At the exit A is {0} 1 {i} T with i in [64, 71] (zones do not know that i
// is a multiple of 8): the 8 elements are 1.
BOOST_AUTO_TEST_CASE(initialization_every_8_bytes) {
  auto cfg = std::make_unique<z_cfg_t>("entry", "exit");
  BB(cfg, entry);
  BB(cfg, head);
  BB(cfg, body);
  BB(cfg, exit);
  entry >> head;
  head >> body;
  body >> head;
  head >> exit;
  entry.assign(i, 0);
  body.assume(lin_t(i) <= 63);
  body.array_store(A, i, 1, 8);
  body.add(i, i, 8);
  exit.assume(lin_t(i) >= 64);

  auto inv = analyze(*cfg);
  print("every 8 bytes head", inv.at("head"));
  print("every 8 bytes exit", inv.at("exit.post"));

  const dom_t &out = inv.at("exit.post");
  check_bounds(out.segmentation_of(A), {B({k(0)}), B({i})}, {false, false});
  lin_t q8(z_number(8), idx);
  BOOST_TEST(loads_bytes(out, x, A, 8, q8,
                         {cst_t(-lin_t(idx), cst_t::INEQUALITY),
                          cst_t(lin_t(idx) - 7, cst_t::INEQUALITY)},
                         1));
  BOOST_TEST(!loads_bytes(out, x, A, 8, k(64), {}, 1));
}

// 8-byte elements written every 4 bytes overlap: the store at 4 overwrites
// the upper half of the element at 0, which is then neither 1 nor unchanged.
//   i := 0; while (i < 64) { A[i] := 1 (8 bytes); i := i + 4; }
// The index of the second iteration is not proved a multiple of 8, so the
// array is forgotten: nothing is known about A[0] at the exit.
BOOST_AUTO_TEST_CASE(overlapping_stores_forget) {
  auto cfg = std::make_unique<z_cfg_t>("entry", "exit");
  BB(cfg, entry);
  BB(cfg, head);
  BB(cfg, body);
  BB(cfg, exit);
  entry >> head;
  head >> body;
  body >> head;
  head >> exit;
  entry.assign(i, 0);
  body.assume(lin_t(i) <= 63);
  body.array_store(A, i, 1, 8);
  body.add(i, i, 4);
  exit.assume(lin_t(i) >= 64);

  auto inv = analyze(*cfg);
  print("overlapping stores exit", inv.at("exit.post"));

  BOOST_TEST(!loads_bytes(inv.at("exit.post"), x, A, 8, k(0), {}, 1));
}

// A pointer bumped by the element size, over a buffer of 64 bytes that the
// index addresses from 0:
//   p := -64; while (p < 0) { A[p+64] := 0 (8 bytes); p := p + 8; }
// At the head A is {0} 0 {p+64}? T; at the exit p >= 0 proves the first
// segment not empty: {0} 0 {p+64} T, and the 8 elements are 0.
BOOST_AUTO_TEST_CASE(pointer_bump_initialization) {
  auto cfg = std::make_unique<z_cfg_t>("entry", "exit");
  BB(cfg, entry);
  BB(cfg, head);
  BB(cfg, body);
  BB(cfg, exit);
  entry >> head;
  head >> body;
  body >> head;
  head >> exit;
  var_t p(vfac["p"], crab::INT_TYPE, 32);
  entry.assign(p, -64);
  body.assume(lin_t(p) <= -1);
  body.array_store(A, lin_t(p) + 64, 0, 8);
  body.add(p, p, 8);
  exit.assume(lin_t(p) >= 0);

  auto inv = analyze<dom_t>(*cfg);
  print("pointer bump head", inv.at("head"));
  print("pointer bump exit", inv.at("exit.post"));

  check_bounds(inv.at("head").segmentation_of(A),
               {B({k(0)}), B({lin_t(p) + 64})}, {false, true});
  const dom_t &out = inv.at("exit.post");
  check_bounds(out.segmentation_of(A), {B({k(0)}), B({lin_t(p) + 64})},
               {false, false});

  // x := A[8*q] for every 0 <= q <= 7
  var_t q(vfac["q"], crab::INT_TYPE, 32);
  dom_t t(out);
  t += cst_t(-lin_t(q), cst_t::INEQUALITY);
  t += cst_t(lin_t(q) - 7, cst_t::INEQUALITY);
  t.array_load(x, A, k(8), lin_t(z_number(8), q));
  BOOST_TEST(t.entails(cst_t(lin_t(x), cst_t::EQUALITY)));
}

// A counter scaled into a byte offset at every iteration:
//   r2 := 0;
//   while (r2 < 8) { r4 := r2; r4 := r4 << 3; p := r4;
//                    A[p] := 0 (8 bytes); r2 := r2 + 1; }
// Zones do not know p == 8*r2, and p is reassigned at every iteration. With
// affine equivalents the store's bound is {p 8*r2}, which keeps 8*r2: at
// the exit A is {0} 0 {8*r2} T with r2 == 8, and the 8 elements are 0.
BOOST_AUTO_TEST_CASE(scaled_counter_initialization) {
  auto cfg = std::make_unique<z_cfg_t>("entry", "exit");
  BB(cfg, entry);
  BB(cfg, head);
  BB(cfg, body);
  BB(cfg, exit);
  entry >> head;
  head >> body;
  body >> head;
  head >> exit;
  var_t r2(vfac["r2"], crab::INT_TYPE, 64), r4(vfac["r4"], crab::INT_TYPE, 64),
      p(vfac["p"], crab::INT_TYPE, 64), q(vfac["q"], crab::INT_TYPE, 64);
  entry.assign(r2, 0);
  body.assume(lin_t(r2) <= 7);
  body.assign(r4, r2);
  body.shl(r4, r4, 3);
  body.assign(p, r4);
  body.array_store(A, p, 0, 8);
  body.add(r2, r2, 1);
  exit.assume(lin_t(r2) >= 8);

  // x := A[8*q] for every 0 <= q <= 7
  auto loads_zero = [&](auto t) {
    t += cst_t(-lin_t(q), cst_t::INEQUALITY);
    t += cst_t(lin_t(q) - 7, cst_t::INEQUALITY);
    t.array_load(x, A, k(8), lin_t(z_number(8), q));
    return t.entails(cst_t(lin_t(x), cst_t::EQUALITY));
  };

  auto inv = analyze<affine_dom_t>(*cfg);
  print("scaled counter head", inv.at("head"));
  print("scaled counter exit", inv.at("exit.post"));
  const affine_dom_t &out = inv.at("exit.post");
  auto seg = out.segmentation_of(A);
  BOOST_TEST_REQUIRE(seg.size() == 2);
  BOOST_TEST(seg.bound(1).contains(*expr_t::make(lin_t(z_number(8), r2))));
  BOOST_TEST(loads_zero(out));

  // without the equivalents, the cut's only expression p is lost
  auto plain = analyze<dom_t>(*cfg);
  print("scaled counter exit, no equivalents", plain.at("exit.post"));
  BOOST_TEST(!loads_zero(plain.at("exit.post")));
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_FIXTURE_TEST_SUITE(index_relations, fixture)

// i := 0; while (i < n) { t := i + 2; A[i] := t; i := i + 1; }
// (CrabIR stores only a number or a variable, hence t.)
// At the exit A is {0} A==$j+2 {i}? T: every element is its own index plus
// 2, so A[k] == k + 2 for every 0 <= k < n.
BOOST_AUTO_TEST_CASE(index_plus_constant_initialization) {
  auto cfg = std::make_unique<z_cfg_t>("entry", "exit");
  BB(cfg, entry);
  BB(cfg, head);
  BB(cfg, body);
  BB(cfg, exit);
  entry >> head;
  head >> body;
  body >> head;
  head >> exit;
  entry.assign(i, 0);
  body.assume(lin_t(i) <= lin_t(n) - 1);
  body.add(t, i, 2);
  body.array_store(A, i, t, 1);
  body.add(i, i, 1);
  exit.assume(lin_t(i) >= lin_t(n));

  auto inv = analyze(*cfg);
  print("index + 2 head", inv.at("head"));
  print("index + 2 exit", inv.at("exit.post"));

  const dom_t &out = inv.at("exit.post");
  check_bounds(out.segmentation_of(A), {B({k(0)}), B({i})}, {false, true});

  // x := A[idx] with 0 <= idx < n gives x == idx + 2
  dom_t t(out);
  t += cst_t(-lin_t(idx), cst_t::INEQUALITY);
  t += cst_t(lin_t(idx) - n + 1, cst_t::INEQUALITY);
  t.array_load(x, A, k(1), idx);
  print("index + 2: x := A[idx], 0 <= idx < n", t);
  BOOST_TEST(t.entails(cst_t(lin_t(x) - idx - 2, cst_t::EQUALITY)));

  // nothing is known at or after i
  dom_t u(out);
  u += cst_t(lin_t(i) - idx, cst_t::INEQUALITY);
  u.array_load(x, A, k(1), idx);
  BOOST_TEST(!u.entails(cst_t(lin_t(x) - idx - 2, cst_t::EQUALITY)));
}

// m := A[0]; i := 1;
// while (i < n) { t := A[i]; if (t > m) m := t; i := i + 1; }
// At the exit every A[k], 0 <= k < n, is at most m: A is {0} A<=m {i}? T.
BOOST_AUTO_TEST_CASE(array_max) {
  var_t m(vfac["m"], crab::INT_TYPE, 8);
  auto cfg = std::make_unique<z_cfg_t>("entry", "exit");
  BB(cfg, entry);
  BB(cfg, head);
  BB(cfg, body);
  BB(cfg, then_);
  BB(cfg, else_);
  BB(cfg, inc);
  BB(cfg, exit);
  entry >> head;
  head >> body;
  body >> then_;
  body >> else_;
  then_ >> inc;
  else_ >> inc;
  inc >> head;
  head >> exit;
  entry.assume(lin_t(n) >= 1);
  entry.array_load(m, A, 0, 1);
  entry.assign(i, 1);
  body.assume(lin_t(i) <= lin_t(n) - 1);
  body.array_load(t, A, i, 1);
  then_.assume(lin_t(t) >= lin_t(m) + 1);
  then_.assign(m, t);
  else_.assume(lin_t(t) <= lin_t(m));
  inc.add(i, i, 1);
  exit.assume(lin_t(i) >= lin_t(n));

  auto inv = analyze(*cfg);
  print("max head", inv.at("head"));
  print("max exit", inv.at("exit.post"));

  // x := A[idx] with 0 <= idx < n gives x <= m
  dom_t r(inv.at("exit.post"));
  r += cst_t(-lin_t(idx), cst_t::INEQUALITY);
  r += cst_t(lin_t(idx) - n + 1, cst_t::INEQUALITY);
  r.array_load(x, A, k(1), idx);
  print("max: x := A[idx], 0 <= idx < n", r);
  BOOST_TEST(r.entails(cst_t(lin_t(x) - m, cst_t::INEQUALITY)));
}

// i := 0;
// while (i < n) { t := A[i]; if (t < 0) A[i] := 0; i := i + 1; }
// At the exit every A[k], 0 <= k < n, is non-negative: the guard t >= 0
// reaches the segment holding A == t in the else branch.
BOOST_AUTO_TEST_CASE(clamp_negative_elements) {
  auto cfg = std::make_unique<z_cfg_t>("entry", "exit");
  BB(cfg, entry);
  BB(cfg, head);
  BB(cfg, body);
  BB(cfg, then_);
  BB(cfg, else_);
  BB(cfg, inc);
  BB(cfg, exit);
  entry >> head;
  head >> body;
  body >> then_;
  body >> else_;
  then_ >> inc;
  else_ >> inc;
  inc >> head;
  head >> exit;
  entry.assign(i, 0);
  body.assume(lin_t(i) <= lin_t(n) - 1);
  body.array_load(t, A, i, 1);
  then_.assume(lin_t(t) <= -1);
  then_.array_store(A, i, 0, 1);
  else_.assume(lin_t(t) >= 0);
  inc.add(i, i, 1);
  exit.assume(lin_t(i) >= lin_t(n));

  auto inv = analyze(*cfg);
  print("clamp head", inv.at("head"));
  print("clamp exit", inv.at("exit.post"));

  // x := A[idx] with 0 <= idx < n gives x >= 0
  dom_t r(inv.at("exit.post"));
  r += cst_t(-lin_t(idx), cst_t::INEQUALITY);
  r += cst_t(lin_t(idx) - n + 1, cst_t::INEQUALITY);
  r.array_load(x, A, k(1), idx);
  BOOST_TEST(r.entails(cst_t(-lin_t(x), cst_t::INEQUALITY)));
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_FIXTURE_TEST_SUITE(array_groups, fixture)

// i := 0; while (i < n) { t := B[i]; A[i] := t; i := i + 1; }
// The store relates A and B, so they share a segmentation, and at the exit
// it is {0} A==B {i}? T: A[k] == B[k] for every 0 <= k < n.
BOOST_AUTO_TEST_CASE(copy_loop) {
  var_t Bs(vfac["B"], crab::ARR_INT_TYPE, 8);
  var_t y(vfac["y"], crab::INT_TYPE, 8);
  auto cfg = std::make_unique<z_cfg_t>("entry", "exit");
  BB(cfg, entry);
  BB(cfg, head);
  BB(cfg, body);
  BB(cfg, exit);
  entry >> head;
  head >> body;
  body >> head;
  head >> exit;
  entry.assign(i, 0);
  body.assume(lin_t(i) <= lin_t(n) - 1);
  body.array_load(t, Bs, i, 1);
  body.array_store(A, i, t, 1);
  body.add(i, i, 1);
  exit.assume(lin_t(i) >= lin_t(n));

  auto inv = analyze(*cfg);
  print("copy head", inv.at("head"));
  print("copy exit", inv.at("exit.post"));

  const dom_t &out = inv.at("exit.post");
  BOOST_TEST(out.same_group(A, Bs));
  check_bounds(out.segmentation_of(A), {B({k(0)}), B({i})}, {false, true});

  // x := A[idx]; y := B[idx] with 0 <= idx < n gives x == y
  dom_t r(out);
  r += cst_t(-lin_t(idx), cst_t::INEQUALITY);
  r += cst_t(lin_t(idx) - n + 1, cst_t::INEQUALITY);
  r.array_load(x, A, k(1), idx);
  r.array_load(y, Bs, k(1), idx);
  print("copy: x := A[idx]; y := B[idx], 0 <= idx < n", r);
  BOOST_TEST(r.entails(cst_t(lin_t(x) - y, cst_t::EQUALITY)));

  // nothing is known at or after i
  dom_t u(out);
  u += cst_t(lin_t(i) - idx, cst_t::INEQUALITY);
  u.array_load(x, A, k(1), idx);
  u.array_load(y, Bs, k(1), idx);
  BOOST_TEST(!u.entails(cst_t(lin_t(x) - y, cst_t::EQUALITY)));
}

// lo := m - 1; hi := m + 1; i := 0;
// while (i < n) {
//   t := C[i];
//   if (t < m) A[i] := t; else A[i] := lo;   // A[i] = min(C[i], m - 1)
//   if (t > m) B[i] := t; else B[i] := hi;   // B[i] = max(C[i], m + 1)
//   i := i + 1;
// }
// Every element of A is less than every element of B. A segment value has
// one quantified index, so this is not stored as such; it follows from
// A[j] < m and B[j] > m on [0, i): x := A[k1] and y := B[k2] give x < y for
// any 0 <= k1, k2 < n.
//
// In the first iteration the else branch stores A[i] := lo while A is still
// alone in its group, so neither lo nor the segment value mentions m; the
// store still imports lo == m - 1 because the scalar state relates m to the
// stored element (zone_segment_values::store).
BOOST_AUTO_TEST_CASE(all_of_a_below_all_of_b) {
  var_t Bs(vfac["B"], crab::ARR_INT_TYPE, 8);
  var_t Cs(vfac["C"], crab::ARR_INT_TYPE, 8);
  var_t m(vfac["m"], crab::INT_TYPE, 8), lo(vfac["lo"], crab::INT_TYPE, 8),
      hi(vfac["hi"], crab::INT_TYPE, 8), y(vfac["y"], crab::INT_TYPE, 8),
      k1(vfac["k1"], crab::INT_TYPE, 8), k2(vfac["k2"], crab::INT_TYPE, 8);
  auto cfg = std::make_unique<z_cfg_t>("entry", "exit");
  BB(cfg, entry);
  BB(cfg, head);
  BB(cfg, body);
  BB(cfg, a_then);
  BB(cfg, a_else);
  BB(cfg, b_test);
  BB(cfg, b_then);
  BB(cfg, b_else);
  BB(cfg, inc);
  BB(cfg, exit);
  entry >> head;
  head >> body;
  body >> a_then;
  body >> a_else;
  a_then >> b_test;
  a_else >> b_test;
  b_test >> b_then;
  b_test >> b_else;
  b_then >> inc;
  b_else >> inc;
  inc >> head;
  head >> exit;
  entry.sub(lo, m, 1);
  entry.add(hi, m, 1);
  entry.assign(i, 0);
  body.assume(lin_t(i) <= lin_t(n) - 1);
  body.array_load(t, Cs, i, 1);
  a_then.assume(lin_t(t) <= lin_t(m) - 1);
  a_then.array_store(A, i, t, 1);
  a_else.assume(lin_t(t) >= lin_t(m));
  a_else.array_store(A, i, lo, 1);
  b_then.assume(lin_t(t) >= lin_t(m) + 1);
  b_then.array_store(Bs, i, t, 1);
  b_else.assume(lin_t(t) <= lin_t(m));
  b_else.array_store(Bs, i, hi, 1);
  inc.add(i, i, 1);
  exit.assume(lin_t(i) >= lin_t(n));

  auto inv = analyze(*cfg);
  print("A < B head", inv.at("head"));
  print("A < B exit", inv.at("exit.post"));

  dom_t r(inv.at("exit.post"));
  r += cst_t(-lin_t(k1), cst_t::INEQUALITY);
  r += cst_t(lin_t(k1) - n + 1, cst_t::INEQUALITY);
  r += cst_t(-lin_t(k2), cst_t::INEQUALITY);
  r += cst_t(lin_t(k2) - n + 1, cst_t::INEQUALITY);
  r.array_load(x, A, k(1), k1);
  r.array_load(y, Bs, k(1), k2);
  print("A < B: x := A[k1]; y := B[k2], 0 <= k1, k2 < n", r);
  BOOST_TEST(r.entails(cst_t(lin_t(x) - y + 1, cst_t::INEQUALITY)));
}

BOOST_AUTO_TEST_SUITE_END()

namespace {
// A value domain written by a client, without changes to fun_array: the
// zones of zone_segment_values plus, per array, whether every element of the
// segment has been written. A group holds several arrays, so the flag is the
// set of arrays initialized in the segment; top is the empty set.
template <class ScalarDom>
class init_flag_values final
    : public fun_array_impl::segment_value_api<init_flag_values<ScalarDom>,
                                               ScalarDom> {
  using this_t = init_flag_values<ScalarDom>;
  using zones_t = fun_array_impl::zone_segment_values<ScalarDom>;
  using variable_t = typename ScalarDom::variable_t;
  using variable_vector_t = typename ScalarDom::variable_vector_t;
  using linear_expression_t = typename ScalarDom::linear_expression_t;
  using linear_constraint_system_t =
      typename ScalarDom::linear_constraint_system_t;
  using arrays_t = std::set<variable_t>;

  zones_t m_zones;
  arrays_t m_init;

  init_flag_values(zones_t zones, arrays_t init)
      : m_zones(std::move(zones)), m_init(std::move(init)) {}

  static arrays_t intersection(const arrays_t &x, const arrays_t &y) {
    arrays_t res;
    std::set_intersection(x.begin(), x.end(), y.begin(), y.end(),
                          std::inserter(res, res.begin()));
    return res;
  }
  static arrays_t set_union(const arrays_t &x, const arrays_t &y) {
    arrays_t res(x);
    res.insert(y.begin(), y.end());
    return res;
  }

public:
  static this_t make_top_for(const variable_t &a) {
    return this_t(zones_t::make_top_for(a), {});
  }

  // Every element of a in the segment has been written
  bool initialized(const variable_t &a) const {
    return is_bottom() || m_init.count(a) > 0;
  }

  this_t make_bottom() const override {
    return this_t(m_zones.make_bottom(), {});
  }
  this_t make_top() const override { return this_t(m_zones.make_top(), {}); }
  void set_to_bottom() override { m_zones.set_to_bottom(); }
  void set_to_top() override {
    m_zones.set_to_top();
    m_init.clear();
  }
  bool is_bottom() const override { return m_zones.is_bottom(); }
  bool is_top() const override { return m_zones.is_top() && m_init.empty(); }
  bool operator<=(const this_t &o) const override {
    if (is_bottom()) {
      return true;
    }
    return m_zones <= o.m_zones &&
           std::includes(m_init.begin(), m_init.end(), o.m_init.begin(),
                         o.m_init.end());
  }
  this_t operator|(const this_t &o) const override {
    if (is_bottom()) {
      return o;
    }
    if (o.is_bottom()) {
      return *this;
    }
    return this_t(m_zones | o.m_zones, intersection(m_init, o.m_init));
  }
  this_t operator&(const this_t &o) const override {
    return this_t(m_zones & o.m_zones, set_union(m_init, o.m_init));
  }
  this_t operator||(const this_t &o) const override {
    if (is_bottom()) {
      return o;
    }
    if (o.is_bottom()) {
      return *this;
    }
    return this_t(m_zones || o.m_zones, intersection(m_init, o.m_init));
  }
  this_t operator&&(const this_t &o) const override {
    return this_t(m_zones && o.m_zones, set_union(m_init, o.m_init));
  }

  std::pair<this_t, this_t> split() const override { return {*this, *this}; }
  this_t merge(const this_t &right) const override { return *this | right; }
  bool same_elements(const this_t &o) const override {
    return m_zones.same_elements(o.m_zones) && m_init == o.m_init;
  }
  this_t singleton(const linear_expression_t &i) const override {
    return this_t(m_zones.singleton(i), m_init);
  }

  void store(const variable_t &a, const linear_expression_t &val,
             const ScalarDom &s) override {
    m_zones.store(a, val, s);
    m_init.insert(a);
  }
  void load(const variable_t &a, const variable_t &lhs,
            ScalarDom &s) override {
    m_zones.load(a, lhs, s);
  }

  bool mentions(const variable_t &x) const override {
    return m_zones.mentions(x);
  }
  void forget_array(const variable_t &a) override {
    m_zones.forget_array(a);
    m_init.erase(a);
  }
  void assume(const linear_constraint_system_t &csts) override {
    m_zones.assume(csts);
  }
  void assign(const variable_t &x, const linear_expression_t &e) override {
    m_zones.assign(x, e);
  }
  void forget(const variable_vector_t &scalars) override {
    m_zones.forget(scalars);
  }
  void project(const variable_vector_t &scalars) override {
    m_zones.project(scalars);
  }
  void rename(const variable_vector_t &from,
              const variable_vector_t &to) override {
    m_zones.rename(from, to);
    for (std::size_t k = 0; k < from.size(); ++k) {
      if (m_init.erase(from[k]) > 0) {
        m_init.insert(to[k]);
      }
    }
  }
  void reduce(const ScalarDom &s) override { m_zones.reduce(s); }
  // The flags are not linear constraints
  linear_constraint_system_t
  to_linear_constraint_system(const variable_t &j) const override {
    return m_zones.to_linear_constraint_system(j);
  }

  void write(crab::crab_os &o) const override {
    m_zones.write(o);
    o << " init{";
    for (auto const &a : m_init) {
      o << a << ";";
    }
    o << "}";
  }
};

using init_dom_t = fun_array<scalar_t, bound_t, init_flag_values<scalar_t>>;
} // namespace

BOOST_FIXTURE_TEST_SUITE(value_extension, fixture)

// Fig. 2 with init_flag_values: i := 0; while (i < n) { A[i] := 0; i++; }
// At the exit A is {0} 0 {i}? T: every element of [0, i) has been written,
// and the elements at and after i have not.
BOOST_AUTO_TEST_CASE(initialization_flag) {
  auto cfg = std::make_unique<z_cfg_t>("entry", "exit");
  BB(cfg, entry);
  BB(cfg, head);
  BB(cfg, body);
  BB(cfg, exit);
  entry >> head;
  head >> body;
  body >> head;
  head >> exit;
  entry.assign(i, 0);
  body.assume(lin_t(i) <= lin_t(n) - 1);
  body.array_store(A, i, 0, 1);
  body.add(i, i, 1);
  exit.assume(lin_t(i) >= lin_t(n));

  auto inv = analyze<init_dom_t>(*cfg);
  print("initialization flag exit", inv.at("exit.post"));

  auto s = inv.at("exit.post").segmentation_of(A);
  BOOST_TEST_REQUIRE(s.size() == 2);
  BOOST_TEST(same_bound(s.bound(1), B({i})));
  BOOST_TEST(s.value(0).initialized(A));
  BOOST_TEST(!s.value(1).initialized(A));

  // The same through value_at, as a checker would ask: A[idx] is
  // initialized for 0 <= idx < n, not for idx >= i, and not for an idx that
  // may be negative
  auto with = [&](std::vector<cst_t> csts) {
    init_dom_t d(inv.at("exit.post"));
    for (auto const &c : csts) {
      d += c;
    }
    return d.value_at(A, k(1), idx);
  };
  BOOST_TEST(with({cst_t(-lin_t(idx), cst_t::INEQUALITY),
                   cst_t(lin_t(idx) - n + 1, cst_t::INEQUALITY)})
                 .initialized(A));
  BOOST_TEST(!with({cst_t(lin_t(i) - idx, cst_t::INEQUALITY)}).initialized(A));
  BOOST_TEST(!with({cst_t(lin_t(idx) - n + 1, cst_t::INEQUALITY)})
                  .initialized(A));
}

// The copy loop of array_groups: A and B share a segmentation, but only A
// is written, so on [0, i) A is initialized and B is not.
BOOST_AUTO_TEST_CASE(initialization_flag_per_array) {
  var_t Bs(vfac["B"], crab::ARR_INT_TYPE, 8);
  auto cfg = std::make_unique<z_cfg_t>("entry", "exit");
  BB(cfg, entry);
  BB(cfg, head);
  BB(cfg, body);
  BB(cfg, exit);
  entry >> head;
  head >> body;
  body >> head;
  head >> exit;
  entry.assign(i, 0);
  body.assume(lin_t(i) <= lin_t(n) - 1);
  body.array_load(t, Bs, i, 1);
  body.array_store(A, i, t, 1);
  body.add(i, i, 1);
  exit.assume(lin_t(i) >= lin_t(n));

  auto inv = analyze<init_dom_t>(*cfg);
  print("initialization flag per array exit", inv.at("exit.post"));

  const init_dom_t &out = inv.at("exit.post");
  BOOST_TEST(out.same_group(A, Bs));
  auto s = out.segmentation_of(A);
  BOOST_TEST_REQUIRE(s.size() == 2);
  BOOST_TEST(s.value(0).initialized(A));
  BOOST_TEST(!s.value(0).initialized(Bs));
  BOOST_TEST(!s.value(1).initialized(A));
}

BOOST_AUTO_TEST_SUITE_END()

namespace {
// A scalar domain with booleans, so that stores of boolean variables and
// loads into them are known
using bool_scalar_t = flat_boolean_numerical_domain<scalar_t>;
using bool_dom_t = fun_array<bool_scalar_t>;

// b := A[idx] in a copy of d, with the constraints csts on idx, makes b
// equal to val
bool loads_bool(const bool_dom_t &d, const var_t &b, const var_t &A,
                const var_t &idx, std::vector<cst_t> csts, bool val) {
  bool_dom_t t(d);
  for (auto const &c : csts) {
    t += c;
  }
  t.array_load(b, A, k(1), idx);
  if (t.is_bottom()) {
    return false;
  }
  // b == val iff b != val is unsatisfiable
  t.assume_bool(b, val);
  return t.is_bottom();
}
} // namespace

BOOST_FIXTURE_TEST_SUITE(boolean_arrays, fixture)

// i := 0; while (i < n) { A[i] := tt; i := i + 1; } with tt true.
// At the exit A is {0} true {i}? T: A[k] is true for every 0 <= k < n.
BOOST_AUTO_TEST_CASE(boolean_initialization) {
  var_t Ab(vfac["Ab"], crab::ARR_BOOL_TYPE);
  var_t tt(vfac["tt"], crab::BOOL_TYPE), b(vfac["b"], crab::BOOL_TYPE);
  auto cfg = std::make_unique<z_cfg_t>("entry", "exit");
  BB(cfg, entry);
  BB(cfg, head);
  BB(cfg, body);
  BB(cfg, exit);
  entry >> head;
  head >> body;
  body >> head;
  head >> exit;
  entry.bool_assign(tt, cst_t::get_true());
  entry.assign(i, 0);
  body.assume(lin_t(i) <= lin_t(n) - 1);
  body.array_store(Ab, i, tt, 1);
  body.add(i, i, 1);
  exit.assume(lin_t(i) >= lin_t(n));

  auto inv = analyze<bool_dom_t>(*cfg);
  print("boolean initialization exit", inv.at("exit.post"));

  const bool_dom_t &out = inv.at("exit.post");
  BOOST_TEST(loads_bool(out, b, Ab, idx,
                        {cst_t(-lin_t(idx), cst_t::INEQUALITY),
                         cst_t(lin_t(idx) - n + 1, cst_t::INEQUALITY)},
                        true));
  // nothing is known at or after i
  BOOST_TEST(!loads_bool(out, b, Ab, idx,
                         {cst_t(lin_t(i) - idx, cst_t::INEQUALITY)}, true));
  BOOST_TEST(!loads_bool(out, b, Ab, idx,
                         {cst_t(lin_t(i) - idx, cst_t::INEQUALITY)}, false));
}

// 0 <= m <= n; i := 0;
// while (i < m) { A[i] := true; i := i + 1; }
// while (i < n) { A[i] := false; i := i + 1; }
// At the exit A is {0} true {m}? false {n i}? T: a segment of true
// elements, then one of false elements.
BOOST_AUTO_TEST_CASE(boolean_segments) {
  var_t Ab(vfac["Ab"], crab::ARR_BOOL_TYPE);
  var_t m(vfac["m"], crab::INT_TYPE, 8);
  var_t tt(vfac["tt"], crab::BOOL_TYPE), ff(vfac["ff"], crab::BOOL_TYPE),
      b(vfac["b"], crab::BOOL_TYPE);
  auto cfg = std::make_unique<z_cfg_t>("entry", "exit");
  BB(cfg, entry);
  BB(cfg, head1);
  BB(cfg, body1);
  BB(cfg, exit1);
  BB(cfg, head2);
  BB(cfg, body2);
  BB(cfg, exit);
  entry >> head1;
  head1 >> body1;
  body1 >> head1;
  head1 >> exit1;
  exit1 >> head2;
  head2 >> body2;
  body2 >> head2;
  head2 >> exit;
  entry.assume(lin_t(m) >= 0);
  entry.assume(lin_t(m) <= lin_t(n));
  entry.bool_assign(tt, cst_t::get_true());
  entry.bool_assign(ff, cst_t::get_false());
  entry.assign(i, 0);
  body1.assume(lin_t(i) <= lin_t(m) - 1);
  body1.array_store(Ab, i, tt, 1);
  body1.add(i, i, 1);
  exit1.assume(lin_t(i) >= lin_t(m));
  body2.assume(lin_t(i) <= lin_t(n) - 1);
  body2.array_store(Ab, i, ff, 1);
  body2.add(i, i, 1);
  exit.assume(lin_t(i) >= lin_t(n));

  auto inv = analyze<bool_dom_t>(*cfg);
  print("boolean segments head1", inv.at("head1"));
  print("boolean segments head2", inv.at("head2"));
  print("boolean segments exit", inv.at("exit.post"));

  const bool_dom_t &out = inv.at("exit.post");
  BOOST_TEST(loads_bool(out, b, Ab, idx,
                        {cst_t(-lin_t(idx), cst_t::INEQUALITY),
                         cst_t(lin_t(idx) - m + 1, cst_t::INEQUALITY)},
                        true));
  BOOST_TEST(loads_bool(out, b, Ab, idx,
                        {cst_t(lin_t(m) - idx, cst_t::INEQUALITY),
                         cst_t(lin_t(idx) - n + 1, cst_t::INEQUALITY)},
                        false));
}

BOOST_AUTO_TEST_SUITE_END()

// Keep stdout empty unless --print-invariants is given: the golden-output
// harness (tests/run_tests.sh) diffs the standard output of every test
// binary, so the whole Boost.Test log is routed to stderr. ctest passes
// --disable-warnings, which Boost.Test would reject, so it is translated
// into the crab flag it stands for.
int main(int argc, char **argv) {
  std::vector<char *> args;
  for (int a = 0; a < argc; ++a) {
    std::string arg(argv[a]);
    if (arg == "--disable-warnings") {
      crab::CrabEnableWarningMsg(false);
      continue;
    }
    if (arg == "--print-invariants") {
      print_invariants = true;
      continue;
    }
    args.push_back(argv[a]);
  }
  char log_sink[] = "--log_sink=stderr";
  char report_sink[] = "--report_sink=stderr";
  args.push_back(log_sink);
  args.push_back(report_sink);
  return boost::unit_test::unit_test_main(
      &init_unit_test, static_cast<int>(args.size()), args.data());
}
