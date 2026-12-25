// Unit tests for to_array_constraint_system, organized as Boost.Test suites:
//
//   default_export     a domain without arrays exports its linear constraints
//   fun_array_export   one quantified constraint per segment, over one index
//                      shared by the arrays of a group
//   smashing_export    one quantified constraint per set of summaries, with
//                      one unbounded index per summary
//   adaptive_export    the cells of arrays that are not smashed are ground
//                      elements; smashed arrays come from the summary domain
//   wrapper_export     the generic wrapper and the powerset forward to the
//                      domain they hold
//
// Nothing is printed to standard output: the whole Boost.Test log is routed
// to stderr (tests/run_tests.sh diffs stdout against a golden file) and
// ctest checks the exit code. --print-invariants prints the exported
// systems to stderr.
#define BOOST_TEST_MODULE unittests_array_constraints
#define BOOST_TEST_ALTERNATIVE_INIT_API
#define BOOST_TEST_NO_MAIN
#include <boost/test/included/unit_test.hpp>

#include "../common.hpp"

#include <crab/domains/array_adaptive.hpp>
#include <crab/domains/array_smashing.hpp>
#include <crab/domains/fun_array.hpp>
#include <crab/domains/generic_abstract_domain.hpp>
#include <crab/domains/intervals.hpp>
#include <crab/domains/powerset_domain.hpp>
#include <crab/domains/split_dbm.hpp>
#include <crab/support/debug.hpp>

#include <set>
#include <string>
#include <vector>

using namespace crab::cfg_impl;
using namespace crab::domains;
using namespace ikos;

namespace {
using scalar_t = split_dbm_domain<z_number, varname_t>;
using fa_dom_t = fun_array<scalar_t>;
using as_dom_t = array_smashing<scalar_t>;
using aa_dom_t = array_adaptive_domain<scalar_t>;
using int_dom_t = interval_domain<z_number, varname_t>;
using pow_dom_t = powerset_domain<aa_dom_t>;
using ref_dom_t = abstract_domain_ref<scalar_t::variable_t>;
using var_t = scalar_t::variable_t;
using lin_t = scalar_t::linear_expression_t;
using cst_t = scalar_t::linear_constraint_t;
using csts_t = scalar_t::linear_constraint_system_t;
using acs_t = crab::array_constraint_system<z_number, varname_t>;

// Set by --print-invariants
bool print_invariants = false;

void print(const std::string &name, const acs_t &s) {
  if (print_invariants) {
    crab::errs() << name << ":\n" << s << "\n";
  }
}

lin_t k(int x) { return lin_t(z_number(x)); }

std::string str(const lin_t &e) {
  crab::crab_string_os os;
  os << e;
  return os.str();
}

std::set<std::string> constraints_of(const csts_t &csts) {
  std::set<std::string> res;
  for (auto const &c : csts) {
    crab::crab_string_os os;
    os << c;
    res.insert(os.str());
  }
  return res;
}

// Does the scalar domain entail c from csts?
bool entails(const csts_t &csts, const cst_t &c) {
  scalar_t s;
  s += csts;
  return s.entails(c);
}

struct fixture {
  variable_factory_t vfac;
  var_t A, B, i, n, x;
  fixture()
      : A(vfac["A"], crab::ARR_INT_TYPE, 32),
        B(vfac["B"], crab::ARR_INT_TYPE, 32),
        i(vfac["i"], crab::INT_TYPE, 32), n(vfac["n"], crab::INT_TYPE, 32),
        x(vfac["x"], crab::INT_TYPE, 32) {}
};
} // namespace

// ---------------------------------------------------------------------------
BOOST_FIXTURE_TEST_SUITE(default_export, fixture)

BOOST_AUTO_TEST_CASE(linear_constraints_only) {
  int_dom_t d;
  d += cst_t(lin_t(x) - 5, cst_t::INEQUALITY);
  acs_t s = d.to_array_constraint_system();
  print("x <= 5", s);
  BOOST_TEST(s.foralls().empty());
  BOOST_TEST(s.elements().empty());
  BOOST_TEST(constraints_of(s.linear_constraints()) ==
             constraints_of(d.to_linear_constraint_system()));
}

BOOST_AUTO_TEST_CASE(bottom) {
  fa_dom_t d;
  d.set_to_bottom();
  BOOST_TEST(d.to_array_constraint_system().is_false());
  as_dom_t s;
  s.set_to_bottom();
  BOOST_TEST(s.to_array_constraint_system().is_false());
  aa_dom_t a;
  a.set_to_bottom();
  BOOST_TEST(a.to_array_constraint_system().is_false());
}

BOOST_AUTO_TEST_SUITE_END()

// ---------------------------------------------------------------------------
BOOST_FIXTURE_TEST_SUITE(fun_array_export, fixture)

// i := 0; A[i] := 7; i := i + 4; with 4-byte elements gives
// {0 i-4} A==7 {4 i} T {+oo}, exported as
// forall j in [{0, i-4}, {4, i}) % 4. A == 7
BOOST_AUTO_TEST_CASE(one_segment) {
  fa_dom_t d;
  d.assign(i, k(0));
  d.array_store(A, k(4), lin_t(i), k(7), false);
  d.apply(arith_operation_t::OP_ADDITION, i, i, z_number(4));
  acs_t s = d.to_array_constraint_system();
  print("{0} A==7 {i} T", s);

  BOOST_TEST(s.elements().empty());
  BOOST_REQUIRE_EQUAL(s.foralls().size(), 1u);
  auto const &f = s.foralls()[0];
  BOOST_REQUIRE_EQUAL(f.binders().size(), 1u);
  auto const &b = f.binders()[0];
  std::set<std::string> lower, upper;
  for (auto const &e : b.lower()) {
    lower.insert(str(e));
  }
  for (auto const &e : b.upper()) {
    upper.insert(str(e));
  }
  BOOST_TEST((lower == std::set<std::string>{"0", "i-4"}));
  BOOST_TEST((upper == std::set<std::string>{"4", "i"}));
  BOOST_REQUIRE(b.step());
  BOOST_TEST((*b.step() == z_number(4)));

  BOOST_REQUIRE_EQUAL(f.elements().count(A), 1u);
  auto const &e = f.elements().at(A);
  BOOST_TEST((e.array() == A));
  BOOST_TEST(str(e.index()) == str(lin_t(b.index())));
  BOOST_TEST((e.size() == z_number(4)));
  BOOST_TEST(entails(f.body(), cst_t(lin_t(A) - 7, cst_t::EQUALITY)));
  // the bound ordering is a linear constraint
  BOOST_TEST(
      entails(s.linear_constraints(), cst_t(lin_t(i) - 4, cst_t::EQUALITY)));
}

// A[j] == j + 2, from the index placeholder: i := 0; A[i] := i + 2
BOOST_AUTO_TEST_CASE(element_and_index) {
  fa_dom_t d;
  d.assign(i, k(0));
  d.array_store(A, k(1), lin_t(i), lin_t(i) + 2, false);
  acs_t s = d.to_array_constraint_system();
  print("{0} A==j+2 {1} T", s);
  BOOST_REQUIRE_EQUAL(s.foralls().size(), 1u);
  auto const &f = s.foralls()[0];
  const var_t &j = f.binders()[0].index();
  BOOST_TEST(entails(f.body(), cst_t(lin_t(A) - lin_t(j) - 2,
                                     cst_t::EQUALITY)));
}

// A := B puts both arrays in one group: each segment gives a quantified
// constraint over one index, with an element for each array. B[0] := 3
// gives {0} B==3 {4} T, and A := B makes A == B on every segment.
BOOST_AUTO_TEST_CASE(group_shares_index) {
  fa_dom_t d;
  d.assign(i, k(0));
  d.array_store(B, k(4), lin_t(i), k(3), false);
  d.array_assign(A, B);
  acs_t s = d.to_array_constraint_system();
  print("A := B", s);
  BOOST_REQUIRE_EQUAL(s.foralls().size(), 2u);
  for (auto const &f : s.foralls()) {
    BOOST_TEST(f.binders().size() == 1u);
    BOOST_TEST(f.elements().size() == 2u);
    BOOST_TEST(
        entails(f.body(), cst_t(lin_t(A) - lin_t(B), cst_t::EQUALITY)));
  }
  BOOST_TEST(entails(s.foralls()[0].body(),
                     cst_t(lin_t(B) - 3, cst_t::EQUALITY)));
}

BOOST_AUTO_TEST_SUITE_END()

// ---------------------------------------------------------------------------
BOOST_FIXTURE_TEST_SUITE(smashing_export, fixture)

// A[*] := x; B[*] := x + 1 relates the two summaries: forall i, k.
// A[i] + 1 == B[k], with one unbounded index per array
BOOST_AUTO_TEST_CASE(independent_indices) {
  as_dom_t d;
  d += cst_t(-lin_t(x), cst_t::INEQUALITY); // x >= 0
  d.array_store(A, k(4), lin_t(i), lin_t(x), true);
  d.array_store(B, k(4), lin_t(i), lin_t(x) + 1, true);
  acs_t s = d.to_array_constraint_system();
  print("A[*] := x; B[*] := x + 1", s);

  BOOST_TEST(
      entails(s.linear_constraints(), cst_t(-lin_t(x), cst_t::INEQUALITY)));
  bool found = false;
  for (auto const &f : s.foralls()) {
    if (f.binders().size() != 2) {
      continue;
    }
    found = true;
    for (auto const &b : f.binders()) {
      BOOST_TEST(b.lower().empty());
      BOOST_TEST(b.upper().empty());
      BOOST_TEST(!b.step());
    }
    // A[i] stands for one placeholder and B[k] for the other
    std::vector<var_t> placeholders;
    for (auto const &kv : f.elements()) {
      placeholders.push_back(kv.first);
      BOOST_TEST((kv.second.size() == z_number(4)));
    }
    BOOST_REQUIRE_EQUAL(placeholders.size(), 2u);
    const var_t &pa =
        f.elements().at(placeholders[0]).array() == A ? placeholders[0]
                                                      : placeholders[1];
    const var_t &pb = pa == placeholders[0] ? placeholders[1] : placeholders[0];
    BOOST_TEST(entails(f.body(), cst_t(lin_t(pb) - lin_t(pa) - 1,
                                       cst_t::EQUALITY)));
  }
  BOOST_TEST(found);
}

BOOST_AUTO_TEST_SUITE_END()

// ---------------------------------------------------------------------------
BOOST_FIXTURE_TEST_SUITE(adaptive_export, fixture)

// A[0] := x (4 bytes) keeps a cell: its ghost is a ground element A[0:4]
// equal to x
BOOST_AUTO_TEST_CASE(cell_is_ground_element) {
  aa_dom_t d;
  d.array_store(A, k(4), k(0), lin_t(x), true);
  acs_t s = d.to_array_constraint_system();
  print("A[0] := x", s);
  BOOST_TEST(s.foralls().empty());
  BOOST_REQUIRE_EQUAL(s.elements().size(), 1u);
  auto const &kv = *s.elements().begin();
  BOOST_TEST((kv.second.array() == A));
  BOOST_TEST(str(kv.second.index()) == "0");
  BOOST_TEST((kv.second.size() == z_number(4)));
  BOOST_TEST(entails(s.linear_constraints(),
                     cst_t(lin_t(kv.first) - lin_t(x), cst_t::EQUALITY)));
}

// A store at a variable index smashes A into fun_array: its cells come
// back as a quantified constraint, and A has no ground element left
BOOST_AUTO_TEST_CASE(smashed_array_is_quantified) {
  aa_dom_t d;
  d.array_store(A, k(4), k(0), k(7), true);
  d.array_store(A, k(4), k(4), k(7), true);
  d += cst_t(-lin_t(n), cst_t::INEQUALITY);   // n >= 0
  d += cst_t(lin_t(n) - 1, cst_t::INEQUALITY); // n <= 1
  d.array_store(A, k(4), lin_t(z_number(4), n), k(7), false);
  acs_t s = d.to_array_constraint_system();
  print("A[0] := 7; A[4] := 7; A[4*n] := 7 with n in [0, 1]", s);
  BOOST_TEST(s.elements().empty());
  BOOST_TEST(!s.foralls().empty());
  bool found = false;
  for (auto const &f : s.foralls()) {
    if (f.elements().count(A) > 0 &&
        entails(f.body(), cst_t(lin_t(A) - 7, cst_t::EQUALITY))) {
      found = true;
    }
  }
  BOOST_TEST(found);
}

BOOST_AUTO_TEST_SUITE_END()

// ---------------------------------------------------------------------------
BOOST_FIXTURE_TEST_SUITE(wrapper_export, fixture)

// A[0] := x through abstract_domain_ref: the ground element survives
BOOST_AUTO_TEST_CASE(generic_wrapper) {
  aa_dom_t inner;
  inner.array_store(A, k(4), k(0), lin_t(x), true);
  ref_dom_t d(inner);
  acs_t s = d.to_array_constraint_system();
  print("abstract_domain_ref: A[0] := x", s);
  BOOST_REQUIRE_EQUAL(s.elements().size(), 1u);
  BOOST_TEST((s.elements().begin()->second.array() == A));
}

// The powerset exports the join of its disjuncts: A[0] == 1 or A[0] == 2
// gives 1 <= A[0:4] <= 2
BOOST_AUTO_TEST_CASE(powerset_joins_disjuncts) {
  pow_dom_t l, r;
  l.array_store(A, k(4), k(0), k(1), true);
  r.array_store(A, k(4), k(0), k(2), true);
  pow_dom_t d = l | r;
  acs_t s = d.to_array_constraint_system();
  print("powerset: A[0] == 1 or A[0] == 2", s);
  BOOST_REQUIRE_EQUAL(s.elements().size(), 1u);
  const var_t &c = s.elements().begin()->first;
  BOOST_TEST(entails(s.linear_constraints(),
                     cst_t(lin_t(z_number(1)) - lin_t(c), cst_t::INEQUALITY)));
  BOOST_TEST(entails(s.linear_constraints(),
                     cst_t(lin_t(c) - 2, cst_t::INEQUALITY)));
}

BOOST_AUTO_TEST_SUITE_END()

// Keep stdout empty: the golden-output harness (tests/run_tests.sh) diffs
// the standard output of every test binary, so the whole Boost.Test log is
// routed to stderr.  ctest passes --disable-warnings, which Boost.Test would
// reject, so it is translated into the crab flag it stands for.
int main(int argc, char **argv) {
  std::vector<char *> args;
  for (int idx = 0; idx < argc; ++idx) {
    std::string arg(argv[idx]);
    if (arg == "--disable-warnings") {
      crab::CrabEnableWarningMsg(false);
      continue;
    }
    if (arg == "--print-invariants") {
      print_invariants = true;
      continue;
    }
    args.push_back(argv[idx]);
  }
  char log_sink[] = "--log_sink=stderr";
  char report_sink[] = "--report_sink=stderr";
  args.push_back(log_sink);
  args.push_back(report_sink);
  return boost::unit_test::unit_test_main(
      &init_unit_test, static_cast<int>(args.size()), args.data());
}
