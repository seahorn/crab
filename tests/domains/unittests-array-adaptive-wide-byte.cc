// Tests for array_adaptive against the wide-byte array semantics (see the
// array operations in abstract_domain.hpp).
//
// Nothing is printed to standard output unless --print-invariants is given:
// the Boost.Test log goes to stderr (tests/run_tests.sh diffs stdout against
// a golden file) and ctest checks the exit code.
#define BOOST_TEST_MODULE unittests_array_adaptive_wide_byte
#define BOOST_TEST_ALTERNATIVE_INIT_API
#define BOOST_TEST_NO_MAIN
#include <boost/test/included/unit_test.hpp>

#include "../crab_lang.hpp"
#include <crab/domains/abstract_domain_params.hpp>
#include <crab/domains/array_adaptive.hpp>
#include <crab/domains/fun_array.hpp>
#include <crab/domains/split_dbm.hpp>
#include <crab/support/os.hpp>

#include <string>
#include <vector>

using namespace crab::cfg_impl;
using namespace crab::domains;
using namespace ikos;

namespace {
using scalar_t = split_dbm_domain<z_number, varname_t>;
using dom_t = array_adaptive_domain<scalar_t>;
// fun_array instead of array_smashing for the smashed arrays
using fa_dom_t = array_adaptive_domain<scalar_t, ArrayAdaptDefaultParams,
                                       fun_array<scalar_t>>;
using var_t = dom_t::variable_t;
using lin_t = dom_t::linear_expression_t;
using cst_t = dom_t::linear_constraint_t;

// Set by --print-invariants
bool print_invariants = false;

template <class Dom> void print(const std::string &name, const Dom &d) {
  if (print_invariants) {
    crab::outs() << name << " = " << d << "\n";
  }
}

lin_t k(int x) { return lin_t(z_number(x)); }

struct fixture {
  variable_factory_t vfac;
  var_t A, n, x;
  fixture()
      : A(vfac["A"], crab::ARR_INT_TYPE, 32), n(vfac["n"], crab::INT_TYPE, 32),
        x(vfac["x"], crab::INT_TYPE, 32) {}

  // x := A[i] with 4-byte elements, in a copy of d, entails x == val
  template <class Dom> bool loads(const Dom &d, const lin_t &i, int val) const {
    Dom t(d);
    t.array_load(x, A, k(4), i);
    return t.entails(cst_t(lin_t(x) - val, cst_t::EQUALITY));
  }
  template <class Dom> bool loads(const Dom &d, int i, int val) const {
    return loads(d, k(i), val);
  }
};

// Restores the array_adaptive parameters changed by a test
struct params_guard {
  crab_domain_params saved = crab_domain_params_man::get();
  ~params_guard() { crab_domain_params_man::get().update_params(saved); }
};
} // namespace

BOOST_FIXTURE_TEST_SUITE(store_range, fixture)

// A range with a bound that is not constant may cover any cell:
// A[0] := 5; A[0 .. n] := 0 leaves A[0] unknown
BOOST_AUTO_TEST_CASE(non_constant_bound_forgets) {
  dom_t d;
  d.array_store(A, k(4), k(0), k(5), true);
  BOOST_TEST(loads(d, 0, 5));
  d.array_store_range(A, k(4), k(0), lin_t(n), k(0));
  print("A[0] := 5; A[0 .. n] := 0", d);
  BOOST_TEST(!loads(d, 0, 5));
}

// With at most 4 cells, A[0 .. 40] := 0 stores 0, 4 and 8 one by one and
// must still overwrite A[32]
BOOST_AUTO_TEST_CASE(range_larger_than_max_array_size) {
  params_guard guard;
  crab_domain_params_man::get().set_param("array_adaptive.is_smashable",
                                          "false");
  crab_domain_params_man::get().set_param("array_adaptive.max_smashable_cells",
                                          "4");
  crab_domain_params_man::get().set_param("array_adaptive.max_array_size",
                                          "4");
  dom_t d;
  d.array_store(A, k(4), k(32), k(5), true);
  BOOST_TEST(loads(d, 32, 5));
  d.array_store_range(A, k(4), k(0), k(40), k(0));
  print("A[32] := 5; A[0 .. 40] := 0", d);
  BOOST_TEST(loads(d, 0, 0));
  BOOST_TEST(!loads(d, 32, 5));
}

// Backwards, the contents of the cells a range may overwrite are unknown
// before it: from a post-state with A[0] == 5, A[0 .. n] := 0 gives a
// pre-state that knows nothing about A[0]
BOOST_AUTO_TEST_CASE(backward_non_constant_bound_forgets) {
  dom_t invariant;
  dom_t d;
  d.array_store(A, k(4), k(0), k(5), true);
  d.backward_array_store_range(A, k(4), k(0), lin_t(n), k(0), invariant);
  print("backward A[0 .. n] := 0 from A[0] == 5", d);
  BOOST_TEST(!loads(d, 0, 5));
}

// The same for the elements after the first max_array_size ones
BOOST_AUTO_TEST_CASE(backward_range_larger_than_max_array_size) {
  params_guard guard;
  crab_domain_params_man::get().set_param("array_adaptive.is_smashable",
                                          "false");
  crab_domain_params_man::get().set_param("array_adaptive.max_smashable_cells",
                                          "4");
  crab_domain_params_man::get().set_param("array_adaptive.max_array_size",
                                          "4");
  dom_t invariant;
  dom_t d;
  d.array_store(A, k(4), k(32), k(5), true);
  d.backward_array_store_range(A, k(4), k(0), k(40), k(0), invariant);
  print("backward A[0 .. 40] := 0 from A[32] == 5", d);
  BOOST_TEST(!loads(d, 32, 5));
}

BOOST_AUTO_TEST_SUITE_END()

// Accesses at a symbolic index that may not be a multiple of the element
// size, with fun_array for the smashed arrays. From A[0] := 5; A[4] := 5
// (4 bytes) and n in [0, 4], an access at n == 2 overlaps both cells.
BOOST_FIXTURE_TEST_SUITE(fun_array_summary, fixture)

fa_dom_t two_cells(const var_t &A, const var_t &n) {
  fa_dom_t d;
  d += cst_t(-lin_t(n), cst_t::INEQUALITY);
  d += cst_t(lin_t(n) - 4, cst_t::INEQUALITY);
  d.array_store(A, k(4), k(0), k(5), true);
  d.array_store(A, k(4), k(4), k(5), true);
  return d;
}

// A[n] := 5 removes the cell at 0 when n == 2, so A[0] is unknown
BOOST_AUTO_TEST_CASE(unaligned_store_then_load) {
  fa_dom_t d = two_cells(A, n);
  d.array_store(A, k(4), lin_t(n), k(5), false);
  print("A[0] := 5; A[4] := 5; A[n] := 5 with n in [0, 4]", d);
  BOOST_TEST(!loads(d, 0, 5));
}

// A[n] reads no cell when n == 2, so it is unknown
BOOST_AUTO_TEST_CASE(unaligned_load) {
  fa_dom_t d = two_cells(A, n);
  BOOST_TEST(loads(d, 4, 5));
  BOOST_TEST(!loads(d, lin_t(n), 5));
}

// A[0] := 5; A[4] := 7 (4 bytes), with j in [lo, hi]
fa_dom_t cells_5_7(const var_t &A, const var_t &j, int lo, int hi) {
  fa_dom_t d;
  d += cst_t(lin_t(z_number(lo)) - j, cst_t::INEQUALITY);
  d += cst_t(lin_t(j) - hi, cst_t::INEQUALITY);
  d.array_store(A, k(4), k(0), k(5), true);
  d.array_store(A, k(4), k(4), k(7), true);
  return d;
}

// A store at an aligned symbolic index smashes A with each cell at its own
// offset: A[4*j] := 9 with j in [2, 3] keeps A[0] == 5 and A[4] == 7
BOOST_AUTO_TEST_CASE(aligned_store_keeps_cells) {
  var_t j(vfac["j"], crab::INT_TYPE, 32);
  fa_dom_t d = cells_5_7(A, j, 2, 3);
  d.array_store(A, k(4), lin_t(z_number(4), j), k(9), false);
  print("A[0] := 5; A[4] := 7; A[4*j] := 9 with j in [2, 3]", d);
  BOOST_TEST(loads(d, 0, 5));
  BOOST_TEST(loads(d, 4, 7));
}

// A load at an aligned symbolic index reads the cells at their own offsets:
// x := A[4*j] with j in [0, 1] is 5 or 7, not 7
BOOST_AUTO_TEST_CASE(aligned_load_reads_cells) {
  var_t j(vfac["j"], crab::INT_TYPE, 32);
  fa_dom_t d = cells_5_7(A, j, 0, 1);
  d.array_load(x, A, k(4), lin_t(z_number(4), j));
  print("A[0] := 5; A[4] := 7; x := A[4*j] with j in [0, 1]", d);
  BOOST_TEST(!d.entails(cst_t(lin_t(x) - 7, cst_t::EQUALITY)));
  BOOST_TEST(d.entails(cst_t(lin_t(z_number(5)) - x, cst_t::INEQUALITY)));
  BOOST_TEST(d.entails(cst_t(lin_t(x) - 7, cst_t::INEQUALITY)));
}

// With j in [0, 2], A[4*j] may be A[8], which no cell holds
BOOST_AUTO_TEST_CASE(aligned_load_past_cells) {
  var_t j(vfac["j"], crab::INT_TYPE, 32);
  fa_dom_t d = cells_5_7(A, j, 0, 2);
  d.array_load(x, A, k(4), lin_t(z_number(4), j));
  BOOST_TEST(!d.entails(cst_t(lin_t(x) - 7, cst_t::INEQUALITY)));
}

// A cell created on one side of a join keeps its place in the offset map
// but loses its value. Smashing leaves it unknown and keeps the other
// cells: (A[0] := 5) | (A[0] := 5; A[4] := 7), then A[4*j] := 9 with j in
// [2, 3], keeps A[0] == 5 and A[4] unknown
BOOST_AUTO_TEST_CASE(smash_skips_cell_without_value) {
  var_t j(vfac["j"], crab::INT_TYPE, 32);
  fa_dom_t l, r;
  l.array_store(A, k(4), k(0), k(5), true);
  r.array_store(A, k(4), k(0), k(5), true);
  r.array_store(A, k(4), k(4), k(7), true);
  fa_dom_t d = l | r;
  d += cst_t(lin_t(z_number(2)) - j, cst_t::INEQUALITY);
  d += cst_t(lin_t(j) - 3, cst_t::INEQUALITY);
  d.array_store(A, k(4), lin_t(z_number(4), j), k(9), false);
  print("(A[0] := 5) | (A[0] := 5; A[4] := 7); A[4*j] := 9 with j in [2, 3]",
        d);
  BOOST_TEST(loads(d, 0, 5));
  BOOST_TEST(!loads(d, 4, 7));
}

// A store at a non-constant index into an array without cells smashes it
// instead of being ignored: A[4*j] := 9 with j in [0, 1], then A[4*j] is 9
BOOST_AUTO_TEST_CASE(store_into_array_without_cells) {
  var_t j(vfac["j"], crab::INT_TYPE, 32);
  fa_dom_t d;
  d += cst_t(-lin_t(j), cst_t::INEQUALITY);
  d += cst_t(lin_t(j) - 1, cst_t::INEQUALITY);
  d.array_store(A, k(4), lin_t(z_number(4), j), k(9), false);
  print("A[4*j] := 9 with j in [0, 1]", d);
  BOOST_TEST(loads(d, lin_t(z_number(4), j), 9));
}

BOOST_AUTO_TEST_SUITE_END()

// Keep stdout empty unless --print-invariants is given: the golden-output
// harness (tests/run_tests.sh) diffs the standard output of every test
// binary, so the whole Boost.Test log is routed to stderr. ctest passes
// --disable-warnings, which Boost.Test would reject, so it is translated
// into the crab flag it stands for.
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
