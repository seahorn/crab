// Tests for scaled_offset_expression (normal form, substitution, order and
// the comparisons against a zones scalar state) and for
// affine_equivalent_expressions.
//
// Nothing is printed to standard output: the Boost.Test log goes to stderr
// (tests/run_tests.sh diffs stdout against a golden file) and ctest checks
// the exit code.
#define BOOST_TEST_MODULE unittests_fun_array_expressions
#define BOOST_TEST_ALTERNATIVE_INIT_API
#define BOOST_TEST_NO_MAIN
#include <boost/test/included/unit_test.hpp>

#include "../crab_lang.hpp"
#include <crab/domains/fun_array/affine_equivalent_expressions.hpp>
#include <crab/domains/fun_array/scaled_offset_expression.hpp>
#include <crab/domains/split_dbm.hpp>
#include <crab/support/os.hpp>

#include <string>
#include <vector>

using namespace crab::domains;
using namespace crab::domains::fun_array_impl;
using namespace ikos;

namespace {
using varname_t = crab::cfg_impl::varname_t;
using scalar_t = split_dbm_domain<z_number, varname_t>;
using expr_t = scaled_offset_expression<scalar_t>;
using var_t = scalar_t::variable_t;
using lin_t = scalar_t::linear_expression_t;

struct fixture {
  crab::var_factory_impl::str_variable_factory vfac;
  var_t i, j;
  scalar_t top;

  fixture()
      : i(vfac["i"], crab::INT_TYPE, 32), j(vfac["j"], crab::INT_TYPE, 32) {}

  static lin_t k(int x) { return lin_t(z_number(x)); }
  static lin_t L(int a, const var_t &x) { return lin_t(z_number(a), x); }
  static expr_t E(const lin_t &e) { return *expr_t::make(e); }
};
} // namespace

BOOST_FIXTURE_TEST_SUITE(normal_form, fixture)

BOOST_AUTO_TEST_CASE(make_accepts_one_scaled_variable) {
  auto e = expr_t::make(L(8, i) + 8);
  BOOST_TEST_REQUIRE(e.has_value());
  BOOST_TEST(!e->is_constant());
  BOOST_TEST((e->variable() == i));
  BOOST_TEST((e->coefficient() == z_number(8)));
  BOOST_TEST(expr_t::make(L(-8, i)).has_value());
  BOOST_TEST(!expr_t::make(lin_t(i) + j).has_value());
}

BOOST_AUTO_TEST_CASE(make_accepts_constants) {
  auto e = expr_t::make(k(3));
  BOOST_TEST_REQUIRE(e.has_value());
  BOOST_TEST(e->is_constant());
  BOOST_TEST((e->constant() == z_number(3)));
}

BOOST_AUTO_TEST_CASE(substitute_composes_affine_maps) {
  // 8*(i-1) + 8
  BOOST_TEST((*E(L(8, i) + 8).substitute(i, lin_t(i) - 1) == E(L(8, i))));
  // 8*(2*j+1)
  BOOST_TEST((*E(L(8, i)).substitute(i, L(2, j) + 1) == E(L(16, j) + 8)));
  BOOST_TEST(!E(L(8, i)).substitute(i, lin_t(i) + j).has_value());
  BOOST_TEST((*E(L(8, j)).substitute(i, k(0)) == E(L(8, j))));
}

BOOST_AUTO_TEST_CASE(shifted_changes_the_offset) {
  BOOST_TEST((E(L(8, i)).shifted(z_number(8)) == E(L(8, i) + 8)));
}

BOOST_AUTO_TEST_CASE(order_is_total) {
  BOOST_TEST((E(k(100)) < E(lin_t(i))));
  BOOST_TEST((E(L(4, i) + 100) < E(L(8, i))));
  BOOST_TEST((E(L(8, i)) < E(L(8, i) + 1)));
  BOOST_TEST(!(E(L(8, i)) < E(L(8, i))));
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_FIXTURE_TEST_SUITE(comparisons, fixture)

// Same variable and coefficient: no scalar information is needed
BOOST_AUTO_TEST_CASE(syntactic) {
  BOOST_TEST(E(L(8, i)).is_lt(E(L(8, i) + 8), top).is_true());
  BOOST_TEST(E(L(8, i)).is_eq(E(L(8, i) + 8), top).is_false());
  BOOST_TEST(E(L(8, i)).is_eq(E(L(8, j)), top).is_top());
}

// 8*i == 4 and 8*i == 8*j + 4 never hold
BOOST_AUTO_TEST_CASE(gcd_rules_out_equality) {
  BOOST_TEST(E(L(8, i)).is_eq(E(k(4)), top).is_false());
  BOOST_TEST(E(L(8, i)).is_eq(E(L(8, j) + 4), top).is_false());
}

// 8*i against 64 is asked as i against 8
BOOST_AUTO_TEST_CASE(scaled_against_constant) {
  scalar_t s;
  s += (lin_t(i) == z_number(8));
  BOOST_TEST(E(L(8, i)).is_eq(E(k(64)), s).is_true());

  scalar_t t;
  t += (lin_t(i) <= z_number(7));
  BOOST_TEST(E(L(8, i)).is_lt(E(k(64)), t).is_true());
  BOOST_TEST(E(L(8, i)).is_eq(E(k(64)), t).is_false());
}

// 8*i against 4*i + 16 is asked as i against 4
BOOST_AUTO_TEST_CASE(same_variable_different_coefficients) {
  scalar_t s;
  s += (lin_t(i) == z_number(4));
  BOOST_TEST(E(L(8, i)).is_eq(E(L(4, i) + 16), s).is_true());

  scalar_t t;
  t += (lin_t(i) >= z_number(5));
  BOOST_TEST(E(L(8, i)).is_lt(E(L(4, i) + 16), t).is_false());
  BOOST_TEST(E(L(8, i)).is_le(E(L(4, i) + 16), t).is_false());
}

BOOST_AUTO_TEST_CASE(different_variables) {
  scalar_t s;
  s += (lin_t(i) - j <= z_number(-1));
  BOOST_TEST(E(L(8, i)).is_lt(E(L(8, j)), s).is_true());
  BOOST_TEST(E(L(8, i)).is_le(E(L(8, j)), s).is_true());

  // 8*i < 8*j + 4 is i - j <= floor(3/8) = 0
  scalar_t t;
  t += (lin_t(i) - j <= z_number(0));
  BOOST_TEST(E(L(8, i)).is_lt(E(L(8, j) + 4), t).is_true());

  scalar_t u;
  u += (lin_t(i) - j >= z_number(1));
  BOOST_TEST(E(L(8, i)).is_le(E(L(8, j)), u).is_false());
}

// Coefficients still not unit after the gcd: left to the scalar domain,
// which zones decide through the intervals of i and j
BOOST_AUTO_TEST_CASE(non_unit_after_gcd) {
  scalar_t s;
  s += (lin_t(i) >= z_number(0));
  s += (lin_t(i) <= z_number(1));
  s += (lin_t(j) >= z_number(2));
  s += (lin_t(j) <= z_number(3));
  BOOST_TEST(E(L(2, i)).is_lt(E(L(3, j)), s).is_true());
}

BOOST_AUTO_TEST_SUITE_END()

namespace {
using equiv_t = affine_equivalent_expressions<expr_t, scalar_t>;

struct equiv_fixture : fixture {
  var_t r2, r4, p, t;
  equiv_fixture()
      : r2(vfac["r2"], crab::INT_TYPE, 64), r4(vfac["r4"], crab::INT_TYPE, 64),
        p(vfac["p"], crab::INT_TYPE, 64), t(vfac["t"], crab::INT_TYPE, 64) {}

  // The equivalents of e in env are exactly es
  static bool equivalents_are(const equiv_t &env, const lin_t &e,
                              std::vector<lin_t> es) {
    auto res = env.equivalents(e, scalar_t());
    if (res.size() != es.size()) {
      return false;
    }
    for (std::size_t n = 0; n < es.size(); ++n) {
      if (!(res[n] == E(es[n]))) {
        return false;
      }
    }
    return true;
  }

  // r4 := r2; r4 := r4 << 3 (with r4 in [0, 7]); p := r4 + 16
  equiv_t scaled_copy() const {
    equiv_t env;
    env.assign(r4, lin_t(r2), top);
    scalar_t s;
    s += (lin_t(r4) >= z_number(0));
    s += (lin_t(r4) <= z_number(7));
    env.apply(OP_SHL, r4, r4, z_number(3), s);
    env.assign(p, lin_t(r4) + 16, top);
    return env;
  }
};
} // namespace

BOOST_FIXTURE_TEST_SUITE(affine_equivalents, equiv_fixture)

BOOST_AUTO_TEST_CASE(copy_shift_and_offset) {
  equiv_t env = scaled_copy();
  BOOST_TEST(equivalents_are(env, lin_t(r4), {L(8, r2)}));
  BOOST_TEST(equivalents_are(env, lin_t(p), {L(8, r2) + 16}));
  BOOST_TEST(equivalents_are(env, lin_t(p) + 8, {L(8, r2) + 24}));
  // nothing is known about t, and r2 is a root
  BOOST_TEST(equivalents_are(env, lin_t(t), {}));
  BOOST_TEST(equivalents_are(env, lin_t(r2), {}));
}

// Without a bound on r4, r4 << 3 may overflow 64 bits
BOOST_AUTO_TEST_CASE(shift_that_may_overflow_forgets) {
  equiv_t env;
  env.assign(r4, lin_t(r2), top);
  env.apply(OP_SHL, r4, r4, z_number(3), top);
  BOOST_TEST(equivalents_are(env, lin_t(r4), {}));
}

// r2 := r2 + 1 rewrites the definitions in terms of r2
BOOST_AUTO_TEST_CASE(increment_of_root_rewrites) {
  equiv_t env = scaled_copy();
  env.assign(r2, lin_t(r2) + 1, top);
  BOOST_TEST(equivalents_are(env, lin_t(r4), {L(8, r2) - 8}));
  BOOST_TEST(equivalents_are(env, lin_t(p), {L(8, r2) + 8}));
}

// Any other assignment to r2 forgets them; one to r4 forgets only r4's
BOOST_AUTO_TEST_CASE(reassignment_forgets) {
  equiv_t env = scaled_copy();
  env.assign(r4, lin_t(t), top);
  BOOST_TEST(equivalents_are(env, lin_t(r4), {lin_t(t)}));
  BOOST_TEST(equivalents_are(env, lin_t(p), {L(8, r2) + 16}));
  env.assign(r2, L(2, r2), top);
  BOOST_TEST(equivalents_are(env, lin_t(p), {}));
}

BOOST_AUTO_TEST_CASE(lattice) {
  equiv_t l = scaled_copy();
  equiv_t r;
  r.assign(p, L(8, r2) + 16, top);
  equiv_t j = l.join(r, top, top);
  BOOST_TEST(equivalents_are(j, lin_t(p), {L(8, r2) + 16}));
  BOOST_TEST(equivalents_are(j, lin_t(r4), {}));
  BOOST_TEST(l.leq(j, top, top));
  BOOST_TEST(r.leq(j, top, top));
  BOOST_TEST(!j.leq(l, top, top));

  // r2 == 2*t would make r2, a root on the left, defined
  equiv_t u;
  u.assign(r2, L(2, t), top);
  u.assign(r4, lin_t(t), top);
  equiv_t m = l.meet(u, top, top);
  BOOST_TEST(equivalents_are(m, lin_t(p), {L(8, r2) + 16}));
  BOOST_TEST(equivalents_are(m, lin_t(r2), {}));
}

BOOST_AUTO_TEST_SUITE_END()

// The Boost.Test log goes to stderr: see the header comment. ctest passes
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
    args.push_back(argv[idx]);
  }
  char log_sink[] = "--log_sink=stderr";
  char report_sink[] = "--report_sink=stderr";
  args.push_back(log_sink);
  args.push_back(report_sink);
  return boost::unit_test::unit_test_main(
      &init_unit_test, static_cast<int>(args.size()), args.data());
}
