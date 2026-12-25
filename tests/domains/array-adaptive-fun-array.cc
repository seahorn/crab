// Tests for array_adaptive with fun_array as summary domain on whole
// programs: each test builds a CFG and runs the Crab fixpoint on it.
// array_adaptive keeps a cell per constant offset; once an array is accessed
// at a variable offset, its cells become elements of a fun_array
// segmentation, each at its own offset.
//
// Nothing is printed to standard output unless --print-invariants is given:
// the Boost.Test log goes to stderr (tests/run_tests.sh diffs stdout against
// a golden file) and ctest checks the exit code.
#define BOOST_TEST_MODULE array_adaptive_fun_array_fixpoint
#define BOOST_TEST_ALTERNATIVE_INIT_API
#define BOOST_TEST_NO_MAIN
#include <boost/test/included/unit_test.hpp>

#include "../crab_lang.hpp"
#include <crab/analysis/fwd_analyzer.hpp>
#include <crab/domains/array_adaptive.hpp>
#include <crab/domains/fun_array.hpp>
#include <crab/domains/split_dbm.hpp>
#include <crab/support/os.hpp>

#include <map>
#include <memory>
#include <string>
#include <vector>

using namespace crab::cfg;
using namespace crab::cfg_impl;
using namespace crab::domains;
using namespace ikos;

namespace {
using scalar_t = split_dbm_domain<z_number, varname_t>;
using dom_t = array_adaptive_domain<scalar_t, ArrayAdaptDefaultParams,
                                    fun_array<scalar_t>>;
using var_t = dom_t::variable_t;
using lin_t = dom_t::linear_expression_t;
using cst_t = dom_t::linear_constraint_t;

// Set by --print-invariants
bool print_invariants = false;
// Set by --delay-widening N: the number of joins at a loop head before
// widening
unsigned widening_delay = crab::fixpoint_parameters().get_widening_delay();

void print(const std::string &name, const dom_t &d) {
  if (print_invariants) {
    crab::outs() << name << " = " << d << "\n";
  }
}

lin_t k(int x) { return lin_t(z_number(x)); }

struct fixture {
  variable_factory_t vfac;
  var_t A, i, n, x32, x64, q;
  fixture()
      : A(vfac["A"], crab::ARR_INT_TYPE, 64), i(vfac["i"], crab::INT_TYPE, 64),
        n(vfac["n"], crab::INT_TYPE, 64), x32(vfac["x32"], crab::INT_TYPE, 32),
        x64(vfac["x64"], crab::INT_TYPE, 64), q(vfac["q"], crab::INT_TYPE, 64) {}

  // The invariants of each block: "b" at its entry, "b.post" at its exit
  std::map<std::string, dom_t> analyze(z_cfg_t &cfg) {
    if (print_invariants) {
      crab::outs() << cfg << "\n";
    }
    using analyzer_t = crab::analyzer::intra_fwd_analyzer<z_cfg_ref_t, dom_t>;
    z_cfg_ref_t cfg_ref(cfg);
    crab::fixpoint_parameters params;
    params.get_widening_delay() = widening_delay;
    analyzer_t a(cfg_ref, dom_t(), nullptr, params);
    analyzer_t::assumption_map_t assumptions;
    a.run(cfg.entry(), dom_t(), assumptions);
    std::map<std::string, dom_t> res;
    for (auto const &bb : cfg) {
      res.emplace(bb.label(), a.get_pre(bb.label()));
      res.emplace(bb.label() + ".post", a.get_post(bb.label()));
    }
    return res;
  }

  // x := A[idx] of size (4 or 8) bytes in a copy of d, with the
  // constraints csts, entails x == val
  bool loads(const dom_t &d, int size, const lin_t &idx,
             std::vector<cst_t> csts, int val) const {
    const var_t &x = size == 4 ? x32 : x64;
    dom_t t(d);
    for (auto const &c : csts) {
      t += c;
    }
    t.array_load(x, A, k(size), idx);
    return t.entails(cst_t(lin_t(x) - val, cst_t::EQUALITY));
  }
};

// 0 <= q <= hi
std::vector<cst_t> between(const var_t &q, int lo, int hi) {
  return {cst_t(lin_t(z_number(lo)) - q, cst_t::INEQUALITY),
          cst_t(lin_t(q) - hi, cst_t::INEQUALITY)};
}
} // namespace

BOOST_FIXTURE_TEST_SUITE(byte_offsets, fixture)

// Fig. 2 with 4-byte elements:
//   i := 0; while (i < n) { A[i] := 0 (4 bytes); i := i + 4; }
// The first iteration stores at the constant 0, a cell; the second, at
// i in [4, ..], summarizes A. At the exit A[4*q] == 0 for 0 <= 4*q < i.
BOOST_AUTO_TEST_CASE(initialization_every_4_bytes) {
  auto cfg = std::make_unique<z_cfg_t>("entry", "exit");
  z_basic_block_t &entry = cfg->insert("entry");
  z_basic_block_t &head = cfg->insert("head");
  z_basic_block_t &body = cfg->insert("body");
  z_basic_block_t &exit = cfg->insert("exit");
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

  const dom_t &out = inv.at("exit.post");
  cst_t n_ge_8(-lin_t(n) + 8, cst_t::INEQUALITY);
  BOOST_TEST(loads(out, 4, k(0), {n_ge_8}, 0));
  BOOST_TEST(loads(out, 4, k(4), {n_ge_8}, 0));
  // nothing is known at or after i
  BOOST_TEST(!loads(out, 4, lin_t(i), {}, 0));
}

// The same with 8-byte elements, up to a constant end:
//   i := 0; while (i < 64) { A[i] := 1 (8 bytes); i := i + 8; }
// At the exit the 8 elements are 1, and A[64] is unknown.
BOOST_AUTO_TEST_CASE(initialization_every_8_bytes) {
  auto cfg = std::make_unique<z_cfg_t>("entry", "exit");
  z_basic_block_t &entry = cfg->insert("entry");
  z_basic_block_t &head = cfg->insert("head");
  z_basic_block_t &body = cfg->insert("body");
  z_basic_block_t &exit = cfg->insert("exit");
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
  BOOST_TEST(loads(out, 8, lin_t(z_number(8), q), between(q, 0, 7), 1));
  BOOST_TEST(!loads(out, 8, k(64), {}, 1));
}

// Four cells of 8 bytes, then a loop writing after them:
//   A[0] := 1; A[8] := 2; A[16] := 3; A[24] := 4 (8 bytes);
//   i := 32; while (i < n) { A[i] := 0 (8 bytes); i := i + 8; }
// The cells keep their values in the summary, and the loop's elements are 0.
BOOST_AUTO_TEST_CASE(cells_then_loop) {
  auto cfg = std::make_unique<z_cfg_t>("entry", "exit");
  z_basic_block_t &entry = cfg->insert("entry");
  z_basic_block_t &head = cfg->insert("head");
  z_basic_block_t &body = cfg->insert("body");
  z_basic_block_t &exit = cfg->insert("exit");
  entry >> head;
  head >> body;
  body >> head;
  head >> exit;
  entry.array_store(A, 0, 1, 8);
  entry.array_store(A, 8, 2, 8);
  entry.array_store(A, 16, 3, 8);
  entry.array_store(A, 24, 4, 8);
  entry.assign(i, 32);
  body.assume(lin_t(i) <= lin_t(n) - 1);
  body.array_store(A, i, 0, 8);
  body.add(i, i, 8);
  exit.assume(lin_t(i) >= lin_t(n));

  auto inv = analyze(*cfg);
  print("cells then loop head", inv.at("head"));
  print("cells then loop exit", inv.at("exit.post"));

  const dom_t &out = inv.at("exit.post");
  BOOST_TEST(loads(out, 8, k(0), {}, 1));
  BOOST_TEST(loads(out, 8, k(8), {}, 2));
  BOOST_TEST(loads(out, 8, k(16), {}, 3));
  BOOST_TEST(loads(out, 8, k(24), {}, 4));
  cst_t n_ge_48(-lin_t(n) + 48, cst_t::INEQUALITY);
  BOOST_TEST(loads(out, 8, k(32), {n_ge_48}, 0));
  BOOST_TEST(loads(out, 8, k(40), {n_ge_48}, 0));
  BOOST_TEST(!loads(out, 8, lin_t(i), {}, 0));
}

BOOST_AUTO_TEST_SUITE_END()

// Keep stdout empty unless --print-invariants is given: the golden-output
// harness (tests/run_tests.sh) diffs the standard output of every test
// binary, so the whole Boost.Test log is routed to stderr. ctest passes
// --disable-warnings, which Boost.Test would reject, so it is translated
// into the crab flag it stands for. --verbose N (3 shows each join and
// widening of the fixpoint) and --log TAG (e.g. array-adaptive) are crab's;
// --delay-widening N sets the fixpoint's widening delay.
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
    if (arg == "--verbose" && a + 1 < argc) {
      crab::CrabEnableVerbosity(std::stoul(argv[++a]));
      continue;
    }
    if (arg == "--delay-widening" && a + 1 < argc) {
      widening_delay = std::stoul(argv[++a]);
      continue;
    }
    if (arg == "--log" && a + 1 < argc) {
      crab::CrabEnableLog(argv[++a]);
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
