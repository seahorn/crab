#pragma once

#include <crab/domains/fun_array/equivalent_expressions_api.hpp>
#include <crab/numbers/bignums.hpp>

#include <algorithm>
#include <boost/optional.hpp>
#include <map>
#include <type_traits>
#include <vector>

namespace crab {
namespace domains {
namespace fun_array_impl {

/**
 * Equalities x == a*y + k, with a != 0, from the assignments that copy,
 * scale or shift a variable: x := y, x := a*y + k, x := y << n. E.g., after
 * r4 := r2; r4 := r4 << 3; p := r4, it knows r4 == 8*r2 and p == 8*r2, and
 * the equivalent of an index p + 16 is 8*r2 + 16.
 *
 * Every definition is in terms of a root: a variable that has no
 * definition itself. An assignment to a root rewrites its dependents when
 * it is x := x + k and forgets them otherwise; any other statement on x
 * forgets x's definition and its dependents.
 **/
template <class Expr, class ScalarDom>
class affine_equivalent_expressions final
    : public equivalent_expressions_api<
          affine_equivalent_expressions<Expr, ScalarDom>, Expr, ScalarDom> {
  using env_t = affine_equivalent_expressions<Expr, ScalarDom>;
  using api_t = equivalent_expressions_api<env_t, Expr, ScalarDom>;

public:
  using typename api_t::linear_constraint_system_t;
  using typename api_t::linear_expression_t;
  using typename api_t::number_t;
  using typename api_t::variable_t;
  using typename api_t::variable_vector_t;

  static_assert(std::is_same<number_t, ikos::z_number>::value,
                "affine_equivalent_expressions requires integer numbers");

private:
  // a*root + k
  struct definition {
    variable_t root;
    number_t a;
    number_t k;

    bool operator==(const definition &o) const {
      return root == o.root && a == o.a && k == o.k;
    }
    linear_expression_t to_linear_expression() const {
      return linear_expression_t(a, root) + k;
    }
  };

  std::map<variable_t, definition> m_defs;

  // e with every defined variable replaced by its definition.
  // E.g., with p == 8*r2, p + q + 16 becomes 8*r2 + q + 16.
  linear_expression_t rewrite(const linear_expression_t &e) const {
    linear_expression_t res(e.constant());
    for (auto const &kv : e) {
      auto it = m_defs.find(kv.second);
      if (it != m_defs.end()) {
        res = res + it->second.to_linear_expression() * kv.first;
      } else {
        res = res + linear_expression_t(kv.first, kv.second);
      }
    }
    return res;
  }

  // e as a*y + k, if it has one variable.
  // E.g., 8*r2 + 16 is (r2, 8, 16); r2 + q and 16 have no such form.
  static boost::optional<definition>
  as_definition(const linear_expression_t &e) {
    if (e.size() != 1) {
      return boost::none;
    }
    auto it = e.begin();
    return definition{it->second, it->first, e.constant()};
  }

  // Forget x's definition and the definitions in terms of x.
  // E.g., forgetting r2 in {r4 == 8*r2, p == 8*r2, q == t} leaves
  // {q == t}; forgetting r4 leaves {p == 8*r2, q == t}.
  void forget_one(const variable_t &x) {
    m_defs.erase(x);
    for (auto it = m_defs.begin(); it != m_defs.end();) {
      if (it->second.root == x) {
        it = m_defs.erase(it);
      } else {
        ++it;
      }
    }
  }

  // Whether some definition is in terms of x.
  // E.g., r2 is a root of {p == 8*r2}; p is not.
  bool is_root(const variable_t &x) const {
    return std::any_of(m_defs.begin(), m_defs.end(),
                       [&x](auto const &kv) { return kv.second.root == x; });
  }

  // Whether y << n is y * 2^n: s proves that it does not overflow y's
  // bitwidth, read as signed or unsigned.
  // E.g., with y of 64 bits, y in [0, 7] and n = 3: yes; y unbounded: no.
  static bool shift_is_multiplication(const variable_t &y, number_t n,
                                      const ScalarDom &s) {
    auto ty = y.get_type();
    if (ty.is_math_integer()) {
      return n >= number_t(0);
    }
    if (!ty.is_fixed_width_integer() || n < number_t(0)) {
      return false;
    }
    number_t w(static_cast<int64_t>(ty.get_integer_bitwidth()));
    if (n >= w) {
      return false;
    }
    // y in [-2^(w-1-n), 2^(w-1-n) - 1]
    number_t limit = number_t(1) << (w - number_t(1) - n);
    auto r = s.at(y);
    return r.lb().is_finite() && r.ub().is_finite() &&
           *r.lb().number() >= -limit && *r.ub().number() <= limit - 1;
  }

public:
  // The expression i becomes with the definitions, if it changes and is a
  // bound expression.
  // E.g., with p == 8*r2: p + 16 gives {8*r2 + 16}; q gives {}.
  std::vector<Expr> equivalents(const linear_expression_t &i,
                                const ScalarDom &) const override {
    linear_expression_t e = rewrite(i);
    if (e.equal(i)) {
      return {};
    }
    if (auto ee = Expr::make(e)) {
      return {*ee};
    }
    return {};
  }

  void set_to_top() override { m_defs.clear(); }
  bool is_top() const override { return m_defs.empty(); }

  // Every definition of o is in this.
  // E.g., {p == 8*r2, q == t} <= {p == 8*r2}, but not the converse.
  bool leq(const env_t &o, const ScalarDom &,
           const ScalarDom &) const override {
    return std::all_of(o.m_defs.begin(), o.m_defs.end(), [this](auto const &kv) {
      auto it = m_defs.find(kv.first);
      return it != m_defs.end() && it->second == kv.second;
    });
  }

  // The definitions both sides have.
  // E.g., {p == 8*r2, q == t} | {p == 8*r2, q == u} is {p == 8*r2}.
  env_t join(const env_t &o, const ScalarDom &,
             const ScalarDom &) const override {
    env_t res;
    for (auto const &kv : m_defs) {
      auto it = o.m_defs.find(kv.first);
      if (it != o.m_defs.end() && it->second == kv.second) {
        res.m_defs.insert(kv);
      }
    }
    return res;
  }

  // This side's definitions, and those of o that keep every definition in
  // terms of a root.
  // E.g., {p == 8*r2} & {q == t, r2 == 2*u} is {p == 8*r2, q == t}:
  // r2 == 2*u would make r2 both a root and defined.
  env_t meet(const env_t &o, const ScalarDom &,
             const ScalarDom &) const override {
    env_t res(*this);
    for (auto const &kv : o.m_defs) {
      if (res.m_defs.count(kv.first) == 0 && !res.is_root(kv.first) &&
          res.m_defs.count(kv.second.root) == 0) {
        res.m_defs.insert(kv);
      }
    }
    return res;
  }

  // The join: definitions are only lost, so the iterates stabilize.
  // E.g., {p == 8*r2} || {p == 8*r2 - 8} is {}.
  env_t widening(const env_t &o, const ScalarDom &s,
                 const ScalarDom &s_o) const override {
    return join(o, s, s_o);
  }

  // x := e. e is rewritten with the definitions before x's are dropped.
  // E.g., r4 := r2 gives r4 == r2, then r4 := 8*r4 gives r4 == 8*r2, then
  // p := r4 + 16 gives p == 8*r2 + 16, then r2 := r2 + 1 gives
  // r4 == 8*r2 - 8 and p == 8*r2 + 8, and then r2 := t forgets both.
  void assign(const variable_t &x, const linear_expression_t &e,
              const ScalarDom &) override {
    linear_expression_t re = rewrite(e);
    auto d = as_definition(re);
    if (d && d->root == x && d->a == number_t(1)) {
      // x := x + k on a root: its dependents a*x + c become a*x + c - a*k
      for (auto &kv : m_defs) {
        if (kv.second.root == x) {
          kv.second.k = kv.second.k - kv.second.a * d->k;
        }
      }
      return;
    }
    forget_one(x);
    if (d && d->root != x) {
      m_defs.emplace(x, *d);
    }
  }

  // x := y << k is x := (2^k)*y when it does not overflow (see
  // shift_is_multiplication); any other operation forgets x.
  // E.g., with r4 == r2 and r4 in [0, 7], r4 := r4 << 3 gives r4 == 8*r2;
  // r4 := r4 & 7 forgets r4.
  void apply(bitwise_operation_t op, const variable_t &x, const variable_t &y,
             number_t k, const ScalarDom &s) override {
    if (op == OP_SHL && shift_is_multiplication(y, k, s)) {
      assign(x, linear_expression_t(number_t(1) << k, y), s);
    } else {
      forget_one(x);
    }
  }

  // Guards define no variable.
  // E.g., p <= 64 leaves {p == 8*r2} unchanged.
  void assume(const linear_constraint_system_t &,
              const ScalarDom &) override {}

  // E.g., forgetting {r2} in {p == 8*r2, q == t} leaves {q == t}.
  void forget(const variable_vector_t &xs) override {
    for (auto const &x : xs) {
      forget_one(x);
    }
  }

  // Keep the definitions whose variable and root are both in xs.
  // E.g., projecting {p == 8*r2, q == t} on {p, r2, q} gives {p == 8*r2}.
  void project(const variable_vector_t &xs) override {
    auto keep = [&xs](const variable_t &v) {
      return std::find(xs.begin(), xs.end(), v) != xs.end();
    };
    for (auto it = m_defs.begin(); it != m_defs.end();) {
      if (!keep(it->first) || !keep(it->second.root)) {
        it = m_defs.erase(it);
      } else {
        ++it;
      }
    }
  }

  // E.g., renaming r2 to s2 in {p == 8*r2} gives {p == 8*s2}.
  void rename(const variable_vector_t &from,
              const variable_vector_t &to) override {
    auto renamed = [&](const variable_t &v) {
      for (unsigned i = 0, n = from.size(); i < n; ++i) {
        if (from[i] == v) {
          return to[i];
        }
      }
      return v;
    };
    std::map<variable_t, definition> defs;
    for (auto const &kv : m_defs) {
      definition d = kv.second;
      d.root = renamed(d.root);
      defs.emplace(renamed(kv.first), d);
    }
    m_defs = std::move(defs);
  }

  // E.g., {p == 8*r2, r4 == 8*r2}
  void write(crab_os &o) const override {
    o << "{";
    bool first = true;
    for (auto const &kv : m_defs) {
      o << (first ? "" : ", ") << kv.first
        << " == " << kv.second.to_linear_expression();
      first = false;
    }
    o << "}";
  }
};

} // end namespace fun_array_impl
} // end namespace domains
} // end namespace crab
