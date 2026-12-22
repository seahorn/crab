#pragma once

#include <crab/domains/fun_array/segment_expression_api.hpp>
#include <crab/numbers/bignums.hpp>

#include <boost/optional.hpp>
#include <cassert>
#include <type_traits>

namespace crab {
namespace domains {
namespace fun_array_impl {

/**
 * Bound expression a*x + k, with a != 0, or a constant k.
 *
 * It generalizes offset_expression (a = 1) to indices scaled by an element
 * size, e.g., 8*i for an array of 8-byte elements.
 *
 * Indices are integers. A comparison not decided syntactically is asked to
 * the scalar domain after dividing the difference by the gcd of its
 * coefficients, so that a domain of unit-coefficient constraints (e.g.,
 * zones) can decide it. E.g., 8*i == 64 is asked as i == 8, and
 * 8*i < 8*j + 4 as i - j <= 0. If the gcd does not divide the constant of
 * an equality then the equality is false: 8*i == 4 never holds.
 **/
template <class ScalarDom>
class scaled_offset_expression final
    : public segment_expression_api<scaled_offset_expression<ScalarDom>,
                                    ScalarDom> {
public:
  using scaled_offset_expression_t = scaled_offset_expression<ScalarDom>;
  using variable_t = typename ScalarDom::variable_t;
  using variable_vector_t = typename ScalarDom::variable_vector_t;
  using linear_expression_t = typename ScalarDom::linear_expression_t;
  using linear_constraint_t = typename ScalarDom::linear_constraint_t;
  using number_t = typename ScalarDom::number_t;

  static_assert(std::is_same<number_t, ikos::z_number>::value,
                "scaled_offset_expression requires integer numbers");

private:
  boost::optional<variable_t> m_var;
  // Zero iff m_var is none
  number_t m_a;
  number_t m_k;

  scaled_offset_expression(boost::optional<variable_t> x, number_t a,
                           number_t k)
      : m_var(x), m_a(a), m_k(k) {}

  // Whether s entails d <= c, with d not constant. If d = g*t + m with t
  // of integer coefficients then d <= c iff t <= floor((c - m) / g).
  static bool entails_leq(const linear_expression_t &d, number_t c,
                          const ScalarDom &s) {
    number_t g = coefficients_gcd(d);
    return s.entails(divided_terms(d, g) <= (c - d.constant()).floor_div(g));
  }

  // Whether s entails d == 0, with d not constant and the gcd of its
  // coefficients dividing its constant
  static bool entails_eq_zero(const linear_expression_t &d,
                              const ScalarDom &s) {
    number_t g = coefficients_gcd(d);
    assert(d.constant() % g == number_t(0));
    return s.entails(
        linear_constraint_t(divided_terms(d, g) + d.constant() / g,
                            linear_constraint_t::EQUALITY));
  }

  linear_expression_t minus(const scaled_offset_expression_t &o) const {
    return to_linear_expression() - o.to_linear_expression();
  }

public:
  static boost::optional<scaled_offset_expression_t>
  make(const linear_expression_t &e) {
    if (e.is_constant()) {
      return scaled_offset_expression_t(boost::none, number_t(0),
                                        e.constant());
    }
    if (e.size() == 1) {
      auto it = e.begin();
      return scaled_offset_expression_t(it->second, it->first, e.constant());
    }
    return boost::none;
  }

  linear_expression_t to_linear_expression() const override {
    if (m_var) {
      return linear_expression_t(m_a, *m_var) + m_k;
    } else {
      return linear_expression_t(m_k);
    }
  }

  bool is_constant() const override { return !m_var; }

  boost::optional<number_t> constant() const override {
    if (m_var) {
      return boost::none;
    }
    return m_k;
  }

  boost::optional<variable_t> variable() const override { return m_var; }

  // The a in a*x + k, zero if constant
  number_t coefficient() const { return m_a; }

  bool mentions(const variable_t &x) const override {
    return m_var && *m_var == x;
  }

  boost::optional<scaled_offset_expression_t>
  substitute(const variable_t &x, const linear_expression_t &e) const override {
    if (!mentions(x)) {
      return *this;
    }
    return make(e * m_a + m_k);
  }

  scaled_offset_expression_t rename(const variable_vector_t &from,
                                    const variable_vector_t &to) const override {
    assert(from.size() == to.size());
    if (m_var) {
      for (unsigned i = 0, n = from.size(); i < n; ++i) {
        if (from[i] == *m_var) {
          return scaled_offset_expression_t(to[i], m_a, m_k);
        }
      }
    }
    return *this;
  }

  scaled_offset_expression_t shifted(number_t k) const override {
    return scaled_offset_expression_t(m_var, m_a, m_k + k);
  }

  boolean_value is_eq(const scaled_offset_expression_t &o,
                      const ScalarDom &s) const override {
    linear_expression_t d = minus(o);
    if (d.is_constant()) {
      return d.constant() == number_t(0) ? boolean_value::get_true()
                                         : boolean_value::get_false();
    }
    if (d.constant() % coefficients_gcd(d) != number_t(0)) {
      return boolean_value::get_false();
    }
    if (entails_eq_zero(d, s)) {
      return boolean_value::get_true();
    }
    if (entails_leq(d, number_t(-1), s) || entails_leq(-d, number_t(-1), s)) {
      return boolean_value::get_false();
    }
    return boolean_value::top();
  }

  boolean_value is_lt(const scaled_offset_expression_t &o,
                      const ScalarDom &s) const override {
    linear_expression_t d = minus(o);
    if (d.is_constant()) {
      return d.constant() < number_t(0) ? boolean_value::get_true()
                                        : boolean_value::get_false();
    }
    if (entails_leq(d, number_t(-1), s)) {
      return boolean_value::get_true();
    }
    if (entails_leq(-d, number_t(0), s)) {
      return boolean_value::get_false();
    }
    return boolean_value::top();
  }

  boolean_value is_le(const scaled_offset_expression_t &o,
                      const ScalarDom &s) const override {
    linear_expression_t d = minus(o);
    if (d.is_constant()) {
      return d.constant() <= number_t(0) ? boolean_value::get_true()
                                         : boolean_value::get_false();
    }
    if (entails_leq(d, number_t(0), s)) {
      return boolean_value::get_true();
    }
    if (entails_leq(-d, number_t(-1), s)) {
      return boolean_value::get_false();
    }
    return boolean_value::top();
  }

  bool operator==(const scaled_offset_expression_t &o) const override {
    return m_var == o.m_var && m_a == o.m_a && m_k == o.m_k;
  }

  // Constants first, then by variable, then by coefficient, then by offset
  bool operator<(const scaled_offset_expression_t &o) const override {
    if (m_var != o.m_var) {
      if (!m_var || !o.m_var) {
        return !m_var;
      }
      return *m_var < *o.m_var;
    }
    if (m_a != o.m_a) {
      return m_a < o.m_a;
    }
    return m_k < o.m_k;
  }

  void write(crab_os &o) const override {
    if (!m_var) {
      o << m_k;
      return;
    }
    if (m_a == number_t(-1)) {
      o << "-";
    } else if (m_a != number_t(1)) {
      o << m_a << "*";
    }
    o << *m_var;
    if (m_k > 0) {
      o << "+" << m_k;
    } else if (m_k < 0) {
      o << m_k;
    }
  }
};

template <class ScalarDom>
inline crab_os &operator<<(crab_os &o,
                           const scaled_offset_expression<ScalarDom> &e) {
  e.write(o);
  return o;
}

} // end namespace fun_array_impl
} // end namespace domains
} // end namespace crab
