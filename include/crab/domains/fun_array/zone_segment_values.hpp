#pragma once

#include <crab/domains/flat_boolean_domain.hpp>
#include <crab/domains/fun_array/segment_value_api.hpp>
#include <crab/domains/split_dbm.hpp>
#include <crab/types/variable.hpp>

#include <algorithm>
#include <set>
#include <cassert>
#include <utility>

namespace crab {
namespace domains {
namespace fun_array_impl {

/**
 * Segment values: universally quantified invariants over one index.
 *
 * The value of a segment [l, h) is a zones state (split_dbm, in split
 * normal form) that stands for
 *
 *   forall j in [l, h). phi(A[j], B[j], ..., j, scalars)
 *
 * over
 *  - the array variables of the group: in phi, A stands for A[j], the
 *    element at index j;
 *  - the index placeholder (m_index), which stands for j itself;
 *  - scalars brought in by loads, stores and singleton.
 *
 * For instance:
 *   A == 0      forall j in [l, h). A[j] == 0
 *   A == B      forall j in [l, h). A[j] == B[j]
 *   A == j      forall j in [l, h). A[j] == j   (needs the index placeholder)
 *   A <= t      forall j in [l, h). A[j] <= t, for a scalar t
 *
 * Only one index is quantified: invariants relating two elements of the
 * same segment, such as sortedness (forall j1 < j2. A[j1] <= A[j2]), need a
 * different value domain.
 *
 * Array variables never reach the scalar domain, so using them in phi
 * cannot clash with scalar constraints.
 *
 * Boolean arrays are in a second component, a flat boolean state
 * (flat_boolean_domain) where B stands for B[j]: B true means
 * forall j in [l, h). B[j], B false means none of them is, and no fact
 * means nothing is known.
 **/
template <class ScalarDom>
class zone_segment_values final
    : public segment_value_api<zone_segment_values<ScalarDom>, ScalarDom> {
public:
  using zone_segment_values_t = zone_segment_values<ScalarDom>;
  using number_t = typename ScalarDom::number_t;
  using varname_t = typename ScalarDom::varname_t;
  using variable_t = typename ScalarDom::variable_t;
  using variable_vector_t = typename ScalarDom::variable_vector_t;
  using linear_expression_t = typename ScalarDom::linear_expression_t;
  using linear_constraint_t = typename ScalarDom::linear_constraint_t;
  using linear_constraint_system_t =
      typename ScalarDom::linear_constraint_system_t;
  using zones_t = split_dbm_domain<number_t, varname_t>;
  using bools_t = flat_boolean_domain<number_t, varname_t>;

private:
  // The quantified index j. Only needed to relate an element to its own
  // index (e.g., A[j] == j); invariants such as A[j] == 0 or A[j] == B[j]
  // do not mention it. It is a ghost variable named after an array of the
  // group. The name is not canonical: two values may call j differently
  // (A$j and B$j, e.g. after two groups merge), so every binary operation
  // first renames the other value's j to this one's (aligned_state).
  variable_t m_index;
  zones_t m_state;
  // The elements of the boolean arrays of the group
  bools_t m_bools;

  zone_segment_values(variable_t index, zones_t state, bools_t bools)
      : m_index(index), m_state(std::move(state)), m_bools(std::move(bools)) {
    if (m_state.is_bottom() || m_bools.is_bottom()) {
      m_state.set_to_bottom();
      m_bools.set_to_bottom();
    }
  }

  // o's state, with o's index renamed to this value's
  zones_t aligned_state(const zone_segment_values_t &o) const {
    if (o.m_index == m_index) {
      return o.m_state;
    }
    zones_t res(o.m_state);
    res.rename({o.m_index}, {m_index});
    return res;
  }

  zone_segment_values_t with_state(zones_t state, bools_t bools) const {
    return zone_segment_values_t(m_index, std::move(state), std::move(bools));
  }

  static bool is_bool_array(const variable_t &a) {
    return a.get_type().is_bool_array();
  }

  // What s knows about the boolean val: true if it is a constant >= 1 or a
  // variable s proves true, false if a constant < 1 or a variable s proves
  // false
  static boolean_value bool_value_of(const linear_expression_t &val,
                                     const ScalarDom &s) {
    if (val.is_constant()) {
      return val.constant() >= number_t(1) ? boolean_value::get_true()
                                           : boolean_value::get_false();
    }
    if (auto v = val.get_variable()) {
      // v is true if v false is unsatisfiable, and conversely
      ScalarDom t(s);
      t.assume_bool(*v, true /*negated*/);
      if (t.is_bottom()) {
        return boolean_value::get_true();
      }
      ScalarDom f(s);
      f.assume_bool(*v, false);
      if (f.is_bottom()) {
        return boolean_value::get_false();
      }
    }
    return boolean_value::top();
  }

  // The scalars tracked by m_state: neither arrays nor the index
  variable_vector_t scalars(const zones_t &state) const {
    const variable_vector_t tracked = state.tracked_variables();
    variable_vector_t res;
    res.reserve(tracked.size());
    for (auto const &v : tracked) {
      if (!v.get_type().is_array() && !(v == m_index)) {
        res.push_back(v);
      }
    }
    return res;
  }

  // What s knows about vars
  static linear_constraint_system_t project(const ScalarDom &s,
                                            const variable_vector_t &vars) {
    ScalarDom t(s);
    t.project(vars);
    return t.to_linear_constraint_system();
  }

public:
  // The index placeholder of a group, named after its representative array
  static variable_t make_index_placeholder(const variable_t &representative) {
    auto &vfac =
        const_cast<varname_t *>(&(representative.name()))->get_var_factory();
    return variable_t(vfac.get_or_insert_varname(representative.name(), "$j"),
                      variable_type(MATH_INT_TYPE));
  }

  // Top
  explicit zone_segment_values(const variable_t &index) : m_index(index) {}

  // Top, for a group whose representative array is a
  static zone_segment_values_t make_top_for(const variable_t &a) {
    return zone_segment_values_t(make_index_placeholder(a));
  }

  zone_segment_values_t make_bottom() const override {
    return zone_segment_values_t(m_index, zones_t(true), bools_t());
  }
  zone_segment_values_t make_top() const override {
    return zone_segment_values_t(m_index);
  }
  void set_to_bottom() override {
    m_state.set_to_bottom();
    m_bools.set_to_bottom();
  }
  void set_to_top() override {
    m_state.set_to_top();
    m_bools.set_to_top();
  }
  bool is_bottom() const override { return m_state.is_bottom(); }
  bool is_top() const override { return m_state.is_top() && m_bools.is_top(); }

  bool operator<=(const zone_segment_values_t &o) const override {
    if (is_bottom()) {
      return true;
    }
    if (o.is_bottom()) {
      return false;
    }
    return m_state <= aligned_state(o) && m_bools <= o.m_bools;
  }
  // The join and widening of the boolean component would mix in the facts
  // of a bottom input, which says nothing: bottom is handled first
  zone_segment_values_t
  operator|(const zone_segment_values_t &o) const override {
    if (is_bottom()) {
      return with_state(aligned_state(o), o.m_bools);
    }
    if (o.is_bottom()) {
      return *this;
    }
    return with_state(m_state | aligned_state(o), m_bools | o.m_bools);
  }
  zone_segment_values_t
  operator&(const zone_segment_values_t &o) const override {
    return with_state(m_state & aligned_state(o), m_bools & o.m_bools);
  }
  zone_segment_values_t
  operator||(const zone_segment_values_t &o) const override {
    if (is_bottom()) {
      return with_state(aligned_state(o), o.m_bools);
    }
    if (o.is_bottom()) {
      return *this;
    }
    return with_state(m_state || aligned_state(o), m_bools || o.m_bools);
  }
  zone_segment_values_t
  operator&&(const zone_segment_values_t &o) const override {
    return with_state(m_state && aligned_state(o), m_bools && o.m_bools);
  }

  // What holds for every index of [l,h) holds for every index of its parts
  std::pair<zone_segment_values_t, zone_segment_values_t>
  split() const override {
    return {*this, *this};
  }
  zone_segment_values_t
  merge(const zone_segment_values_t &right) const override {
    return *this | right;
  }
  // E.g., A == 0 with j == i and A == 0 with j >= i + 1 say the same about
  // the elements
  bool same_elements(const zone_segment_values_t &o) const override {
    if (is_bottom() || o.is_bottom()) {
      return is_bottom() && o.is_bottom();
    }
    zones_t l(m_state), r(aligned_state(o));
    variable_vector_t arrays;
    for (auto const *s : {&l, &r}) {
      for (auto const &v : s->tracked_variables()) {
        if (v.get_type().is_array() &&
            std::find(arrays.begin(), arrays.end(), v) == arrays.end()) {
          arrays.push_back(v);
        }
      }
    }
    l.project(arrays);
    r.project(arrays);
    return l <= r && r <= l && m_bools <= o.m_bools && o.m_bools <= m_bools;
  }
  zone_segment_values_t
  singleton(const linear_expression_t &i) const override {
    zone_segment_values_t r(*this);
    r.m_state += linear_constraint_t(linear_expression_t(m_index) - i,
                                     linear_constraint_t::EQUALITY);
    return r;
  }

  // The element becomes val, and the value imports what s knows about the
  // scalars related to the element:
  //  1. A := val in the zone;
  //  2. meet with all of s, so that closure relates the element to every
  //     scalar s relates to val, directly or through others;
  //  3. project back onto the arrays, the index, the scalars the value
  //     already mentioned (val's included) and the scalars now in a
  //     constraint with the element; the rest of s is dropped.
  //
  // E.g., with t == i + 2 in s and j == i in the value (from singleton),
  // A[i] := t gives A == j + 2. With lo == m - 1 in s, A[i] := lo gives
  // A == m - 1: m is kept because closure relates it to A, although
  // neither val nor the value mentioned it.
  //
  // For a boolean array, the element becomes what s knows about val.
  void store(const variable_t &a, const linear_expression_t &val,
             const ScalarDom &s) override {
    if (is_bool_array(a)) {
      if (!is_bottom()) {
        m_bools.set_bool(a, bool_value_of(val, s));
      }
      return;
    }
    m_state.assign(a, val);
    const variable_vector_t before = scalars(m_state);
    // This step is relatively expensive because s is the whole scalar state
    m_state += s.to_linear_constraint_system();
    if (m_state.is_bottom()) {
      return;
    }

    std::set<variable_t> keep(before.begin(), before.end());
    for (auto const &c : m_state.to_linear_constraint_system()) {
      bool with_element = false;
      for (auto const &v : c.variables()) {
        if (v == a) {
          with_element = true;
          break;
        }
      }
      if (with_element) {
        for (auto const &v : c.variables()) {
          keep.insert(v);
        }
      }
    }
    
    const variable_vector_t tracked = m_state.tracked_variables();
    variable_vector_t vars;
    vars.reserve(tracked.size());
    for (auto const &v : tracked) {
      if (v.get_type().is_array() || v == m_index || keep.count(v) > 0) {
        vars.push_back(v);
      }
    }
    m_state.project(vars);
  }

  void load(const variable_t &a, const variable_t &lhs,
            ScalarDom &s) override {
    if (is_bool_array(a)) {
      boolean_value v = m_bools.get_bool(a);
      if (v.is_true()) {
        s.assign_bool_cst(lhs, linear_constraint_t::get_true());
      } else if (v.is_false()) {
        s.assign_bool_cst(lhs, linear_constraint_t::get_false());
      }
      return;
    }
    zones_t t(m_state);
    t.assign(lhs, a);
    // Projecting on the scalars drops the arrays and the index
    t.project(scalars(t));
    s += t.to_linear_constraint_system();

    m_state += linear_constraint_t(linear_expression_t(a) - lhs,
                                   linear_constraint_t::EQUALITY);
  }

  bool mentions(const variable_t &x) const override {
    return m_state.is_tracked(x);
  }
  void forget_array(const variable_t &a) override {
    m_state -= a;
    m_bools -= a;
  }

  void assume(const linear_constraint_system_t &csts) override {
    m_state += csts;
  }
  // x := e, or, for boolean arrays, x := y with e the array y (the elements
  // of y become those of x)
  void assign(const variable_t &x, const linear_expression_t &e) override {
    if (is_bool_array(x)) {
      auto y = e.get_variable();
      if (y && is_bool_array(*y)) {
        m_bools.assign_bool_var(x, *y, false);
      } else {
        m_bools -= x;
      }
      return;
    }
    m_state.assign(x, e);
  }

  void forget(const variable_vector_t &scalars) override {
    m_state.forget(scalars);
  }
  void project(const variable_vector_t &keep) override {
    variable_vector_t vars;
    for (auto const &v : m_state.tracked_variables()) {
      if (v.get_type().is_array() || v == m_index ||
          std::find(keep.begin(), keep.end(), v) != keep.end()) {
        vars.push_back(v);
      }
    }
    m_state.project(vars);
  }
  // Renaming the index renames m_index too
  void rename(const variable_vector_t &from,
              const variable_vector_t &to) override {
    m_state.rename(from, to);
    m_bools.rename(from, to);
    for (unsigned k = 0, n = from.size(); k < n; ++k) {
      if (from[k] == m_index) {
        m_index = to[k];
      }
    }
  }
  void reduce(const ScalarDom &s) override {
    variable_vector_t vars = scalars(m_state);
    if (!vars.empty()) {
      m_state += project(s, vars);
    }
  }

  linear_constraint_system_t
  to_linear_constraint_system(const variable_t &j) const override {
    if (is_bottom()) {
      return linear_constraint_system_t(linear_constraint_t::get_false());
    }
    linear_constraint_system_t res;
    if (j == m_index) {
      res = m_state.to_linear_constraint_system();
    } else {
      zones_t state(m_state);
      state.rename({m_index}, {j});
      res = state.to_linear_constraint_system();
    }
    res += m_bools.to_linear_constraint_system();
    return res;
  }

  void write(crab_os &o) const override {
    m_state.write(o);
    if (!m_bools.is_top() && !is_bottom()) {
      o << " ";
      m_bools.write(o);
    }
  }
};

template <class ScalarDom>
inline crab_os &operator<<(crab_os &o,
                           const zone_segment_values<ScalarDom> &v) {
  v.write(o);
  return o;
}

} // end namespace fun_array_impl
} // end namespace domains
} // end namespace crab
