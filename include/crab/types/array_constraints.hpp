#pragma once

/**
 * Constraints over scalars and array elements, to export the invariants of
 * array domains (abstract_domain_api::to_array_constraint_system).
 *
 * An array constraint system is the conjunction of
 *  - a linear constraint system over scalars and ground elements;
 *  - universally quantified constraints over array elements.
 *
 * Elements are named by placeholder variables: an element A[index] of N
 * bytes stands for the N bytes of A at byte offset index. A placeholder
 * appears in linear constraints as a variable, and the element tables say
 * which element it stands for. For instance, with the ground element
 * c := A[0] (4 bytes),
 *
 *   c == x
 *
 * says that the 4 bytes of A at offset 0 hold the value of x.
 *
 * A quantified constraint is
 *
 *   forall i1 ... in. body
 *
 * Each binder ik ranges over the integers lk <= ik < uk that are multiples
 * of its step, and the body is a linear constraint system over
 * scalars, ground elements, the binders and its own elements, whose index
 * mentions binders. For instance, with the element A := A[j] (4 bytes),
 *
 *   forall j in [0, n), j a multiple of 4. A == 0
 *
 * says that the elements of A at offsets 0, 4, ..., below n are 0, and
 * with the elements A := A[i], B := B[k] (4 bytes),
 *
 *   forall i. forall k. A <= B
 *
 * says that every element of A is at most every element of B.
 *
 * The binders of a quantified constraint are independent: relations
 * between two indices, such as j1 < j2 for sortedness, go in the body.
 *
 * When printed, each placeholder is replaced by its element and the
 * conjuncts go one per line:
 *
 *   {x = A[0:4]}
 *   and forall j in [0, n) % 4. {A[j:4] = 0}
 **/

#include <crab/support/os.hpp>
#include <crab/types/linear_constraints.hpp>
#include <crab/types/variable.hpp>

#include <boost/optional.hpp>

#include <map>
#include <vector>

namespace crab {

template <typename Number, typename VariableName>
class array_constraint_system {
public:
  using number_t = Number;
  using varname_t = VariableName;
  using variable_t = variable<number_t, varname_t>;
  using linear_expression_t = ikos::linear_expression<number_t, varname_t>;
  using linear_constraint_t = ikos::linear_constraint<number_t, varname_t>;
  using linear_constraint_system_t =
      ikos::linear_constraint_system<number_t, varname_t>;
  using array_constraint_system_t =
      array_constraint_system<number_t, varname_t>;

  // The size bytes of array at byte offset index
  class element {
    variable_t m_array;
    linear_expression_t m_index;
    number_t m_size;

  public:
    element(const variable_t &array, const linear_expression_t &index,
            const number_t &size)
        : m_array(array), m_index(index), m_size(size) {}

    const variable_t &array() const { return m_array; }
    const linear_expression_t &index() const { return m_index; }
    const number_t &size() const { return m_size; }

    // A[i] for one byte, A[i:N] for N bytes
    void write(crab_os &o) const {
      o << m_array << "[" << m_index;
      if (m_size != number_t(1)) {
        o << ":" << m_size;
      }
      o << "]";
    }
  };

  using element_map_t = std::map<variable_t, element>;

  // A quantified index: lower <= index < upper, a multiple of step
  class binder {
    variable_t m_index;
    // Expressions equal to the lower bound (inclusive); none if unbounded
    std::vector<linear_expression_t> m_lower;
    // Expressions equal to the upper bound (exclusive); none if unbounded
    std::vector<linear_expression_t> m_upper;
    // No step: every integer of the range
    boost::optional<number_t> m_step;

    static void write_bound(crab_os &o,
                            const std::vector<linear_expression_t> &b,
                            const char *unbounded) {
      if (b.empty()) {
        o << unbounded;
      } else if (b.size() == 1) {
        o << b[0];
      } else {
        o << "{";
        for (std::size_t k = 0; k < b.size(); ++k) {
          o << (k > 0 ? ", " : "") << b[k];
        }
        o << "}";
      }
    }

  public:
    // Every integer
    explicit binder(const variable_t &index) : m_index(index) {}

    binder(const variable_t &index, std::vector<linear_expression_t> lower,
           std::vector<linear_expression_t> upper,
           boost::optional<number_t> step)
        : m_index(index), m_lower(std::move(lower)),
          m_upper(std::move(upper)), m_step(std::move(step)) {}

    const variable_t &index() const { return m_index; }
    const std::vector<linear_expression_t> &lower() const { return m_lower; }
    const std::vector<linear_expression_t> &upper() const { return m_upper; }
    const boost::optional<number_t> &step() const { return m_step; }

    // j in [0, n) % 4, or j alone if unbounded and without step
    void write(crab_os &o) const {
      o << m_index;
      if (!m_lower.empty() || !m_upper.empty()) {
        o << " in [";
        write_bound(o, m_lower, "-oo");
        o << ", ";
        write_bound(o, m_upper, "+oo");
        o << ")";
      }
      if (m_step) {
        o << " % " << *m_step;
      }
    }
  };

  // forall binders. body, with each placeholder of elements standing for
  // its element
  class forall_constraint {
    std::vector<binder> m_binders;
    element_map_t m_elements;
    linear_constraint_system_t m_body;

  public:
    forall_constraint(std::vector<binder> binders, element_map_t elements,
                      linear_constraint_system_t body)
        : m_binders(std::move(binders)), m_elements(std::move(elements)),
          m_body(std::move(body)) {}

    const std::vector<binder> &binders() const { return m_binders; }
    const element_map_t &elements() const { return m_elements; }
    const linear_constraint_system_t &body() const { return m_body; }

    // forall j in [0, n) % 4. {A[j:4] = 0}, with each placeholder of
    // elements or ground printed as its element
    void write(crab_os &o, const element_map_t &ground) const {
      o << "forall";
      for (std::size_t k = 0; k < m_binders.size(); ++k) {
        o << (k > 0 ? ", " : " ");
        m_binders[k].write(o);
      }
      o << ". ";
      write_constraints(o, m_body, m_elements, ground);
    }

    void write(crab_os &o) const { write(o, element_map_t()); }
  };

private:
  linear_constraint_system_t m_csts;
  element_map_t m_elements;
  std::vector<forall_constraint> m_foralls;

  // The placeholders print as their elements, so the printed constraints
  // differ from body() and linear_constraints() printed directly.
  static void write_variable(crab_os &o, const variable_t &v,
                             const element_map_t &local,
                             const element_map_t &ground) {
    auto it = local.find(v);
    if (it != local.end()) {
      it->second.write(o);
      return;
    }
    it = ground.find(v);
    if (it != ground.end()) {
      it->second.write(o);
      return;
    }
    o << v;
  }

  // As linear_expression::write, without the constant
  static void write_terms(crab_os &o, const linear_expression_t &e,
                          const element_map_t &local,
                          const element_map_t &ground) {
    bool first = true;
    for (auto const &kv : e) {
      const number_t &n = kv.first;
      if (n > 0 && !first) {
        o << "+";
      }
      if (n == -1) {
        o << "-";
      } else if (n != 1) {
        o << n << "*";
      }
      write_variable(o, kv.second, local, ground);
      first = false;
    }
    if (first) {
      o << number_t(0);
    }
  }

  // As linear_constraint::write
  static void write_constraint(crab_os &o, const linear_constraint_t &c,
                               const element_map_t &local,
                               const element_map_t &ground) {
    if (c.is_contradiction()) {
      o << "false";
      return;
    }
    if (c.is_tautology()) {
      o << "true";
      return;
    }
    write_terms(o, c.expression(), local, ground);
    if (c.is_inequality()) {
      o << " <= ";
    } else if (c.is_strict_inequality()) {
      o << " < ";
    } else if (c.is_equality()) {
      o << " = ";
    } else {
      o << " != ";
    }
    o << c.constant();
  }

  // As linear_constraint_system::write
  static void write_constraints(crab_os &o,
                                const linear_constraint_system_t &csts,
                                const element_map_t &local,
                                const element_map_t &ground) {
    o << "{";
    bool first = true;
    for (auto const &c : csts) {
      o << (first ? "" : "; ");
      write_constraint(o, c, local, ground);
      first = false;
    }
    o << "}";
  }

public:
  // True
  array_constraint_system() {}

  // csts, without array elements
  explicit array_constraint_system(linear_constraint_system_t csts)
      : m_csts(std::move(csts)) {}

  // Add the linear constraints csts, over scalars and ground elements
  void operator+=(const linear_constraint_system_t &csts) { m_csts += csts; }

  // Add the quantified constraint c
  void operator+=(forall_constraint c) { m_foralls.push_back(std::move(c)); }

  // The ground element placeholder stands for e
  void add_element(const variable_t &placeholder, const element &e) {
    m_elements.insert({placeholder, e});
  }

  const linear_constraint_system_t &linear_constraints() const {
    return m_csts;
  }
  const element_map_t &elements() const { return m_elements; }
  const std::vector<forall_constraint> &foralls() const { return m_foralls; }

  bool is_false() const { return m_csts.is_false(); }
  bool is_true() const { return m_csts.is_true() && m_foralls.empty(); }

  // {x = A[0:4]}
  // and forall j in [0, n) % 4. {A[j:4] = 0}
  void write(crab_os &o) const {
    if (is_false()) {
      o << "false";
      return;
    }
    bool first = true;
    if (!m_csts.is_true() || m_foralls.empty()) {
      write_constraints(o, m_csts, element_map_t(), m_elements);
      first = false;
    }
    for (auto const &c : m_foralls) {
      o << (first ? "" : "\nand ");
      c.write(o, m_elements);
      first = false;
    }
  }
};

template <typename Number, typename VariableName>
inline crab_os &operator<<(crab_os &o,
                           const array_constraint_system<Number, VariableName> &s) {
  s.write(o);
  return o;
}

} // end namespace crab
