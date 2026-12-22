#pragma once

#include <crab/domains/abstract_domain_operators.hpp>
#include <crab/support/os.hpp>

#include <vector>

namespace crab {
namespace domains {
namespace fun_array_impl {

/**
 * Equalities between scalars that the scalar domain may not represent,
 * e.g., p == 8*r with zones.
 *
 * fun_array keeps one such environment next to its scalar state and
 * replays every scalar statement in it. It is queried only by loads and
 * stores: at A[i], equivalents(i, s) returns expressions known to equal i,
 * and the segmentation uses them together with i
 *  - to check that i is a multiple of the element size: it is enough that
 *    i or one of its equivalents is,
 *  - to form the bound of i, {i e1 .. en}: it is compared with the existing
 *    bounds to locate the element (matching through any of its expressions)
 *    and becomes the element's lower bound, shifted by the element size its
 *    upper bound.
 * From then on the bound itself keeps the expressions; the environment is
 * not consulted again for it.
 *
 * E.g., with elements of 8 bytes, after r4 := r2; r4 := r4 << 3; p := r4,
 * zones do not know p == 8*r2 but the environment does. A store at p forms
 * the bound {p 8*r2}: p is aligned because 8*r2 is, and the bound keeps
 * 8*r2 after p is reassigned.
 *
 * Use of Curiously Recurring Template Pattern (CRTP): Env is the
 * implementation, Expr the bound expressions it returns and ScalarDom the
 * scalar domain it may consult.
 *
 * The transfer functions receive the scalar state before the statement. A
 * statement an implementation does not understand must forget the
 * variable it writes.
 **/
template <class Env, class Expr, class ScalarDom>
class equivalent_expressions_api {
public:
  using variable_t = typename ScalarDom::variable_t;
  using variable_vector_t = typename ScalarDom::variable_vector_t;
  using linear_expression_t = typename ScalarDom::linear_expression_t;
  using linear_constraint_system_t =
      typename ScalarDom::linear_constraint_system_t;
  using number_t = typename ScalarDom::number_t;

  virtual ~equivalent_expressions_api() {}

  // Expressions equal to i in every concrete state of this and s; i itself
  // is not included
  virtual std::vector<Expr> equivalents(const linear_expression_t &i,
                                        const ScalarDom &s) const = 0;

  // Lattice operations; s is this side's scalar state and s_o o's
  virtual void set_to_top() = 0;
  virtual bool is_top() const = 0;
  virtual bool leq(const Env &o, const ScalarDom &s,
                   const ScalarDom &s_o) const = 0;
  virtual Env join(const Env &o, const ScalarDom &s,
                   const ScalarDom &s_o) const = 0;
  virtual Env meet(const Env &o, const ScalarDom &s,
                   const ScalarDom &s_o) const = 0;
  virtual Env widening(const Env &o, const ScalarDom &s,
                       const ScalarDom &s_o) const = 0;

  // Scalar statements. Additions, subtractions and multiplications by a
  // constant arrive as assign.
  // x := e
  virtual void assign(const variable_t &x, const linear_expression_t &e,
                      const ScalarDom &s) = 0;
  // x := y op k
  virtual void apply(bitwise_operation_t op, const variable_t &x,
                     const variable_t &y, number_t k, const ScalarDom &s) = 0;
  // A guard over scalars
  virtual void assume(const linear_constraint_system_t &csts,
                      const ScalarDom &s) = 0;

  // Scalar changes
  virtual void forget(const variable_vector_t &xs) = 0;
  // Forget every scalar not in xs
  virtual void project(const variable_vector_t &xs) = 0;
  virtual void rename(const variable_vector_t &from,
                      const variable_vector_t &to) = 0;

  virtual void write(crab_os &o) const = 0;
};

/**
 * Knows no equivalent expressions: bounds get the index alone.
 **/
template <class Expr, class ScalarDom>
class no_equivalent_expressions final
    : public equivalent_expressions_api<
          no_equivalent_expressions<Expr, ScalarDom>, Expr, ScalarDom> {
  using env_t = no_equivalent_expressions<Expr, ScalarDom>;
  using api_t = equivalent_expressions_api<env_t, Expr, ScalarDom>;

public:
  using typename api_t::linear_constraint_system_t;
  using typename api_t::linear_expression_t;
  using typename api_t::number_t;
  using typename api_t::variable_t;
  using typename api_t::variable_vector_t;

  std::vector<Expr> equivalents(const linear_expression_t &,
                                const ScalarDom &) const override {
    return {};
  }

  void set_to_top() override {}
  bool is_top() const override { return true; }
  bool leq(const env_t &, const ScalarDom &, const ScalarDom &) const override {
    return true;
  }
  env_t join(const env_t &, const ScalarDom &,
             const ScalarDom &) const override {
    return *this;
  }
  env_t meet(const env_t &, const ScalarDom &,
             const ScalarDom &) const override {
    return *this;
  }
  env_t widening(const env_t &, const ScalarDom &,
                 const ScalarDom &) const override {
    return *this;
  }

  void assign(const variable_t &, const linear_expression_t &,
              const ScalarDom &) override {}
  void apply(bitwise_operation_t, const variable_t &, const variable_t &,
             number_t, const ScalarDom &) override {}
  void assume(const linear_constraint_system_t &, const ScalarDom &) override {}

  void forget(const variable_vector_t &) override {}
  void project(const variable_vector_t &) override {}
  void rename(const variable_vector_t &, const variable_vector_t &) override {}

  void write(crab_os &) const override {}
};

} // end namespace fun_array_impl
} // end namespace domains
} // end namespace crab
