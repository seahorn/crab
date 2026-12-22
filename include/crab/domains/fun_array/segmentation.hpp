#pragma once

#include <crab/domains/fun_array/segment_expression_api.hpp>
#include <crab/domains/interval.hpp>
#include <crab/support/debug.hpp>
#include <crab/support/os.hpp>

#include <algorithm>
#include <boost/optional.hpp>
#include <cassert>
#include <cstddef>
#include <set>
#include <utility>
#include <vector>

namespace crab {
namespace domains {
namespace fun_array_impl {

/**
 * An array segmentation (POPL'11, §11):
 *
 *   {B0} P0 {B1}[?] P1 ... {Bn}[?] Pn {+oo}
 *
 * The bounds B0 < B1 < ... < Bn are sets of expressions that are equal in
 * the concrete (BoundDom). The value Pk (ValueDom) describes every element
 * with index in [Bk, Bk+1), where Bn+1 = +oo. A ? after Bk means that the
 * segment ending at Bk may be empty; without it the segment is not empty.
 *
 * B0 always contains 0, and elements at negative indices are not described:
 * a load at an index not proved non-negative gives an unknown value. There
 * is no array length, so the last
 * segment runs to +oo, which is implicit. It is never empty.
 *
 * The lattice operations first unify the two segmentations so that both have
 * the same bounds, and then combine their values segment by segment.
 **/
template <class BoundDom, class ValueDom> class segmentation {
public:
  using segmentation_t = segmentation<BoundDom, ValueDom>;
  using bound_t = BoundDom;
  using value_t = ValueDom;
  using expression_t = typename BoundDom::expression_t;
  using variable_t = typename BoundDom::variable_t;
  using linear_expression_t = typename BoundDom::linear_expression_t;
  using number_t = typename BoundDom::number_t;

private:
  bool m_is_bottom;
  // B0 ... Bn
  std::vector<BoundDom> m_bounds;
  // m_maybe_empty[k]: the segment ending at m_bounds[k] may be empty.
  // m_maybe_empty[0] is false: no segment ends at B0.
  std::vector<bool> m_maybe_empty;
  // P0 ... Pn: m_values[k] starts at m_bounds[k]
  std::vector<ValueDom> m_values;

  // Two segmentations with the same bounds
  struct unified {
    std::vector<BoundDom> bounds;
    std::vector<bool> left_maybe_empty;
    std::vector<bool> right_maybe_empty;
    std::vector<ValueDom> left_values;
    std::vector<ValueDom> right_values;
    // Unification split or dropped a bound of the right segmentation, or
    // merged two of its segments: the right result may be weaker than the
    // right input.
    bool right_weakened = false;
  };

  enum class unify_op { join, widening, meet, leq };

  static BoundDom zero_bound() {
    return BoundDom(*expression_t::make(linear_expression_t(number_t(0))));
  }

  // Some index lies in the segment m_values[k]
  bool is_non_empty(std::size_t k) const {
    return k + 1 == m_bounds.size() || !m_maybe_empty[k + 1];
  }

  // Remove m_bounds[k], k > 0: its two segments are merged, joining their
  // values. The merged segment is not empty if the second one was not, so
  // the flag of the second one is kept.
  //
  // E.g., dropping {i} (k = 1) from
  //   {0} A==0 {i}? A==1 {n} A==5 {+oo}
  // gives
  //   {0} 0<=A<=1 {n} A==5 {+oo}
  // where [0, n) is not empty because [i, n) was not.
  void drop_bound(std::size_t k) {
    assert(k > 0);
    m_values[k - 1] = m_values[k - 1] | m_values[k];
    m_values.erase(m_values.begin() + k);
    m_maybe_empty.erase(m_maybe_empty.begin() + k);
    m_bounds.erase(m_bounds.begin() + k);
  }

  // Drop the expressions mentioning x from the bounds, removing the bounds
  // left empty (B0 keeps 0)
  void forget_in_bounds(const variable_t &x) {
    for (std::size_t k = 0; k < m_bounds.size();) {
      m_bounds[k].forget(x);
      if (m_bounds[k].is_empty()) {
        drop_bound(k);
      } else {
        ++k;
      }
    }
  }

  // Bottom if some segment that is not empty has a bottom value.
  //
  // E.g., {0} _|_ {i} T {+oo} is bottom: [0, i) has at least one element
  // and no value satisfies _|_. {0} _|_ {i}? T {+oo} is not: [0, i) may be
  // empty (i == 0). The last segment [Bn, +oo) is never empty.
  void normalize() {
    if (m_is_bottom) {
      return;
    }
    for (std::size_t k = 0, n = m_values.size(); k < n; ++k) {
      if (is_non_empty(k) && m_values[k].is_bottom()) {
        set_to_bottom();
        return;
      }
    }
  }

  // Purification (Clousot's ArraySegmentation.Purify): drop the expressions
  // whose variable is not in vars; constants are kept, so B0 keeps 0. A
  // bound left empty is removed and its two segments are merged.
  //
  // E.g., with vars = {b} (the variables of the other segmentation),
  //   {0 t} P0 {a} P1 {b, a+1} P2 {+oo}
  // becomes
  //   {0} P0|P1 {b} P2 {+oo}
  // t, a and a+1 are dropped; {a} is left empty, so it is removed and its
  // segments are joined. This is POPL'11's Example 10: without it, the
  // one-bound lookahead of unify could lose {b}.
  segmentation_t purify(const std::set<variable_t> &vars) const {
    segmentation_t res(*this);
    for (std::size_t k = 0; k < res.m_bounds.size();) {
      BoundDom b;
      for (auto const &e : res.m_bounds[k].expressions()) {
        auto x = e.variable();
        if (!x || vars.count(*x) > 0) {
          b.add(e);
        }
      }
      if (b.is_empty()) {
        res.drop_bound(k);
      } else {
        res.m_bounds[k] = b;
        ++k;
      }
    }
    return res;
  }

  // Both bounds have a constant and a's is smaller (SegmentLimit.IsAtLeftOf).
  //
  // E.g., {1, i} is at the left of {2}; {i} is not at the left of {2}, nor
  // is {2} at the left of {i}: without a constant on both sides there is no
  // answer.
  static bool is_at_left_of(const BoundDom &a, const BoundDom &b) {
    auto ka = a.find_constant();
    auto kb = b.find_constant();
    return ka && kb && *ka < *kb;
  }

  /**
   * Segmentation unification, following Clousot's
   * ArraySegmentation.TryUnifySegments. The inputs are scanned left to
   * right, a being the current bound of l and b the current bound of r; the
   * cases are described in the loop. N is the neutral element of the side
   * being split: the new segments it fills are empty in the concrete, so any
   * value is sound for them. Dropping a bound merges its two segments.
   *
   * Both B0 contain 0, so the first bounds always share 0 and are handled by
   * cases 3 to 6; the result's B0 contains 0 as well.
   *
   * Unlike Clousot, when one input runs out of bounds before the other, the
   * remaining bounds of the other are dropped, except for meet, which adds
   * them to the exhausted input as ? bounds (cases 1 and 2).
   *
   * E.g. (POPL'11, Example 8, the first iteration of an initialization
   * loop), for join, with N = _|_:
   *
   *   l: {0 i} T {+oo}                r: {0 i-1} 0 {1 i} T {+oo}
   *
   *   case 6, {0 i} and {0 i-1} share {0}:
   *   l: {0} N {i}? T                 r: {0} N {i-1}? 0 {1 i} T
   *   case 7b, {i} is in r's next bound {1 i}: drop {i-1} from r
   *   l: {0} N {i}? T                 r: {0} N|0 {1 i} T
   *   case 4, {i} is a strict subset of {1 i}: split r
   *   l: {0} N {i}? T                 r: {0} 0 {i} N {1}? T
   *   case 1, l has no bounds left: drop {1} from r
   *   l: {0} N {i}? T {+oo}           r: {0} 0 {i} N|T {+oo}
   *
   * The join then gives {0} 0 {i}? T {+oo}.
   **/
  static unified unify(unify_op op, segmentation_t l, segmentation_t r,
                       const ValueDom &neutral_l, const ValueDom &neutral_r) {
    unified u;

    std::vector<BoundDom> &lb = l.m_bounds;
    std::vector<BoundDom> &rb = r.m_bounds;
    std::vector<bool> &lq = l.m_maybe_empty;
    std::vector<bool> &rq = r.m_maybe_empty;
    const std::vector<ValueDom> &lv = l.m_values;
    const std::vector<ValueDom> &rv = r.m_values;
    const std::size_t nl = lb.size();
    const std::size_t nr = rb.size();
    std::size_t i = 0, j = 0;
    assert(nl > 0 && nr > 0 && !(lb[0] & rb[0]).is_empty());
    // Whether lb[i] (resp. rb[j]) is what remains of a bound split by case
    // 4, 5 or 6, so that the last segment of that side's result is the
    // neutral N: dropping the bound then merges N with the next segment and
    // loses nothing. Used to break the tie of case 7.
    bool l_split = false, r_split = false;

    // Add a bound to both results. ql and qr are the flags of the segments
    // ending at it; vl and vr the values of the segments starting at it.
    auto keep = [&u](const BoundDom &bound, bool ql, bool qr,
                     const ValueDom &vl, const ValueDom &vr) {
      u.bounds.push_back(bound);
      u.left_maybe_empty.push_back(ql);
      u.right_maybe_empty.push_back(qr);
      u.left_values.push_back(vl);
      u.right_values.push_back(vr);
    };
    // Drop the current bound of one side: the segment starting at it is
    // merged into the last segment of that side's result.
    auto drop_left = [&]() {
      u.left_values.back() = u.left_values.back() | lv[i];
      ++i;
      l_split = false;
    };
    auto drop_right = [&]() {
      u.right_values.back() = u.right_values.back() | rv[j];
      ++j;
      r_split = false;
      u.right_weakened = true;
    };

    while (i < nl || j < nr) {
      // Case 1: l has no bounds left, r has.
      //   meet: add b to l as a ? bound; l's last segment is split, both
      //         parts keep its value.
      //   join, widening, leq: drop b, merging r's segments around it.
      if (i == nl) {
        if (op == unify_op::meet) {
          const ValueDom last = u.left_values.back();
          keep(rb[j], true, rq[j], last, rv[j]);
          ++j;
          r_split = false;
        } else {
          drop_right();
        }
        continue;
      }
      // Case 2: r has no bounds left, l has. Symmetric to case 1.
      if (j == nr) {
        if (op == unify_op::meet) {
          const ValueDom last = u.right_values.back();
          keep(lb[i], lq[i], true, lv[i], last);
          ++i;
          l_split = false;
        } else {
          drop_left();
        }
        continue;
      }

      const BoundDom a = lb[i];
      const BoundDom b = rb[j];
      const bool a_in_b = a <= b;
      const bool b_in_a = b <= a;

      // Case 3: same bound.
      //   l: {a} P     r: {a} Q     =>  keep {a}
      if (a_in_b && b_in_a) {
        keep(a, lq[i], rq[j], lv[i], rv[j]);
        ++i;
        ++j;
        l_split = r_split = false;
        continue;
      }
      // Case 4: a is a strict subset of b. Split r.
      //   l: {a} P     r: {a b'} Q  =>  r: {a} N {b'}? Q
      // The segment [a, b') is empty in r, since a == b' there. r's bound
      // b' is compared next against l's next bound.
      if (a_in_b) {
        keep(a, lq[i], rq[j], lv[i], neutral_r);
        rb[j] = b - a;
        rq[j] = true;
        ++i;
        l_split = false;
        r_split = true;
        u.right_weakened = true;
        continue;
      }
      // Case 5: b is a strict subset of a. Split l, symmetric to case 4.
      //   l: {b a'} P  r: {b} Q     =>  l: {b} N {a'}? P
      if (b_in_a) {
        keep(b, lq[i], rq[j], neutral_l, rv[j]);
        lb[i] = a - b;
        lq[i] = true;
        ++j;
        l_split = true;
        r_split = false;
        continue;
      }

      // Case 6: a and b intersect in c, and neither contains the other.
      // Keep c and split both.
      //   l: {c a'} P  r: {c b'} Q  =>  l: {c} N {a'}? P   r: {c} N {b'}? Q
      // a' and b' are compared next.
      const BoundDom c = a & b;
      if (!c.is_empty()) {
        keep(c, lq[i], rq[j], neutral_l, neutral_r);
        lb[i] = a - c;
        lq[i] = true;
        rb[j] = b - c;
        rq[j] = true;
        l_split = r_split = true;
        u.right_weakened = true;
        continue;
      }

      // Case 7: a and b are disjoint. Drop one or both, with a lookahead of
      // one bound.
      //
      // When both 7a and 7b apply, either drop is sound, but they can lose
      // different information. 7b is preferred when a is what remains of a
      // split bound of l and b is not, and the two segments of r around b
      // say different things about the elements: dropping a merges l's N
      // with the next segment, which loses nothing, while dropping b would
      // lose what r's segments say. E.g., at the head of
      // `i := 32; while (..) { A[i] := 0; i := i + 8; }` with A[24] == 4
      // before the loop, the entry (i == 32) and the back edge give
      //   l: {24 i-8} 4 {32 i} T {+oo}    r: {24} 4 {32} 0 {i-8}? 0 {i} T
      // Case 5 splits l into {24} N {i-8}? 4 {32 i} T. Then a = {i-8} is in
      // r's next bound (7a) and b = {32} is in l's next bound (7b):
      // and the join gives
      //   with 7a, dropping {32} from r:  {24} [0, 4] {i-8}? [0, 4] {i} T
      //   with 7b, dropping {i-8} from l: {24} 4 {32} 0 {i}? T
      // 7a loses A[24] == 4 and A[32] == 0, 7b loses nothing.
      //
      // If r's segments around b say the same about the elements, 7a loses
      // nothing either, and it keeps the bounds aligned. E.g., at the head
      // of `A[n] := 7; i := n; while (0 < i) { i := i - 1; A[i] := 0; }`,
      // the entry (i == n) and the back edge of the second iteration give
      //   l: {0} T {i n}? 7 {i+1 n+1} T
      //   r: {0} T {i}? 0 {i+1} 0 {n}? 7 {i+2}? 7 {n+1}? T
      // Case 5 splits l into {0} T {i} N {n}? 7 {i+1 n+1} T. Then a = {n}
      // and b = {i+1}: 7a merges 0 with 0 and then keeps {n}, giving
      // {0} T {i}? 0 {n}? 7 {n+1}? T, while 7b aligns l's 7 with r's 0.
      const bool a_in_r_next = j + 1 < nr && !(a & rb[j + 1]).is_empty();
      const bool b_in_l_next = i + 1 < nl && !(lb[i + 1] & b).is_empty();
      if (a_in_r_next && b_in_l_next && l_split && !r_split &&
          !u.right_values.back().same_elements(rv[j])) {
        // 7b, see above
        drop_left();
      } else if (a_in_r_next) {
        // 7a: a meets r's next bound, so b is extra in r.
        //   l: {a} P     r: {b} Q {a ..} R  =>  drop b
        drop_right();
      } else if (b_in_l_next) {
        // 7b: b meets l's next bound, so a is extra in l.
        //   l: {a} P {b ..} R  r: {b} Q     =>  drop a
        drop_left();
      } else if (is_at_left_of(a, b)) {
        // 7c: by their constants, a < b: drop a, the one r went past.
        drop_left();
      } else if (is_at_left_of(b, a)) {
        // 7d: by their constants, b < a: drop b.
        drop_right();
      } else if (a.find_constant()) {
        // 7e: only a has a constant: keep it, drop b.
        drop_right();
      } else if (b.find_constant()) {
        // 7f: only b has a constant: keep it, drop a.
        drop_left();
      } else {
        // 7g: nothing to go by: drop both.
        drop_left();
        drop_right();
      }
    }
    return u;
  }

  // The variables mentioned by the bounds
  std::set<variable_t> variables() const {
    std::set<variable_t> res;
    for (auto const &b : m_bounds) {
      for (auto const &x : b.variables()) {
        res.insert(x);
      }
    }
    return res;
  }

  template <class Combine>
  static segmentation_t combine(const unified &u, bool maybe_empty_or,
                                Combine combine_values) {
    std::vector<bool> maybe_empty;
    for (std::size_t k = 0, n = u.bounds.size(); k < n; ++k) {
      maybe_empty.push_back(maybe_empty_or ? (u.left_maybe_empty[k] ||
                                              u.right_maybe_empty[k])
                                           : (u.left_maybe_empty[k] &&
                                              u.right_maybe_empty[k]));
    }
    std::vector<ValueDom> values;
    for (std::size_t k = 0, n = u.left_values.size(); k < n; ++k) {
      values.push_back(combine_values(u.left_values[k], u.right_values[k]));
    }
    segmentation_t res(u.bounds, std::move(maybe_empty), std::move(values));
    return res;
  }

public:
  // {0} v {+oo}
  explicit segmentation(const ValueDom &v) : m_is_bottom(false) {
    m_bounds.push_back(zero_bound());
    m_maybe_empty.push_back(false);
    m_values.push_back(v);
    normalize();
  }

  // {bounds[0]} values[0] {bounds[1]}[?] values[1] ... {bounds[n]}[?]
  // values[n] {+oo}, where maybe_empty[k] is the ? after bounds[k]. The
  // bounds must be non-empty and in increasing order, bounds[0] must contain
  // 0 and maybe_empty[0] must be false.
  segmentation(std::vector<BoundDom> bounds, std::vector<bool> maybe_empty,
               std::vector<ValueDom> values)
      : m_is_bottom(false), m_bounds(std::move(bounds)),
        m_maybe_empty(std::move(maybe_empty)), m_values(std::move(values)) {
    if (m_bounds.empty() || m_maybe_empty.size() != m_bounds.size() ||
        m_values.size() != m_bounds.size()) {
      CRAB_ERROR("segmentation: expected n > 0 bounds, n flags and n values");
    }
    if (!(zero_bound() <= m_bounds[0])) {
      CRAB_ERROR("segmentation: the first bound must contain 0");
    }
    if (m_maybe_empty[0]) {
      CRAB_ERROR("segmentation: no segment ends at the first bound");
    }
    for (auto const &b : m_bounds) {
      if (b.is_empty()) {
        CRAB_ERROR("segmentation: empty bound");
      }
    }
    normalize();
  }

  segmentation_t make_bottom() const {
    segmentation_t res(*this);
    res.set_to_bottom();
    return res;
  }

  segmentation_t make_top() const {
    return segmentation_t(m_values[0].make_top());
  }

  // m_values keeps one value, to build new values from
  void set_to_bottom() {
    m_is_bottom = true;
    m_bounds.assign(1, zero_bound());
    m_maybe_empty.assign(1, false);
    m_values.resize(1, m_values[0]);
    m_values[0].set_to_bottom();
  }

  bool is_bottom() const { return m_is_bottom; }

  // {0} T {+oo}
  bool is_top() const {
    return !m_is_bottom && m_bounds.size() == 1 &&
           m_bounds[0].expressions().size() == 1 && m_values[0].is_top();
  }

  // Number of bounds, B0 included
  std::size_t size() const { return m_bounds.size(); }
  const BoundDom &bound(std::size_t k) const { return m_bounds[k]; }
  // The segment ending at bound(k) may be empty
  bool maybe_empty(std::size_t k) const { return m_maybe_empty[k]; }
  // value(k) starts at bound(k)
  const ValueDom &value(std::size_t k) const { return m_values[k]; }

  // Clousot's ArraySegmentation.LessEqual. False if unification weakens o,
  // since then the comparison would be against something weaker than o.
  //
  // E.g.,
  //   {0} 0 {i n} T {+oo}  <=  {0} 0 {i}? T {+oo}
  // holds: the left also knows i == n and that [0, i) is not empty. The
  // converse does not. And
  //   {0} 0 {a} 1 {b} 2 {+oo}  <=  {0} 0 {a b} 2 {+oo}
  // is false: the right requires a == b. Unification splits the right into
  // {0} 0 {a} N {b}? 2, which would compare as included, so a weakened
  // right answers false.
  bool operator<=(const segmentation_t &o) const {
    if (m_is_bottom) {
      return true;
    }
    if (o.m_is_bottom) {
      return false;
    }
    unified u = unify(unify_op::leq, *this, o, m_values[0].make_bottom(),
                      m_values[0].make_top());
    if (u.right_weakened) {
      return false;
    }
    for (std::size_t k = 0, n = u.bounds.size(); k < n; ++k) {
      if (u.left_maybe_empty[k] && !u.right_maybe_empty[k]) {
        return false;
      }
    }
    for (std::size_t k = 0, n = u.left_values.size(); k < n; ++k) {
      if (!(u.left_values[k] <= u.right_values[k])) {
        return false;
      }
    }
    return true;
  }

  // Clousot's ArraySegmentation.Join: purify, unify with bottom as neutral
  // element, then join values; a segment may be empty if it may be empty
  // on either side.
  //
  // E.g.,
  //   {0 i} T {+oo}  |  {0 i-1} 0 {1 i} T {+oo}  =  {0} 0 {i}? T {+oo}
  // (see unify for the steps), and
  //   {0} A==1 {i n} T {+oo}  |  {0} A==2 {i m} T {+oo}
  //     =  {0} 1<=A<=2 {i} T {+oo}
  // where n and m, each on one side only, are dropped by purification.
  segmentation_t operator|(const segmentation_t &o) const {
    if (m_is_bottom) {
      return o;
    }
    if (o.m_is_bottom) {
      return *this;
    }
    ValueDom bot = m_values[0].make_bottom();
    unified u = unify(unify_op::join, purify(o.variables()),
                      o.purify(variables()), bot, bot);
    return combine(u, true, [](const ValueDom &x, const ValueDom &y) {
      return x | y;
    });
  }

  // Clousot's ArraySegmentation.Widening: as join, then widen values
  // segment by segment.
  //
  // E.g.,
  //   {0} A==0 {i}? T {+oo}  ||  {0} 0<=A<=1 {i}? T {+oo}
  //     =  {0} A>=0 {i}? T {+oo}
  // The bounds of the result are subsets of the left's bounds, so a
  // sequence of widenings cannot keep adding bounds.
  segmentation_t operator||(const segmentation_t &o) const {
    if (m_is_bottom) {
      return o;
    }
    if (o.m_is_bottom) {
      return *this;
    }
    ValueDom bot = m_values[0].make_bottom();
    unified u = unify(unify_op::widening, purify(o.variables()),
                      o.purify(variables()), bot, bot);
    return combine(u, true, [](const ValueDom &x, const ValueDom &y) {
      return x || y;
    });
  }

  // Clousot's ArraySegmentation.Meet: unify with bottom as neutral element,
  // then meet values; a segment may be empty only if it may be empty on
  // both sides.
  //
  // E.g.,
  //   {0} T {+oo}  &  {0} 0 {i}? T {+oo}  =  {0} 0 {i}? T {+oo}
  // where the left, having no bounds left, gets {i} (case 1 of unify), and
  //   {0} A==1 {1} T {+oo}  &  {0} A==1 {2} T {+oo}  =  {0} A==1 {2} T {+oo}
  // where {1} is dropped from the left (by their constants, 1 < 2) and {2}
  // is added to it.
  segmentation_t operator&(const segmentation_t &o) const {
    if (m_is_bottom || o.m_is_bottom) {
      return make_bottom();
    }
    ValueDom bot = m_values[0].make_bottom();
    unified u = unify(unify_op::meet, *this, o, bot, bot);
    return combine(u, false, [](const ValueDom &x, const ValueDom &y) {
      return x & y;
    });
  }

  /** Scalar changes **/

  // x is no longer what it was: drop the expressions mentioning x from the
  // bounds, removing the bounds left empty, and forget x in the values.
  //
  // E.g., forgetting n in {0} 0 {i}? 1 {n} T {+oo} gives
  // {0} 0 {i}? 0<=A<=1 {+oo}: the values on both sides of {n} are joined
  // ({0} keeps 0, which is a constant).
  void forget(const variable_t &x) {
    if (m_is_bottom) {
      return;
    }
    forget_in_bounds(x);
    for (auto &v : m_values) {
      v.forget({x});
    }
  }

  // x := e (POPL'11, Sect. 11.6):
  //  - Bounds. If e is x + k (invertible), the old x is the new x - k, so
  //    every bound expression mentioning x is rewritten with x - k.
  //    Otherwise the expressions mentioning x are dropped (removing the
  //    bounds left empty), and if e is in normal form and does not mention
  //    x, x + k is added to every bound containing e + k.
  //  - Values. The assignment is replayed in every value that mentions x;
  //    the others are not affected.
  //
  // E.g., after i := i + 1, {0 i} A==0 {1 i+1} T {+oo} becomes
  // {0 i-1} A==0 {1 i} T {+oo}; after i := 0, {0} T {+oo} becomes
  // {0 i} T {+oo}; after j := n, {0} 0 {n}? T {n+1} T {+oo} becomes
  // {0} 0 {n j}? T {n+1 j+1} T {+oo}. And after m := t, a value A<=m with
  // t>=m+1 becomes A<m: the old relation is kept, not forgotten.
  void assign(const variable_t &x, const linear_expression_t &e) {
    if (m_is_bottom) {
      return;
    }
    if (e.size() == 1 && e[x] == number_t(1)) {
      linear_expression_t old_x = linear_expression_t(x) - e.constant();
      for (auto &b : m_bounds) {
        b.substitute(x, old_x);
      }
    } else {
      forget_in_bounds(x);
      if (e[x] == number_t(0) && expression_t::make(e)) {
        for (auto &b : m_bounds) {
          for (auto const &f : b.expressions()) {
            linear_expression_t d = f.to_linear_expression() - e;
            if (d.is_constant()) {
              b.add(*expression_t::make(linear_expression_t(x) + d.constant()));
            }
          }
        }
      }
    }
    for (auto &v : m_values) {
      if (v.mentions(x)) {
        v.assign(x, e);
      }
    }
  }

  // A guard over scalars, replayed in every value that mentions one of its
  // variables; each value receives only the constraints that mention one of
  // its scalars.
  //
  // E.g., with t <= m, the value A==t of [i, i+1) becomes A<=m; a value
  // that mentions neither t nor m is not affected.
  template <class ConstraintSystem>
  void assume(const ConstraintSystem &csts) {
    if (m_is_bottom) {
      return;
    }
    for (auto &v : m_values) {
      ConstraintSystem mine;
      for (auto const &c : csts) {
        for (auto const &x : c.variables()) {
          if (v.mentions(x)) {
            mine += c;
            break;
          }
        }
      }
      if (!mine.is_true()) {
        v.assume(mine);
      }
    }
    normalize();
  }

  // Reduce the bounds from the scalar state s (POPL'11, Sect. 11.7), after a
  // guard. The converse of fun_array::reduce_scalar_from_bounds. For each
  // segment [Bk-1, Bk):
  //  - s proves Bk < Bk-1, or proves Bk-1 == Bk while the segment is not
  //    empty: unreachable, bottom;
  //  - s proves Bk-1 == Bk (the segment is empty): the two bounds merge;
  //  - s proves Bk-1 < Bk: the ? is removed.
  //
  // E.g., with i == 0, {0} T {i}? 0 {n}? T {+oo} becomes {0 i} 0 {n}? T
  // {+oo} (POPL'11, Fig. 5); with i >= 1, {0} 0 {i}? T {+oo} becomes
  // {0} 0 {i} T {+oo}; with i <= 0, {0} 0 {i} T {+oo} is bottom.
  template <class ScalarDom>
  void reduce_bounds_from_scalar(const ScalarDom &s) {
    if (m_is_bottom) {
      return;
    }
    if (s.is_bottom()) {
      set_to_bottom();
      return;
    }
    for (std::size_t k = 1; k < m_bounds.size();) {
      const BoundDom &prev = m_bounds[k - 1];
      const BoundDom &cur = m_bounds[k];
      if (cur.is_lt(prev, s).is_true()) {
        set_to_bottom();
        return;
      }
      if (prev.is_eq(cur, s).is_true()) {
        if (!m_maybe_empty[k]) {
          set_to_bottom();
          return;
        }
        // [Bk-1, Bk) is empty: Bk joins Bk-1, and the value starting at Bk
        // starts at the merged bound
        m_bounds[k - 1] = prev | cur;
        m_values.erase(m_values.begin() + (k - 1));
        m_maybe_empty.erase(m_maybe_empty.begin() + k);
        m_bounds.erase(m_bounds.begin() + k);
        continue;
      }
      if (m_maybe_empty[k] && prev.is_lt(cur, s).is_true()) {
        m_maybe_empty[k] = false;
      }
      ++k;
    }
    normalize();
  }

  // The equalities between the expressions of each bound, e.g. i == n for
  // {i n}, for the scalar domain.
  //
  // Besides, every two expressions whose difference has coefficients with a
  // common divisor g > 1 give that difference divided by g, which the scalar
  // domain may represent when it cannot represent the original: {8*i 8*n+16}
  // also gives i == n + 2, which zones keep and 8*i == 8*n + 16 they do not.
  template <class ConstraintSystem>
  ConstraintSystem bound_equalities() const {
    using constraint_t = typename ConstraintSystem::linear_constraint_t;
    using number_t = typename constraint_t::number_t;
    ConstraintSystem res;
    if (m_is_bottom) {
      return res;
    }
    for (auto const &b : m_bounds) {
      auto es = b.expressions();
      for (std::size_t k = 1; k < es.size(); ++k) {
        res += constraint_t(es[0].to_linear_expression() -
                                es[k].to_linear_expression(),
                            constraint_t::EQUALITY);
      }
      for (std::size_t k = 0; k < es.size(); ++k) {
        for (std::size_t l = k + 1; l < es.size(); ++l) {
          auto d = es[k].to_linear_expression() - es[l].to_linear_expression();
          if (d.is_constant()) {
            continue;
          }
          number_t g = coefficients_gcd(d);
          // If g does not divide the constant, the bound is contradictory,
          // which the equalities above already say
          if (g > number_t(1) && d.constant() % g == number_t(0)) {
            res += constraint_t(divided_terms(d, g) + d.constant() / g,
                                constraint_t::EQUALITY);
          }
        }
      }
    }
    return res;
  }

  // The orderings between consecutive bounds, for the scalar domain: Bk-1 <
  // Bk when the segment between them is not empty, Bk-1 <= Bk when it may
  // be (one expression of each bound stands for the whole bound).
  //
  // E.g., {0} 0 {i}? T {n} T {+oo} gives 0 <= i and i < n.
  template <class ConstraintSystem>
  ConstraintSystem bound_orderings() const {
    using constraint_t = typename ConstraintSystem::linear_constraint_t;
    ConstraintSystem res;
    if (m_is_bottom) {
      return res;
    }
    for (std::size_t k = 1, n = m_bounds.size(); k < n; ++k) {
      auto prev = m_bounds[k - 1].expressions()[0].to_linear_expression();
      auto cur = m_bounds[k].expressions()[0].to_linear_expression();
      // prev - cur <= 0, or prev - cur <= -1 when not empty
      res += constraint_t(m_maybe_empty[k] ? prev - cur : prev - cur + 1,
                          constraint_t::INEQUALITY);
    }
    return res;
  }

  // Keep only the scalars in vars, in bounds and values
  //
  // E.g., with vars = {i}, {0 t} 0 {i n}? T {+oo} becomes {0} 0 {i}? T {+oo}.
  void project(const std::vector<variable_t> &vars) {
    if (m_is_bottom) {
      return;
    }
    std::set<variable_t> keep(vars.begin(), vars.end());
    for (auto const &x : variables()) {
      if (keep.count(x) == 0) {
        for (std::size_t k = 0; k < m_bounds.size();) {
          m_bounds[k].forget(x);
          if (m_bounds[k].is_empty()) {
            drop_bound(k);
          } else {
            ++k;
          }
        }
      }
    }
    for (auto &v : m_values) {
      v.project(vars);
    }
  }

  // Rename scalars in bounds and values, and arrays in values
  void rename(const std::vector<variable_t> &from,
              const std::vector<variable_t> &to) {
    for (auto &b : m_bounds) {
      b.rename(from, to);
    }
    for (auto &v : m_values) {
      v.rename(from, to);
    }
  }

  /** Array groups **/

  // Array a leaves the group: its placeholder is forgotten in every value;
  // the bounds and the other arrays' facts are kept.
  //
  // E.g., forgetting B in {0} A==B,A==0 {i}? T {+oo} gives
  // {0} A==0 {i}? T {+oo}.
  void forget_array(const variable_t &a) {
    if (m_is_bottom) {
      return;
    }
    for (auto &v : m_values) {
      v.forget_array(a);
    }
  }

  // Does a bound or a value mention x?
  bool mentions(const variable_t &x) const {
    if (m_is_bottom) {
      return false;
    }
    for (auto const &b : m_bounds) {
      for (auto const &y : b.variables()) {
        if (y == x) {
          return true;
        }
      }
    }
    for (auto const &v : m_values) {
      if (v.mentions(x)) {
        return true;
      }
    }
    return false;
  }

  // The whole array lhs becomes rhs, both in this group: every value gets
  // lhs == rhs. Call forget_array(lhs) first.
  //
  // E.g., A := B on {0} B==0 {i}? T {+oo} gives
  // {0} A==B,B==0 {i}? A==B {+oo}.
  void assign_array(const variable_t &lhs, const variable_t &rhs) {
    if (m_is_bottom) {
      return;
    }
    for (auto &v : m_values) {
      v.assign(lhs, linear_expression_t(rhs));
    }
  }

  // In-place join and meet, as used by union_find_domain
  void operator|=(const segmentation_t &o) { *this = *this | o; }
  void operator&=(const segmentation_t &o) { *this = *this & o; }

  // Narrowing is meet: the fixpoint runs a bounded number of descending
  // iterations. union_find_domain needs the operator.
  segmentation_t operator&&(const segmentation_t &o) const { return *this & o; }

  // Add to each bound of this segmentation the expressions of o's bounds
  // that s proves equal to it. Used before a join, where o is the other
  // input and s this input's scalar state. Sound: every expression of a
  // bound is equal to the others in the concrete.
  //
  // E.g., at the head of `i := 0; while (..) { A[i] := 0; i := i + 1; }`,
  // the loop entry has no access to A yet, so A is {0} T {+oo}, while the
  // back edge has {0 i-1} 0 {1 i} T {+oo}. Since s proves i == 0 at the
  // entry, the entry becomes {0 i} T {+oo}, as if i := 0 had happened after
  // A was first accessed, and the join gives {0} 0 {i}? T {+oo}.
  template <class ScalarDom>
  void saturate(const segmentation_t &o, const ScalarDom &s) {
    if (o.m_is_bottom) {
      return;
    }
    std::vector<expression_t> es;
    for (auto const &ob : o.m_bounds) {
      for (auto const &e : ob.expressions()) {
        es.push_back(e);
      }
    }
    saturate(es, s);
  }

  // Add to each bound of this segmentation the expressions of es that s
  // proves equal to it, e.g. i to {32} if s proves i == 32
  template <class ScalarDom>
  void saturate(const std::vector<expression_t> &es, const ScalarDom &s) {
    if (m_is_bottom || s.is_bottom()) {
      return;
    }
    for (auto &b : m_bounds) {
      for (auto const &e : es) {
        if (!b.contains(e) && BoundDom(e).is_eq(b, s).is_true()) {
          b.add(e);
        }
      }
    }
  }

  /** Array accesses **/

private:
  // Where the element [i, i+step) falls among the bounds, following
  // Clousot's ArraySegmentation.TrySearchBoundsForAddingASegment:
  //  - low: the last bound such that s proves bound <= i, stopping at the
  //    first one that s proves equal to i (low_equal); low_strict if s
  //    proves bound < i.
  //  - upp: the first bound after low such that s proves i < bound, or
  //    size() for +oo; upp_equal if s proves i+step == bound, upp_strict if
  //    s proves i+step < bound (always for +oo).
  // i and the bounds are multiples of step (see is_aligned), so i < bound
  // implies i+step <= bound: the element does not cross bound.
  struct location {
    std::size_t low;
    bool low_equal;
    bool low_strict;
    std::size_t upp;
    bool upp_equal;
    bool upp_strict;
  };

  template <class ScalarDom>
  boost::optional<location> locate(const BoundDom &bi, number_t step,
                                   const ScalarDom &s) const {
    const BoundDom bi1(bi.shifted(step));
    const std::size_t n = m_bounds.size();
    location loc;
    std::size_t k = 0;
    for (; k < n; ++k) {
      bool le = m_bounds[k].is_le(bi, s).is_true();
      bool eq = m_bounds[k].is_eq(bi, s).is_true();
      if (!le || eq) {
        if (!eq && k == 0) {
          // s does not prove 0 <= i
          return boost::none;
        }
        loc.low = eq ? k : k - 1;
        loc.low_equal = eq;
        break;
      }
    }
    if (k == n) {
      loc.low = n - 1;
      loc.low_equal = false;
    }
    loc.low_strict =
        !loc.low_equal && m_bounds[loc.low].is_lt(bi, s).is_true();

    loc.upp = loc.low + 1;
    while (loc.upp < n && !bi.is_lt(m_bounds[loc.upp], s).is_true()) {
      ++loc.upp;
    }
    if (loc.upp < n) {
      loc.upp_equal = bi1.is_eq(m_bounds[loc.upp], s).is_true();
      loc.upp_strict = bi1.is_lt(m_bounds[loc.upp], s).is_true();
    } else {
      loc.upp_equal = false;
      loc.upp_strict = true;
    }
    return loc;
  }

  /**
   * Split off the one-element segment [i, i+step), following Clousot's
   * ArraySegmentation.TrySetAbstractValueInternal, and return the index of
   * its value. bi is the bound of i: the expressions equal to i, and li is
   * i itself. The segments between low and upp (see locate) are merged
   * into J, the join of their values; the new segment starts as J fixed at
   * index i (ValueDom::singleton). The cases, with step 1:
   *
   * Left of [i, i+1):
   *  - i == Blow:  {Blow i} [i, i+1)            (i joins Blow)
   *  - Blow < i:   {Blow} J {i} [i, i+1)
   *  - Blow <= i:  {Blow} J {i}? [i, i+1)
   * Right of [i, i+1), where Bi is the bound holding i:
   *  - i+1 == Bupp:  {Bupp Bi+1} Pupp ...     (and Bupp-1 joins Bi)
   *  - i+1 < Bupp:   {Bi+1} J {Bupp} Pupp ...  (or {Bi+1} J {+oo})
   *  - i+1 <= Bupp:  {Bi+1} J {Bupp}? Pupp ...
   *
   * E.g., with s proving i == 0, splitting {0} T {+oo} at i gives
   * {0 i} T' {1 i+1} T {+oo}; with 0 <= i, splitting {0} 0 {i}? T {+oo} at
   * i gives {0} 0 {i}? T' {i+1} T {+oo}; with 0 <= k < i, splitting it at k
   * gives {0} 0 {k}? 0' {k+1}? 0 {i}? T {+oo}, where T' and 0' are the new
   * segment's values. With another step, i+1 is i+step: with step 8 and s
   * proving i == 0, splitting {0} T {+oo} at i gives {0 i} T' {8 i+8} T {+oo}.
   **/
  template <class ScalarDom>
  boost::optional<std::size_t> split_at(BoundDom bi,
                                        const linear_expression_t &li,
                                        number_t step, const ScalarDom &s) {
    auto loc = locate(bi, step, s);
    if (!loc) {
      return boost::none;
    }
    const std::size_t low = loc->low, upp = loc->upp;
    ValueDom j = m_values[low];
    for (std::size_t k = low + 1; k < upp; ++k) {
      j = j | m_values[k];
    }

    std::vector<BoundDom> bounds(m_bounds.begin(), m_bounds.begin() + low);
    std::vector<bool> maybe_empty(m_maybe_empty.begin(),
                                  m_maybe_empty.begin() + low);
    std::vector<ValueDom> values(m_values.begin(), m_values.begin() + low);

    // Left of [i, i+1)
    if (loc->low_equal) {
      bi = m_bounds[low] | bi;
      bounds.push_back(bi);
      maybe_empty.push_back(m_maybe_empty[low]);
    } else {
      bounds.push_back(m_bounds[low]);
      maybe_empty.push_back(m_maybe_empty[low]);
      values.push_back(j);
      bounds.push_back(bi);
      maybe_empty.push_back(!loc->low_strict);
    }
    const std::size_t pos = values.size();
    values.push_back(j.singleton(li));

    // Right of [i, i+1)
    BoundDom next = bi.shifted(step);
    if (upp < m_bounds.size() && loc->upp_equal) {
      bounds.back() = bounds.back() | m_bounds[upp].shifted(-step);
      bounds.push_back(m_bounds[upp] | next);
      maybe_empty.push_back(false);
      values.push_back(m_values[upp]);
    } else {
      bounds.push_back(next);
      maybe_empty.push_back(false);
      values.push_back(j);
      if (upp < m_bounds.size()) {
        bounds.push_back(m_bounds[upp]);
        maybe_empty.push_back(!loc->upp_strict);
        values.push_back(m_values[upp]);
      }
    }
    for (std::size_t k = upp + 1; k < m_bounds.size(); ++k) {
      bounds.push_back(m_bounds[k]);
      maybe_empty.push_back(m_maybe_empty[k]);
      values.push_back(m_values[k]);
    }

    m_bounds = std::move(bounds);
    m_maybe_empty = std::move(maybe_empty);
    m_values = std::move(values);
    return pos;
  }

  // The bound of index i: i if it is in normal form, and its equivalents
  static BoundDom index_bound(const linear_expression_t &i,
                              const std::vector<expression_t> &equivalents) {
    BoundDom bi;
    if (auto ei = expression_t::make(i)) {
      bi.add(*ei);
    }
    for (auto const &e : equivalents) {
      bi.add(e);
    }
    return bi;
  }

  // The values of e in s, e.g. [0, 8] for 4*x with x in [0, 2]
  template <class ScalarDom>
  static ikos::interval<number_t> interval_of(const linear_expression_t &e,
                                              const ScalarDom &s) {
    ikos::interval<number_t> r(e.constant());
    for (auto const &kv : e) {
      r += ikos::interval<number_t>(kv.first) * s.at(kv.second);
    }
    return r;
  }

  // Whether s proves 0 <= i, where bi is the bound of i: from the values of
  // i (e.g., i in [0, 8]) or from B0, which contains 0 (e.g., {0} <= {p}
  // when s proves 0 <= 8*r and p is equivalent to 8*r)
  template <class ScalarDom>
  bool is_non_negative(const BoundDom &bi, const linear_expression_t &i,
                       const ScalarDom &s) const {
    return interval_of(i, s).lb() >= number_t(0) ||
           (!bi.is_empty() && m_bounds[0].is_le(bi, s).is_true());
  }

  // Whether s proves i < 0, where bi is the bound of i, e.g. for i in
  // [-16, -8] or for {p} < {0}
  template <class ScalarDom>
  bool is_negative(const BoundDom &bi, const linear_expression_t &i,
                   const ScalarDom &s) const {
    return interval_of(i, s).ub() < number_t(0) ||
           (!bi.is_empty() && bi.is_lt(m_bounds[0], s).is_true());
  }

public:
  // Whether index i is a multiple of step, which every bound is: elements
  // are split off only at such indices, and step apart. equivalents are
  // expressions equal to i. Either i or one of them is such that
  //  - step divides every coefficient and the constant (e.g., 8*x + 16
  //    with step 8),
  //  - s proves it equal to a constant that step divides, or
  //  - it is an expression of some bound plus a multiple of step (e.g., p + 8
  //    with a bound {p}).
  // An element at an index not proved a multiple of step may overlap two
  // elements of the segmentation.
  template <class ScalarDom>
  bool is_aligned(const linear_expression_t &i,
                  const std::vector<expression_t> &equivalents, number_t step,
                  const ScalarDom &s) const {
    if (step == number_t(1)) {
      return true;
    }
    auto divides = [&step](number_t n) { return n % step == number_t(0); };
    auto aligned = [&](const linear_expression_t &e) {
      if (divides(e.constant()) &&
          std::all_of(e.begin(), e.end(), [&divides](auto const &kv) {
            return divides(kv.first);
          })) {
        return true;
      }
      if (auto n = interval_of(e, s).singleton()) {
        if (divides(*n)) {
          return true;
        }
      }
      return std::any_of(
          m_bounds.begin(), m_bounds.end(), [&](const BoundDom &b) {
            auto es = b.expressions();
            return std::any_of(es.begin(), es.end(), [&](const expression_t &f) {
              linear_expression_t d = e - f.to_linear_expression();
              return d.is_constant() && divides(d.constant());
            });
          });
    };
    return aligned(i) ||
           std::any_of(equivalents.begin(), equivalents.end(),
                       [&](const expression_t &e) {
                         return aligned(e.to_linear_expression());
                       });
  }

  // A[i] := val, for the array a described by this segmentation, whose
  // elements are step apart; equivalents are expressions equal to i. A
  // strong update when i or one of its equivalents is in normal form and s
  // proves 0 <= i: [i, i+step) is split off and its value receives the
  // store. If s proves i < 0, nothing changes: i is a multiple of step, so
  // the element ends at or before 0 (e.g., [-8, 0) with step 8). Otherwise
  // a weak update: every segment is joined with a copy of itself that
  // received the store, which is sound also when i may be negative.
  // Pre-condition: is_aligned(i, equivalents, step, s)
  //
  // E.g., with 0 <= i and step 1, A[i] := 0 on {0} 0 {i}? T {+oo} gives
  // {0} 0 {i}? A==0 {i+1} T {+oo}.
  template <class ScalarDom>
  void store(const variable_t &a, const linear_expression_t &i,
             const std::vector<expression_t> &equivalents,
             const linear_expression_t &val, number_t step,
             const ScalarDom &s) {
    if (m_is_bottom) {
      return;
    }
    assert(is_aligned(i, equivalents, step, s));
    BoundDom bi = index_bound(i, equivalents);
    if (!bi.is_empty()) {
      if (auto pos = split_at(bi, i, step, s)) {
        m_values[*pos].store(a, val, s);
        normalize();
        return;
      }
    }
    if (is_negative(bi, i, s)) {
      return;
    }
    weak_store(a, val, s);
  }

  // A weak A[i] := val, for an unknown index or a store that may not happen
  template <class ScalarDom>
  void weak_store(const variable_t &a, const linear_expression_t &val,
                  const ScalarDom &s) {
    if (m_is_bottom) {
      return;
    }
    for (auto &v : m_values) {
      ValueDom stored(v);
      stored.store(a, val, s);
      v = v | stored;
    }
  }

  // lhs := A[i], for the array a described by this segmentation, whose
  // elements are step apart; equivalents are expressions equal to i. The
  // caller forgets lhs first, in s and in every segmentation. When i or one
  // of its equivalents is in normal form and s proves 0 <= i, [i, i+step) is
  // split off (loads split segments too, so that the segment records
  // A == lhs) and s receives the element's constraints. Otherwise, if s
  // proves 0 <= i, s receives the constraints of the join of all segments,
  // and if not, nothing: an element at a negative index is not described.
  // Pre-condition: is_aligned(i, equivalents, step, s)
  //
  // E.g., with 0 <= k < i and step 1, lhs := A[k] on {0} 0 {i}? T {+oo}
  // gives lhs == 0 in s and {0} 0 {k}? A==lhs,A==0 {k+1}? 0 {i}? T {+oo}.
  template <class ScalarDom>
  void load(const variable_t &a, const variable_t &lhs,
            const linear_expression_t &i,
            const std::vector<expression_t> &equivalents, number_t step,
            ScalarDom &s) {
    if (m_is_bottom) {
      return;
    }
    assert(is_aligned(i, equivalents, step, s));
    BoundDom bi = index_bound(i, equivalents);
    if (!bi.is_empty()) {
      if (auto pos = split_at(bi, i, step, s)) {
        m_values[*pos].load(a, lhs, s);
        normalize();
        return;
      }
    }
    if (!is_non_negative(bi, i, s)) {
      // the element may be at a negative index, which is not described
      return;
    }
    weak_load(a, lhs, s);
  }

  // A weak lhs := A[i]: s receives the constraints of the join of all
  // segments; the segmentation does not change
  template <class ScalarDom>
  void weak_load(const variable_t &a, const variable_t &lhs, ScalarDom &s) const {
    if (m_is_bottom) {
      s.set_to_bottom();
      return;
    }
    ValueDom all = m_values[0];
    for (std::size_t k = 1; k < m_values.size(); ++k) {
      all = all | m_values[k];
    }
    all.load(a, lhs, s);
  }

  // What the segmentation says about the element [i, i+step), as a load
  // would see it, without changing the segmentation: the join of the
  // segments it may fall in, with the index placeholder fixed to i. The
  // join of all segments if only 0 <= i is known, and top if i may be
  // negative. equivalents are expressions equal to i.
  // Pre-condition: is_aligned(i, equivalents, step, s)
  //
  // E.g., with 0 <= k < i, the value at k in {0} 0 {i}? T {+oo} is 0 with
  // the index fixed to k.
  template <class ScalarDom>
  ValueDom value_at(const linear_expression_t &i,
                    const std::vector<expression_t> &equivalents,
                    number_t step, const ScalarDom &s) const {
    if (m_is_bottom) {
      return m_values[0].make_bottom();
    }
    BoundDom bi = index_bound(i, equivalents);
    if (!bi.is_empty()) {
      if (auto loc = locate(bi, step, s)) {
        ValueDom j = m_values[loc->low];
        for (std::size_t k = loc->low + 1; k < loc->upp; ++k) {
          j = j | m_values[k];
        }
        return j.singleton(i);
      }
    }
    if (!is_non_negative(bi, i, s)) {
      return m_values[0].make_top();
    }
    ValueDom all = m_values[0];
    for (std::size_t k = 1; k < m_values.size(); ++k) {
      all = all | m_values[k];
    }
    return all;
  }

  // {B0} P0 {B1} P1 {B2}? P2 ... {+oo}
  void write(crab_os &o) const {
    if (m_is_bottom) {
      o << "_|_";
      return;
    }
    for (std::size_t k = 0, n = m_bounds.size(); k < n; ++k) {
      if (k > 0) {
        o << " ";
      }
      // write, from the interfaces, rather than operator<<, which a bound
      // or value domain need not define
      m_bounds[k].write(o);
      if (m_maybe_empty[k]) {
        o << "?";
      }
      o << " ";
      m_values[k].write(o);
    }
    o << " {+oo}";
  }
};

template <class BoundDom, class ValueDom>
inline crab_os &operator<<(crab_os &o,
                           const segmentation<BoundDom, ValueDom> &s) {
  s.write(o);
  return o;
}

} // end namespace fun_array_impl
} // end namespace domains
} // end namespace crab
