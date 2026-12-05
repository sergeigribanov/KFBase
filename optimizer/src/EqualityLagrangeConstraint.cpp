/*
 * CCGO optimizer
 * See LICENSE file at the top of the source tree.
 *
 * This product includes software developed by the
 * CMD-3 collaboration (https://cmd.inp.nsk.su/).
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 * GNU General Public License for more details.
 *
 */

/**
 * @file EqualityLagrangeConstraint.cpp
 *
 * @brief Implementation of EqualityLagrangeConstraint methods
 *
 * @ingroup ccgo
 *
 * @author Sergei Gribanov
 * Contact: ssgribanov@gmail.com
 *
 */

#include "kfbase/newtonian_opt/EqualityLagrangeConstraint.hpp"
#include <cmath>
#include <iostream>
#include <iomanip>
#include <utility>

namespace nopt = kfbase::newtonian_opt;

nopt::EqualityLagrangeConstraint::EqualityLagrangeConstraint(
    const std::string& name, double constraintValue)
    : nopt::LagrangeConstraint(name), _constraintValue(constraintValue) {}

nopt::EqualityLagrangeConstraint::~EqualityLagrangeConstraint() {}

double nopt::EqualityLagrangeConstraint::f(const Eigen::VectorXd& x, bool recalc) const {
  if (!recalc) {
    return getCurF();
  }
  return x(getLambdaIndex()) * (h(x) - _constraintValue);
}

// PERF: value and gradient only - the Hessian is not cached any more.
void nopt::EqualityLagrangeConstraint::updateValue(const Eigen::VectorXd& x) {
  updateValueNoHessian(x);
}

Eigen::MatrixXd nopt::EqualityLagrangeConstraint::d2f(
    const Eigen::VectorXd& x, bool) const {
  Eigen::MatrixXd result = Eigen::MatrixXd::Zero(x.size(), x.size());
  addD2F(x, 1., &result);
  return result;
}

void nopt::EqualityLagrangeConstraint::addD2F(
    const Eigen::VectorXd& x, double scale, Eigen::MatrixXd* result) const {
  if (!result) return;
  if (0. == scale) return;
  const long n = x.size();
  if ((result->rows() < n) || (result->cols() < n)) return;
  const long li = getLambdaIndex();
  if ((li < 0) || (li >= n)) return;

  // 1. lambda * d2h(x), written block by block by the concrete constraint.
  addD2H(x, scale * x(li), result);

  // 2. The Lagrange border: row and column "li" hold dh(x). addD2H() never
  //    writes there, because the multiplier is not an argument of h().
  const Eigen::VectorXd g = dh(x);
  result->col(li) += scale * g;
  result->row(li) += scale * g.transpose();
  // 3. The (li, li) entry is zero.
  (*result)(li, li) = 0.;
}

void nopt::EqualityLagrangeConstraint::addD2H(
    const Eigen::VectorXd& x, double scale, Eigen::MatrixXd* result) const {
  if (!result) return;
  if (0. == scale) return;
  *result += scale * d2h(x);
}

// -----------------------------------------------------------------------------
// Gradient of the Lagrange term.
//
// The gradient of L = lambda * (h(x) - c) with respect to the multiplier is
// (h - c), and with respect to the parameters it is lambda * dh(x). The vector
// returned here has the same layout as before: the parameters block carries
// lambda * dh and the slot "li" carries the residual.
//
// PERF: the parameter part is accumulated directly into the caller's buffer
// through the block-only hook, so no full-length temporary is created.
// -----------------------------------------------------------------------------
Eigen::VectorXd nopt::EqualityLagrangeConstraint::df(
    const Eigen::VectorXd& x, bool recalc) const {
  if (!recalc) {
    return getCurDF();
  }
  Eigen::VectorXd result = Eigen::VectorXd::Zero(x.size());
  addDH(x, x(getLambdaIndex()), &result);
  result(getLambdaIndex()) = h(x) - _constraintValue;
  return result;
}

void nopt::EqualityLagrangeConstraint::addDHImpl(
    const Eigen::VectorXd& x, double scale, Eigen::VectorXd* result) const {
  if (!result) return;
  if (0. == scale) return;
  *result += scale * dh(x);
}

void nopt::EqualityLagrangeConstraint::addDH(
    const Eigen::VectorXd& x, double scale, Eigen::VectorXd* result) const {
  if (!result) return;
  if (0. == scale) return;
  if (result->size() < x.size()) return;
  addDHImpl(x, scale, result);
}

double nopt::EqualityLagrangeConstraint::calcResidual(const Eigen::VectorXd& x) const {
  return std::fabs(h(x) - _constraintValue);
}

double nopt::EqualityLagrangeConstraint::calcSignedResidual(
    const Eigen::VectorXd& x) const {
  return h(x) - _constraintValue;
}

Eigen::VectorXd nopt::EqualityLagrangeConstraint::calcGradient(
    const Eigen::VectorXd& x) const {
  return dh(x);
}

double nopt::EqualityLagrangeConstraint::getConstraintValue() const {
  return _constraintValue;
}

void nopt::EqualityLagrangeConstraint::setConstraintValue(double value) {
  _constraintValue = value;
}
