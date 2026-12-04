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
 * @file Optimizer.cpp
 *
 * @brief Implementation of Optimizer methods
 *
 * @ingroup ccgo
 *
 * @author Sergei Gribanov
 * Contact: ssgribanov@gmail.com
 *
 */

#include "kfbase/newtonian_opt/Optimizer.hpp"

#include <Eigen/Eigenvalues>
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <unordered_map>
#include <utility>

namespace nopt = kfbase::newtonian_opt;

#include "kfbase/newtonian_opt/LagrangeConstraint.hpp"
#include "kfbase/newtonian_opt/NonLagrangeConstraint.hpp"
#include "kfbase/newtonian_opt/EqualityLagrangeConstraint.hpp"
#include "kfbase/newtonian_opt/NameException.hpp"

namespace {

  // Relative threshold used to decide whether an eigenvalue of the diagonally
  // scaled bordered (KKT) matrix has to be treated as zero.
  const double STATIONARY_POINT_ZERO_TOL = 1.e-12;

  // Second order classification of a stationary point of the constrained
  // minimisation of the chi-square, based on the inertia of the bordered matrix
  //     K = [ H_xx  A^T ]
  //         [  A     0  ],
  // where H_xx is the Hessian of the Lagrangian, A is the Jacobian of the m
  // enabled holonomic constraints, and by Sylvester's law of inertia
  //     inertia(K) = inertia(Z^T H_xx Z) + (m, m, 0),   Z = ker(A).
  // Returns 0 for a local minimum, 1 for a local maximum, 2 for a saddle point
  // and 3 for a degenerate / undefined case.
  int classifyStationaryPoint(const Eigen::MatrixXd& K, long nLambda, long nFixed) {
    const long n = K.rows();
    if ((0 == n) || (n != K.cols())) return 3;
    Eigen::VectorXd d = Eigen::VectorXd::Ones(n);
    for (long i = 0; i < n; ++i) {
      const double a = std::fabs(K(i, i));
      if (a > 0.) d(i) = 1. / std::sqrt(a);
    }
    Eigen::MatrixXd Ks = d.asDiagonal() * K * d.asDiagonal();
    Ks = 0.5 * (Ks + Ks.transpose()).eval();
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(Ks, Eigen::EigenvaluesOnly);
    if (Eigen::Success != es.info()) return 3;
    const Eigen::VectorXd ev = es.eigenvalues();
    double scale = 0.;
    for (long i = 0; i < ev.size(); ++i) {
      const double a = std::fabs(ev(i));
      if (a > scale) scale = a;
    }
    if (0. == scale) return 3;
    const double tol = STATIONARY_POINT_ZERO_TOL * scale;
    long nNeg = 0;
    long nPos = 0;
    long nZero = 0;
    for (long i = 0; i < ev.size(); ++i) {
      if (ev(i) < -tol) ++nNeg;
      else if (ev(i) > tol) ++nPos;
      else ++nZero;
    }
    if (nZero != 0) return 3;
    if (nNeg == nLambda) return 0;
    if (nPos == nLambda + nFixed) return 1;
    return 2;
  }

}  // namespace

nopt::Optimizer::Optimizer(long nIter, double tolerance)
  : _n(0),
    _nIter(nIter),
    _tol(tolerance),
    _targetValue(std::numeric_limits<double>::infinity()),
    _errorCode(1) {
  // feenableexcept(FE_INVALID | FE_OVERFLOW);
}

nopt::Optimizer::~Optimizer() {}

long nopt::Optimizer::getN() const { return _n; }

int nopt::Optimizer::getErrorCode() const { return _errorCode; }

int nopt::Optimizer::getNumOfRequiredIters() const { return _iters; }

const Eigen::MatrixXd &nopt::Optimizer::getInvHessian() const {
  return _invHessian;
}

double nopt::Optimizer::getTargetValue() const {
  return _targetValue;
}

double nopt::Optimizer::getTargetValue(const std::string& targetName) const {
  return _targets.at(targetName)->getTargetValue();
}

double nopt::Optimizer::getTargetValue(
				       const std::set<std::string>& targetNames) const {
  double result = 0;
  for (const auto& name : targetNames) {
    result += _targets.at(name)->getTargetValue();
  }
  return result;
}

const Eigen::VectorXd& nopt::Optimizer::getInitialParameters(
							     const std::string& name) const noexcept(false) {
  auto it = _targets.find(name);
  if (it == _targets.end()) {
    nopt::NameException<nopt::TargetFunction> e(name);
    std::cerr << e.what() << std::endl;
    throw(e);
  }
  return it->second->getInitialParameters();
}

const Eigen::VectorXd& nopt::Optimizer::getFinalParameters(
							   const std::string& name) const noexcept(false) {
  auto it = _targets.find(name);
  if (it == _targets.end()) {
    nopt::NameException<nopt::TargetFunction> e(name);
    std::cerr << e.what() << std::endl;
    throw(e);
  }
  return it->second->getFinalParameters();
}

void nopt::Optimizer::addTarget(nopt::TargetFunction* obj) noexcept(false) {
  if (_targets.find(obj->getName()) == _targets.end()) {
    obj->setConstants(&_constants);
    _targets.insert(std::make_pair(obj->getName(), obj));
    obj->setBeginIndex(_n);
    _n += obj->getN();
  } else {
    nopt::NameException<nopt::TargetFunction> e(obj->getName());
    std::cerr << e.what() << std::endl;
    throw(e);
  }
}

void nopt::Optimizer::addConstraint(nopt::Constraint* obj) noexcept(false) {
  if (_constraints.find(obj->getName()) == _constraints.end()) {
    obj->setConstants(&_constants);
    _constraints.insert(std::make_pair(obj->getName(), obj));
  } else {
    nopt::NameException<nopt::Constraint> e(obj->getName());
    std::cerr << e.what() << std::endl;
    throw(e);
  }
}

void nopt::Optimizer::addTargetToConstraint(
					    const std::string& targetFunctionName,
					    const std::string& constraintName) noexcept(false) {
  auto ci = _constraints.find(constraintName);
  auto ti = _targets.find(targetFunctionName);
  if (ti == _targets.end()) {
    nopt::NameException<nopt::TargetFunction> e(targetFunctionName);
    std::cerr << e.what() << std::endl;
    throw(e);
  }
  if (ci == _constraints.end()) {
    nopt::NameException<nopt::Constraint> e(constraintName);
    std::cerr << e.what() << std::endl;
    throw(e);
  }
  ci->second->add(ti->second);
}

void nopt::Optimizer::setParameters(
				    const std::string& name, const Eigen::VectorXd& params) noexcept(false) {
  auto it = _targets.find(name);
  if (it == _targets.end()) {
    nopt::NameException<nopt::TargetFunction> e(name);
    std::cerr << e.what() << std::endl;
    throw(e);
  }
  it->second->setInitialParameters(params);
}

double nopt::Optimizer::calcTargetValue(const Eigen::VectorXd& x) const {
  double result = 0;
  for (const auto& el : _targets) {
    // getTargetValue(x) really evaluates chi-square at x (see the fix in
    // TargetFunction.cpp).
    result += el.second->getTargetValue(x);
  }
  for (const auto& el : _constraints) {
    if (el.second->isEnabled()) {
      const auto cnt = dynamic_cast<nopt::NonLagrangeConstraint*>(el.second);
      if (cnt) {
        // BUG FIX: the value has to be recalculated at x; the original call
        // f(x) returned the cached value of the previous updateValues().
        result += el.second->f(x, true);
      }
    }
  }
  return result;
}

// Sum of the absolute residuals of the enabled equality constraints. It is
// kept for backward compatibility of the interface and is not used by the
// convergence criterion anymore (see optimize()).
double nopt::Optimizer::calcResidual(const Eigen::VectorXd& x) const {
  double result = 0;
  for (const auto& el : _constraints) {
    if (el.second->isEnabled()) {
      // !!! avoid casts
      const auto cnt = dynamic_cast<nopt::EqualityLagrangeConstraint*>(el.second);
      if (cnt) {
        result +=
	  cnt->calcResidual(x);
      }
    }
  }
  return result;
}

double nopt::Optimizer::f(const Eigen::VectorXd& x) const {
  double result = 0;
  for (const auto& el : _targets) {
    result += el.second->f(x.segment(el.second->getBeginIndex(), el.second->getN()));
  }
  for (const auto& el : _constraints) {
    if (el.second->isEnabled()) {
      result += el.second->f(x);
    }
  }
  return result;
}

Eigen::VectorXd nopt::Optimizer::df(const Eigen::VectorXd& x) const {
  Eigen::VectorXd result = Eigen::VectorXd::Zero(_n);
  for (const auto& el : _targets) {
    if (el.second->getN() == 0) continue;
    result.segment(el.second->getBeginIndex(), el.second->getN()) +=
      el.second->df(x.segment(el.second->getBeginIndex(), el.second->getN()));
  }
  for (const auto& el : _constraints) {
    if (el.second->isEnabled()) {
      result += el.second->df(x);
    }
  }
  for (const auto& el : _targets) {
    for (long index : el.second->getFixedParamIndices()) {
      long idx = el.second->getBeginIndex() + index;
      result(idx) = 0;
    }
  }
  return result;
}

Eigen::MatrixXd nopt::Optimizer::d2f(const Eigen::VectorXd& x) const {
  Eigen::MatrixXd result = Eigen::MatrixXd::Zero(_n, _n);
  for (const auto& el : _targets) {
    if (el.second->getN() == 0) continue;
    result.block(el.second->getBeginIndex(), el.second->getBeginIndex(),
                 el.second->getN(), el.second->getN()) +=
      el.second->d2f(x.segment(el.second->getBeginIndex(), el.second->getN()));
  }
  for (const auto& el : _constraints) {
    if (el.second->isEnabled()) {
      result += el.second->d2f(x);
    }
  }
  for (const auto& el : _targets) {
    for (long index : el.second->getFixedParamIndices()) {
      long idx = el.second->getBeginIndex() + index;
      result.row(idx).setZero();
      result.col(idx).setZero();
      result(idx, idx) = 1;
    }
  }
  return result;
}

Eigen::VectorXd nopt::Optimizer::calcDParams(const Eigen::VectorXd& x) const {
  Eigen::VectorXd result = Eigen::VectorXd::Zero(x.size());
  for (const auto &el : _targets) {
    long bi = el.second->getBeginIndex();
    long n = el.second->getN();
    result.segment(bi, n) = x.segment(bi, n) - el.second->getInitialParameters();
  }
  return result;
}

double nopt::Optimizer::getdxTHdx() const {
  return _dxTHdx;
}

void nopt::Optimizer::enableConstraint(const std::string& name) noexcept(
									 false) {
  auto it = _constraints.find(name);
  if (it != _constraints.end()) {
    if (!it->second->isEnabled()) {
      it->second->enable();
      auto lc = dynamic_cast<nopt::LagrangeConstraint*>(it->second);
      if (lc) {
        lc->setLambdaIndex(_n);
        _n += 1;
      }
    }
  } else {
    nopt::NameException<nopt::Constraint> e(name);
    std::cerr << e.what() << std::endl;
    throw(e);
  }
}

void nopt::Optimizer::disableConstraint(const std::string& name) noexcept(
									  false) {
  auto it = _constraints.find(name);
  if (it != _constraints.end()) {
    if (it->second->isEnabled()) {
      it->second->disable();
      auto lc = dynamic_cast<nopt::LagrangeConstraint*>(it->second);
      if (lc) {
        _n -= 1;
        decIndicies(lc->getLambdaIndex(), 1);
      }
    }
  } else {
    nopt::NameException<nopt::Constraint> e(name);
    std::cerr << e.what() << std::endl;
    throw(e);
  }
}

void nopt::Optimizer::checkLimits(Eigen::VectorXd* x) const {
  bool flag = false;
  for (const auto& el : _targets) {
    if (el.second->haveLimits()) {
      // -----------------------------------------------------------------------
      // BUG FIX (short-circuit evaluation).
      //
      // The original line was
      //
      //     flag = flag || el.second->checkLimits(x);
      //
      // The operator "||" is short-circuiting in C++: as soon as "flag" has
      // become true (i.e. at least one target has already violated a limit),
      // the right-hand operand - the call of checkLimits() itself - is NOT
      // evaluated, so all the following targets were never checked and their
      // parameters could silently leave the allowed ranges. The order in which
      // the unordered_map of targets is traversed is unspecified, hence which
      // objects "escaped" the check depended on the event and on the
      // implementation. The result of the call is now stored in a temporary
      // variable, so the check is always performed for every target.
      // -----------------------------------------------------------------------
      const bool clamped = el.second->checkLimits(x);
      flag = flag || clamped;
    }
  }
  if (flag) {
    for (const auto& el : _constraints) {
      if (el.second->isEnabled()) {
        auto lc = dynamic_cast<nopt::LagrangeConstraint*>(el.second);
        if (lc) {
          (*x)(lc->getLambdaIndex()) = 0;
        }
      }
    }
  }
}

void nopt::Optimizer::checkPeriodical(Eigen::VectorXd* x) const {
  for (const auto& el : _targets) {
    if (el.second->havePeriodical()) {
      el.second->checkPeriodical(x);
    }
  }
}

void nopt::Optimizer::updateInitialParams() {
  Eigen::VectorXd x = getBeginParameterVector();
  onFitBegin(x);
}

void nopt::Optimizer::optimize() {
  Eigen::VectorXd x = getBeginParameterVector();
  onFitBegin(x);

  // ===========================================================================
  // Per-constraint scales: the violation of every equality constraint at the
  // starting point of the fit, i.e. |h_k(x0) - c_k|. They are used to measure
  // the residual of each constraint in its own units (dimensionless ratio),
  // so that the feasibility test does not mix GeV and cm and does not depend
  // on the number of constraints, i.e. on the hypothesis.
  // ===========================================================================
  std::unordered_map<std::string, double> residualScale;
  double maxInitialResidual = 0.;
  for (const auto& el : _constraints) {
    if (!el.second->isEnabled()) continue;
    const auto cnt =
      dynamic_cast<nopt::EqualityLagrangeConstraint*>(el.second);
    if (!cnt) continue;
    const double r = cnt->calcResidual(x);
    residualScale.insert(std::make_pair(el.first, r));
    if (r > maxInitialResidual) maxInitialResidual = r;
  }
  // A constraint which is satisfied at the starting point BY CONSTRUCTION
  // (e.g. the momentum constraint of an intermediate particle whose initial
  // four-momentum is the sum of the momenta of its decay products) has a zero
  // or a round-off sized initial residual. Such a constraint does not define a
  // meaningful scale of its own and is measured in the units of the largest
  // initial violation instead.
  const double SCALE_REL_TOL = 1.e-8;
  for (auto& el : residualScale) {
    if (el.second < SCALE_REL_TOL * maxInitialResidual) {
      el.second = maxInitialResidual;
    }
  }

  // Dimensionless feasibility measure: the maximum, over the enabled equality
  // constraints, of |h_k(x) - c_k| / |h_k(x0) - c_k|.
  const auto scaledResidual =
    [this, &residualScale](const Eigen::VectorXd& xv) -> double {
      double result = 0.;
      for (const auto& el : _constraints) {
	if (!el.second->isEnabled()) continue;
	const auto cnt =
          dynamic_cast<nopt::EqualityLagrangeConstraint*>(el.second);
	if (!cnt) continue;
	const double r = cnt->calcResidual(xv);
	const auto it = residualScale.find(el.first);
	const double scale = (residualScale.end() != it) ? it->second : 0.;
	if (scale > 0.) {
	  const double ratio = r / scale;
	  if (ratio > result) result = ratio;
	} else {
	  // Fallback to the absolute test when no scale is available at all.
	  if (r > result) result = r;
	}
      }
      return result;
    };

  Eigen::VectorXd xp;
  for (int i = 0; i < _nIter; ++i) {
    xp = x;
    updateValues(x);
    x -= d2f(x).partialPivLu().solve(df(x));
    checkLimits(&x);
    checkPeriodical(&x);
    // -------------------------------------------------------------------------
    // CONVERGENCE CRITERION (fixed earlier): both parts are dimensionless.
    //   * optimality: relative change of the chi-square between two consecutive
    //     iterates is below the tolerance;
    //   * feasibility: every constraint is satisfied to the fraction
    //     "tolerance" of its own initial violation.
    // Both have to hold simultaneously.
    // -------------------------------------------------------------------------
    const double chi2New = calcTargetValue(x);
    const double chi2Old = calcTargetValue(xp);
    const double dChi2 = std::fabs(chi2New - chi2Old);
    const bool chi2Converged = (dChi2 < _tol * (1. + std::fabs(chi2New)));
    const bool residualConverged = (scaledResidual(x) < _tol);
    if (chi2Converged && residualConverged) {
      onFitEnd(x);
      // Local minimum test (fixed earlier): the type of the stationary point is
      // decided from the inertia of the bordered (KKT) matrix. The values of
      // _errorCode are unchanged: 0 - local minimum, 1 - no convergence,
      // 2 - stationary point which is not a local minimum, or degeneracy.
      const Eigen::MatrixXd K = d2f(x);
      Eigen::VectorXd dx = calcDParams(x);
      _dxTHdx = dx.dot(K * dx);
      _invHessian = K.inverse();
      long nLambda = 0;
      for (const auto& el : _constraints) {
        if (!el.second->isEnabled()) continue;
        if (dynamic_cast<nopt::LagrangeConstraint*>(el.second)) ++nLambda;
      }
      long nFixed = 0;
      for (const auto& el : _targets) {
        nFixed += static_cast<long>(el.second->getFixedParamIndices().size());
      }
      if (0 == classifyStationaryPoint(K, nLambda, nFixed)) {
        _errorCode = 0;
      } else {
        _errorCode = 2;
      }
      _iters = i + 1;
      return;
    }
  }
  _iters = _nIter;
  onFitEnd(x);
  _errorCode = 1;
  Eigen::VectorXd dx = calcDParams(x);
  _dxTHdx = dx.dot(d2f(x) * dx);
  _invHessian = d2f(x).inverse();
  return;
}

void nopt::Optimizer::onFitBegin(const Eigen::VectorXd& x) {
  for (auto& el : _targets) {
    el.second->onFitBegin(x);
  }
}

void nopt::Optimizer::onFitEnd(const Eigen::VectorXd& x) {
  // Refresh the cached f / df / d2f of every target so that the reported
  // chi-squares correspond to the fitted parameters (fixed earlier).
  updateValues(x);
  for (auto& el : _targets) {
    el.second->setFinalParameters(x);
    el.second->onFitEnd(x);
  }
  for (auto& el : _constraints) {
    if (el.second->isEnabled()) {
      auto lc = dynamic_cast<nopt::LagrangeConstraint*>(el.second);
      if (lc) {
        lc->setLambdaFinal(x);
      }
    }
  }
  _targetValue = calcTargetValue(x);
  _finalParams = x;
  _finalHessian = d2f(x);
}

void nopt::Optimizer::decIndicies(long index, long n) {
  for (auto& el : _targets) {
    if (el.second->getBeginIndex() > index) {
      el.second->setBeginIndex(el.second->getBeginIndex() - n);
    }
  }
  for (auto& el : _constraints) {
    if (el.second->isEnabled()) {
      auto lc = dynamic_cast<nopt::LagrangeConstraint*>(el.second);
      if (lc) {
        if (lc->getLambdaIndex() > index) {
          lc->setLambdaIndex(lc->getLambdaIndex() - n);
        }
      }
    }
  }
}

Eigen::VectorXd nopt::Optimizer::getBeginParameterVector() const {
  Eigen::VectorXd result(_n);
  for (const auto& el : _targets) {
    result.segment(el.second->getBeginIndex(),
                   el.second->getN()) =
      el.second->getBeginParameters();
  }
  for (const auto& el : _constraints) {
    if (el.second->isEnabled()) {
      auto lc = dynamic_cast<nopt::LagrangeConstraint*>(el.second);
      if (lc) {
        result(lc->getLambdaIndex()) = lc->getLambdaInitial();
      }
    }
  }
  return result;
}

double nopt::Optimizer::getConstant(const std::string& name) const {
  return _constants.at(name);
}

void nopt::Optimizer::setConstant(const std::string& name,
                                  double value) noexcept(false) {
  auto it = _constants.find(name);
  if (it != _constants.end()) {
    it->second = value;
  } else {
    _constants.insert(std::make_pair(name, value));
  }
}

int nopt::Optimizer::getNumberOfEnabledConstraints() const {
  int result = 0;
  for (const auto& el : _constraints) {
    if (el.second->isEnabled()) {
      result++;
    }
  }
  return result;
}

bool nopt::Optimizer::isConstraintEnabled(
					  const std::string& constraintName) const {
  return _constraints.at(constraintName)->isEnabled();
}

void nopt::Optimizer::setTolerance(double tolerance) { _tol = tolerance; }

void nopt::Optimizer::setMaxNumberOfIterations(long nIter) { _nIter = nIter; }

double nopt::Optimizer::getTolerance() const { return _tol; }

long nopt::Optimizer::getMaxNumberOfIterations() const { return _nIter; }

void nopt::Optimizer::prepare() {
  for (const auto& el : _targets) {
    el.second->updateIndices();
  }
  for (const auto& el : _constraints) {
    el.second->updateIndices();
  }
}

void nopt::Optimizer::updateValues(const Eigen::VectorXd& x) {
  for (const auto& el : _targets) {
    el.second->updateValue(x.segment(el.second->getBeginIndex(), el.second->getN()));
  }
  for (const auto& el : _constraints) {
    if (el.second->isEnabled()) {
      el.second->updateValue(x);
    }
  }
}

const Eigen::VectorXd &nopt::Optimizer::getFinalParameters() const {
  return _finalParams;
}

const Eigen::MatrixXd &nopt::Optimizer::getFinalHessian() const {
  return _finalHessian;
}
