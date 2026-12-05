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
#include <memory>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace nopt = kfbase::newtonian_opt;

#include "kfbase/newtonian_opt/LagrangeConstraint.hpp"
#include "kfbase/newtonian_opt/NonLagrangeConstraint.hpp"
#include "kfbase/newtonian_opt/EqualityLagrangeConstraint.hpp"
#include "kfbase/newtonian_opt/NameException.hpp"

#ifdef KFBASE_HAVE_NLOPT
#include <nlopt.hpp>
#endif

namespace {

// -----------------------------------------------------------------------------
// Relative threshold used to decide whether an eigenvalue of the diagonally
// scaled bordered (KKT) matrix has to be treated as zero.
// -----------------------------------------------------------------------------
const double STATIONARY_POINT_ZERO_TOL = 1.e-12;

// -----------------------------------------------------------------------------
// Lower bound of a constraint tolerance. A constraint whose initial residual is
// zero (or of the order of the round-off noise) would otherwise require an
// unreachable absolute accuracy.
// -----------------------------------------------------------------------------
const double CONSTRAINT_TOL_FLOOR = 1.e-12;

// -----------------------------------------------------------------------------
// Second order classification of a stationary point of the constrained
// minimisation of the chi-square, based on the inertia of the bordered matrix
//
//     K = [ H_xx  A^T ]
//         [  A     0  ],
//
// where H_xx is the Hessian of the Lagrangian and A is the m x n Jacobian of
// the enabled holonomic constraints. By Sylvester's law of inertia
//
//     inertia(K) = inertia(Z^T H_xx Z) + (m, m, 0),   Z = ker(A),
//
// i.e. the bordered matrix has exactly m negative and m positive eigenvalues
// more than the reduced Hessian. Consequently
//
//     n_-(K) == m and no zero eigenvalue  <=>  local minimum,
//     n_+(K) == m + nFixed                <=>  local maximum,
//     anything else                       <=>  saddle point or degeneracy.
//
// Returns 0 for a local minimum, 1 for a local maximum, 2 for a saddle point
// and 3 for a degenerate / undefined case.
//
// The matrix is scaled congruently by 1/sqrt(|K_ii|) before the eigenvalue
// decomposition, because the parameters are measured in different units (GeV,
// rad, cm); the inertia is invariant under a congruent transformation.
// -----------------------------------------------------------------------------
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
      _errorCode(1),
      _dxTHdx(0.),
      _iters(0),
      _invHessian(),
      _targets(),
      _constraints(),
      _constants(),
      _finalParams(),
      _finalHessian(),
      _algorithm(ALGO_NEWTON),
      _maxEval(0),
      // The per-call diagnostics of the external solver are OFF by default: a
      // production run over millions of events must stay silent. The messages
      // are enabled explicitly with setExternalOptimizerWarnings(true).
      _externalWarnings(false) {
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

nopt::Optimizer::ALGORITHM nopt::Optimizer::getAlgorithm() const {
  return _algorithm;
}

void nopt::Optimizer::setAlgorithm(ALGORITHM algorithm) {
#ifndef KFBASE_HAVE_NLOPT
  // This message describes the CONFIGURATION of the library, not a per-event
  // condition, therefore it is not affected by the diagnostics switch.
  if (ALGO_NEWTON != algorithm) {
    std::cerr << "[WARNING] kfbase has been built without NLopt: the requested "
              << "optimization algorithm is not available, the built-in Newton "
              << "method will be used instead" << std::endl;
    _algorithm = ALGO_NEWTON;
    return;
  }
#endif
  _algorithm = algorithm;
}

long nopt::Optimizer::getMaxNumberOfEvaluations() const {
  if (_maxEval > 0) return _maxEval;
  // An external solver counts FUNCTION EVALUATIONS, not iterations. One Newton
  // iteration costs one evaluation of the chi-square, while a general purpose
  // solver needs several evaluations per step, so the derived budget is
  // deliberately generous: it must not be the reason of a "did not converge"
  // verdict.
  return std::max<long>(100L, 20L * static_cast<long>(_nIter));
}

void nopt::Optimizer::setMaxNumberOfEvaluations(long maxEval) {
  _maxEval = maxEval;
}

void nopt::Optimizer::setExternalOptimizerWarnings(bool enabled) {
  // Only the printout of optimizeNlopt() depends on this flag. Nothing else -
  // the error code, the fitted parameters, the covariance matrices - changes.
  _externalWarnings = enabled;
}

bool nopt::Optimizer::getExternalOptimizerWarnings() const {
  return _externalWarnings;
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
    // getTargetValue(x) really evaluates the chi-square at x (the cached value
    // is not used; see the corresponding fix in TargetFunction.cpp).
    result += el.second->getTargetValue(x);
  }
  for (const auto& el : _constraints) {
    if (el.second->isEnabled()) {
      const auto cnt = dynamic_cast<nopt::NonLagrangeConstraint*>(el.second);
      if (cnt) {
        result += el.second->f(x, true);
      }
    }
  }
  return result;
}

double nopt::Optimizer::calcResidual(const Eigen::VectorXd& x) const {
  double result = 0;
  for (const auto& el : _constraints) {
    if (el.second->isEnabled()) {
      const auto cnt = dynamic_cast<nopt::EqualityLagrangeConstraint*>(el.second);
      if (cnt) {
        result += cnt->calcResidual(x);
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
      // The result is stored in a temporary variable: with "flag = flag || ..."
      // the right-hand operand (the call itself) would be skipped as soon as
      // "flag" had become true, i.e. the remaining targets would not be checked.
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

// =============================================================================
// Entry point: dispatch between the built-in Newton method (the default) and
// the external algorithms of NLopt.
// =============================================================================

void nopt::Optimizer::optimize() {
  switch (_algorithm) {
    case ALGO_NEWTON:
      optimizeNewton();
      return;
    case ALGO_NLOPT_SLSQP:
    case ALGO_NLOPT_COBYLA:
    case ALGO_NLOPT_AUGLAG_LBFGS:
      optimizeNlopt();
      return;
  }
  // An unknown value can only appear if the object has been tampered with; the
  // built-in method is the safe fallback.
  optimizeNewton();
}

// =============================================================================
// Shared tail of both backends.
// =============================================================================

void nopt::Optimizer::finalizeFit(const Eigen::VectorXd& x, long nIterDone) {
  onFitEnd(x);
  // onFitEnd() has just stored d2f(x) into _finalHessian; the same matrix is
  // reused instead of being built a second time.
  const Eigen::MatrixXd& K = _finalHessian;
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
  if (0 == classifyStationaryPoint(K, nLambda, nFixed)) _errorCode = 0;
  else                                                  _errorCode = 2;
  _iters = static_cast<int>(nIterDone);
}

// =============================================================================
// Newton backend: the historical behaviour, unchanged.
// =============================================================================

void nopt::Optimizer::optimizeNewton() {
  Eigen::VectorXd x = getBeginParameterVector();
  onFitBegin(x);

  // Per-constraint scales: the violation of every equality constraint at the
  // starting point, |h_k(x0) - c_k|. They make the feasibility test
  // dimensionless (a ratio r/scale) and independent of the units and of the
  // number of constraints.
  std::unordered_map<std::string, double> residualScale;
  double maxInitialResidual = 0.;
  for (const auto& el : _constraints) {
    if (!el.second->isEnabled()) continue;
    const auto cnt = dynamic_cast<nopt::EqualityLagrangeConstraint*>(el.second);
    if (!cnt) continue;
    const double r = cnt->calcResidual(x);
    residualScale.insert(std::make_pair(el.first, r));
    if (r > maxInitialResidual) maxInitialResidual = r;
  }
  // A constraint satisfied at the starting point BY CONSTRUCTION (e.g. the
  // momentum constraint of an intermediate particle whose initial
  // four-momentum is the sum of the momenta of its decay products) has a zero
  // or a round-off sized initial residual; it borrows the largest initial
  // violation instead of defining a scale of its own.
  const double SCALE_REL_TOL = 1.e-8;
  for (auto& el : residualScale) {
    if (el.second < SCALE_REL_TOL * maxInitialResidual) el.second = maxInitialResidual;
  }

  const auto scaledResidual =
      [this, &residualScale](const Eigen::VectorXd& xv) -> double {
    double result = 0.;
    for (const auto& el : _constraints) {
      if (!el.second->isEnabled()) continue;
      const auto cnt = dynamic_cast<nopt::EqualityLagrangeConstraint*>(el.second);
      if (!cnt) continue;
      const double r = cnt->calcResidual(xv);
      const auto it = residualScale.find(el.first);
      const double scale = (residualScale.end() != it) ? it->second : 0.;
      if (scale > 0.) { const double ratio = r / scale; if (ratio > result) result = ratio; }
      else            { if (r > result) result = r; }
    }
    return result;
  };

  // The chi-square is evaluated once per iteration: the value of the point that
  // the original implementation passed to the second call of calcTargetValue()
  // is exactly the value produced at the end of the previous iteration.
  double chi2Old = calcTargetValue(x);

  for (int i = 0; i < _nIter; ++i) {
    updateValues(x);
    x -= d2f(x).partialPivLu().solve(df(x));
    checkLimits(&x);
    checkPeriodical(&x);

    const double chi2New = calcTargetValue(x);
    const double dChi2 = std::fabs(chi2New - chi2Old);
    const bool chi2Converged = (dChi2 < _tol * (1. + std::fabs(chi2New)));
    // "&&" short-circuits, so the residuals are evaluated only when the
    // chi-square condition already holds. The boolean result is identical.
    const bool residualConverged = chi2Converged && (scaledResidual(x) < _tol);

    if (chi2Converged && residualConverged) {
      finalizeFit(x, i + 1);
      return;
    }
    chi2Old = chi2New;
  }

  // No convergence within the iteration budget: report the state of the last
  // iterate, exactly as before.
  onFitEnd(x);
  _errorCode = 1;
  Eigen::VectorXd dx = calcDParams(x);
  _dxTHdx = dx.dot(d2f(x) * dx);
  _invHessian = d2f(x).inverse();
  _iters = _nIter;
}

// =============================================================================
// Mapping between the compact vector of the free parameters (the one the
// external solver sees) and the full parameter vector of this class.
// =============================================================================

void nopt::Optimizer::buildFreeMap(FreeMap* map) const {
  map->xBase = getBeginParameterVector();
  // The Lagrange multipliers are not parameters of the external problem; they
  // are set to zero so that the constraint contributions evaluated at xBase do
  // not contain the meaningless (for the external solver) products lambda*d2h.
  for (const auto& el : _constraints) {
    if (!el.second->isEnabled()) continue;
    const auto lc = dynamic_cast<nopt::LagrangeConstraint*>(el.second);
    if (lc) map->xBase(lc->getLambdaIndex()) = 0.;
  }
  map->indices.clear();
  map->lower.clear();
  map->upper.clear();
  for (const auto& el : _targets) {
    const long bi = el.second->getBeginIndex();
    const long n = el.second->getN();
    for (long j = 0; j < n; ++j) {
      if (el.second->isFixedParameter(j)) continue;
      // -----------------------------------------------------------------------
      // The bounds handed to the solver must satisfy lb <= ub: nlopt refuses to
      // start otherwise ("bounds %d fail ..."). The limit pair itself is taken
      // as it is; the period window below only NARROWS it, and if the narrowing
      // produces an empty interval the raw limits are used instead.
      // -----------------------------------------------------------------------
      const double loRaw = el.second->getLowerLimit(j);
      const double hiRaw = el.second->getUpperLimit(j);
      double lo = loRaw;
      double hi = hiRaw;
      double left = 0., right = 0.;
      if (el.second->getPeriod(j, &left, &right) && (right > left)) {
        // A periodical parameter is defined modulo its period, therefore every
        // representative of an equivalence class describes the same physics. The
        // search box is narrowed to the single period which contains the
        // measured value: this cannot exclude any physical configuration (the
        // objective is exactly periodic), and it makes the box small, which
        // matters for the solvers that rely on the box. The Newton backend does
        // not use this map at all, so its behaviour is unaffected.
        const double period = right - left;
        const double ref = el.second->getInitialParameters()(j);
        const double wlo = std::max(loRaw, ref - 0.5 * period);
        const double whi = std::min(hiRaw, ref + 0.5 * period);
        if (wlo <= whi) {
          lo = wlo;
          hi = whi;
        }
      }
      if (lo > hi) {
        // Contradictory limits (lower > upper), i.e. a misconfiguration. The
        // parameter cannot be bounded and is handed to the solver as unbounded,
        // which is the only choice that keeps the run going.
        lo = -std::numeric_limits<double>::infinity();
        hi = std::numeric_limits<double>::infinity();
      }
      map->indices.push_back(bi + j);
      map->lower.push_back(lo);
      map->upper.push_back(hi);
    }
  }
}

void nopt::Optimizer::toFullParams(const FreeMap& map, const double* y,
                                   Eigen::VectorXd* xfull) const {
  *xfull = map.xBase;
  for (std::size_t k = 0; k < map.indices.size(); ++k) {
    (*xfull)(map.indices[k]) = y[k];
  }
  // The periodical parameters are wrapped relative to their measured values, so
  // that an integer number of periods neither changes the four-momentum and
  // trajectory formulas (the azimuthal angle enters them only through sin/cos)
  // nor inflates the penalty term (which is evaluated relative to the measured
  // value).
  checkPeriodical(xfull);
}

// =============================================================================
// Objective and constraints in the form required by the external solver.
// =============================================================================

double nopt::Optimizer::evalChi2(const Eigen::VectorXd& x) const {
  double result = 0.;
  for (const auto& el : _targets) {
    result += el.second->getTargetValue(x);
  }
  for (const auto& el : _constraints) {
    if (!el.second->isEnabled()) continue;
    if (dynamic_cast<nopt::NonLagrangeConstraint*>(el.second)) {
      result += el.second->f(x, true);
    }
  }
  return result;
}

Eigen::VectorXd nopt::Optimizer::evalChi2Grad(const Eigen::VectorXd& x) const {
  Eigen::VectorXd result = Eigen::VectorXd::Zero(_n);
  for (const auto& el : _targets) {
    const long bi = el.second->getBeginIndex();
    const long n = el.second->getN();
    if (0 == n) continue;
    result.segment(bi, n) += el.second->df(x.segment(bi, n), true);
  }
  for (const auto& el : _constraints) {
    if (!el.second->isEnabled()) continue;
    if (dynamic_cast<nopt::NonLagrangeConstraint*>(el.second)) {
      result += el.second->df(x, true);
    }
  }
  for (const auto& el : _targets) {
    for (long j : el.second->getFixedParamIndices()) {
      result(el.second->getBeginIndex() + j) = 0.;
    }
  }
  return result;
}

void nopt::Optimizer::recoverLagrangeMultipliers(
    const std::vector<nopt::Constraint*>& eqs, const FreeMap& map,
    Eigen::VectorXd* x) const {
  const long m = static_cast<long>(eqs.size());
  const long nfree = static_cast<long>(map.indices.size());
  if ((0 == m) || (0 == nfree)) return;
  // A: Jacobian of the constraints with respect to the FREE parameters,
  // g: gradient of the chi-square with respect to the same parameters.
  Eigen::MatrixXd A(m, nfree);
  for (long i = 0; i < m; ++i) {
    const auto eq = dynamic_cast<nopt::EqualityLagrangeConstraint*>(eqs[i]);
    const Eigen::VectorXd d = eq->calcGradient(*x);
    for (long k = 0; k < nfree; ++k) A(i, k) = d(map.indices[k]);
  }
  const Eigen::VectorXd gFull = evalChi2Grad(*x);
  Eigen::VectorXd g(nfree);
  for (long k = 0; k < nfree; ++k) g(k) = gFull(map.indices[k]);
  // Stationarity at the solution:  grad(chi2) + A^T lambda = 0.
  // Multiplying from the left by A gives the normal equations
  //     (A A^T) lambda = -A grad(chi2).
  // The complete orthogonal decomposition is used so that a rank deficient
  // Jacobian (e.g. two equivalent constraints) gives the minimum norm solution
  // instead of a failure.
  const Eigen::MatrixXd AAt = A * A.transpose();
  const Eigen::VectorXd rhs = -(A * g);
  const Eigen::VectorXd lambda =
      AAt.completeOrthogonalDecomposition().solve(rhs);
  for (long i = 0; i < m; ++i) {
    const auto eq = dynamic_cast<nopt::LagrangeConstraint*>(eqs[i]);
    (*x)(eq->getLambdaIndex()) = lambda(i);
  }
}

// =============================================================================
// Callbacks of the external solver.
// =============================================================================

#ifdef KFBASE_HAVE_NLOPT

double nopt::Optimizer::nloptObjective(unsigned n, const double* y, double* grad,
                                       void* data) {
  CallbackData* ctx = static_cast<CallbackData*>(data);
  Eigen::VectorXd x;
  ctx->self->toFullParams(*(ctx->map), y, &x);
  ++ctx->nevals;
  if (grad) {
    const Eigen::VectorXd g = ctx->self->evalChi2Grad(x);
    for (unsigned k = 0; k < n; ++k) grad[k] = g(ctx->map->indices[k]);
  }
  return ctx->self->evalChi2(x);
}

void nopt::Optimizer::nloptConstraint(unsigned m, double* result, unsigned n,
                                      const double* y, double* grad, void* data) {
  CallbackData* ctx = static_cast<CallbackData*>(data);
  Eigen::VectorXd x;
  ctx->self->toFullParams(*(ctx->map), y, &x);
  // NLopt expects the gradient of the i-th constraint in row-major order:
  // grad[i * n + k] = d g_i / d y_k.
  for (unsigned i = 0; i < m; ++i) {
    const auto eq =
        dynamic_cast<nopt::EqualityLagrangeConstraint*>(ctx->eqs[i]);
    result[i] = eq->calcSignedResidual(x);
    if (grad) {
      const Eigen::VectorXd d = eq->calcGradient(x);
      for (unsigned k = 0; k < n; ++k) grad[i * n + k] = d(ctx->map->indices[k]);
    }
  }
}

#endif  // KFBASE_HAVE_NLOPT

// =============================================================================
// NLopt backend.
// =============================================================================

void nopt::Optimizer::optimizeNlopt() {
#ifdef KFBASE_HAVE_NLOPT
  // The enabled equality constraints, in a fixed order for the whole
  // optimization. NonLagrangeConstraint objects are not passed to the solver:
  // they are penalty terms and are already part of the objective.
  std::vector<nopt::Constraint*> eqs;
  for (const auto& el : _constraints) {
    if (!el.second->isEnabled()) continue;
    if (dynamic_cast<nopt::EqualityLagrangeConstraint*>(el.second)) {
      eqs.push_back(el.second);
    }
  }

  FreeMap map;
  buildFreeMap(&map);
  onFitBegin(map.xBase);

  const unsigned nfree = static_cast<unsigned>(map.indices.size());
  if (0 == nfree) {
    // Nothing to minimize: the whole parameter vector is fixed and only the
    // multipliers have to be recovered.
    Eigen::VectorXd x = map.xBase;
    recoverLagrangeMultipliers(eqs, map, &x);
    finalizeFit(x, 0);
    return;
  }

  // Tolerances of the equality constraints. They mirror the dimensionless
  // criterion of the Newton backend ("every constraint is reduced to the
  // fraction tolerance of its own initial violation"), expressed as an absolute
  // tolerance, because this is what the solver expects.
  std::vector<double> eqTol(eqs.size(), _tol);
  for (std::size_t i = 0; i < eqs.size(); ++i) {
    const auto eq = dynamic_cast<nopt::EqualityLagrangeConstraint*>(eqs[i]);
    const double r0 = eq->calcResidual(map.xBase);
    eqTol[i] = (r0 > 0.) ? std::max(_tol * r0, CONSTRAINT_TOL_FLOOR)
                         : _tol;
  }

  CallbackData ctx;
  ctx.self = this;
  ctx.map = &map;
  ctx.eqs = eqs;
  ctx.nevals = 0;

  // nlopt::opt has no default constructor in some versions of the library and
  // is not copyable, therefore the object is held through a pointer.
  std::unique_ptr<nlopt::opt> opt;
  switch (_algorithm) {
    case ALGO_NLOPT_SLSQP:
      opt.reset(new nlopt::opt(nlopt::LD_SLSQP, nfree));
      break;
    case ALGO_NLOPT_COBYLA:
      // COBYLA is derivative-free: the "grad" argument of the callbacks stays
      // null and the derivatives are obtained inside the library.
      opt.reset(new nlopt::opt(nlopt::LN_COBYLA, nfree));
      break;
    case ALGO_NLOPT_AUGLAG_LBFGS: {
      opt.reset(new nlopt::opt(nlopt::LD_AUGLAG, nfree));
      nlopt::opt local(nlopt::LD_LBFGS, nfree);
      local.set_ftol_rel(_tol);
      local.set_xtol_rel(_tol);
      opt->set_local_optimizer(local);
      break;
    }
    default:
      opt.reset(new nlopt::opt(nlopt::LD_SLSQP, nfree));
      break;
  }

  try {
    opt->set_lower_bounds(map.lower);
    opt->set_upper_bounds(map.upper);
    opt->set_min_objective(nloptObjective, &ctx);
    if (!eqs.empty()) {
      opt->add_equality_mconstraint(nloptConstraint, &ctx, eqTol);
    }
    // The budget is expressed in function evaluations; it is clamped to the
    // range accepted by the library.
    const long maxEval = getMaxNumberOfEvaluations();
    opt->set_maxeval(static_cast<int>(std::min<long>(maxEval, 2000000000L)));
    opt->set_ftol_rel(_tol);
    opt->set_xtol_rel(_tol);

    // -------------------------------------------------------------------------
    // Starting point: the current values of the free parameters, PROJECTED onto
    // the allowed box.
    //
    // nlopt checks the starting point against the bounds before doing anything
    // else and refuses to run if it is outside ("bounds %d fail lb <= x <= ub").
    // The Newton backend never checks the starting point: checkLimits() is
    // applied only to the points produced by the iterations, so a measured value
    // outside the allowed range - which does happen for the tracks that the
    // quality cuts used to reject, e.g. pt = 2.3 GeV with pt <= 1.1 GeV - is
    // silently kept and the parameter stays pinned there for the whole fit. For
    // an external solver the starting point has to be feasible: it is projected
    // onto the box here. For every parameter that is already inside its limits
    // this is a no-op.
    // -------------------------------------------------------------------------
    std::vector<double> y(nfree);
    for (unsigned k = 0; k < nfree; ++k) {
      double v = map.xBase(map.indices[k]);
      if (v < map.lower[k]) v = map.lower[k];
      if (v > map.upper[k]) v = map.upper[k];
      y[k] = v;
    }

    double minf = 0.;
    bool solverOk = false;
    std::string solverMsg;
    try {
      const nlopt::result res = opt->optimize(y, minf);
      solverOk = (nlopt::SUCCESS == res) || (nlopt::FTOL_REACHED == res) ||
                 (nlopt::XTOL_REACHED == res) || (nlopt::STOPVAL_REACHED == res);
      if (!solverOk) {
        solverMsg = "the solver stopped at its budget of function evaluations";
      }
    } catch (const std::exception& e) {
      // -----------------------------------------------------------------------
      // nlopt.hpp reports every NEGATIVE return code as an exception, so both a
      // genuine failure and NLOPT_ROUNDOFF_LIMITED arrive here. The latter means
      // "the iteration cannot improve the point any further at the precision of
      // the machine", i.e. a numerical minimum has been reached; whether the
      // result is acceptable is decided below from the constraint residuals, the
      // same way as in the Newton backend.
      // -----------------------------------------------------------------------
      solverMsg = e.what();
      solverOk = (std::string::npos != solverMsg.find("roundoff"));
    }

    // Reconstruct the full vector, recover the multipliers and run exactly the
    // same finalization as the Newton backend.
    Eigen::VectorXd x;
    toFullParams(map, y.data(), &x);
    recoverLagrangeMultipliers(eqs, map, &x);

    // The result is accepted when every equality constraint is satisfied to the
    // dimensionless accuracy used by the Newton backend.
    bool feasible = true;
    for (std::size_t i = 0; i < eqs.size(); ++i) {
      const auto eq = dynamic_cast<nopt::EqualityLagrangeConstraint*>(eqs[i]);
      if (eq->calcResidual(x) > eqTol[i]) {
        feasible = false;
        break;
      }
    }

    if (solverOk && feasible) {
      finalizeFit(x, ctx.nevals);
    } else {
      // -----------------------------------------------------------------------
      // Diagnostics of a NON-fatal condition: the solver stopped short of the
      // requested accuracy, or reached a point where the constraints are not
      // satisfied closely enough. This is a normal event for the NLopt based
      // algorithms (NLOPT_ROUNDOFF_LIMITED is a documented, often acceptable
      // termination, and the evaluation budget is finite), therefore the line
      // is printed only when the diagnostics switch is ON. The switch changes
      // nothing but the printout: _errorCode, the parameters and the covariance
      // matrices are set below in exactly the same way in both cases.
      // -----------------------------------------------------------------------
      if (_externalWarnings) {
        std::cerr << "[kfbase] external optimizer did not converge";
        if (!solverMsg.empty()) std::cerr << ": " << solverMsg;
        std::cerr << std::endl;
      }
      onFitEnd(x);
      _errorCode = 1;
      Eigen::VectorXd dx = calcDParams(x);
      _dxTHdx = dx.dot(_finalHessian * dx);
      _invHessian = _finalHessian.inverse();
      _iters = static_cast<int>(ctx.nevals);
    }
  } catch (const std::exception& e) {
    // -------------------------------------------------------------------------
    // A failure while setting up the solver (a rejected bound, a rejected
    // constraint list, ...). This is also a per-call condition - it repeats for
    // every event - therefore it is subject to the same diagnostics switch.
    // The object is never left in an undefined state: the initial parameters
    // are reported and the error code says that the fit did not converge.
    // -------------------------------------------------------------------------
    if (_externalWarnings) {
      std::cerr << "[kfbase] external optimizer could not be started: "
                << e.what() << std::endl;
    }
    Eigen::VectorXd x = map.xBase;
    onFitEnd(x);
    _errorCode = 1;
    _dxTHdx = 0.;
    _invHessian = Eigen::MatrixXd();
    _iters = 0;
  }
#else
  // The message below describes the CONFIGURATION of the library, not a
  // per-event condition, therefore it is not affected by the diagnostics switch.
  std::cerr << "[WARNING] kfbase has been built without NLopt: falling back to "
            << "the built-in Newton method" << std::endl;
  optimizeNewton();
#endif
}

// =============================================================================
// Per-target callbacks of the beginning and of the end of the fit.
//
// They MUST be defined here: they are declared in the header and are called by
// optimizeNewton(), optimizeNlopt(), finalizeFit() and updateInitialParams().
// Without these definitions the library refers to symbols that do not exist.
// =============================================================================

void nopt::Optimizer::onFitBegin(const Eigen::VectorXd& x) {
  // _initialOutputMomentum / _initialInputMomentum (and, for the vertex based
  // objects, the "initial" vertex positions) of every target function are
  // recomputed from the starting vector of parameters.
  for (auto& el : _targets) {
    el.second->onFitBegin(x);
  }
}

void nopt::Optimizer::onFitEnd(const Eigen::VectorXd& x) {
  // Refresh the cached f / df / d2f of every target function so that the values
  // reported by getTargetValue(name) and by getChiSquare(name) correspond to the
  // final parameters. updateValues() is called at the BEGINNING of every
  // iteration, so without this refresh the caches would still belong to the
  // vector of parameters with which the last iteration was started.
  updateValues(x);
  for (auto& el : _targets) {
    el.second->setFinalParameters(x);
    el.second->onFitEnd(x);
  }
  // The Lagrange multipliers of the final point are stored in their constraints
  // so that getFinalLagrangeMultiplier() reports the fitted values.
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
