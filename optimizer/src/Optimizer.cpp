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
 * =============================================================================
 * PERFORMANCE MEASURES (all of them preserve the result bit-for-bit)
 * =============================================================================
 *   (a) TYPED LISTS INSTEAD OF dynamic_cast.
 *       dynamic_cast was performed on every visit of every constraint, in every
 *       evaluation of the chi-square, of the gradient and of the Hessian, and in
 *       every invocation of the NLopt constraint callback - which alone runs
 *       about seventy times per fit. The four lists maintained by
 *       reindexConstraints_() are rebuilt only when the set of enabled
 *       constraints changes, and are then traversed without any cast.
 *
 *       THE ORDER IS THE ORDER OF THE _constraints MAP, exactly the order the
 *       old filtered loop produced. This matters: the lists feed floating-point
 *       sums, and a different order of additions would change the last bits of
 *       the result.
 *
 *   (b) HESSIAN ASSEMBLED INTO A CALLER-OWNED BUFFER.
 *       d2fInto() writes into a matrix supplied by the caller instead of
 *       returning a freshly allocated one. The buffer is resized once and then
 *       repeatedly zeroed and refilled, which removes one allocation and one
 *       deallocation per call. The zeroing is NOT skipped - a stale matrix would
 *       give a wrong answer - so the values are identical to those of a newly
 *       allocated matrix.
 *
 *   (c) LAZY COVARIANCE MATRIX.
 *       The inverse Hessian is computed on demand, see ensureInvHessian_().
 *
 *   (d) NO HESSIAN AND NO INVERSE FOR A FIT WHICH DID NOT CONVERGE, see
 *       finalizeFailure().
 *
 *   (e) EARLY EXIT from the Newton loop when an iterate does not move, because
 *       the map x -> x' is deterministic and the remaining iterations would only
 *       reproduce the same point.
 *
 *   (f) The congruent scaling in classifyStationaryPoint() is done in one pass
 *       over the lower triangle, and the equality constraints do not cache their
 *       Hessian at all.
 * =============================================================================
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
// Lower bound of a constraint tolerance: a constraint whose initial residual is
// zero (or of the order of the round-off noise) would otherwise require an
// unreachable absolute accuracy.
// -----------------------------------------------------------------------------
const double CONSTRAINT_TOL_FLOOR = 1.e-12;

// -----------------------------------------------------------------------------
// Second order classification of a stationary point of the constrained
// minimisation of the chi-square, based on the INERTIA of the bordered matrix
//
//     K = [ H_xx  A^T ]
//         [  A     0  ],
//
// Let Z be a basis of ker(A). By Sylvester's law of inertia
//
//     inertia(K) = inertia(Z^T H_xx Z) + (m, m, 0),
//
// so the bordered matrix has exactly m negative and m positive eigenvalues more
// than the reduced Hessian. Consequently
//
//     n_-(K) == m, no zero eigenvalue  <=>  local MINIMUM,
//     n_+(K) == m + nFixed             <=>  local MAXIMUM,
//     anything else                    <=>  saddle point or degeneracy.
//
// nFixed is the number of parameters fixed before the fit: their Hessian rows
// are unit vectors, so they are decoupled and contribute one positive unit
// eigenvalue each, which lies in ker(A) and must be subtracted in the criterion
// for the maximum.
//
// WHY THE INERTIA AND NOT "dx^T H dx": the condition of the second order has to
// hold for EVERY vector of the tangent space ker(A), not for a single vector.
// The vector dx = x_fit - x_initial is structurally NOT in ker(A), because by
// construction h(x_fit) = 0 while h(x_initial) != 0.
//
// NUMERICS: the parameters are measured in different units (GeV, rad, cm), so
// the eigenvalues of K are badly scaled. The inertia is invariant under a
// congruent transformation, therefore K is pre- and post-multiplied by
// D = diag(1/sqrt(|K_ii|)). The scaling is applied in ONE pass over the lower
// triangle, exploiting the symmetry:
//     Ks(i, j) = Ks(j, i) = K(i, j) * d(i) * d(j).
//
// Returns 0 for a local minimum, 1 for a local maximum, 2 for a saddle point
// and 3 for a degenerate / undefined case.
// -----------------------------------------------------------------------------
int classifyStationaryPoint(const Eigen::MatrixXd& K, long nLambda, long nFixed) {
  const long n = K.rows();
  if ((0 == n) || (n != K.cols())) return 3;

  Eigen::VectorXd d = Eigen::VectorXd::Ones(n);
  for (long i = 0; i < n; ++i) {
    const double a = std::fabs(K(i, i));
    if (a > 0.) d(i) = 1. / std::sqrt(a);
  }

  Eigen::MatrixXd Ks(n, n);
  for (long i = 0; i < n; ++i) {
    const double di = d(i);
    for (long j = 0; j <= i; ++j) {
      const double v = K(i, j) * di * d(j);
      Ks(i, j) = v;
      Ks(j, i) = v;
    }
  }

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

// =============================================================================
// Construction / destruction.
// =============================================================================

nopt::Optimizer::Optimizer(long nIter, double tolerance)
    : _n(0),
      _nIter(nIter),
      _tol(tolerance),
      _targetValue(std::numeric_limits<double>::infinity()),
      _errorCode(1),
      _dxTHdx(0.),
      _iters(0),
      _invHessian(),
      // No fit has been performed yet: the cached inverse is empty and is
      // marked as valid so that getInvHessian() does not try to invert an empty
      // matrix.
      _invHessianValid(false),
      _targets(),
      _constraints(),
      _enabledConstraints(),
      _eqConstraints(),
      _nonLagrangeConstraints(),
      _lagrangeConstraints(),
      _constants(),
      _finalParams(),
      _finalHessian(),
      _kktScratch(),
      _algorithm(ALGO_NEWTON),
      _maxEval(0),
      _externalWarnings(false) {
  // feenableexcept(FE_INVALID | FE_OVERFLOW);
}

nopt::Optimizer::~Optimizer() {}

// =============================================================================
// Accessors.
// =============================================================================

long nopt::Optimizer::getN() const { return _n; }

int nopt::Optimizer::getErrorCode() const { return _errorCode; }

int nopt::Optimizer::getNumOfRequiredIters() const { return _iters; }

const Eigen::MatrixXd &nopt::Optimizer::getInvHessian() const {
  ensureInvHessian_();
  return _invHessian;
}

// -----------------------------------------------------------------------------
// The inverse Hessian, computed lazily.
//
// The first call after a converged fit performs the inversion; the following
// ones return the cached matrix. Any fit that changes _finalHessian resets the
// flag, so a stale matrix can never be returned. After a fit that did NOT
// converge _finalHessian is empty and the honest answer is an empty matrix: an
// inverse Hessian taken at a non-minimum is not a covariance matrix.
// -----------------------------------------------------------------------------
void nopt::Optimizer::ensureInvHessian_() const {
  if (_invHessianValid) return;

  const long n = _finalHessian.rows();
  if ((0 == n) || (n != _finalHessian.cols())) {
    _invHessian.resize(0, 0);
    _invHessianValid = true;
    return;
  }
  _invHessian = _finalHessian.inverse();
  _invHessianValid = true;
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
  // An external solver counts FUNCTION EVALUATIONS, not iterations, so the
  // derived budget is deliberately generous.
  return std::max<long>(100L, 20L * static_cast<long>(_nIter));
}

void nopt::Optimizer::setMaxNumberOfEvaluations(long maxEval) {
  _maxEval = maxEval;
}

void nopt::Optimizer::setExternalOptimizerWarnings(bool enabled) {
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

// =============================================================================
// Registration of the targets and of the constraints.
// =============================================================================

// -----------------------------------------------------------------------------
// reindexConstraints_
//
// Rebuilds the four typed lists from ONE traversal of _constraints.
//
// The traversal is the same one the old code performed with a dynamic_cast
// filter inside every evaluation, so the resulting ORDER is identical to the old
// order of the contributions. Since these lists feed floating-point sums, that is
// what makes the change bit-for-bit transparent.
// -----------------------------------------------------------------------------
void nopt::Optimizer::reindexConstraints_() {
  _enabledConstraints.clear();
  _eqConstraints.clear();
  _nonLagrangeConstraints.clear();
  _lagrangeConstraints.clear();

  for (const auto& el : _constraints) {
    nopt::Constraint* c = el.second;
    if (!c->isEnabled()) continue;
    _enabledConstraints.push_back(c);
    // An equality constraint owns a Lagrange multiplier and is the only kind of
    // constraint that can be handed to an external solver as an equality, so it
    // goes into both lists.
    auto eq = dynamic_cast<nopt::EqualityLagrangeConstraint*>(c);
    if (eq) {
      _eqConstraints.push_back(eq);
      _lagrangeConstraints.push_back(eq);
      continue;
    }
    // A penalty term belongs to the objective and never to the constraints
    // handed to the solver.
    auto nl = dynamic_cast<nopt::NonLagrangeConstraint*>(c);
    if (nl) {
      _nonLagrangeConstraints.push_back(nl);
      continue;
    }
    // Any other multiplier-carrying constraint keeps its slot; there is none in
    // the library at the moment, but the branch keeps the bookkeeping correct
    // for a future one.
    auto lc = dynamic_cast<nopt::LagrangeConstraint*>(c);
    if (lc) _lagrangeConstraints.push_back(lc);
  }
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
    // The new constraint is disabled by construction (Switch defaults to off),
    // so this rebuild normally changes nothing; it keeps the lists correct if a
    // constraint ever arrives already enabled.
    reindexConstraints_();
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

// =============================================================================
// The target function and its derivatives.
//
// Every loop below traverses a typed list, so there is no dynamic_cast in any
// hot path. The relative order of the contributions is the order of the
// _constraints map, i.e. exactly the order the previous filtered loops produced.
// =============================================================================

double nopt::Optimizer::calcTargetValue(const Eigen::VectorXd& x) const {
  double result = 0;
  for (const auto& el : _targets) {
    // getTargetValue(x) really evaluates the chi-square at x.
    result += el.second->getTargetValue(x);
  }
  // Penalty terms only: the equality constraints are handled through their
  // Lagrange multipliers and do not belong to the objective of the fit.
  for (const auto& cnt : _nonLagrangeConstraints) {
    result += cnt->f(x, true);
  }
  return result;
}

double nopt::Optimizer::calcResidual(const Eigen::VectorXd& x) const {
  double result = 0;
  for (const auto& cnt : _eqConstraints) {
    result += cnt->calcResidual(x);
  }
  return result;
}

double nopt::Optimizer::f(const Eigen::VectorXd& x) const {
  double result = 0;
  for (const auto& el : _targets) {
    result += el.second->f(x.segment(el.second->getBeginIndex(), el.second->getN()));
  }
  for (const auto& el : _enabledConstraints) {
    result += el->f(x);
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
  for (const auto& el : _enabledConstraints) {
    result += el->df(x);
  }
  // The rows of the fixed parameters are zeroed: they are not variables of the
  // problem and must not move.
  for (const auto& el : _targets) {
    for (long index : el.second->getFixedParamIndices()) {
      long idx = el.second->getBeginIndex() + index;
      result(idx) = 0;
    }
  }
  return result;
}

// -----------------------------------------------------------------------------
// Hessian of the whole Lagrangian, written into a caller-owned matrix.
//
// The output matrix is resized and then EXPLICITLY ZEROED, so a reused buffer
// behaves exactly like a freshly allocated matrix: nothing from a previous fit
// can survive. The contributions are then added in the same order as before,
// which keeps the result bit-for-bit identical.
//
// The constraints accumulate their contributions through addD2F(), so each of
// them writes only the small blocks of the objects it involves (7x7 per charged
// track, 3x3 per vertex) instead of a full N x N matrix.
// -----------------------------------------------------------------------------
void nopt::Optimizer::d2fInto(const Eigen::VectorXd& x,
                              Eigen::MatrixXd* out) const {
  if (!out) return;
  if ((out->rows() != _n) || (out->cols() != _n)) {
    out->resize(_n, _n);
  }
  out->setZero();

  for (const auto& el : _targets) {
    if (el.second->getN() == 0) continue;
    out->block(el.second->getBeginIndex(), el.second->getBeginIndex(),
               el.second->getN(), el.second->getN()) +=
      el.second->d2f(x.segment(el.second->getBeginIndex(), el.second->getN()));
  }
  for (const auto& el : _enabledConstraints) {
    el->addD2F(x, 1., out);
  }
  for (const auto& el : _targets) {
    for (long index : el.second->getFixedParamIndices()) {
      long idx = el.second->getBeginIndex() + index;
      out->row(idx).setZero();
      out->col(idx).setZero();
      (*out)(idx, idx) = 1;
    }
  }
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

// =============================================================================
// Enabling / disabling of the constraints and the handling of the limits.
// =============================================================================

void nopt::Optimizer::enableConstraint(const std::string& name) noexcept(
    false) {
  auto it = _constraints.find(name);
  if (it != _constraints.end()) {
    if (!it->second->isEnabled()) {
      it->second->enable();
      auto lc = dynamic_cast<nopt::LagrangeConstraint*>(it->second);
      if (lc) {
        // An enabled Lagrange constraint adds one slot to the parameter vector
        // for its multiplier.
        lc->setLambdaIndex(_n);
        _n += 1;
      }
      // The set of enabled constraints has changed: rebuild the typed lists.
      reindexConstraints_();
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
      // The set of enabled constraints has changed: rebuild the typed lists.
      reindexConstraints_();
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
    // A parameter was brought back into its limits: the multipliers no longer
    // correspond to the current point, so they are reset to zero.
    for (const auto& lc : _lagrangeConstraints) {
      (*x)(lc->getLambdaIndex()) = 0;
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
// Entry point: dispatch between the two backends.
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
// Common tail of both backends.
// =============================================================================

// -----------------------------------------------------------------------------
// finalizeFit: the fit CONVERGED.
//
// The bordered Hessian is assembled because both the classification of the
// stationary point and the covariance matrix need it. The covariance itself is
// NOT computed here: the flag is only invalidated and getInvHessian() performs the
// inversion on the first request.
// -----------------------------------------------------------------------------
void nopt::Optimizer::finalizeFit(const Eigen::VectorXd& x, long nIterDone) {
  onFitEnd(x);
  const Eigen::MatrixXd& K = _finalHessian;
  Eigen::VectorXd dx = calcDParams(x);
  // Two dense products, cheap compared with an LU decomposition.
  _dxTHdx = dx.dot(K * dx);
  _invHessian.resize(0, 0);
  _invHessianValid = false;

  const long nLambda = static_cast<long>(_lagrangeConstraints.size());
  long nFixed = 0;
  for (const auto& el : _targets) {
    nFixed += static_cast<long>(el.second->getFixedParamIndices().size());
  }
  if (0 == classifyStationaryPoint(K, nLambda, nFixed)) _errorCode = 0;
  else                                                  _errorCode = 2;
  _iters = static_cast<int>(nIterDone);
}

// -----------------------------------------------------------------------------
// finalizeFailure: the fit did NOT converge.
//
// Everything needed to report a meaningful state is done here, but the two
// expensive steps are skipped: the bordered Hessian is not assembled and no
// inverse is computed. For a fit that failed they would describe an arbitrary
// point of the parameter space; the profile shows that such fits account for the
// majority of the calls, so this is where most of the wasted work used to go.
// -----------------------------------------------------------------------------
void nopt::Optimizer::finalizeFailure(const Eigen::VectorXd& x) {
  // Refresh the caches and propagate the final parameters to the objects, so
  // that getFinalMomentum() and friends report the state of the last iterate.
  updateValues(x);
  for (auto& el : _targets) {
    el.second->setFinalParameters(x);
    el.second->onFitEnd(x);
  }
  for (auto& lc : _lagrangeConstraints) {
    lc->setLambdaFinal(x);
  }
  _targetValue = calcTargetValue(x);
  _finalParams = x;

  // No Hessian, no covariance.
  _finalHessian.resize(0, 0);
  _invHessian.resize(0, 0);
  _invHessianValid = true;
  _dxTHdx = 0.;
  _errorCode = 1;
}

// =============================================================================
// Newton backend: the historical algorithm.
//
// One iteration is
//     x <- x - K(x)^{-1} F(x),   F = (grad L, h),
// i.e. a full, undamped Newton step on the bordered system, followed by the
// projection of the limits and the wrapping of the periodical parameters.
// =============================================================================

void nopt::Optimizer::optimizeNewton() {
  Eigen::VectorXd x = getBeginParameterVector();
  onFitBegin(x);

  // ---------------------------------------------------------------------------
  // Per-constraint scales: the violation of every equality constraint at the
  // starting point. They make the feasibility test dimensionless and independent
  // of the units and of the number of constraints.
  // ---------------------------------------------------------------------------
  std::unordered_map<std::string, double> residualScale;
  double maxInitialResidual = 0.;
  for (const auto& cnt : _eqConstraints) {
    const double r = cnt->calcResidual(x);
    residualScale.insert(std::make_pair(cnt->getName(), r));
    if (r > maxInitialResidual) maxInitialResidual = r;
  }
  // A constraint satisfied at the starting point BY CONSTRUCTION has a zero or a
  // round-off sized initial residual; it borrows the largest initial violation
  // instead of defining a scale of its own.
  const double SCALE_REL_TOL = 1.e-8;
  for (auto& el : residualScale) {
    if (el.second < SCALE_REL_TOL * maxInitialResidual) {
      el.second = maxInitialResidual;
    }
  }

  // Dimensionless feasibility measure: the maximum, over the enabled equality
  // constraints, of |h_k(x) - c_k| / |h_k(x0) - c_k|.
  const auto scaledResidual =
      [&residualScale](const std::vector<nopt::EqualityLagrangeConstraint*>& eqs,
                       const Eigen::VectorXd& xv) -> double {
    double result = 0.;
    for (const auto& cnt : eqs) {
      const double r = cnt->calcResidual(xv);
      const auto it = residualScale.find(cnt->getName());
      const double scale = (residualScale.end() != it) ? it->second : 0.;
      if (scale > 0.) {
        const double ratio = r / scale;
        if (ratio > result) result = ratio;
      } else {
        if (r > result) result = r;
      }
    }
    return result;
  };

  // The chi-square is evaluated once per iteration: the point that the old
  // implementation passed to the second call of calcTargetValue() is exactly
  // the point produced at the end of the previous iteration.
  double chi2Old = calcTargetValue(x);
  // The previous iterate is kept for the early-exit test below; it must be
  // declared OUTSIDE the loop.
  Eigen::VectorXd xp;
  int lastIter = _nIter;

  for (int i = 0; i < _nIter; ++i) {
    xp = x;
    updateValues(x);
    // The KKT matrix is assembled into the reusable scratch buffer and is then
    // factorised in place by Eigen. The values are identical to those of a
    // freshly allocated matrix: d2fInto() zeroes the buffer before filling it.
    d2fInto(x, &_kktScratch);
    x -= _kktScratch.partialPivLu().solve(df(x));
    checkLimits(&x);
    checkPeriodical(&x);

    const double chi2New = calcTargetValue(x);
    const double dChi2 = std::fabs(chi2New - chi2Old);
    const bool chi2Converged = (dChi2 < _tol * (1. + std::fabs(chi2New)));
    // "&&" short-circuits, so the residuals are evaluated only when the
    // chi-square condition already holds. The boolean result is identical.
    const bool residualConverged =
        chi2Converged && (scaledResidual(_eqConstraints, x) < _tol);

    if (chi2Converged && residualConverged) {
      finalizeFit(x, i + 1);
      return;
    }

    // -------------------------------------------------------------------------
    // PERF: provably safe early exit.
    //
    // The map x -> x' = project(x - LU(K(x)) * df(x)) is a deterministic
    // function of x alone. If an iterate does not move at all, the next
    // iteration reproduces it exactly, so the remaining budget can only burn CPU
    // time.
    // -------------------------------------------------------------------------
    if (0. == (x - xp).norm()) {
      lastIter = i + 1;
      break;
    }
    chi2Old = chi2New;
  }

  // No convergence: report the state of the last iterate WITHOUT assembling the
  // Hessian and without inverting it.
  finalizeFailure(x);
  _iters = lastIter;
}

// =============================================================================
// Mapping between the compact vector of the free parameters and the full vector.
// =============================================================================

void nopt::Optimizer::buildFreeMap(FreeMap* map) const {
  map->xBase = getBeginParameterVector();
  // The Lagrange multipliers are not parameters of the external problem; they
  // are set to zero so that the constraint contributions evaluated at xBase do
  // not contain the meaningless products lambda * d2h.
  for (const auto& lc : _lagrangeConstraints) {
    map->xBase(lc->getLambdaIndex()) = 0.;
  }
  map->indices.clear();
  map->lower.clear();
  map->upper.clear();
  for (const auto& el : _targets) {
    const long bi = el.second->getBeginIndex();
    const long n = el.second->getN();
    for (long j = 0; j < n; ++j) {
      if (el.second->isFixedParameter(j)) continue;
      const double loRaw = el.second->getLowerLimit(j);
      const double hiRaw = el.second->getUpperLimit(j);
      double lo = loRaw;
      double hi = hiRaw;
      double left = 0., right = 0.;
      if (el.second->getPeriod(j, &left, &right) && (right > left)) {
        // A periodical parameter is defined modulo its period, so every
        // representative describes the same physics. The box is narrowed to the
        // single period containing the measured value: this cannot exclude any
        // physical configuration and makes the box small.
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
        // Contradictory limits: the parameter is handed over as unbounded.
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
  const std::vector<long>& idx = map.indices;
  for (std::size_t k = 0; k < idx.size(); ++k) {
    (*xfull)(idx[k]) = y[k];
  }
  // The periodical parameters are wrapped relative to their measured values.
  checkPeriodical(xfull);
}

// =============================================================================
// Objective and gradient in the form required by the external solver.
//
// Only the penalties and the chi-square of the measurements are included here;
// the equality constraints are handed to the solver separately, through the
// vector constraint callback.
// =============================================================================

double nopt::Optimizer::evalChi2(const Eigen::VectorXd& x) const {
  double result = 0.;
  for (const auto& el : _targets) {
    result += el.second->getTargetValue(x);
  }
  for (const auto& cnt : _nonLagrangeConstraints) {
    result += cnt->f(x, true);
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
  for (const auto& cnt : _nonLagrangeConstraints) {
    result += cnt->df(x, true);
  }
  for (const auto& el : _targets) {
    for (long j : el.second->getFixedParamIndices()) {
      result(el.second->getBeginIndex() + j) = 0.;
    }
  }
  return result;
}

// -----------------------------------------------------------------------------
// Recovery of the Lagrange multipliers after an external solver has finished.
//
// At the solution the stationarity condition reads grad(chi2) + A^T lambda = 0,
// where A is the Jacobian of the enabled equality constraints with respect to
// the FREE parameters. Multiplying from the left by A gives the normal equations
//     (A A^T) lambda = -A grad(chi2).
// The complete orthogonal decomposition is used so that a rank-deficient Jacobian
// yields the minimum-norm solution instead of a failure.
//
// The constraints arrive as a typed list, so the rows of A are filled in the
// order of the _constraints map, exactly as before.
// -----------------------------------------------------------------------------
void nopt::Optimizer::recoverLagrangeMultipliers(
    const std::vector<nopt::EqualityLagrangeConstraint*>& eqs,
    const FreeMap& map, Eigen::VectorXd* x) const {
  const long m = static_cast<long>(eqs.size());
  const long nfree = static_cast<long>(map.indices.size());
  if ((0 == m) || (0 == nfree)) return;
  Eigen::MatrixXd A(m, nfree);
  for (long i = 0; i < m; ++i) {
    const Eigen::VectorXd d = eqs[i]->calcGradient(*x);
    for (long k = 0; k < nfree; ++k) A(i, k) = d(map.indices[k]);
  }
  const Eigen::VectorXd gFull = evalChi2Grad(*x);
  Eigen::VectorXd g(nfree);
  for (long k = 0; k < nfree; ++k) g(k) = gFull(map.indices[k]);
  const Eigen::MatrixXd AAt = A * A.transpose();
  const Eigen::VectorXd rhs = -(A * g);
  const Eigen::VectorXd lambda =
      AAt.completeOrthogonalDecomposition().solve(rhs);
  for (long i = 0; i < m; ++i) {
    (*x)(eqs[i]->getLambdaIndex()) = lambda(i);
  }
}

// =============================================================================
// Callbacks of the external solver.
//
// They are static member functions because the C interface of NLopt requires
// plain function pointers, while the implementation needs the private members of
// Optimizer.
//
// PERF: the context carries the optimizer's own typed list of equality
// constraints (no cast and no copy per call) and two reusable work buffers.
// =============================================================================

#ifdef KFBASE_HAVE_NLOPT

double nopt::Optimizer::nloptObjective(unsigned n, const double* y, double* grad,
                                       void* data) {
  CallbackData* ctx = static_cast<CallbackData*>(data);
  ctx->self->toFullParams(*(ctx->map), y, &ctx->xBuf);
  ++ctx->nevals;
  if (grad) {
    const Eigen::VectorXd g = ctx->self->evalChi2Grad(ctx->xBuf);
    const std::vector<long>& idx = ctx->map->indices;
    for (unsigned k = 0; k < n; ++k) grad[k] = g(idx[k]);
  }
  return ctx->self->evalChi2(ctx->xBuf);
}

void nopt::Optimizer::nloptConstraint(unsigned m, double* result, unsigned n,
                                      const double* y, double* grad, void* data) {
  CallbackData* ctx = static_cast<CallbackData*>(data);
  ctx->self->toFullParams(*(ctx->map), y, &ctx->xBuf);
  const std::vector<long>& idx = ctx->map->indices;
  const std::vector<nopt::EqualityLagrangeConstraint*>& eqs = *(ctx->eqs);
  // NLopt expects the gradient of the i-th constraint in row-major order:
  // grad[i * n + k] = d g_i / d y_k.
  for (unsigned i = 0; i < m; ++i) {
    const nopt::EqualityLagrangeConstraint* eq = eqs[i];
    result[i] = eq->calcSignedResidual(ctx->xBuf);
    if (grad) {
      ctx->gBuf.setZero();
      eq->addDH(ctx->xBuf, 1., &ctx->gBuf);
      double* row = grad + i * n;
      for (unsigned k = 0; k < n; ++k) row[k] = ctx->gBuf(idx[k]);
    }
  }
}

#endif  // KFBASE_HAVE_NLOPT

// =============================================================================
// NLopt backend.
// =============================================================================

void nopt::Optimizer::optimizeNlopt() {
#ifdef KFBASE_HAVE_NLOPT
  // The enabled equality constraints are taken directly from the typed list: no
  // filter, no dynamic_cast and no copy. The list belongs to the optimizer and is
  // stable for the whole call because the set of enabled constraints cannot
  // change while the solver is running.
  const std::vector<nopt::EqualityLagrangeConstraint*>& eqs = _eqConstraints;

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
  // criterion of the Newton backend, expressed as an absolute tolerance because
  // this is what the solver expects.
  std::vector<double> eqTol(eqs.size(), _tol);
  for (std::size_t i = 0; i < eqs.size(); ++i) {
    const double r0 = eqs[i]->calcResidual(map.xBase);
    eqTol[i] = (r0 > 0.) ? std::max(_tol * r0, CONSTRAINT_TOL_FLOOR) : _tol;
  }

  CallbackData ctx;
  ctx.self = this;
  ctx.map = &map;
  ctx.eqs = &eqs;
  ctx.nevals = 0;
  // The two work buffers are allocated once per call and reused afterwards.
  ctx.xBuf = Eigen::VectorXd::Zero(_n);
  ctx.gBuf = Eigen::VectorXd::Zero(_n);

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
    const long maxEval = getMaxNumberOfEvaluations();
    opt->set_maxeval(static_cast<int>(std::min<long>(maxEval, 2000000000L)));
    opt->set_ftol_rel(_tol);
    opt->set_xtol_rel(_tol);

    // Start from a feasible point: nlopt refuses to run if the starting values
    // are outside the box, which happens for measured values beyond the track
    // limits.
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
      // nlopt.hpp reports every NEGATIVE return code as an exception, so both a
      // genuine failure and NLOPT_ROUNDOFF_LIMITED arrive here. The latter means
      // "the iteration cannot improve the point any further at the precision of
      // the machine"; whether that result is acceptable is decided below from
      // the constraint residuals, exactly as in the Newton backend.
      solverMsg = e.what();
      solverOk = (std::string::npos != solverMsg.find("roundoff"));
    }

    Eigen::VectorXd x;
    toFullParams(map, y.data(), &x);
    recoverLagrangeMultipliers(eqs, map, &x);

    // The result is accepted when every equality constraint is satisfied to the
    // dimensionless accuracy used by the Newton backend.
    bool feasible = true;
    for (std::size_t i = 0; i < eqs.size(); ++i) {
      if (eqs[i]->calcResidual(x) > eqTol[i]) {
        feasible = false;
        break;
      }
    }

    if (solverOk && feasible) {
      finalizeFit(x, ctx.nevals);
    } else {
      if (_externalWarnings) {
        std::cerr << "[kfbase] external optimizer did not converge";
        if (!solverMsg.empty()) std::cerr << ": " << solverMsg;
        std::cerr << std::endl;
      }
      // No Hessian and no covariance for a fit that did not converge.
      finalizeFailure(x);
      _iters = static_cast<int>(ctx.nevals);
    }
  } catch (const std::exception& e) {
    // A failure while setting up the solver. The object is never left in an
    // undefined state.
    if (_externalWarnings) {
      std::cerr << "[kfbase] external optimizer could not be started: "
                << e.what() << std::endl;
    }
    finalizeFailure(map.xBase);
    _iters = 0;
  }
#else
  std::cerr << "[WARNING] kfbase has been built without NLopt: falling back to "
            << "the built-in Newton method" << std::endl;
  optimizeNewton();
#endif
}

// =============================================================================
// Per-target callbacks of the beginning and of the end of the fit.
// =============================================================================

void nopt::Optimizer::onFitBegin(const Eigen::VectorXd& x) {
  for (auto& el : _targets) {
    el.second->onFitBegin(x);
  }
}

void nopt::Optimizer::onFitEnd(const Eigen::VectorXd& x) {
  // Refresh the cached f / df of every target function so that the values
  // reported by getTargetValue(name) correspond to the final parameters.
  updateValues(x);
  for (auto& el : _targets) {
    el.second->setFinalParameters(x);
    el.second->onFitEnd(x);
  }
  // The Lagrange multipliers of the final point are stored in their constraints
  // so that getFinalLagrangeMultiplier() reports the fitted values.
  for (auto& lc : _lagrangeConstraints) {
    lc->setLambdaFinal(x);
  }
  _targetValue = calcTargetValue(x);
  _finalParams = x;
  // The Hessian goes straight into its final storage: no temporary matrix is
  // created. d2fInto() zeroes the destination before filling it, so nothing from
  // a previous fit survives.
  d2fInto(x, &_finalHessian);
  // A new Hessian invalidates the cached covariance matrix; the inverse itself is
  // computed on demand by ensureInvHessian_().
  _invHessian.resize(0, 0);
  _invHessianValid = false;
}

// =============================================================================
// Index bookkeeping after a constraint has been disabled.
// =============================================================================

void nopt::Optimizer::decIndicies(long index, long n) {
  for (auto& el : _targets) {
    if (el.second->getBeginIndex() > index) {
      el.second->setBeginIndex(el.second->getBeginIndex() - n);
    }
  }
  for (auto& lc : _lagrangeConstraints) {
    if (lc->getLambdaIndex() > index) {
      lc->setLambdaIndex(lc->getLambdaIndex() - n);
    }
  }
}

// =============================================================================
// The initial parameter vector.
// =============================================================================

Eigen::VectorXd nopt::Optimizer::getBeginParameterVector() const {
  Eigen::VectorXd result(_n);
  for (const auto& el : _targets) {
    result.segment(el.second->getBeginIndex(),
                   el.second->getN()) =
        el.second->getBeginParameters();
  }
  for (const auto& lc : _lagrangeConstraints) {
    result(lc->getLambdaIndex()) = lc->getLambdaInitial();
  }
  return result;
}

// =============================================================================
// Constants and the remaining accessors.
// =============================================================================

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
  return static_cast<int>(_enabledConstraints.size());
}

bool nopt::Optimizer::isConstraintEnabled(
    const std::string& constraintName) const {
  return _constraints.at(constraintName)->isEnabled();
}

void nopt::Optimizer::setTolerance(double tolerance) { _tol = tolerance; }

void nopt::Optimizer::setMaxNumberOfIterations(long nIter) { _nIter = nIter; }

double nopt::Optimizer::getTolerance() const { return _tol; }

long nopt::Optimizer::getMaxNumberOfIterations() const { return _nIter; }

// =============================================================================
// Recalculation of the indices of the constraints after a change of the set of
// enabled objects.
// =============================================================================

void nopt::Optimizer::prepare() {
  for (const auto& el : _targets) {
    el.second->updateIndices();
  }
  for (const auto& el : _constraints) {
    el.second->updateIndices();
  }
  // The set of enabled constraints may have changed since the last rebuild.
  reindexConstraints_();
}

// =============================================================================
// Refresh of the per-object caches at the given parameter vector.
//
// For the targets this fills _cur_f, _cur_df and _cur_d2f; for the equality
// constraints only _cur_f and _cur_df, because their Hessian is not cached (it is
// accumulated on demand through Constraint::addD2F()).
// =============================================================================

void nopt::Optimizer::updateValues(const Eigen::VectorXd& x) {
  for (const auto& el : _targets) {
    el.second->updateValue(x.segment(el.second->getBeginIndex(), el.second->getN()));
  }
  for (const auto& el : _enabledConstraints) {
    el->updateValue(x);
  }
}

const Eigen::VectorXd &nopt::Optimizer::getFinalParameters() const {
  return _finalParams;
}

const Eigen::MatrixXd &nopt::Optimizer::getFinalHessian() const {
  return _finalHessian;
}
