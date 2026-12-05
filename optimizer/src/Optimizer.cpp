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
 * STRUCTURE OF THE FILE
 * =============================================================================
 *   1. anonymous namespace: the second-order classification of a stationary
 *      point (inertia of the bordered KKT matrix);
 *   2. constructor / destructor and the public interface;
 *   3. the building blocks f / df / d2f and the residual helpers;
 *   4. optimize(): dispatch between the built-in Newton backend and the NLopt
 *      backend;
 *   5. finalizeFit(): the common tail of both backends (Hessian, covariance,
 *      error code);
 *   6. optimizeNewton(): the historical algorithm;
 *   7. the mapping between the compact vector seen by NLopt and the full vector;
 *   8. the NLopt callbacks and the NLopt backend;
 *   9. onFitBegin() / onFitEnd() and the remaining accessors.
 *
 * =============================================================================
 * PERFORMANCE NOTES (do not remove - they explain why the code looks like this)
 * =============================================================================
 *   (a) d2f() accumulates the Hessian of every constraint through
 *       Constraint::addD2F(), so no constraint ever builds a full N x N matrix
 *       during an optimization. Only the small blocks of the objects involved
 *       (7x7 per charged track, 3x3 or 4x4 per vertex) are written.
 *   (b) the equality constraints do not cache their Hessian at all: their
 *       updateValue() refreshes the value and the gradient only.
 *   (c) the NLopt callbacks reuse the two work buffers carried by
 *       CallbackData (xBuf, gBuf) instead of allocating vectors per call.
 *   (d) optimizeNewton() exits early when an iterate does not move: the map
 *       x -> x' is deterministic, so the remaining iterations would reproduce
 *       the very same point. The reported state is identical to the one after
 *       exhausting the budget; only the iteration counter differs.
 *   (e) classifyStationaryPoint() builds the congruently scaled matrix in one
 *       pass over the lower triangle instead of materialising two temporaries.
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
// Lower bound of a constraint tolerance. A constraint whose initial residual is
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
// where H_xx is the Hessian of the Lagrangian and A is the m x n Jacobian of
// the enabled holonomic constraints.
//
// THEORY. Let Z be a basis of ker(A). By Sylvester's law of inertia
//
//     inertia(K) = inertia(Z^T H_xx Z) + (m, m, 0),
//
// i.e. the bordered matrix has exactly m negative and m positive eigenvalues
// more than the reduced Hessian Z^T H_xx Z. Consequently
//
//     n_-(K) == m, no zero eigenvalue  <=>  local MINIMUM,
//     n_+(K) == m + nFixed             <=>  local MAXIMUM,
//     anything else                    <=>  saddle point or degeneracy.
//
// Here nFixed is the number of parameters fixed before the fit: their Hessian
// rows are set to the corresponding unit vectors by the optimizer, so they are
// decoupled and contribute one positive unit eigenvalue each, which lies in
// ker(A) and therefore has to be subtracted in the criterion for the maximum.
//
// WHY THE INERTIA AND NOT "dx^T H dx". The condition of the second order has to
// hold for EVERY vector of the tangent space ker(A), not for a single vector.
// The vector dx = x_fit - x_initial is structurally NOT in ker(A), because by
// construction h(x_fit) = 0 while h(x_initial) != 0 - so a test based on dx
// measures the curvature in a direction which the criterion must exclude.
//
// NUMERICS. The parameters are measured in different units (GeV, rad, cm), so
// the eigenvalues of K are badly scaled. The inertia is invariant under a
// congruent transformation, therefore K is pre- and post-multiplied by
// D = diag(1/sqrt(|K_ii|)); after that the eigenvalues are of the order of one.
//
// PERF. The scaling is applied in ONE pass over the lower triangle, exploiting
// the symmetry: Ks(i, j) = Ks(j, i) = K(i, j) * d(i) * d(j). The previous
// implementation copied the matrix, scaled every row and every column (three
// full passes) and then allocated another matrix for "0.5*(Ks + Ks^T)".
//
// Returns 0 for a local minimum, 1 for a local maximum, 2 for a saddle point
// and 3 for a degenerate / undefined case.
// -----------------------------------------------------------------------------
int classifyStationaryPoint(const Eigen::MatrixXd& K, long nLambda, long nFixed) {
  const long n = K.rows();
  if ((0 == n) || (n != K.cols())) return 3;

  // Diagonal scaling factors d_i = 1/sqrt(|K_ii|). A zero diagonal entry is
  // left unscaled (d_i = 1), which keeps the decomposition well defined.
  Eigen::VectorXd d = Eigen::VectorXd::Ones(n);
  for (long i = 0; i < n; ++i) {
    const double a = std::fabs(K(i, i));
    if (a > 0.) d(i) = 1. / std::sqrt(a);
  }

  // Single-pass congruent copy from the lower triangle.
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
      _targets(),
      _constraints(),
      _constants(),
      _finalParams(),
      _finalHessian(),
      _algorithm(ALGO_NEWTON),
      _maxEval(0),
      // The per-call diagnostics of the external solver are OFF by default:
      // a production run over millions of events must stay silent.
      _externalWarnings(false) {
  // feenableexcept(FE_INVALID | FE_OVERFLOW);
}

nopt::Optimizer::~Optimizer() {}

// =============================================================================
// Simple accessors.
// =============================================================================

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

// =============================================================================
// Registration of the targets and of the constraints.
//
// addTarget() assigns the begin index of the object inside the full parameter
// vector and extends the total length _n. The order of registration therefore
// determines the layout of x; it must not be changed after the first call of
// optimize(), because the begin indices are not recomputed.
// =============================================================================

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

// =============================================================================
// The target function and its derivatives.
// =============================================================================

double nopt::Optimizer::calcTargetValue(const Eigen::VectorXd& x) const {
  double result = 0;
  for (const auto& el : _targets) {
    // getTargetValue(x) REALLY evaluates the chi-square at x; the cached value
    // is not used (see the corresponding fix in TargetFunction.cpp).
    result += el.second->getTargetValue(x);
  }
  for (const auto& el : _constraints) {
    if (el.second->isEnabled()) {
      const auto cnt = dynamic_cast<nopt::NonLagrangeConstraint*>(el.second);
      if (cnt) {
        // Non-Lagrange constraints are penalty terms: they belong to the
        // objective, with recalculation enabled.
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
// Hessian of the whole Lagrangian at x.
//
// PERF: the contributions of the constraints are accumulated DIRECTLY into the
// result matrix through Constraint::addD2F(). Previously every constraint
// returned a freshly allocated full N x N matrix (32 kB for N = 64) which was
// then read once more in order to be added; now the constraint writes only into
// the small blocks of the objects it involves (7x7 per charged track, 3x3 per
// vertex), so the memory traffic per constraint drops from ~192 kB to ~2 kB.
//
// The values are identical: the accumulation order is the same and the Lagrange
// border rows are written at the same places.
//
// The rows and columns of the fixed parameters are replaced by the unit vector
// at the end, exactly as before; this keeps the KKT matrix non-singular for the
// fixed directions and lets classifyStationaryPoint() count them explicitly
// through its "nFixed" argument.
// -----------------------------------------------------------------------------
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
      el.second->addD2F(x, 1., &result);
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
    // A parameter was brought back into its limits by the "shake" of
    // ParamContainer::checkLimits(): the multipliers no longer correspond to the
    // current point, so they are reset to zero (cold restart).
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
//
// After the solver has returned, x contains the Lagrange multipliers at the
// slot of every enabled constraint (the Newton backend reads them from the KKT
// solution, the NLopt backend recovers them from the stationarity condition).
// From this point the two paths are identical: onFitEnd() stores the final
// parameters, the Hessian and the chi-square; K^{-1} gives the covariance; the
// inertia of K gives the type of the stationary point.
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
  // starting point, |h_k(x0) - c_k|. They make the feasibility test
  // dimensionless (a ratio r/scale) and independent of the units (GeV, GeV^2,
  // cm) and of the number of constraints, i.e. of the hypothesis.
  // ---------------------------------------------------------------------------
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
      const auto cnt = dynamic_cast<nopt::EqualityLagrangeConstraint*>(el.second);
      if (!cnt) continue;
      const double r = cnt->calcResidual(xv);
      const auto it = residualScale.find(el.first);
      const double scale = (residualScale.end() != it) ? it->second : 0.;
      if (scale > 0.) {
        const double ratio = r / scale;
        if (ratio > result) result = ratio;
      } else {
        // No scale is available at all: fall back to the absolute test.
        if (r > result) result = r;
      }
    }
    return result;
  };

  // The chi-square is evaluated once per iteration: the value of the point that
  // the original implementation passed to the second call of calcTargetValue()
  // is exactly the value produced at the end of the previous iteration.
  double chi2Old = calcTargetValue(x);
  // The previous iterate is kept for the early-exit test below. It must be
  // declared OUTSIDE the loop, because it is compared with the new iterate.
  Eigen::VectorXd xp;
  int lastIter = _nIter;

  for (int i = 0; i < _nIter; ++i) {
    xp = x;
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

    // -------------------------------------------------------------------------
    // PERF: provably safe early exit.
    //
    // The map x -> x' = project(x - LU(d2f(x)) * df(x)) is a deterministic
    // function of x alone: the cached values, the LU decomposition, the limit
    // projection and the periodicity wrapping all depend on x only. If an
    // iterate does not move at all, the next iteration reproduces it exactly,
    // so the remaining budget can only burn CPU time. The state reported
    // afterwards is bit-for-bit the same as after exhausting the budget (same x,
    // same chi-square, same Hessian, same error code); only the reported number
    // of iterations differs.
    // -------------------------------------------------------------------------
    if (0. == (x - xp).norm()) {
      lastIter = i + 1;
      break;
    }
    chi2Old = chi2New;
  }

  // No convergence: report the state of the last iterate. onFitEnd() has just
  // stored d2f(x) into _finalHessian, so the Hessian is NOT built again (the
  // older implementation called d2f(x) three times here).
  onFitEnd(x);
  _errorCode = 1;
  Eigen::VectorXd dx = calcDParams(x);
  _dxTHdx = dx.dot(_finalHessian * dx);
  _invHessian = _finalHessian.inverse();
  _iters = lastIter;
}

// =============================================================================
// Mapping between the compact vector of the free parameters (the one the
// external solver sees) and the full parameter vector of this class.
// =============================================================================

void nopt::Optimizer::buildFreeMap(FreeMap* map) const {
  map->xBase = getBeginParameterVector();
  // The Lagrange multipliers are not parameters of the external problem; they
  // are set to zero so that the constraint contributions evaluated at xBase do
  // not contain the meaningless (for the solver) products lambda * d2h.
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
        // objective is exactly periodic) and makes the box small, which matters
        // for the solvers that rely on it.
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
        // Contradictory limits: the parameter cannot be bounded and is handed
        // to the solver as unbounded, which keeps the run going.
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
  // The periodical parameters are wrapped relative to their measured values, so
  // that an integer number of periods neither changes the four-momentum and
  // trajectory formulas (the azimuthal angle enters them only through sin/cos)
  // nor inflates the penalty term (which is evaluated relative to the measured
  // value).
  checkPeriodical(xfull);
}

// =============================================================================
// Objective and gradient in the form required by the external solver.
//
// NOTE: only the penalties and the chi-square of the measurements are included
// here. The equality constraints are handed to the solver separately, through
// the vector constraint callback, exactly as in the Newton backend where they
// enter through the Lagrange multipliers.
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

// -----------------------------------------------------------------------------
// Recovery of the Lagrange multipliers after an external solver has finished.
//
// At the solution the stationarity condition reads
//     grad(chi2) + A^T lambda = 0,
// where A is the Jacobian of the enabled equality constraints with respect to
// the FREE parameters. Multiplying from the left by A gives the normal equations
//     (A A^T) lambda = -A grad(chi2).
// The complete orthogonal decomposition is used so that a rank-deficient
// Jacobian (e.g. two equivalent constraints) yields the minimum-norm solution
// instead of a failure.
//
// This is what makes the covariance matrices and the local minimum test of the
// NLopt backend identical to those of the Newton backend: both end up with the
// same bordered matrix K, whose inverse is the covariance.
// -----------------------------------------------------------------------------
void nopt::Optimizer::recoverLagrangeMultipliers(
    const std::vector<nopt::Constraint*>& eqs, const FreeMap& map,
    Eigen::VectorXd* x) const {
  const long m = static_cast<long>(eqs.size());
  const long nfree = static_cast<long>(map.indices.size());
  if ((0 == m) || (0 == nfree)) return;
  Eigen::MatrixXd A(m, nfree);
  for (long i = 0; i < m; ++i) {
    const auto eq = dynamic_cast<nopt::EqualityLagrangeConstraint*>(eqs[i]);
    const Eigen::VectorXd d = eq->calcGradient(*x);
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
    const auto eq = dynamic_cast<nopt::LagrangeConstraint*>(eqs[i]);
    (*x)(eq->getLambdaIndex()) = lambda(i);
  }
}

// =============================================================================
// Callbacks of the external solver.
//
// They are static member functions because the C interface of NLopt requires
// plain function pointers, while the implementation needs the private members
// of Optimizer. The declarations in the header are unconditional; only the
// definitions depend on NLopt.
//
// PERF: the context carries two reusable work buffers, xBuf (the full parameter
// vector rebuilt from the compact one) and gBuf (one Jacobian row of a
// constraint). Without them every callback invocation would allocate two
// full-length Eigen vectors, and the solver invokes the callbacks at every trial
// point of its line search.
// =============================================================================

#ifdef KFBASE_HAVE_NLOPT

double nopt::Optimizer::nloptObjective(unsigned n, const double* y, double* grad,
                                       void* data) {
  CallbackData* ctx = static_cast<CallbackData*>(data);
  // The full parameter vector is rebuilt in the reusable buffer.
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
  // NLopt expects the gradient of the i-th constraint in row-major order:
  // grad[i * n + k] = d g_i / d y_k.
  for (unsigned i = 0; i < m; ++i) {
    const auto eq =
        dynamic_cast<nopt::EqualityLagrangeConstraint*>(ctx->eqs[i]);
    result[i] = eq->calcSignedResidual(ctx->xBuf);
    if (grad) {
      // The Jacobian row is accumulated into the reusable buffer by the
      // block-only addDH(): no full-length vector is allocated per constraint
      // and the non-zero entries are written directly.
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
    eqTol[i] = (r0 > 0.) ? std::max(_tol * r0, CONSTRAINT_TOL_FLOOR) : _tol;
  }

  CallbackData ctx;
  ctx.self = this;
  ctx.map = &map;
  ctx.eqs = eqs;
  ctx.nevals = 0;
  // PERF: the two work buffers are allocated once per call of optimize() and
  // are then reused by every callback invocation.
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
    // else and refuses to run if it is outside. The Newton backend never checks
    // the starting point: checkLimits() is applied only to the points produced
    // by the iterations, so a measured value outside the allowed range (which
    // does happen for the tracks that the quality cuts used to reject) is
    // silently kept. For the external solver the starting point has to be
    // feasible: it is projected onto the box here. For every parameter that is
    // already inside its limits this is a no-op.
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
      // the machine"; whether that result is acceptable is decided below from
      // the constraint residuals, exactly as in the Newton backend.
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
      // Diagnostics of a NON-fatal condition: printed only when the switch is
      // ON. The state written below is set identically in both cases.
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
    // A failure while setting up the solver (a rejected bound, a rejected
    // constraint list, ...). The object is never left in an undefined state: the
    // initial parameters are reported and the error code says that the fit did
    // not converge.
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
// Both MUST be defined here: they are declared in the header and are called by
// optimizeNewton(), optimizeNlopt(), finalizeFit() and updateInitialParams().
// Without these definitions the library itself refers to symbols that do not
// exist, which shows up as
//     libkfbase_newtonian_opt.so: undefined reference to Optimizer::onFitBegin
//     libkfbase_newtonian_opt.so: undefined reference to Optimizer::onFitEnd
// at the link stage of any downstream executable.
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
  // Refresh the cached f / df of every target function so that the values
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

// =============================================================================
// Index bookkeeping after a constraint has been disabled.
// =============================================================================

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

// =============================================================================
// The initial parameter vector.
//
// The blocks of the targets are taken from their "begin" parameters (which
// already have the fixed entries replaced by their prescribed values); the
// slots of the constraints receive their initial multipliers.
// =============================================================================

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

// =============================================================================
// Recalculation of the indices of the constraints after a change of the set of
// enabled objects: each constraint stores the set of parameter indices it
// depends on, and that set changes when a target is fixed or released.
// =============================================================================

void nopt::Optimizer::prepare() {
  for (const auto& el : _targets) {
    el.second->updateIndices();
  }
  for (const auto& el : _constraints) {
    el.second->updateIndices();
  }
}

// =============================================================================
// Refresh of the per-object caches at the given parameter vector.
//
// For the targets this fills _cur_f, _cur_df and _cur_d2f; for the equality
// constraints only _cur_f and _cur_df, because their Hessian is not cached (it
// is accumulated on demand into the optimizer's matrix).
// =============================================================================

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
