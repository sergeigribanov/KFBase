/*
 * KFBase library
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
 * @file Particle.cpp
 *
 * @brief Implementation of Particle methods
 *
 * @ingroup KFBase
 *
 * @author Sergei Gribanov
 * Contact: ssgribanov@gmail.com
 *
 */

#include "kfbase/core/Particle.hpp"

// <unsupported/Eigen/KroneckerProduct> is not needed anymore: it was used only
// by the old (incorrect) implementation of evalPxPyPzInvCovMatrix(), which is
// replaced below by an explicit propagation of errors.

namespace nopt = kfbase::newtonian_opt;
namespace core = kfbase::core;

core::Particle::Particle(const std::string& name, long n, double mass,
			 double charge)
  : nopt::TargetFunction(name, n), _mass(mass), _charge(charge) {}

core::Particle::~Particle() {}

double core::Particle::getMass() const { return _mass; }

double core::Particle::getCharge() const { return _charge; }

const TLorentzVector& core::Particle::getInitialMomentum() const {
  return _initialOutputMomentum;
}

const TLorentzVector &core::Particle::getInitialOutputMomentum() const {
  return _initialOutputMomentum;
}

const TLorentzVector& core::Particle::getFinalMomentum() const {
  return _finalOutputMomentum;
}

const TLorentzVector &core::Particle::getFinalOutputMomentum() const {
  return _finalOutputMomentum;
}

const TLorentzVector &core::Particle::getInitialInputMomentum() const {
  return _initialInputMomentum;
}

const TLorentzVector &core::Particle::getFinalInputMomentum() const {
  return _finalInputMomentum;
}

void core::Particle::onFitBegin(const Eigen::VectorXd& x) {
  for (int i = core::MOMENT_X; i <= core::MOMENT_E; ++i) {
    _initialOutputMomentum[i] =
      calcOutputMomentumComponent(x, static_cast<core::MOMENT_COMPONENT>(i));
    _initialInputMomentum[i] =
      calcInputMomentumComponent(x, static_cast<core::MOMENT_COMPONENT>(i));
  }
}

void core::Particle::onFitEnd(const Eigen::VectorXd& x) {
  for (int i = core::MOMENT_X; i <= core::MOMENT_E; ++i) {
    _finalOutputMomentum[i] =
      calcOutputMomentumComponent(x, static_cast<core::MOMENT_COMPONENT>(i));
    _finalInputMomentum[i] =
      calcInputMomentumComponent(x, static_cast<core::MOMENT_COMPONENT>(i));
  }
}

Eigen::Matrix3d
core::Particle::evalPxPyPzInvCovMatrix(const Eigen::VectorXd &x,
                                       const Eigen::MatrixXd &totalCovM) const {
  // ---------------------------------------------------------------------------
  // BUG FIX. The contract of the second argument has been changed:
  //
  //   OLD (incorrect): "inverse covariance matrix of all the fitted
  //                     parameters", of which the diagonal block was taken and
  //                     plugged into the least squares problem J K J^T = W. A
  //                     block of an inverse covariance matrix is the CONDITIONAL
  //                     information matrix and cannot be used as the covariance
  //                     matrix of the parameters of a particle; moreover the
  //                     least squares problem has a completely different
  //                     solution than the correct transformation K = J^T W J
  //                     and is not even well posed when J is not square (7
  //                     parameters of a charged track versus 3 momentum
  //                     components).
  //
  //   NEW (correct): "covariance matrix of all the fitted parameters", i.e.
  //                  2 * (inverse Hessian of the fit). Its diagonal block is
  //                  the MARGINAL covariance matrix of the parameters of this
  //                  particle, and the covariance matrix of (px, py, pz) is
  //                  obtained by the exact first order propagation of errors,
  //                       Cov(p) = J^T * Cov(params) * J.
  //                  The method returns the inverse of that matrix, as its name
  //                  says.
  // ---------------------------------------------------------------------------
  const long bi = getBeginIndex();
  const long n = getN();
  if ((0 == totalCovM.rows()) || (totalCovM.rows() != totalCovM.cols()) ||
      (0 == x.size()) || (bi < 0) || (n <= 0) ||
      ((bi + n) > totalCovM.rows()) || ((bi + n) > x.size())) {
    // Either the fit has not been performed yet, or the object does not belong
    // to the fitted parameter vector.
    return Eigen::Matrix3d::Zero();
  }
  // Marginal covariance matrix of the fitted parameters of this particle.
  const Eigen::MatrixXd covParams = totalCovM.block(bi, bi, n, n);
  // Jacobian of (px, py, pz) with respect to the parameters of this particle,
  // evaluated at the fitted point. calcOutputDMomentumComponent() returns a
  // vector whose size is the size of the FULL parameter vector, hence only the
  // block that belongs to this particle is taken.
  Eigen::MatrixXd pJ(n, 3);
  pJ.col(0) = calcOutputDMomentumComponent(x, kfbase::core::MOMENT_X)
    .segment(bi, n);
  pJ.col(1) = calcOutputDMomentumComponent(x, kfbase::core::MOMENT_Y)
    .segment(bi, n);
  pJ.col(2) = calcOutputDMomentumComponent(x, kfbase::core::MOMENT_Z)
    .segment(bi, n);
  // Exact first order propagation of errors.
  const Eigen::Matrix3d pCovM = pJ.transpose() * covParams * pJ;
  return pCovM.inverse();
}
