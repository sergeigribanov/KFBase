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

// Default answers of the "second derivative is identically zero" queries. All
// the non-trivial parametrisations (charged tracks, photons, ...) keep these
// defaults; the trivially zero ones override them (see the derived classes).
bool core::Particle::isOutputD2MomentumComponentZero(MOMENT_COMPONENT) const {
  return false;
}

bool core::Particle::isInputD2MomentumComponentZero(MOMENT_COMPONENT component) const {
  // For every current parametrisation the input and the output second
  // derivatives coincide, so the default simply forwards the question.
  return isOutputD2MomentumComponentZero(component);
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
  // BUG FIX (from an earlier round). The contract of the second argument is the
  // COVARIANCE matrix of all the fitted parameters, i.e. 2 * (inverse Hessian),
  // not its inverse. Its diagonal block is the MARGINAL covariance matrix of the
  // parameters of this particle; the covariance matrix of (px, py, pz) is then
  // obtained by the exact first order propagation of errors,
  //     Cov(p) = J^T * Cov(params) * J,
  // and the returned value is the inverse of that matrix.
  // ---------------------------------------------------------------------------
  const long bi = getBeginIndex();
  const long n = getN();
  if ((0 == totalCovM.rows()) || (totalCovM.rows() != totalCovM.cols()) ||
      (0 == x.size()) || (bi < 0) || (n <= 0) ||
      ((bi + n) > totalCovM.rows()) || ((bi + n) > x.size())) {
    return Eigen::Matrix3d::Zero();
  }
  const Eigen::MatrixXd covParams = totalCovM.block(bi, bi, n, n);
  Eigen::MatrixXd pJ(n, 3);
  pJ.col(0) = calcOutputDMomentumComponent(x, kfbase::core::MOMENT_X)
    .segment(bi, n);
  pJ.col(1) = calcOutputDMomentumComponent(x, kfbase::core::MOMENT_Y)
    .segment(bi, n);
  pJ.col(2) = calcOutputDMomentumComponent(x, kfbase::core::MOMENT_Z)
    .segment(bi, n);
  const Eigen::Matrix3d pCovM = pJ.transpose() * covParams * pJ;
  return pCovM.inverse();
}
