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

// -----------------------------------------------------------------------------
// Default implementations of the "accumulate the second derivative" API.
//
// The default evaluates the full N x N matrix and adds (or subtracts) it from
// the caller's accumulator. This is mathematically identical to the historical
// "result += calcOutputD2MomentumComponent(x, c)" pattern and is correct for
// every parametrisation, including the ones whose D2 has entries outside the
// particle's own block. It only serves as the fallback; the particles whose D2
// is block local override these methods to avoid the N x N allocation.
// -----------------------------------------------------------------------------
void core::Particle::addOutputD2MomentumComponent(
    const Eigen::VectorXd& x, MOMENT_COMPONENT component,
    double scale, Eigen::MatrixXd* result) const {
  if (!result) return;
  if (0. == scale) return;
  *result += scale * calcOutputD2MomentumComponent(x, component);
}

void core::Particle::addInputD2MomentumComponent(
    const Eigen::VectorXd& x, MOMENT_COMPONENT component,
    double scale, Eigen::MatrixXd* result) const {
  if (!result) return;
  if (0. == scale) return;
  *result += scale * calcInputD2MomentumComponent(x, component);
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
  // The inverse covariance matrix of the fitted (px, py, pz) of a particle is
  // NOT a block of the Hessian of the fit. Since d2(chi2) = 2 * (inverse
  // covariance), the full covariance of the fitted parameters is
  // 2 * (inverse Hessian); its diagonal block is the MARGINAL covariance of this
  // particle, and the propagation to (px, py, pz) is the exact first-order one.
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
