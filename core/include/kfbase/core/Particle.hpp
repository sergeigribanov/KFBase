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
 * @file Particle.hpp
 *
 * @brief Particle class definition
 *
 * @ingroup KFBase
 *
 * @author Sergei Gribanov
 * Contact: ssgribanov@gmail.com
 *
 */

#ifndef __KFBASE_PARTICLE_HPP__
#define __KFBASE_PARTICLE_HPP__

#include <TLorentzVector.h>

#include <Eigen/Dense>
#include "kfbase/newtonian_opt/TargetFunction.hpp"

namespace kfbase {
namespace core {
/**
 * The MOMENT_COMPONENT enum enumerates px, py, pz and pe components of
 * Lorentz four-vector
 */
enum MOMENT_COMPONENT {
  MOMENT_X = 0,
  MOMENT_Y = 1,
  MOMENT_Z = 2,
  MOMENT_E = 3
};
/**
 * Implementation of a facility that describes particle properties
 * and returns particle chi-square as a target function for CCGO
 * optimizer.
 */
class Particle : public kfbase::newtonian_opt::TargetFunction {
 public:
  Particle(const std::string&, long, double = 0, double = 0);
  virtual ~Particle();
  double getMass() const;
  double getCharge() const;
  const TLorentzVector& getInitialMomentum() const;
  const TLorentzVector &getFinalMomentum() const;
  const TLorentzVector &getInitialOutputMomentum() const;
  const TLorentzVector &getFinalOutputMomentum() const;
  const TLorentzVector &getInitialInputMomentum() const;
  const TLorentzVector &getFinalInputMomentum() const;
  virtual double calcOutputMomentumComponent(const Eigen::VectorXd& x,
                                          MOMENT_COMPONENT component) const = 0;
  virtual double calcInputMomentumComponent(const Eigen::VectorXd &x,
                                            MOMENT_COMPONENT component) const = 0;
  virtual Eigen::VectorXd calcOutputDMomentumComponent(
      const Eigen::VectorXd& x, MOMENT_COMPONENT component) const = 0;
  virtual Eigen::VectorXd
  calcInputDMomentumComponent(const Eigen::VectorXd &x,
                              MOMENT_COMPONENT component) const = 0;
  virtual Eigen::MatrixXd calcOutputD2MomentumComponent(
      const Eigen::VectorXd& x, MOMENT_COMPONENT component) const = 0;
  virtual Eigen::MatrixXd
  calcInputD2MomentumComponent(const Eigen::VectorXd &x,
                             MOMENT_COMPONENT component) const = 0;

  virtual bool isOutputD2MomentumComponentZero(MOMENT_COMPONENT) const;
  virtual bool isInputD2MomentumComponentZero(MOMENT_COMPONENT) const;

  // ---------------------------------------------------------------------------
  // PERF: accumulation of the second derivative into a caller-owned matrix.
  // (Added in the previous round; kept here unchanged.)
  // ---------------------------------------------------------------------------
  virtual void addOutputD2MomentumComponent(
      const Eigen::VectorXd& x, MOMENT_COMPONENT component,
      double scale, Eigen::MatrixXd* result) const;
  virtual void addInputD2MomentumComponent(
      const Eigen::VectorXd& x, MOMENT_COMPONENT component,
      double scale, Eigen::MatrixXd* result) const;

  // ---------------------------------------------------------------------------
  // PERF: accumulation of the GRADIENT of a momentum component into a
  // caller-owned vector.
  //
  //     scale = +1 : result += grad(p_component)
  //     scale = -1 : result -= grad(p_component)
  //     scale =  0 : no-op
  //
  // calcOutputDMomentumComponent() returns a freshly allocated full-length
  // vector (N doubles, N being the total number of the fit parameters) in which
  // only the particle's own entries are non-zero. A general purpose solver such
  // as SLSQP asks for the Jacobian of every constraint at every trial point, so
  // a momentum constraint built from four particles used to perform five heap
  // allocations of N doubles in order to produce a handful of numbers.
  //
  // The default implementation evaluates the full vector and adds it, which
  // keeps every parametrisation correct without any change - including a
  // photon, whose momentum gradient is NOT confined to its own block because it
  // depends on the conversion vertex. The particles whose gradient is block
  // local (all charged tracks, the intermediate neutral particle, the constant
  // momentum particle) override these methods and write only their own entries.
  // ---------------------------------------------------------------------------
  virtual void addOutputDMomentumComponent(
      const Eigen::VectorXd& x, MOMENT_COMPONENT component,
      double scale, Eigen::VectorXd* result) const;
  virtual void addInputDMomentumComponent(
      const Eigen::VectorXd& x, MOMENT_COMPONENT component,
      double scale, Eigen::VectorXd* result) const;

  Eigen::Matrix3d evalPxPyPzInvCovMatrix(const Eigen::VectorXd&,
                                         const Eigen::MatrixXd&) const;

  virtual void onFitBegin(const Eigen::VectorXd&) override;
  virtual void onFitEnd(const Eigen::VectorXd&) override;

 protected:
  TLorentzVector _initialOutputMomentum;
  TLorentzVector _finalOutputMomentum;
  TLorentzVector _initialInputMomentum;
  TLorentzVector _finalInputMomentum;
 private:
  double _mass;
  double _charge;
};
}  // namespace core
}  // namespace kfbase
#endif
