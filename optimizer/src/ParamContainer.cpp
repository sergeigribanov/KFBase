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
 * @file ParamContainer.cpp
 *
 * @brief Implementation of ParamContainer methods
 *
 * @ingroup ccgo
 *
 * @author Sergei Gribanov
 * Contact: ssgribanov@gmail.com
 *
 */

#include <cmath>
#include <iostream>
#include "kfbase/newtonian_opt/ParamContainer.hpp"

namespace nopt = kfbase::newtonian_opt;

nopt::ParamContainer::ParamContainer(long n) :
  _xInitial(Eigen::VectorXd::Zero(n)),
  _xBegin(Eigen::VectorXd::Zero(n)),
  _xFinal(Eigen::VectorXd::Zero(n)) {}

nopt::ParamContainer::~ParamContainer() {}

long nopt::ParamContainer::getBeginIndex() const { return _beginIndex; }

long nopt::ParamContainer::getN() const { return _xInitial.size(); }

long nopt::ParamContainer::getNFixed() const { return _fixedParams.size(); }

const Eigen::VectorXd& nopt::ParamContainer::getInitialParameters() const {
  return _xInitial;
}

const Eigen::VectorXd& nopt::ParamContainer::getFinalParameters() const {
  return _xFinal;
}

void nopt::ParamContainer::setInitialParameters(const Eigen::VectorXd& x) {
  if (x.size() == _xInitial.size()) {
    _xInitial = x;
    _xFinal = x;
    if (_fixedParams.size() == 0) {
      _xBegin = x;
      return;
    }
    Eigen::VectorXd tx = x;
    for (const auto& index : _fixedParams) {
      tx(index) = _xBegin(index);
    }
    _xBegin = tx;
  } else {
    // TODO: exception
  }
}

void nopt::ParamContainer::setBeginIndex(long index) { _beginIndex = index; }

void nopt::ParamContainer::setFinalParameters(const Eigen::VectorXd& xfull) {
  _xFinal = xfull.segment(getBeginIndex(), getN());
}

void nopt::ParamContainer::setLowerLimit(long index, double value) {
  if (index < _xInitial.size() && index >= 0) {
    // TO DO : exception if upper limit is lower
    //
    // NOTE: operator[] is used instead of insert() on purpose. unordered_map::
    // insert() does NOT overwrite an already existing key, so a repeated call
    // of setLowerLimit() for the same parameter (e.g. a limit which is first
    // set by kfcmd::core::Hypothesis::addVertexXYZ() and afterwards refined by
    // the user) was silently ignored. With operator[] the last call wins.
    _lowerLimits[index] = value;
  } else {
    // TO DO: exception
  }
}

void nopt::ParamContainer::setUpperLimit(long index, double value) {
  if (index < _xInitial.size() && index >= 0) {
    // TO DO : exception if upper limit is lower
    //
    // See the note in setLowerLimit(): operator[] is required because insert()
    // would not overwrite a previously set limit.
    _upperLimits[index] = value;
  } else {
    // TO DO: exception
  }
}

bool nopt::ParamContainer::checkLimits(Eigen::VectorXd* x) const {
  long index;
  bool result = false;
  for (const auto& el : _lowerLimits) {
    if (isFixedParameter(el.first)) {
      continue;
    }
    index = _beginIndex + el.first;
    if ((*x)(index) < el.second) {
      (*x)(index) =
	_xBegin(el.first);
      result = true;
    }
  }
  for (const auto& el : _upperLimits) {
    if (isFixedParameter(el.first)) {
      continue;
    }
    index = _beginIndex + el.first;
    if ((*x)(index) > el.second) {
      (*x)(index) = _xBegin(el.first);
      result = true;
    }
  }
  return result;
}

void nopt::ParamContainer::setPeriod(long index, double left, double right) {
  if (right <= left) {
    // TO DO: exception
  }
  if (index < _xInitial.size() && index >= 0) {
    // See the note in setLowerLimit(): operator[] is used because insert()
    // would not overwrite a previously defined period of this parameter.
    _periodical[index] = std::make_pair(left, right);
  } else {
    // TO DO: exception
  }
}

void nopt::ParamContainer::checkPeriodical(Eigen::VectorXd* x) const {
  for (const auto& el : _periodical) {
    if (isFixedParameter(el.first)) {
      continue;
    }
    const long index = _beginIndex + el.first;
    // The period is defined as (right - left) of the interval passed to
    // setPeriod(). For the azimuthal angles of the particle parametrisations
    // it is exactly 2*pi.
    const double period = el.second.second - el.second.first;
    // -------------------------------------------------------------------------
    // Guard against a degenerate period. setPeriod() only writes a "TO DO"
    // comment when right <= left, therefore a zero or a negative period can
    // reach this point. The original code would have divided by zero and cast
    // the resulting infinity to long, which is undefined behaviour.
    // -------------------------------------------------------------------------
    if (!(period > 0.)) {
      continue;
    }
    // -------------------------------------------------------------------------
    // BUG FIX (wrapping of periodical parameters).
    //
    // OLD behaviour: the parameter itself was wrapped into the ABSOLUTE window
    // [left, right), e.g. an azimuthal angle into [0, 2*pi). That is not
    // compatible with the penalty term of the fit, because
    // TargetFunction::f() evaluates
    //
    //     chi2 = (x - x_initial)^T * V^{-1} * (x - x_initial),
    //
    // i.e. the penalty depends on the ABSOLUTE value of the parameter. An angle
    // that overshoots the window boundary by a fraction of a radian would be
    // shifted by a WHOLE period, and its chi-square contribution would grow by
    // approximately (period / sigma)^2, which is of the order of 1e6 for a
    // typical angular resolution of a few mrad and destroys the fit. Moreover,
    // if the measured angle happens to be outside [left, right) (which is
    // possible, the range of the azimuthal angle in the input trees is not
    // guaranteed), the wrapping fired on the very first iteration.
    //
    // NEW behaviour: the DEVIATION of the parameter from its measured (initial)
    // value is reduced to the nearest integer number of periods:
    //
    //     deviation = x - x_initial
    //     x        -= period * round(deviation / period)
    //
    // so that the deviation is mapped into [-period/2, +period/2). This is the
    // only shift which is both physically equivalent and compatible with the
    // penalty term:
    //
    //   * the shift is an integer number of periods, therefore every periodic
    //     function of the parameter is unchanged. For the azimuthal angle this
    //     is sufficient: it enters the particle and vertex parametrisations
    //     only through sin() and cos() (see kfcmd::core::ChargedParticle,
    //     kfcmd::core::Photon, kfbase::core::ParticleMassLessThetaPhiE and
    //     kfbase::core::VertexRhoPhiZ);
    //
    //   * the deviation from the measured value stays minimal, so the penalty
    //     term stays finite and small;
    //
    //   * in the typical situation (|deviation| much smaller than half a
    //     period, e.g. a few mrad for an azimuthal angle) the correction is
    //     exactly zero, i.e. the function is a no-op and the behaviour of the
    //     fit is unchanged.
    // -------------------------------------------------------------------------
    const double reference = _xInitial(el.first);
    const double deviation = (*x)(index) - reference;
    const double nsteps = std::floor(deviation / period + 0.5);
    if (0. != nsteps) {
      (*x)(index) -= nsteps * period;
    }
  }
}

bool nopt::ParamContainer::haveLimits() const {
  return (_lowerLimits.size() > 0) || (_upperLimits.size() > 0);
}

bool nopt::ParamContainer::havePeriodical() const {
  return _periodical.size() > 0;
}

bool nopt::ParamContainer::isFixedParameter(long index) const {
  return (_fixedParams.find(index) != _fixedParams.end());
}

void nopt::ParamContainer::fixParameter(long index) {
  if (index >= 0 && index < getN()) {
    _fixedParams.insert(index);
    setInitialParameters(_xInitial);
  } else {
    // TO DO : exception
  }
}

void nopt::ParamContainer::fixParameter(long index, double value) {
  if (index >= 0 && index < getN()) {
    _fixedParams.insert(index);
    _xBegin(index) = value;
  } else {
    // TO DO : exception
  }
}

void nopt::ParamContainer::releaseParameter(long index) {
  auto it = _fixedParams.find(index);
  if (it != _fixedParams.end()) {
    _fixedParams.erase(it);
  }
}

const std::set<long>& nopt::ParamContainer::getFixedParamIndices() const {
  return _fixedParams;
}

const Eigen::VectorXd& nopt::ParamContainer::getBeginParameters() const {
  return _xBegin;
}
