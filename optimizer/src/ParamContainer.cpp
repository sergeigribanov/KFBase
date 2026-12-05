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
#include <limits>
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
    // operator[] (and not insert()) is used so that a repeated call really
    // overrides the previously stored limit.
    _lowerLimits[index] = value;
  } else {
    // TO DO: exception
  }
}

void nopt::ParamContainer::setUpperLimit(long index, double value) {
  if (index < _xInitial.size() && index >= 0) {
    // TO DO : exception if upper limit is lower
    // See the note in setLowerLimit().
    _upperLimits[index] = value;
  } else {
    // TO DO: exception
  }
}

double nopt::ParamContainer::getLowerLimit(long index) const {
  const auto it = _lowerLimits.find(index);
  // "No limit" is reported as -infinity, so that the caller can take the
  // maximum/minimum without a special case.
  return (_lowerLimits.end() != it) ? it->second
    : -std::numeric_limits<double>::infinity();
}

double nopt::ParamContainer::getUpperLimit(long index) const {
  const auto it = _upperLimits.find(index);
  return (_upperLimits.end() != it) ? it->second
    : std::numeric_limits<double>::infinity();
}

bool nopt::ParamContainer::getPeriod(long index, double* left, double* right) const {
  const auto it = _periodical.find(index);
  if (_periodical.end() == it) return false;
  if (left)  *left  = it->second.first;
  if (right) *right = it->second.second;
  return true;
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
    // See the note in setLowerLimit().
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
    const double period = el.second.second - el.second.first;
    // A degenerate period (setPeriod() only writes a "TO DO" comment when
    // right <= left) would divide by zero.
    if (!(period > 0.)) {
      continue;
    }
    // The DEVIATION from the measured value is reduced to the nearest integer
    // number of periods. This is an exact symmetry of every trajectory and
    // four-momentum formula (the azimuthal angle enters only through sin/cos),
    // and it keeps the penalty term (which is evaluated relative to the
    // measured value) minimal. For a normal event the correction is exactly
    // zero.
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
