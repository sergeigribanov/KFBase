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
 * @file Constraint.cpp
 *
 * @brief Implementation of Constraint methods
 *
 * @ingroup ccgo
 *
 * @author Sergei Gribanov
 * Contact: ssgribanov@gmail.com
 *
 */

#include "kfbase/newtonian_opt/Constraint.hpp"

#include <iostream>
#include <utility>

namespace nopt = kfbase::newtonian_opt;

nopt::Constraint::Constraint(const std::string& name)
    : Function(), Switch(name) {}

nopt::Constraint::~Constraint() {}

void nopt::Constraint::add(const nopt::TargetFunction* obj) {
  if (_targets.find(obj->getName()) == _targets.end()) {
    _targets.insert(std::make_pair(obj->getName(), obj));
  } else {
    // TODO: exception
  }
}

// -----------------------------------------------------------------------------
// Default implementation of the "accumulate the Hessian" API: the full matrix
// is evaluated (from the cache, since d2f() defaults to recalc = false) and
// added to the caller's accumulator. This is exactly what the optimizer used to
// do itself, therefore the behaviour of every constraint that does not override
// the method is unchanged.
// -----------------------------------------------------------------------------
void nopt::Constraint::addD2F(const Eigen::VectorXd& x, double scale,
                              Eigen::MatrixXd* result) const {
  if (!result) return;
  if (0. == scale) return;
  *result += scale * d2f(x);
}

const std::unordered_map<std::string, const nopt::TargetFunction*>&
nopt::Constraint::getTargets() const {
  return _targets;
}

std::unordered_map<std::string, const nopt::TargetFunction*>&
nopt::Constraint::getTargets() {
  return _targets;
}

void nopt::Constraint::updateIndices() {
  removeIndices();
  for (const auto& el : getTargets()) {
    addIndices(el.second->getBeginIndex(), el.second->getN());
  }
}
