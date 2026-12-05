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
 * @file Constraint.hpp
 *
 * @brief Constraint class definition
 *
 * @ingroup ccgo
 *
 * @author Sergei Gribanov
 * Contact: ssgribanov@gmail.com
 *
 */

#ifndef __CCGO_CONSTRAINT_HPP__
#define __CCGO_CONSTRAINT_HPP__

#include <unordered_map>

#include "kfbase/newtonian_opt/Function.hpp"
#include "kfbase/newtonian_opt/Switch.hpp"
#include "kfbase/newtonian_opt/TargetFunction.hpp"

namespace kfbase {
  namespace newtonian_opt {
    /**
     * Implementation of constraint facility. Each constraint has
     * an unique name.
     */
    class Constraint : public Function, public Switch {
    public:
      //! Constructor
      /*!
       * @param name (constraint name)
       *
       */
      explicit Constraint(const std::string&);
      //! Destructor
      virtual ~Constraint();
      //! A method used to add target function pointers
      /*!
       * @param obj (pointer to target function object)
       */
      virtual void add(const TargetFunction*);
      virtual void updateIndices() override;
      // -----------------------------------------------------------------------
      // PERF: accumulate the Hessian of the constraint into a caller-owned
      // matrix.
      //
      // The optimizer builds the Hessian of the whole Lagrangian by summing the
      // contributions of all objects:
      //
      //     result += constraint->d2f(x);
      //
      // Every such call hands over a FULL N x N matrix (N = 64 for the
      // K_S K pi hypotheses, i.e. 32 kB), which the optimizer then reads once
      // more in order to add it. Since a constraint of the kinematic fit only
      // ever touches the small diagonal blocks of the objects it involves
      // (7x7 per charged track, 3x3 or 4x4 per vertex / intermediate), the
      // round trip through a full matrix is pure memory traffic and it is the
      // dominant cost of an iteration.
      //
      // The method below lets the constraint write straight into "result":
      //
      //     scale = +1 : result += H
      //     scale =  0 : no-op
      //
      // The default implementation simply adds d2f(x) and is therefore correct
      // for every constraint; EqualityLagrangeConstraint overrides it with an
      // implementation that never allocates the intermediate matrix.
      // -----------------------------------------------------------------------
      virtual void addD2F(const Eigen::VectorXd& x, double scale,
                          Eigen::MatrixXd* result) const;

    protected:
      //! A const getter for unordered map of target functions
      const std::unordered_map<std::string, const TargetFunction*>& getTargets()
        const;
      //! A getter for unordered map of target functions
      std::unordered_map<std::string, const TargetFunction*>& getTargets();

    private:
      //! unordered map of target functions
      std::unordered_map<std::string, const TargetFunction*> _targets;
    };
  }  // namespace newtonian_opt
} // namespace kfbase

#endif
