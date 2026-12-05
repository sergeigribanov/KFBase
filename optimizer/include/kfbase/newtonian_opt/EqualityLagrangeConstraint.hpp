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
 * @file EqualityLagrangeConstraint.hpp
 *
 * @brief EqualityLagrangeConstraint class definition
 *
 * @ingroup ccgo
 *
 * @author Sergei Gribanov
 * Contact: ssgribanov@gmail.com
 *
 */

#ifndef __CCGO_EQUALITY_LAGRANGE_CONSTRAINT_HPP__
#define __CCGO_EQUALITY_LAGRANGE_CONSTRAINT_HPP__

#include "kfbase/newtonian_opt/LagrangeConstraint.hpp"

namespace kfbase {
  namespace newtonian_opt {
    /**
     * Implementation of equality Lagrange constraint facility
     */
    class EqualityLagrangeConstraint : public LagrangeConstraint {
    public:
      //! A constructor
      /*!
       * @param name (constraint name)
       *
       * @param constrainValue (constraint value)
       */
      EqualityLagrangeConstraint(const std::string&, double = 0);
      //! A destructor
      virtual ~EqualityLagrangeConstraint();
      //! A constraint value getter
      double getConstraintValue() const;
      //! A constraint value setter
      /*!
       * @param value (constraint value)
       */
      void setConstraintValue(double);
      virtual double f(const Eigen::VectorXd&, bool = false) const override final;
      virtual Eigen::VectorXd df(const Eigen::VectorXd&, bool = false) const override final;
      virtual Eigen::MatrixXd d2f(const Eigen::VectorXd&, bool = false) const override final;
      virtual void updateValue(const Eigen::VectorXd&) override final;
      virtual void addD2F(const Eigen::VectorXd&, double,
                          Eigen::MatrixXd*) const override final;

      // -----------------------------------------------------------------------
      // PERF: accumulation of the gradient of the constraint into a caller-owned
      // vector.
      //
      // The gradient of an equality constraint has the same structure as its
      // Hessian: it is non-zero only in the small blocks of the objects the
      // constraint involves (7 entries per charged track, 4 per intermediate
      // neutral particle, 3 per vertex). The historical implementation returned
      // a freshly allocated full-length vector (N doubles) built by summing the
      // full-length vectors returned by each particle, i.e. for a four-particle
      // momentum constraint it performed five heap allocations of N doubles and
      // touched ~4 kB of memory in order to produce three or four non-zero
      // numbers.
      //
      // This method lets the constraint add scale * grad(h) straight into the
      // caller's buffer:
      //
      //     scale = +1 : result += grad(h)
      //     scale =  0 : no-op
      //
      // Its default implementation simply adds dh(x) and keeps every derived
      // class correct; the concrete constraints of the library override it with
      // a block-only accumulation. The public dh() is implemented on top of it,
      // so both paths return identical vectors.
      //
      // This is the dominant cost of a general purpose solver such as SLSQP,
      // which evaluates the Jacobian of the constraints at every trial point of
      // its line search.
      // -----------------------------------------------------------------------
      void addDH(const Eigen::VectorXd& x, double scale,
                 Eigen::VectorXd* result) const;

      //! An absolute residual of the constraint
      double calcResidual(const Eigen::VectorXd&) const;
      //! A SIGNED residual of the constraint
      double calcSignedResidual(const Eigen::VectorXd&) const;
      //! A gradient (Jacobian) of the constraint
      Eigen::VectorXd calcGradient(const Eigen::VectorXd&) const;

    protected:
      //! Accumulate scale * d2h(x) into the caller's matrix
      virtual void addD2H(const Eigen::VectorXd& x, double scale,
                          Eigen::MatrixXd* result) const;
      //! Accumulate scale * dh(x) into the caller's vector
      /*!
       * The per-constraint hook used by addDH(). The default evaluates the full
       * dh(x) and scales it; the concrete constraints of the library override
       * it with a block-only accumulation that never allocates.
       */
      virtual void addDHImpl(const Eigen::VectorXd& x, double scale,
                             Eigen::VectorXd* result) const;

    private:
      //! A constraint value
      double _constraintValue;
    };
  } // namespace newtonian_opt
} // namsepace kfbase

#endif
