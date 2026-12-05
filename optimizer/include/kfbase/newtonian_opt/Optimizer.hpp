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
 * @file Optimizer.hpp
 *
 * @brief Optimizer class definition
 *
 * @ingroup ccgo
 *
 * @author Sergei Gribanov
 * Contact: ssgribanov@gmail.com
 *
 */

#ifndef __CCGO_OPTIMIZER_HPP__
#define __CCGO_OPTIMIZER_HPP__
#include <set>
#include <vector>
#include "kfbase/newtonian_opt/Constraint.hpp"
#include "kfbase/newtonian_opt/TargetFunction.hpp"

namespace kfbase {
  namespace newtonian_opt {
    /*!
     * Implementation of an optimization facility
     */
    class Optimizer {
    public:
      // -----------------------------------------------------------------------
      // Available optimization algorithms: ALGO_NEWTON is the built-in method
      // (the default), the other values select an external algorithm of the
      // NLopt library applied to the mathematically equivalent problem
      //     minimize chi2(x)  subject to  h(x) = 0,  lower <= x <= upper.
      // -----------------------------------------------------------------------
      enum ALGORITHM {
        //! built-in Newton method on the KKT system (default)
        ALGO_NEWTON = 0,
        //! NLopt: sequential least squares programming (gradient based)
        ALGO_NLOPT_SLSQP = 1,
        //! NLopt: COBYLA, linear approximations, no derivatives required
        ALGO_NLOPT_COBYLA = 2,
        //! NLopt: augmented Lagrangian with LBFGS as the inner solver
        ALGO_NLOPT_AUGLAG_LBFGS = 3
      };

      //! A constructor
      /*!
       * @param nIter (maximum number of iterations)
       *
       * @param tolerance (optimization tolerance)
       *
       */
      Optimizer(long = 20, double = 1.e-4);
      //! A destructor
      virtual ~Optimizer();
      long getN() const;
      int getErrorCode() const;
      int getNumOfRequiredIters() const;
      const Eigen::MatrixXd& getInvHessian() const;
      double getTargetValue() const;
      double getTargetValue(const std::string&) const;
      double getTargetValue(const std::set<std::string>&) const;
      double getdxTHdx() const;
      long getMaxNumberOfIterations() const;
      double getTolerance() const;
      ALGORITHM getAlgorithm() const;
      void setAlgorithm(ALGORITHM);
      long getMaxNumberOfEvaluations() const;
      void setMaxNumberOfEvaluations(long);
      void setExternalOptimizerWarnings(bool);
      bool getExternalOptimizerWarnings() const;
      const Eigen::VectorXd& getInitialParameters(const std::string&) const
        noexcept(false);
      const Eigen::VectorXd& getFinalParameters(const std::string&) const
        noexcept(false);
      bool isCommonParamContainerEnabled(const std::string&) const;
      bool isConstraintEnabled(const std::string&) const;
      int getNumberOfEnabledConstraints() const;
      int getNumberOfEnabledCommonParamContainers() const;
      double getConstant(const std::string&) const;
      Eigen::VectorXd calcDParams(const Eigen::VectorXd &x) const;
      const Eigen::VectorXd& getFinalParameters() const;
      const Eigen::MatrixXd& getFinalHessian() const;
      void addTarget(TargetFunction *) noexcept(false);
      void addConstraint(Constraint*) noexcept(false);
      void addTargetToConstraint(const std::string&,
                                 const std::string&) noexcept(false);
      void setParameters(const std::string&,
                         const Eigen::VectorXd&) noexcept(false);
      void setCommonParameters(const std::string&,
                               const Eigen::VectorXd&) noexcept(false);
      void setConstant(const std::string&, double) noexcept(false);
      void enableConstraint(const std::string&) noexcept(false);
      void disableConstraint(const std::string&) noexcept(false);
      void setTolerance(double);
      void setMaxNumberOfIterations(long);
      void prepare();
      void updateInitialParams();
      //! A method that starts optimization
      void optimize();
      void updateValues(const Eigen::VectorXd&);

    private:
      //! A compact description of the minimization problem handed to NLopt
      struct FreeMap {
        //! full-vector indices of the free parameters, in the order of "y"
        std::vector<long> indices;
        //! lower bounds of the free parameters (as seen by the solver)
        std::vector<double> lower;
        //! upper bounds of the free parameters (as seen by the solver)
        std::vector<double> upper;
        //! full vector with the fixed parameters at their begin values and the
        //! Lagrange multipliers set to zero
        Eigen::VectorXd xBase;
      };

      //! Data passed to the external optimizer through its "void*" argument
      /*!
       * The C interface of NLopt requires plain function pointers, therefore
       * the callbacks are static member functions and all the context they
       * need is carried by this structure. It is declared UNCONDITIONALLY (not
       * under an #ifdef) so that the definition of the class is token
       * identical in every translation unit.
       *
       * PERF: xBuf and gBuf are reusable work buffers. Without them every call
       * of a callback would allocate a full-length Eigen vector (two per call:
       * one for the parameter vector and one for the Jacobian row), i.e. about
       * a hundred small heap allocations per optimization iteration, since the
       * solver asks for the objective and for the constraints at every trial
       * point of its line search.
       */
      struct CallbackData {
        //! the object whose problem is being solved
        Optimizer* self;
        //! mapping between the compact and the full parameter vectors
        const FreeMap* map;
        //! the enabled equality constraints, in a fixed order
        std::vector<Constraint*> eqs;
        //! number of objective evaluations performed by the solver
        long nevals;
        //! reusable buffer for the full parameter vector
        Eigen::VectorXd xBuf;
        //! reusable buffer for one Jacobian row of a constraint
        Eigen::VectorXd gBuf;
      };

      double calcTargetValue(const Eigen::VectorXd&) const;
      double calcResidual(const Eigen::VectorXd&) const;
      double f(const Eigen::VectorXd&) const;
      Eigen::VectorXd df(const Eigen::VectorXd&) const;
      Eigen::MatrixXd d2f(const Eigen::VectorXd&) const;
      void decIndicies(long, long);
      Eigen::VectorXd getBeginParameterVector() const;
      void checkLimits(Eigen::VectorXd*) const;
      void checkPeriodical(Eigen::VectorXd*) const;
      void onFitBegin(const Eigen::VectorXd&);
      void onFitEnd(const Eigen::VectorXd&);

      void optimizeNewton();
      void optimizeNlopt();
      void buildFreeMap(FreeMap*) const;
      void toFullParams(const FreeMap&, const double*, Eigen::VectorXd*) const;
      double evalChi2(const Eigen::VectorXd&) const;
      Eigen::VectorXd evalChi2Grad(const Eigen::VectorXd&) const;
      void recoverLagrangeMultipliers(const std::vector<Constraint*>&,
                                      const FreeMap&, Eigen::VectorXd*) const;
      void finalizeFit(const Eigen::VectorXd&, long);

      static double nloptObjective(unsigned, const double*, double*, void*);
      static void nloptConstraint(unsigned, double*, unsigned, const double*,
                                  double*, void*);

      long _n;
      int _nIter;
      double _tol;
      double _targetValue;
      int _errorCode;
      double _dxTHdx;
      int _iters;
      Eigen::MatrixXd _invHessian;
      std::unordered_map<std::string, TargetFunction*> _targets;
      std::unordered_map<std::string, Constraint*> _constraints;
      std::unordered_map<std::string, double> _constants;
      Eigen::VectorXd _finalParams;
      Eigen::MatrixXd _finalHessian;
      ALGORITHM _algorithm;
      long _maxEval;
      bool _externalWarnings;
    };
  } // namespace newtonian_opt
} // namespace kfbase

#endif
