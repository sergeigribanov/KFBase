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
      // Available optimization algorithms.
      //
      // ALGO_NEWTON is the built-in method and the DEFAULT one: a Newton method
      // applied to the bordered (KKT) system
      //     [ H_xx  A^T ] [ dx   ]   [ -grad(L) ]
      //     [  A     0  ] [ dlam ] = [ -h(x)     ],
      // which is exactly the algorithm this library has always used. Its
      // behaviour (including the handling of the parameter limits, of the
      // periodical parameters and of the error codes) is unchanged.
      //
      // The other values select an external algorithm of the NLopt library
      // applied to the mathematically equivalent problem
      //     minimize chi2(x)   subject to   h(x) = 0,   lower <= x <= upper,
      // where the equalities are the constraints which would have obtained a
      // Lagrange multiplier in the Newton formulation. The problem is the same;
      // only the numerical method of solving it differs.
      //
      // The NLopt based algorithms exist for ROBUSTNESS, not for speed: from a
      // good starting point the Newton method needs a handful of iterations,
      // while a general purpose solver performs many more evaluations of the
      // chi-square, and one such evaluation dominates the cost of a fit.
      //
      // If the library has been compiled without NLopt, selecting one of the
      // NLopt values prints a warning and falls back to ALGO_NEWTON, so the
      // returned result is always defined.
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
      //! A getter for total number of parameters
      /*!
       * This method returns a total number of parameters
       * that belongs to non fixed objects.
       */
      long getN() const;
      //! An error code getter
      /*!
       * This method returns true in the case of fit
       * convergence, and returns false otherwise
       */
      int getErrorCode() const;
      int getNumOfRequiredIters() const;
      const Eigen::MatrixXd& getInvHessian() const;
      //! A target value getter
      /*!
       * This method returns a total target value calculated
       * using a vector of a final parameters
       */
      double getTargetValue() const;
      //! A target value getter
      /*!
       * This method returns a target value for a certain
       * target function.
       *
       * @param targetName (target name)
       *
       */
      double getTargetValue(const std::string&) const;
      //! A target value getter
      /*!
       * This method returns a target value for a set of
       * target functions.
       *
       * @param targetNames (set of target function names)
       *
       */
      double getTargetValue(const std::set<std::string>&) const;
      double getdxTHdx() const;
      long getMaxNumberOfIterations() const;
      double getTolerance() const;
      //! An optimization algorithm getter
      ALGORITHM getAlgorithm() const;
      //! An optimization algorithm setter
      /*!
       * Selects the algorithm which is used by optimize(). The default value is
       * ALGO_NEWTON, i.e. the behaviour of any existing code is unchanged.
       *
       * The method may be called at any time before optimize(); it affects only
       * the next (and all the following) calls of optimize().
       *
       * @param algorithm (algorithm)
       */
      void setAlgorithm(ALGORITHM);
      //! A getter for the budget of the external optimizer
      /*!
       * NLopt counts FUNCTION EVALUATIONS, not iterations, so its budget cannot
       * be expressed by getMaxNumberOfIterations(). If the value has not been
       * set explicitly, it is derived from the number of iterations as
       *     max(100, 20 * getMaxNumberOfIterations()).
       */
      long getMaxNumberOfEvaluations() const;
      //! A setter for the budget of the external optimizer
      /*!
       * @param maxEval (maximum number of function evaluations; a value <= 0
       *        restores the automatic choice)
       */
      void setMaxNumberOfEvaluations(long);

      // -----------------------------------------------------------------------
      // Diagnostics of the external optimizer.
      //
      // The NLopt based backends report a diagnostic line for EVERY call which
      // did not end in one of the "success" codes. In a production run over
      // millions of events that produces a screenful of messages: with up to
      // eight fits per selected event and with a solver which routinely stops
      // at NLOPT_ROUNDOFF_LIMITED (a perfectly normal, documented termination),
      // the diagnostics become pure noise and hide the messages which really
      // matter.
      //
      // The messages are therefore emitted only when this switch is on. The
      // default value is OFF, i.e. a silent run; the switch changes NOTHING
      // except the printout - the error code, the fitted parameters and the
      // covariance matrices are identical in both cases.
      //
      // Note that the two messages about the LIBRARY CONFIGURATION (namely "the
      // library was built without NLopt" and the fallback of setAlgorithm()) are
      // NOT affected by this switch: they are reported once per process and they
      // never describe a per-event condition.
      // -----------------------------------------------------------------------
      //! Enable or disable the per-call diagnostics of the external optimizer
      /*!
       * @param enabled (true - print a line for every failed/short-stopped call)
       */
      void setExternalOptimizerWarnings(bool enabled);
      //! A getter for the "external optimizer diagnostics" switch
      bool getExternalOptimizerWarnings() const;
      //! A getter for initial parameters of a target function
      /*!
       * @param name (target function name)
       */
      const Eigen::VectorXd& getInitialParameters(const std::string&) const
        noexcept(false);
      //! A getter for final parameters of a target function
      /*!
       * @param name (target function name)
       */
      const Eigen::VectorXd& getFinalParameters(const std::string&) const
        noexcept(false);
      //! A getter for "enabled"/"disabled" status of a target function
      bool isCommonParamContainerEnabled(const std::string&) const;
      //! A getter for "enabled"/"disabled" status of a common parameters container
      /*!
       * @param commonParamName (name of common parameters container)
       */
      bool isConstraintEnabled(const std::string&) const;
      //! A getter for number of enabled constraints
      int getNumberOfEnabledConstraints() const;
      //! A getter for number of enabled common parameter containers
      int getNumberOfEnabledCommonParamContainers() const;
      //! A getter for a constant by name
      /*!
       * @param name (constant name)
       */
      double getConstant(const std::string&) const;
      Eigen::VectorXd calcDParams(const Eigen::VectorXd &x) const;

      const Eigen::VectorXd& getFinalParameters() const;
      const Eigen::MatrixXd& getFinalHessian() const;

      //! A method used to add target function to optimizer
      /*!
       * @param obj (target function pointer)
       */
      void addTarget(TargetFunction *) noexcept(false);
      //! A method used to add constraint to optimizer
      /*!
       * @param obj (constraint pointer)
       */
      void addConstraint(Constraint*) noexcept(false);
      //! A method used to add target function to constraint
      /*!
       * @param targetFunctionName (target function name)
       *
       * @param constraintName (constraint name)
       *
       */
      void addTargetToConstraint(const std::string&,
                                 const std::string&) noexcept(false);
      //! A setter of initial parameters for target functions
      /*!
       * @param name (target function name)
       *
       * @param params (vector of target function parameters)
       */
      void setParameters(const std::string&,
                         const Eigen::VectorXd&) noexcept(false);
      //! A setter of initial parameters for common parameter containers
      /*!
       * @param name (name of common parameter container)
       *
       * @param params (vector of parameters)
       *
       */
      void setCommonParameters(const std::string&,
                               const Eigen::VectorXd&) noexcept(false);
      //! A setter for constants
      /*!
       * @param name (constant name)
       *
       * @param value (value of constant)
       *
       */
      void setConstant(const std::string&, double) noexcept(false);
      //! A method that enables constraint by name
      /*!
       * @param name (constraint name)
       */
      void enableConstraint(const std::string&) noexcept(false);
      //! A method that disables constraint by name
      /*!
       * @param name (constraint name)
       */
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
      /*!
       * An external solver works with the vector of the FREE parameters only:
       * the Lagrange multipliers are not parameters of that problem at all, and
       * the fixed parameters never move. This structure stores the mapping
       * between the compact vector "y" (as seen by the solver) and the full
       * parameter vector "x" of this class.
       */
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
       * need is carried by this structure.
       *
       * The structure is declared UNCONDITIONALLY (not under an #ifdef) on
       * purpose: the definition of the class must be token-identical in every
       * translation unit, otherwise it would be an ODR violation. It contains
       * no NLopt types, so its declaration never requires the NLopt headers;
       * only the definitions of the callbacks in the .cpp file are conditional.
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
      };

      //! A method used to claculate target value
      /*!
       * @param x (vector of parameters)
       */
      double calcTargetValue(const Eigen::VectorXd&) const;
      double calcResidual(const Eigen::VectorXd&) const;
      //! A method used to calculate function to be optimized
      /*!
       * @param x (vector of parameters)
       */
      double f(const Eigen::VectorXd&) const;
      //! A method used to calculate gradient of function to be optimized
      /*!
       * @param x (vector of parmeters)
       */
      Eigen::VectorXd df(const Eigen::VectorXd&) const;
      //! A method used to calculate hessian of function to be optimized
      /*!
       * @param x (vector of parameters)
       */
      Eigen::MatrixXd d2f(const Eigen::VectorXd&) const;
      //! A method that used to decrease parameter indices
      /*!
       * This method is used to decrease parameter indices, when one of
       * target functions, constraints or common parameter containers has
       * been disabled.
       *
       * @param index (begin index of parameter container or index of Lagrange
       * multiplier for disabled constraint)
       *
       * @param n (nuber of parameters in disabled object)
       *
       */
      void decIndicies(long, long);
      //! A method that returns a vector of initial parameters for enabled objects
      Eigen::VectorXd getBeginParameterVector() const;
      void checkLimits(Eigen::VectorXd*) const;
      //! A method used to keep periodical parameters inside the corresponding
      //! limits
      /*!
       * @param x (vector of parameters)
       */
      void checkPeriodical(Eigen::VectorXd*) const;
      //! A method that is called every time at the begining of optimization
      /*!
       * @param x (vector of parameters)
       */
      void onFitBegin(const Eigen::VectorXd&);
      //! A method that is called every time at the end of optimization
      /*!
       * @param x (vector of parameters)
       */
      void onFitEnd(const Eigen::VectorXd&);

      // -----------------------------------------------------------------------
      // Helpers of the optimization backends.
      // -----------------------------------------------------------------------
      //! The built-in Newton method (the historical behaviour)
      void optimizeNewton();
      //! The NLopt based backend
      void optimizeNlopt();
      //! Builds the mapping between the free parameters and the full vector
      void buildFreeMap(FreeMap*) const;
      //! Reconstructs the full parameter vector from the compact one
      void toFullParams(const FreeMap&, const double*, Eigen::VectorXd*) const;
      //! chi-square only (without the Lagrange terms) - the solver objective
      double evalChi2(const Eigen::VectorXd&) const;
      //! Gradient of the chi-square (without the Lagrange terms)
      Eigen::VectorXd evalChi2Grad(const Eigen::VectorXd&) const;
      //! Recovers the Lagrange multipliers from the stationarity condition
      /*!
       * Solves A^T * lambda = -grad(chi2) in the least squares sense, where A
       * is the Jacobian of the enabled equality constraints with respect to the
       * free parameters.
       *
       * @param eqs (enabled equality constraints, in a fixed order)
       *
       * @param map (mapping between the compact and the full vectors)
       *
       * @param x (full parameter vector at the solution; the recovered
       *        multipliers are written into it)
       */
      void recoverLagrangeMultipliers(const std::vector<Constraint*>&,
                                      const FreeMap&, Eigen::VectorXd*) const;
      //! Common tail of both backends: Hessian, covariance, error code
      /*!
       * @param x (full parameter vector with the Lagrange multipliers)
       *
       * @param nIterDone (number of iterations / evaluations performed)
       */
      void finalizeFit(const Eigen::VectorXd&, long);

      //! The objective callback of the external solver
      static double nloptObjective(unsigned, const double*, double*, void*);
      //! The vector-of-equalities callback of the external solver
      static void nloptConstraint(unsigned, double*, unsigned, const double*,
                                  double*, void*);

      //! A total number of parameters for enabled objects
      long _n;
      //! A maximum number of iterations
      int _nIter;
      //! An optimization tolerance
      double _tol;
      //! A target value calculated using final parameters
      double _targetValue;
      //! An error code is 0 in the case of fit convergence and false otherwise
      int _errorCode;
      //! Hessian of the Lagrange function over all parameters except the Lagrange multipliers
      double _dxTHdx;
      //! number of iterations required for fitting
      int _iters;
      //! inverse hessian
      Eigen::MatrixXd _invHessian;
      //! An unordered map of target functions
      std::unordered_map<std::string, TargetFunction*> _targets;
      //! An unordered map of constraints
      std::unordered_map<std::string, Constraint*> _constraints;
      //! An unordered map of constraints
      std::unordered_map<std::string, double> _constants;
      //! Final Parameters
      Eigen::VectorXd _finalParams;
      //! Final Hessian
      Eigen::MatrixXd _finalHessian;
      //! The selected optimization algorithm
      ALGORITHM _algorithm;
      //! Budget of an external optimizer, in function evaluations (<= 0: auto)
      long _maxEval;
      //! "Print the per-call diagnostics of the external optimizer" switch.
      //! The default is false: a production run must be silent.
      bool _externalWarnings;
    };
  } // namespace newtonian_opt
} // namespace kfbase

#endif
