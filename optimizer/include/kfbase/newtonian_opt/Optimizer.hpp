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
 * =============================================================================
 * THREE PERFORMANCE MEASURES WHICH DO NOT CHANGE THE RESULT
 * =============================================================================
 * (1) TYPED LISTS OF THE ENABLED CONSTRAINTS.
 *     The previous implementation identified the class of every constraint
 *     with dynamic_cast on every visit: a momentum constraint is visited dozens
 *     of times per fit, each time re-identifying its type. The profile shows
 *     __dynamic_cast at about 6 % of the whole SLSQP run. The four lists below
 *     are rebuilt once, whenever the set of enabled constraints changes, and are
 *     then traversed without any cast.
 *
 *     THE ORDER OF THE LISTS IS THE ORDER OF THE _constraints MAP. This is not
 *     a detail: every one of these lists feeds a floating-point SUM (the
 *     chi-square, the gradient, the Hessian), and floating-point addition is not
 *     associative. Filling the lists by iterating the map exactly as the old
 *     filtered loop did keeps the order of the additions identical, which is
 *     what makes the change bit-for-bit transparent.
 *
 * (2) LAZY COVARIANCE MATRIX.
 *     The inverse Hessian is the covariance matrix of the fit. It costs a full
 *     LU decomposition, and the profile shows that a full N x N inversion is a
 *     significant part of the program. It is needed only for the ONE fit per
 *     event that is kept: the event loop fits up to eight K/pi assignments and
 *     discards all the others, which never ask for their covariance. The inverse
 *     is therefore computed on demand, on the first call of getInvHessian().
 *
 * (3) NO HESSIAN AND NO COVARIANCE FOR A FIT WHICH DID NOT CONVERGE.
 *     finalizeFailure() stops before assembling the bordered Hessian. For a fit
 *     that failed the Hessian describes an arbitrary point of the parameter
 *     space, so it is neither a meaningful classification nor a covariance; the
 *     profile shows that such fits account for the majority of the calls.
 *
 * These three measures are also present in the .cpp file and are documented
 * there in more detail.
 * =============================================================================
 */

#ifndef __CCGO_OPTIMIZER_HPP__
#define __CCGO_OPTIMIZER_HPP__
#include <set>
#include <vector>
#include "kfbase/newtonian_opt/Constraint.hpp"
#include "kfbase/newtonian_opt/TargetFunction.hpp"

namespace kfbase {
  namespace newtonian_opt {
    // -------------------------------------------------------------------------
    // Forward declarations.
    //
    // The typed lists below store POINTERS to these classes, and a pointer to an
    // incomplete type is all that a std::vector of pointers needs. The complete
    // definitions are included in the .cpp file. Declaring them here avoids
    // dragging EqualityLagrangeConstraint.hpp and NonLagrangeConstraint.hpp into
    // every translation unit that merely uses the optimizer.
    // -------------------------------------------------------------------------
    class LagrangeConstraint;
    class EqualityLagrangeConstraint;
    class NonLagrangeConstraint;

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

      Optimizer(long = 20, double = 1.e-4);
      virtual ~Optimizer();
      long getN() const;
      int getErrorCode() const;
      int getNumOfRequiredIters() const;
      //! A getter for the inverse Hessian (the covariance matrix after the fit)
      /*!
       * The matrix is computed on the FIRST call and cached until the next fit
       * replaces the Hessian. Before the first fit, and after a fit which did
       * not converge, the returned matrix is EMPTY (0 x 0).
       */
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
       * the callbacks are static member functions and the whole context is
       * carried by this structure.
       *
       * "eqs" points at the optimizer's own list of enabled equality
       * constraints, so no copy is made and no dynamic_cast is needed inside the
       * callback: the constraint callback runs dozens of times per fit.
       *
       * xBuf and gBuf are reusable work buffers: without them every callback
       * invocation would allocate two full-length Eigen vectors, and the solver
       * calls the callbacks at every trial point of its line search.
       */
      struct CallbackData {
        Optimizer* self;
        const FreeMap* map;
        const std::vector<EqualityLagrangeConstraint*>* eqs;
        long nevals;
        Eigen::VectorXd xBuf;
        Eigen::VectorXd gBuf;
      };

      double calcTargetValue(const Eigen::VectorXd&) const;
      double calcResidual(const Eigen::VectorXd&) const;
      double f(const Eigen::VectorXd&) const;
      Eigen::VectorXd df(const Eigen::VectorXd&) const;
      //! Assemble the Hessian of the Lagrangian into a caller-owned matrix
      /*!
       * This replaces the previous "d2f() returning a fresh matrix". Writing
       * into a caller-owned buffer avoids one allocation and one deallocation
       * per call, and the caller can reuse the same buffer for many fits.
       *
       * The matrix is RESIZED to (N, N) if necessary and then explicitly
       * ZEROED, after which the same contributions are added in the same order
       * as before, so the result is bit-for-bit identical to the one produced
       * by a freshly allocated matrix. No state is carried between calls: the
       * buffer is a scratch area, never a cache.
       *
       * @param x (vector of parameters)
       *
       * @param out (output matrix, resized and zeroed by this method)
       */
      void d2fInto(const Eigen::VectorXd& x, Eigen::MatrixXd* out) const;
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
      void recoverLagrangeMultipliers(
          const std::vector<EqualityLagrangeConstraint*>&,
          const FreeMap&, Eigen::VectorXd*) const;
      //! Rebuild the typed lists of enabled constraints
      /*!
       * Called whenever the set of enabled constraints changes: on registration,
       * on enabling and on disabling. It is O(m) with m cast per call, but it
       * runs once per change and not once per evaluation.
       */
      void reindexConstraints_();
      //! Common tail of both backends for a CONVERGED fit
      void finalizeFit(const Eigen::VectorXd&, long);
      //! Common tail of both backends for a fit which DID NOT converge
      void finalizeFailure(const Eigen::VectorXd&);
      //! Compute the inverse Hessian if the cached one is stale
      void ensureInvHessian_() const;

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
      // The two members below are mutable: getInvHessian() is const and fills
      // the cache on demand.
      mutable Eigen::MatrixXd _invHessian;
      mutable bool _invHessianValid;
      std::unordered_map<std::string, TargetFunction*> _targets;
      std::unordered_map<std::string, Constraint*> _constraints;

      // -----------------------------------------------------------------------
      // Typed lists of the ENABLED constraints, all built by reindexConstraints_
      // from a single traversal of _constraints.
      //
      //   _enabledConstraints        every enabled constraint; feeds f, df, d2f
      //   _eqConstraints             the equality (Lagrange) ones; feeds the
      //                              residual and the Jacobian, and is the list
      //                              handed over to NLopt
      //   _nonLagrangeConstraints    the penalty terms; feeds the chi-square
      //   _lagrangeConstraints       every enabled constraint that owns a
      //                              Lagrange multiplier slot
      //
      // An EqualityLagrangeConstraint is a LagrangeConstraint as well, so it is
      // present in both _eqConstraints and _lagrangeConstraints.
      // -----------------------------------------------------------------------
      std::vector<Constraint*> _enabledConstraints;
      std::vector<EqualityLagrangeConstraint*> _eqConstraints;
      std::vector<NonLagrangeConstraint*> _nonLagrangeConstraints;
      std::vector<LagrangeConstraint*> _lagrangeConstraints;

      std::unordered_map<std::string, double> _constants;
      Eigen::VectorXd _finalParams;
      Eigen::MatrixXd _finalHessian;
      // Scratch matrix for the Newton iteration. It is reused between fits:
      // d2fInto() zeroes it before filling it, so nothing leaks from one fit to
      // the next.
      Eigen::MatrixXd _kktScratch;
      ALGORITHM _algorithm;
      long _maxEval;
      bool _externalWarnings;
    };
  } // namespace newtonian_opt
} // namespace kfbase

#endif
