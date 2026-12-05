#ifndef __KFBASE_MOMENTUMCONSTRAINT_HPP__
#define __KFBASE_MOMENTUMCONSTRAINT_HPP__

#include "kfbase/newtonian_opt/EqualityLagrangeConstraint.hpp"
#include "kfbase/core/Particle.hpp"

namespace kfbase {
  namespace core {
    /**
     * Implementation of four-momentum constraints
     */
    class MomentumConstraint : public kfbase::newtonian_opt::EqualityLagrangeConstraint {
    public:
      MomentumConstraint(const std::string&, MOMENT_COMPONENT);
      virtual ~MomentumConstraint();
      MOMENT_COMPONENT getComponent() const;
      void outAdd(const core::Particle*);
      void inAdd(const core::Particle*);
    protected:
      virtual void add(const kfbase::newtonian_opt::TargetFunction *) override final;
      virtual double h(const Eigen::VectorXd&) const override final;
      virtual Eigen::VectorXd dh(const Eigen::VectorXd&) const override final;
      virtual Eigen::MatrixXd d2h(const Eigen::VectorXd&) const override final;
      // PERF: block-only Hessian of the constraint (previous round)
      virtual void addD2H(const Eigen::VectorXd&, double,
                          Eigen::MatrixXd*) const override final;
      // -----------------------------------------------------------------------
      // PERF: block-only gradient of the constraint.
      //
      // Identical to "*result += scale * dh(x)" but the contributions of the
      // particles are written straight into the caller's buffer through their
      // block-only accumulators, so no full-length vector is allocated.
      // -----------------------------------------------------------------------
      virtual void addDHImpl(const Eigen::VectorXd&, double,
                             Eigen::VectorXd*) const override final;
    protected:
      std::vector<const Particle*> inputs_;
      std::vector<const Particle*> outputs_;
    private:
      MOMENT_COMPONENT _component;
    };
  } // namespace core
} // namespace kfbase

#endif
