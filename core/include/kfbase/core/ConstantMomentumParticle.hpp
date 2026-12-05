#ifndef __KFBASE_CONSTANT_MOMENTUM_PARTICLE_HPP__
#define __KFBASE_CONSTANT_MOMENTUM_PARTICLE_HPP__

#include "kfbase/core/Particle.hpp"

namespace kfbase {
  namespace core {
    class ConstantMomentumParticle : public Particle {
    public:
      ConstantMomentumParticle(const std::string&,
                               double, const Eigen::Vector3d&);
      virtual ~ConstantMomentumParticle();
      virtual double calcOutputMomentumComponent(const Eigen::VectorXd &,
                                                 kfbase::core::MOMENT_COMPONENT) const override final;
      virtual double calcInputMomentumComponent(const Eigen::VectorXd &,
                                                kfbase::core::MOMENT_COMPONENT) const override final;
      virtual Eigen::VectorXd calcOutputDMomentumComponent(const Eigen::VectorXd &,
                                                           kfbase::core::MOMENT_COMPONENT) const override final;
      virtual Eigen::VectorXd calcInputDMomentumComponent(const Eigen::VectorXd &,
                                                          kfbase::core::MOMENT_COMPONENT) const override final;
      virtual Eigen::MatrixXd calcOutputD2MomentumComponent(const Eigen::VectorXd &,
                                                            kfbase::core::MOMENT_COMPONENT) const override final;
      virtual Eigen::MatrixXd calcInputD2MomentumComponent(const Eigen::VectorXd &,
                                                           kfbase::core::MOMENT_COMPONENT) const override final;
      virtual bool isOutputD2MomentumComponentZero(kfbase::core::MOMENT_COMPONENT) const override final;
      // The four-momentum is constant, so its GRADIENT with respect to the
      // parameters is identically zero as well: the accumulators below are
      // empty and the constraint simply skips this particle's contribution.
      virtual void addOutputDMomentumComponent(const Eigen::VectorXd &,
                                               kfbase::core::MOMENT_COMPONENT,
                                               double, Eigen::VectorXd*) const override final;
      virtual void addInputDMomentumComponent(const Eigen::VectorXd &,
                                              kfbase::core::MOMENT_COMPONENT,
                                              double, Eigen::VectorXd*) const override final;
    };
  } // namespace core
} // namespace kfbase

#endif
