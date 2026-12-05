#ifndef __KFBASE_INTERMEDIATE_NEUTRAL_PARTICLE_HPP__
#define __KFBASE_INTERMEDIATE_NEUTRAL_PARTICLE_HPP__

#include "kfbase/core/VertexParticle.hpp"

namespace kfbase {
  namespace core {
    class IntermediateNeutralParticle : public kfbase::core::VertexParticle {
    public:
      IntermediateNeutralParticle(const std::string&, double);
      virtual ~IntermediateNeutralParticle();
      virtual double calcOutputMomentumComponent(const Eigen::VectorXd&,
                                                 kfbase::core::MOMENT_COMPONENT) const override final;
      virtual double calcInputMomentumComponent(const Eigen::VectorXd &,
                                                kfbase::core::MOMENT_COMPONENT) const override final;
      virtual Eigen::VectorXd calcOutputDMomentumComponent(const Eigen::VectorXd&,
                                                           kfbase::core::MOMENT_COMPONENT) const override final;
      virtual Eigen::VectorXd calcInputDMomentumComponent(const Eigen::VectorXd &,
                                                           kfbase::core::MOMENT_COMPONENT) const override final;
      virtual Eigen::MatrixXd calcOutputD2MomentumComponent(const Eigen::VectorXd&,
                                                            kfbase::core::MOMENT_COMPONENT) const override final;
      virtual Eigen::MatrixXd calcInputD2MomentumComponent(const Eigen::VectorXd &,
                                                           kfbase::core::MOMENT_COMPONENT) const override final;
      virtual double calcOutputVertexComponent(const Eigen::VectorXd&,
                                               kfbase::core::VERTEX_COMPONENT) const override final;
      virtual double calcInputVertexComponent(const Eigen::VectorXd &,
                                              kfbase::core::VERTEX_COMPONENT) const override final;
      virtual Eigen::VectorXd calcOutputDVertexComponent(const Eigen::VectorXd&,
                                                         kfbase::core::VERTEX_COMPONENT) const override final;
      virtual Eigen::VectorXd calcInputDVertexComponent(const Eigen::VectorXd &,
                                                        kfbase::core::VERTEX_COMPONENT) const override final;
      virtual Eigen::MatrixXd calcOutputD2VertexComponent(const Eigen::VectorXd&,
                                                          kfbase::core::VERTEX_COMPONENT) const override final;
      virtual Eigen::MatrixXd calcInputD2VertexComponent(const Eigen::VectorXd &,
                                                         kfbase::core::VERTEX_COMPONENT) const override final;
      virtual bool isOutputD2MomentumComponentZero(kfbase::core::MOMENT_COMPONENT) const override final;

      // -----------------------------------------------------------------------
      // PERF: block-only gradients.
      //
      // The parameters of the particle are (px, py, pz, t), so every gradient is
      // confined to the four entries of the particle's own block plus, for the
      // vertex, the three entries of the vertex it is attached to. Writing them
      // directly avoids a full-length allocation per constraint evaluation.
      // -----------------------------------------------------------------------
      virtual void addOutputDMomentumComponent(const Eigen::VectorXd&,
                                               kfbase::core::MOMENT_COMPONENT,
                                               double, Eigen::VectorXd*) const override final;
      virtual void addInputDMomentumComponent(const Eigen::VectorXd&,
                                              kfbase::core::MOMENT_COMPONENT,
                                              double, Eigen::VectorXd*) const override final;
      virtual void addOutputDVertexComponent(const Eigen::VectorXd&,
                                             kfbase::core::VERTEX_COMPONENT,
                                             double, Eigen::VectorXd*) const override final;
      virtual void addInputDVertexComponent(const Eigen::VectorXd&,
                                            kfbase::core::VERTEX_COMPONENT,
                                            double, Eigen::VectorXd*) const override final;
      void setOutputVertex(Vertex *);
    private:
      Vertex* vertex_;
    };
  } // namespace core
} // namespace kfbase

#endif
