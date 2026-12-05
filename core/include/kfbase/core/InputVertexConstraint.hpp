#ifndef __KFBASE_INPUT_VERTEXCONSTRAINT_HPP__
#define __KFBASE_INPUT_VERTEXCONSTRAINT_HPP__

#include "kfbase/newtonian_opt/EqualityLagrangeConstraint.hpp"
#include "kfbase/core/Vertex.hpp"
#include "kfbase/core/VertexParticle.hpp"

namespace kfbase {
  namespace core {
    class InputVertexConstraint : public kfbase::newtonian_opt::EqualityLagrangeConstraint {
    public:
      InputVertexConstraint(const std::string&, VERTEX_COMPONENT);
      virtual ~InputVertexConstraint();
      VERTEX_COMPONENT getComponent() const;
      void setVertex(Vertex *);
      virtual void add(const kfbase::newtonian_opt::TargetFunction*) override final;

    protected:
      virtual double h(const Eigen::VectorXd&) const override final;
      virtual Eigen::VectorXd dh(const Eigen::VectorXd&) const override final;
      virtual Eigen::MatrixXd d2h(const Eigen::VectorXd&) const override final;
      virtual void addD2H(const Eigen::VectorXd&, double,
                          Eigen::MatrixXd*) const override final;
      // PERF: block-only gradient (particle side + vertex side).
      virtual void addDHImpl(const Eigen::VectorXd&, double,
                             Eigen::VectorXd*) const override final;

    private:
      VERTEX_COMPONENT _component;
      Vertex* vertex_;
    };
  } // namespace core
} // namespace kfbase

#endif
