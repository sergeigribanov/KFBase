#ifndef _KFBase_VertexXYZ_HPP_
#define _KFBase_VertexXYZ_HPP_
#include "kfbase/core/Vertex.hpp"

namespace kfbase {
  namespace core {

    class VertexXYZ : public Vertex {
    public:
      explicit VertexXYZ(const std::string&);
      virtual ~VertexXYZ();
      virtual double calcCartesianCoordinate(const Eigen::VectorXd &,
                                             VERTEX_COMPONENT) const override final;
      virtual Eigen::VectorXd calcDCartesianCoordinate(const Eigen::VectorXd &,
                                                       VERTEX_COMPONENT) const override final;
      virtual Eigen::MatrixXd calcD2CartesianCoordinate(const Eigen::VectorXd &,
                                                        VERTEX_COMPONENT) const override final;
      virtual bool isD2VertexComponentZero(VERTEX_COMPONENT) const override final;
      // The Cartesian coordinates ARE the parameters of this vertex, so the
      // gradient of one coordinate is a single unit entry.
      virtual void addDCartesianCoordinate(const Eigen::VectorXd &,
                                           VERTEX_COMPONENT,
                                           double, Eigen::VectorXd*) const override final;
      // The second derivative is identically zero for all the components, so
      // nothing has to be accumulated.
      virtual void addD2CartesianCoordinate(const Eigen::VectorXd &,
                                            VERTEX_COMPONENT,
                                            double, Eigen::MatrixXd*) const override final;
    };

  }
}

#endif
