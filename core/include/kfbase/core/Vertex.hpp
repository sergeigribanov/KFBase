#ifndef _KFBase_Vertex_HPP_
#define _KFBase_Vertex_HPP_
#include <Eigen/Dense>
#include <TVector3.h>
#include "kfbase/newtonian_opt/TargetFunction.hpp"

namespace kfbase {
  namespace core {
     enum VERTEX_COMPONENT { VERTEX_X = 0, VERTEX_Y = 1, VERTEX_Z = 2 };

    class Vertex : public kfbase::newtonian_opt::TargetFunction {
    public:
      explicit Vertex(const std::string&);
      virtual ~Vertex();
      const TVector3& getInitialXYZ() const;
      const TVector3& getFinalXYZ() const;
      virtual double calcCartesianCoordinate(const Eigen::VectorXd &,
                                             VERTEX_COMPONENT) const = 0;
      virtual Eigen::VectorXd calcDCartesianCoordinate(const Eigen::VectorXd &,
                                                       VERTEX_COMPONENT) const = 0;
      virtual Eigen::MatrixXd calcD2CartesianCoordinate(const Eigen::VectorXd &,
                                                        VERTEX_COMPONENT) const = 0;
      virtual bool isD2VertexComponentZero(VERTEX_COMPONENT) const;
      // PERF: accumulate the second derivative of a Cartesian component
      virtual void addD2CartesianCoordinate(
          const Eigen::VectorXd& x, VERTEX_COMPONENT component,
          double scale, Eigen::MatrixXd* result) const;
      // -----------------------------------------------------------------------
      // PERF: accumulate the GRADIENT of a Cartesian component into a
      // caller-owned vector.
      //
      //     scale = +1 : result += grad(coord)
      //     scale =  0 : no-op
      //
      // calcDCartesianCoordinate() allocates a full-length vector for what is a
      // single non-zero entry in the case of a VertexXYZ. A vertex constraint
      // asks for this gradient at every trial point of the solver, so the
      // default full-vector implementation is replaced by a one-entry write in
      // VertexXYZ.
      // -----------------------------------------------------------------------
      virtual void addDCartesianCoordinate(
          const Eigen::VectorXd& x, VERTEX_COMPONENT component,
          double scale, Eigen::VectorXd* result) const;
      virtual void onFitBegin(const Eigen::VectorXd&) override final;
      virtual void onFitEnd(const Eigen::VectorXd&) override final;
      private:
      TVector3 initialXYZ_;
      TVector3 finalXYZ_;
    };

  }
}

#endif
