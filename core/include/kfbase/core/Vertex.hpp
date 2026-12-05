#ifndef _KFBase_Vertex_HPP_
#define _KFBase_Vertex_HPP_
#include <Eigen/Dense>
#include <TVector3.h>
#include "kfbase/newtonian_opt/TargetFunction.hpp"

namespace kfbase {
  namespace core {
    /**
     * The VERTEX_COMPONENT enum enumerates x, y and z components of
     * vertex vector
     */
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
      // -----------------------------------------------------------------------
      // PERF: cheap query about the second derivative of a Cartesian component.
      //
      // VertexXYZ has an identically zero second derivative for all three
      // components, so a vertex constraint used to allocate and zero a full
      // N x N matrix (N is the total number of the fit parameters) only to
      // subtract a matrix of zeros. The default answer is "no" (the value has
      // to be computed); VertexXYZ and VertexRhoPhiZ override this method for
      // the components whose second derivative is identically zero.
      // -----------------------------------------------------------------------
      virtual bool isD2VertexComponentZero(VERTEX_COMPONENT) const;
      virtual void onFitBegin(const Eigen::VectorXd&) override final;
      virtual void onFitEnd(const Eigen::VectorXd&) override final;
    private:
      TVector3 initialXYZ_;
      TVector3 finalXYZ_;
    };

  }
}

#endif
