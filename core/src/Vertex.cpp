#include "kfbase/core/Vertex.hpp"

using namespace kfbase::core;

Vertex::Vertex(const std::string &name)
    : kfbase::newtonian_opt::TargetFunction(name, 3) {}

Vertex::~Vertex() {}

bool Vertex::isD2VertexComponentZero(VERTEX_COMPONENT) const {
  return false;
}

void Vertex::addD2CartesianCoordinate(const Eigen::VectorXd& x,
                                      VERTEX_COMPONENT component,
                                      double scale,
                                      Eigen::MatrixXd* result) const {
  if (!result) return;
  if (0. == scale) return;
  *result += scale * calcD2CartesianCoordinate(x, component);
}

// Default: evaluate the full-length gradient vector and add it. Correct for
// every vertex parametrisation; VertexXYZ overrides it with a one-entry write.
void Vertex::addDCartesianCoordinate(const Eigen::VectorXd& x,
                                     VERTEX_COMPONENT component,
                                     double scale,
                                     Eigen::VectorXd* result) const {
  if (!result) return;
  if (0. == scale) return;
  *result += scale * calcDCartesianCoordinate(x, component);
}

const TVector3 &Vertex::getInitialXYZ() const { return initialXYZ_; }

const TVector3 &Vertex::getFinalXYZ() const { return finalXYZ_; }

void Vertex::onFitBegin(const Eigen::VectorXd &x) {
  for (int i = VERTEX_X; i <= VERTEX_Z; ++i) {
    initialXYZ_[i] = calcCartesianCoordinate(x, static_cast<VERTEX_COMPONENT>(i));
  }
}

void Vertex::onFitEnd(const Eigen::VectorXd &x) {
  for (int i = VERTEX_X; i <= VERTEX_Z; ++i) {
    finalXYZ_[i] =
      calcCartesianCoordinate(x, static_cast<VERTEX_COMPONENT>(i));
  }
}
