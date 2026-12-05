#include "kfbase/core/Vertex.hpp"

using namespace kfbase::core;

Vertex::Vertex(const std::string &name)
    : kfbase::newtonian_opt::TargetFunction(name, 3) {}

Vertex::~Vertex() {}

bool Vertex::isD2VertexComponentZero(VERTEX_COMPONENT) const {
  // Default: the second derivative has to be computed.
  return false;
}

// Default implementation of the "accumulate the second derivative" API. It
// evaluates the full N x N matrix and adds (or subtracts) it from the
// caller-provided accumulator, exactly as the historical code did.
void Vertex::addD2CartesianCoordinate(const Eigen::VectorXd& x,
                                      VERTEX_COMPONENT component,
                                      double scale,
                                      Eigen::MatrixXd* result) const {
  if (!result) return;
  if (0. == scale) return;
  *result += scale * calcD2CartesianCoordinate(x, component);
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
