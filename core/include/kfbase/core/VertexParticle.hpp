/*
 * KFBase library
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
 * @file VertexParticle.hpp
 *
 * @brief VertexParticle class definition
 *
 * @ingroup KFBase
 *
 * @author Sergei Gribanov
 * Contact: ssgribanov@gmail.com
 *
 */

#ifndef __KFBASE_VERTEXPARTICLE_HPP__
#define __KFBASE_VERTEXPARTICLE_HPP__

#include <TVector3.h>

#include "kfbase/core/Particle.hpp"
#include "kfbase/core/Vertex.hpp"

namespace kfbase {
  namespace core {
    /**
     * Implementation of a facility that describes particle properties
     * (including a particle vertex) and returns particle chi-square as
     * a target function for CCGO optimizer.
     */
    class VertexParticle : public Particle {
    public:
      VertexParticle(const std::string&, long, double = 0, double = 0);
      virtual ~VertexParticle();
      const TVector3& getInitialVertex() const;
      const TVector3 &getFinalVertex() const;
      const TVector3& getInitialOutputVertex() const;
      const TVector3& getFinalOutputVertex() const;
      const TVector3 &getInitialInputVertex() const;
      const TVector3 &getFinalInputVertex() const;
      virtual double calcOutputVertexComponent(const Eigen::VectorXd& x,
                                               VERTEX_COMPONENT component) const = 0;
      virtual double
      calcInputVertexComponent(const Eigen::VectorXd &x,
                                VERTEX_COMPONENT component) const = 0;
      virtual Eigen::VectorXd calcOutputDVertexComponent(const Eigen::VectorXd& x,
                                                         VERTEX_COMPONENT component) const = 0;
      virtual Eigen::VectorXd calcInputDVertexComponent(const Eigen::VectorXd &x,
                                                        VERTEX_COMPONENT component) const = 0;
      virtual Eigen::MatrixXd calcOutputD2VertexComponent(const Eigen::VectorXd& x,
                                                    VERTEX_COMPONENT component) const = 0;
      virtual Eigen::MatrixXd
      calcInputD2VertexComponent(const Eigen::VectorXd &x,
                                 VERTEX_COMPONENT component) const = 0;

      // PERF: accumulate the second derivative of a vertex component
      virtual void addOutputD2VertexComponent(
          const Eigen::VectorXd& x, VERTEX_COMPONENT component,
          double scale, Eigen::MatrixXd* result) const;
      virtual void addInputD2VertexComponent(
          const Eigen::VectorXd& x, VERTEX_COMPONENT component,
          double scale, Eigen::MatrixXd* result) const;

      // -----------------------------------------------------------------------
      // PERF: accumulate the GRADIENT of a vertex component into a caller-owned
      // vector.
      //
      //     scale = +1 : result += grad(coord)
      //     scale =  0 : no-op
      //
      // The trajectory of a charged track depends on its own parameters only,
      // so the gradient of its vertex coordinate is block local and can be
      // written as seven entries instead of a full-length vector. The default
      // below keeps the historical full-vector behaviour for every other
      // parametrisation.
      // -----------------------------------------------------------------------
      virtual void addOutputDVertexComponent(
          const Eigen::VectorXd& x, VERTEX_COMPONENT component,
          double scale, Eigen::VectorXd* result) const;
      virtual void addInputDVertexComponent(
          const Eigen::VectorXd& x, VERTEX_COMPONENT component,
          double scale, Eigen::VectorXd* result) const;

      virtual void onFitBegin(const Eigen::VectorXd&) override;
      virtual void onFitEnd(const Eigen::VectorXd&) override;
     protected:
      TVector3 _initialOutputVertex;
      TVector3 _finalOutputVertex;
      TVector3 _initialInputVertex;
      TVector3 _finalInputVertex;
    };
  } // namespace core
} // namespace kfbase

#endif
