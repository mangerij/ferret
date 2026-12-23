/*
   This file is part of FERRET, an add-on module for MOOSE

   FERRET is free software: you can redistribute it and/or modify
   it under the terms of the GNU General Public License as published by
   the Free Software Foundation, either version 3 of the License, or
   (at your option) any later version.

   This program is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
   GNU General Public License for more details.

   You should have received a copy of the GNU General Public License
   along with this program.  If not, see <http://www.gnu.org/licenses/>.

   For help with FERRET please contact J. Mangeri <john.m.mangeri@gmail.com>
   and be sure to track new changes at github.com/mangerij/ferret

**/

#ifndef TANGENTPLANEIMPLICITEULER_H
#define TANGENTPLANEIMPLICITEULER_H

#include "ImplicitEuler.h"

/**
 * Norm-preserving implicit midpoint step for the LLG equation.
 *
 * The nonlinear unknown is the midpoint w = (m_new + m_old)/2 (three nodal variables), m_old is a
 * frozen auxiliary copy of the end-of-step magnetization. For the w dofs the time derivative is
 * u_dot = 2 (w - m_old)/dt. The time term must be nodal along w_i: TangentPlaneMassLLG (consistent
 * mass in the tangent plane, lumped along w_i) or MassLumpedTimeDerivative (lumped throughout). After assembly the radial part (along w_i/|w_i|) of the torque residual is removed node by
 * node. The radial residual row is then L_i (2/dt) (w_i - m_old_i).n_i = 0 exactly, so
 * m_new = 2 w - m_old has |m_new| = |m_old| at Newton convergence, without a projection step.
 * Other variables (e.g. the magnetostatic potential) are treated as in ImplicitEuler.
 */
class TangentPlaneImplicitEuler : public ImplicitEuler
{
public:
  static InputParameters validParams();

  TangentPlaneImplicitEuler(const InputParameters & parameters);

  virtual void preSolve() override;
  virtual void computeTimeDerivatives() override;
  // Not marked override: newer MOOSE removes this method from TimeIntegrator, and older MOOSE
  // still requires it
  void computeADTimeDerivatives(ADReal & ad_u_dot,
                                const dof_id_type & dof,
                                ADReal & ad_u_dotdot) const;
  virtual void postResidual(NumericVector<Number> & residual) override;

protected:
  virtual Real duDotDuCoeff() const override { return 2; }

  /// (re)build the per-node dof lists of the midpoint and m_old variables
  void buildNodeDofs();

  /// names of the midpoint variables and of the frozen m_old auxiliary variables
  const std::vector<VariableName> & _w_names;
  const std::vector<VariableName> & _m_old_names;

  /// optional vector tag holding only the torque residual (empty: project the whole non-time residual)
  const TagName _torque_tag;

  /// local, unconstrained nodes: dofs of (w_x, w_y, w_z) and of (m_old_x, m_old_y, m_old_z)
  std::vector<std::array<dof_id_type, 3>> _w_dofs;
  std::vector<std::array<dof_id_type, 3>> _m_old_dofs;

  /// time step at which the dof lists were built
  int _dofs_built_step;
};

#endif // TANGENTPLANEIMPLICITEULER_H
