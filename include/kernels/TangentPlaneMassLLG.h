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

#ifndef TANGENTPLANEMASSLLG_H
#define TANGENTPLANEMASSLLG_H

#include "TimeKernel.h"

/**
 * Time term of the norm-preserving midpoint LLG step (use with TangentPlaneImplicitEuler).
 * At node i, with n_i = w_i/|w_i| and u_dot = 2 (w - m_old)/dt (2/dt = du_dot_du of the integrator):
 *   r_i = P_i (M u_dot)_i + n_i n_i.(L_i u_dot_i),   P_i = I - n_i n_i^T,
 * i.e. the consistent mass matrix in the tangent plane and the lumped mass along n_i, so that the
 * radial equation stays nodal (norm preservation) while the tangential dynamics keep the consistent
 * mass. The Jacobian is exact, including the derivative of n_i.
 */
class TangentPlaneMassLLG : public TimeKernel
{
public:
  static InputParameters validParams();

  TangentPlaneMassLLG(const InputParameters & parameters);

  virtual void computeResidual() override;
  virtual void computeJacobian() override;
  virtual void computeOffDiagJacobian(unsigned int jvar) override;

protected:
  virtual Real computeQpResidual() override { return 0.0; }

  /// element mass matrix, lumped masses, nodal directions and q_i = L_i u_dot_i - (M u_dot)_i
  void computeElementData();

  /// local Jacobian block d(r_component)/d(w_d)
  void fillJacobianBlock(unsigned int d);

  const unsigned int _component;
  std::array<unsigned int, 3> _w_var;
  std::array<const VariableValue *, 3> _w;
  std::array<const VariableValue *, 3> _m_old;

  DenseMatrix<Real> _mass;
  std::vector<Real> _lumped;
  std::vector<std::array<Real, 3>> _n;
  std::vector<Real> _w_norm;
  std::vector<std::array<Real, 3>> _v;
  std::vector<std::array<Real, 3>> _q;
};

#endif // TANGENTPLANEMASSLLG_H
