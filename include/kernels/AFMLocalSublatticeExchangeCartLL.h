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

   For help with FERRET please contact J. Mangeri <johnma@dtu.dk>
   and be sure to track new changes at github.com/mangerij/ferret

**/

#ifndef AFMLOCALSUBLATTICEEXCHANGECARTLL_H
#define AFMLOCALSUBLATTICEEXCHANGECARTLL_H

#include "Kernel.h"

/**
 * LLG residual of the inter-sublattice gradient exchange
 *
 *     E = -2 Ae grad(m1) : grad(m2)
 *
 * which together with ExchangeCartLL (Ae|grad m1|^2 + Ae|grad m2|^2) gives the
 * Neel-vector stiffness Ae|grad L|^2 reported by AFMExchangeStiffnessEnergy.
 * For the sublattice this kernel acts on (m), the other one (n) supplies the
 * effective field B = -dE/dm = -2 Ae lap(n), and the residual is the weak form of
 *
 *     gamma/(1+alpha^2) [ m x B + alpha m x (m x B) ]
 *
 * integrated by parts once. Both the grad_test and the test pieces of that
 * integration are kept, so the damping torque is exactly alpha[m(m.B) - |m|^2 B]
 * and |m| is conserved.
 */
class  AFMLocalSublatticeExchangeCartLL: public Kernel
{
public:
  AFMLocalSublatticeExchangeCartLL(const InputParameters & parameters);

  static InputParameters validParams();

protected:
  virtual Real computeQpResidual();
  virtual Real computeQpJacobian();
  virtual Real computeQpOffDiagJacobian(unsigned int jvar);

  const unsigned int _component;
  const unsigned int _mag_sub;
  const unsigned int _mag1_x_var;
  const unsigned int _mag1_y_var;
  const unsigned int _mag1_z_var;
  const unsigned int _mag2_x_var;
  const unsigned int _mag2_y_var;
  const unsigned int _mag2_z_var;
  const VariableValue & _mag1_x;
  const VariableValue & _mag1_y;
  const VariableValue & _mag1_z;
  const VariableGradient & _mag1_x_grad;
  const VariableGradient & _mag1_y_grad;
  const VariableGradient & _mag1_z_grad;
  const VariableValue & _mag2_x;
  const VariableValue & _mag2_y;
  const VariableValue & _mag2_z;
  const VariableGradient & _mag2_x_grad;
  const VariableGradient & _mag2_y_grad;
  const VariableGradient & _mag2_z_grad;
  const MaterialProperty<Real> & _alpha;
  const MaterialProperty<Real> & _g0;
  const MaterialProperty<Real> & _Ae;
  const MaterialProperty<Real> & _Ms;

};
#endif //AFMLOCALSUBLATTICEEXCHANGECARTLL_H
