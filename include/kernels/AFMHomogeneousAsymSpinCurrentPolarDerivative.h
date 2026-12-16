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

#ifndef AFMHOMOGENEOUSASYMSPINCURRENTPOLARDERIVATIVE_H
#define AFMHOMOGENEOUSASYMSPINCURRENTPOLARDERIVATIVE_H

#include "Kernel.h"

/**
 * Residual contribution to the polarization equation (magnetic back-action) from the
 * Lifshitz invariant E = -beta Phat . [L x (curl L)], L = m1 - m2, Phat = P/|P|:
 * test * dE/dP_k. Same sign convention as BulkEnergyDerivativeEighth. Off-diagonal
 * Jacobians with respect to m1, m2 (value and gradient) and the other P components are
 * provided; together with the P block of AFMHomogeneousAsymSpinCurrent they close the
 * P-m coupling of the electromagnon.
 */
class AFMHomogeneousAsymSpinCurrentPolarDerivative: public Kernel
{
public:
  AFMHomogeneousAsymSpinCurrentPolarDerivative(const InputParameters & parameters);

  static InputParameters validParams();

protected:
  virtual Real computeQpResidual();
  virtual Real computeQpJacobian();
  virtual Real computeQpOffDiagJacobian(unsigned int jvar);

private:
  const unsigned int _component;
  const unsigned int _mag1_x_var;
  const unsigned int _mag1_y_var;
  const unsigned int _mag1_z_var;
  const unsigned int _mag2_x_var;
  const unsigned int _mag2_y_var;
  const unsigned int _mag2_z_var;
  const unsigned int _polar_x_var;
  const unsigned int _polar_y_var;
  const unsigned int _polar_z_var;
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
  const VariableValue & _polar_x;
  const VariableValue & _polar_y;
  const VariableValue & _polar_z;
  const MaterialProperty<Real> & _beta;
};
#endif //AFMHOMOGENEOUSASYMSPINCURRENTPOLARDERIVATIVE_H
