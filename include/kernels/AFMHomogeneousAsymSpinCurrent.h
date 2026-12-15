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

#ifndef AFMHOMOGENEOUSASYMSPINCURRENT_H
#define AFMHOMOGENEOUSASYMSPINCURRENT_H

#include "Kernel.h"

/**
 * LLG residual of the Lifshitz (inhomogeneous magnetoelectric / spin-current)
 * invariant that stabilises the BiFeO3 spin cycloid,
 *
 *     E = -beta Phat . [ L x (curl L) ],     L = m1 - m2,   Phat = P/|P|
 *
 * which is the density AFMHomogeneousAsymSpinCurrentEnergy integrates. Its exact
 * variational derivative is
 *
 *     B_L = -dE/dL = beta [ Phat (div L) - grad(Phat . L)
 *                          - (div Phat) L + (L . grad) Phat ]
 *
 * with the second line vanishing for uniform P. Sublattice 1 sees B = +B_L,
 * sublattice 2 sees B = -B_L, and the residual is
 *
 *     gamma/(1+alpha^2) test . [ m x B + alpha m x (m x B) ]
 *
 * B_L contains first derivatives only, so no integration by parts is needed.
 * On the harmonic cycloid B_L is parallel to L and the torque vanishes exactly.
 */
class AFMHomogeneousAsymSpinCurrent: public Kernel
{
public:

  AFMHomogeneousAsymSpinCurrent(const InputParameters & parameters);

  static InputParameters validParams();

protected:
  virtual void precalculateResidual() override;
  virtual void precalculateJacobian() override;
  virtual void precalculateOffDiagJacobian(unsigned int jvar) override;
  virtual Real computeQpResidual() override;
  virtual Real computeQpJacobian() override;
  virtual Real computeQpOffDiagJacobian(unsigned int jvar) override;

private:
  /// fills the per-quadrature-point state (_m, _L, _grad_L, _f, _grad_P, _grad_f, _norm_P, _B) of the element
  void computeState();

  /// B_L = beta [ f tr(grad L) - (grad L)^T f + (grad f) L - tr(grad f) L ], linear in (L, grad L) and in (f, grad f);
  /// grad X is the tensor with entries (i, k) = d_k X_i
  RealVectorValue lifshitzField(unsigned int qp,
                                const RealVectorValue & L,
                                const RealTensorValue & grad_L,
                                const RealVectorValue & f,
                                const RealTensorValue & grad_f) const;

  /// linearised torque component: gamma/(1+alpha^2) [ dm x B + m x dB + alpha (dm x (m x B) + m x (dm x B) + m x (m x dB)) ]
  Real torqueVariation(unsigned int qp, const RealVectorValue & dm, const RealVectorValue & dB) const;

  /// d(torque)/d(dof j) for the j-th shape function times component comp of sublattice sub (0 or 1)
  Real magneticJacobian(unsigned int qp, unsigned int j, unsigned int sub, unsigned int comp) const;

  /// d(torque)/d(dof j) for the j-th shape function times component comp of the polarization
  Real polarJacobian(unsigned int qp, unsigned int j, unsigned int comp) const;

  const unsigned int _component;
  const unsigned int _mag_sub;
  /// +1 on sublattice 1 (field +B_L), -1 on sublattice 2 (field -B_L)
  const Real _sign;
  const std::array<unsigned int, 3> _mag1_var;
  const std::array<unsigned int, 3> _mag2_var;
  const std::array<unsigned int, 3> _polar_var;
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
  const VariableGradient & _polar_x_grad;
  const VariableGradient & _polar_y_grad;
  const VariableGradient & _polar_z_grad;
  const MaterialProperty<Real> & _g0mu0Ms;
  const MaterialProperty<Real> & _alpha;
  const MaterialProperty<Real> & _beta;

  /// element state per quadrature point, see computeState()
  std::vector<RealVectorValue> _m;
  std::vector<RealVectorValue> _L;
  std::vector<RealTensorValue> _grad_L;
  std::vector<RealVectorValue> _f;
  std::vector<RealTensorValue> _grad_P;
  std::vector<RealTensorValue> _grad_f;
  std::vector<Real> _norm_P;
  std::vector<RealVectorValue> _B;

  /// residual torque component per quadrature point
  std::vector<Real> _residual_qp;
  /// Jacobian entry without the test function, [j][qp], for the variable being assembled
  std::vector<std::vector<Real>> _jacobian_jqp;
};
#endif //AFMHOMOGENEOUSASYMSPINCURRENT_H
