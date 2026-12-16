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
#ifndef AFMHOMOGENEOUSASYMSPINCURRENTSURFACE_H
#define AFMHOMOGENEOUSASYMSPINCURRENTSURFACE_H

#include "ADIntegratedBC.h"

/**
 * Free-surface torque of the spin-cycloid Lifshitz invariant (companion of AFMHomogeneousAsymSpinCurrent).
 *
 * The kernel applies the bulk field of -beta Phat.[L x curl L] in strong form, so on its own a free surface only sees
 * the exchange condition dL/dn = 0 and the Lifshitz term has no effect on a finite sample (in 1-D it is a total
 * derivative). This BC adds the boundary field of the textbook invariant -(beta/2) Phat.[L div L - (L.grad)L] (equal in
 * the bulk): h1 = -g on sublattice 1, h2 = +g on sublattice 2, with g = (beta/2) [Phat (L.n) - n (Phat.L)], entered
 * in the same Landau-Lifshitz-Gilbert form as the kernels. Equivalent to adding the surface energy of
 * AFMHomogeneousAsymSpinCurrentSurfaceEnergy to the kernel's functional.
 */
class AFMHomogeneousAsymSpinCurrentSurface : public ADIntegratedBC
{
public:
  static InputParameters validParams();

  AFMHomogeneousAsymSpinCurrentSurface(const InputParameters & parameters);

protected:
  virtual ADReal computeQpResidual() override;

  /// Cartesian component of the sublattice magnetization this BC acts on
  const unsigned int _component;
  /// Sublattice this BC acts on (0 or 1)
  const unsigned int _mag_sub;
  const ADVariableValue & _mag1_x;
  const ADVariableValue & _mag1_y;
  const ADVariableValue & _mag1_z;
  const ADVariableValue & _mag2_x;
  const ADVariableValue & _mag2_y;
  const ADVariableValue & _mag2_z;
  const ADVariableValue & _polar_x;
  const ADVariableValue & _polar_y;
  const ADVariableValue & _polar_z;
  const MaterialProperty<Real> & _g0mu0Ms;
  const MaterialProperty<Real> & _alpha;
  const MaterialProperty<Real> & _beta;
};

#endif
