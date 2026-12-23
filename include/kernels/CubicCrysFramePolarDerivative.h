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

#ifndef CUBICCRYSFRAMEPOLARDERIVATIVE_H
#define CUBICCRYSFRAMEPOLARDERIVATIVE_H

#include "Kernel.h"
#include "DerivativeMaterialInterface.h"
#include "RankTwoTensor.h"
#include "RankFourTensor.h"

/**
 * CubicCrysFramePolarDerivative assembles the variation of the free energy with respect to one
 * polarization component from derivatives that materials declare in the lab frame:
 *   - a local energy f(P):           (df/dP_c, test), from <bulk_energy>_dP and _d2P
 *   - a gradient energy f(grad P):   (df/d(grad P)_c, grad test), from <gradient_energy>_dgradP
 *                                    and _d2gradP
 *   - an eigenstrain eps0(P):        (-sigma : d eps0/dP_c, test), from the stress, the
 *                                    elasticity tensor and the eigenstrain derivatives
 * Each term is on when its property name is given. The Jacobian is exact, including the P<-u
 * block of the eigenstrain term when the displacements are given.
 */
class CubicCrysFramePolarDerivative : public DerivativeMaterialInterface<Kernel>
{
public:
  CubicCrysFramePolarDerivative(const InputParameters & parameters);

  static InputParameters validParams();

protected:
  virtual Real computeQpResidual() override;
  virtual Real computeQpJacobian() override;
  virtual Real computeQpOffDiagJacobian(unsigned int jvar) override;

  /// d/dP_m of the residual
  Real polarJacobian(unsigned int m) const;

  const unsigned int _component;
  std::array<unsigned int, 3> _polar_var;

  const MaterialProperty<RealVectorValue> * _bulk_dP;
  const MaterialProperty<RankTwoTensor> * _bulk_d2P;

  const MaterialProperty<RankTwoTensor> * _gradient_dgradP;
  const MaterialProperty<RankFourTensor> * _gradient_d2gradP;

  const bool _eigenstrain;
  const MaterialProperty<RankTwoTensor> * _stress;
  const MaterialProperty<RankFourTensor> * _elasticity_tensor;
  std::array<const MaterialProperty<RankTwoTensor> *, 3> _deigenstrain;
  std::array<const MaterialProperty<RankTwoTensor> *, 3> _d2eigenstrain;
  const unsigned int _ndisp;
  std::vector<unsigned int> _disp_var;
};

#endif // CUBICCRYSFRAMEPOLARDERIVATIVE_H
