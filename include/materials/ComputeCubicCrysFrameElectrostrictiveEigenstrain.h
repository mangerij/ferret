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

#ifndef COMPUTECUBICCRYSFRAMEELECTROSTRICTIVEEIGENSTRAIN_H
#define COMPUTECUBICCRYSFRAMEELECTROSTRICTIVEEIGENSTRAIN_H

#include "ComputeEigenstrainBase.h"
#include "DerivativeMaterialInterface.h"
#include "RankTwoTensor.h"

/**
 * ComputeCubicCrysFrameElectrostrictiveEigenstrain evaluates the cubic electrostrictive eigenstrain in
 * the crystal frame, eps0_lab = R eps0_crys(R^T P) R^T, and declares its first and second
 * derivatives with respect to the coupled lab-frame polarization components.
 */
class ComputeCubicCrysFrameElectrostrictiveEigenstrain : public DerivativeMaterialInterface<ComputeEigenstrainBase>
{
public:
  ComputeCubicCrysFrameElectrostrictiveEigenstrain(const InputParameters & parameters);

  static InputParameters validParams();

protected:
  virtual void computeQpEigenstrain() override;

  std::array<const VariableValue *, 3> _polar;
  const MaterialProperty<Real> & _Q11;
  const MaterialProperty<Real> & _Q12;
  const MaterialProperty<Real> & _Q44;
  const MaterialProperty<RankTwoTensor> & _crystal_rotation;
  /// d eps0/dP_k, null for components that are not coupled variables
  std::array<MaterialProperty<RankTwoTensor> *, 3> _deigenstrain;
  /// d2 eps0/dP_k dP_m
  std::array<std::array<MaterialProperty<RankTwoTensor> *, 3>, 3> _d2eigenstrain;
};

#endif // COMPUTECUBICCRYSFRAMEELECTROSTRICTIVEEIGENSTRAIN_H
