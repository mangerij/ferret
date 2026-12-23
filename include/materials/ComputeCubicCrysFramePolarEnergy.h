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

#ifndef COMPUTECUBICCRYSFRAMEPOLARENERGY_H
#define COMPUTECUBICCRYSFRAMEPOLARENERGY_H

#include "Material.h"
#include "RankTwoTensor.h"
#include "RankFourTensor.h"

/**
 * ComputeCubicCrysFramePolarEnergy evaluates the eighth-order Landau energy and, when gradient
 * coefficients are given, the gradient energy of a cubic parent phase in the crystal frame
 * given by the crystal-to-lab rotation R: P_crys = R^T P, (grad P)_crys = R^T grad P R. It
 * declares each energy density with its first and second derivatives with respect to the
 * lab-frame polarization and polarization gradient, which CubicCrysFramePolarDerivative reads.
 */
class ComputeCubicCrysFramePolarEnergy : public Material
{
public:
  ComputeCubicCrysFramePolarEnergy(const InputParameters & parameters);

  static InputParameters validParams();

protected:
  virtual void computeQpProperties() override;

  const VariableValue & _polar_x;
  const VariableValue & _polar_y;
  const VariableValue & _polar_z;
  const VariableGradient & _polar_x_grad;
  const VariableGradient & _polar_y_grad;
  const VariableGradient & _polar_z_grad;
  const MaterialProperty<RankTwoTensor> & _crystal_rotation;

  const MaterialProperty<Real> & _alpha1;
  const MaterialProperty<Real> & _alpha11;
  const MaterialProperty<Real> & _alpha12;
  const MaterialProperty<Real> & _alpha111;
  const MaterialProperty<Real> & _alpha112;
  const MaterialProperty<Real> & _alpha123;
  const MaterialProperty<Real> & _alpha1111;
  const MaterialProperty<Real> & _alpha1112;
  const MaterialProperty<Real> & _alpha1122;
  const MaterialProperty<Real> & _alpha1123;
  MaterialProperty<Real> & _bulk_energy;
  MaterialProperty<RealVectorValue> & _bulk_energy_dP;
  MaterialProperty<RankTwoTensor> & _bulk_energy_d2P;

  /// true when the gradient energy is computed
  const bool _gradient;
  const MaterialProperty<Real> * _G110;
  const MaterialProperty<Real> * _G11;
  const MaterialProperty<Real> * _G12;
  const MaterialProperty<Real> * _G44;
  const MaterialProperty<Real> * _G44P;
  MaterialProperty<Real> * _gradient_energy;
  MaterialProperty<RankTwoTensor> * _gradient_energy_dgradP;
  MaterialProperty<RankFourTensor> * _gradient_energy_d2gradP;
};

#endif // COMPUTECUBICCRYSFRAMEPOLARENERGY_H
