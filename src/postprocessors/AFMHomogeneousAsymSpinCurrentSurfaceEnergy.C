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
#include "AFMHomogeneousAsymSpinCurrentSurfaceEnergy.h"

registerMooseObject("FerretApp", AFMHomogeneousAsymSpinCurrentSurfaceEnergy);

InputParameters
AFMHomogeneousAsymSpinCurrentSurfaceEnergy::validParams()
{
  InputParameters params = SideIntegralPostprocessor::validParams();
  params.addClassDescription("Surface energy (beta/2)((Phat.n)|L|^2 - (Phat.L)(L.n)) that completes "
                             "AFMHomogeneousAsymSpinCurrentEnergy to the textbook Lifshitz invariant; pairs with "
                             "AFMHomogeneousAsymSpinCurrentSurface.");
  params.addRequiredCoupledVar("mag1_x", "The x component of the constrained 1st sublattice magnetization vector");
  params.addRequiredCoupledVar("mag1_y", "The y component of the constrained 1st sublattice magnetization vector");
  params.addRequiredCoupledVar("mag1_z", "The z component of the constrained 1st sublattice magnetization vector");
  params.addRequiredCoupledVar("mag2_x", "The x component of the constrained 2nd sublattice magnetization vector");
  params.addRequiredCoupledVar("mag2_y", "The y component of the constrained 2nd sublattice magnetization vector");
  params.addRequiredCoupledVar("mag2_z", "The z component of the constrained 2nd sublattice magnetization vector");
  params.addRequiredCoupledVar("polar_x", "The x component of the polarization");
  params.addRequiredCoupledVar("polar_y", "The y component of the polarization");
  params.addRequiredCoupledVar("polar_z", "The z component of the polarization");
  return params;
}

AFMHomogeneousAsymSpinCurrentSurfaceEnergy::AFMHomogeneousAsymSpinCurrentSurfaceEnergy(
    const InputParameters & parameters)
  : SideIntegralPostprocessor(parameters),
    _mag1_x(coupledValue("mag1_x")),
    _mag1_y(coupledValue("mag1_y")),
    _mag1_z(coupledValue("mag1_z")),
    _mag2_x(coupledValue("mag2_x")),
    _mag2_y(coupledValue("mag2_y")),
    _mag2_z(coupledValue("mag2_z")),
    _polar_x(coupledValue("polar_x")),
    _polar_y(coupledValue("polar_y")),
    _polar_z(coupledValue("polar_z")),
    _beta(getMaterialProperty<Real>("beta"))
{
}

Real
AFMHomogeneousAsymSpinCurrentSurfaceEnergy::computeQpIntegral()
{
  const RealVectorValue L(_mag1_x[_qp] - _mag2_x[_qp], _mag1_y[_qp] - _mag2_y[_qp], _mag1_z[_qp] - _mag2_z[_qp]);
  RealVectorValue f(_polar_x[_qp], _polar_y[_qp], _polar_z[_qp]);
  f /= f.norm();
  const RealVectorValue & n = _normals[_qp];
  return 0.5 * _beta[_qp] * ((f * n) * (L * L) - (f * L) * (L * n));
}
