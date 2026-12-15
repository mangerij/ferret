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

#include "AFMSublatticeDMInteractionTiltDerivative.h"

registerMooseObject("FerretApp", AFMSublatticeDMInteractionTiltDerivative);

InputParameters
AFMSublatticeDMInteractionTiltDerivative::validParams()
{
  InputParameters params = Kernel::validParams();
  params.addClassDescription("Residual contribution to the antiphase tilt equation from the sublattice DM interaction -8 D0 A.(m1 x m2) (DM back-action on A).");
  params.addRequiredParam<unsigned int>("component", "An integer corresponding to the direction in order parameter space this kernel acts in (e.g. for unrotated functionals 0 for q_x, 1 for q_y, 2 for q_z).");
  params.addRequiredCoupledVar("mag1_x", "The x component of the constrained 1st sublattice magnetization vector");
  params.addRequiredCoupledVar("mag1_y", "The y component of the constrained 1st sublattice magnetization vector");
  params.addRequiredCoupledVar("mag1_z", "The z component of the constrained 1st sublattice magnetization vector");
  params.addRequiredCoupledVar("mag2_x", "The x component of the constrained 2nd sublattice magnetization vector");
  params.addRequiredCoupledVar("mag2_y", "The y component of the constrained 2nd sublattice magnetization vector");
  params.addRequiredCoupledVar("mag2_z", "The z component of the constrained 2nd sublattice magnetization vector");
  return params;
}

AFMSublatticeDMInteractionTiltDerivative::AFMSublatticeDMInteractionTiltDerivative(const InputParameters & parameters)
  : Kernel(parameters),
    _component(getParam<unsigned int>("component")),
    _mag1_x_var(coupled("mag1_x")),
    _mag1_y_var(coupled("mag1_y")),
    _mag1_z_var(coupled("mag1_z")),
    _mag2_x_var(coupled("mag2_x")),
    _mag2_y_var(coupled("mag2_y")),
    _mag2_z_var(coupled("mag2_z")),
    _mag1_x(coupledValue("mag1_x")),
    _mag1_y(coupledValue("mag1_y")),
    _mag1_z(coupledValue("mag1_z")),
    _mag2_x(coupledValue("mag2_x")),
    _mag2_y(coupledValue("mag2_y")),
    _mag2_z(coupledValue("mag2_z")),
    _D0(getMaterialProperty<Real>("D0"))
{
  if (_component > 2)
    paramError("component", "must be 0, 1 or 2");
}

Real
AFMSublatticeDMInteractionTiltDerivative::computeQpResidual()
{
  const RealVectorValue m1(_mag1_x[_qp], _mag1_y[_qp], _mag1_z[_qp]);
  const RealVectorValue m2(_mag2_x[_qp], _mag2_y[_qp], _mag2_z[_qp]);
  return -8.0 * _D0[_qp] * m1.cross(m2)(_component) * _test[_i][_qp];
}

Real
AFMSublatticeDMInteractionTiltDerivative::computeQpJacobian()
{
  return 0.0;
}

//  d(m1 x m2)_k/dm1_j = eps_kjl m2_l,  d(m1 x m2)_k/dm2_l = eps_kjl m1_j
Real
AFMSublatticeDMInteractionTiltDerivative::computeQpOffDiagJacobian(unsigned int jvar)
{
  const RealVectorValue m1(_mag1_x[_qp], _mag1_y[_qp], _mag1_z[_qp]);
  const RealVectorValue m2(_mag2_x[_qp], _mag2_y[_qp], _mag2_z[_qp]);
  const unsigned int m1_vars[3] = {_mag1_x_var, _mag1_y_var, _mag1_z_var};
  const unsigned int m2_vars[3] = {_mag2_x_var, _mag2_y_var, _mag2_z_var};

  for (unsigned int j = 0; j < 3; ++j)
  {
    RealVectorValue e;
    e(j) = 1.0;
    if (jvar == m1_vars[j])
      return -8.0 * _D0[_qp] * e.cross(m2)(_component) * _phi[_j][_qp] * _test[_i][_qp];
    if (jvar == m2_vars[j])
      return -8.0 * _D0[_qp] * m1.cross(e)(_component) * _phi[_j][_qp] * _test[_i][_qp];
  }
  return 0.0;
}
