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

#include "AFMEasyPlaneAnisotropyPolarDerivative.h"
#include "libmesh/utility.h"

registerMooseObject("FerretApp", AFMEasyPlaneAnisotropyPolarDerivative);

InputParameters AFMEasyPlaneAnisotropyPolarDerivative::validParams()
{
  InputParameters params = Kernel::validParams();
  params.addClassDescription("Residual contribution to the polarization equation from the magnetic easy-plane anisotropy -K1 sum_s (m_s.Phat)^2 (magnetic back-action on P).");
  params.addRequiredParam<unsigned int>("component", "An integer corresponding to the direction in order parameter space this kernel acts in (e.g. for unrotated functionals 0 for q_x, 1 for q_y, 2 for q_z).");
  params.addRequiredCoupledVar("mag1_x", "The x component of the constrained 1st sublattice magnetization vector");
  params.addRequiredCoupledVar("mag1_y", "The y component of the constrained 1st sublattice magnetization vector");
  params.addRequiredCoupledVar("mag1_z", "The z component of the constrained 1st sublattice magnetization vector");
  params.addCoupledVar("mag2_x", 0.0, "The x component of the constrained 2nd sublattice magnetization vector");
  params.addCoupledVar("mag2_y", 0.0, "The y component of the constrained 2nd sublattice magnetization vector");
  params.addCoupledVar("mag2_z", 0.0, "The z component of the constrained 2nd sublattice magnetization vector");
  params.addRequiredCoupledVar("polar_x", "The x component of the polarization");
  params.addRequiredCoupledVar("polar_y", "The y component of the polarization");
  params.addRequiredCoupledVar("polar_z", "The z component of the polarization");
  return params;
}

AFMEasyPlaneAnisotropyPolarDerivative::AFMEasyPlaneAnisotropyPolarDerivative(const InputParameters & parameters)
  :Kernel(parameters),
   _component(getParam<unsigned int>("component")),
   _mag1_x_var(coupled("mag1_x")),
   _mag1_y_var(coupled("mag1_y")),
   _mag1_z_var(coupled("mag1_z")),
   _mag2_x_var(coupled("mag2_x")),
   _mag2_y_var(coupled("mag2_y")),
   _mag2_z_var(coupled("mag2_z")),
   _polar_x_var(coupled("polar_x")),
   _polar_y_var(coupled("polar_y")),
   _polar_z_var(coupled("polar_z")),
   _mag1_x(coupledValue("mag1_x")),
   _mag1_y(coupledValue("mag1_y")),
   _mag1_z(coupledValue("mag1_z")),
   _mag2_x(coupledValue("mag2_x")),
   _mag2_y(coupledValue("mag2_y")),
   _mag2_z(coupledValue("mag2_z")),
   _polar_x(coupledValue("polar_x")),
   _polar_y(coupledValue("polar_y")),
   _polar_z(coupledValue("polar_z")),
   _K1(getMaterialProperty<Real>("K1"))
{
}

//  dE/dP_k = (1/|P|) sum_i (delta_ik - Phat_i Phat_k) dE/dPhat_i,  dE/dPhat = -2 K1 sum_s (m_s.Phat) m_s
Real
AFMEasyPlaneAnisotropyPolarDerivative::computeQpResidual()
{
  RealVectorValue w(_polar_x[_qp], _polar_y[_qp], _polar_z[_qp]);
  const Real n = std::sqrt(w*w);
  RealVectorValue f = w/n;
  if (_component == 0)
  {
    return _test[_i][_qp] * ((2*_K1[_qp]*Utility::pow<3>(f(0))*Utility::pow<2>(_mag1_x[_qp]) + 2*_K1[_qp]*Utility::pow<3>(f(0))*Utility::pow<2>(_mag2_x[_qp]) + 4*_K1[_qp]*Utility::pow<2>(f(0))*f(1)*_mag1_x[_qp]*_mag1_y[_qp] + 4*_K1[_qp]*Utility::pow<2>(f(0))*f(1)*_mag2_x[_qp]*_mag2_y[_qp] + 4*_K1[_qp]*Utility::pow<2>(f(0))*f(2)*_mag1_x[_qp]*_mag1_z[_qp] + 4*_K1[_qp]*Utility::pow<2>(f(0))*f(2)*_mag2_x[_qp]*_mag2_z[_qp] + 2*_K1[_qp]*f(0)*Utility::pow<2>(f(1))*Utility::pow<2>(_mag1_y[_qp]) + 2*_K1[_qp]*f(0)*Utility::pow<2>(f(1))*Utility::pow<2>(_mag2_y[_qp]) + 4*_K1[_qp]*f(0)*f(1)*f(2)*_mag1_y[_qp]*_mag1_z[_qp] + 4*_K1[_qp]*f(0)*f(1)*f(2)*_mag2_y[_qp]*_mag2_z[_qp] + 2*_K1[_qp]*f(0)*Utility::pow<2>(f(2))*Utility::pow<2>(_mag1_z[_qp]) + 2*_K1[_qp]*f(0)*Utility::pow<2>(f(2))*Utility::pow<2>(_mag2_z[_qp]) - 2*_K1[_qp]*f(0)*Utility::pow<2>(_mag1_x[_qp]) - 2*_K1[_qp]*f(0)*Utility::pow<2>(_mag2_x[_qp]) - 2*_K1[_qp]*f(1)*_mag1_x[_qp]*_mag1_y[_qp] - 2*_K1[_qp]*f(1)*_mag2_x[_qp]*_mag2_y[_qp] - 2*_K1[_qp]*f(2)*_mag1_x[_qp]*_mag1_z[_qp] - 2*_K1[_qp]*f(2)*_mag2_x[_qp]*_mag2_z[_qp])/n);
  }
  else if (_component == 1)
  {
    return _test[_i][_qp] * ((2*_K1[_qp]*Utility::pow<2>(f(0))*f(1)*Utility::pow<2>(_mag1_x[_qp]) + 2*_K1[_qp]*Utility::pow<2>(f(0))*f(1)*Utility::pow<2>(_mag2_x[_qp]) + 4*_K1[_qp]*f(0)*Utility::pow<2>(f(1))*_mag1_x[_qp]*_mag1_y[_qp] + 4*_K1[_qp]*f(0)*Utility::pow<2>(f(1))*_mag2_x[_qp]*_mag2_y[_qp] + 4*_K1[_qp]*f(0)*f(1)*f(2)*_mag1_x[_qp]*_mag1_z[_qp] + 4*_K1[_qp]*f(0)*f(1)*f(2)*_mag2_x[_qp]*_mag2_z[_qp] - 2*_K1[_qp]*f(0)*_mag1_x[_qp]*_mag1_y[_qp] - 2*_K1[_qp]*f(0)*_mag2_x[_qp]*_mag2_y[_qp] + 2*_K1[_qp]*Utility::pow<3>(f(1))*Utility::pow<2>(_mag1_y[_qp]) + 2*_K1[_qp]*Utility::pow<3>(f(1))*Utility::pow<2>(_mag2_y[_qp]) + 4*_K1[_qp]*Utility::pow<2>(f(1))*f(2)*_mag1_y[_qp]*_mag1_z[_qp] + 4*_K1[_qp]*Utility::pow<2>(f(1))*f(2)*_mag2_y[_qp]*_mag2_z[_qp] + 2*_K1[_qp]*f(1)*Utility::pow<2>(f(2))*Utility::pow<2>(_mag1_z[_qp]) + 2*_K1[_qp]*f(1)*Utility::pow<2>(f(2))*Utility::pow<2>(_mag2_z[_qp]) - 2*_K1[_qp]*f(1)*Utility::pow<2>(_mag1_y[_qp]) - 2*_K1[_qp]*f(1)*Utility::pow<2>(_mag2_y[_qp]) - 2*_K1[_qp]*f(2)*_mag1_y[_qp]*_mag1_z[_qp] - 2*_K1[_qp]*f(2)*_mag2_y[_qp]*_mag2_z[_qp])/n);
  }
  else if (_component == 2)
  {
    return _test[_i][_qp] * ((2*_K1[_qp]*Utility::pow<2>(f(0))*f(2)*Utility::pow<2>(_mag1_x[_qp]) + 2*_K1[_qp]*Utility::pow<2>(f(0))*f(2)*Utility::pow<2>(_mag2_x[_qp]) + 4*_K1[_qp]*f(0)*f(1)*f(2)*_mag1_x[_qp]*_mag1_y[_qp] + 4*_K1[_qp]*f(0)*f(1)*f(2)*_mag2_x[_qp]*_mag2_y[_qp] + 4*_K1[_qp]*f(0)*Utility::pow<2>(f(2))*_mag1_x[_qp]*_mag1_z[_qp] + 4*_K1[_qp]*f(0)*Utility::pow<2>(f(2))*_mag2_x[_qp]*_mag2_z[_qp] - 2*_K1[_qp]*f(0)*_mag1_x[_qp]*_mag1_z[_qp] - 2*_K1[_qp]*f(0)*_mag2_x[_qp]*_mag2_z[_qp] + 2*_K1[_qp]*Utility::pow<2>(f(1))*f(2)*Utility::pow<2>(_mag1_y[_qp]) + 2*_K1[_qp]*Utility::pow<2>(f(1))*f(2)*Utility::pow<2>(_mag2_y[_qp]) + 4*_K1[_qp]*f(1)*Utility::pow<2>(f(2))*_mag1_y[_qp]*_mag1_z[_qp] + 4*_K1[_qp]*f(1)*Utility::pow<2>(f(2))*_mag2_y[_qp]*_mag2_z[_qp] - 2*_K1[_qp]*f(1)*_mag1_y[_qp]*_mag1_z[_qp] - 2*_K1[_qp]*f(1)*_mag2_y[_qp]*_mag2_z[_qp] + 2*_K1[_qp]*Utility::pow<3>(f(2))*Utility::pow<2>(_mag1_z[_qp]) + 2*_K1[_qp]*Utility::pow<3>(f(2))*Utility::pow<2>(_mag2_z[_qp]) - 2*_K1[_qp]*f(2)*Utility::pow<2>(_mag1_z[_qp]) - 2*_K1[_qp]*f(2)*Utility::pow<2>(_mag2_z[_qp]))/n);
  }
  else
    return 0.0;
}

Real
AFMEasyPlaneAnisotropyPolarDerivative::computeQpJacobian()
{
  RealVectorValue w(_polar_x[_qp], _polar_y[_qp], _polar_z[_qp]);
  const Real n = std::sqrt(w*w);
  RealVectorValue f = w/n;
  if (_component == 0)
  {
    return _test[_i][_qp] * _phi[_j][_qp] * ((-8*_K1[_qp]*Utility::pow<4>(f(0))*Utility::pow<2>(_mag1_x[_qp]) - 8*_K1[_qp]*Utility::pow<4>(f(0))*Utility::pow<2>(_mag2_x[_qp]) - 16*_K1[_qp]*Utility::pow<3>(f(0))*f(1)*_mag1_x[_qp]*_mag1_y[_qp] - 16*_K1[_qp]*Utility::pow<3>(f(0))*f(1)*_mag2_x[_qp]*_mag2_y[_qp] - 16*_K1[_qp]*Utility::pow<3>(f(0))*f(2)*_mag1_x[_qp]*_mag1_z[_qp] - 16*_K1[_qp]*Utility::pow<3>(f(0))*f(2)*_mag2_x[_qp]*_mag2_z[_qp] - 8*_K1[_qp]*Utility::pow<2>(f(0))*Utility::pow<2>(f(1))*Utility::pow<2>(_mag1_y[_qp]) - 8*_K1[_qp]*Utility::pow<2>(f(0))*Utility::pow<2>(f(1))*Utility::pow<2>(_mag2_y[_qp]) - 16*_K1[_qp]*Utility::pow<2>(f(0))*f(1)*f(2)*_mag1_y[_qp]*_mag1_z[_qp] - 16*_K1[_qp]*Utility::pow<2>(f(0))*f(1)*f(2)*_mag2_y[_qp]*_mag2_z[_qp] - 8*_K1[_qp]*Utility::pow<2>(f(0))*Utility::pow<2>(f(2))*Utility::pow<2>(_mag1_z[_qp]) - 8*_K1[_qp]*Utility::pow<2>(f(0))*Utility::pow<2>(f(2))*Utility::pow<2>(_mag2_z[_qp]) + 10*_K1[_qp]*Utility::pow<2>(f(0))*Utility::pow<2>(_mag1_x[_qp]) + 10*_K1[_qp]*Utility::pow<2>(f(0))*Utility::pow<2>(_mag2_x[_qp]) + 12*_K1[_qp]*f(0)*f(1)*_mag1_x[_qp]*_mag1_y[_qp] + 12*_K1[_qp]*f(0)*f(1)*_mag2_x[_qp]*_mag2_y[_qp] + 12*_K1[_qp]*f(0)*f(2)*_mag1_x[_qp]*_mag1_z[_qp] + 12*_K1[_qp]*f(0)*f(2)*_mag2_x[_qp]*_mag2_z[_qp] + 2*_K1[_qp]*Utility::pow<2>(f(1))*Utility::pow<2>(_mag1_y[_qp]) + 2*_K1[_qp]*Utility::pow<2>(f(1))*Utility::pow<2>(_mag2_y[_qp]) + 4*_K1[_qp]*f(1)*f(2)*_mag1_y[_qp]*_mag1_z[_qp] + 4*_K1[_qp]*f(1)*f(2)*_mag2_y[_qp]*_mag2_z[_qp] + 2*_K1[_qp]*Utility::pow<2>(f(2))*Utility::pow<2>(_mag1_z[_qp]) + 2*_K1[_qp]*Utility::pow<2>(f(2))*Utility::pow<2>(_mag2_z[_qp]) - 2*_K1[_qp]*Utility::pow<2>(_mag1_x[_qp]) - 2*_K1[_qp]*Utility::pow<2>(_mag2_x[_qp]))/Utility::pow<2>(n));
  }
  else if (_component == 1)
  {
    return _test[_i][_qp] * _phi[_j][_qp] * ((-8*_K1[_qp]*Utility::pow<2>(f(0))*Utility::pow<2>(f(1))*Utility::pow<2>(_mag1_x[_qp]) - 8*_K1[_qp]*Utility::pow<2>(f(0))*Utility::pow<2>(f(1))*Utility::pow<2>(_mag2_x[_qp]) + 2*_K1[_qp]*Utility::pow<2>(f(0))*Utility::pow<2>(_mag1_x[_qp]) + 2*_K1[_qp]*Utility::pow<2>(f(0))*Utility::pow<2>(_mag2_x[_qp]) - 16*_K1[_qp]*f(0)*Utility::pow<3>(f(1))*_mag1_x[_qp]*_mag1_y[_qp] - 16*_K1[_qp]*f(0)*Utility::pow<3>(f(1))*_mag2_x[_qp]*_mag2_y[_qp] - 16*_K1[_qp]*f(0)*Utility::pow<2>(f(1))*f(2)*_mag1_x[_qp]*_mag1_z[_qp] - 16*_K1[_qp]*f(0)*Utility::pow<2>(f(1))*f(2)*_mag2_x[_qp]*_mag2_z[_qp] + 12*_K1[_qp]*f(0)*f(1)*_mag1_x[_qp]*_mag1_y[_qp] + 12*_K1[_qp]*f(0)*f(1)*_mag2_x[_qp]*_mag2_y[_qp] + 4*_K1[_qp]*f(0)*f(2)*_mag1_x[_qp]*_mag1_z[_qp] + 4*_K1[_qp]*f(0)*f(2)*_mag2_x[_qp]*_mag2_z[_qp] - 8*_K1[_qp]*Utility::pow<4>(f(1))*Utility::pow<2>(_mag1_y[_qp]) - 8*_K1[_qp]*Utility::pow<4>(f(1))*Utility::pow<2>(_mag2_y[_qp]) - 16*_K1[_qp]*Utility::pow<3>(f(1))*f(2)*_mag1_y[_qp]*_mag1_z[_qp] - 16*_K1[_qp]*Utility::pow<3>(f(1))*f(2)*_mag2_y[_qp]*_mag2_z[_qp] - 8*_K1[_qp]*Utility::pow<2>(f(1))*Utility::pow<2>(f(2))*Utility::pow<2>(_mag1_z[_qp]) - 8*_K1[_qp]*Utility::pow<2>(f(1))*Utility::pow<2>(f(2))*Utility::pow<2>(_mag2_z[_qp]) + 10*_K1[_qp]*Utility::pow<2>(f(1))*Utility::pow<2>(_mag1_y[_qp]) + 10*_K1[_qp]*Utility::pow<2>(f(1))*Utility::pow<2>(_mag2_y[_qp]) + 12*_K1[_qp]*f(1)*f(2)*_mag1_y[_qp]*_mag1_z[_qp] + 12*_K1[_qp]*f(1)*f(2)*_mag2_y[_qp]*_mag2_z[_qp] + 2*_K1[_qp]*Utility::pow<2>(f(2))*Utility::pow<2>(_mag1_z[_qp]) + 2*_K1[_qp]*Utility::pow<2>(f(2))*Utility::pow<2>(_mag2_z[_qp]) - 2*_K1[_qp]*Utility::pow<2>(_mag1_y[_qp]) - 2*_K1[_qp]*Utility::pow<2>(_mag2_y[_qp]))/Utility::pow<2>(n));
  }
  else if (_component == 2)
  {
    return _test[_i][_qp] * _phi[_j][_qp] * ((-8*_K1[_qp]*Utility::pow<2>(f(0))*Utility::pow<2>(f(2))*Utility::pow<2>(_mag1_x[_qp]) - 8*_K1[_qp]*Utility::pow<2>(f(0))*Utility::pow<2>(f(2))*Utility::pow<2>(_mag2_x[_qp]) + 2*_K1[_qp]*Utility::pow<2>(f(0))*Utility::pow<2>(_mag1_x[_qp]) + 2*_K1[_qp]*Utility::pow<2>(f(0))*Utility::pow<2>(_mag2_x[_qp]) - 16*_K1[_qp]*f(0)*f(1)*Utility::pow<2>(f(2))*_mag1_x[_qp]*_mag1_y[_qp] - 16*_K1[_qp]*f(0)*f(1)*Utility::pow<2>(f(2))*_mag2_x[_qp]*_mag2_y[_qp] + 4*_K1[_qp]*f(0)*f(1)*_mag1_x[_qp]*_mag1_y[_qp] + 4*_K1[_qp]*f(0)*f(1)*_mag2_x[_qp]*_mag2_y[_qp] - 16*_K1[_qp]*f(0)*Utility::pow<3>(f(2))*_mag1_x[_qp]*_mag1_z[_qp] - 16*_K1[_qp]*f(0)*Utility::pow<3>(f(2))*_mag2_x[_qp]*_mag2_z[_qp] + 12*_K1[_qp]*f(0)*f(2)*_mag1_x[_qp]*_mag1_z[_qp] + 12*_K1[_qp]*f(0)*f(2)*_mag2_x[_qp]*_mag2_z[_qp] - 8*_K1[_qp]*Utility::pow<2>(f(1))*Utility::pow<2>(f(2))*Utility::pow<2>(_mag1_y[_qp]) - 8*_K1[_qp]*Utility::pow<2>(f(1))*Utility::pow<2>(f(2))*Utility::pow<2>(_mag2_y[_qp]) + 2*_K1[_qp]*Utility::pow<2>(f(1))*Utility::pow<2>(_mag1_y[_qp]) + 2*_K1[_qp]*Utility::pow<2>(f(1))*Utility::pow<2>(_mag2_y[_qp]) - 16*_K1[_qp]*f(1)*Utility::pow<3>(f(2))*_mag1_y[_qp]*_mag1_z[_qp] - 16*_K1[_qp]*f(1)*Utility::pow<3>(f(2))*_mag2_y[_qp]*_mag2_z[_qp] + 12*_K1[_qp]*f(1)*f(2)*_mag1_y[_qp]*_mag1_z[_qp] + 12*_K1[_qp]*f(1)*f(2)*_mag2_y[_qp]*_mag2_z[_qp] - 8*_K1[_qp]*Utility::pow<4>(f(2))*Utility::pow<2>(_mag1_z[_qp]) - 8*_K1[_qp]*Utility::pow<4>(f(2))*Utility::pow<2>(_mag2_z[_qp]) + 10*_K1[_qp]*Utility::pow<2>(f(2))*Utility::pow<2>(_mag1_z[_qp]) + 10*_K1[_qp]*Utility::pow<2>(f(2))*Utility::pow<2>(_mag2_z[_qp]) - 2*_K1[_qp]*Utility::pow<2>(_mag1_z[_qp]) - 2*_K1[_qp]*Utility::pow<2>(_mag2_z[_qp]))/Utility::pow<2>(n));
  }
  else
    return 0.0;
}

Real
AFMEasyPlaneAnisotropyPolarDerivative::computeQpOffDiagJacobian(unsigned int jvar)
{
  RealVectorValue w(_polar_x[_qp], _polar_y[_qp], _polar_z[_qp]);
  const Real n = std::sqrt(w*w);
  RealVectorValue f = w/n;
  if (_component == 0)
  {
    if (jvar == _polar_y_var)
    {
      return _test[_i][_qp] * _phi[_j][_qp] * ((-8*_K1[_qp]*Utility::pow<3>(f(0))*f(1)*Utility::pow<2>(_mag1_x[_qp]) - 8*_K1[_qp]*Utility::pow<3>(f(0))*f(1)*Utility::pow<2>(_mag2_x[_qp]) - 16*_K1[_qp]*Utility::pow<2>(f(0))*Utility::pow<2>(f(1))*_mag1_x[_qp]*_mag1_y[_qp] - 16*_K1[_qp]*Utility::pow<2>(f(0))*Utility::pow<2>(f(1))*_mag2_x[_qp]*_mag2_y[_qp] - 16*_K1[_qp]*Utility::pow<2>(f(0))*f(1)*f(2)*_mag1_x[_qp]*_mag1_z[_qp] - 16*_K1[_qp]*Utility::pow<2>(f(0))*f(1)*f(2)*_mag2_x[_qp]*_mag2_z[_qp] + 4*_K1[_qp]*Utility::pow<2>(f(0))*_mag1_x[_qp]*_mag1_y[_qp] + 4*_K1[_qp]*Utility::pow<2>(f(0))*_mag2_x[_qp]*_mag2_y[_qp] - 8*_K1[_qp]*f(0)*Utility::pow<3>(f(1))*Utility::pow<2>(_mag1_y[_qp]) - 8*_K1[_qp]*f(0)*Utility::pow<3>(f(1))*Utility::pow<2>(_mag2_y[_qp]) - 16*_K1[_qp]*f(0)*Utility::pow<2>(f(1))*f(2)*_mag1_y[_qp]*_mag1_z[_qp] - 16*_K1[_qp]*f(0)*Utility::pow<2>(f(1))*f(2)*_mag2_y[_qp]*_mag2_z[_qp] - 8*_K1[_qp]*f(0)*f(1)*Utility::pow<2>(f(2))*Utility::pow<2>(_mag1_z[_qp]) - 8*_K1[_qp]*f(0)*f(1)*Utility::pow<2>(f(2))*Utility::pow<2>(_mag2_z[_qp]) + 4*_K1[_qp]*f(0)*f(1)*Utility::pow<2>(_mag1_x[_qp]) + 4*_K1[_qp]*f(0)*f(1)*Utility::pow<2>(_mag1_y[_qp]) + 4*_K1[_qp]*f(0)*f(1)*Utility::pow<2>(_mag2_x[_qp]) + 4*_K1[_qp]*f(0)*f(1)*Utility::pow<2>(_mag2_y[_qp]) + 4*_K1[_qp]*f(0)*f(2)*_mag1_y[_qp]*_mag1_z[_qp] + 4*_K1[_qp]*f(0)*f(2)*_mag2_y[_qp]*_mag2_z[_qp] + 4*_K1[_qp]*Utility::pow<2>(f(1))*_mag1_x[_qp]*_mag1_y[_qp] + 4*_K1[_qp]*Utility::pow<2>(f(1))*_mag2_x[_qp]*_mag2_y[_qp] + 4*_K1[_qp]*f(1)*f(2)*_mag1_x[_qp]*_mag1_z[_qp] + 4*_K1[_qp]*f(1)*f(2)*_mag2_x[_qp]*_mag2_z[_qp] - 2*_K1[_qp]*_mag1_x[_qp]*_mag1_y[_qp] - 2*_K1[_qp]*_mag2_x[_qp]*_mag2_y[_qp])/Utility::pow<2>(n));
    }
    if (jvar == _polar_z_var)
    {
      return _test[_i][_qp] * _phi[_j][_qp] * ((-8*_K1[_qp]*Utility::pow<3>(f(0))*f(2)*Utility::pow<2>(_mag1_x[_qp]) - 8*_K1[_qp]*Utility::pow<3>(f(0))*f(2)*Utility::pow<2>(_mag2_x[_qp]) - 16*_K1[_qp]*Utility::pow<2>(f(0))*f(1)*f(2)*_mag1_x[_qp]*_mag1_y[_qp] - 16*_K1[_qp]*Utility::pow<2>(f(0))*f(1)*f(2)*_mag2_x[_qp]*_mag2_y[_qp] - 16*_K1[_qp]*Utility::pow<2>(f(0))*Utility::pow<2>(f(2))*_mag1_x[_qp]*_mag1_z[_qp] - 16*_K1[_qp]*Utility::pow<2>(f(0))*Utility::pow<2>(f(2))*_mag2_x[_qp]*_mag2_z[_qp] + 4*_K1[_qp]*Utility::pow<2>(f(0))*_mag1_x[_qp]*_mag1_z[_qp] + 4*_K1[_qp]*Utility::pow<2>(f(0))*_mag2_x[_qp]*_mag2_z[_qp] - 8*_K1[_qp]*f(0)*Utility::pow<2>(f(1))*f(2)*Utility::pow<2>(_mag1_y[_qp]) - 8*_K1[_qp]*f(0)*Utility::pow<2>(f(1))*f(2)*Utility::pow<2>(_mag2_y[_qp]) - 16*_K1[_qp]*f(0)*f(1)*Utility::pow<2>(f(2))*_mag1_y[_qp]*_mag1_z[_qp] - 16*_K1[_qp]*f(0)*f(1)*Utility::pow<2>(f(2))*_mag2_y[_qp]*_mag2_z[_qp] + 4*_K1[_qp]*f(0)*f(1)*_mag1_y[_qp]*_mag1_z[_qp] + 4*_K1[_qp]*f(0)*f(1)*_mag2_y[_qp]*_mag2_z[_qp] - 8*_K1[_qp]*f(0)*Utility::pow<3>(f(2))*Utility::pow<2>(_mag1_z[_qp]) - 8*_K1[_qp]*f(0)*Utility::pow<3>(f(2))*Utility::pow<2>(_mag2_z[_qp]) + 4*_K1[_qp]*f(0)*f(2)*Utility::pow<2>(_mag1_x[_qp]) + 4*_K1[_qp]*f(0)*f(2)*Utility::pow<2>(_mag1_z[_qp]) + 4*_K1[_qp]*f(0)*f(2)*Utility::pow<2>(_mag2_x[_qp]) + 4*_K1[_qp]*f(0)*f(2)*Utility::pow<2>(_mag2_z[_qp]) + 4*_K1[_qp]*f(1)*f(2)*_mag1_x[_qp]*_mag1_y[_qp] + 4*_K1[_qp]*f(1)*f(2)*_mag2_x[_qp]*_mag2_y[_qp] + 4*_K1[_qp]*Utility::pow<2>(f(2))*_mag1_x[_qp]*_mag1_z[_qp] + 4*_K1[_qp]*Utility::pow<2>(f(2))*_mag2_x[_qp]*_mag2_z[_qp] - 2*_K1[_qp]*_mag1_x[_qp]*_mag1_z[_qp] - 2*_K1[_qp]*_mag2_x[_qp]*_mag2_z[_qp])/Utility::pow<2>(n));
    }
    if (jvar == _mag1_x_var)
    {
      return _test[_i][_qp] * (_phi[_j][_qp] * ((4*_K1[_qp]*Utility::pow<3>(f(0))*_mag1_x[_qp] + 4*_K1[_qp]*Utility::pow<2>(f(0))*f(1)*_mag1_y[_qp] + 4*_K1[_qp]*Utility::pow<2>(f(0))*f(2)*_mag1_z[_qp] - 4*_K1[_qp]*f(0)*_mag1_x[_qp] - 2*_K1[_qp]*f(1)*_mag1_y[_qp] - 2*_K1[_qp]*f(2)*_mag1_z[_qp])/n));
    }
    if (jvar == _mag1_y_var)
    {
      return _test[_i][_qp] * (_phi[_j][_qp] * ((4*_K1[_qp]*Utility::pow<2>(f(0))*f(1)*_mag1_x[_qp] + 4*_K1[_qp]*f(0)*Utility::pow<2>(f(1))*_mag1_y[_qp] + 4*_K1[_qp]*f(0)*f(1)*f(2)*_mag1_z[_qp] - 2*_K1[_qp]*f(1)*_mag1_x[_qp])/n));
    }
    if (jvar == _mag1_z_var)
    {
      return _test[_i][_qp] * (_phi[_j][_qp] * ((4*_K1[_qp]*Utility::pow<2>(f(0))*f(2)*_mag1_x[_qp] + 4*_K1[_qp]*f(0)*f(1)*f(2)*_mag1_y[_qp] + 4*_K1[_qp]*f(0)*Utility::pow<2>(f(2))*_mag1_z[_qp] - 2*_K1[_qp]*f(2)*_mag1_x[_qp])/n));
    }
    if (jvar == _mag2_x_var)
    {
      return _test[_i][_qp] * (_phi[_j][_qp] * ((4*_K1[_qp]*Utility::pow<3>(f(0))*_mag2_x[_qp] + 4*_K1[_qp]*Utility::pow<2>(f(0))*f(1)*_mag2_y[_qp] + 4*_K1[_qp]*Utility::pow<2>(f(0))*f(2)*_mag2_z[_qp] - 4*_K1[_qp]*f(0)*_mag2_x[_qp] - 2*_K1[_qp]*f(1)*_mag2_y[_qp] - 2*_K1[_qp]*f(2)*_mag2_z[_qp])/n));
    }
    if (jvar == _mag2_y_var)
    {
      return _test[_i][_qp] * (_phi[_j][_qp] * ((4*_K1[_qp]*Utility::pow<2>(f(0))*f(1)*_mag2_x[_qp] + 4*_K1[_qp]*f(0)*Utility::pow<2>(f(1))*_mag2_y[_qp] + 4*_K1[_qp]*f(0)*f(1)*f(2)*_mag2_z[_qp] - 2*_K1[_qp]*f(1)*_mag2_x[_qp])/n));
    }
    if (jvar == _mag2_z_var)
    {
      return _test[_i][_qp] * (_phi[_j][_qp] * ((4*_K1[_qp]*Utility::pow<2>(f(0))*f(2)*_mag2_x[_qp] + 4*_K1[_qp]*f(0)*f(1)*f(2)*_mag2_y[_qp] + 4*_K1[_qp]*f(0)*Utility::pow<2>(f(2))*_mag2_z[_qp] - 2*_K1[_qp]*f(2)*_mag2_x[_qp])/n));
    }
    else
      return 0.0;
  }
  else if (_component == 1)
  {
    if (jvar == _polar_x_var)
    {
      return _test[_i][_qp] * _phi[_j][_qp] * ((-8*_K1[_qp]*Utility::pow<3>(f(0))*f(1)*Utility::pow<2>(_mag1_x[_qp]) - 8*_K1[_qp]*Utility::pow<3>(f(0))*f(1)*Utility::pow<2>(_mag2_x[_qp]) - 16*_K1[_qp]*Utility::pow<2>(f(0))*Utility::pow<2>(f(1))*_mag1_x[_qp]*_mag1_y[_qp] - 16*_K1[_qp]*Utility::pow<2>(f(0))*Utility::pow<2>(f(1))*_mag2_x[_qp]*_mag2_y[_qp] - 16*_K1[_qp]*Utility::pow<2>(f(0))*f(1)*f(2)*_mag1_x[_qp]*_mag1_z[_qp] - 16*_K1[_qp]*Utility::pow<2>(f(0))*f(1)*f(2)*_mag2_x[_qp]*_mag2_z[_qp] + 4*_K1[_qp]*Utility::pow<2>(f(0))*_mag1_x[_qp]*_mag1_y[_qp] + 4*_K1[_qp]*Utility::pow<2>(f(0))*_mag2_x[_qp]*_mag2_y[_qp] - 8*_K1[_qp]*f(0)*Utility::pow<3>(f(1))*Utility::pow<2>(_mag1_y[_qp]) - 8*_K1[_qp]*f(0)*Utility::pow<3>(f(1))*Utility::pow<2>(_mag2_y[_qp]) - 16*_K1[_qp]*f(0)*Utility::pow<2>(f(1))*f(2)*_mag1_y[_qp]*_mag1_z[_qp] - 16*_K1[_qp]*f(0)*Utility::pow<2>(f(1))*f(2)*_mag2_y[_qp]*_mag2_z[_qp] - 8*_K1[_qp]*f(0)*f(1)*Utility::pow<2>(f(2))*Utility::pow<2>(_mag1_z[_qp]) - 8*_K1[_qp]*f(0)*f(1)*Utility::pow<2>(f(2))*Utility::pow<2>(_mag2_z[_qp]) + 4*_K1[_qp]*f(0)*f(1)*Utility::pow<2>(_mag1_x[_qp]) + 4*_K1[_qp]*f(0)*f(1)*Utility::pow<2>(_mag1_y[_qp]) + 4*_K1[_qp]*f(0)*f(1)*Utility::pow<2>(_mag2_x[_qp]) + 4*_K1[_qp]*f(0)*f(1)*Utility::pow<2>(_mag2_y[_qp]) + 4*_K1[_qp]*f(0)*f(2)*_mag1_y[_qp]*_mag1_z[_qp] + 4*_K1[_qp]*f(0)*f(2)*_mag2_y[_qp]*_mag2_z[_qp] + 4*_K1[_qp]*Utility::pow<2>(f(1))*_mag1_x[_qp]*_mag1_y[_qp] + 4*_K1[_qp]*Utility::pow<2>(f(1))*_mag2_x[_qp]*_mag2_y[_qp] + 4*_K1[_qp]*f(1)*f(2)*_mag1_x[_qp]*_mag1_z[_qp] + 4*_K1[_qp]*f(1)*f(2)*_mag2_x[_qp]*_mag2_z[_qp] - 2*_K1[_qp]*_mag1_x[_qp]*_mag1_y[_qp] - 2*_K1[_qp]*_mag2_x[_qp]*_mag2_y[_qp])/Utility::pow<2>(n));
    }
    if (jvar == _polar_z_var)
    {
      return _test[_i][_qp] * _phi[_j][_qp] * ((-8*_K1[_qp]*Utility::pow<2>(f(0))*f(1)*f(2)*Utility::pow<2>(_mag1_x[_qp]) - 8*_K1[_qp]*Utility::pow<2>(f(0))*f(1)*f(2)*Utility::pow<2>(_mag2_x[_qp]) - 16*_K1[_qp]*f(0)*Utility::pow<2>(f(1))*f(2)*_mag1_x[_qp]*_mag1_y[_qp] - 16*_K1[_qp]*f(0)*Utility::pow<2>(f(1))*f(2)*_mag2_x[_qp]*_mag2_y[_qp] - 16*_K1[_qp]*f(0)*f(1)*Utility::pow<2>(f(2))*_mag1_x[_qp]*_mag1_z[_qp] - 16*_K1[_qp]*f(0)*f(1)*Utility::pow<2>(f(2))*_mag2_x[_qp]*_mag2_z[_qp] + 4*_K1[_qp]*f(0)*f(1)*_mag1_x[_qp]*_mag1_z[_qp] + 4*_K1[_qp]*f(0)*f(1)*_mag2_x[_qp]*_mag2_z[_qp] + 4*_K1[_qp]*f(0)*f(2)*_mag1_x[_qp]*_mag1_y[_qp] + 4*_K1[_qp]*f(0)*f(2)*_mag2_x[_qp]*_mag2_y[_qp] - 8*_K1[_qp]*Utility::pow<3>(f(1))*f(2)*Utility::pow<2>(_mag1_y[_qp]) - 8*_K1[_qp]*Utility::pow<3>(f(1))*f(2)*Utility::pow<2>(_mag2_y[_qp]) - 16*_K1[_qp]*Utility::pow<2>(f(1))*Utility::pow<2>(f(2))*_mag1_y[_qp]*_mag1_z[_qp] - 16*_K1[_qp]*Utility::pow<2>(f(1))*Utility::pow<2>(f(2))*_mag2_y[_qp]*_mag2_z[_qp] + 4*_K1[_qp]*Utility::pow<2>(f(1))*_mag1_y[_qp]*_mag1_z[_qp] + 4*_K1[_qp]*Utility::pow<2>(f(1))*_mag2_y[_qp]*_mag2_z[_qp] - 8*_K1[_qp]*f(1)*Utility::pow<3>(f(2))*Utility::pow<2>(_mag1_z[_qp]) - 8*_K1[_qp]*f(1)*Utility::pow<3>(f(2))*Utility::pow<2>(_mag2_z[_qp]) + 4*_K1[_qp]*f(1)*f(2)*Utility::pow<2>(_mag1_y[_qp]) + 4*_K1[_qp]*f(1)*f(2)*Utility::pow<2>(_mag1_z[_qp]) + 4*_K1[_qp]*f(1)*f(2)*Utility::pow<2>(_mag2_y[_qp]) + 4*_K1[_qp]*f(1)*f(2)*Utility::pow<2>(_mag2_z[_qp]) + 4*_K1[_qp]*Utility::pow<2>(f(2))*_mag1_y[_qp]*_mag1_z[_qp] + 4*_K1[_qp]*Utility::pow<2>(f(2))*_mag2_y[_qp]*_mag2_z[_qp] - 2*_K1[_qp]*_mag1_y[_qp]*_mag1_z[_qp] - 2*_K1[_qp]*_mag2_y[_qp]*_mag2_z[_qp])/Utility::pow<2>(n));
    }
    if (jvar == _mag1_x_var)
    {
      return _test[_i][_qp] * (_phi[_j][_qp] * ((4*_K1[_qp]*Utility::pow<2>(f(0))*f(1)*_mag1_x[_qp] + 4*_K1[_qp]*f(0)*Utility::pow<2>(f(1))*_mag1_y[_qp] + 4*_K1[_qp]*f(0)*f(1)*f(2)*_mag1_z[_qp] - 2*_K1[_qp]*f(0)*_mag1_y[_qp])/n));
    }
    if (jvar == _mag1_y_var)
    {
      return _test[_i][_qp] * (_phi[_j][_qp] * ((4*_K1[_qp]*f(0)*Utility::pow<2>(f(1))*_mag1_x[_qp] - 2*_K1[_qp]*f(0)*_mag1_x[_qp] + 4*_K1[_qp]*Utility::pow<3>(f(1))*_mag1_y[_qp] + 4*_K1[_qp]*Utility::pow<2>(f(1))*f(2)*_mag1_z[_qp] - 4*_K1[_qp]*f(1)*_mag1_y[_qp] - 2*_K1[_qp]*f(2)*_mag1_z[_qp])/n));
    }
    if (jvar == _mag1_z_var)
    {
      return _test[_i][_qp] * (_phi[_j][_qp] * ((4*_K1[_qp]*f(0)*f(1)*f(2)*_mag1_x[_qp] + 4*_K1[_qp]*Utility::pow<2>(f(1))*f(2)*_mag1_y[_qp] + 4*_K1[_qp]*f(1)*Utility::pow<2>(f(2))*_mag1_z[_qp] - 2*_K1[_qp]*f(2)*_mag1_y[_qp])/n));
    }
    if (jvar == _mag2_x_var)
    {
      return _test[_i][_qp] * (_phi[_j][_qp] * ((4*_K1[_qp]*Utility::pow<2>(f(0))*f(1)*_mag2_x[_qp] + 4*_K1[_qp]*f(0)*Utility::pow<2>(f(1))*_mag2_y[_qp] + 4*_K1[_qp]*f(0)*f(1)*f(2)*_mag2_z[_qp] - 2*_K1[_qp]*f(0)*_mag2_y[_qp])/n));
    }
    if (jvar == _mag2_y_var)
    {
      return _test[_i][_qp] * (_phi[_j][_qp] * ((4*_K1[_qp]*f(0)*Utility::pow<2>(f(1))*_mag2_x[_qp] - 2*_K1[_qp]*f(0)*_mag2_x[_qp] + 4*_K1[_qp]*Utility::pow<3>(f(1))*_mag2_y[_qp] + 4*_K1[_qp]*Utility::pow<2>(f(1))*f(2)*_mag2_z[_qp] - 4*_K1[_qp]*f(1)*_mag2_y[_qp] - 2*_K1[_qp]*f(2)*_mag2_z[_qp])/n));
    }
    if (jvar == _mag2_z_var)
    {
      return _test[_i][_qp] * (_phi[_j][_qp] * ((4*_K1[_qp]*f(0)*f(1)*f(2)*_mag2_x[_qp] + 4*_K1[_qp]*Utility::pow<2>(f(1))*f(2)*_mag2_y[_qp] + 4*_K1[_qp]*f(1)*Utility::pow<2>(f(2))*_mag2_z[_qp] - 2*_K1[_qp]*f(2)*_mag2_y[_qp])/n));
    }
    else
      return 0.0;
  }
  else if (_component == 2)
  {
    if (jvar == _polar_x_var)
    {
      return _test[_i][_qp] * _phi[_j][_qp] * ((-8*_K1[_qp]*Utility::pow<3>(f(0))*f(2)*Utility::pow<2>(_mag1_x[_qp]) - 8*_K1[_qp]*Utility::pow<3>(f(0))*f(2)*Utility::pow<2>(_mag2_x[_qp]) - 16*_K1[_qp]*Utility::pow<2>(f(0))*f(1)*f(2)*_mag1_x[_qp]*_mag1_y[_qp] - 16*_K1[_qp]*Utility::pow<2>(f(0))*f(1)*f(2)*_mag2_x[_qp]*_mag2_y[_qp] - 16*_K1[_qp]*Utility::pow<2>(f(0))*Utility::pow<2>(f(2))*_mag1_x[_qp]*_mag1_z[_qp] - 16*_K1[_qp]*Utility::pow<2>(f(0))*Utility::pow<2>(f(2))*_mag2_x[_qp]*_mag2_z[_qp] + 4*_K1[_qp]*Utility::pow<2>(f(0))*_mag1_x[_qp]*_mag1_z[_qp] + 4*_K1[_qp]*Utility::pow<2>(f(0))*_mag2_x[_qp]*_mag2_z[_qp] - 8*_K1[_qp]*f(0)*Utility::pow<2>(f(1))*f(2)*Utility::pow<2>(_mag1_y[_qp]) - 8*_K1[_qp]*f(0)*Utility::pow<2>(f(1))*f(2)*Utility::pow<2>(_mag2_y[_qp]) - 16*_K1[_qp]*f(0)*f(1)*Utility::pow<2>(f(2))*_mag1_y[_qp]*_mag1_z[_qp] - 16*_K1[_qp]*f(0)*f(1)*Utility::pow<2>(f(2))*_mag2_y[_qp]*_mag2_z[_qp] + 4*_K1[_qp]*f(0)*f(1)*_mag1_y[_qp]*_mag1_z[_qp] + 4*_K1[_qp]*f(0)*f(1)*_mag2_y[_qp]*_mag2_z[_qp] - 8*_K1[_qp]*f(0)*Utility::pow<3>(f(2))*Utility::pow<2>(_mag1_z[_qp]) - 8*_K1[_qp]*f(0)*Utility::pow<3>(f(2))*Utility::pow<2>(_mag2_z[_qp]) + 4*_K1[_qp]*f(0)*f(2)*Utility::pow<2>(_mag1_x[_qp]) + 4*_K1[_qp]*f(0)*f(2)*Utility::pow<2>(_mag1_z[_qp]) + 4*_K1[_qp]*f(0)*f(2)*Utility::pow<2>(_mag2_x[_qp]) + 4*_K1[_qp]*f(0)*f(2)*Utility::pow<2>(_mag2_z[_qp]) + 4*_K1[_qp]*f(1)*f(2)*_mag1_x[_qp]*_mag1_y[_qp] + 4*_K1[_qp]*f(1)*f(2)*_mag2_x[_qp]*_mag2_y[_qp] + 4*_K1[_qp]*Utility::pow<2>(f(2))*_mag1_x[_qp]*_mag1_z[_qp] + 4*_K1[_qp]*Utility::pow<2>(f(2))*_mag2_x[_qp]*_mag2_z[_qp] - 2*_K1[_qp]*_mag1_x[_qp]*_mag1_z[_qp] - 2*_K1[_qp]*_mag2_x[_qp]*_mag2_z[_qp])/Utility::pow<2>(n));
    }
    if (jvar == _polar_y_var)
    {
      return _test[_i][_qp] * _phi[_j][_qp] * ((-8*_K1[_qp]*Utility::pow<2>(f(0))*f(1)*f(2)*Utility::pow<2>(_mag1_x[_qp]) - 8*_K1[_qp]*Utility::pow<2>(f(0))*f(1)*f(2)*Utility::pow<2>(_mag2_x[_qp]) - 16*_K1[_qp]*f(0)*Utility::pow<2>(f(1))*f(2)*_mag1_x[_qp]*_mag1_y[_qp] - 16*_K1[_qp]*f(0)*Utility::pow<2>(f(1))*f(2)*_mag2_x[_qp]*_mag2_y[_qp] - 16*_K1[_qp]*f(0)*f(1)*Utility::pow<2>(f(2))*_mag1_x[_qp]*_mag1_z[_qp] - 16*_K1[_qp]*f(0)*f(1)*Utility::pow<2>(f(2))*_mag2_x[_qp]*_mag2_z[_qp] + 4*_K1[_qp]*f(0)*f(1)*_mag1_x[_qp]*_mag1_z[_qp] + 4*_K1[_qp]*f(0)*f(1)*_mag2_x[_qp]*_mag2_z[_qp] + 4*_K1[_qp]*f(0)*f(2)*_mag1_x[_qp]*_mag1_y[_qp] + 4*_K1[_qp]*f(0)*f(2)*_mag2_x[_qp]*_mag2_y[_qp] - 8*_K1[_qp]*Utility::pow<3>(f(1))*f(2)*Utility::pow<2>(_mag1_y[_qp]) - 8*_K1[_qp]*Utility::pow<3>(f(1))*f(2)*Utility::pow<2>(_mag2_y[_qp]) - 16*_K1[_qp]*Utility::pow<2>(f(1))*Utility::pow<2>(f(2))*_mag1_y[_qp]*_mag1_z[_qp] - 16*_K1[_qp]*Utility::pow<2>(f(1))*Utility::pow<2>(f(2))*_mag2_y[_qp]*_mag2_z[_qp] + 4*_K1[_qp]*Utility::pow<2>(f(1))*_mag1_y[_qp]*_mag1_z[_qp] + 4*_K1[_qp]*Utility::pow<2>(f(1))*_mag2_y[_qp]*_mag2_z[_qp] - 8*_K1[_qp]*f(1)*Utility::pow<3>(f(2))*Utility::pow<2>(_mag1_z[_qp]) - 8*_K1[_qp]*f(1)*Utility::pow<3>(f(2))*Utility::pow<2>(_mag2_z[_qp]) + 4*_K1[_qp]*f(1)*f(2)*Utility::pow<2>(_mag1_y[_qp]) + 4*_K1[_qp]*f(1)*f(2)*Utility::pow<2>(_mag1_z[_qp]) + 4*_K1[_qp]*f(1)*f(2)*Utility::pow<2>(_mag2_y[_qp]) + 4*_K1[_qp]*f(1)*f(2)*Utility::pow<2>(_mag2_z[_qp]) + 4*_K1[_qp]*Utility::pow<2>(f(2))*_mag1_y[_qp]*_mag1_z[_qp] + 4*_K1[_qp]*Utility::pow<2>(f(2))*_mag2_y[_qp]*_mag2_z[_qp] - 2*_K1[_qp]*_mag1_y[_qp]*_mag1_z[_qp] - 2*_K1[_qp]*_mag2_y[_qp]*_mag2_z[_qp])/Utility::pow<2>(n));
    }
    if (jvar == _mag1_x_var)
    {
      return _test[_i][_qp] * (_phi[_j][_qp] * ((4*_K1[_qp]*Utility::pow<2>(f(0))*f(2)*_mag1_x[_qp] + 4*_K1[_qp]*f(0)*f(1)*f(2)*_mag1_y[_qp] + 4*_K1[_qp]*f(0)*Utility::pow<2>(f(2))*_mag1_z[_qp] - 2*_K1[_qp]*f(0)*_mag1_z[_qp])/n));
    }
    if (jvar == _mag1_y_var)
    {
      return _test[_i][_qp] * (_phi[_j][_qp] * ((4*_K1[_qp]*f(0)*f(1)*f(2)*_mag1_x[_qp] + 4*_K1[_qp]*Utility::pow<2>(f(1))*f(2)*_mag1_y[_qp] + 4*_K1[_qp]*f(1)*Utility::pow<2>(f(2))*_mag1_z[_qp] - 2*_K1[_qp]*f(1)*_mag1_z[_qp])/n));
    }
    if (jvar == _mag1_z_var)
    {
      return _test[_i][_qp] * (_phi[_j][_qp] * ((4*_K1[_qp]*f(0)*Utility::pow<2>(f(2))*_mag1_x[_qp] - 2*_K1[_qp]*f(0)*_mag1_x[_qp] + 4*_K1[_qp]*f(1)*Utility::pow<2>(f(2))*_mag1_y[_qp] - 2*_K1[_qp]*f(1)*_mag1_y[_qp] + 4*_K1[_qp]*Utility::pow<3>(f(2))*_mag1_z[_qp] - 4*_K1[_qp]*f(2)*_mag1_z[_qp])/n));
    }
    if (jvar == _mag2_x_var)
    {
      return _test[_i][_qp] * (_phi[_j][_qp] * ((4*_K1[_qp]*Utility::pow<2>(f(0))*f(2)*_mag2_x[_qp] + 4*_K1[_qp]*f(0)*f(1)*f(2)*_mag2_y[_qp] + 4*_K1[_qp]*f(0)*Utility::pow<2>(f(2))*_mag2_z[_qp] - 2*_K1[_qp]*f(0)*_mag2_z[_qp])/n));
    }
    if (jvar == _mag2_y_var)
    {
      return _test[_i][_qp] * (_phi[_j][_qp] * ((4*_K1[_qp]*f(0)*f(1)*f(2)*_mag2_x[_qp] + 4*_K1[_qp]*Utility::pow<2>(f(1))*f(2)*_mag2_y[_qp] + 4*_K1[_qp]*f(1)*Utility::pow<2>(f(2))*_mag2_z[_qp] - 2*_K1[_qp]*f(1)*_mag2_z[_qp])/n));
    }
    if (jvar == _mag2_z_var)
    {
      return _test[_i][_qp] * (_phi[_j][_qp] * ((4*_K1[_qp]*f(0)*Utility::pow<2>(f(2))*_mag2_x[_qp] - 2*_K1[_qp]*f(0)*_mag2_x[_qp] + 4*_K1[_qp]*f(1)*Utility::pow<2>(f(2))*_mag2_y[_qp] - 2*_K1[_qp]*f(1)*_mag2_y[_qp] + 4*_K1[_qp]*Utility::pow<3>(f(2))*_mag2_z[_qp] - 4*_K1[_qp]*f(2)*_mag2_z[_qp])/n));
    }
    else
      return 0.0;
  }
  else
    return 0.0;
}
