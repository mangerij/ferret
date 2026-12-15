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
#include "AFMHomogeneousAsymSpinCurrentSurface.h"

registerMooseObject("FerretApp", AFMHomogeneousAsymSpinCurrentSurface);

InputParameters
AFMHomogeneousAsymSpinCurrentSurface::validParams()
{
  InputParameters params = ADIntegratedBC::validParams();
  params.addClassDescription("Free-surface LLG torque of the spin-cycloid Lifshitz invariant in its textbook form "
                             "-(beta/2) Phat.(L div L - (L.grad)L), L = m1 - m2; use with AFMHomogeneousAsymSpinCurrent "
                             "on every free (non-periodic) boundary.");
  params.addRequiredParam<unsigned int>("component", "Cartesian component of the sublattice magnetization (0, 1, 2)");
  params.addRequiredParam<unsigned int>("mag_sub", "Sublattice this BC acts on (0 or 1)");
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

AFMHomogeneousAsymSpinCurrentSurface::AFMHomogeneousAsymSpinCurrentSurface(const InputParameters & parameters)
  : ADIntegratedBC(parameters),
    _component(getParam<unsigned int>("component")),
    _mag_sub(getParam<unsigned int>("mag_sub")),
    _mag1_x(adCoupledValue("mag1_x")),
    _mag1_y(adCoupledValue("mag1_y")),
    _mag1_z(adCoupledValue("mag1_z")),
    _mag2_x(adCoupledValue("mag2_x")),
    _mag2_y(adCoupledValue("mag2_y")),
    _mag2_z(adCoupledValue("mag2_z")),
    _polar_x(adCoupledValue("polar_x")),
    _polar_y(adCoupledValue("polar_y")),
    _polar_z(adCoupledValue("polar_z")),
    _g0mu0Ms(getMaterialProperty<Real>("g0mu0Ms")),
    _alpha(getMaterialProperty<Real>("alpha")),
    _beta(getMaterialProperty<Real>("beta"))
{
  if (_component > 2)
    paramError("component", "must be 0, 1 or 2");
  if (_mag_sub > 1)
    paramError("mag_sub", "must be 0 or 1");
}

ADReal
AFMHomogeneousAsymSpinCurrentSurface::computeQpResidual()
{
  const ADRealVectorValue m1(_mag1_x[_qp], _mag1_y[_qp], _mag1_z[_qp]);
  const ADRealVectorValue m2(_mag2_x[_qp], _mag2_y[_qp], _mag2_z[_qp]);
  const ADRealVectorValue P(_polar_x[_qp], _polar_y[_qp], _polar_z[_qp]);
  const ADRealVectorValue f = P / P.norm();
  const ADRealVectorValue L = m1 - m2;
  const auto & n = _normals[_qp];

  // boundary conjugate of L: g = dF_boundary/dL; the field on sublattice 1 is -g, on sublattice 2 +g
  const ADRealVectorValue g = 0.5 * _beta[_qp] * (f * (L * n) - n * (f * L));
  const ADRealVectorValue & m = _mag_sub == 0 ? m1 : m2;
  const ADRealVectorValue h = _mag_sub == 0 ? ADRealVectorValue(-g) : g;

  // same LLG form and prefactor as the kernels: test . g0mu0Ms/(1 + alpha^2) [m x h + alpha m x (m x h)]
  const ADRealVectorValue mxh = m.cross(h);
  const ADRealVectorValue torque = mxh + _alpha[_qp] * m.cross(mxh);
  return _test[_i][_qp] * _g0mu0Ms[_qp] / (1.0 + Utility::pow<2>(_alpha[_qp])) * torque(_component);
}
