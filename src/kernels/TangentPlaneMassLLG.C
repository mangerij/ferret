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

#include "TangentPlaneMassLLG.h"
#include "Assembly.h"
#include "MooseVariableFE.h"
#include "SystemBase.h"

#include "libmesh/quadrature.h"

registerMooseObject("FerretApp", TangentPlaneMassLLG);

InputParameters
TangentPlaneMassLLG::validParams()
{
  InputParameters params = TimeKernel::validParams();
  params.addClassDescription(
      "Time term of the norm-preserving midpoint LLG step (use with TangentPlaneImplicitEuler): "
      "consistent mass in the tangent plane of the nodal magnetization, lumped mass along it.");
  params.addRequiredParam<unsigned int>("component", "Magnetization component: 0=x, 1=y, 2=z.");
  params.addRequiredCoupledVar("mag_x", "x component of the midpoint magnetization (nonlinear)");
  params.addRequiredCoupledVar("mag_y", "y component of the midpoint magnetization (nonlinear)");
  params.addRequiredCoupledVar("mag_z", "z component of the midpoint magnetization (nonlinear)");
  params.addRequiredCoupledVar("mag_old_x", "x component of m_old (frozen during the solve)");
  params.addRequiredCoupledVar("mag_old_y", "y component of m_old (frozen during the solve)");
  params.addRequiredCoupledVar("mag_old_z", "z component of m_old (frozen during the solve)");
  return params;
}

TangentPlaneMassLLG::TangentPlaneMassLLG(const InputParameters & parameters)
  : TimeKernel(parameters), _component(getParam<unsigned int>("component"))
{
  if (_component > 2)
    paramError("component", "must be 0, 1 or 2");
  const std::array<std::string, 3> names = {"mag_x", "mag_y", "mag_z"};
  const std::array<std::string, 3> old_names = {"mag_old_x", "mag_old_y", "mag_old_z"};
  for (unsigned int c = 0; c < 3; ++c)
  {
    _w_var[c] = coupled(names[c]);
    _w[c] = &coupledDofValues(names[c]);
    _m_old[c] = &coupledDofValues(old_names[c]);
  }
  if (_w_var[_component] != _var.number())
    paramError("variable", "must be the same variable as the coupled magnetization component");
}

void
TangentPlaneMassLLG::computeElementData()
{
  const unsigned int n = _test.size();
  _mass.resize(n, n);
  _lumped.assign(n, 0.0);
  _n.resize(n);
  _w_norm.resize(n);
  _v.assign(n, {{0, 0, 0}});
  _q.resize(n);

  // same FE space for test and trial functions (_phi is not reinitialized for residuals)
  for (unsigned int i = 0; i < n; ++i)
    for (unsigned int j = 0; j < n; ++j)
    {
      Real m = 0.0;
      for (_qp = 0; _qp < _qrule->n_points(); ++_qp)
        m += _JxW[_qp] * _coord[_qp] * _test[i][_qp] * _test[j][_qp];
      _mass(i, j) = m;
      _lumped[i] += m;
    }

  // u_dot = 2 (w - m_old)/dt, the midpoint time derivative (same as TangentPlaneImplicitEuler)
  const Real a = _sys.duDotDus()[_var.number()];
  std::vector<std::array<Real, 3>> w_dot(n);
  for (unsigned int j = 0; j < n; ++j)
    for (unsigned int c = 0; c < 3; ++c)
      w_dot[j][c] = a * ((*_w[c])[j] - (*_m_old[c])[j]);

  for (unsigned int i = 0; i < n; ++i)
  {
    Real w2 = 0.0;
    for (unsigned int c = 0; c < 3; ++c)
      w2 += (*_w[c])[i] * (*_w[c])[i];
    _w_norm[i] = std::sqrt(w2);
    for (unsigned int c = 0; c < 3; ++c)
      _n[i][c] = _w_norm[i] > 0.0 ? (*_w[c])[i] / _w_norm[i] : 0.0;

    for (unsigned int j = 0; j < n; ++j)
      for (unsigned int c = 0; c < 3; ++c)
        _v[i][c] += _mass(i, j) * w_dot[j][c];
    for (unsigned int c = 0; c < 3; ++c)
      _q[i][c] = _lumped[i] * w_dot[i][c] - _v[i][c];
  }
}

void
TangentPlaneMassLLG::computeResidual()
{
  prepareVectorTag(_assembly, _var.number());
  computeElementData();

  // r_i = v_i + n_i (n_i . q_i): tangential part of the consistent term, radial part of the lumped one
  for (_i = 0; _i < _test.size(); ++_i)
  {
    const Real nq = _n[_i][0] * _q[_i][0] + _n[_i][1] * _q[_i][1] + _n[_i][2] * _q[_i][2];
    _local_re(_i) += _v[_i][_component] + _n[_i][_component] * nq;
  }
  accumulateTaggedLocalResidual();
}

void
TangentPlaneMassLLG::fillJacobianBlock(unsigned int d)
{
  const unsigned int c = _component;
  const Real a = _sys.duDotDus()[_var.number()];
  for (_i = 0; _i < _test.size(); ++_i)
  {
    const auto & n = _n[_i];
    const Real nq = n[0] * _q[_i][0] + n[1] * _q[_i][1] + n[2] * _q[_i][2];
    for (_j = 0; _j < _test.size(); ++_j)
    {
      const Real delta_ij = (_i == _j) ? 1.0 : 0.0;
      Real jac = a * ((c == d ? _mass(_i, _j) : 0.0) +
                      n[c] * n[d] * (delta_ij * _lumped[_i] - _mass(_i, _j)));
      // derivative of n_i: dn_k/dw_d = (delta_kd - n_k n_d)/|w|
      if (_i == _j && _w_norm[_i] > 0.0)
        jac += (((c == d ? 1.0 : 0.0) - n[c] * n[d]) * nq + n[c] * (_q[_i][d] - n[d] * nq)) /
               _w_norm[_i];
      _local_ke(_i, _j) += jac;
    }
  }
}

void
TangentPlaneMassLLG::computeJacobian()
{
  prepareMatrixTag(_assembly, _var.number(), _var.number());
  computeElementData();
  fillJacobianBlock(_component);
  accumulateTaggedLocalMatrix();
}

void
TangentPlaneMassLLG::computeOffDiagJacobian(unsigned int jvar)
{
  if (jvar == _var.number())
  {
    computeJacobian();
    return;
  }
  for (unsigned int d = 0; d < 3; ++d)
    if (jvar == _w_var[d])
    {
      prepareMatrixTag(_assembly, _var.number(), jvar);
      computeElementData();
      fillJacobianBlock(d);
      accumulateTaggedLocalMatrix();
      return;
    }
}
