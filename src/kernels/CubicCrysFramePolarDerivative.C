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

#include "CubicCrysFramePolarDerivative.h"

registerMooseObject("FerretApp", CubicCrysFramePolarDerivative);

InputParameters
CubicCrysFramePolarDerivative::validParams()
{
  InputParameters params = DerivativeMaterialInterface<Kernel>::validParams();
  params.addClassDescription(
      "Calculates the residual of the free energy with respect to one polarization component "
      "from the lab-frame derivatives of a local energy, a gradient energy and a "
      "polarization-dependent eigenstrain declared by materials.");
  params.addRequiredParam<unsigned int>(
      "component", "The polarization component this kernel acts on (0 for x, 1 for y, 2 for z)");
  params.addRequiredCoupledVar("polar_x", "The x component of the polarization");
  params.addRequiredCoupledVar("polar_y", "The y component of the polarization");
  params.addCoupledVar("polar_z", 0.0, "The z component of the polarization");
  params.addParam<MaterialPropertyName>(
      "bulk_energy", "Local energy density f(P); the kernel reads <name>_dP and <name>_d2P");
  params.addParam<MaterialPropertyName>(
      "gradient_energy",
      "Gradient energy density f(grad P); the kernel reads <name>_dgradP and <name>_d2gradP");
  params.addParam<MaterialPropertyName>(
      "eigenstrain_name", "Polarization-dependent eigenstrain whose derivatives are used");
  params.addCoupledVar(
      "displacements",
      "The displacement variables. Optional; when given together with eigenstrain_name, the "
      "P<-u block of the eigenstrain term is assembled. Ignored without eigenstrain_name, so "
      "displacements set in GlobalParams are harmless.");
  params.addParam<std::string>(
      "base_name", "", "Material property base name of the stress and elasticity tensor");
  return params;
}

CubicCrysFramePolarDerivative::CubicCrysFramePolarDerivative(const InputParameters & parameters)
  : DerivativeMaterialInterface<Kernel>(parameters),
    _component(getParam<unsigned int>("component")),
    _bulk_dP(isParamValid("bulk_energy")
                 ? &getMaterialPropertyByName<RealVectorValue>(
                       getParam<MaterialPropertyName>("bulk_energy") + "_dP")
                 : nullptr),
    _bulk_d2P(isParamValid("bulk_energy")
                  ? &getMaterialPropertyByName<RankTwoTensor>(
                        getParam<MaterialPropertyName>("bulk_energy") + "_d2P")
                  : nullptr),
    _gradient_dgradP(isParamValid("gradient_energy")
                         ? &getMaterialPropertyByName<RankTwoTensor>(
                               getParam<MaterialPropertyName>("gradient_energy") + "_dgradP")
                         : nullptr),
    _gradient_d2gradP(isParamValid("gradient_energy")
                          ? &getMaterialPropertyByName<RankFourTensor>(
                                getParam<MaterialPropertyName>("gradient_energy") + "_d2gradP")
                          : nullptr),
    _eigenstrain(isParamValid("eigenstrain_name")),
    _stress(_eigenstrain ? &getMaterialPropertyByName<RankTwoTensor>(
                               getParam<std::string>("base_name") + "stress")
                         : nullptr),
    _elasticity_tensor(_eigenstrain ? &getMaterialPropertyByName<RankFourTensor>(
                                          getParam<std::string>("base_name") + "elasticity_tensor")
                                    : nullptr),
    _deigenstrain(),
    _d2eigenstrain(),
    _ndisp(_eigenstrain ? coupledComponents("displacements") : 0),
    _disp_var(_ndisp)
{
  if (_component > 2)
    paramError("component", "must be 0, 1 or 2");
  if (!_bulk_dP && !_gradient_dgradP && !_eigenstrain)
    mooseError("Give at least one of bulk_energy, gradient_energy and eigenstrain_name");

  const std::array<std::string, 3> comps = {"polar_x", "polar_y", "polar_z"};
  for (const auto m : make_range(3))
    _polar_var[m] = isCoupled(comps[m]) ? coupled(comps[m]) : libMesh::invalid_uint;

  if (_eigenstrain)
  {
    if (!isCoupled(comps[_component]))
      paramError("component", "the polarization component of this kernel must be a coupled variable");
    const auto & eigenstrain = getParam<MaterialPropertyName>("eigenstrain_name");
    for (const auto m : make_range(3))
      if (isCoupled(comps[m]))
      {
        _deigenstrain[m] =
            &getMaterialPropertyDerivative<RankTwoTensor>(eigenstrain, coupledName(comps[m]));
        _d2eigenstrain[m] = &getMaterialPropertyDerivative<RankTwoTensor>(
            eigenstrain, coupledName(comps[_component]), coupledName(comps[m]));
      }
    for (const auto i : make_range(_ndisp))
      _disp_var[i] = coupled("displacements", i);
  }
}

Real
CubicCrysFramePolarDerivative::computeQpResidual()
{
  Real r = 0.0;
  if (_bulk_dP)
    r += (*_bulk_dP)[_qp](_component) * _test[_i][_qp];
  if (_gradient_dgradP)
    r += (*_gradient_dgradP)[_qp].row(_component) * _grad_test[_i][_qp];
  if (_eigenstrain)
    r -= (*_stress)[_qp].doubleContraction((*_deigenstrain[_component])[_qp]) * _test[_i][_qp];
  return r;
}

Real
CubicCrysFramePolarDerivative::polarJacobian(unsigned int m) const
{
  Real jac = 0.0;
  if (_bulk_d2P)
    jac += (*_bulk_d2P)[_qp](_component, m) * _phi[_j][_qp] * _test[_i][_qp];
  if (_gradient_d2gradP)
    for (const auto j : make_range(3))
      for (const auto l : make_range(3))
        jac += (*_gradient_d2gradP)[_qp](_component, j, m, l) * _grad_test[_i][_qp](j) *
               _grad_phi[_j][_qp](l);
  if (_eigenstrain && _deigenstrain[m])
  {
    const RankTwoTensor & deps_c = (*_deigenstrain[_component])[_qp];
    const RankTwoTensor & deps_m = (*_deigenstrain[m])[_qp];
    jac += (-(*_stress)[_qp].doubleContraction((*_d2eigenstrain[m])[_qp]) +
            deps_m.doubleContraction((*_elasticity_tensor)[_qp] * deps_c)) *
           _phi[_j][_qp] * _test[_i][_qp];
  }
  return jac;
}

Real
CubicCrysFramePolarDerivative::computeQpJacobian()
{
  return polarJacobian(_component);
}

Real
CubicCrysFramePolarDerivative::computeQpOffDiagJacobian(unsigned int jvar)
{
  for (const auto m : make_range(3))
    if (jvar == _polar_var[m])
      return polarJacobian(m);
  // d sigma/du_m = C : sym(e_m x grad phi), and C has the minor symmetries
  for (const auto m : make_range(_ndisp))
    if (jvar == _disp_var[m])
    {
      const RankTwoTensor & deps_c = (*_deigenstrain[_component])[_qp];
      Real sum = 0.0;
      for (const auto i : make_range(3))
        for (const auto j : make_range(3))
          for (const auto l : make_range(3))
            sum += deps_c(i, j) * (*_elasticity_tensor)[_qp](i, j, m, l) * _grad_phi[_j][_qp](l);
      return -sum * _test[_i][_qp];
    }
  return 0.0;
}
