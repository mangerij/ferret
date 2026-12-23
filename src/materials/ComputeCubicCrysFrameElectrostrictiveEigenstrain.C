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

#include "ComputeCubicCrysFrameElectrostrictiveEigenstrain.h"
#include "CubicCrysFrameTools.h"

registerMooseObject("FerretApp", ComputeCubicCrysFrameElectrostrictiveEigenstrain);

InputParameters ComputeCubicCrysFrameElectrostrictiveEigenstrain::validParams()
{
  InputParameters params = ComputeEigenstrainBase::validParams();
  params.addClassDescription("Computes the electrostrictive eigenstrain eps_ij = Q_ijkl P_k P_l of a cubic parent phase in the crystal frame given by a rotation property, with its derivatives with respect to the coupled polarization components.");
  params.addRequiredCoupledVar("polar_x", "The x component of the polarization");
  params.addCoupledVar("polar_y", 0.0, "The y component of the polarization");
  params.addCoupledVar("polar_z", 0.0, "The z component of the polarization");
  params.addParam<MaterialPropertyName>("rotation_name", "crysrot", "Crystal-to-lab rotation property, as declared by ComputeElasticityTensorCP");
  return params;
}

ComputeCubicCrysFrameElectrostrictiveEigenstrain::ComputeCubicCrysFrameElectrostrictiveEigenstrain(const InputParameters & parameters)
  : DerivativeMaterialInterface<ComputeEigenstrainBase>(parameters),
    _polar({&coupledValue("polar_x"), &coupledValue("polar_y"), &coupledValue("polar_z")}),
    _Q11(getMaterialProperty<Real>("Q11")),
    _Q12(getMaterialProperty<Real>("Q12")),
    _Q44(getMaterialProperty<Real>("Q44")),
    _crystal_rotation(getMaterialProperty<RankTwoTensor>("rotation_name"))
{
  const std::array<std::string, 3> comps = {"polar_x", "polar_y", "polar_z"};
  for (const auto k : make_range(3))
  {
    _deigenstrain[k] = isCoupled(comps[k]) ? &declarePropertyDerivative<RankTwoTensor>(_eigenstrain_name, coupledName(comps[k])) : nullptr;
    // derivative property names are symmetric in the variables, so declare each pair once
    for (const auto m : make_range(k, 3))
      _d2eigenstrain[k][m] = _d2eigenstrain[m][k] =
          (isCoupled(comps[k]) && isCoupled(comps[m]))
              ? &declarePropertyDerivative<RankTwoTensor>(_eigenstrain_name, coupledName(comps[k]), coupledName(comps[m]))
              : nullptr;
  }
}

void
ComputeCubicCrysFrameElectrostrictiveEigenstrain::computeQpEigenstrain()
{
  const CubicCrysFrameTools::ElectrostrictionCoefficients Q{_Q11[_qp], _Q12[_qp], _Q44[_qp]};
  const RankTwoTensor & R = _crystal_rotation[_qp];
  const RealVectorValue P((*_polar[0])[_qp], (*_polar[1])[_qp], (*_polar[2])[_qp]);

  _eigenstrain[_qp] = R * CubicCrysFrameTools::electrostrictiveEigenstrain(R.transpose() * P, Q) * R.transpose();

  // the crystal-frame second derivatives are constant; carry both P indices and both tensor
  // indices to the lab frame: K_lab_km = R (sum_cd R_kc R_md K_cd) R^T
  const auto K = CubicCrysFrameTools::electrostrictiveSecondDerivative(Q);
  std::array<std::array<RankTwoTensor, 3>, 3> K_lab;
  for (const auto k : make_range(3))
    for (const auto m : make_range(3))
    {
      RankTwoTensor sum;
      for (const auto c : make_range(3))
        for (const auto d : make_range(3))
          sum += R(k, c) * R(m, d) * K[c][d];
      K_lab[k][m] = R * sum * R.transpose();
    }

  for (const auto k : make_range(3))
  {
    if (_deigenstrain[k])
    {
      RankTwoTensor deps;
      for (const auto m : make_range(3))
        deps += K_lab[k][m] * P(m);
      (*_deigenstrain[k])[_qp] = deps;
    }
    for (const auto m : make_range(k, 3))
      if (_d2eigenstrain[k][m])
        (*_d2eigenstrain[k][m])[_qp] = K_lab[k][m];
  }
}
