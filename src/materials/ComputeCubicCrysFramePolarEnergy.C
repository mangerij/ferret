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

#include "ComputeCubicCrysFramePolarEnergy.h"
#include "CubicCrysFrameTools.h"

registerMooseObject("FerretApp", ComputeCubicCrysFramePolarEnergy);

InputParameters
ComputeCubicCrysFramePolarEnergy::validParams()
{
  InputParameters params = Material::validParams();
  params.addClassDescription(
      "Computes the eighth-order Landau energy and, optionally, the gradient energy of a cubic "
      "parent phase in the crystal frame given by a rotation property, with their first and "
      "second derivatives with respect to the lab-frame polarization and its gradient.");
  params.addRequiredCoupledVar("polar_x", "The x component of the polarization");
  params.addRequiredCoupledVar("polar_y", "The y component of the polarization");
  params.addCoupledVar("polar_z", 0.0, "The z component of the polarization");
  params.addParam<MaterialPropertyName>(
      "rotation_name",
      "crysrot",
      "Crystal-to-lab rotation property, as declared by ComputeElasticityTensorCP");
  params.addParam<MaterialPropertyName>(
      "bulk_energy_name",
      "bulk_energy",
      "Name of the Landau energy density; its derivatives are <name>_dP and <name>_d2P");
  params.addParam<MaterialPropertyName>(
      "G11", "Gradient coefficient G11. Setting G11, G12 and G44 turns the gradient energy on");
  params.addParam<MaterialPropertyName>("G12", "Gradient coefficient G12");
  params.addParam<MaterialPropertyName>("G44", "Gradient coefficient G44");
  params.addParam<MaterialPropertyName>(
      "G44P", "0", "Gradient coefficient G44' (antisymmetric shear)");
  params.addParam<MaterialPropertyName>(
      "G110", "1", "Prefactor multiplying all gradient coefficients");
  params.addParam<MaterialPropertyName>(
      "gradient_energy_name",
      "wall_energy",
      "Name of the gradient energy density; its derivatives are <name>_dgradP and <name>_d2gradP");
  params.addParamNamesToGroup("G11 G12 G44 G44P G110 gradient_energy_name", "Gradient energy");
  return params;
}

ComputeCubicCrysFramePolarEnergy::ComputeCubicCrysFramePolarEnergy(const InputParameters & parameters)
  : Material(parameters),
    _polar_x(coupledValue("polar_x")),
    _polar_y(coupledValue("polar_y")),
    _polar_z(coupledValue("polar_z")),
    _polar_x_grad(coupledGradient("polar_x")),
    _polar_y_grad(coupledGradient("polar_y")),
    _polar_z_grad(coupledGradient("polar_z")),
    _crystal_rotation(getMaterialProperty<RankTwoTensor>("rotation_name")),
    _alpha1(getMaterialProperty<Real>("alpha1")),
    _alpha11(getMaterialProperty<Real>("alpha11")),
    _alpha12(getMaterialProperty<Real>("alpha12")),
    _alpha111(getMaterialProperty<Real>("alpha111")),
    _alpha112(getMaterialProperty<Real>("alpha112")),
    _alpha123(getMaterialProperty<Real>("alpha123")),
    _alpha1111(getMaterialProperty<Real>("alpha1111")),
    _alpha1112(getMaterialProperty<Real>("alpha1112")),
    _alpha1122(getMaterialProperty<Real>("alpha1122")),
    _alpha1123(getMaterialProperty<Real>("alpha1123")),
    _bulk_energy(declareProperty<Real>(getParam<MaterialPropertyName>("bulk_energy_name"))),
    _bulk_energy_dP(declareProperty<RealVectorValue>(
        getParam<MaterialPropertyName>("bulk_energy_name") + "_dP")),
    _bulk_energy_d2P(declareProperty<RankTwoTensor>(
        getParam<MaterialPropertyName>("bulk_energy_name") + "_d2P")),
    _gradient(isParamValid("G11") || isParamValid("G12") || isParamValid("G44")),
    _G110(_gradient ? &getMaterialProperty<Real>("G110") : nullptr),
    _G11(_gradient ? &getMaterialProperty<Real>("G11") : nullptr),
    _G12(_gradient ? &getMaterialProperty<Real>("G12") : nullptr),
    _G44(_gradient ? &getMaterialProperty<Real>("G44") : nullptr),
    _G44P(_gradient ? &getMaterialProperty<Real>("G44P") : nullptr),
    _gradient_energy(
        _gradient ? &declareProperty<Real>(getParam<MaterialPropertyName>("gradient_energy_name"))
                  : nullptr),
    _gradient_energy_dgradP(_gradient ? &declareProperty<RankTwoTensor>(
                                            getParam<MaterialPropertyName>("gradient_energy_name") +
                                            "_dgradP")
                                      : nullptr),
    _gradient_energy_d2gradP(_gradient ? &declareProperty<RankFourTensor>(
                                             getParam<MaterialPropertyName>("gradient_energy_name") +
                                             "_d2gradP")
                                       : nullptr)
{
  if (_gradient && !(isParamValid("G11") && isParamValid("G12") && isParamValid("G44")))
    paramError("G11", "G11, G12 and G44 must be given together");
}

void
ComputeCubicCrysFramePolarEnergy::computeQpProperties()
{
  const RankTwoTensor & R = _crystal_rotation[_qp];

  const CubicCrysFrameTools::LandauCoefficients a{_alpha1[_qp],
                                                _alpha11[_qp],
                                                _alpha12[_qp],
                                                _alpha111[_qp],
                                                _alpha112[_qp],
                                                _alpha123[_qp],
                                                _alpha1111[_qp],
                                                _alpha1112[_qp],
                                                _alpha1122[_qp],
                                                _alpha1123[_qp]};
  const RealVectorValue P_crys =
      R.transpose() * RealVectorValue(_polar_x[_qp], _polar_y[_qp], _polar_z[_qp]);
  _bulk_energy[_qp] = CubicCrysFrameTools::landauEnergy(P_crys, a);
  _bulk_energy_dP[_qp] = R * CubicCrysFrameTools::landauFirstDerivative(P_crys, a);
  _bulk_energy_d2P[_qp] = R * CubicCrysFrameTools::landauSecondDerivative(P_crys, a) * R.transpose();

  if (!_gradient)
    return;

  const CubicCrysFrameTools::GradientCoefficients G{
      (*_G110)[_qp], (*_G11)[_qp], (*_G12)[_qp], (*_G44)[_qp], (*_G44P)[_qp]};
  const auto D_lab = RankTwoTensor::initializeFromRows(
      _polar_x_grad[_qp], _polar_y_grad[_qp], _polar_z_grad[_qp]);
  const RankTwoTensor D_crys = R.transpose() * D_lab * R;
  (*_gradient_energy)[_qp] = CubicCrysFrameTools::gradientEnergy(D_crys, G);
  (*_gradient_energy_dgradP)[_qp] =
      R * CubicCrysFrameTools::gradientFirstDerivative(D_crys, G) * R.transpose();
  (*_gradient_energy_d2gradP)[_qp] = CubicCrysFrameTools::gradientSecondDerivative(R, G);
}
