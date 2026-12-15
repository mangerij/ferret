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

#include "AFMHomogeneousAsymSpinCurrent.h"
#include "libmesh/utility.h"

registerMooseObject("FerretApp", AFMHomogeneousAsymSpinCurrent);

InputParameters AFMHomogeneousAsymSpinCurrent::validParams()
{
  InputParameters params = Kernel::validParams();
  params.addClassDescription("Calculates the LLG residual contribution of the Lifshitz invariant -beta Phat.(L x curl L), L = m1 - m2, that stabilises the spin cycloid in an antiferromagnet.");
  params.addRequiredParam<unsigned int>("component", "An integer corresponding to the direction in order parameter space this kernel acts in (e.g. for unrotated functionals 0 for q_x, 1 for q_y, 2 for q_z).");
  params.addRequiredParam<unsigned int>("mag_sub", "An integer corresponding to the sublattice this Kernel acts on");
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

AFMHomogeneousAsymSpinCurrent::AFMHomogeneousAsymSpinCurrent(const InputParameters & parameters)
  :Kernel(parameters),
   _component(getParam<unsigned int>("component")),
   _mag_sub(getParam<unsigned int>("mag_sub")),
   _sign(_mag_sub == 0 ? 1.0 : -1.0),
   _mag1_var({coupled("mag1_x"), coupled("mag1_y"), coupled("mag1_z")}),
   _mag2_var({coupled("mag2_x"), coupled("mag2_y"), coupled("mag2_z")}),
   _polar_var({coupled("polar_x"), coupled("polar_y"), coupled("polar_z")}),
   _mag1_x(coupledValue("mag1_x")),
   _mag1_y(coupledValue("mag1_y")),
   _mag1_z(coupledValue("mag1_z")),
   _mag1_x_grad(coupledGradient("mag1_x")),
   _mag1_y_grad(coupledGradient("mag1_y")),
   _mag1_z_grad(coupledGradient("mag1_z")),
   _mag2_x(coupledValue("mag2_x")),
   _mag2_y(coupledValue("mag2_y")),
   _mag2_z(coupledValue("mag2_z")),
   _mag2_x_grad(coupledGradient("mag2_x")),
   _mag2_y_grad(coupledGradient("mag2_y")),
   _mag2_z_grad(coupledGradient("mag2_z")),
   _polar_x(coupledValue("polar_x")),
   _polar_y(coupledValue("polar_y")),
   _polar_z(coupledValue("polar_z")),
   _polar_x_grad(coupledGradient("polar_x")),
   _polar_y_grad(coupledGradient("polar_y")),
   _polar_z_grad(coupledGradient("polar_z")),
   _g0mu0Ms(getMaterialProperty<Real>("g0mu0Ms")),
   _alpha(getMaterialProperty<Real>("alpha")),
   _beta(getMaterialProperty<Real>("beta"))
{
  if (_component > 2)
    paramError("component", "must be 0, 1 or 2");
  if (_mag_sub > 1)
    paramError("mag_sub", "must be 0 or 1");
}

//  B_L = -dE/dL = beta [ Phat (div L) - grad(Phat.L)|_{Phat fixed} - (div Phat) L + (L.grad) Phat ]
//  for E = -beta Phat.(L x curl L); sublattice 1 sees +B_L, sublattice 2 sees -B_L, and the
//  residual is gamma/(1+alpha^2) test.[m x B + alpha m x (m x B)].

void
AFMHomogeneousAsymSpinCurrent::computeState()
{
  const auto nqp = _qrule->n_points();
  _m.resize(nqp);
  _L.resize(nqp);
  _grad_L.resize(nqp);
  _f.resize(nqp);
  _grad_P.resize(nqp);
  _grad_f.resize(nqp);
  _norm_P.resize(nqp);
  _B.resize(nqp);
  for (const auto qp : make_range(nqp))
  {
    const RealVectorValue m1(_mag1_x[qp], _mag1_y[qp], _mag1_z[qp]);
    const RealVectorValue m2(_mag2_x[qp], _mag2_y[qp], _mag2_z[qp]);
    _m[qp] = _mag_sub == 0 ? m1 : m2;
    _L[qp] = m1 - m2;
    _grad_L[qp] = RealTensorValue(_mag1_x_grad[qp] - _mag2_x_grad[qp],
                                  _mag1_y_grad[qp] - _mag2_y_grad[qp],
                                  _mag1_z_grad[qp] - _mag2_z_grad[qp]);

    const RealVectorValue P(_polar_x[qp], _polar_y[qp], _polar_z[qp]);
    _norm_P[qp] = P.norm();
    _f[qp] = P / _norm_P[qp];
    _grad_P[qp] = RealTensorValue(_polar_x_grad[qp], _polar_y_grad[qp], _polar_z_grad[qp]);
    // d_k Phat = (d_k P - Phat (Phat . d_k P)) / |P|
    _grad_f[qp] = (_grad_P[qp] - outer_product(_f[qp], _grad_P[qp].transpose() * _f[qp])) / _norm_P[qp];

    _B[qp] = _sign * lifshitzField(qp, _L[qp], _grad_L[qp], _f[qp], _grad_f[qp]);
  }
}

RealVectorValue
AFMHomogeneousAsymSpinCurrent::lifshitzField(unsigned int qp,
                                             const RealVectorValue & L,
                                             const RealTensorValue & grad_L,
                                             const RealVectorValue & f,
                                             const RealTensorValue & grad_f) const
{
  return _beta[qp] * (f * grad_L.tr() - grad_L.transpose() * f + grad_f * L - grad_f.tr() * L);
}

Real
AFMHomogeneousAsymSpinCurrent::torqueVariation(unsigned int qp,
                                               const RealVectorValue & dm,
                                               const RealVectorValue & dB) const
{
  const RealVectorValue & m = _m[qp];
  const RealVectorValue mxB = m.cross(_B[qp]);
  const RealVectorValue mxdB = m.cross(dB);
  const RealVectorValue dmxB = dm.cross(_B[qp]);
  const RealVectorValue d = dmxB + mxdB + _alpha[qp] * (dm.cross(mxB) + m.cross(dmxB) + m.cross(mxdB));
  return _g0mu0Ms[qp] / (1.0 + Utility::pow<2>(_alpha[qp])) * d(_component);
}

Real
AFMHomogeneousAsymSpinCurrent::magneticJacobian(unsigned int qp,
                                                unsigned int j,
                                                unsigned int sub,
                                                unsigned int comp) const
{
  RealVectorValue e;
  e(comp) = 1.0;
  // L = m1 - m2: a sublattice-2 perturbation enters L with a minus sign
  const Real s = sub == 0 ? 1.0 : -1.0;
  const RealVectorValue dm = sub == _mag_sub ? RealVectorValue(_phi[j][qp] * e) : RealVectorValue();
  const RealVectorValue dL = s * _phi[j][qp] * e;
  const RealTensorValue dgrad_L = s * outer_product(e, _grad_phi[j][qp]);
  return torqueVariation(qp, dm, _sign * lifshitzField(qp, dL, dgrad_L, _f[qp], _grad_f[qp]));
}

Real
AFMHomogeneousAsymSpinCurrent::polarJacobian(unsigned int qp, unsigned int j, unsigned int comp) const
{
  RealVectorValue e;
  e(comp) = 1.0;
  const RealVectorValue & f = _f[qp];
  const Real n = _norm_P[qp];
  const Real dnorm = f(comp) * _phi[j][qp];
  const RealVectorValue df = (e - f * f(comp)) * (_phi[j][qp] / n);
  const RealTensorValue dgrad_P = outer_product(e, _grad_phi[j][qp]);
  const RealTensorValue dgrad_f = (dgrad_P - outer_product(df, _grad_P[qp].transpose() * f) -
                                   outer_product(f, _grad_P[qp].transpose() * df) -
                                   outer_product(f, dgrad_P.transpose() * f)) / n -
                                  _grad_f[qp] * (dnorm / n);
  return torqueVariation(qp, RealVectorValue(), _sign * lifshitzField(qp, _L[qp], _grad_L[qp], df, dgrad_f));
}

void
AFMHomogeneousAsymSpinCurrent::precalculateResidual()
{
  computeState();
  _residual_qp.resize(_qrule->n_points());
  for (const auto qp : index_range(_residual_qp))
  {
    const RealVectorValue mxB = _m[qp].cross(_B[qp]);
    _residual_qp[qp] = _g0mu0Ms[qp] / (1.0 + Utility::pow<2>(_alpha[qp])) *
                       (mxB + _alpha[qp] * _m[qp].cross(mxB))(_component);
  }
}

void
AFMHomogeneousAsymSpinCurrent::precalculateJacobian()
{
  computeState();
  _jacobian_jqp.assign(_phi.size(), std::vector<Real>(_qrule->n_points()));
  for (const auto j : index_range(_jacobian_jqp))
    for (const auto qp : index_range(_jacobian_jqp[j]))
      _jacobian_jqp[j][qp] = magneticJacobian(qp, j, _mag_sub, _component);
}

void
AFMHomogeneousAsymSpinCurrent::precalculateOffDiagJacobian(unsigned int jvar)
{
  computeState();
  _jacobian_jqp.assign(_phi.size(), std::vector<Real>(_qrule->n_points(), 0.0));
  for (const auto comp : make_range(3u))
    for (const auto j : index_range(_jacobian_jqp))
      for (const auto qp : index_range(_jacobian_jqp[j]))
      {
        if (jvar == _mag1_var[comp])
          _jacobian_jqp[j][qp] = magneticJacobian(qp, j, 0, comp);
        else if (jvar == _mag2_var[comp])
          _jacobian_jqp[j][qp] = magneticJacobian(qp, j, 1, comp);
        else if (jvar == _polar_var[comp])
          _jacobian_jqp[j][qp] = polarJacobian(qp, j, comp);
      }
}

Real
AFMHomogeneousAsymSpinCurrent::computeQpResidual()
{
  return _test[_i][_qp] * _residual_qp[_qp];
}

Real
AFMHomogeneousAsymSpinCurrent::computeQpJacobian()
{
  return _test[_i][_qp] * _jacobian_jqp[_j][_qp];
}

Real
AFMHomogeneousAsymSpinCurrent::computeQpOffDiagJacobian(unsigned int /*jvar*/)
{
  return _test[_i][_qp] * _jacobian_jqp[_j][_qp];
}
