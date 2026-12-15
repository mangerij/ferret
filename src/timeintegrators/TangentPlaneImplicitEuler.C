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

#include "TangentPlaneImplicitEuler.h"
#include "FEProblem.h"
#include "NonlinearSystemBase.h"
#include "AuxiliarySystem.h"
#include "MooseMesh.h"

#include "libmesh/dof_map.h"

registerMooseObject("FerretApp", TangentPlaneImplicitEuler);

InputParameters
TangentPlaneImplicitEuler::validParams()
{
  InputParameters params = ImplicitEuler::validParams();
  params.addClassDescription(
      "Norm-preserving implicit midpoint step for the LLG equation. The nonlinear unknown is the "
      "midpoint w = (m_new + m_old)/2; u_dot = 2 (w - m_old)/dt for the w variables (use "
      "TangentPlaneMassLLG or MassLumpedTimeDerivative kernels) and the radial part of the torque residual is removed at "
      "every node, so that m_new = 2 w - m_old keeps unit length without a projection. Not to be used with LLB objects!");
  params.addRequiredParam<std::vector<VariableName>>(
      "magnetization", "The three nonlinear variables holding the midpoint magnetization w");
  params.addRequiredParam<std::vector<VariableName>>(
      "magnetization_old",
      "The three auxiliary variables holding m_old (the magnetization at the start of the step, "
      "frozen during the solve, e.g. a CopyValueAux executed on timestep_begin)");
  params.addParam<TagName>(
      "torque_tag",
      "",
      "Optional vector tag holding only the torque residual. If empty the whole non-time residual "
      "of the magnetization variables is projected (time term in TimeKernels).");
  return params;
}

TangentPlaneImplicitEuler::TangentPlaneImplicitEuler(const InputParameters & parameters)
  : ImplicitEuler(parameters),
    _w_names(getParam<std::vector<VariableName>>("magnetization")),
    _m_old_names(getParam<std::vector<VariableName>>("magnetization_old")),
    _torque_tag(getParam<TagName>("torque_tag")),
    _dofs_built_step(-1)
{
  if (_w_names.size() != 3)
    paramError("magnetization", "Exactly three variables are required");
  if (_m_old_names.size() != 3)
    paramError("magnetization_old", "Exactly three variables are required");
  if (_var_restriction)
    paramError("variables", "Variable restriction is not supported by this time integrator");
}

void
TangentPlaneImplicitEuler::buildNodeDofs()
{
  _w_dofs.clear();
  _m_old_dofs.clear();
  _dofs_built_step = _t_step;

  // MOOSE also attaches the time integrator to the auxiliary system: act on nonlinear systems only
  if (!dynamic_cast<NonlinearSystemBase *>(&_sys))
    return;

  auto & nl_sys = _sys.system();
  auto & aux_sys = _fe_problem.getAuxiliarySystem().system();
  const auto & dof_map = nl_sys.get_dof_map();

  std::array<unsigned int, 3> w_num, m_old_num;
  for (unsigned int c = 0; c < 3; ++c)
  {
    if (!nl_sys.has_variable(_w_names[c]))
      paramError("magnetization", "'", _w_names[c], "' is not a nonlinear variable");
    if (!aux_sys.has_variable(_m_old_names[c]))
      paramError("magnetization_old", "'", _m_old_names[c], "' is not an auxiliary variable");
    w_num[c] = nl_sys.variable_number(_w_names[c]);
    m_old_num[c] = aux_sys.variable_number(_m_old_names[c]);
  }

  const auto nl_n = nl_sys.number();
  const auto aux_n = aux_sys.number();
  const auto pid = processor_id();

  for (const auto & node : _fe_problem.mesh().getMesh().local_node_ptr_range())
  {
    if (node->n_dofs(nl_n, w_num[0]) == 0)
      continue;

    std::array<dof_id_type, 3> wd, md;
    bool usable = true;
    for (unsigned int c = 0; c < 3; ++c)
    {
      if (node->n_dofs(nl_n, w_num[c]) != 1 || node->n_dofs(aux_n, m_old_num[c]) != 1)
        mooseError("TangentPlaneImplicitEuler: the magnetization and magnetization_old variables "
                   "must be first-order nodal (one dof per node) on the same nodes");
      wd[c] = node->dof_number(nl_n, w_num[c], 0);
      md[c] = node->dof_number(aux_n, m_old_num[c], 0);
      // hanging-node rows are replaced by their constraint equations: leave them alone
      if (dof_map.is_constrained_dof(wd[c]) || dof_map.dof_owner(wd[c]) != pid)
        usable = false;
    }
    if (usable)
    {
      _w_dofs.push_back(wd);
      _m_old_dofs.push_back(md);
    }
  }
}

void
TangentPlaneImplicitEuler::preSolve()
{
  ImplicitEuler::preSolve();
  // the mesh (and with it the dof numbering) can change between steps
  buildNodeDofs();
}

void
TangentPlaneImplicitEuler::computeTimeDerivatives()
{
  // u_dot = (u - u_old)/dt everywhere, du_dot_du = 2/dt (only TimeKernels on w use it)
  ImplicitEuler::computeTimeDerivatives();

  if (_dofs_built_step != _t_step)
    buildNodeDofs();

  NumericVector<Number> & u_dot = *_sys.solutionUDot();
  const NumericVector<Number> & m_old = *_fe_problem.getAuxiliarySystem().currentSolution();
  const Real two_over_dt = 2.0 / _dt;

  for (const auto i : index_range(_w_dofs))
    for (unsigned int c = 0; c < 3; ++c)
      u_dot.set(_w_dofs[i][c],
                two_over_dt * ((*_solution)(_w_dofs[i][c]) - m_old(_m_old_dofs[i][c])));
  // close() also updates the ghost entries read by the element loops
  u_dot.close();
}

void
TangentPlaneImplicitEuler::computeADTimeDerivatives(ADReal & /*ad_u_dot*/,
                                                    const dof_id_type & /*dof*/,
                                                    ADReal & /*ad_u_dotdot*/) const
{
  mooseError("TangentPlaneImplicitEuler does not support AD time kernels; use "
             "MassLumpedTimeDerivative on the magnetization variables");
}

void
TangentPlaneImplicitEuler::postResidual(NumericVector<Number> & residual)
{
  residual += *_Re_time;
  residual += *_Re_non_time;

  const NumericVector<Number> & torque =
      _torque_tag.empty() ? *_Re_non_time
                          : _nl->getVector(_fe_problem.getVectorTagID(_torque_tag));

  // remove the component of the nodal torque residual along the midpoint direction n = w/|w|
  for (const auto & wd : _w_dofs)
  {
    Real w[3], t[3];
    for (unsigned int c = 0; c < 3; ++c)
    {
      w[c] = (*_solution)(wd[c]);
      t[c] = torque(wd[c]);
    }
    const Real w2 = w[0] * w[0] + w[1] * w[1] + w[2] * w[2];
    if (w2 <= 0.0)
      continue;
    const Real s = (t[0] * w[0] + t[1] * w[1] + t[2] * w[2]) / w2;
    for (unsigned int c = 0; c < 3; ++c)
      residual.add(wd[c], -s * w[c]);
  }
  residual.close();
}
