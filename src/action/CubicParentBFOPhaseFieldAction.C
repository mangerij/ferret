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

#include "CubicParentBFOPhaseFieldAction.h"
#include "Factory.h"
#include "FEProblem.h"

#include <algorithm>
#include <iomanip>
#include <sstream>

registerMooseAction("FerretApp", CubicParentBFOPhaseFieldAction, "add_variable");
registerMooseAction("FerretApp", CubicParentBFOPhaseFieldAction, "add_aux_variable");
registerMooseAction("FerretApp", CubicParentBFOPhaseFieldAction, "add_aux_kernel");
registerMooseAction("FerretApp", CubicParentBFOPhaseFieldAction, "add_kernel");
registerMooseAction("FerretApp", CubicParentBFOPhaseFieldAction, "add_bc");
registerMooseAction("FerretApp", CubicParentBFOPhaseFieldAction, "add_material");
registerMooseAction("FerretApp", CubicParentBFOPhaseFieldAction, "add_postprocessor");
registerMooseAction("FerretApp", CubicParentBFOPhaseFieldAction, "add_corrector");

namespace
{
const std::vector<std::string> alpha_names = {"alpha1",
                                              "alpha11",
                                              "alpha12",
                                              "alpha111",
                                              "alpha112",
                                              "alpha123",
                                              "alpha1111",
                                              "alpha1112",
                                              "alpha1122",
                                              "alpha1123"};
const std::vector<std::string> beta_names = {"beta1",
                                             "beta11",
                                             "beta12",
                                             "beta111",
                                             "beta112",
                                             "beta123",
                                             "beta1111",
                                             "beta1112",
                                             "beta1122",
                                             "beta1123"};
const std::vector<std::string> t_names = {
    "t1111",       "t1122",       "t1212",       "t42111111",   "t24111111",   "t42111122",
    "t24112222",   "t42112233",   "t24112233",   "t42112211",   "t24111122",   "t42111212",
    "t42123312",   "t24121112",   "t24121233",   "t6211111111", "t2611111111", "t6211111122",
    "t2611222222", "t4411111111", "t4411112222"};

Real
namedValue(const std::vector<std::string> & names,
           const std::vector<Real> & values,
           const std::string & name)
{
  const auto it = std::find(names.begin(), names.end(), name);
  if (it == names.end())
    mooseError("CubicParentBFOPhaseFieldAction: coefficient '", name, "' is missing.");
  return values[std::distance(names.begin(), it)];
}
}

InputParameters
CubicParentBFOPhaseFieldAction::validParams()
{
  InputParameters params = Action::validParams();
  params.addClassDescription(
      "Set up a BiFeO3-type problem on the cubic parent stack. 'polar_elastic': the polarization "
      "P and the antiphase octahedral tilt A with their Landau, gradient, P-A coupling and "
      "electro- and rotostrictive terms. 'polar_elastic_gafm' adds a G-type two-sublattice "
      "antiferromagnet (superexchange, DM canting set by A, easy-plane anisotropy set by P, "
      "cubic anisotropy, exchange stiffness) with its forces on P and A. "
      "'polar_elastic_cycloidal' adds the spin-flexoelectric (Lifshitz) term that makes the "
      "cycloid. The strain calculator, stress divergence and mechanical boundary conditions are "
      "left to the input; list 'ferro roto' in their 'eigenstrain_names'.");

  MooseEnum model("polar_elastic polar_elastic_gafm polar_elastic_cycloidal");
  params.addRequiredParam<MooseEnum>("model", model, "Which model to set up.");
  MooseEnum lattice("live frozen", "live");
  params.addParam<MooseEnum>(
      "lattice",
      lattice,
      "'live': P and A are solved for. 'frozen' (magnetic models only): P and A are auxiliary "
      "variables held at their initial conditions and only the magnetism is solved for.");

  params.addParam<std::vector<NonlinearVariableName>>(
      "polar_vars",
      std::vector<NonlinearVariableName>{"polar_x", "polar_y", "polar_z"},
      "The three polarization components.");
  params.addParam<std::vector<NonlinearVariableName>>(
      "tilt_vars",
      std::vector<NonlinearVariableName>{"antiphase_A_x", "antiphase_A_y", "antiphase_A_z"},
      "The three antiphase tilt components.");
  params.addParam<std::vector<NonlinearVariableName>>(
      "mag1_vars",
      std::vector<NonlinearVariableName>{"mag1_x", "mag1_y", "mag1_z"},
      "The three components of the first magnetic sublattice.");
  params.addParam<std::vector<NonlinearVariableName>>(
      "mag2_vars",
      std::vector<NonlinearVariableName>{"mag2_x", "mag2_y", "mag2_z"},
      "The three components of the second magnetic sublattice.");
  params.addParam<NonlinearVariableName>(
      "potential_var", "potential_E_int", "The internal electrostatic potential variable.");
  params.addCoupledVar("displacements",
                       "The displacement variables. When given, the P<-u and A<-u Jacobian blocks "
                       "of the elastic kernels are assembled.");
  params.addCoupledVar("global_strain",
                       "The scalar global strain variable, if any. When given, the P<-strain and "
                       "A<-strain Jacobian blocks of the elastic kernels are assembled.");

  params.addParam<bool>("electrostatics",
                        false,
                        "Solve Poisson's equation for the potential and couple it to P.");
  params.addParam<bool>(
      "elastic", true, "Couple P and A to the strain through the electro- and rotostrictive energy.");
  params.addParam<bool>(
      "fold_strain_cross_term",
      true,
      "The elastic kernels subtract only their own eigenstrain, so the strain-mediated cross term "
      "C:(Q.PP):(R.AA) is supplied by neither. When true, it is computed from C, Q and R and added "
      "to t1111, t1122 and t1212 ('t_ijkl_val' are then the couplings without it), and Ftotal "
      "subtracts it again ('Ffold') so that it is not counted twice.");
  params.addParam<bool>("time_dependence",
                        true,
                        "Add the time derivatives of P, A and the magnetization (relaxational "
                        "dynamics for P and A, LLG for the magnetization).");
  params.addParam<Real>("polar_time_scale", 1.0, "Time scale (inverse mobility) of P.");
  params.addParam<Real>("tilt_time_scale", 1.0, "Time scale (inverse mobility) of A.");
  params.addParam<bool>("add_variables", true, "Add the variables the model needs.");
  params.addParam<bool>("add_elastic_materials",
                        true,
                        "Also add ComputeElasticityTensor and ComputeLinearElasticStress from "
                        "'C_ij_val'. Turn off to supply your own.");
  params.addParam<bool>("add_postprocessors", true, "Add the free energy postprocessors.");

  params.addParam<bool>("exchange_stiffness",
                        true,
                        "Magnetic models: add the exchange stiffness (gradient) terms. Needs 'Ae' "
                        "and 'g0' in 'mag_props'.");
  params.addParam<bool>("longitudinal_llb",
                        false,
                        "Magnetic models: add the longitudinal LLB term. Needs 'alpha_long'.");
  params.addParam<bool>("renormalize",
                        true,
                        "Magnetic models: renormalize both sublattices to unit length at the end "
                        "of every time step.");
  params.addParam<std::vector<BoundaryName>>(
      "free_surface_boundaries",
      "Cycloidal model: boundaries that carry the natural boundary condition of the Lifshitz "
      "term (free surfaces). Leave out for periodic problems.");

  params.addParam<std::vector<std::string>>(
      "alpha_ijkl", alpha_names, "Names of the Landau coefficients of P.");
  params.addParam<std::vector<Real>>("alpha_ijkl_val",
                                             "Values of the Landau coefficients of P.");
  params.addParam<std::vector<std::string>>(
      "beta_ijkl", beta_names, "Names of the Landau coefficients of A.");
  params.addParam<std::vector<Real>>("beta_ijkl_val",
                                             "Values of the Landau coefficients of A.");
  params.addParam<std::vector<std::string>>(
      "t_ijkl", t_names, "Names of the P-A coupling coefficients.");
  params.addParam<std::vector<Real>>("t_ijkl_val",
                                             "Values of the P-A coupling coefficients.");
  params.addParam<std::vector<std::string>>(
      "G_ij",
      std::vector<std::string>{"G110", "G11_G110", "G12_G110", "G44_G110", "G44P_G110"},
      "Names of the gradient coefficients of P.");
  params.addParam<std::vector<Real>>("G_ij_val", "Values of the gradient coefficients of P.");
  params.addParam<std::vector<std::string>>(
      "H_ij",
      std::vector<std::string>{"H110", "H11_H110", "H12_H110", "H44_H110", "H44P_H110"},
      "Names of the gradient coefficients of A.");
  params.addParam<std::vector<Real>>("H_ij_val", "Values of the gradient coefficients of A.");
  params.addParam<std::vector<std::string>>("Q_ij",
                                            std::vector<std::string>{"Q11", "Q12", "Q44"},
                                            "Names of the electrostrictive coefficients.");
  params.addParam<std::vector<Real>>(
      "Q_ij_val",
      "Values of the electrostrictive coefficients. Q44 is a tensor component (half the Voigt value).");
  params.addParam<std::vector<std::string>>("R_ij",
                                            std::vector<std::string>{"R11", "R12", "R44"},
                                            "Names of the rotostrictive coefficients.");
  params.addParam<std::vector<Real>>(
      "R_ij_val",
      "Values of the rotostrictive coefficients. R44 is a tensor component (half the Voigt value).");
  params.addParam<std::vector<std::string>>("C_ij",
                                            std::vector<std::string>{"C11", "C12", "C44"},
                                            "Names of the cubic elastic stiffnesses.");
  params.addParam<std::vector<Real>>("C_ij_val", "Values of the cubic elastic stiffnesses.");
  params.addParam<std::vector<Real>>("permittivity_val",
                                     "Background permittivity (needed with 'electrostatics').");
  params.addParam<std::vector<std::string>>(
      "mag_props",
      "Magnetic models: names of the magnetic material properties. Always needed: alpha "
      "g0mu0Ms Ms De D0 K1 K1c Kt; with 'exchange_stiffness' also Ae g0; with 'longitudinal_llb' "
      "alpha_long; for the cycloidal model beta.");
  params.addParam<std::vector<Real>>("mag_props_val",
                                     "Magnetic models: values of the magnetic material properties.");

  params.addParam<Real>("len_scale", 1.0, "The length scale of the unit.");
  params.addParam<Real>("energy_scale", 1.0, "The energy scale of the postprocessors.");
  params.addParam<std::vector<SubdomainName>>(
      "block", "The blocks this action operates on. Defaults to the whole mesh.");
  return params;
}

CubicParentBFOPhaseFieldAction::CubicParentBFOPhaseFieldAction(const InputParameters & params)
  : Action(params),
    _model(static_cast<Model>(static_cast<int>(getParam<MooseEnum>("model")))),
    _magnetic(_model != Model::POLAR_ELASTIC),
    _cycloidal(_model == Model::POLAR_ELASTIC_CYCLOIDAL),
    _frozen(getParam<MooseEnum>("lattice") == "frozen"),
    _polar_vars(getParam<std::vector<NonlinearVariableName>>("polar_vars")),
    _tilt_vars(getParam<std::vector<NonlinearVariableName>>("tilt_vars")),
    _mag1_vars(getParam<std::vector<NonlinearVariableName>>("mag1_vars")),
    _mag2_vars(getParam<std::vector<NonlinearVariableName>>("mag2_vars")),
    _potential_var(getParam<NonlinearVariableName>("potential_var")),
    _electrostatics(getParam<bool>("electrostatics")),
    _elastic(getParam<bool>("elastic") && !_frozen),
    _fold(getParam<bool>("fold_strain_cross_term") && _elastic),
    _time_dependence(getParam<bool>("time_dependence")),
    _add_variables(getParam<bool>("add_variables")),
    _add_elastic_materials(getParam<bool>("add_elastic_materials")),
    _add_postprocessors(getParam<bool>("add_postprocessors")),
    _exchange_stiffness(getParam<bool>("exchange_stiffness")),
    _longitudinal_llb(getParam<bool>("longitudinal_llb")),
    _renormalize(getParam<bool>("renormalize"))
{
  for (const std::string name : {"polar_vars", "tilt_vars", "mag1_vars", "mag2_vars"})
  {
    const auto n = getParam<std::vector<NonlinearVariableName>>(name).size();
    if (n != 3)
      paramError(name, "Exactly 3 names are needed (got ", n, ").");
  }

  if (_frozen && !_magnetic)
    paramError("lattice", "A frozen lattice leaves nothing to solve in the 'polar_elastic' model.");
  if (_frozen && _electrostatics)
    paramError("electrostatics", "Not available with a frozen lattice.");
  if (isParamValid("free_surface_boundaries") && !_cycloidal)
    paramError("free_surface_boundaries", "Only used by the 'polar_elastic_cycloidal' model.");

  for (const auto & group : {std::make_pair("alpha_ijkl", "alpha_ijkl_val"),
                             std::make_pair("beta_ijkl", "beta_ijkl_val"),
                             std::make_pair("t_ijkl", "t_ijkl_val"),
                             std::make_pair("G_ij", "G_ij_val"),
                             std::make_pair("H_ij", "H_ij_val")})
  {
    if (!isParamValid(group.second))
    {
      if (!_frozen)
        paramError(group.second, "Required unless the lattice is frozen.");
      continue;
    }
    if (getParam<std::vector<std::string>>(group.first).size() !=
        getParam<std::vector<Real>>(group.second).size())
      paramError(group.second, "Must have the same number of entries as '", group.first, "'.");
  }

  if (_elastic)
    for (const auto & group : {std::make_pair("Q_ij", "Q_ij_val"),
                               std::make_pair("R_ij", "R_ij_val"),
                               std::make_pair("C_ij", "C_ij_val")})
    {
      if (!isParamValid(group.second))
        paramError(group.second, "Required when 'elastic' is true.");
      if (getParam<std::vector<std::string>>(group.first).size() !=
          getParam<std::vector<Real>>(group.second).size())
        paramError(group.second, "Must have the same number of entries as '", group.first, "'.");
    }

  if (_electrostatics && !isParamValid("permittivity_val"))
    paramError("permittivity_val", "Required when 'electrostatics' is true.");

  if (_magnetic)
  {
    if (!isParamValid("mag_props") || !isParamValid("mag_props_val"))
      paramError("mag_props", "'mag_props' and 'mag_props_val' are required by the magnetic models.");
    const auto & names = getParam<std::vector<std::string>>("mag_props");
    if (names.size() != getParam<std::vector<Real>>("mag_props_val").size())
      paramError("mag_props_val", "Must have the same number of entries as 'mag_props'.");

    std::vector<std::string> needed = {"alpha", "g0mu0Ms", "Ms", "De", "D0", "K1", "K1c", "Kt"};
    if (_exchange_stiffness)
      needed.insert(needed.end(), {"Ae", "g0"});
    if (_longitudinal_llb)
      needed.push_back("alpha_long");
    if (_cycloidal)
      needed.push_back("beta");
    std::string missing;
    for (const auto & n : needed)
      if (std::find(names.begin(), names.end(), n) == names.end())
        missing += " " + n;
    if (!missing.empty())
      paramError("mag_props", "Missing magnetic properties:", missing);
  }
}

void
CubicParentBFOPhaseFieldAction::setBlock(InputParameters & params) const
{
  if (isParamValid("block"))
    params.set<std::vector<SubdomainName>>("block") = getParam<std::vector<SubdomainName>>("block");
}

void
CubicParentBFOPhaseFieldAction::setPolarCoupling(InputParameters & params) const
{
  params.set<std::vector<VariableName>>("polar_x") = {_polar_vars[0]};
  params.set<std::vector<VariableName>>("polar_y") = {_polar_vars[1]};
  params.set<std::vector<VariableName>>("polar_z") = {_polar_vars[2]};
}

void
CubicParentBFOPhaseFieldAction::setTiltCoupling(InputParameters & params) const
{
  params.set<std::vector<VariableName>>("antiphase_A_x") = {_tilt_vars[0]};
  params.set<std::vector<VariableName>>("antiphase_A_y") = {_tilt_vars[1]};
  params.set<std::vector<VariableName>>("antiphase_A_z") = {_tilt_vars[2]};
}

void
CubicParentBFOPhaseFieldAction::setMagCoupling(InputParameters & params) const
{
  const std::vector<std::string> xyz = {"_x", "_y", "_z"};
  for (unsigned int k = 0; k < 3; ++k)
  {
    params.set<std::vector<VariableName>>("mag1" + xyz[k]) = {_mag1_vars[k]};
    params.set<std::vector<VariableName>>("mag2" + xyz[k]) = {_mag2_vars[k]};
  }
}

void
CubicParentBFOPhaseFieldAction::setSublatticeCoupling(InputParameters & params,
                                                      unsigned int sub) const
{
  const auto & vars = sub == 0 ? _mag1_vars : _mag2_vars;
  params.set<std::vector<VariableName>>("mag_x") = {vars[0]};
  params.set<std::vector<VariableName>>("mag_y") = {vars[1]};
  params.set<std::vector<VariableName>>("mag_z") = {vars[2]};
}

void
CubicParentBFOPhaseFieldAction::addConstantMaterial(const std::vector<std::string> & names,
                                                    const std::vector<Real> & values,
                                                    const std::string & object_name)
{
  InputParameters params = _factory.getValidParams("GenericConstantMaterial");
  params.set<std::vector<std::string>>("prop_names") = names;
  params.set<std::vector<Real>>("prop_values") = values;
  setBlock(params);
  _problem->addMaterial("GenericConstantMaterial", object_name, params);
}

void
CubicParentBFOPhaseFieldAction::addComponentKernel(const std::string & type,
                                                   const std::string & name,
                                                   const NonlinearVariableName & var,
                                                   unsigned int comp,
                                                   bool polar,
                                                   bool tilt,
                                                   bool mag,
                                                   int mag_sub)
{
  InputParameters params = _factory.getValidParams(type);
  params.set<NonlinearVariableName>("variable") = var;
  params.set<unsigned int>("component") = comp;
  if (polar)
    setPolarCoupling(params);
  if (tilt)
    setTiltCoupling(params);
  if (mag)
    setMagCoupling(params);
  if (mag_sub >= 0)
    params.set<unsigned int>("mag_sub") = mag_sub;
  setBlock(params);
  _problem->addKernel(type, name + "_" + Moose::stringify(comp), params);
}

void
CubicParentBFOPhaseFieldAction::addEnergyPostprocessor(const std::string & type,
                                                       const PostprocessorName & name,
                                                       InputParameters & params,
                                                       std::vector<PostprocessorName> & sum,
                                                       std::vector<Real> & coefs,
                                                       Real coef)
{
  if (params.have_parameter<Real>("energy_scale"))
    params.set<Real>("energy_scale") = getParam<Real>("energy_scale");
  params.set<ExecFlagEnum>("execute_on") = {EXEC_INITIAL, EXEC_TIMESTEP_END};
  setBlock(params);
  _problem->addPostprocessor(type, name, params);
  sum.push_back(name);
  coefs.push_back(coef);
}

void
CubicParentBFOPhaseFieldAction::foldCoefficients(Real & a, Real & b, Real & c) const
{
  const auto & cn = getParam<std::vector<std::string>>("C_ij");
  const auto & cv = getParam<std::vector<Real>>("C_ij_val");
  const auto & qn = getParam<std::vector<std::string>>("Q_ij");
  const auto & qv = getParam<std::vector<Real>>("Q_ij_val");
  const auto & rn = getParam<std::vector<std::string>>("R_ij");
  const auto & rv = getParam<std::vector<Real>>("R_ij_val");
  const Real C11 = namedValue(cn, cv, "C11"), C12 = namedValue(cn, cv, "C12"),
             C44 = namedValue(cn, cv, "C44");
  const Real Q11 = namedValue(qn, qv, "Q11"), Q12 = namedValue(qn, qv, "Q12"),
             Q44 = namedValue(qn, qv, "Q44");
  const Real R11 = namedValue(rn, rv, "R11"), R12 = namedValue(rn, rv, "R12"),
             R44 = namedValue(rn, rv, "R44");

  // sigma_P = C : (Q.PP) for P = (1, 0, 0): (C11 Q11 + 2 C12 Q12, C12 Q11 + C11 Q12 + C12 Q12, same)
  const Real s1 = C11 * Q11 + 2.0 * C12 * Q12;
  const Real s2 = C12 * Q11 + (C11 + C12) * Q12;
  a = s1 * R11 + 2.0 * s2 * R12;      // Px^2 Ax^2
  b = s1 * R12 + s2 * (R11 + R12);    // Px^2 Ay^2
  c = 4.0 * C44 * Q44 * R44;          // Px Py Ax Ay (tensor shear components)
}

std::vector<Real>
CubicParentBFOPhaseFieldAction::tValues() const
{
  std::vector<Real> t = getParam<std::vector<Real>>("t_ijkl_val");
  if (!_fold)
    return t;

  Real a, b, c;
  foldCoefficients(a, b, c);
  const auto & names = getParam<std::vector<std::string>>("t_ijkl");
  const std::vector<std::pair<std::string, Real>> add = {{"t1111", a}, {"t1122", b}, {"t1212", c}};
  for (const auto & [n, v] : add)
  {
    const auto it = std::find(names.begin(), names.end(), n);
    if (it == names.end())
      paramError("t_ijkl", "'", n, "' is needed to fold in the strain-mediated cross term.");
    t[std::distance(names.begin(), it)] += v;
  }
  return t;
}

void
CubicParentBFOPhaseFieldAction::act()
{
  const bool live = !_frozen;
  const std::vector<std::string> xyz = {"x", "y", "z"};
  const std::vector<NonlinearVariableName> neel = {"neel_L_x", "neel_L_y", "neel_L_z"};
  const bool neel_aux = _magnetic && _exchange_stiffness && _add_postprocessors;

  if (_current_task == "add_variable" && _add_variables)
  {
    InputParameters params = _factory.getValidParams("MooseVariable");
    params.set<MooseEnum>("order") = "FIRST";
    params.set<MooseEnum>("family") = "LAGRANGE";
    setBlock(params);
    if (live)
    {
      for (const auto & v : _polar_vars)
        _problem->addVariable("MooseVariable", v, params);
      for (const auto & v : _tilt_vars)
        _problem->addVariable("MooseVariable", v, params);
      if (_electrostatics)
        _problem->addVariable("MooseVariable", _potential_var, params);
    }
    if (_magnetic)
    {
      for (const auto & v : _mag1_vars)
        _problem->addVariable("MooseVariable", v, params);
      for (const auto & v : _mag2_vars)
        _problem->addVariable("MooseVariable", v, params);
    }
  }

  if (_current_task == "add_aux_variable")
  {
    InputParameters params = _factory.getValidParams("MooseVariable");
    params.set<MooseEnum>("order") = "FIRST";
    params.set<MooseEnum>("family") = "LAGRANGE";
    setBlock(params);
    if (_frozen && _add_variables)
    {
      for (const auto & v : _polar_vars)
        _problem->addAuxVariable("MooseVariable", v, params);
      for (const auto & v : _tilt_vars)
        _problem->addAuxVariable("MooseVariable", v, params);
    }
    if (neel_aux)
      for (const auto & v : neel)
        _problem->addAuxVariable("MooseVariable", v, params);
    if (_elastic && _add_postprocessors)
    {
      InputParameters cparams = _factory.getValidParams("MooseVariableConstMonomial");
      cparams.set<MooseEnum>("order") = "CONSTANT";
      cparams.set<MooseEnum>("family") = "MONOMIAL";
      setBlock(cparams);
      _problem->addAuxVariable("MooseVariableConstMonomial", "f_el", cparams);
    }
  }

  if (_current_task == "add_aux_kernel")
  {
    if (neel_aux)
      for (unsigned int k = 0; k < 3; ++k)
      {
        InputParameters params = _factory.getValidParams("ParsedAux");
        params.set<AuxVariableName>("variable") = neel[k];
        params.set<std::vector<VariableName>>("coupled_variables") = {_mag1_vars[k], _mag2_vars[k]};
        params.set<std::string>("expression") = _mag1_vars[k] + " - " + _mag2_vars[k];
        params.set<ExecFlagEnum>("execute_on") = {EXEC_INITIAL, EXEC_TIMESTEP_END};
        setBlock(params);
        _problem->addAuxKernel("ParsedAux", "bfo_neel_L_" + xyz[k], params);
      }
    if (_elastic && _add_postprocessors)
    {
      InputParameters params = _factory.getValidParams("ElasticEnergyAux");
      params.set<AuxVariableName>("variable") = "f_el";
      params.set<ExecFlagEnum>("execute_on") = {EXEC_INITIAL, EXEC_TIMESTEP_END};
      setBlock(params);
      _problem->addAuxKernel("ElasticEnergyAux", "bfo_f_el", params);
    }
  }

  if (_current_task == "add_kernel")
  {
    for (unsigned int k = 0; k < 3; ++k)
    {
      if (live)
      {
        // polarization
        const auto & p = _polar_vars[k];
        if (_time_dependence)
        {
          InputParameters params = _factory.getValidParams("TimeDerivativeScaled");
          params.set<NonlinearVariableName>("variable") = p;
          params.set<Real>("time_scale") = getParam<Real>("polar_time_scale");
          setBlock(params);
          _problem->addKernel("TimeDerivativeScaled", "bfo_P_time_" + xyz[k], params);
        }
        addComponentKernel("BulkEnergyDerivativeEighth", "bfo_P_bulk", p, k, true, false, false);
        addComponentKernel("WallEnergyDerivative", "bfo_P_grad", p, k, true, false, false);
        addComponentKernel(
            "RotoPolarCoupledEnergyPolarDerivativeAlt", "bfo_P_coupled", p, k, true, true, false);
        if (_magnetic)
          addComponentKernel(
              "AFMEasyPlaneAnisotropyPolarDerivative", "bfo_P_easyplane", p, k, true, false, true);
        if (_cycloidal)
          addComponentKernel("AFMHomogeneousAsymSpinCurrentPolarDerivative",
                             "bfo_P_lifshitz",
                             p,
                             k,
                             true,
                             false,
                             true);

        // tilt
        const auto & a = _tilt_vars[k];
        if (_time_dependence)
        {
          InputParameters params = _factory.getValidParams("TimeDerivativeScaled");
          params.set<NonlinearVariableName>("variable") = a;
          params.set<Real>("time_scale") = getParam<Real>("tilt_time_scale");
          setBlock(params);
          _problem->addKernel("TimeDerivativeScaled", "bfo_A_time_" + xyz[k], params);
        }
        {
          InputParameters params = _factory.getValidParams("RotoBulkEnergyDerivativeEighthAlt");
          params.set<NonlinearVariableName>("variable") = a;
          params.set<unsigned int>("component") = k;
          params.set<Real>("len_scale") = getParam<Real>("len_scale");
          setTiltCoupling(params);
          setBlock(params);
          _problem->addKernel("RotoBulkEnergyDerivativeEighthAlt", "bfo_A_bulk_" + xyz[k], params);
        }
        addComponentKernel("AFDWallEnergyDerivative", "bfo_A_grad", a, k, false, true, false);
        addComponentKernel(
            "RotoPolarCoupledEnergyDistortDerivativeAlt", "bfo_A_coupled", a, k, true, true, false);
        if (_magnetic)
          addComponentKernel(
              "AFMSublatticeDMInteractionTiltDerivative", "bfo_A_dmi", a, k, false, false, true);

        // electro- and rotostriction
        if (_elastic)
          for (const auto & [type, var, name] :
               {std::make_tuple("CubicParentElasticPDerivative", p, "bfo_P_elastic_"),
                std::make_tuple("CubicParentElasticADerivative", a, "bfo_A_elastic_")})
          {
            InputParameters params = _factory.getValidParams(type);
            params.set<NonlinearVariableName>("variable") = var;
            params.set<unsigned int>("component") = k;
            if (std::string(type) == "CubicParentElasticPDerivative")
              setPolarCoupling(params);
            else
              setTiltCoupling(params);
            if (isParamValid("displacements"))
              params.set<std::vector<VariableName>>("displacements") =
                  getParam<std::vector<VariableName>>("displacements");
            if (isParamValid("global_strain"))
              params.set<std::vector<VariableName>>("global_strain") =
                  getParam<std::vector<VariableName>>("global_strain");
            setBlock(params);
            _problem->addKernel(type, name + xyz[k], params);
          }

        if (_electrostatics)
        {
          InputParameters params = _factory.getValidParams("PolarElectricPStrong");
          params.set<NonlinearVariableName>("variable") = p;
          params.set<unsigned int>("component") = k;
          params.set<std::vector<VariableName>>("potential_E_int") = {_potential_var};
          params.set<Real>("len_scale") = getParam<Real>("len_scale");
          setBlock(params);
          _problem->addKernel("PolarElectricPStrong", "bfo_P_field_" + xyz[k], params);
        }
      }

      if (_magnetic)
        for (unsigned int sub = 0; sub < 2; ++sub)
        {
          const auto & m = sub == 0 ? _mag1_vars[k] : _mag2_vars[k];
          const std::string s = "bfo_m" + Moose::stringify(sub + 1);
          if (_time_dependence)
          {
            InputParameters params = _factory.getValidParams("TimeDerivative");
            params.set<NonlinearVariableName>("variable") = m;
            setBlock(params);
            _problem->addKernel("TimeDerivative", s + "_time_" + xyz[k], params);
          }
          addComponentKernel(
              "AFMSublatticeSuperexchange", s + "_superexchange", m, k, false, false, true, sub);
          addComponentKernel("AFMSublatticeDMInteraction", s + "_dmi", m, k, false, true, true, sub);
          addComponentKernel(
              "AFMEasyPlaneAnisotropy", s + "_easyplane", m, k, true, false, true, sub);
          addComponentKernel(
              "AFMSingleIonCubicSixthAnisotropy", s + "_cubic", m, k, false, true, true, sub);
          if (_exchange_stiffness)
          {
            InputParameters params = _factory.getValidParams("ExchangeCartLL");
            params.set<NonlinearVariableName>("variable") = m;
            params.set<unsigned int>("component") = k;
            setSublatticeCoupling(params, sub);
            setBlock(params);
            _problem->addKernel("ExchangeCartLL", s + "_exchange_" + xyz[k], params);
            addComponentKernel("AFMLocalSublatticeExchangeCartLL",
                               s + "_exchange_afm",
                               m,
                               k,
                               false,
                               false,
                               true,
                               sub);
          }
          if (_cycloidal)
            addComponentKernel(
                "AFMHomogeneousAsymSpinCurrent", s + "_lifshitz", m, k, true, false, true, sub);
          if (_longitudinal_llb)
          {
            InputParameters params = _factory.getValidParams("LongitudinalLLB");
            params.set<NonlinearVariableName>("variable") = m;
            params.set<unsigned int>("component") = k;
            setSublatticeCoupling(params, sub);
            setBlock(params);
            _problem->addKernel("LongitudinalLLB", s + "_llb_" + xyz[k], params);
          }
        }
    }

    if (live && _electrostatics)
    {
      {
        InputParameters params = _factory.getValidParams("Electrostatics");
        params.set<NonlinearVariableName>("variable") = _potential_var;
        setBlock(params);
        _problem->addKernel("Electrostatics", "bfo_poisson", params);
      }
      {
        InputParameters params = _factory.getValidParams("PolarElectricEStrong");
        params.set<NonlinearVariableName>("variable") = _potential_var;
        params.set<Real>("len_scale") = getParam<Real>("len_scale");
        setPolarCoupling(params);
        setBlock(params);
        _problem->addKernel("PolarElectricEStrong", "bfo_divP", params);
      }
    }
  }

  if (_current_task == "add_bc" && _cycloidal && isParamValid("free_surface_boundaries"))
    for (unsigned int sub = 0; sub < 2; ++sub)
      for (unsigned int k = 0; k < 3; ++k)
      {
        InputParameters params = _factory.getValidParams("AFMHomogeneousAsymSpinCurrentSurface");
        params.set<NonlinearVariableName>("variable") = sub == 0 ? _mag1_vars[k] : _mag2_vars[k];
        params.set<std::vector<BoundaryName>>("boundary") =
            getParam<std::vector<BoundaryName>>("free_surface_boundaries");
        params.set<unsigned int>("component") = k;
        params.set<unsigned int>("mag_sub") = sub;
        setMagCoupling(params);
        setPolarCoupling(params);
        _problem->addBoundaryCondition("AFMHomogeneousAsymSpinCurrentSurface",
                                       "bfo_m" + Moose::stringify(sub + 1) + "_surface_" + xyz[k],
                                       params);
      }

  if (_current_task == "add_corrector" && _magnetic && _renormalize)
    for (unsigned int sub = 0; sub < 2; ++sub)
    {
      const auto & vars = sub == 0 ? _mag1_vars : _mag2_vars;
      InputParameters params = _factory.getValidParams("PointwiseRenormalizeVector");
      params.set<std::vector<VariableName>>("v") = {vars[0], vars[1], vars[2]};
      params.set<Real>("norm") = 1.0;
      params.set<ExecFlagEnum>("execute_on") = {EXEC_TIMESTEP_END};
      setBlock(params);
      _problem->addUserObject(
          "PointwiseRenormalizeVector", "bfo_renormalize_m" + Moose::stringify(sub + 1), params);
    }

  if (_current_task == "add_material")
  {
    if (live)
    {
      addConstantMaterial(getParam<std::vector<std::string>>("alpha_ijkl"),
                          getParam<std::vector<Real>>("alpha_ijkl_val"),
                          "bfo_landau_P");
      addConstantMaterial(getParam<std::vector<std::string>>("beta_ijkl"),
                          getParam<std::vector<Real>>("beta_ijkl_val"),
                          "bfo_landau_A");
      addConstantMaterial(getParam<std::vector<std::string>>("t_ijkl"), tValues(), "bfo_coupling_PA");
      addConstantMaterial(getParam<std::vector<std::string>>("G_ij"),
                          getParam<std::vector<Real>>("G_ij_val"),
                          "bfo_gradient_P");
      addConstantMaterial(getParam<std::vector<std::string>>("H_ij"),
                          getParam<std::vector<Real>>("H_ij_val"),
                          "bfo_gradient_A");
      if (_electrostatics)
        addConstantMaterial({"permittivity"},
                            getParam<std::vector<Real>>("permittivity_val"),
                            "bfo_permittivity");
    }

    if (_elastic)
    {
      addConstantMaterial(getParam<std::vector<std::string>>("Q_ij"),
                          getParam<std::vector<Real>>("Q_ij_val"),
                          "bfo_electrostriction");
      addConstantMaterial(getParam<std::vector<std::string>>("R_ij"),
                          getParam<std::vector<Real>>("R_ij_val"),
                          "bfo_rotostriction");
      addConstantMaterial(getParam<std::vector<std::string>>("C_ij"),
                          getParam<std::vector<Real>>("C_ij_val"),
                          "bfo_stiffness");
      {
        InputParameters params = _factory.getValidParams("ComputeCubicParentElectrostrictiveStrain");
        params.set<std::string>("eigenstrain_name") = "ferro";
        setPolarCoupling(params);
        setBlock(params);
        _problem->addMaterial("ComputeCubicParentElectrostrictiveStrain", "bfo_ferro", params);
      }
      {
        InputParameters params = _factory.getValidParams("ComputeSpontaneousRotostrictiveStrain");
        params.set<std::string>("eigenstrain_name") = "roto";
        setTiltCoupling(params);
        setBlock(params);
        _problem->addMaterial("ComputeSpontaneousRotostrictiveStrain", "bfo_roto", params);
      }
      if (_add_elastic_materials)
      {
        const auto & cn = getParam<std::vector<std::string>>("C_ij");
        const auto & cv = getParam<std::vector<Real>>("C_ij_val");
        const Real c11 = namedValue(cn, cv, "C11"), c12 = namedValue(cn, cv, "C12"),
                   c44 = namedValue(cn, cv, "C44");
        {
          InputParameters params = _factory.getValidParams("ComputeElasticityTensor");
          params.set<MooseEnum>("fill_method") = "symmetric9";
          params.set<std::vector<Real>>("C_ijkl") = {c11, c12, c12, c11, c12, c11, c44, c44, c44};
          setBlock(params);
          _problem->addMaterial("ComputeElasticityTensor", "bfo_elasticity_tensor", params);
        }
        {
          InputParameters params = _factory.getValidParams("ComputeLinearElasticStress");
          setBlock(params);
          _problem->addMaterial("ComputeLinearElasticStress", "bfo_stress", params);
        }
      }
      if (_fold && _add_postprocessors)
      {
        Real a, b, c;
        foldCoefficients(a, b, c);
        const auto & P = _polar_vars;
        const auto & A = _tilt_vars;
        auto sq = [](const std::string & v) { return v + "^2"; };
        std::ostringstream e;
        e << std::setprecision(17) << a << "*(" << sq(P[0]) << "*" << sq(A[0]) << " + " << sq(P[1])
          << "*" << sq(A[1]) << " + " << sq(P[2]) << "*" << sq(A[2]) << ") + " << b << "*("
          << sq(P[0]) << "*(" << sq(A[1]) << " + " << sq(A[2]) << ") + " << sq(P[1]) << "*("
          << sq(A[0]) << " + " << sq(A[2]) << ") + " << sq(P[2]) << "*(" << sq(A[0]) << " + "
          << sq(A[1]) << ")) + " << c << "*(" << P[0] << "*" << P[1] << "*" << A[0] << "*" << A[1]
          << " + " << P[0] << "*" << P[2] << "*" << A[0] << "*" << A[2] << " + " << P[1] << "*"
          << P[2] << "*" << A[1] << "*" << A[2] << ")";
        InputParameters params = _factory.getValidParams("ParsedMaterial");
        params.set<std::string>("property_name") = "fold_excess";
        params.set<std::vector<VariableName>>("coupled_variables") = {
            P[0], P[1], P[2], A[0], A[1], A[2]};
        params.set<std::string>("expression") = e.str();
        setBlock(params);
        _problem->addMaterial("ParsedMaterial", "bfo_fold_excess", params);
      }
    }

    if (_magnetic)
      addConstantMaterial(getParam<std::vector<std::string>>("mag_props"),
                          getParam<std::vector<Real>>("mag_props_val"),
                          "bfo_magnetic");
  }

  if (_current_task == "add_postprocessor" && _add_postprocessors)
  {
    std::vector<PostprocessorName> total, landau, magnetic;
    std::vector<Real> total_c, landau_c, magnetic_c;

    if (live)
    {
      {
        InputParameters params = _factory.getValidParams("BulkEnergyEighth");
        setPolarCoupling(params);
        addEnergyPostprocessor("BulkEnergyEighth", "Fbulk", params, landau, landau_c);
      }
      {
        InputParameters params = _factory.getValidParams("RotoBulkEnergyEighth");
        setTiltCoupling(params);
        addEnergyPostprocessor("RotoBulkEnergyEighth", "Froto", params, landau, landau_c);
      }
      {
        InputParameters params = _factory.getValidParams("RotoPolarCoupledEnergyEighth");
        setPolarCoupling(params);
        setTiltCoupling(params);
        addEnergyPostprocessor("RotoPolarCoupledEnergyEighth", "Fcoupled", params, landau, landau_c);
      }
      {
        InputParameters params = _factory.getValidParams("LinearCombinationPostprocessor");
        params.set<std::vector<PostprocessorName>>("pp_names") = landau;
        params.set<std::vector<Real>>("pp_coefs") = landau_c;
        params.set<ExecFlagEnum>("execute_on") = {EXEC_INITIAL, EXEC_TIMESTEP_END};
        _problem->addPostprocessor("LinearCombinationPostprocessor", "Flandau", params);
      }
      total = landau;
      total_c = landau_c;
      {
        InputParameters params = _factory.getValidParams("WallEnergy");
        setPolarCoupling(params);
        addEnergyPostprocessor("WallEnergy", "FgP", params, total, total_c);
      }
      {
        InputParameters params = _factory.getValidParams("AFDWallEnergy");
        setTiltCoupling(params);
        addEnergyPostprocessor("AFDWallEnergy", "FgA", params, total, total_c);
      }
      if (_elastic)
      {
        InputParameters params = _factory.getValidParams("ElementIntegralVariablePostprocessor");
        params.set<std::vector<VariableName>>("variable") = {"f_el"};
        addEnergyPostprocessor(
            "ElementIntegralVariablePostprocessor", "Felastic", params, total, total_c);
      }
      if (_fold)
      {
        InputParameters params = _factory.getValidParams("ElementIntegralMaterialProperty");
        params.set<MaterialPropertyName>("mat_prop") = "fold_excess";
        addEnergyPostprocessor(
            "ElementIntegralMaterialProperty", "Ffold", params, total, total_c, -1.0);
      }
      if (_electrostatics)
      {
        InputParameters params = _factory.getValidParams("ElectrostaticEnergy");
        setPolarCoupling(params);
        params.set<std::vector<VariableName>>("potential_E_int") = {_potential_var};
        params.set<Real>("len_scale") = getParam<Real>("len_scale");
        addEnergyPostprocessor("ElectrostaticEnergy", "Fele", params, total, total_c);
      }
    }

    if (_magnetic)
    {
      {
        InputParameters params = _factory.getValidParams("AFMSublatticeSuperexchangeEnergy");
        setMagCoupling(params);
        addEnergyPostprocessor(
            "AFMSublatticeSuperexchangeEnergy", "Fsuper", params, magnetic, magnetic_c);
      }
      {
        InputParameters params = _factory.getValidParams("AFMSublatticeDMIEnergy");
        setMagCoupling(params);
        setTiltCoupling(params);
        addEnergyPostprocessor("AFMSublatticeDMIEnergy", "Fdmi", params, magnetic, magnetic_c);
      }
      for (unsigned int sub = 0; sub < 2; ++sub)
      {
        const std::string n = Moose::stringify(sub + 1);
        {
          InputParameters params = _factory.getValidParams("AFMEasyPlaneAnisotropyEnergy");
          setSublatticeCoupling(params, sub);
          setPolarCoupling(params);
          addEnergyPostprocessor(
              "AFMEasyPlaneAnisotropyEnergy", "Fep" + n, params, magnetic, magnetic_c);
        }
        {
          InputParameters params = _factory.getValidParams("AFMSingleIonCubicSixthAnisotropyEnergy");
          setSublatticeCoupling(params, sub);
          setTiltCoupling(params);
          addEnergyPostprocessor(
              "AFMSingleIonCubicSixthAnisotropyEnergy", "Fsia" + n, params, magnetic, magnetic_c);
        }
        if (_longitudinal_llb)
        {
          InputParameters params = _factory.getValidParams("MagneticExcessLLBEnergy");
          setSublatticeCoupling(params, sub);
          addEnergyPostprocessor(
              "MagneticExcessLLBEnergy", "Fllb" + n, params, magnetic, magnetic_c);
        }
      }
      if (_exchange_stiffness)
      {
        InputParameters params = _factory.getValidParams("AFMExchangeStiffnessEnergy");
        params.set<std::vector<VariableName>>("Neel_L_x") = {neel[0]};
        params.set<std::vector<VariableName>>("Neel_L_y") = {neel[1]};
        params.set<std::vector<VariableName>>("Neel_L_z") = {neel[2]};
        addEnergyPostprocessor("AFMExchangeStiffnessEnergy", "Fexch", params, magnetic, magnetic_c);
      }
      if (_cycloidal)
      {
        InputParameters params = _factory.getValidParams("AFMHomogeneousAsymSpinCurrentEnergy");
        setMagCoupling(params);
        setPolarCoupling(params);
        addEnergyPostprocessor(
            "AFMHomogeneousAsymSpinCurrentEnergy", "Fcycloid", params, magnetic, magnetic_c);
        if (isParamValid("free_surface_boundaries"))
        {
          InputParameters sparams =
              _factory.getValidParams("AFMHomogeneousAsymSpinCurrentSurfaceEnergy");
          setMagCoupling(sparams);
          setPolarCoupling(sparams);
          sparams.set<std::vector<BoundaryName>>("boundary") =
              getParam<std::vector<BoundaryName>>("free_surface_boundaries");
          sparams.set<ExecFlagEnum>("execute_on") = {EXEC_INITIAL, EXEC_TIMESTEP_END};
          _problem->addPostprocessor("AFMHomogeneousAsymSpinCurrentSurfaceEnergy", "Fsurf", sparams);
          magnetic.push_back("Fsurf");
          magnetic_c.push_back(1.0);
        }
      }
      {
        InputParameters params = _factory.getValidParams("LinearCombinationPostprocessor");
        params.set<std::vector<PostprocessorName>>("pp_names") = magnetic;
        params.set<std::vector<Real>>("pp_coefs") = magnetic_c;
        params.set<ExecFlagEnum>("execute_on") = {EXEC_INITIAL, EXEC_TIMESTEP_END};
        _problem->addPostprocessor("LinearCombinationPostprocessor", "Fmag", params);
      }
      total.insert(total.end(), magnetic.begin(), magnetic.end());
      total_c.insert(total_c.end(), magnetic_c.begin(), magnetic_c.end());
    }

    InputParameters params = _factory.getValidParams("LinearCombinationPostprocessor");
    params.set<std::vector<PostprocessorName>>("pp_names") = total;
    params.set<std::vector<Real>>("pp_coefs") = total_c;
    params.set<ExecFlagEnum>("execute_on") = {EXEC_INITIAL, EXEC_TIMESTEP_END};
    _problem->addPostprocessor("LinearCombinationPostprocessor", "Ftotal", params);
  }
}
