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

#pragma once

#include "Action.h"

/**
 * Sets up a BiFeO3-type problem on the cubic parent stack: polarization P and antiphase
 * octahedral tilt A with their Landau, gradient, P-A coupling and electro-/rotostrictive
 * terms; optionally a G-type two-sublattice antiferromagnet coupled to P and A; optionally
 * the spin-flexoelectric (Lifshitz) cycloid term. The mechanics are left to the user.
 */
class CubicParentBFOPhaseFieldAction : public Action
{
public:
  CubicParentBFOPhaseFieldAction(const InputParameters & params);
  static InputParameters validParams();
  virtual void act() override;

protected:
  /// which of the three models is set up
  enum class Model
  {
    POLAR_ELASTIC,
    POLAR_ELASTIC_GAFM,
    POLAR_ELASTIC_CYCLOIDAL
  };

  void addConstantMaterial(const std::vector<std::string> & names,
                           const std::vector<Real> & values,
                           const std::string & object_name);

  void setBlock(InputParameters & params) const;
  void setPolarCoupling(InputParameters & params) const;
  void setTiltCoupling(InputParameters & params) const;
  void setMagCoupling(InputParameters & params) const;
  void setSublatticeCoupling(InputParameters & params, unsigned int sub) const;

  /// adds a kernel on variable var acting on component comp, with the couplings chosen by the flags
  void addComponentKernel(const std::string & type,
                          const std::string & name,
                          const NonlinearVariableName & var,
                          unsigned int comp,
                          bool polar,
                          bool tilt,
                          bool mag,
                          int mag_sub = -1);

  /// adds an energy postprocessor and records it in the given sum
  void addEnergyPostprocessor(const std::string & type,
                              const PostprocessorName & name,
                              InputParameters & params,
                              std::vector<PostprocessorName> & sum,
                              std::vector<Real> & coefs,
                              Real coef = 1.0);

  /// the t values with the strain-mediated P-A cross term added, when it is folded in
  std::vector<Real> tValues() const;

  /// coefficients (Px^2 Ax^2, Px^2 Ay^2, Px Py Ax Ay) of C:(Q.PP):(R.AA)
  void foldCoefficients(Real & a, Real & b, Real & c) const;

  const Model _model;
  const bool _magnetic;
  const bool _cycloidal;
  const bool _frozen;
  const std::vector<NonlinearVariableName> _polar_vars;
  const std::vector<NonlinearVariableName> _tilt_vars;
  const std::vector<NonlinearVariableName> _mag1_vars;
  const std::vector<NonlinearVariableName> _mag2_vars;
  const NonlinearVariableName _potential_var;
  const bool _electrostatics;
  const bool _elastic;
  const bool _fold;
  const bool _time_dependence;
  const bool _add_variables;
  const bool _add_elastic_materials;
  const bool _add_postprocessors;
  const bool _exchange_stiffness;
  const bool _longitudinal_llb;
  const bool _renormalize;
};
