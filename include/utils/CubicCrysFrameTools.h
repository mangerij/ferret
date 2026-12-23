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

#ifndef CUBICCRYSFRAMETOOLS_H
#define CUBICCRYSFRAMETOOLS_H

#include "MooseTypes.h"
#include "libmesh/vector_value.h"
#include "RankTwoTensor.h"
#include "RankFourTensor.h"

#include <array>

/**
 * Crystal-frame energies of a cubic parent phase, used by the polycrystal objects. Each object
 * maps the lab-frame fields to the crystal frame with the crystal-to-lab rotation R, evaluates
 * the functions below, and rotates the result back.
 */
namespace CubicCrysFrameTools
{
/**
 * Lab-frame fourth-rank tensor of cubic symmetry for crystal axes given by the columns of R,
 *   T_ijkl = a12 d_ij d_kl + (a44 + a44p) d_ik d_jl + (a44 - a44p) d_il d_jk
 *          + (a11 - a12 - 2 a44) sum_a R_ia R_ja R_ka R_la,
 * so only the last term depends on the orientation.
 */
RankFourTensor rotatedCubicTensor(const RankTwoTensor & R, Real a11, Real a12, Real a44, Real a44p);

/**
 * Eighth-order Landau energy. It depends on P only through x_i = P_i^2, so with g(x) the
 * polynomial in x, dF/dP_i = 2 P_i g_i and d2F/dP_i dP_j = 2 delta_ij g_i + 4 P_i P_j g_ij.
 * The expansion is the one used by BulkEnergyDerivativeEighth and BulkEnergyEighth.
 */
struct LandauCoefficients
{
  Real alpha1, alpha11, alpha12, alpha111, alpha112, alpha123;
  Real alpha1111, alpha1112, alpha1122, alpha1123;
};
Real landauEnergy(const RealVectorValue & P, const LandauCoefficients & a);
RealVectorValue landauFirstDerivative(const RealVectorValue & P, const LandauCoefficients & a);
RankTwoTensor landauSecondDerivative(const RealVectorValue & P, const LandauCoefficients & a);

/**
 * Gradient energy with D_ij = dP_i/dx_j,
 *   f = G110 [ G11/2 sum_a D_aa^2 + G12 sum_{a<b} D_aa D_bb
 *            + G44/2 sum_{a<b} (D_ab + D_ba)^2 + G44P/2 sum_{a<b} (D_ab - D_ba)^2 ],
 * the functional of WallEnergyDerivative. Its tangent is G110 rotatedCubicTensor(R, G11, G12,
 * G44, G44P).
 */
struct GradientCoefficients
{
  Real G110, G11, G12, G44, G44P;
};
Real gradientEnergy(const RankTwoTensor & D, const GradientCoefficients & G);
RankTwoTensor gradientFirstDerivative(const RankTwoTensor & D, const GradientCoefficients & G);
/// d2f/dD dD in the lab frame for crystal axes given by the columns of R
RankFourTensor gradientSecondDerivative(const RankTwoTensor & R, const GradientCoefficients & G);

/**
 * Electrostrictive eigenstrain eps0_aa = Q11 P_a^2 + Q12 (|P|^2 - P_a^2), eps0_ab = Q44 P_a P_b,
 * the strain of ComputeCubicParentElectrostrictiveStrain. It is quadratic in P, so
 * eps0 = 1/2 sum_cd K_cd P_c P_d with constant K_cd = d2 eps0/dP_c dP_d.
 */
struct ElectrostrictionCoefficients
{
  Real Q11, Q12, Q44;
};
RankTwoTensor electrostrictiveEigenstrain(const RealVectorValue & P,
                                          const ElectrostrictionCoefficients & Q);
/// K_cd = d2 eps0/dP_c dP_d, indexed [c][d]
std::array<std::array<RankTwoTensor, 3>, 3>
electrostrictiveSecondDerivative(const ElectrostrictionCoefficients & Q);
}

#endif // CUBICCRYSFRAMETOOLS_H
