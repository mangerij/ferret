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

#include "CubicCrysFrameTools.h"
#include "libmesh/utility.h"

namespace CubicCrysFrameTools
{
RankFourTensor
rotatedCubicTensor(const RankTwoTensor & R, Real a11, Real a12, Real a44, Real a44p)
{
  const Real anisotropy = a11 - a12 - 2 * a44;
  RankFourTensor T;
  for (const auto i : make_range(3))
    for (const auto j : make_range(3))
      for (const auto k : make_range(3))
        for (const auto l : make_range(3))
        {
          Real t = a12 * (i == j) * (k == l) + (a44 + a44p) * (i == k) * (j == l) +
                   (a44 - a44p) * (i == l) * (j == k);
          for (const auto a : make_range(3))
            t += anisotropy * R(i, a) * R(j, a) * R(k, a) * R(l, a);
          T(i, j, k, l) = t;
        }
  return T;
}

namespace
{
/// dg/dx_i, with x the squared crystal-frame polarization components
RealVectorValue
dg(const RealVectorValue & x, const LandauCoefficients & a)
{
  const Real S = x(0) + x(1) + x(2);
  const Real S2 = x * x;
  const Real S3 = Utility::pow<3>(x(0)) + Utility::pow<3>(x(1)) + Utility::pow<3>(x(2));
  const Real x123 = x(0) * x(1) * x(2);

  RealVectorValue g;
  for (const auto i : make_range(3))
  {
    const Real xi = x(i);
    const Real xjk = x((i + 1) % 3) * x((i + 2) % 3);
    g(i) = a.alpha1 + 2 * a.alpha11 * xi + a.alpha12 * (S - xi) + 3 * a.alpha111 * xi * xi +
           a.alpha112 * (2 * xi * (S - xi) + S2 - xi * xi) + a.alpha123 * xjk +
           4 * a.alpha1111 * Utility::pow<3>(xi) +
           a.alpha1112 * (3 * xi * xi * (S - xi) + S3 - Utility::pow<3>(xi)) +
           2 * a.alpha1122 * xi * (S2 - xi * xi) + a.alpha1123 * (xjk * S + x123);
  }
  return g;
}

/// d2g/dx_i dx_j
RankTwoTensor
d2g(const RealVectorValue & x, const LandauCoefficients & a)
{
  const Real S = x(0) + x(1) + x(2);
  const Real S2 = x * x;

  RankTwoTensor h;
  for (const auto i : make_range(3))
    for (const auto j : make_range(3))
    {
      const Real xi = x(i);
      const Real xj = x(j);
      if (i == j)
      {
        const Real xjk = x((i + 1) % 3) * x((i + 2) % 3);
        h(i, i) = 2 * a.alpha11 + 6 * a.alpha111 * xi + 2 * a.alpha112 * (S - xi) +
                  12 * a.alpha1111 * xi * xi + 6 * a.alpha1112 * xi * (S - xi) +
                  2 * a.alpha1122 * (S2 - xi * xi) + 2 * a.alpha1123 * xjk;
      }
      else
      {
        const Real xk = x(3 - i - j);
        h(i, j) = a.alpha12 + 2 * a.alpha112 * (xi + xj) + a.alpha123 * xk +
                  3 * a.alpha1112 * (xi * xi + xj * xj) + 4 * a.alpha1122 * xi * xj +
                  a.alpha1123 * xk * (S + xi + xj);
      }
    }
  return h;
}

RealVectorValue
squares(const RealVectorValue & P)
{
  return RealVectorValue(P(0) * P(0), P(1) * P(1), P(2) * P(2));
}
}

Real
landauEnergy(const RealVectorValue & P, const LandauCoefficients & a)
{
  const RealVectorValue x = squares(P);
  const Real S = x(0) + x(1) + x(2);
  const Real x123 = x(0) * x(1) * x(2);

  Real f = a.alpha1 * S + a.alpha123 * x123 + a.alpha1123 * x123 * S;
  for (const auto i : make_range(3))
  {
    const Real xi = x(i);
    f += a.alpha11 * xi * xi + a.alpha111 * Utility::pow<3>(xi) + a.alpha1111 * Utility::pow<4>(xi);
    for (const auto j : make_range(3))
      if (j != i)
        f += a.alpha112 * xi * xi * x(j) + a.alpha1112 * Utility::pow<3>(xi) * x(j);
    const Real xj = x((i + 1) % 3);
    f += a.alpha12 * xi * xj + a.alpha1122 * xi * xi * xj * xj;
  }
  return f;
}

RealVectorValue
landauFirstDerivative(const RealVectorValue & P, const LandauCoefficients & a)
{
  const RealVectorValue g = dg(squares(P), a);
  return RealVectorValue(2 * P(0) * g(0), 2 * P(1) * g(1), 2 * P(2) * g(2));
}

RankTwoTensor
landauSecondDerivative(const RealVectorValue & P, const LandauCoefficients & a)
{
  const RealVectorValue x = squares(P);
  const RealVectorValue g = dg(x, a);
  const RankTwoTensor h = d2g(x, a);

  RankTwoTensor H;
  for (const auto i : make_range(3))
    for (const auto j : make_range(3))
      H(i, j) = (i == j ? 2 * g(i) : 0.0) + 4 * P(i) * P(j) * h(i, j);
  return H;
}

Real
gradientEnergy(const RankTwoTensor & D, const GradientCoefficients & G)
{
  Real f = 0.0;
  for (const auto a : make_range(3))
  {
    const auto b = (a + 1) % 3;
    f += 0.5 * G.G11 * D(a, a) * D(a, a) + G.G12 * D(a, a) * D(b, b) +
         0.5 * G.G44 * Utility::pow<2>(D(a, b) + D(b, a)) +
         0.5 * G.G44P * Utility::pow<2>(D(a, b) - D(b, a));
  }
  return G.G110 * f;
}

RankTwoTensor
gradientFirstDerivative(const RankTwoTensor & D, const GradientCoefficients & G)
{
  const Real trace = D.tr();
  RankTwoTensor S;
  for (const auto a : make_range(3))
    for (const auto b : make_range(3))
      S(a, b) = (a == b) ? G.G11 * D(a, a) + G.G12 * (trace - D(a, a))
                         : G.G44 * (D(a, b) + D(b, a)) + G.G44P * (D(a, b) - D(b, a));
  return G.G110 * S;
}

RankFourTensor
gradientSecondDerivative(const RankTwoTensor & R, const GradientCoefficients & G)
{
  return G.G110 * rotatedCubicTensor(R, G.G11, G.G12, G.G44, G.G44P);
}

RankTwoTensor
electrostrictiveEigenstrain(const RealVectorValue & P, const ElectrostrictionCoefficients & Q)
{
  const Real P2 = P * P;
  RankTwoTensor eps;
  for (const auto a : make_range(3))
    for (const auto b : make_range(3))
      eps(a, b) = (a == b) ? Q.Q11 * P(a) * P(a) + Q.Q12 * (P2 - P(a) * P(a)) : Q.Q44 * P(a) * P(b);
  return eps;
}

std::array<std::array<RankTwoTensor, 3>, 3>
electrostrictiveSecondDerivative(const ElectrostrictionCoefficients & Q)
{
  std::array<std::array<RankTwoTensor, 3>, 3> K;
  for (const auto c : make_range(3))
    for (const auto d : make_range(3))
    {
      K[c][d].zero();
      for (const auto a : make_range(3))
      {
        K[c][d](a, a) = 2 * Q.Q12 * (c == d) + 2 * (Q.Q11 - Q.Q12) * (a == c) * (a == d);
        for (const auto b : make_range(3))
          if (b != a)
            K[c][d](a, b) = Q.Q44 * ((a == c) * (b == d) + (b == c) * (a == d));
      }
    }
  return K;
}
}
