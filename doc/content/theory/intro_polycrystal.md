# Polycrystalline ferroelectrics: the crystal-frame formulation

In a polycrystal every grain is the same cubic parent phase with its crystal axes rotated. The free energy is written once, in the crystal frame, and evaluated on the fields rotated into that frame. With $\mathbf{R}$ the rotation from the crystal frame to the lab frame,

\begin{equation}
  \mathbf{P}^c = \mathbf{R}^T \mathbf{P}, \qquad
  (\nabla\mathbf{P})^c = \mathbf{R}^T (\nabla\mathbf{P})\, \mathbf{R}, \qquad
  \boldsymbol{\varepsilon}^c = \mathbf{R}^T \boldsymbol{\varepsilon}\, \mathbf{R},
\end{equation}

and

\begin{equation}
  f(\mathbf{P}, \nabla\mathbf{P}, \boldsymbol{\varepsilon}) = f^c(\mathbf{P}^c, (\nabla\mathbf{P})^c, \boldsymbol{\varepsilon}^c).
\end{equation}

The driving forces follow from the chain rule, $\partial f/\partial P_i = R_{ia}\, \partial f^c/\partial P^c_a$, and the Jacobian blocks are $\mathbf{R} \mathbf{K}^c \mathbf{R}^T$. Each quadrature point needs a few $3\times 3$ products on top of the crystal-frame polynomial, which is evaluated once per point (not once per test function). No high-rank tensor is rotated: the eighth-order Landau term stays a polynomial, and the rank-four gradient, electrostrictive and elastic tensors are rotated through their cubic-invariant split,

\begin{equation}
  A_{ijkl} = a_{12}\, \delta_{ij}\delta_{kl} + (a_{44} + a_{44}')\, \delta_{ik}\delta_{jl} + (a_{44} - a_{44}')\, \delta_{il}\delta_{jk} + (a_{11} - a_{12} - 2 a_{44}) \sum_a n^a_i n^a_j n^a_k n^a_l,
\end{equation}

where $\mathbf{n}^a$ are the crystal axes in the lab frame (the columns of $\mathbf{R}$). Only the last term depends on the orientation.

Because $\mathbf{R}$ is a material property, it can change from element to element. A grain boundary is then just a jump in orientation: it carries no extra energy or physics of its own.

## Objects

| Object | Role |
|---|---|
| `ComputeElasticityTensorCP` (stock) | $\mathbf{R}$ (property `crysrot`) from Bunge Euler angles, and the lab-frame elasticity tensor |
| [ComputeCubicCrysFramePolarEnergy](ComputeCubicCrysFramePolarEnergy.md) | eighth-order cubic Landau energy and, optionally, the cubic gradient energy ($G_{11}, G_{12}, G_{44}, G_{44}'$), with their $\mathbf{P}$ and $\nabla\mathbf{P}$ derivatives |
| [ComputeCubicCrysFrameElectrostrictiveEigenstrain](ComputeCubicCrysFrameElectrostrictiveEigenstrain.md) | $\varepsilon^0_{ij} = Q_{ijkl} P_k P_l$ and its $\mathbf{P}$ derivatives |
| [CubicCrysFramePolarDerivative](CubicCrysFramePolarDerivative.md) | the $\mathbf{P}$ residual of all three energies (`bulk_energy`, `gradient_energy`, `eigenstrain_name`) |

The mechanical side also uses stock MOOSE objects:

- `StressDivergenceTensors` with `eigenstrain_names` and `coupled_variables` gives the $\mathbf{u} \leftarrow \mathbf{P}$ Jacobian block.
- `ComputeSmallStrain` and `ComputeLinearElasticStress` give the strain and the stress.
- For a mean strain that is free in some directions only, add [GlobalStrainOffDiag](GlobalStrainOffDiag.md) and [GlobalStrainExactJacobian](GlobalStrainExactJacobian.md) with `global_strain_uo`.

An input without mechanics still declares a `ComputeElasticityTensorCP` to get $\mathbf{R}$; its elastic constants are then unused.

## Orientations

$\mathbf{R}$ is the `crysrot` property of `ComputeElasticityTensorCP`: Bunge Euler angles in degrees, rotating crystal to lab, the same convention as the MOOSE crystal-plasticity materials. (The stock `ComputeElasticityTensor` turns its Euler angles the other way.) Two consequences:

- A rotation about $z$ by $\theta$ in the sense of the older `Rotated*` objects (material property `twist`) is `euler_angle_1 = theta` (or `euler_angle_3 = theta`).
- An in-plane grain whose crystal axes sit at $+\gamma$ from the lab axes has `euler_angle_1 = gamma`.

The angles can be constants (`euler_angle_1` to `euler_angle_3`) or coupled variables (`euler_angle_variables`). For a grain map, give `ComputeElasticityTensorCP` a `PropertyReadFile` through `read_prop_user_object`; it then looks up one orientation per element. Two read types fit:

- `read_type = element` reads a per-element table.
- `read_type = voronoi` assigns each element to the nearest Voronoi seed, judged at the element center.

Do not route a Voronoi table through `PiecewiseConstantFromCSV` functions. Those evaluate it at each quadrature point, which smears the orientation across the boundary elements.

## Current limits

- Flexoelectricity has no crystal-frame object yet; rotated flexoelectric problems still use the `Rotated*` objects (rotation about $z$ only).
- `CubicCrysFramePolarDerivative` has no Jacobian block for a scalar global strain. The global strain enters the stress and therefore the residual, so the solution is correct, but Newton converges only linearly in a monolithic $\mathbf{P}$-$\mathbf{u}$-$\bar{\boldsymbol{\varepsilon}}$ solve (a factor of about 0.7 per iteration in the slab test geometry). Staggered setups (explicit $\mathbf{P}$, mechanics and $\bar{\boldsymbol{\varepsilon}}$ in a sub-app) are not affected.

## Verification

The crystal-frame objects were checked against the existing objects:

- With $\mathbf{R} = \mathbf{I}$, swapping in the new bulk, gradient and electrostrictive objects reproduces the golds of `PTO_2D_full`, `PTO_3D_full`, `BTO_bulk_relax` and `BTO_domain_wall`.
- Rotated about $z$, the bulk, gradient and electrostrictive residuals agree with `RotatedBulkEnergyDerivativeEighth`, `RotatedWallEnergyDerivative` and `ComputeRotatedCubicParentElectrostrictiveStrain` to $10^{-14}$ (the opposite rotation sense is off by $10^{-2}$).
- A uniformly rotated monodomain has the same energy as the unrotated one to $3\times 10^{-15}$.
- In the slab with a free $z$ direction, [GlobalStrainOffDiag](GlobalStrainOffDiag.md) and [GlobalStrainExactJacobian](GlobalStrainExactJacobian.md) give the same elastic energy and mean strain as the stock `GlobalStrain` scalar kernel solved with PJFNK (to $10^{-13}$), in one Newton iteration.

## Regression tests

All are in `test/tests/polycrystal/`. They are small regressions (CSVDiff of a few steps); the comparisons above were made on the same inputs.

| Test | Setup | Checks |
|---|---|---|
| `bulk_rotated` | eighth-order Landau only, uniform $\mathbf{P}$, `euler_angle_1 = 15` | relaxation of $\mathbf{P}$; the gold equals `RotatedBulkEnergyDerivativeEighth` with twist $15^\circ$ |
| `bulk_rotated_jacobian` | as `bulk_rotated`, Euler angles 30, 40, 50 | PETSc Jacobian test |
| `gradient_rotated` | Landau + gradient energy, non-uniform $\mathbf{P}$, `euler_angle_1 = 25` | the gold equals `RotatedBulkEnergyDerivativeEighth` + `RotatedWallEnergyDerivative` with twist $25^\circ$ |
| `gradient_rotated_jacobian` | as `gradient_rotated`, Euler angles 30, 40, 50, $G_{44}' = 0.15$ | PETSc Jacobian test |
| `bicrystal` | two grains (Euler -50, -40, -30 and 25, 0, 0) from `MONOMIAL` auxiliary variables; Landau, gradient ($G_{44}' = 0.15$), electrostriction, cubic elasticity, clamped face | energies and mean $\mathbf{P}$ |
| `bicrystal_jacobian` | as `bicrystal` | PETSc Jacobian test, including the $\mathbf{P}$-$\mathbf{u}$ blocks |
| `slab_global_strain` | the two grains in a slab periodic in $x$ and $y$, free in $z$, with a fixed non-uniform $\mathbf{P}$ (auxiliary fields), electrostriction, cubic elasticity and a scalar global strain (`global_strain_uo`); steady | elastic energy and $\bar{\boldsymbol{\varepsilon}}$; the gold equals the stock `GlobalStrain` + PJFNK solution |
| `slab_global_strain_jacobian` | as `slab_global_strain` | PETSc Jacobian test of the $\mathbf{u}$-$\bar{\boldsymbol{\varepsilon}}$ blocks with the free direction dropped |

## Benchmark: PZT polycrystal hysteresis

The stress-free hysteresis loop of a 2-D PZT polycrystal (Fig. 8a of [!cite](Indergand2024)) is reproduced with these objects: five columnar grains rotated about $z$, $64^2$ elements of 0.4 nm, explicit time stepping for $\mathbf{P}$ with the mechanics and electrostatics in a sub-app, and Langevin noise. At the field amplitude of the figure ($2.22\,e_0$), the coercive field is within 3 % and the remanent and maximum polarization are within 1 % of the published loop.

!bibtex bibliography
