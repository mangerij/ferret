# CubicParentBFOPhaseFieldAction

!syntax description /Ferret/CubicParentBFOPhaseField/CubicParentBFOPhaseFieldAction

## Overview

Sets up a BiFeO$_3$-type multiferroic on the cubic parent stack. The order parameters are
the polarization $\mathbf{P}$ (`polar_x`, `polar_y`, `polar_z`), the antiphase octahedral
tilt $\mathbf{A}$ (`antiphase_A_x`, ...) and, for the magnetic models, the two sublattice
magnetizations $\mathbf{m}_1$, $\mathbf{m}_2$ (`mag1_x`, ..., `mag2_z`) of a G-type
antiferromagnet. `model` picks one of three nested models. Each adds to the previous one:

| `model` | adds |
| - | - |
| `polar_elastic` | $\mathbf{P}$ and $\mathbf{A}$: Landau terms (`BulkEnergyDerivativeEighth`, `RotoBulkEnergyDerivativeEighthAlt`), P-A coupling (`RotoPolarCoupledEnergy*DerivativeAlt`), gradient terms (`WallEnergyDerivative`, `AFDWallEnergyDerivative`), electro- and rotostriction (`CubicParentElasticPDerivative`, `CubicParentElasticADerivative`, eigenstrains `ferro` and `roto`), optional electrostatics |
| `polar_elastic_gafm` | $\mathbf{m}_1$, $\mathbf{m}_2$ with LLG dynamics: superexchange, DM canting set by $\mathbf{A}$, easy-plane anisotropy set by $\mathbf{P}$, sixth-order cubic anisotropy, exchange stiffness; the magnetic forces on $\mathbf{P}$ (`AFMEasyPlaneAnisotropyPolarDerivative`) and on $\mathbf{A}$ (`AFMSublatticeDMInteractionTiltDerivative`) |
| `polar_elastic_cycloidal` | the spin-flexoelectric (Lifshitz) term `AFMHomogeneousAsymSpinCurrent` that makes the cycloid, its force on $\mathbf{P}$, and optionally the free-surface boundary condition (`free_surface_boundaries`) |

As with [CubicParentFEPhaseFieldAction.md], the mechanics stay in the input: the strain
calculator, the stress divergence (or `[Physics/SolidMechanics/QuasiStatic]`) and the
mechanical boundary conditions. List `'ferro roto'` in their `eigenstrain_names`. The
action adds the elasticity tensor and the linear elastic stress from `C_ij_val` unless
`add_elastic_materials = false`. Pass `displacements` and, for a relaxing periodic cell,
`global_strain` so that the elastic kernels assemble their P<-u and A<-u Jacobian blocks.

`lattice = frozen` (magnetic models only) makes $\mathbf{P}$ and $\mathbf{A}$ auxiliary
variables held at their initial conditions, so only the magnetism is solved for. The
lattice coefficients are then not needed.

## Coefficients and units

The lattice coefficients default to the material property names the kernels read
(`alpha1 ... alpha1123`, `beta1 ... beta1123`, the 21 `t` couplings, `G110 G11_G110 ...`,
`H110 H11_H110 ...`, `Q11 Q12 Q44`, `R11 R12 R44`, `C11 C12 C44`), so only the `*_val`
lists are given. Q44 and R44 are tensor components (half the Voigt values).

The magnetic properties are given as names and values (`mag_props`, `mag_props_val`). Always
needed: `alpha g0mu0Ms Ms De D0 K1 K1c Kt`. `exchange_stiffness` (on by default) also needs
`Ae g0`, `longitudinal_llb` needs `alpha_long`, and the cycloidal model needs `beta`.

!alert warning title=One energy unit
All coefficients, lattice and magnetic, must be in the same energy unit. The test inputs use
10$^6$ J/m$^3$ with lengths in nm. Mixing a lattice set in another unit with the magnetic
set silently rescales the magnetoelectric coupling.

## The strain-mediated P-A cross term

`CubicParentElasticPDerivative` subtracts only $Q\cdot PP$ and `CubicParentElasticADerivative`
only $R\cdot AA$, so the cross term $C:(Q\cdot PP):(R\cdot AA)$ is supplied by neither kernel.
It is biquadratic in $\mathbf{P}$ and $\mathbf{A}$. With `fold_strain_cross_term = true` (the
default) the action computes its three coefficients from C, Q and R and adds them to `t1111`,
`t1122` and `t1212`, so `t_ijkl_val` are the couplings without it. The same term is integrated
as `Ffold` and subtracted in `Ftotal`, so that it is not counted twice.

## Postprocessors

| name | content |
| - | - |
| `Fbulk`, `Froto`, `Fcoupled` | Landau energies of P, A and the P-A coupling (`Fcoupled` includes the folded cross term) |
| `Flandau` | `Fbulk + Froto + Fcoupled` |
| `FgP`, `FgA` | gradient energies of P and A |
| `Felastic` | elastic energy, the integral of 1/2 sigma:elastic_strain (`ElasticEnergyAux` into `f_el`) |
| `Ffold` | the folded cross term |
| `Fele` | electrostatic energy (with `electrostatics`) |
| `Fsuper`, `Fdmi`, `Fep1`, `Fep2`, `Fsia1`, `Fsia2` | superexchange, DM, easy-plane and cubic anisotropy energies |
| `Fexch` | exchange stiffness energy, from the aux variables `neel_L_x`, `neel_L_y`, `neel_L_z` |
| `Fllb1`, `Fllb2` | longitudinal LLB energies (with `longitudinal_llb`) |
| `Fcycloid`, `Fsurf` | Lifshitz bulk and surface energies (cycloidal model) |
| `Fmag` | sum of the magnetic energies |
| `Ftotal` | `Flandau - Ffold + FgP + FgA + Felastic + Fele + Fmag` |

!alert note title=LongitudinalLLB rate
`LongitudinalLLB` is added with its own `g0` parameter at its default of 1, not the `g0`
material property, which only the exchange kernels read. This is how the hand-written BFO
inputs use it. The longitudinal relaxation is then slower than the transverse torques, which
does not change the relaxed state.

## Verification

Each test input rebuilds a hand-written test in `test/tests/bfo` with this action:
`BFO_polar_elastic.i` rebuilds `bfo_bulk.i`, `BFO_gafm.i` rebuilds `bfo_macrospin.i` with a
frozen lattice, and `BFO_cycloidal.i` rebuilds `bfo_cycloid_lattice.i`. The shared output
columns agree with those tests' golds to 1e-9 relative (polar-elastic and cycloidal; the
difference comes from the bare `t` values typed to 10 digits) and 5e-7 (g-AFM, on the roundoff-level
$L_z$ only; the canting angle agrees to all digits). The cycloidal input's Jacobian matches the
finite-difference one to $\|J - J_{fd}\|/\|J\| = 1.2\times 10^{-9}$.

## Example Input File Syntax

The polar-elastic bulk, relaxing under a global strain:

!listing test/tests/action/BFO_polar_elastic.i block=Ferret/CubicParentBFOPhaseField

The G-type macrospin on a frozen lattice:

!listing test/tests/action/BFO_gafm.i block=Ferret/CubicParentBFOPhaseField

The cycloid on a live lattice, with the strain held at the bulk tensor through auxiliary
displacements:

!listing test/tests/action/BFO_cycloidal.i block=Ferret/CubicParentBFOPhaseField

!syntax parameters /Ferret/CubicParentBFOPhaseField/CubicParentBFOPhaseFieldAction
