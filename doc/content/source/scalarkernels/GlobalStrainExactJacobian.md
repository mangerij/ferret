# GlobalStrainExactJacobian

!syntax description /ScalarKernels/GlobalStrainExactJacobian

## Overview

The MOOSE `GlobalStrain` scalar kernel with the exact $\bar{\boldsymbol{\varepsilon}} \leftarrow \bar{\boldsymbol{\varepsilon}}$ Jacobian. MOOSE assembles entry $(b, c)$ as the single elasticity component $C_{(b)(c)}$, but a shear unit strain moves both $\varepsilon_{kl}$ and $\varepsilon_{lk}$, so the true derivative is $C_{(b)kl} + C_{(b)lk}$: twice the MOOSE value on the three shear columns. The residual is unchanged. The Jacobian follows the masking of `ComputeGlobalStrain` for non-periodic directions (give the same `global_strain_uo`). A component with neither index periodic, such as $\bar\varepsilon_{zz}$ of a slab free in $z$, enters no strain and has no residual in MOOSE; this kernel gives it the residual $C_{abab}\,\bar\varepsilon_{ab}$ (no sum), which holds it at zero, so the Jacobian stays exact and nonsingular.

In a slab free in $z$, $\bar\varepsilon_{xz}$ and $\bar\varepsilon_{yz}$ are not unique: a displacement $u_x \propto z$ cancels them. Fix this gauge by pinning $u_x$ and $u_y$ at a second node above the pinned one, as in the test below; the strain and the stress do not change. Use it in place of the scalar kernel of the GlobalStrain action, together with [GlobalStrainOffDiag](GlobalStrainOffDiag.md).

## Example Input File Syntax

!listing test/tests/polycrystal/slab_global_strain.i block=ScalarKernels/global_strain

!syntax parameters /ScalarKernels/GlobalStrainExactJacobian

!syntax inputs /ScalarKernels/GlobalStrainExactJacobian

!syntax children /ScalarKernels/GlobalStrainExactJacobian
