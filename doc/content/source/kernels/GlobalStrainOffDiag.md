# GlobalStrainOffDiag

!syntax description /Kernels/GlobalStrainOffDiag

## Overview

Jacobian-only kernel on a displacement component. It assembles the $\mathbf{u} \leftrightarrow \bar{\boldsymbol{\varepsilon}}$ blocks between the displacements and the scalar mean strain of the MOOSE GlobalStrain system, which neither `StressDivergenceTensors` nor the GlobalStrain scalar kernel assembles. Its residual and on-diagonal Jacobian are zero. Add one per displacement component together with [GlobalStrainExactJacobian](GlobalStrainExactJacobian.md) to get an exact Jacobian and quadratic Newton convergence.

With `global_strain_uo` the $\mathbf{u} \leftarrow \bar{\boldsymbol{\varepsilon}}$ block drops the rows of the non-periodic directions, as `ComputeGlobalStrain` does, so a slab that is periodic in $x$ and $y$ and free in $z$ works. Without it the cell must be periodic in every direction.

## Example Input File Syntax

!listing test/tests/polycrystal/slab_global_strain.i block=Kernels/gs_x

!syntax parameters /Kernels/GlobalStrainOffDiag

!syntax inputs /Kernels/GlobalStrainOffDiag

!syntax children /Kernels/GlobalStrainOffDiag
