# ComputeCubicCrysFrameElectrostrictiveEigenstrain

!syntax description /Materials/ComputeCubicCrysFrameElectrostrictiveEigenstrain

## Overview

Computes the electrostrictive eigenstrain of a cubic parent phase,

\begin{equation}
  \boldsymbol{\varepsilon}^0(\mathbf{P}) = \mathbf{R}\, \boldsymbol{\varepsilon}^{0,c}(\mathbf{R}^T\mathbf{P})\, \mathbf{R}^T, \qquad
  \varepsilon^{0,c}_{ij} = Q_{ijkl} P^c_k P^c_l,
\end{equation}

with the cubic coefficients `Q11`, `Q12`, `Q44` (material properties, tensor convention $\varepsilon_{12} = Q_{44} P_1 P_2$) and $\mathbf{R}$ the crystal-to-lab rotation (by default the `crysrot` property of `ComputeElasticityTensorCP`). Use it as an eigenstrain of the stock strain calculators (`eigenstrain_names`). It also declares the first and second derivatives with respect to the lab-frame $P_k$; [CubicCrysFramePolarDerivative](CubicCrysFramePolarDerivative.md) reads them for the $\mathbf{P}$ residual (`eigenstrain_name`), and the stock `StressDivergenceTensors` reads them (with `coupled_variables`) for the $\mathbf{u} \leftarrow \mathbf{P}$ Jacobian block.

## Example Input File Syntax

!listing test/tests/polycrystal/bicrystal.i block=Materials/ferro

!syntax parameters /Materials/ComputeCubicCrysFrameElectrostrictiveEigenstrain

!syntax inputs /Materials/ComputeCubicCrysFrameElectrostrictiveEigenstrain

!syntax children /Materials/ComputeCubicCrysFrameElectrostrictiveEigenstrain
