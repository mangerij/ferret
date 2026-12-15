# AFMHomogeneousAsymSpinCurrentEnergy

!syntax description /Postprocessors/AFMHomogeneousAsymSpinCurrentEnergy

## Overview

Integrates the Lifshitz (spin-cycloid) free energy density

\begin{equation}
  f_\mathrm{L} = -\beta\, \hat{\mathbf{P}} \cdot \left[ \mathbf{L} \times \left(\nabla \times \mathbf{L}\right) \right],
  \qquad \mathbf{L} = \mathbf{m}_1 - \mathbf{m}_2, \quad \hat{\mathbf{P}} = \mathbf{P}/|\mathbf{P}|,
\end{equation}

the energy whose variation [AFMHomogeneousAsymSpinCurrent](source/kernels/AFMHomogeneousAsymSpinCurrent.md) implements.
For samples with free boundaries add
[AFMHomogeneousAsymSpinCurrentSurfaceEnergy](source/postprocessors/AFMHomogeneousAsymSpinCurrentSurfaceEnergy.md).
`energy_scale` multiplies the result.

## Example Input File Syntax

!listing test/tests/cycloid/bfo_cycloid.i block=Postprocessors/Fcycloid

!syntax parameters /Postprocessors/AFMHomogeneousAsymSpinCurrentEnergy

!syntax inputs /Postprocessors/AFMHomogeneousAsymSpinCurrentEnergy

!syntax children /Postprocessors/AFMHomogeneousAsymSpinCurrentEnergy
