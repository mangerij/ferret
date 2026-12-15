# AFMHomogeneousAsymSpinCurrentSurfaceEnergy

!syntax description /Postprocessors/AFMHomogeneousAsymSpinCurrentSurfaceEnergy

## Overview

Integrates the surface density

\begin{equation}
  s = \frac{\beta}{2} \left[ \left(\hat{\mathbf{P}} \cdot \mathbf{n}\right) |\mathbf{L}|^2
  - \left(\hat{\mathbf{P}} \cdot \mathbf{L}\right) \left(\mathbf{L} \cdot \mathbf{n}\right) \right]
\end{equation}

over the given boundaries, where $\mathbf{L} = \mathbf{m}_1 - \mathbf{m}_2$ and $\mathbf{n}$ is the outward normal. Added to
[AFMHomogeneousAsymSpinCurrentEnergy](source/postprocessors/AFMHomogeneousAsymSpinCurrentEnergy.md) it gives the energy of the
textbook Lifshitz invariant, the functional that
[AFMHomogeneousAsymSpinCurrentSurface](source/bcs/AFMHomogeneousAsymSpinCurrentSurface.md) relaxes.

## Example Input File Syntax

!listing test/tests/cycloid/bfo_cycloid_surface.i block=Postprocessors/Fsurf

!syntax parameters /Postprocessors/AFMHomogeneousAsymSpinCurrentSurfaceEnergy

!syntax inputs /Postprocessors/AFMHomogeneousAsymSpinCurrentSurfaceEnergy

!syntax children /Postprocessors/AFMHomogeneousAsymSpinCurrentSurfaceEnergy
