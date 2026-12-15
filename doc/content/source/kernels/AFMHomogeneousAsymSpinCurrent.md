# AFMHomogeneousAsymSpinCurrent

!syntax description /Kernels/AFMHomogeneousAsymSpinCurrent

## Overview

The spin cycloid of $\mathrm{BiFeO}_3$ is stabilised by the Lifshitz (inhomogeneous magnetoelectric, or spin-current)
invariant. With the N&eacute;el vector $\mathbf{L} = \mathbf{m}_1 - \mathbf{m}_2$ and the polar direction
$\hat{\mathbf{P}} = \mathbf{P}/|\mathbf{P}|$, Ferret uses the density

\begin{equation}
  f_\mathrm{L} = -\beta\, \hat{\mathbf{P}} \cdot \left[ \mathbf{L} \times \left(\nabla \times \mathbf{L}\right) \right],
\end{equation}

which this kernel's companion [AFMHomogeneousAsymSpinCurrentEnergy](source/postprocessors/AFMHomogeneousAsymSpinCurrentEnergy.md)
integrates. Its exact variational derivative is

\begin{equation}
  \mathbf{B}_\mathrm{L} = -\frac{\delta f_\mathrm{L}}{\delta \mathbf{L}}
  = \beta \left[ \hat{\mathbf{P}} \left(\nabla \cdot \mathbf{L}\right) - \nabla\left(\hat{\mathbf{P}} \cdot \mathbf{L}\right)\big|_{\hat{\mathbf{P}}}
  + \left(\mathbf{L} \cdot \nabla\right) \hat{\mathbf{P}} - \left(\nabla \cdot \hat{\mathbf{P}}\right) \mathbf{L} \right],
\end{equation}

where the last two terms vanish for a uniform polarization. Sublattice 1 sees $+\mathbf{B}_\mathrm{L}$ and sublattice 2
sees $-\mathbf{B}_\mathrm{L}$; the residual for component $k$ of sublattice $\eta$ is the LLG torque

\begin{equation}
  \mathcal{R}_{m_{k\eta}} = \frac{\gamma}{1+\alpha^2} \left(\psi_h, \left[\mathbf{m}_\eta \times \mathbf{B}_\eta
  + \alpha\, \mathbf{m}_\eta \times \left(\mathbf{m}_\eta \times \mathbf{B}_\eta\right)\right]_k \right).
\end{equation}

$\mathbf{B}_\mathrm{L}$ contains first derivatives only, so no integration by parts is needed. The kernel evaluates
$\mathbf{B}_\mathrm{L}$ and the torque in vector form; since $\mathbf{B}_\mathrm{L}$ is linear in
$(\mathbf{L}, \nabla\mathbf{L})$ and in $(\hat{\mathbf{P}}, \nabla\hat{\mathbf{P}})$, the Jacobian with respect to both
sublattices and to the polarization (when $\mathbf{P}$ is a nonlinear variable) is exact.

## Free surfaces

The textbook Lifshitz invariant
$-\gamma_\mathrm{L} \mathbf{P}\cdot\left[\mathbf{L}\left(\nabla\cdot\mathbf{L}\right) - \left(\mathbf{L}\cdot\nabla\right)\mathbf{L}\right]$
has the same bulk equations as $f_\mathrm{L}$ when $\gamma_\mathrm{L}|\mathbf{P}| = \beta/2$; the two differ by a
divergence. With periodic boundaries nothing else is needed. On a free (non-periodic) boundary, add
[AFMHomogeneousAsymSpinCurrentSurface](source/bcs/AFMHomogeneousAsymSpinCurrentSurface.md) on every free face. Without it
the boundary condition is the exchange one, $\partial \mathbf{L}/\partial n = 0$, and in a uniform-$\mathbf{P}$ sample with
no periodic direction the Lifshitz term does not act at all: in one dimension its density is a total derivative of the
rotation angle.

## Parameters of the period

The harmonic estimate of the period is $\lambda = 8\pi A_e/|\beta|$. With the full two-sublattice functional
(Dzyaloshinskii-Moriya canting included) the effective anisotropy is larger, and $\beta = -0.82616$ gives
$\lambda = 64$ nm with the coefficient set of the cycloid tests below at the physical scale; $\beta = -0.8043$ gives
about 66 nm.

## Example Input File Syntax

!listing test/tests/cycloid/bfo_cycloid.i block=Kernels/asc1_x

## Regression tests

| Test | Setup | Checks |
| --- | --- | --- |
| `cycloid/bfo_ground_state` | 0-D BFO lattice (P, A, strain) | homogeneous ground state |
| `cycloid/bfo_cycloid` | periodic cell, 16 nm period at four times the physical $\beta$ | energy terms and $\langle\mathbf{L}\rangle$ |
| `cycloid/bfo_cycloid_backaction` | as above with $\mathbf{P}$ and $\mathbf{A}$ free | magnetic back-action on $\mathbf{P}$ |
| `cycloid/bfo_cycloid_backaction_jacobian` | as above, 2 elements | Jacobian incl. the $\mathbf{P}$ blocks |
| `cycloid/bfo_cycloid_surface` | 8 nm free slab along $[1\bar{1}0]$, uniform start | twist created by the surface term |
| `cycloid/bfo_cycloid_surface_jacobian` | 2 nm free slab | Jacobian incl. the surface term |

!syntax parameters /Kernels/AFMHomogeneousAsymSpinCurrent

!syntax inputs /Kernels/AFMHomogeneousAsymSpinCurrent

!syntax children /Kernels/AFMHomogeneousAsymSpinCurrent
