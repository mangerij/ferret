# `bfo` — BiFeO3 monodomain states: CubicParent + Fedorova–Íñiguez functional

Single-element (0-D-equivalent) tests of the BiFeO3 polar–elastic and magnetic ground
states. Every number below was checked against an independent 0-D minimisation of the same
free energy (`scratch_calcs/bfo_cp_tests/reference.py`, not part of the repository).

| input | what it tests |
|---|---|
| `bfo_bulk.i` | stress-free bulk (periodic + global strain, all six strains relax); the eight ⟨111⟩ variants and the reversed tilt |
| `bfo_bulk_clamped.i` | the same state reached by prescribing the bulk strain tensor through displacement BCs |
| `bfo_film_001.i` | (001) film, Pertsev constraint ε₁₁ = ε₂₂ = u_m, ε₁₂ = 0, σ_i3 = 0 |
| `bfo_macrospin.i` | G-type two-sublattice antiferromagnet with DM canting on each polar–elastic variant |
| `bfo_cycloid_lattice.i` | spin cycloid along [1−10] on a live P, A background (polar–elastic + magnetic + back-action) |
| `bfo_wall_100.i` | pair of (100) domain walls (P, A, strain, electrostatics, gradient energy) with the refitted G, H |

## Functional and units

- Landau, coupling and elastic coefficients: Fedorova & Íñiguez, *PRB* **106**, 165122
  (2022), Table III, converted to Ferret units and multiplied by 10³ (energy unit
  10⁶ J/m³) so that they combine with the magnetic coefficients.
- **T = 0 K**, the temperature of the paper's DFT fit: α₁ = −2813.29903, β₁ = −13.7766304
  (units of 10⁶ J/m³). The paper has no temperature dependence. A comment in each input
  gives the 300 K variant used elsewhere (bfo_highlights, the cycloid inputs): an added
  Curie–Weiss softening α₁(1 − T/1100), β₁(1 − T/1200), i.e. α₁ = −2046.03566,
  β₁ = −10.3324728, which gives P_i = 0.428376 C/m², A_i = 6.88632°. The inputs that carry
  a state-dependent number (the clamped strain, the matched misfit, the macrospin P0/A0)
  give its 300 K value in the same comment.
- Electro- and rotostriction: Q = −C⁻¹·γ_P, R = −C⁻¹·γ_R from the paper's stress-form
  couplings. The shear terms are TENSOR components: ε⁰_yz = Q44 P_y P_z, so Q44 and R44
  are half the Voigt values.
- **Folded P–A couplings.** `CubicParentElasticPDerivative` subtracts only Q·PP and
  `CubicParentElasticADerivative` only R·AA, so the strain-mediated cross term
  C:(Q·PP):(R·AA) is supplied by neither kernel. It is biquadratic in P and A, so it is
  added to t1111, t1122, t1212 (13.7043, 17.7492, −37.4594, against the bare 12.5173,
  18.0521, −36.1526). As a consequence the `Fcoupled` and `Flandau` postprocessors are
  NOT the true free energy (they include the cross term a second time). They are reported
  only to show the variants are degenerate.
- Magnetic coefficients: the corrected set of the PRB 108, 094101 (2023) erratum —
  De = 78.3684, D0 = 0.06261, K1 = −0.009030, K1c = −3.5249e−4, Kt = −2.4032e−5 (units of
  10⁶ J/m³), g0mu0Ms = 48291.9, α = 0.8. The macrospin is uniform, so Ae and the Lifshitz
  coefficient do not enter.

## What the tests assert

### Bulk, eight variants (`bulk_ppp`)

Seed P ∥ (s_x, s_y, s_z), A ∥ s_a·P. The CI test runs only `bulk_ppp`. The other seven sign
variants and the reversed tilt (`sx`, `sy`, `sz`, `sa` = ±1 on the command line) were run
separately; all nine relax to the same state up to the symmetry
operation:

| quantity | Ferret | 0-D |
|---|---|---|
| \|P_i\| (C/m²) | 0.506787972 (\|P\| = 0.87778) | 0.50678797 |
| \|A_i\| (deg) | 7.89523074 (\|A\| = 13.6749) | 7.8952307 |
| ε_ii | 0.0115852583 | 0.0115853 |
| ε_ij (i≠j), tensor | 0.00119698072 · sgn(P_i P_j) | 0.00119698 |
| \|ε − (Q·PP + R·AA)\| | < 1e−12 | < 1e−8 |
| Flandau spread over the nine states | 0 (all digits) | 6e−15 |

Ferret agrees with 0-D to ≤ 1.4e−8 in P, ≤ 2.3e−7 in A and ≤ 3e−9 in strain (the 0-D
minimiser's own precision). The rhombohedral angle is 90° − 2ε₁₂ = 89.863°.

The shear strain follows sgn(P_i P_j) and is independent of s_a, as it must be
(both eigenstrains are even in their order parameter).

### Prescribed bulk strain (`bulk_clamped_ppp`, `bulk_clamped_mpm`)

All displacements prescribed as u_i = ε_ij x_j with the bulk ε above. P and A come back
to the bulk values to < 1e−7 and |σ| < 3e−10 (MPa), i.e. the displacement-BC route used by
the film test and the periodic + global-strain route agree.

### (001) film (`film_compressive`, `film_matched`, `film_tensile`)

| test | u_m | P (C/m²) | A (deg) | ε₃₃ | ε₁₃ = ε₂₃ | σ₁₂ (MPa) |
|---|---|---|---|---|---|---|
| `film_compressive` | −0.0139 | (0.452875, 0.452875, 0.543669) | (7.55880, 7.55880, 8.61883) | 0.0338380 | 0.000470700 | −4.8 |
| `film_matched` | 0.0115852583 | (0.505961, 0.505961, 0.506412) | (7.90631, 7.90631, 7.89873) | 0.0115528 | 0.00116114 | −169.7 |
| `film_tensile` | +0.02 | (0.523689, 0.523689, 0.493163) | (8.00213, 8.00213, 7.64338) | 0.0042029 | 0.00139426 | −236.4 |

All three agree with the 0-D film minimisation to ≤ 1.6e−8 in P, ≤ 3.1e−7 in A and
≤ 1.4e−9 in strain; σ_i3 < 2e−12. u_m = −0.0139 is SrTiO3 (3.905 Å) against the 3.960 Å cubic reference.

`film_matched` clamps the film at the bulk normal strain. It is **not** the bulk state:
the (001) substrate forbids the bulk shear ε₁₂ = 0.00120, so a −170 MPa shear stress
appears and the state drops to monoclinic (P₃ − P₁ = 4.5e−4 C/m²). Prescribing the full
bulk tensor (the clamped test above) does recover bulk exactly.

### Macrospin (`macrospin_ppp`)

P and A are frozen at the bulk state of each variant. The CI test runs only `macrospin_ppp`;
the table covers all nine states (same `sx`, `sy`, `sz`, `sa` switches as the bulk input), run separately. The seed is a collinear
antiferromagnet (m₁ = −m₂, no canting) with L rotated 10° about P away from the ⟨1−10⟩
direction (s_x, −s_y, 0)/√2, so both the canting and the easy axis have to develop.

| quantity | Ferret (all nine) | 0-D |
|---|---|---|
| canting angle 2 asin\|m\| (deg) | 1.2517298 | 1.2517297 |
| L̂ | (s_x, −s_y, 0)/√2 to 5e−6 | same |
| L̂·P̂ | ≤ 1e−10 | 0 |
| m̂·(P̂×L̂) | +1 − 1e−12 (A ∥ P), −1 + 1e−12 (A ∥ −P) | ±1 |
| F_mag | −313.5484229 | −313.5484229 |

The canting is set by D0·|A|/De, so it follows the tilt: 1.2517° at 0 K (|A| = 13.675°),
1.0918° at 300 K (|A| = 11.927°, the value quoted in the erratum notes).

So P ⊥ L ⊥ m holds in every variant, L sits on the ⟨1−10⟩ perpendicular to P that is a
common zero of the easy-plane and cubic terms, and reversing the tilt reverses the weak
moment.

### Macrospin Jacobian (`macrospin_jacobian`)

- `macrospin_jacobian`: ‖J − J_fd‖/‖J‖ = 1.0e−8. It needs the fixed off-diagonal line in
  `AFMSingleIonCubicSixthAnisotropy` (it was 5e−7 before the fix). With the fix, Newton converges faster and the time step grows sooner. The macrospin golds were regenerated for that reason: the final states are unchanged to ≤ 8e−9.
The macrospin CSVDiffs use `abs_zero = 1e−7`. Lz relaxes to a few 1e−8 instead of 0, and the
digits of that residue change with floating-point summation order: the DM kernel refactor
moved Lz by 1e−4 relative, while every other column moved by ≤ 5e−10 relative.

### (100) domain walls (`wall_2_1`, `wall_0_3`, `wall_1_1`, `wall_1_2`, `wall_jacobian`)

Two walls normal to x in a periodic bar (1 × 1 nm cross-section, global strain, P_n
electrostatics with ε_b = 10ε₀). Domain I is P ∥ A ∥ [111]; domain II takes the signs
(sPx, sPy, sPz; sAx, sAy, sAz). The wall name n/m counts the P and A components that
switch, as in Table I of Mangeri *et al.* (arXiv:2304.00270). The wall energy is σ = (F_true − f₀L)/2 with
F_true = Fbulk + Froto + Fcoupled − Ffold + Felastic + FgP + FgA + Fele, where `Ffold`
removes the folded cross term counted twice (see above) and f₀ is the bulk energy density.

**The CI tests are regressions only:** L = 16 nm, coarse mesh, 3 time steps. The 2/2 wall has no CI test
(`sPx=1 sPy=-1 sPz=-1 sAx=1 sAy=-1 sAz=-1`).
The numbers below come from the full runs: the same input with
`L=32 hf=0.0025 hm=0.01 hc=0.05 Executioner/num_steps=3000`, run to steady state.
These were checked against an independent exact 1-D reduction of the same functional
(strain and P_n field eliminated analytically; `scratch_calcs/bfo_cp_tests/walls/walls1d.py`).

**Gradient coefficients.** The G, H of that paper's Table II do not reproduce
the DFT wall energies of its Table I on this stack. G, H were refitted to the DFT energies (units of
10⁶ J/m³ · nm², with G110 = H110 = 1):

| | G11 | G12 | G44 | H11 | H12 | H44 |
|---|---|---|---|---|---|---|
| Table II | 28 | −15 | 0.5 | 0.005 | −1.0 | 4.0 |
| refit | 8.72102 | 4.27898 | 2.78195 | 1.8e−5 | −0.0123746 | 0.188479 |

- G44, H11 and H44 come from the five (100) walls. G11 − G12 comes from the (110) 3/0 wall
  and H11 − H12 from the (110) 3/3 wall. No wall sees G11 + G12, which is kept at Table II's 13.
- H11 goes to its ellipticity bound (≈ 0), so the A_x part of a wall is a step.
  The new G is strictly elliptic; Table II's was marginal along ⟨111⟩.

| wall | DFT | Ferret, full run | 1-D, L = 64 nm | Table II, 1-D |
|---|---|---|---|---|
| 2/1 | 62 | 61.86 | 61.8 | 47.0 |
| 3/0 (110) | 74 | — | 73.1 | 170.6 |
| 1/1 | 151 | 133.82 | 137.2 | 575.8 |
| 1/2 | 147 | 165.02 | 168.2 | 616.1 |
| 0/3 | 227 | 254.70 | 254.8 | 1171.3 |
| 3/3 (110) | 255 | — | 255.1 | 1109.9 |
| 2/2 | 319 | 287.77 | 287.9 | 1190.9 |

(σ in mJ/m².) Ferret agrees with the 1-D model at L = 32 nm to ≤ 0.5 %. The order is
2/1 < 3/0 < {1/1, 1/2} < {0/3, 3/3} < 2/2, as in DFT, except that 1/1 and 1/2
(4 mJ/m² apart in DFT) are swapped, and 0/3 ties with 3/3. Reversing A as well lowers the
wall in DFT. The gradient terms can only raise it, so that ordering would have to come
from the bulk and coupling energy. The (110) walls are not run in Ferret: GlobalStrain
needs an axis-aligned periodic mesh. `wall_jacobian`: ‖J − J_fd‖/‖J‖ = 7e−10.

### Cycloid on the polar–elastic background (`cycloid_lattice_0K`)

A 1-D bar along [1−10] (the mesh is rotated; periodic along the bar, 0.5 × 0.5 nm
cross-section) carrying the full magnetic functional of the macrospin test plus the Lifshitz
invariant (`AFMHomogeneousAsymSpinCurrent`). P and A are live variables with the CubicParent
stack and the refitted G, H of the wall tests. The magnetism acts back on P through
`AFMEasyPlaneAnisotropyPolarDerivative` and `AFMHomogeneousAsymSpinCurrentPolarDerivative`,
and on A through `AFMSublatticeDMInteractionTiltDerivative` (the DM force −8 D0 (m1 × m2)).
The strain is held at the bulk tensor (u is an auxiliary field u_i = ε_ij x_j), because
GlobalStrain needs an axis-aligned periodic mesh. The magnetic set is the same in both runs
(0 K magnetism); only the lattice changes, with the 300 K values from the comment in the input.
The seed is a harmonic one-turn cycloid with L in the q–P plane.

**The CI test is a regression only, 0 K:** λ = 16 nm, β scaled ×4, 32 elements, 5 steps.
The full runs use `lam=64 nx=128 beta=-0.837476` (0 K) or `beta=-0.82616` (300 K), plus
`Executioner/num_steps=20000` (the Terminator stops them at |Δf_mag| < 1e−11). Both finish
in about 12 min on one rank with no failed solves.

`cycloid_jacobian` (8 elements, one step, all of P, A and m live): ‖J − J_fd‖/‖J‖ = 1.2e−9.
Before `AFMSublatticeDMInteraction` got its Jacobian block with respect to A it was 1.3e−6.

The period check is the virial ratio −2F_exch/F_cycloid. For the exchange + Lifshitz pair it
equals λ/λ*, so at a 64 nm box it gives λ* = 64 × ratio.

| lattice | β | virial | λ* (nm) | P (C/m²) | δP along q | A (deg) |
|---|---|---|---|---|---|---|
| 0 K | −0.837476 | 1.000353 | 64.023 | 0.5067880 | ±1.76e−5 | 7.8952307 |
| 300 K | −0.82616 | 1.000425 | 64.027 | 0.4283757 | ±2.68e−5 | 6.8863160 |

- The 0 K live-lattice run reproduces the frozen-background run (P, A auxiliary) to 2e−5 in
  the virial ratio (1.000366 there). The live background shifts the period by < 0.01 %.
- P and A stay at their bulk values to ≤ 4e−8 (6e−9 at 0 K). The magnetism modulates P by a few parts in
  10⁵. The cycloid keeps one full turn (⟨L⟩ ~ 1e−5).
- The DM force on A changes nothing visible. With and without it the virial ratios agree to 1e−8 and P to 1e−8.
  With it the runs take 443 and 438 steps instead of 463 and 453, and about 4 % fewer Newton iterations. Wall time is
  the same, about 12 min.
- β was computed from the background |A| alone (`beta_64nm.py`). The live lattice confirms
  that the back-action does not move it.

## Not covered here

- No electrostatics in the homogeneous tests (bulk, film, macrospin): short-circuited, no depolarising field. Only the wall tests solve for the potential.
