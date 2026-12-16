sx = 1
sy = 1
sz = 1
sa = 1
tilt = 0.174532925199
P0 = 0.50678797225306
A0 = 7.8952307443232
ux = ${fparse sx/sqrt(2)}
uy = ${fparse -sy/sqrt(2)}
uz = 0
wx = ${fparse sy*sz/sqrt(6)}
wy = ${fparse sz*sx/sqrt(6)}
wz = ${fparse -2*sx*sy/sqrt(6)}
Lx0 = ${fparse cos(tilt)*ux + sin(tilt)*wx}
Ly0 = ${fparse cos(tilt)*uy + sin(tilt)*wy}
Lz0 = ${fparse cos(tilt)*uz + sin(tilt)*wz}

[Mesh]
  [gen]
    type = GeneratedMeshGenerator
    dim = 3
    elem_type = HEX8
  []
[]

[GlobalParams]
  polar_x = polar_x
  polar_y = polar_y
  polar_z = polar_z
  antiphase_A_x = antiphase_A_x
  antiphase_A_y = antiphase_A_y
  antiphase_A_z = antiphase_A_z
  mag1_x = mag1_x
  mag1_y = mag1_y
  mag1_z = mag1_z
  mag2_x = mag2_x
  mag2_y = mag2_y
  mag2_z = mag2_z
[]

[Variables]
  [mag1_x]
    initial_condition = ${Lx0}
  []
  [mag1_y]
    initial_condition = ${Ly0}
  []
  [mag1_z]
    initial_condition = ${Lz0}
  []
  [mag2_x]
    initial_condition = ${fparse -Lx0}
  []
  [mag2_y]
    initial_condition = ${fparse -Ly0}
  []
  [mag2_z]
    initial_condition = ${fparse -Lz0}
  []
[]

[AuxVariables]
  [polar_x]
    initial_condition = ${fparse sx*P0}
  []
  [polar_y]
    initial_condition = ${fparse sy*P0}
  []
  [polar_z]
    initial_condition = ${fparse sz*P0}
  []
  [antiphase_A_x]
    initial_condition = ${fparse sa*sx*A0}
  []
  [antiphase_A_y]
    initial_condition = ${fparse sa*sy*A0}
  []
  [antiphase_A_z]
    initial_condition = ${fparse sa*sz*A0}
  []
  [L_dot_P]
  []
  [m_dot_PxL]
  []
  [cant]
  []
  [mx]
  []
  [my]
  []
  [mz]
  []
  [Lx]
  []
  [Ly]
  []
  [Lz]
  []
[]

[AuxKernels]
  [Lx]
    type = ParsedAux
    variable = Lx
    coupled_variables = 'mag1_x mag2_x'
    expression = '0.5*(mag1_x - mag2_x)'
  []
  [Ly]
    type = ParsedAux
    variable = Ly
    coupled_variables = 'mag1_y mag2_y'
    expression = '0.5*(mag1_y - mag2_y)'
  []
  [Lz]
    type = ParsedAux
    variable = Lz
    coupled_variables = 'mag1_z mag2_z'
    expression = '0.5*(mag1_z - mag2_z)'
  []
  [mx]
    type = ParsedAux
    variable = mx
    coupled_variables = 'mag1_x mag2_x'
    expression = '0.5*(mag1_x + mag2_x)'
  []
  [my]
    type = ParsedAux
    variable = my
    coupled_variables = 'mag1_y mag2_y'
    expression = '0.5*(mag1_y + mag2_y)'
  []
  [mz]
    type = ParsedAux
    variable = mz
    coupled_variables = 'mag1_z mag2_z'
    expression = '0.5*(mag1_z + mag2_z)'
  []
  [L_dot_P]
    type = ParsedAux
    variable = L_dot_P
    coupled_variables = 'Lx Ly Lz polar_x polar_y polar_z'
    expression = '(Lx*polar_x + Ly*polar_y + Lz*polar_z)/sqrt((Lx*Lx + Ly*Ly + Lz*Lz)*(polar_x*polar_x + polar_y*polar_y + polar_z*polar_z))'
  []
  [m_dot_PxL]
    type = ParsedAux
    variable = m_dot_PxL
    coupled_variables = 'mx my mz Lx Ly Lz polar_x polar_y polar_z'
    expression = 'cx := polar_y*Lz - polar_z*Ly; cy := polar_z*Lx - polar_x*Lz; cz := polar_x*Ly - polar_y*Lx; (mx*cx + my*cy + mz*cz)/sqrt((mx*mx + my*my + mz*mz)*(cx*cx + cy*cy + cz*cz))'
  []
  [cant]
    type = ParsedAux
    variable = cant
    coupled_variables = 'mx my mz'
    expression = '2*asin(sqrt(mx*mx + my*my + mz*mz))*180/pi'
    constant_names = 'pi'
    constant_expressions = '3.14159265358979'
  []
[]

[Kernels]
  [m1x_time]
    type = TimeDerivative
    variable = mag1_x
  []
  [m1y_time]
    type = TimeDerivative
    variable = mag1_y
  []
  [m1z_time]
    type = TimeDerivative
    variable = mag1_z
  []
  [m2x_time]
    type = TimeDerivative
    variable = mag2_x
  []
  [m2y_time]
    type = TimeDerivative
    variable = mag2_y
  []
  [m2z_time]
    type = TimeDerivative
    variable = mag2_z
  []
  [sx1_x]
    type = AFMSublatticeSuperexchange
    variable = mag1_x
    mag_sub = 0
    component = 0
  []
  [sx1_y]
    type = AFMSublatticeSuperexchange
    variable = mag1_y
    mag_sub = 0
    component = 1
  []
  [sx1_z]
    type = AFMSublatticeSuperexchange
    variable = mag1_z
    mag_sub = 0
    component = 2
  []
  [sx2_x]
    type = AFMSublatticeSuperexchange
    variable = mag2_x
    mag_sub = 1
    component = 0
  []
  [sx2_y]
    type = AFMSublatticeSuperexchange
    variable = mag2_y
    mag_sub = 1
    component = 1
  []
  [sx2_z]
    type = AFMSublatticeSuperexchange
    variable = mag2_z
    mag_sub = 1
    component = 2
  []
  [dmi1_x]
    type = AFMSublatticeDMInteraction
    variable = mag1_x
    mag_sub = 0
    component = 0
  []
  [dmi1_y]
    type = AFMSublatticeDMInteraction
    variable = mag1_y
    mag_sub = 0
    component = 1
  []
  [dmi1_z]
    type = AFMSublatticeDMInteraction
    variable = mag1_z
    mag_sub = 0
    component = 2
  []
  [dmi2_x]
    type = AFMSublatticeDMInteraction
    variable = mag2_x
    mag_sub = 1
    component = 0
  []
  [dmi2_y]
    type = AFMSublatticeDMInteraction
    variable = mag2_y
    mag_sub = 1
    component = 1
  []
  [dmi2_z]
    type = AFMSublatticeDMInteraction
    variable = mag2_z
    mag_sub = 1
    component = 2
  []
  [ep1_x]
    type = AFMEasyPlaneAnisotropy
    variable = mag1_x
    mag_sub = 0
    component = 0
  []
  [ep1_y]
    type = AFMEasyPlaneAnisotropy
    variable = mag1_y
    mag_sub = 0
    component = 1
  []
  [ep1_z]
    type = AFMEasyPlaneAnisotropy
    variable = mag1_z
    mag_sub = 0
    component = 2
  []
  [ep2_x]
    type = AFMEasyPlaneAnisotropy
    variable = mag2_x
    mag_sub = 1
    component = 0
  []
  [ep2_y]
    type = AFMEasyPlaneAnisotropy
    variable = mag2_y
    mag_sub = 1
    component = 1
  []
  [ep2_z]
    type = AFMEasyPlaneAnisotropy
    variable = mag2_z
    mag_sub = 1
    component = 2
  []
  [sia1_x]
    type = AFMSingleIonCubicSixthAnisotropy
    variable = mag1_x
    mag_sub = 0
    component = 0
  []
  [sia1_y]
    type = AFMSingleIonCubicSixthAnisotropy
    variable = mag1_y
    mag_sub = 0
    component = 1
  []
  [sia1_z]
    type = AFMSingleIonCubicSixthAnisotropy
    variable = mag1_z
    mag_sub = 0
    component = 2
  []
  [sia2_x]
    type = AFMSingleIonCubicSixthAnisotropy
    variable = mag2_x
    mag_sub = 1
    component = 0
  []
  [sia2_y]
    type = AFMSingleIonCubicSixthAnisotropy
    variable = mag2_y
    mag_sub = 1
    component = 1
  []
  [sia2_z]
    type = AFMSingleIonCubicSixthAnisotropy
    variable = mag2_z
    mag_sub = 1
    component = 2
  []
[]

[Materials]
  [magnetic]
    # P0 and A0 above are the 0 K bulk state of bfo_bulk.i (Fedorova). For 300 K use
    # P0 = 0.42837566651782 and A0 = 6.8863163352915 (bfo_bulk.i with the 300 K alpha1, beta1).
    type = GenericConstantMaterial
    prop_names = 'alpha De D0 K1 K1c Kt g0mu0Ms Ms'
    prop_values = '0.8 78.3684 0.06261 -0.009030 -3.5249e-4 -2.4032e-5 48291.9 1.0'
  []
[]

[Correctors]
  [renorm_m1]
    type = PointwiseRenormalizeVector
    v = 'mag1_x mag1_y mag1_z'
    norm = 1.0
    execute_on = TIMESTEP_END
  []
  [renorm_m2]
    type = PointwiseRenormalizeVector
    v = 'mag2_x mag2_y mag2_z'
    norm = 1.0
    execute_on = TIMESTEP_END
  []
[]

[Postprocessors]
  [Lx]
    type = ElementAverageValue
    variable = Lx
  []
  [Ly]
    type = ElementAverageValue
    variable = Ly
  []
  [Lz]
    type = ElementAverageValue
    variable = Lz
  []
  [mx]
    type = ElementAverageValue
    variable = mx
  []
  [my]
    type = ElementAverageValue
    variable = my
  []
  [mz]
    type = ElementAverageValue
    variable = mz
  []
  [L_dot_P]
    type = ElementAverageValue
    variable = L_dot_P
  []
  [m_dot_PxL]
    type = ElementAverageValue
    variable = m_dot_PxL
  []
  [cant]
    type = ElementAverageValue
    variable = cant
  []
  [Fsuper]
    type = AFMSublatticeSuperexchangeEnergy
  []
  [Fdmi]
    type = AFMSublatticeDMIEnergy
  []
  [Fep1]
    type = AFMEasyPlaneAnisotropyEnergy
    mag_x = mag1_x
    mag_y = mag1_y
    mag_z = mag1_z
  []
  [Fep2]
    type = AFMEasyPlaneAnisotropyEnergy
    mag_x = mag2_x
    mag_y = mag2_y
    mag_z = mag2_z
  []
  [Fsia1]
    type = AFMSingleIonCubicSixthAnisotropyEnergy
    mag_x = mag1_x
    mag_y = mag1_y
    mag_z = mag1_z
  []
  [Fsia2]
    type = AFMSingleIonCubicSixthAnisotropyEnergy
    mag_x = mag2_x
    mag_y = mag2_y
    mag_z = mag2_z
  []
  [Fmag]
    type = LinearCombinationPostprocessor
    pp_names = 'Fsuper Fdmi Fep1 Fep2 Fsia1 Fsia2'
    pp_coefs = '1 1 1 1 1 1'
  []
[]

[Preconditioning]
  [smp]
    type = SMP
    full = true
    petsc_options_iname = '-pc_type -pc_factor_mat_solver_type'
    petsc_options_value = 'lu mumps'
  []
[]

[Executioner]
  type = Transient
  solve_type = 'NEWTON'
  nl_abs_tol = 1e-8
  nl_rel_tol = 1e-12
  num_steps = 30
  [TimeStepper]
    type = IterationAdaptiveDT
    optimal_iterations = 10
    dt = 1e-6
    growth_factor = 2.0
  []
[]

[Outputs]
  print_linear_residuals = false
  perf_graph_live = false
  csv = true
[]
