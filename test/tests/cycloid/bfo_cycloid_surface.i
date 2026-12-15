D = 8.0
beta = -0.82616
P0 = 0.428375667
A0 = 6.88631633

[Mesh]
  [gen]
    type = GeneratedMeshGenerator
    dim = 3
    nx = ${fparse 2*D}
    xmin = ${fparse -D/2}
    xmax = ${fparse D/2}
    ymin = -0.25
    ymax = 0.25
    zmin = -0.25
    zmax = 0.25
    elem_type = HEX8
  []
  [rot]
    type = ParsedNodeTransformGenerator
    input = gen
    x_function = ' 0.707106781187*x + 0.577350269190*y - 0.408248290464*z'
    y_function = '-0.707106781187*x + 0.577350269190*y - 0.408248290464*z'
    z_function = '                    0.577350269190*y + 0.816496580928*z'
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
    initial_condition = 0.707106781187
  []
  [mag1_y]
    initial_condition = -0.707106781187
  []
  [mag1_z]
    initial_condition = 0.0
  []
  [mag2_x]
    initial_condition = -0.707106781187
  []
  [mag2_y]
    initial_condition = 0.707106781187
  []
  [mag2_z]
    initial_condition = 0.0
  []
[]

[AuxVariables]
  [polar_x]
    initial_condition = ${P0}
  []
  [polar_y]
    initial_condition = ${P0}
  []
  [polar_z]
    initial_condition = ${P0}
  []
  [antiphase_A_x]
    initial_condition = ${A0}
  []
  [antiphase_A_y]
    initial_condition = ${A0}
  []
  [antiphase_A_z]
    initial_condition = ${A0}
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
    expression = 'mag1_x - mag2_x'
    execute_on = 'initial timestep_end'
  []
  [Ly]
    type = ParsedAux
    variable = Ly
    coupled_variables = 'mag1_y mag2_y'
    expression = 'mag1_y - mag2_y'
    execute_on = 'initial timestep_end'
  []
  [Lz]
    type = ParsedAux
    variable = Lz
    coupled_variables = 'mag1_z mag2_z'
    expression = 'mag1_z - mag2_z'
    execute_on = 'initial timestep_end'
  []
[]

[Kernels]
  [mag1_x_time]
    type = TimeDerivative
    variable = mag1_x
  []
  [mag1_y_time]
    type = TimeDerivative
    variable = mag1_y
  []
  [mag1_z_time]
    type = TimeDerivative
    variable = mag1_z
  []
  [mag2_x_time]
    type = TimeDerivative
    variable = mag2_x
  []
  [mag2_y_time]
    type = TimeDerivative
    variable = mag2_y
  []
  [mag2_z_time]
    type = TimeDerivative
    variable = mag2_z
  []
  [afmex1_x]
    type = AFMSublatticeSuperexchange
    variable = mag1_x
    mag_sub = 0
    component = 0
  []
  [afmex1_y]
    type = AFMSublatticeSuperexchange
    variable = mag1_y
    mag_sub = 0
    component = 1
  []
  [afmex1_z]
    type = AFMSublatticeSuperexchange
    variable = mag1_z
    mag_sub = 0
    component = 2
  []
  [afmex2_x]
    type = AFMSublatticeSuperexchange
    variable = mag2_x
    mag_sub = 1
    component = 0
  []
  [afmex2_y]
    type = AFMSublatticeSuperexchange
    variable = mag2_y
    mag_sub = 1
    component = 1
  []
  [afmex2_z]
    type = AFMSublatticeSuperexchange
    variable = mag2_z
    mag_sub = 1
    component = 2
  []
  [afmdmi1_x]
    type = AFMSublatticeDMInteraction
    variable = mag1_x
    mag_sub = 0
    component = 0
  []
  [afmdmi1_y]
    type = AFMSublatticeDMInteraction
    variable = mag1_y
    mag_sub = 0
    component = 1
  []
  [afmdmi1_z]
    type = AFMSublatticeDMInteraction
    variable = mag1_z
    mag_sub = 0
    component = 2
  []
  [afmdmi2_x]
    type = AFMSublatticeDMInteraction
    variable = mag2_x
    mag_sub = 1
    component = 0
  []
  [afmdmi2_y]
    type = AFMSublatticeDMInteraction
    variable = mag2_y
    mag_sub = 1
    component = 1
  []
  [afmdmi2_z]
    type = AFMSublatticeDMInteraction
    variable = mag2_z
    mag_sub = 1
    component = 2
  []
  [exch1_x]
    type = ExchangeCartLL
    variable = mag1_x
    component = 0
    mag_x = mag1_x
    mag_y = mag1_y
    mag_z = mag1_z
  []
  [exch1_y]
    type = ExchangeCartLL
    variable = mag1_y
    component = 1
    mag_x = mag1_x
    mag_y = mag1_y
    mag_z = mag1_z
  []
  [exch1_z]
    type = ExchangeCartLL
    variable = mag1_z
    component = 2
    mag_x = mag1_x
    mag_y = mag1_y
    mag_z = mag1_z
  []
  [exch2_x]
    type = ExchangeCartLL
    variable = mag2_x
    component = 0
    mag_x = mag2_x
    mag_y = mag2_y
    mag_z = mag2_z
  []
  [exch2_y]
    type = ExchangeCartLL
    variable = mag2_y
    component = 1
    mag_x = mag2_x
    mag_y = mag2_y
    mag_z = mag2_z
  []
  [exch2_z]
    type = ExchangeCartLL
    variable = mag2_z
    component = 2
    mag_x = mag2_x
    mag_y = mag2_y
    mag_z = mag2_z
  []
  [exch1afm_x]
    type = AFMLocalSublatticeExchangeCartLL
    variable = mag1_x
    mag_sub = 0
    component = 0
  []
  [exch1afm_y]
    type = AFMLocalSublatticeExchangeCartLL
    variable = mag1_y
    mag_sub = 0
    component = 1
  []
  [exch1afm_z]
    type = AFMLocalSublatticeExchangeCartLL
    variable = mag1_z
    mag_sub = 0
    component = 2
  []
  [exch2afm_x]
    type = AFMLocalSublatticeExchangeCartLL
    variable = mag2_x
    mag_sub = 1
    component = 0
  []
  [exch2afm_y]
    type = AFMLocalSublatticeExchangeCartLL
    variable = mag2_y
    mag_sub = 1
    component = 1
  []
  [exch2afm_z]
    type = AFMLocalSublatticeExchangeCartLL
    variable = mag2_z
    mag_sub = 1
    component = 2
  []
  [asc1_x]
    type = AFMHomogeneousAsymSpinCurrent
    variable = mag1_x
    mag_sub = 0
    component = 0
  []
  [asc1_y]
    type = AFMHomogeneousAsymSpinCurrent
    variable = mag1_y
    mag_sub = 0
    component = 1
  []
  [asc1_z]
    type = AFMHomogeneousAsymSpinCurrent
    variable = mag1_z
    mag_sub = 0
    component = 2
  []
  [asc2_x]
    type = AFMHomogeneousAsymSpinCurrent
    variable = mag2_x
    mag_sub = 1
    component = 0
  []
  [asc2_y]
    type = AFMHomogeneousAsymSpinCurrent
    variable = mag2_y
    mag_sub = 1
    component = 1
  []
  [asc2_z]
    type = AFMHomogeneousAsymSpinCurrent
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
  [llb1_x]
    type = LongitudinalLLB
    variable = mag1_x
    component = 0
    mag_x = mag1_x
    mag_y = mag1_y
    mag_z = mag1_z
  []
  [llb1_y]
    type = LongitudinalLLB
    variable = mag1_y
    component = 1
    mag_x = mag1_x
    mag_y = mag1_y
    mag_z = mag1_z
  []
  [llb1_z]
    type = LongitudinalLLB
    variable = mag1_z
    component = 2
    mag_x = mag1_x
    mag_y = mag1_y
    mag_z = mag1_z
  []
  [llb2_x]
    type = LongitudinalLLB
    variable = mag2_x
    component = 0
    mag_x = mag2_x
    mag_y = mag2_y
    mag_z = mag2_z
  []
  [llb2_y]
    type = LongitudinalLLB
    variable = mag2_y
    component = 1
    mag_x = mag2_x
    mag_y = mag2_y
    mag_z = mag2_z
  []
  [llb2_z]
    type = LongitudinalLLB
    variable = mag2_z
    component = 2
    mag_x = mag2_x
    mag_y = mag2_y
    mag_z = mag2_z
  []
[]

[Materials]
  [magnetic]
    type = GenericConstantMaterial
    prop_names = 'alpha De D0 K1 K1c Kt g0mu0Ms g0 Ae Ms beta alpha_long'
    prop_values = '0.8 78.3684 0.06261 -0.009030 -3.5249e-4 -2.4032e-5 48291.9 48291.9 2.0482 1.0 ${beta} 2.0868'
  []
[]

[BCs]
  [surf1_x]
    type = AFMHomogeneousAsymSpinCurrentSurface
    variable = mag1_x
    boundary = 'left right'
    mag_sub = 0
    component = 0
  []
  [surf1_y]
    type = AFMHomogeneousAsymSpinCurrentSurface
    variable = mag1_y
    boundary = 'left right'
    mag_sub = 0
    component = 1
  []
  [surf1_z]
    type = AFMHomogeneousAsymSpinCurrentSurface
    variable = mag1_z
    boundary = 'left right'
    mag_sub = 0
    component = 2
  []
  [surf2_x]
    type = AFMHomogeneousAsymSpinCurrentSurface
    variable = mag2_x
    boundary = 'left right'
    mag_sub = 1
    component = 0
  []
  [surf2_y]
    type = AFMHomogeneousAsymSpinCurrentSurface
    variable = mag2_y
    boundary = 'left right'
    mag_sub = 1
    component = 1
  []
  [surf2_z]
    type = AFMHomogeneousAsymSpinCurrentSurface
    variable = mag2_z
    boundary = 'left right'
    mag_sub = 1
    component = 2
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
  [Lx_avg]
    type = ElementAverageValue
    variable = Lx
    execute_on = 'initial timestep_end'
  []
  [Ly_avg]
    type = ElementAverageValue
    variable = Ly
    execute_on = 'initial timestep_end'
  []
  [Lz_avg]
    type = ElementAverageValue
    variable = Lz
    execute_on = 'initial timestep_end'
  []
  [Fexch]
    type = AFMExchangeStiffnessEnergy
    Neel_L_x = Lx
    Neel_L_y = Ly
    Neel_L_z = Lz
    execute_on = 'initial timestep_end'
  []
  [Fsuper]
    type = AFMSublatticeSuperexchangeEnergy
    execute_on = 'initial timestep_end'
  []
  [Fdmi]
    type = AFMSublatticeDMIEnergy
    execute_on = 'initial timestep_end'
  []
  [Fcycloid]
    type = AFMHomogeneousAsymSpinCurrentEnergy
    execute_on = 'initial timestep_end'
  []
  [Fep1]
    type = AFMEasyPlaneAnisotropyEnergy
    mag_x = mag1_x
    mag_y = mag1_y
    mag_z = mag1_z
    execute_on = 'initial timestep_end'
  []
  [Fsia1]
    type = AFMSingleIonCubicSixthAnisotropyEnergy
    mag_x = mag1_x
    mag_y = mag1_y
    mag_z = mag1_z
    execute_on = 'initial timestep_end'
  []
  [Fllb1]
    type = MagneticExcessLLBEnergy
    mag_x = mag1_x
    mag_y = mag1_y
    mag_z = mag1_z
    execute_on = 'initial timestep_end'
  []
  [Fep2]
    type = AFMEasyPlaneAnisotropyEnergy
    mag_x = mag2_x
    mag_y = mag2_y
    mag_z = mag2_z
    execute_on = 'initial timestep_end'
  []
  [Fsia2]
    type = AFMSingleIonCubicSixthAnisotropyEnergy
    mag_x = mag2_x
    mag_y = mag2_y
    mag_z = mag2_z
    execute_on = 'initial timestep_end'
  []
  [Fllb2]
    type = MagneticExcessLLBEnergy
    mag_x = mag2_x
    mag_y = mag2_y
    mag_z = mag2_z
    execute_on = 'initial timestep_end'
  []
  [vol]
    type = VolumePostprocessor
    execute_on = 'initial timestep_end'
  []
  [Fsurf]
    type = AFMHomogeneousAsymSpinCurrentSurfaceEnergy
    boundary = 'left right'
    execute_on = 'initial timestep_end'
  []
  [fmag]
    type = ParsedPostprocessor
    expression = '(Fmag + Fsurf)/vol'
    pp_names = 'Fmag Fsurf vol'
    execute_on = 'initial timestep_end'
  []
  [Fmag]
    type = LinearCombinationPostprocessor
    pp_names = 'Fexch Fsuper Fdmi Fcycloid Fep1 Fep2 Fsia1 Fsia2 Fllb1 Fllb2'
    pp_coefs = '1 1 1 1 1 1 1 1 1 1'
    execute_on = 'initial timestep_end'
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
  nl_rel_tol = 1e-8
  num_steps = 30
  dtmax = 2e-6
  [TimeIntegrator]
    type = ImplicitEuler
  []
  [TimeStepper]
    type = IterationAdaptiveDT
    optimal_iterations = 6
    dt = 1e-10
    growth_factor = 2.0
  []
[]

[Outputs]
  print_linear_residuals = false
  perf_graph_live = false
  csv = true
[]
