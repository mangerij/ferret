lam = 16.0
nx = 12
beta = -3.2172
P0 = 0.428375667
A0 = 6.88631633
Pmob = 0.01

[Mesh]
  [gen]
    type = GeneratedMeshGenerator
    dim = 3
    nx = ${nx}
    ny = ${nx}
    nz = 1
    xmax = ${fparse sqrt(2)*lam}
    ymax = ${fparse sqrt(2)*lam}
    zmax = 0.5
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

[Functions]
  [m1x]
    type = ParsedFunction
    expression = '0.707106781187*cos(2*pi*(x-y)/(sqrt(2)*${lam})) + 0.577350269190*sin(2*pi*(x-y)/(sqrt(2)*${lam}))'
  []
  [m1y]
    type = ParsedFunction
    expression = '-0.707106781187*cos(2*pi*(x-y)/(sqrt(2)*${lam})) + 0.577350269190*sin(2*pi*(x-y)/(sqrt(2)*${lam}))'
  []
  [m1z]
    type = ParsedFunction
    expression = '0.577350269190*sin(2*pi*(x-y)/(sqrt(2)*${lam}))'
  []
  [m2x]
    type = ParsedFunction
    expression = '-0.707106781187*cos(2*pi*(x-y)/(sqrt(2)*${lam})) - 0.577350269190*sin(2*pi*(x-y)/(sqrt(2)*${lam}))'
  []
  [m2y]
    type = ParsedFunction
    expression = '0.707106781187*cos(2*pi*(x-y)/(sqrt(2)*${lam})) - 0.577350269190*sin(2*pi*(x-y)/(sqrt(2)*${lam}))'
  []
  [m2z]
    type = ParsedFunction
    expression = '-0.577350269190*sin(2*pi*(x-y)/(sqrt(2)*${lam}))'
  []
[]

[Variables]
  [polar_x]
    initial_condition = ${P0}
  []
  [polar_y]
    initial_condition = ${P0}
  []
  [polar_z]
    initial_condition = ${P0}
  []
  [mag1_x]
    [InitialCondition]
      type = FunctionIC
      function = m1x
    []
  []
  [mag1_y]
    [InitialCondition]
      type = FunctionIC
      function = m1y
    []
  []
  [mag1_z]
    [InitialCondition]
      type = FunctionIC
      function = m1z
    []
  []
  [mag2_x]
    [InitialCondition]
      type = FunctionIC
      function = m2x
    []
  []
  [mag2_y]
    [InitialCondition]
      type = FunctionIC
      function = m2y
    []
  []
  [mag2_z]
    [InitialCondition]
      type = FunctionIC
      function = m2z
    []
  []
[]

[AuxVariables]
  [tilt]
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
  [tilt]
    type = ParsedAux
    variable = tilt
    coupled_variables = 'polar_x polar_y'
    expression = '(polar_x - polar_y)/sqrt(2)'
    execute_on = 'initial timestep_end'
  []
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
  [pt_x]
    type = TimeDerivativeScaled
    variable = polar_x
    time_scale = ${Pmob}
  []
  [bed_x]
    type = BulkEnergyDerivativeEighth
    variable = polar_x
    component = 0
  []
  [walled_x]
    type = WallEnergyDerivative
    variable = polar_x
    component = 0
  []
  [rp_x]
    type = RotoPolarCoupledEnergyPolarDerivativeAlt
    variable = polar_x
    component = 0
  []
  [ba_ep_x]
    type = AFMEasyPlaneAnisotropyPolarDerivative
    variable = polar_x
    component = 0
  []
  [ba_lif_x]
    type = AFMHomogeneousAsymSpinCurrentPolarDerivative
    variable = polar_x
    component = 0
  []
  [pt_y]
    type = TimeDerivativeScaled
    variable = polar_y
    time_scale = ${Pmob}
  []
  [bed_y]
    type = BulkEnergyDerivativeEighth
    variable = polar_y
    component = 1
  []
  [walled_y]
    type = WallEnergyDerivative
    variable = polar_y
    component = 1
  []
  [rp_y]
    type = RotoPolarCoupledEnergyPolarDerivativeAlt
    variable = polar_y
    component = 1
  []
  [ba_ep_y]
    type = AFMEasyPlaneAnisotropyPolarDerivative
    variable = polar_y
    component = 1
  []
  [ba_lif_y]
    type = AFMHomogeneousAsymSpinCurrentPolarDerivative
    variable = polar_y
    component = 1
  []
  [pt_z]
    type = TimeDerivativeScaled
    variable = polar_z
    time_scale = ${Pmob}
  []
  [bed_z]
    type = BulkEnergyDerivativeEighth
    variable = polar_z
    component = 2
  []
  [walled_z]
    type = WallEnergyDerivative
    variable = polar_z
    component = 2
  []
  [rp_z]
    type = RotoPolarCoupledEnergyPolarDerivativeAlt
    variable = polar_z
    component = 2
  []
  [ba_ep_z]
    type = AFMEasyPlaneAnisotropyPolarDerivative
    variable = polar_z
    component = 2
  []
  [ba_lif_z]
    type = AFMHomogeneousAsymSpinCurrentPolarDerivative
    variable = polar_z
    component = 2
  []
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
  [Landau_P]
    type = GenericConstantMaterial
    prop_names = 'alpha1 alpha11 alpha12 alpha111 alpha112 alpha123 alpha1111 alpha1112 alpha1122 alpha1123'
    prop_values = '-2046.03566 1723.08527 2240.655 0 0 0 0 0 0 0'
  []
  [P_A_couple]
    type = GenericConstantMaterial
    prop_names = 't1111 t1122 t1212 t42111111 t24111111 t42111122 t24112222 t42112233 t24112233 t42112211 t24111122 t42111212 t42123312 t24121112 t24121233 t6211111111 t2611111111 t6211111122 t2611222222 t4411111111 t4411112222'
    prop_values = '12.5173288 18.0521363 -36.1525835 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0'
  []
  [Landau_G]
    type = GenericConstantMaterial
    prop_names = 'G110 G11_G110 G12_G110 G44_G110 G44P_G110'
    prop_values = '1000 12e-3 -3.0e-3 3.0e-3 0.0'
  []
  [magnetic]
    type = GenericConstantMaterial
    prop_names = 'alpha De D0 K1 K1c Kt g0mu0Ms g0 Ae Ms beta alpha_long'
    prop_values = '0.8 78.3684 0.06261 -0.009030 -3.5249e-4 -2.4032e-5 48291.9 48291.9 2.0482 1.0 ${beta} 2.0868'
  []
[]

[BCs]
  [Periodic]
    [all]
      auto_direction = 'x y z'
      variable = 'polar_x polar_y polar_z mag1_x mag1_y mag1_z mag2_x mag2_y mag2_z'
    []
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
  [Px]
    type = ElementAverageValue
    variable = polar_x
    execute_on = 'initial timestep_end'
  []
  [Pz]
    type = ElementAverageValue
    variable = polar_z
    execute_on = 'initial timestep_end'
  []
  [tilt_max]
    type = ElementExtremeValue
    variable = tilt
    value_type = max
    execute_on = 'initial timestep_end'
  []
  [tilt_min]
    type = ElementExtremeValue
    variable = tilt
    value_type = min
    execute_on = 'initial timestep_end'
  []
  [FbP]
    type = BulkEnergyEighth
    execute_on = 'initial timestep_end'
  []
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
  num_steps = 4
  dtmax = 5e-8
  [TimeIntegrator]
    type = NewmarkBeta
  []
  [TimeStepper]
    type = IterationAdaptiveDT
    optimal_iterations = 6
    dt = 1e-9
    growth_factor = 2.0
  []
[]

[Outputs]
  print_linear_residuals = false
  perf_graph_live = false
  csv = true
[]
