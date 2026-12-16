L = 16
sPx = 1
sPy = -1
sPz = -1
sAx = -1
sAy = 1
sAz = 1
p0 = 0.50678797225306
a0 = 7.8952307443232
f0 = -2371.96900303
w = 0.05
hf = 0.02
hm = 0.05
hc = 0.25
G11 = 8.72102022
G12 = 4.27897978
G44 = 2.78194711
H11 = 1.83452098e-05
H12 = -0.0123746380
H44 = 0.188478964

C11 = 295179
C12 = 117572.388
C44 = 74076.563
Q11 = 0.0603853541
Q12 = -0.0111261157
Q44 = 0.0351304348
R11 = 8.77852771e-05
R12 = -2.95236358e-05
R44 = -0.000125543478

[Mesh]
  [gen]
    type = CartesianMeshGenerator
    dim = 3
    dx = '${fparse L/4-3} 2 2 2 ${fparse L/2-6} 2 2 2 ${fparse L/4-3}'
    ix = '${fparse int((L/4-3)/hc)} ${fparse int(2/hm)} ${fparse int(2/hf)} ${fparse int(2/hm)} ${fparse int((L/2-6)/hc)} ${fparse int(2/hm)} ${fparse int(2/hf)} ${fparse int(2/hm)} ${fparse int((L/4-3)/hc)}'
    dy = 1
    dz = 1
  []
  [pin]
    type = ExtraNodesetGenerator
    input = gen
    coord = '0 0 0'
    new_boundary = 100
  []
[]

[GlobalParams]
  len_scale = 1.0
  polar_x = polar_x
  polar_y = polar_y
  polar_z = polar_z
  antiphase_A_x = antiphase_A_x
  antiphase_A_y = antiphase_A_y
  antiphase_A_z = antiphase_A_z
  displacements = 'u_x u_y u_z'
  potential_E_int = potential_E_int
[]

[Variables]
  [potential_E_int]
  []
  [u_x]
  []
  [u_y]
  []
  [u_z]
  []
  [global_strain]
    order = SIXTH
    family = SCALAR
  []
  [polar_x]
    [InitialCondition]
      type = FunctionIC
      function = ic_Px
    []
  []
  [polar_y]
    [InitialCondition]
      type = FunctionIC
      function = ic_Py
    []
  []
  [polar_z]
    [InitialCondition]
      type = FunctionIC
      function = ic_Pz
    []
  []
  [antiphase_A_x]
    [InitialCondition]
      type = FunctionIC
      function = ic_Ax
    []
  []
  [antiphase_A_y]
    [InitialCondition]
      type = FunctionIC
      function = ic_Ay
    []
  []
  [antiphase_A_z]
    [InitialCondition]
      type = FunctionIC
      function = ic_Az
    []
  []
[]

[Functions]
  [ic_Px]
    type = ParsedFunction
    expression = '${p0}*(1 + (${sPx} - 1)*0.5*(tanh((x - ${fparse L/4})/${w}) - tanh((x - ${fparse 3*L/4})/${w})))'
  []
  [ic_Ax]
    type = ParsedFunction
    expression = '${a0}*(1 + (${sAx} - 1)*0.5*(tanh((x - ${fparse L/4})/${w}) - tanh((x - ${fparse 3*L/4})/${w})))'
  []
  [ic_Py]
    type = ParsedFunction
    expression = '${p0}*(1 + (${sPy} - 1)*0.5*(tanh((x - ${fparse L/4})/${w}) - tanh((x - ${fparse 3*L/4})/${w})))'
  []
  [ic_Ay]
    type = ParsedFunction
    expression = '${a0}*(1 + (${sAy} - 1)*0.5*(tanh((x - ${fparse L/4})/${w}) - tanh((x - ${fparse 3*L/4})/${w})))'
  []
  [ic_Pz]
    type = ParsedFunction
    expression = '${p0}*(1 + (${sPz} - 1)*0.5*(tanh((x - ${fparse L/4})/${w}) - tanh((x - ${fparse 3*L/4})/${w})))'
  []
  [ic_Az]
    type = ParsedFunction
    expression = '${a0}*(1 + (${sAz} - 1)*0.5*(tanh((x - ${fparse L/4})/${w}) - tanh((x - ${fparse 3*L/4})/${w})))'
  []
[]

[Kernels]
  [phi_P]
    type = PolarElectricEStrong
    variable = potential_E_int
  []
  [phi_lap]
    type = Electrostatics
    variable = potential_E_int
  []
  [pe_x]
    type = PolarElectricPStrong
    variable = polar_x
    component = 0
  []
  [pe_y]
    type = PolarElectricPStrong
    variable = polar_y
    component = 1
  []
  [pe_z]
    type = PolarElectricPStrong
    variable = polar_z
    component = 2
  []
  [sdt_x]
    type = StressDivergenceTensors
    variable = u_x
    component = 0
    eigenstrain_names = 'ferro roto'
    coupled_variables = 'polar_x polar_y polar_z antiphase_A_x antiphase_A_y antiphase_A_z'
  []
  [sdt_y]
    type = StressDivergenceTensors
    variable = u_y
    component = 1
    eigenstrain_names = 'ferro roto'
    coupled_variables = 'polar_x polar_y polar_z antiphase_A_x antiphase_A_y antiphase_A_z'
  []
  [sdt_z]
    type = StressDivergenceTensors
    variable = u_z
    component = 2
    eigenstrain_names = 'ferro roto'
    coupled_variables = 'polar_x polar_y polar_z antiphase_A_x antiphase_A_y antiphase_A_z'
  []
  [gs_x]
    type = GlobalStrainOffDiag
    variable = u_x
    component = 0
    global_strain = global_strain
  []
  [gs_y]
    type = GlobalStrainOffDiag
    variable = u_y
    component = 1
    global_strain = global_strain
  []
  [gs_z]
    type = GlobalStrainOffDiag
    variable = u_z
    component = 2
    global_strain = global_strain
  []

  [bed_x]
    type = BulkEnergyDerivativeEighth
    variable = polar_x
    component = 0
  []
  [bed_y]
    type = BulkEnergyDerivativeEighth
    variable = polar_y
    component = 1
  []
  [bed_z]
    type = BulkEnergyDerivativeEighth
    variable = polar_z
    component = 2
  []
  [walled_x]
    type = WallEnergyDerivative
    variable = polar_x
    component = 0
  []
  [walled_y]
    type = WallEnergyDerivative
    variable = polar_y
    component = 1
  []
  [walled_z]
    type = WallEnergyDerivative
    variable = polar_z
    component = 2
  []
  [rp_x]
    type = RotoPolarCoupledEnergyPolarDerivativeAlt
    variable = polar_x
    component = 0
  []
  [rp_y]
    type = RotoPolarCoupledEnergyPolarDerivativeAlt
    variable = polar_y
    component = 1
  []
  [rp_z]
    type = RotoPolarCoupledEnergyPolarDerivativeAlt
    variable = polar_z
    component = 2
  []
  [es_x]
    type = CubicParentElasticPDerivative
    variable = polar_x
    component = 0
    global_strain = global_strain
  []
  [es_y]
    type = CubicParentElasticPDerivative
    variable = polar_y
    component = 1
    global_strain = global_strain
  []
  [es_z]
    type = CubicParentElasticPDerivative
    variable = polar_z
    component = 2
    global_strain = global_strain
  []
  [pt_x]
    type = TimeDerivativeScaled
    variable = polar_x
    time_scale = 1000
  []
  [pt_y]
    type = TimeDerivativeScaled
    variable = polar_y
    time_scale = 1000
  []
  [pt_z]
    type = TimeDerivativeScaled
    variable = polar_z
    time_scale = 1000
  []

  [rbed_x]
    type = RotoBulkEnergyDerivativeEighthAlt
    variable = antiphase_A_x
    component = 0
  []
  [rbed_y]
    type = RotoBulkEnergyDerivativeEighthAlt
    variable = antiphase_A_y
    component = 1
  []
  [rbed_z]
    type = RotoBulkEnergyDerivativeEighthAlt
    variable = antiphase_A_z
    component = 2
  []
  [awalled_x]
    type = AFDWallEnergyDerivative
    variable = antiphase_A_x
    component = 0
  []
  [awalled_y]
    type = AFDWallEnergyDerivative
    variable = antiphase_A_y
    component = 1
  []
  [awalled_z]
    type = AFDWallEnergyDerivative
    variable = antiphase_A_z
    component = 2
  []
  [ra_x]
    type = RotoPolarCoupledEnergyDistortDerivativeAlt
    variable = antiphase_A_x
    component = 0
  []
  [ra_y]
    type = RotoPolarCoupledEnergyDistortDerivativeAlt
    variable = antiphase_A_y
    component = 1
  []
  [ra_z]
    type = RotoPolarCoupledEnergyDistortDerivativeAlt
    variable = antiphase_A_z
    component = 2
  []
  [rs_x]
    type = CubicParentElasticADerivative
    variable = antiphase_A_x
    component = 0
    global_strain = global_strain
  []
  [rs_y]
    type = CubicParentElasticADerivative
    variable = antiphase_A_y
    component = 1
    global_strain = global_strain
  []
  [rs_z]
    type = CubicParentElasticADerivative
    variable = antiphase_A_z
    component = 2
    global_strain = global_strain
  []
  [at_x]
    type = TimeDerivativeScaled
    variable = antiphase_A_x
    time_scale = 10
  []
  [at_y]
    type = TimeDerivativeScaled
    variable = antiphase_A_y
    time_scale = 10
  []
  [at_z]
    type = TimeDerivativeScaled
    variable = antiphase_A_z
    time_scale = 10
  []
[]

[ScalarKernels]
  [global_strain]
    type = GlobalStrainExactJacobian
    variable = global_strain
    global_strain_uo = global_strain_uo
  []
[]

[AuxVariables]
  [e00]
    order = CONSTANT
    family = MONOMIAL
  []
  [e11]
    order = CONSTANT
    family = MONOMIAL
  []
  [e22]
    order = CONSTANT
    family = MONOMIAL
  []
  [e12]
    order = CONSTANT
    family = MONOMIAL
  []
  [e02]
    order = CONSTANT
    family = MONOMIAL
  []
  [e01]
    order = CONSTANT
    family = MONOMIAL
  []
[]

[AuxKernels]
  [e00]
    type = RankTwoAux
    variable = e00
    rank_two_tensor = total_strain
    index_i = 0
    index_j = 0
  []
  [e11]
    type = RankTwoAux
    variable = e11
    rank_two_tensor = total_strain
    index_i = 1
    index_j = 1
  []
  [e22]
    type = RankTwoAux
    variable = e22
    rank_two_tensor = total_strain
    index_i = 2
    index_j = 2
  []
  [e12]
    type = RankTwoAux
    variable = e12
    rank_two_tensor = total_strain
    index_i = 1
    index_j = 2
  []
  [e02]
    type = RankTwoAux
    variable = e02
    rank_two_tensor = total_strain
    index_i = 0
    index_j = 2
  []
  [e01]
    type = RankTwoAux
    variable = e01
    rank_two_tensor = total_strain
    index_i = 0
    index_j = 1
  []
[]

[Materials]
  [Landau_P]
    # Fedorova & Iniguez, PRB 106, 165122 (2022) is a 0 K fit. For a temperature T, scale
    # alpha1 by (1 - T/1100) and beta1 by (1 - T/1200); 300 K: alpha1 = -2046.03566,
    # beta1 = -10.3324728 (bulk P_i = 0.428376 C/m^2, A_i = 6.88632 deg), so p0 = 0.428376,
    # a0 = 6.88632 and f0 = -1298.15860.
    type = GenericConstantMaterial
    prop_names = 'alpha1 alpha11 alpha12 alpha111 alpha112 alpha123 alpha1111 alpha1112 alpha1122 alpha1123'
    prop_values = '-2813.29903 1723.08527 2240.655 0 0 0 0 0 0 0'
  []
  [Landau_A]
    type = GenericConstantMaterial
    prop_names = 'beta1 beta11 beta12 beta111 beta112 beta123 beta1111 beta1112 beta1122 beta1123'
    prop_values = '-13.7766304 0.0349287098 0.0498889548 0 0 0 0 0 0 0'
  []
  [P_A_couple]
    type = GenericConstantMaterial
    prop_names = 't1111 t1122 t1212 t42111111 t24111111 t42111122 t24112222 t42112233 t24112233 t42112211 t24111122 t42111212 t42123312 t24121112 t24121233 t6211111111 t2611111111 t6211111122 t2611222222 t4411111111 t4411112222'
    prop_values = '13.7043374 17.749215 -37.4594117 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0'
  []
  [Landau_G]
    type = GenericConstantMaterial
    prop_names = 'G110 G11_G110 G12_G110 G44_G110 G44P_G110'
    prop_values = '1 ${G11} ${G12} ${G44} 0.0'
  []
  [Landau_H]
    type = GenericConstantMaterial
    prop_names = 'H110 H11_H110 H12_H110 H44_H110 H44P_H110'
    prop_values = '1 ${H11} ${H12} ${H44} 0.0'
  []
  [mat_C]
    type = GenericConstantMaterial
    prop_names = 'C11 C12 C44'
    prop_values = '${C11} ${C12} ${C44}'
  []
  [mat_Q]
    type = GenericConstantMaterial
    prop_names = 'Q11 Q12 Q44'
    prop_values = '${Q11} ${Q12} ${Q44}'
  []
  [mat_R]
    type = GenericConstantMaterial
    prop_names = 'R11 R12 R44'
    prop_values = '${R11} ${R12} ${R44}'
  []
  [elasticity_tensor]
    type = ComputeElasticityTensor
    fill_method = symmetric9
    C_ijkl = '${C11} ${C12} ${C12} ${C11} ${C12} ${C11} ${C44} ${C44} ${C44}'
  []
  [ferro]
    type = ComputeCubicParentElectrostrictiveStrain
    eigenstrain_name = ferro
  []
  [roto]
    type = ComputeSpontaneousRotostrictiveStrain
    eigenstrain_name = roto
  []
  [strain]
    type = ComputeSmallStrain
    eigenstrain_names = 'ferro roto'
    global_strain = global_strain
  []
  [global_strain]
    type = ComputeGlobalStrain
    scalar_global_strain = global_strain
    global_strain_uo = global_strain_uo
  []
  [stress]
    type = ComputeLinearElasticStress
  []
  [permittivity]
    type = GenericConstantMaterial
    prop_names = 'permittivity'
    prop_values = '8.854187e-5'
  []
  [fold_excess]
    type = ParsedMaterial
    property_name = fold_excess
    coupled_variables = 'polar_x polar_y polar_z antiphase_A_x antiphase_A_y antiphase_A_z'
    expression = '1.18700857*(polar_x^2*antiphase_A_x^2 + polar_y^2*antiphase_A_y^2 + polar_z^2*antiphase_A_z^2) - 0.302921354*(polar_x^2*(antiphase_A_y^2 + antiphase_A_z^2) + polar_y^2*(antiphase_A_x^2 + antiphase_A_z^2) + polar_z^2*(antiphase_A_x^2 + antiphase_A_y^2)) - 1.3068282*(antiphase_A_x*antiphase_A_y*polar_x*polar_y + antiphase_A_x*antiphase_A_z*polar_x*polar_z + antiphase_A_y*antiphase_A_z*polar_y*polar_z)'
  []
  [sed]
    type = StrainEnergyDensity
    incremental = false
  []
[]

[BCs]
  [Periodic]
    [all]
      auto_direction = 'x y z'
      variable = 'potential_E_int u_x u_y u_z polar_x polar_y polar_z antiphase_A_x antiphase_A_y antiphase_A_z'
    []
  []
  [pin_x]
    type = DirichletBC
    boundary = 100
    variable = u_x
    value = 0
  []
  [pin_y]
    type = DirichletBC
    boundary = 100
    variable = u_y
    value = 0
  []
  [pin_z]
    type = DirichletBC
    boundary = 100
    variable = u_z
    value = 0
  []
  [pin_phi]
    type = DirichletBC
    boundary = 100
    variable = potential_E_int
    value = 0
  []
[]

[UserObjects]
  [global_strain_uo]
    type = GlobalStrainUserObject
    applied_stress_tensor = '0 0 0 0 0 0'
    execute_on = 'Initial Linear Nonlinear'
  []
[]

[Postprocessors]
  [FgP]
    type = WallEnergy
  []
  [FgA]
    type = AFDWallEnergy
  []
  [Fele]
    type = ElectrostaticEnergy
  []
  [Ffold]
    type = ElementIntegralMaterialProperty
    mat_prop = fold_excess
  []
  [Felastic]
    type = ElementIntegralMaterialProperty
    mat_prop = strain_energy_density
  []
  [Ftrue]
    type = LinearCombinationPostprocessor
    pp_names = 'Fbulk Froto Fcoupled Ffold Felastic FgP FgA Fele'
    pp_coefs = '1 1 1 -1 1 1 1 1'
  []
  [sigma]
    type = ParsedPostprocessor
    pp_names = 'Ftrue'
    expression = '(Ftrue - ${f0}*${L})/2'
  []
  [Fbulk]
    type = BulkEnergyEighth
  []
  [Froto]
    type = RotoBulkEnergyEighth
  []
  [Fcoupled]
    type = RotoPolarCoupledEnergyEighth
  []
  [Flandau]
    type = LinearCombinationPostprocessor
    pp_names = 'Fbulk Froto Fcoupled'
    pp_coefs = '1 1 1'
  []
  [Px]
    type = ElementAverageValue
    variable = polar_x
  []
  [Py]
    type = ElementAverageValue
    variable = polar_y
  []
  [Pz]
    type = ElementAverageValue
    variable = polar_z
  []
  [Ax]
    type = ElementAverageValue
    variable = antiphase_A_x
  []
  [Ay]
    type = ElementAverageValue
    variable = antiphase_A_y
  []
  [Az]
    type = ElementAverageValue
    variable = antiphase_A_z
  []
  [e00]
    type = ElementAverageValue
    variable = e00
  []
  [e11]
    type = ElementAverageValue
    variable = e11
  []
  [e22]
    type = ElementAverageValue
    variable = e22
  []
  [e12]
    type = ElementAverageValue
    variable = e12
  []
  [e02]
    type = ElementAverageValue
    variable = e02
  []
  [e01]
    type = ElementAverageValue
    variable = e01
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
  scheme = 'implicit-euler'
  nl_abs_tol = 2e-8
  nl_rel_tol = 1e-10
  nl_max_its = 15
  num_steps = 3
  steady_state_detection = true
  steady_state_tolerance = 1e-10
  dtmax = 1e4
  [TimeStepper]
    type = IterationAdaptiveDT
    optimal_iterations = 6
    dt = 1e-3
    growth_factor = 1.5
  []
[]

[Outputs]
  print_linear_residuals = false
  perf_graph_live = false
  csv = true
[]
