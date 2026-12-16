C11 = 295179
C12 = 117572.388
C44 = 74076.563

[Mesh]
  [gen]
    type = GeneratedMeshGenerator
    dim = 3
    elem_type = HEX8
  []
  [pin]
    type = ExtraNodesetGenerator
    input = gen
    coord = '0 0 0'
    new_boundary = 100
  []
[]

[GlobalParams]
  displacements = 'u_x u_y u_z'
[]

[Ferret/CubicParentBFOPhaseField]
  model = polar_elastic
  displacements = 'u_x u_y u_z'
  global_strain = global_strain
  polar_time_scale = 1000
  tilt_time_scale = 10
  # Fedorova & Iniguez, PRB 106, 165122 (2022) is a 0 K fit. For a temperature T, scale
  # alpha1 by (1 - T/1100) and beta1 by (1 - T/1200); 300 K: alpha1 = -2046.03566,
  # beta1 = -10.3324728 (bulk P_i = 0.428376 C/m^2, A_i = 6.88632 deg).
  alpha_ijkl_val = '-2813.29903 1723.08527 2240.655 0 0 0 0 0 0 0'
  beta_ijkl_val = '-13.7766304 0.0349287098 0.0498889548 0 0 0 0 0 0 0'
  t_ijkl_val = '12.51732883 18.05213636 -36.15258350 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0'
  G_ij_val = '1000 12e-3 -3.0e-3 3.0e-3 0.0'
  H_ij_val = '1000 2.0e-4 -0.2e-3 0.8e-3 0.0'
  Q_ij_val = '0.0603853541 -0.0111261157 0.0351304348'
  R_ij_val = '8.77852771e-05 -2.95236358e-05 -0.000125543478'
  C_ij_val = '${C11} ${C12} ${C44}'
[]

[Variables]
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
[]

[ICs]
  [Px]
    type = ConstantIC
    variable = polar_x
    value = 0.4
  []
  [Py]
    type = ConstantIC
    variable = polar_y
    value = 0.4
  []
  [Pz]
    type = ConstantIC
    variable = polar_z
    value = 0.4
  []
  [Ax]
    type = ConstantIC
    variable = antiphase_A_x
    value = 6.5
  []
  [Ay]
    type = ConstantIC
    variable = antiphase_A_y
    value = 6.5
  []
  [Az]
    type = ConstantIC
    variable = antiphase_A_z
    value = 6.5
  []
[]

[Kernels]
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
[]

[ScalarKernels]
  [global_strain]
    type = GlobalStrainExactJacobian
    variable = global_strain
    global_strain_uo = global_strain_uo
  []
[]

[Materials]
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
[]

[BCs]
  [Periodic]
    [all]
      auto_direction = 'x y z'
      variable = 'u_x u_y u_z polar_x polar_y polar_z antiphase_A_x antiphase_A_y antiphase_A_z'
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
[]

[UserObjects]
  [global_strain_uo]
    type = GlobalStrainUserObject
    applied_stress_tensor = '0 0 0 0 0 0'
    execute_on = 'Initial Linear Nonlinear'
  []
[]

[Postprocessors]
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
  scheme = 'bdf2'
  nl_abs_tol = 1e-10
  nl_rel_tol = 1e-10
  num_steps = 12
  [TimeStepper]
    type = IterationAdaptiveDT
    optimal_iterations = 8
    dt = 0.5
    growth_factor = 2.0
  []
[]

[Outputs]
  print_linear_residuals = false
  perf_graph_live = false
  csv = true
[]
