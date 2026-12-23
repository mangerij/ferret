[Mesh]
  [gen]
    type = GeneratedMeshGenerator
    dim = 3
    nx = 4
    ny = 4
    nz = 2
    xmax = 4
    ymax = 4
    zmax = 1
  []
  [pin]
    type = ExtraNodesetGenerator
    input = gen
    new_boundary = pin
    coord = '0 0 0'
  []
  [pin_top]
    type = ExtraNodesetGenerator
    input = pin
    new_boundary = pin_top
    coord = '0 0 1'
  []
[]

[GlobalParams]
  polar_x = polar_x
  polar_y = polar_y
  polar_z = polar_z
  displacements = 'u_x u_y u_z'
[]

[Variables]
  [global_strain]
    order = SIXTH
    family = SCALAR
  []
  [u_x]
  []
  [u_y]
  []
  [u_z]
  []
[]

[AuxVariables]
  [polar_x]
    [InitialCondition]
      type = FunctionIC
      function = '0.25*sin(pi*x/2)+0.05*cos(0.9*z)'
    []
  []
  [polar_y]
    [InitialCondition]
      type = FunctionIC
      function = '0.15*cos(pi*(x-y)/2+0.3*z)'
    []
  []
  [polar_z]
    [InitialCondition]
      type = FunctionIC
      function = '0.1*sin(pi*y/2+0.8*z)+0.04'
    []
  []
  [euler_1]
    order = CONSTANT
    family = MONOMIAL
  []
  [euler_2]
    order = CONSTANT
    family = MONOMIAL
  []
  [euler_3]
    order = CONSTANT
    family = MONOMIAL
  []
[]

[AuxKernels]
  [euler_1]
    type = FunctionAux
    variable = euler_1
    function = 'if(x<2, -50, 25)'
    execute_on = initial
  []
  [euler_2]
    type = FunctionAux
    variable = euler_2
    function = 'if(x<2, -40, 0)'
    execute_on = initial
  []
  [euler_3]
    type = FunctionAux
    variable = euler_3
    function = 'if(x<2, -30, 0)'
    execute_on = initial
  []
[]

[Kernels]
  [sd_x]
    type = StressDivergenceTensors
    variable = u_x
    component = 0
    eigenstrain_names = ferro
  []
  [gs_x]
    type = GlobalStrainOffDiag
    variable = u_x
    component = 0
    global_strain = global_strain
    global_strain_uo = global_strain_uo
  []
  [sd_y]
    type = StressDivergenceTensors
    variable = u_y
    component = 1
    eigenstrain_names = ferro
  []
  [gs_y]
    type = GlobalStrainOffDiag
    variable = u_y
    component = 1
    global_strain = global_strain
    global_strain_uo = global_strain_uo
  []
  [sd_z]
    type = StressDivergenceTensors
    variable = u_z
    component = 2
    eigenstrain_names = ferro
  []
  [gs_z]
    type = GlobalStrainOffDiag
    variable = u_z
    component = 2
    global_strain = global_strain
    global_strain_uo = global_strain_uo
  []
[]

[ScalarKernels]
  [global_strain]
    type = GlobalStrainExactJacobian
    variable = global_strain
    global_strain_uo = global_strain_uo
  []
[]

[BCs]
  [Periodic]
    [all]
      auto_direction = 'x y'
      variable = 'u_x u_y u_z'
    []
  []
  [pin_x]
    type = DirichletBC
    variable = u_x
    boundary = pin
    value = 0
  []
  [pin_y]
    type = DirichletBC
    variable = u_y
    boundary = pin
    value = 0
  []
  [pin_z]
    type = DirichletBC
    variable = u_z
    boundary = pin
    value = 0
  []
  [pin_top_x]
    type = DirichletBC
    variable = u_x
    boundary = pin_top
    value = 0
  []
  [pin_top_y]
    type = DirichletBC
    variable = u_y
    boundary = pin_top
    value = 0
  []
[]

[Materials]
  [coefficients]
    type = GenericConstantMaterial
    prop_names = 'Q11 Q12 Q44'
    prop_values = '0.11 -0.045 0.029'
  []
  [elasticity_tensor]
    type = ComputeElasticityTensorCP
    fill_method = symmetric9
    C_ijkl = '275.0 179.0 179.0 275.0 179.0 275.0 54.3 54.3 54.3'
    euler_angle_variables = 'euler_1 euler_2 euler_3'
  []
  [strain]
    type = ComputeSmallStrain
    eigenstrain_names = ferro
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
  [ferro]
    type = ComputeCubicCrysFrameElectrostrictiveEigenstrain
    eigenstrain_name = ferro
  []
[]

[Postprocessors]
  [Felastic]
    type = ElasticEnergy
  []
  [eps_xx]
    type = ScalarVariable
    variable = global_strain
    component = 0
  []
  [eps_yy]
    type = ScalarVariable
    variable = global_strain
    component = 1
  []
  [eps_xy]
    type = ScalarVariable
    variable = global_strain
    component = 5
  []
[]

[UserObjects]
  [global_strain_uo]
    type = GlobalStrainUserObject
    execute_on = 'initial linear nonlinear'
  []
[]

[Preconditioning]
  [smp]
    type = SMP
    full = true
  []
[]

[Executioner]
  type = Steady
  solve_type = NEWTON
  petsc_options_iname = '-pc_type'
  petsc_options_value = 'lu'
  nl_abs_tol = 1e-12
  nl_rel_tol = 1e-10
[]

[Outputs]
  csv = true
[]
