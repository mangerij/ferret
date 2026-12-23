[Mesh]
  type = GeneratedMesh
  dim = 3
  nx = 4
  ny = 2
  nz = 2
  xmax = 4
  ymax = 2
  zmax = 2
[]

[GlobalParams]
  polar_x = polar_x
  polar_y = polar_y
  polar_z = polar_z
  displacements = 'u_x u_y u_z'
[]

[Variables]
  [u_x]
  []
  [u_y]
  []
  [u_z]
  []
  [polar_x]
    [InitialCondition]
      type = FunctionIC
      function = '0.25*sin(1.3*x+0.4*y)+0.05*cos(0.9*z)'
    []
  []
  [polar_y]
    [InitialCondition]
      type = FunctionIC
      function = '0.15*cos(0.7*x-1.1*y+0.3*z)'
    []
  []
  [polar_z]
    [InitialCondition]
      type = FunctionIC
      function = '0.1*sin(0.5*x+0.8*z)+0.04*y'
    []
  []
[]

[AuxVariables]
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
    coupled_variables = 'polar_x polar_y polar_z'
  []
  [sd_y]
    type = StressDivergenceTensors
    variable = u_y
    component = 1
    eigenstrain_names = ferro
    coupled_variables = 'polar_x polar_y polar_z'
  []
  [sd_z]
    type = StressDivergenceTensors
    variable = u_z
    component = 2
    eigenstrain_names = ferro
    coupled_variables = 'polar_x polar_y polar_z'
  []
  [energy_x]
    type = CubicCrysFramePolarDerivative
    variable = polar_x
    component = 0
    bulk_energy = bulk_energy
    gradient_energy = wall_energy
    eigenstrain_name = ferro
  []
  [energy_y]
    type = CubicCrysFramePolarDerivative
    variable = polar_y
    component = 1
    bulk_energy = bulk_energy
    gradient_energy = wall_energy
    eigenstrain_name = ferro
  []
  [energy_z]
    type = CubicCrysFramePolarDerivative
    variable = polar_z
    component = 2
    bulk_energy = bulk_energy
    gradient_energy = wall_energy
    eigenstrain_name = ferro
  []
  [dt_x]
    type = TimeDerivative
    variable = polar_x
  []
  [dt_y]
    type = TimeDerivative
    variable = polar_y
  []
  [dt_z]
    type = TimeDerivative
    variable = polar_z
  []
[]

[BCs]
  [fix_x]
    type = DirichletBC
    variable = u_x
    boundary = left
    value = 0
  []
  [fix_y]
    type = DirichletBC
    variable = u_y
    boundary = left
    value = 0
  []
  [fix_z]
    type = DirichletBC
    variable = u_z
    boundary = left
    value = 0
  []
[]

[Materials]
  [Landau_P]
    type = GenericConstantMaterial
    prop_names = 'alpha1 alpha11 alpha12 alpha111 alpha112 alpha123 alpha1111 alpha1112 alpha1122 alpha1123'
    prop_values = '-0.027721 -0.64755 0.323 8.004 4.47 4.91 1.0 0.5 0.7 -0.9'
  []
  [coefficients]
    type = GenericConstantMaterial
    prop_names = 'G11 G12 G44 G44P Q11 Q12 Q44'
    prop_values = '0.8 -0.1 0.2 0.15 0.11 -0.045 0.029'
  []
  [polar_energy]
    type = ComputeCubicCrysFramePolarEnergy
    G11 = G11
    G12 = G12
    G44 = G44
    G44P = G44P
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
  [Fbulk]
    type = ElementIntegralMaterialProperty
    mat_prop = bulk_energy
  []
  [Fwall]
    type = ElementIntegralMaterialProperty
    mat_prop = wall_energy
  []
  [Felastic]
    type = ElasticEnergy
  []
  [px]
    type = ElementAverageValue
    variable = polar_x
  []
  [py]
    type = ElementAverageValue
    variable = polar_y
  []
  [pz]
    type = ElementAverageValue
    variable = polar_z
  []
[]

[Preconditioning]
  [smp]
    type = SMP
    full = true
  []
[]

[Executioner]
  type = Transient
  solve_type = NEWTON
  scheme = bdf2
  dt = 0.5
  num_steps = 10
  nl_abs_tol = 1e-12
  nl_rel_tol = 1e-10
[]

[Outputs]
  csv = true
[]
