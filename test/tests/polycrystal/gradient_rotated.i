[Mesh]
  type = GeneratedMesh
  dim = 3
  nx = 4
  ny = 4
  nz = 4
  xmax = 4
  ymax = 4
  zmax = 4
[]

[GlobalParams]
  polar_x = polar_x
  polar_y = polar_y
  polar_z = polar_z
[]

[Variables]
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

[Kernels]
  [energy_x]
    type = CubicCrysFramePolarDerivative
    variable = polar_x
    component = 0
    bulk_energy = bulk_energy
    gradient_energy = wall_energy
  []
  [energy_y]
    type = CubicCrysFramePolarDerivative
    variable = polar_y
    component = 1
    bulk_energy = bulk_energy
    gradient_energy = wall_energy
  []
  [energy_z]
    type = CubicCrysFramePolarDerivative
    variable = polar_z
    component = 2
    bulk_energy = bulk_energy
    gradient_energy = wall_energy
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

[Materials]
  [Landau_P]
    type = GenericConstantMaterial
    prop_names = 'alpha1 alpha11 alpha12 alpha111 alpha112 alpha123 alpha1111 alpha1112 alpha1122 alpha1123'
    prop_values = '-0.027721 -0.64755 0.323 8.004 4.47 4.91 1.0 0.5 0.7 -0.9'
  []
  [G]
    type = GenericConstantMaterial
    prop_names = 'G11 G12 G44'
    prop_values = '0.8 -0.1 0.2'
  []
  [elasticity_tensor]
    type = ComputeElasticityTensorCP
    fill_method = symmetric9
    C_ijkl = '275.0 179.0 179.0 275.0 179.0 275.0 54.3 54.3 54.3'
    euler_angle_1 = 25
  []
  [polar_energy]
    type = ComputeCubicCrysFramePolarEnergy
    G11 = G11
    G12 = G12
    G44 = G44
  []
[]

[Postprocessors]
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
  [Fbulk]
    type = ElementIntegralMaterialProperty
    mat_prop = bulk_energy
  []
  [Fwall]
    type = ElementIntegralMaterialProperty
    mat_prop = wall_energy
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
