[Mesh]
  type = GeneratedMesh
  dim = 3
  nx = 2
  ny = 2
  nz = 2
[]

[GlobalParams]
  polar_x = polar_x
  polar_y = polar_y
  polar_z = polar_z
[]

[Variables]
  [polar_x]
    [InitialCondition]
      type = ConstantIC
      value = 0.25
    []
  []
  [polar_y]
    [InitialCondition]
      type = ConstantIC
      value = 0.12
    []
  []
  [polar_z]
    [InitialCondition]
      type = ConstantIC
      value = 0.05
    []
  []
[]

[Kernels]
  [energy_x]
    type = CubicCrysFramePolarDerivative
    variable = polar_x
    component = 0
    bulk_energy = bulk_energy
  []
  [energy_y]
    type = CubicCrysFramePolarDerivative
    variable = polar_y
    component = 1
    bulk_energy = bulk_energy
  []
  [energy_z]
    type = CubicCrysFramePolarDerivative
    variable = polar_z
    component = 2
    bulk_energy = bulk_energy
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
  [elasticity_tensor]
    type = ComputeElasticityTensorCP
    fill_method = symmetric9
    C_ijkl = '275.0 179.0 179.0 275.0 179.0 275.0 54.3 54.3 54.3'
    euler_angle_1 = 15
  []
  [polar_energy]
    type = ComputeCubicCrysFramePolarEnergy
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
    type = ElementAverageMaterialProperty
    mat_prop = bulk_energy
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
  num_steps = 20
  nl_abs_tol = 1e-12
  nl_rel_tol = 1e-10
[]

[Outputs]
  csv = true
[]
