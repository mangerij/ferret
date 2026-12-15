alphadef = 0.1
xi_sp5 = 0.05
u_sp5 = -12.6930
Ms_sp5 = 1.261566
vortex_R = 1.7587667438

[Mesh]
  # muMAG SP5, mesh scaled down for the test (film 6 x 6 x 2 cells, one vacuum shell + one x2 cell per side).
  # Full benchmark mesh (SP5/fast/meshes/gen_mesh.py g4a 40 4 4 1.7 800 350 + the band of mesh_g4a_band_part.i):
  # 2.5 nm film cells (40 x 40 in-plane, 4 through the 10 nm thickness), 4 film-size vacuum shells then x1.7 grading
  # out to an 800 x 800 x 350 nm box, the same one-level edge band (1.25 nm), and an x-slab centroid partition for 6 ranks.
  [box]
    type = CartesianMeshGenerator
    dim = 3
    dx = '5.862556 2.931278 17.587667 2.931278 5.862556'
    dy = '5.862556 2.931278 17.587667 2.931278 5.862556'
    dz = '1.758767 0.879383 1.758767 0.879383 1.758767'
    ix = '1 1 6 1 1'
    iy = '1 1 6 1 1'
    iz = '1 1 2 1 1'
  []
  [center]
    type = TransformGenerator
    input = box
    transform = TRANSLATE
    vector_value = '-17.5876675 -17.5876675 -3.517534'
  []
  [film_block]
    type = SubdomainBoundingBoxGenerator
    input = center
    block_id = 1
    bottom_left = '-8.795 -8.795 -0.8795'
    top_right = '8.795 8.795 0.8795'
  []
  [band_film]
    type = ParsedSubdomainMeshGenerator
    input = film_block
    block_id = 3
    combinatorial_geometry = '(abs(x) > 5.8625558 | abs(y) > 5.8625558) & abs(x) < 11.7251116 & abs(y) < 11.7251116 & abs(z) < 1.7587667'
    excluded_subdomains = '0'
  []
  [band_vac]
    type = ParsedSubdomainMeshGenerator
    input = band_film
    block_id = 4
    combinatorial_geometry = '(abs(x) > 5.8625558 | abs(y) > 5.8625558) & abs(x) < 11.7251116 & abs(y) < 11.7251116 & abs(z) < 1.7587667'
    excluded_subdomains = '1 3'
  []
  [refine]
    type = RefineBlockGenerator
    input = band_vac
    block = '3 4'
    refinement = '1 1'
  []
  [merge_back]
    type = RenameBlockGenerator
    input = refine
    old_block = '3 4'
    new_block = '1 0'
  []
  [block_names]
    type = RenameBlockGenerator
    input = merge_back
    old_block = '0 1'
    new_block = 'vacuum film'
  []
[]

[GlobalParams]
  mag_x = w_x
  mag_y = w_y
  mag_z = w_z
  potential_H_int = potential_H_int
  Hext_x = Hext_x
  Hext_y = Hext_y
  Hext_z = Hext_z
  mu0 = 1.256637
  g0 = 140.206695
  Hscale = 1.0
  enable_jit = false
[]

[Materials]
  [film_properties]
    type = GenericConstantMaterial
    prop_names = 'alpha Ae Ms permittivity'
    prop_values = '${alphadef} 1.0 ${Ms_sp5} 1.0'
    block = film
  []
  [vacuum_properties]
    type = GenericConstantMaterial
    prop_names = 'permittivity'
    prop_values = '1.0'
    block = vacuum
  []
[]

[Functions]
  [m0_x]
    type = ParsedFunction
    expression = '-y/sqrt(x*x + y*y + ${vortex_R}*${vortex_R})'
  []
  [m0_y]
    type = ParsedFunction
    expression = 'x/sqrt(x*x + y*y + ${vortex_R}*${vortex_R})'
  []
  [m0_z]
    type = ParsedFunction
    expression = '${vortex_R}/sqrt(x*x + y*y + ${vortex_R}*${vortex_R})'
  []
[]

[Variables]
  [w_x]
    order = FIRST
    block = film
    [InitialCondition]
      type = FunctionIC
      function = m0_x
    []
  []
  [w_y]
    order = FIRST
    block = film
    [InitialCondition]
      type = FunctionIC
      function = m0_y
    []
  []
  [w_z]
    order = FIRST
    block = film
    [InitialCondition]
      type = FunctionIC
      function = m0_z
    []
  []
  [potential_H_int]
    order = FIRST
    block = 'film vacuum'
  []
[]

[AuxVariables]
  [mag_x]
    order = FIRST
    block = film
    [InitialCondition]
      type = FunctionIC
      function = m0_x
    []
  []
  [mag_y]
    order = FIRST
    block = film
    [InitialCondition]
      type = FunctionIC
      function = m0_y
    []
  []
  [mag_z]
    order = FIRST
    block = film
    [InitialCondition]
      type = FunctionIC
      function = m0_z
    []
  []
  [mold_x]
    order = FIRST
    block = film
  []
  [mold_y]
    order = FIRST
    block = film
  []
  [mold_z]
    order = FIRST
    block = film
  []
  [mag_s]
    order = FIRST
    block = film
  []
  [mraw_norm]
    order = FIRST
    block = film
  []
  [Hext_x]
    order = FIRST
    block = film
  []
  [Hext_y]
    order = FIRST
    block = film
  []
  [Hext_z]
    order = FIRST
    block = film
  []
[]

[AuxKernels]
  [mold_x]
    type = CopyValueAux
    variable = mold_x
    source = mag_x
    execute_on = 'initial timestep_begin'
    block = film
  []
  [mold_y]
    type = CopyValueAux
    variable = mold_y
    source = mag_y
    execute_on = 'initial timestep_begin'
    block = film
  []
  [mold_z]
    type = CopyValueAux
    variable = mold_z
    source = mag_z
    execute_on = 'initial timestep_begin'
    block = film
  []
  [mraw]
    type = ParsedAux
    variable = mraw_norm
    coupled_variables = 'w_x w_y w_z mold_x mold_y mold_z'
    expression = 'sqrt((2*w_x-mold_x)^2 + (2*w_y-mold_y)^2 + (2*w_z-mold_z)^2)'
    execute_on = 'timestep_end'
    block = film
  []
  [update_x]
    type = ParsedAux
    variable = mag_x
    coupled_variables = 'w_x w_y w_z mold_x mold_y mold_z'
    expression = '(2*w_x-mold_x)/sqrt((2*w_x-mold_x)^2 + (2*w_y-mold_y)^2 + (2*w_z-mold_z)^2)'
    execute_on = 'timestep_end'
    block = film
  []
  [update_y]
    type = ParsedAux
    variable = mag_y
    coupled_variables = 'w_x w_y w_z mold_x mold_y mold_z'
    expression = '(2*w_y-mold_y)/sqrt((2*w_x-mold_x)^2 + (2*w_y-mold_y)^2 + (2*w_z-mold_z)^2)'
    execute_on = 'timestep_end'
    block = film
  []
  [update_z]
    type = ParsedAux
    variable = mag_z
    coupled_variables = 'w_x w_y w_z mold_x mold_y mold_z'
    expression = '(2*w_z-mold_z)/sqrt((2*w_x-mold_x)^2 + (2*w_y-mold_y)^2 + (2*w_z-mold_z)^2)'
    execute_on = 'timestep_end'
    block = film
  []
  [mag_norm]
    type = VectorMagnitudeAux
    variable = mag_s
    x = mag_x
    y = mag_y
    z = mag_z
    execute_on = 'initial timestep_end'
    block = film
  []
[]

[Kernels]
  [time_x]
    type = TangentPlaneMassLLG
    variable = w_x
    component = 0
    mag_old_x = mold_x
    mag_old_y = mold_y
    mag_old_z = mold_z
    block = film
  []
  [time_y]
    type = TangentPlaneMassLLG
    variable = w_y
    component = 1
    mag_old_x = mold_x
    mag_old_y = mold_y
    mag_old_z = mold_z
    block = film
  []
  [time_z]
    type = TangentPlaneMassLLG
    variable = w_z
    component = 2
    mag_old_x = mold_x
    mag_old_y = mold_y
    mag_old_z = mold_z
    block = film
  []
  [exchange_x]
    type = MasterExchangeCartLLG
    variable = w_x
    component = 0
    block = film
  []
  [exchange_y]
    type = MasterExchangeCartLLG
    variable = w_y
    component = 1
    block = film
  []
  [exchange_z]
    type = MasterExchangeCartLLG
    variable = w_z
    component = 2
    block = film
  []
  [demag_x]
    type = MasterInteractionCartLLGHConst
    variable = w_x
    component = 0
    block = film
  []
  [demag_y]
    type = MasterInteractionCartLLGHConst
    variable = w_y
    component = 1
    block = film
  []
  [demag_z]
    type = MasterInteractionCartLLGHConst
    variable = w_z
    component = 2
    block = film
  []
  [stt_x]
    type = MasterZLSpinTransferTorqueCartLLG
    variable = w_x
    component = 0
    current_direction = 0
    u = ${u_sp5}
    xi = ${xi_sp5}
    block = film
  []
  [stt_y]
    type = MasterZLSpinTransferTorqueCartLLG
    variable = w_y
    component = 1
    current_direction = 0
    u = ${u_sp5}
    xi = ${xi_sp5}
    block = film
  []
  [stt_z]
    type = MasterZLSpinTransferTorqueCartLLG
    variable = w_z
    component = 2
    current_direction = 0
    u = ${u_sp5}
    xi = ${xi_sp5}
    block = film
  []
  [magnetostatic_laplace]
    type = Electrostatics
    variable = potential_H_int
    block = 'film vacuum'
  []
  [magnetostatic_source]
    type = MagHStrongCart
    variable = potential_H_int
    block = film
  []
[]

[BCs]
  [outer_vacuum]
    type = DirichletBC
    variable = potential_H_int
    boundary = '0 1 2 3 4 5'
    value = 0.0
  []
[]

[Postprocessors]
  [mx]
    type = ElementAverageValue
    variable = mag_x
    block = film
    execute_on = 'initial timestep_end'
  []
  [my]
    type = ElementAverageValue
    variable = mag_y
    block = film
    execute_on = 'initial timestep_end'
  []
  [mz]
    type = ElementAverageValue
    variable = mag_z
    block = film
    execute_on = 'initial timestep_end'
  []
  [mag_norm_min]
    type = NodalExtremeValue
    variable = mag_s
    value_type = min
    block = film
    execute_on = 'initial timestep_end'
  []
  [mag_norm_max]
    type = NodalExtremeValue
    variable = mag_s
    value_type = max
    block = film
    execute_on = 'initial timestep_end'
  []
  [mraw_min]
    type = NodalExtremeValue
    variable = mraw_norm
    value_type = min
    block = film
    execute_on = 'timestep_end'
  []
  [mraw_max]
    type = NodalExtremeValue
    variable = mraw_norm
    value_type = max
    block = film
    execute_on = 'timestep_end'
  []
  [Fexch]
    type = MasterMagneticExchangeEnergy
    energy_scale = 1.0
    block = film
    execute_on = 'initial timestep_end'
  []
  [Fdemag]
    type = MagnetostaticEnergyCart
    energy_scale = 1.0
    block = film
    execute_on = 'initial timestep_end'
  []
  [nl_its]
    type = NumNonlinearIterations
    execute_on = 'timestep_end'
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
  [TimeIntegrator]
    type = TangentPlaneImplicitEuler
    magnetization = 'w_x w_y w_z'
    magnetization_old = 'mold_x mold_y mold_z'
  []
  petsc_options_iname = '-pc_type -snes_atol -snes_rtol'
  petsc_options_value = 'lu       1e-8       1e-8'
  dt = 0.005
  num_steps = 3
[]

[Outputs]
  file_base = out_sp5_tpti
  exodus = true
  csv = true
[]
