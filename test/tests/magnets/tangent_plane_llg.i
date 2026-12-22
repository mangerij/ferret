alphadef = 0.1
[Mesh]
  type = GeneratedMesh
  dim = 3
  nx = 8
  ny = 8
  nz = 1
  xmax = 16
  ymax = 16
  zmax = 2
[]

[GlobalParams]
  mag_x = w_x
  mag_y = w_y
  mag_z = w_z
  potential_H_int = potential_H_int
  Hext_x = 0
  Hext_y = 0
  Hext_z = Hext_z
[]

[Materials]
  [film]
    type = GenericConstantMaterial
    prop_names = 'alpha Ae Ms'
    prop_values = '${alphadef} 1.0 1.0'
  []
[]

[Functions]
  [m0_x]
    type = ParsedFunction
    expression = 'cos(0.3*x + 0.2*y)/sqrt(1.09)'
  []
  [m0_y]
    type = ParsedFunction
    expression = 'sin(0.3*x + 0.2*y)/sqrt(1.09)'
  []
  [m0_z]
    type = ParsedFunction
    expression = '0.3/sqrt(1.09)'
  []
[]

[Variables]
  [w_x]
    [InitialCondition]
      type = FunctionIC
      function = m0_x
    []
  []
  [w_y]
    [InitialCondition]
      type = FunctionIC
      function = m0_y
    []
  []
  [w_z]
    [InitialCondition]
      type = FunctionIC
      function = m0_z
    []
  []
[]

[AuxVariables]
  [mag_x]
    [InitialCondition]
      type = FunctionIC
      function = m0_x
    []
  []
  [mag_y]
    [InitialCondition]
      type = FunctionIC
      function = m0_y
    []
  []
  [mag_z]
    [InitialCondition]
      type = FunctionIC
      function = m0_z
    []
  []
  [mold_x]
  []
  [mold_y]
  []
  [mold_z]
  []
  [mraw_norm]
  []
  [potential_H_int]
  []
  [Hext_z]
    initial_condition = 0.5
  []
[]

[AuxKernels]
  [mold_x]
    type = CopyValueAux
    variable = mold_x
    source = mag_x
    execute_on = 'initial timestep_begin'
  []
  [mold_y]
    type = CopyValueAux
    variable = mold_y
    source = mag_y
    execute_on = 'initial timestep_begin'
  []
  [mold_z]
    type = CopyValueAux
    variable = mold_z
    source = mag_z
    execute_on = 'initial timestep_begin'
  []
  [mraw]
    type = ParsedAux
    variable = mraw_norm
    coupled_variables = 'w_x w_y w_z mold_x mold_y mold_z'
    expression = 'sqrt((2*w_x-mold_x)^2 + (2*w_y-mold_y)^2 + (2*w_z-mold_z)^2)'
    execute_on = 'timestep_end'
  []
  [update_x]
    type = ParsedAux
    variable = mag_x
    coupled_variables = 'w_x mold_x'
    expression = '2*w_x-mold_x'
    execute_on = 'timestep_end'
  []
  [update_y]
    type = ParsedAux
    variable = mag_y
    coupled_variables = 'w_y mold_y'
    expression = '2*w_y-mold_y'
    execute_on = 'timestep_end'
  []
  [update_z]
    type = ParsedAux
    variable = mag_z
    coupled_variables = 'w_z mold_z'
    expression = '2*w_z-mold_z'
    execute_on = 'timestep_end'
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
  []
  [time_y]
    type = TangentPlaneMassLLG
    variable = w_y
    component = 1
    mag_old_x = mold_x
    mag_old_y = mold_y
    mag_old_z = mold_z
  []
  [time_z]
    type = TangentPlaneMassLLG
    variable = w_z
    component = 2
    mag_old_x = mold_x
    mag_old_y = mold_y
    mag_old_z = mold_z
  []
  [exch_x]
    type = MasterExchangeCartLLG
    variable = w_x
    component = 0
  []
  [exch_y]
    type = MasterExchangeCartLLG
    variable = w_y
    component = 1
  []
  [exch_z]
    type = MasterExchangeCartLLG
    variable = w_z
    component = 2
  []
  [field_x]
    type = MasterInteractionCartLLGHConst
    variable = w_x
    component = 0
  []
  [field_y]
    type = MasterInteractionCartLLGHConst
    variable = w_y
    component = 1
  []
  [field_z]
    type = MasterInteractionCartLLGHConst
    variable = w_z
    component = 2
  []
[]

[Postprocessors]
  [mraw_min]
    type = NodalExtremeValue
    variable = mraw_norm
    value_type = min
    execute_on = 'timestep_end'
  []
  [mraw_max]
    type = NodalExtremeValue
    variable = mraw_norm
    value_type = max
    execute_on = 'timestep_end'
  []
  [mz_avg]
    type = ElementAverageValue
    variable = mag_z
    execute_on = 'initial timestep_end'
  []
  [mx_avg]
    type = ElementAverageValue
    variable = mag_x
    execute_on = 'initial timestep_end'
  []
  [Fexch]
    type = MasterMagneticExchangeEnergy
    mag_x = mag_x
    mag_y = mag_y
    mag_z = mag_z
    execute_on = 'initial timestep_end'
  []
  [nl_its]
    type = NumNonlinearIterations
    execute_on = 'timestep_end'
  []
  [norm_error]
    type = ParsedPostprocessor
    pp_names = 'mraw_min mraw_max'
    expression = 'max(abs(mraw_max - 1), abs(1 - mraw_min))'
    execute_on = 'timestep_end'
  []
[]

[UserObjects]
  [norm_check]
    type = Terminator
    expression = 'norm_error > 1e-9'
    fail_mode = HARD
    error_level = ERROR
    message = 'TangentPlaneImplicitEuler: |2 w - m_old| deviates from 1'
    execute_on = 'timestep_end'
  []
[]

[Preconditioning]
  [smp]
    type = SMP
    full = true
    petsc_options_iname = '-pc_type'
    petsc_options_value = 'lu'
  []
[]

[Executioner]
  type = Transient
  solve_type = NEWTON
  nl_rel_tol = 1e-12
  nl_abs_tol = 1e-12
  [TimeIntegrator]
    type = TangentPlaneImplicitEuler
    magnetization = 'w_x w_y w_z'
    magnetization_old = 'mold_x mold_y mold_z'
  []
  dt = 0.1
  num_steps = 10
[]

[Outputs]
  file_base = out_tangent_plane_llg
  csv = true
[]
