tilt = 0.174532925199
P0 = 0.50678797225306
A0 = 7.8952307443232
Lx0 = ${fparse cos(tilt)/sqrt(2) + sin(tilt)/sqrt(6)}
Ly0 = ${fparse -cos(tilt)/sqrt(2) + sin(tilt)/sqrt(6)}
Lz0 = ${fparse -2*sin(tilt)/sqrt(6)}

[Mesh]
  [gen]
    type = GeneratedMeshGenerator
    dim = 3
    elem_type = HEX8
  []
[]

[Ferret/CubicParentBFOPhaseField]
  model = polar_elastic_gafm
  lattice = frozen
  exchange_stiffness = false
  mag_props = 'alpha De D0 K1 K1c Kt g0mu0Ms Ms'
  mag_props_val = '0.8 78.3684 0.06261 -0.009030 -3.5249e-4 -2.4032e-5 48291.9 1.0'
[]

[ICs]
  [Px]
    type = ConstantIC
    variable = polar_x
    value = ${P0}
  []
  [Py]
    type = ConstantIC
    variable = polar_y
    value = ${P0}
  []
  [Pz]
    type = ConstantIC
    variable = polar_z
    value = ${P0}
  []
  [Ax]
    type = ConstantIC
    variable = antiphase_A_x
    value = ${A0}
  []
  [Ay]
    type = ConstantIC
    variable = antiphase_A_y
    value = ${A0}
  []
  [Az]
    type = ConstantIC
    variable = antiphase_A_z
    value = ${A0}
  []
  [m1x]
    type = ConstantIC
    variable = mag1_x
    value = ${Lx0}
  []
  [m1y]
    type = ConstantIC
    variable = mag1_y
    value = ${Ly0}
  []
  [m1z]
    type = ConstantIC
    variable = mag1_z
    value = ${Lz0}
  []
  [m2x]
    type = ConstantIC
    variable = mag2_x
    value = ${fparse -Lx0}
  []
  [m2y]
    type = ConstantIC
    variable = mag2_y
    value = ${fparse -Ly0}
  []
  [m2z]
    type = ConstantIC
    variable = mag2_z
    value = ${fparse -Lz0}
  []
[]

[AuxVariables]
  [Lx]
  []
  [Ly]
  []
  [Lz]
  []
  [mx]
  []
  [my]
  []
  [mz]
  []
  [cant]
  []
[]

[AuxKernels]
  [Lx]
    type = ParsedAux
    variable = Lx
    coupled_variables = 'mag1_x mag2_x'
    expression = '0.5*(mag1_x - mag2_x)'
  []
  [Ly]
    type = ParsedAux
    variable = Ly
    coupled_variables = 'mag1_y mag2_y'
    expression = '0.5*(mag1_y - mag2_y)'
  []
  [Lz]
    type = ParsedAux
    variable = Lz
    coupled_variables = 'mag1_z mag2_z'
    expression = '0.5*(mag1_z - mag2_z)'
  []
  [mx]
    type = ParsedAux
    variable = mx
    coupled_variables = 'mag1_x mag2_x'
    expression = '0.5*(mag1_x + mag2_x)'
  []
  [my]
    type = ParsedAux
    variable = my
    coupled_variables = 'mag1_y mag2_y'
    expression = '0.5*(mag1_y + mag2_y)'
  []
  [mz]
    type = ParsedAux
    variable = mz
    coupled_variables = 'mag1_z mag2_z'
    expression = '0.5*(mag1_z + mag2_z)'
  []
  [cant]
    type = ParsedAux
    variable = cant
    coupled_variables = 'mx my mz'
    expression = '2*asin(sqrt(mx*mx + my*my + mz*mz))*180/pi'
    constant_names = 'pi'
    constant_expressions = '3.14159265358979'
  []
[]

[Postprocessors]
  [Lx]
    type = ElementAverageValue
    variable = Lx
  []
  [Ly]
    type = ElementAverageValue
    variable = Ly
  []
  [Lz]
    type = ElementAverageValue
    variable = Lz
  []
  [mx]
    type = ElementAverageValue
    variable = mx
  []
  [my]
    type = ElementAverageValue
    variable = my
  []
  [mz]
    type = ElementAverageValue
    variable = mz
  []
  [cant]
    type = ElementAverageValue
    variable = cant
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
  nl_rel_tol = 1e-12
  num_steps = 30
  [TimeStepper]
    type = IterationAdaptiveDT
    optimal_iterations = 10
    dt = 1e-6
    growth_factor = 2.0
  []
[]

[Outputs]
  print_linear_residuals = false
  perf_graph_live = false
  csv = true
[]
