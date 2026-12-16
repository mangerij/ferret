lam = 16.0
nx = 32
beta = -3.349904
p0 = 0.506787972
a0 = 7.89523074
en = 0.0115852583
es = 0.00119698072

C11 = 295179
C12 = 117572.388
C44 = 74076.563

[Mesh]
  [gen]
    type = GeneratedMeshGenerator
    dim = 3
    nx = ${nx}
    xmax = ${lam}
    ymin = -0.25
    ymax = 0.25
    zmin = -0.25
    zmax = 0.25
    elem_type = HEX8
  []
  [rot]
    type = ParsedNodeTransformGenerator
    input = gen
    x_function = ' 0.707106781187*x + 0.577350269190*y - 0.408248290464*z'
    y_function = '-0.707106781187*x + 0.577350269190*y - 0.408248290464*z'
    z_function = '                    0.577350269190*y + 0.816496580928*z'
  []
[]

[Ferret/CubicParentBFOPhaseField]
  model = polar_elastic_cycloidal
  displacements = 'u_x u_y u_z'
  polar_time_scale = 1e-6
  tilt_time_scale = 10
  longitudinal_llb = true
  # Fedorova & Iniguez, PRB 106, 165122 (2022) is a 0 K fit. For a temperature T, scale
  # alpha1 by (1 - T/1100) and beta1 by (1 - T/1200); 300 K: alpha1 = -2046.03566,
  # beta1 = -10.3324728 (bulk P_i = 0.428376 C/m^2, A_i = 6.88632 deg), so p0 = 0.428376,
  # a0 = 6.88632, en = 0.0083604357, es = 0.0004931859; a 64 nm cycloid then needs beta = -0.82616
  # instead of -0.837476.
  alpha_ijkl_val = '-2813.29903 1723.08527 2240.655 0 0 0 0 0 0 0'
  beta_ijkl_val = '-13.7766304 0.0349287098 0.0498889548 0 0 0 0 0 0 0'
  t_ijkl_val = '12.51732883 18.05213636 -36.15258350 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0'
  G_ij_val = '1 8.72102022 4.27897978 2.78194711 0.0'
  H_ij_val = '1 1.83452098e-05 -0.0123746380 0.188478964 0.0'
  Q_ij_val = '0.0603853541 -0.0111261157 0.0351304348'
  R_ij_val = '8.77852771e-05 -2.95236358e-05 -0.000125543478'
  C_ij_val = '${C11} ${C12} ${C44}'
  mag_props = 'alpha De D0 K1 K1c Kt g0mu0Ms g0 Ae Ms beta alpha_long'
  mag_props_val = '0.8 78.3684 0.06261 -0.009030 -3.5249e-4 -2.4032e-5 48291.9 48291.9 2.0482 1.0 ${beta} 2.0868'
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
  [ux]
    type = ParsedFunction
    expression = '${en}*x + ${es}*(y + z)'
  []
  [uy]
    type = ParsedFunction
    expression = '${en}*y + ${es}*(x + z)'
  []
  [uz]
    type = ParsedFunction
    expression = '${en}*z + ${es}*(x + y)'
  []
[]

[ICs]
  [m1x]
    type = FunctionIC
    variable = mag1_x
    function = m1x
  []
  [m1y]
    type = FunctionIC
    variable = mag1_y
    function = m1y
  []
  [m1z]
    type = FunctionIC
    variable = mag1_z
    function = m1z
  []
  [m2x]
    type = FunctionIC
    variable = mag2_x
    function = m2x
  []
  [m2y]
    type = FunctionIC
    variable = mag2_y
    function = m2y
  []
  [m2z]
    type = FunctionIC
    variable = mag2_z
    function = m2z
  []
  [Px]
    type = ConstantIC
    variable = polar_x
    value = ${p0}
  []
  [Py]
    type = ConstantIC
    variable = polar_y
    value = ${p0}
  []
  [Pz]
    type = ConstantIC
    variable = polar_z
    value = ${p0}
  []
  [Ax]
    type = ConstantIC
    variable = antiphase_A_x
    value = ${a0}
  []
  [Ay]
    type = ConstantIC
    variable = antiphase_A_y
    value = ${a0}
  []
  [Az]
    type = ConstantIC
    variable = antiphase_A_z
    value = ${a0}
  []
[]

[AuxVariables]
  [u_x]
    [InitialCondition]
      type = FunctionIC
      function = ux
    []
  []
  [u_y]
    [InitialCondition]
      type = FunctionIC
      function = uy
    []
  []
  [u_z]
    [InitialCondition]
      type = FunctionIC
      function = uz
    []
  []
[]

[Materials]
  [strain]
    type = ComputeSmallStrain
    displacements = 'u_x u_y u_z'
    eigenstrain_names = 'ferro roto'
  []
[]

[BCs]
  [Periodic]
    [q]
      primary = left
      secondary = right
      translation = '${fparse 0.707106781187*lam} ${fparse -0.707106781187*lam} 0'
      variable = 'mag1_x mag1_y mag1_z mag2_x mag2_y mag2_z polar_x polar_y polar_z antiphase_A_x antiphase_A_y antiphase_A_z'
    []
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
  [Lx_avg]
    type = ElementAverageValue
    variable = neel_L_x
    execute_on = 'initial timestep_end'
  []
  [Ly_avg]
    type = ElementAverageValue
    variable = neel_L_y
    execute_on = 'initial timestep_end'
  []
  [Lz_avg]
    type = ElementAverageValue
    variable = neel_L_z
    execute_on = 'initial timestep_end'
  []
  [vol]
    type = VolumePostprocessor
    execute_on = 'initial timestep_end'
  []
  [fmag]
    type = ParsedPostprocessor
    expression = 'Fmag/vol'
    pp_names = 'Fmag vol'
    execute_on = 'initial timestep_end'
  []
  [simtime]
    type = TimePostprocessor
    execute_on = 'initial timestep_end'
  []
  [dfmag]
    type = ChangeOverTimePostprocessor
    postprocessor = fmag
    execute_on = 'initial timestep_end'
  []
  [Pmin]
    type = ElementExtremeValue
    variable = polar_x
    value_type = min
    execute_on = 'initial timestep_end'
  []
  [Pmax]
    type = ElementExtremeValue
    variable = polar_x
    value_type = max
    execute_on = 'initial timestep_end'
  []
  [virial]
    type = ParsedPostprocessor
    expression = '-2*Fexch/Fcycloid'
    pp_names = 'Fexch Fcycloid'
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

[UserObjects]
  [stop]
    type = Terminator
    expression = 'abs(dfmag) < 1e-11 & simtime > 1e-6'
  []
[]

[Executioner]
  type = Transient
  solve_type = 'NEWTON'
  nl_abs_tol = 1e-8
  nl_rel_tol = 1e-8
  num_steps = 5
  dtmax = 2e-6
  [TimeIntegrator]
    type = ImplicitEuler
  []
  [TimeStepper]
    type = IterationAdaptiveDT
    optimal_iterations = 6
    dt = 1e-10
    growth_factor = 1.5
  []
[]

[Outputs]
  print_linear_residuals = false
  perf_graph_live = false
  csv = true
[]
