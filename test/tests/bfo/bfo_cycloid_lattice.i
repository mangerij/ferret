lam = 16.0
nx = 32
beta = -3.349904
p0 = 0.506787972
a0 = 7.89523074
en = 0.0115852583
es = 0.00119698072
Pmob = 1e-6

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

[GlobalParams]
  len_scale = 1.0
  polar_x = polar_x
  polar_y = polar_y
  polar_z = polar_z
  antiphase_A_x = antiphase_A_x
  antiphase_A_y = antiphase_A_y
  antiphase_A_z = antiphase_A_z
  displacements = 'u_x u_y u_z'
  mag1_x = mag1_x
  mag1_y = mag1_y
  mag1_z = mag1_z
  mag2_x = mag2_x
  mag2_y = mag2_y
  mag2_z = mag2_z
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

[Variables]
  [mag1_x]
    [InitialCondition]
      type = FunctionIC
      function = m1x
    []
  []
  [mag1_y]
    [InitialCondition]
      type = FunctionIC
      function = m1y
    []
  []
  [mag1_z]
    [InitialCondition]
      type = FunctionIC
      function = m1z
    []
  []
  [mag2_x]
    [InitialCondition]
      type = FunctionIC
      function = m2x
    []
  []
  [mag2_y]
    [InitialCondition]
      type = FunctionIC
      function = m2y
    []
  []
  [mag2_z]
    [InitialCondition]
      type = FunctionIC
      function = m2z
    []
  []
  [polar_x]
    initial_condition = ${p0}
  []
  [polar_y]
    initial_condition = ${p0}
  []
  [polar_z]
    initial_condition = ${p0}
  []
  [antiphase_A_x]
    initial_condition = ${a0}
  []
  [antiphase_A_y]
    initial_condition = ${a0}
  []
  [antiphase_A_z]
    initial_condition = ${a0}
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
  [Lx]
  []
  [Ly]
  []
  [Lz]
  []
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
  [Lx]
    type = ParsedAux
    variable = Lx
    coupled_variables = 'mag1_x mag2_x'
    expression = 'mag1_x - mag2_x'
    execute_on = 'initial timestep_end'
  []
  [Ly]
    type = ParsedAux
    variable = Ly
    coupled_variables = 'mag1_y mag2_y'
    expression = 'mag1_y - mag2_y'
    execute_on = 'initial timestep_end'
  []
  [Lz]
    type = ParsedAux
    variable = Lz
    coupled_variables = 'mag1_z mag2_z'
    expression = 'mag1_z - mag2_z'
    execute_on = 'initial timestep_end'
  []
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

[Kernels]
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
  []
  [es_y]
    type = CubicParentElasticPDerivative
    variable = polar_y
    component = 1
  []
  [es_z]
    type = CubicParentElasticPDerivative
    variable = polar_z
    component = 2
  []
  [pt_x]
    type = TimeDerivativeScaled
    variable = polar_x
    time_scale = ${Pmob}
  []
  [pt_y]
    type = TimeDerivativeScaled
    variable = polar_y
    time_scale = ${Pmob}
  []
  [pt_z]
    type = TimeDerivativeScaled
    variable = polar_z
    time_scale = ${Pmob}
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
  []
  [rs_y]
    type = CubicParentElasticADerivative
    variable = antiphase_A_y
    component = 1
  []
  [rs_z]
    type = CubicParentElasticADerivative
    variable = antiphase_A_z
    component = 2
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
  [ba_ep_x]
    type = AFMEasyPlaneAnisotropyPolarDerivative
    variable = polar_x
    component = 0
  []
  [ba_lif_x]
    type = AFMHomogeneousAsymSpinCurrentPolarDerivative
    variable = polar_x
    component = 0
  []
  [ba_ep_y]
    type = AFMEasyPlaneAnisotropyPolarDerivative
    variable = polar_y
    component = 1
  []
  [ba_lif_y]
    type = AFMHomogeneousAsymSpinCurrentPolarDerivative
    variable = polar_y
    component = 1
  []
  [ba_ep_z]
    type = AFMEasyPlaneAnisotropyPolarDerivative
    variable = polar_z
    component = 2
  []
  [ba_lif_z]
    type = AFMHomogeneousAsymSpinCurrentPolarDerivative
    variable = polar_z
    component = 2
  []
  [mag1_x_time]
    type = TimeDerivative
    variable = mag1_x
  []
  [mag1_y_time]
    type = TimeDerivative
    variable = mag1_y
  []
  [mag1_z_time]
    type = TimeDerivative
    variable = mag1_z
  []
  [mag2_x_time]
    type = TimeDerivative
    variable = mag2_x
  []
  [mag2_y_time]
    type = TimeDerivative
    variable = mag2_y
  []
  [mag2_z_time]
    type = TimeDerivative
    variable = mag2_z
  []
  [afmex1_x]
    type = AFMSublatticeSuperexchange
    variable = mag1_x
    mag_sub = 0
    component = 0
  []
  [afmex1_y]
    type = AFMSublatticeSuperexchange
    variable = mag1_y
    mag_sub = 0
    component = 1
  []
  [afmex1_z]
    type = AFMSublatticeSuperexchange
    variable = mag1_z
    mag_sub = 0
    component = 2
  []
  [afmex2_x]
    type = AFMSublatticeSuperexchange
    variable = mag2_x
    mag_sub = 1
    component = 0
  []
  [afmex2_y]
    type = AFMSublatticeSuperexchange
    variable = mag2_y
    mag_sub = 1
    component = 1
  []
  [afmex2_z]
    type = AFMSublatticeSuperexchange
    variable = mag2_z
    mag_sub = 1
    component = 2
  []
  [afmdmi1_x]
    type = AFMSublatticeDMInteraction
    variable = mag1_x
    mag_sub = 0
    component = 0
  []
  [afmdmi1_y]
    type = AFMSublatticeDMInteraction
    variable = mag1_y
    mag_sub = 0
    component = 1
  []
  [afmdmi1_z]
    type = AFMSublatticeDMInteraction
    variable = mag1_z
    mag_sub = 0
    component = 2
  []
  [afmdmi2_x]
    type = AFMSublatticeDMInteraction
    variable = mag2_x
    mag_sub = 1
    component = 0
  []
  [afmdmi2_y]
    type = AFMSublatticeDMInteraction
    variable = mag2_y
    mag_sub = 1
    component = 1
  []
  [afmdmi2_z]
    type = AFMSublatticeDMInteraction
    variable = mag2_z
    mag_sub = 1
    component = 2
  []
  [ba_dmi_x]
    type = AFMSublatticeDMInteractionTiltDerivative
    variable = antiphase_A_x
    component = 0
  []
  [ba_dmi_y]
    type = AFMSublatticeDMInteractionTiltDerivative
    variable = antiphase_A_y
    component = 1
  []
  [ba_dmi_z]
    type = AFMSublatticeDMInteractionTiltDerivative
    variable = antiphase_A_z
    component = 2
  []
  [exch1_x]
    type = ExchangeCartLL
    variable = mag1_x
    component = 0
    mag_x = mag1_x
    mag_y = mag1_y
    mag_z = mag1_z
  []
  [exch1_y]
    type = ExchangeCartLL
    variable = mag1_y
    component = 1
    mag_x = mag1_x
    mag_y = mag1_y
    mag_z = mag1_z
  []
  [exch1_z]
    type = ExchangeCartLL
    variable = mag1_z
    component = 2
    mag_x = mag1_x
    mag_y = mag1_y
    mag_z = mag1_z
  []
  [exch2_x]
    type = ExchangeCartLL
    variable = mag2_x
    component = 0
    mag_x = mag2_x
    mag_y = mag2_y
    mag_z = mag2_z
  []
  [exch2_y]
    type = ExchangeCartLL
    variable = mag2_y
    component = 1
    mag_x = mag2_x
    mag_y = mag2_y
    mag_z = mag2_z
  []
  [exch2_z]
    type = ExchangeCartLL
    variable = mag2_z
    component = 2
    mag_x = mag2_x
    mag_y = mag2_y
    mag_z = mag2_z
  []
  [exch1afm_x]
    type = AFMLocalSublatticeExchangeCartLL
    variable = mag1_x
    mag_sub = 0
    component = 0
  []
  [exch1afm_y]
    type = AFMLocalSublatticeExchangeCartLL
    variable = mag1_y
    mag_sub = 0
    component = 1
  []
  [exch1afm_z]
    type = AFMLocalSublatticeExchangeCartLL
    variable = mag1_z
    mag_sub = 0
    component = 2
  []
  [exch2afm_x]
    type = AFMLocalSublatticeExchangeCartLL
    variable = mag2_x
    mag_sub = 1
    component = 0
  []
  [exch2afm_y]
    type = AFMLocalSublatticeExchangeCartLL
    variable = mag2_y
    mag_sub = 1
    component = 1
  []
  [exch2afm_z]
    type = AFMLocalSublatticeExchangeCartLL
    variable = mag2_z
    mag_sub = 1
    component = 2
  []
  [asc1_x]
    type = AFMHomogeneousAsymSpinCurrent
    variable = mag1_x
    mag_sub = 0
    component = 0
  []
  [asc1_y]
    type = AFMHomogeneousAsymSpinCurrent
    variable = mag1_y
    mag_sub = 0
    component = 1
  []
  [asc1_z]
    type = AFMHomogeneousAsymSpinCurrent
    variable = mag1_z
    mag_sub = 0
    component = 2
  []
  [asc2_x]
    type = AFMHomogeneousAsymSpinCurrent
    variable = mag2_x
    mag_sub = 1
    component = 0
  []
  [asc2_y]
    type = AFMHomogeneousAsymSpinCurrent
    variable = mag2_y
    mag_sub = 1
    component = 1
  []
  [asc2_z]
    type = AFMHomogeneousAsymSpinCurrent
    variable = mag2_z
    mag_sub = 1
    component = 2
  []
  [ep1_x]
    type = AFMEasyPlaneAnisotropy
    variable = mag1_x
    mag_sub = 0
    component = 0
  []
  [ep1_y]
    type = AFMEasyPlaneAnisotropy
    variable = mag1_y
    mag_sub = 0
    component = 1
  []
  [ep1_z]
    type = AFMEasyPlaneAnisotropy
    variable = mag1_z
    mag_sub = 0
    component = 2
  []
  [ep2_x]
    type = AFMEasyPlaneAnisotropy
    variable = mag2_x
    mag_sub = 1
    component = 0
  []
  [ep2_y]
    type = AFMEasyPlaneAnisotropy
    variable = mag2_y
    mag_sub = 1
    component = 1
  []
  [ep2_z]
    type = AFMEasyPlaneAnisotropy
    variable = mag2_z
    mag_sub = 1
    component = 2
  []
  [sia1_x]
    type = AFMSingleIonCubicSixthAnisotropy
    variable = mag1_x
    mag_sub = 0
    component = 0
  []
  [sia1_y]
    type = AFMSingleIonCubicSixthAnisotropy
    variable = mag1_y
    mag_sub = 0
    component = 1
  []
  [sia1_z]
    type = AFMSingleIonCubicSixthAnisotropy
    variable = mag1_z
    mag_sub = 0
    component = 2
  []
  [sia2_x]
    type = AFMSingleIonCubicSixthAnisotropy
    variable = mag2_x
    mag_sub = 1
    component = 0
  []
  [sia2_y]
    type = AFMSingleIonCubicSixthAnisotropy
    variable = mag2_y
    mag_sub = 1
    component = 1
  []
  [sia2_z]
    type = AFMSingleIonCubicSixthAnisotropy
    variable = mag2_z
    mag_sub = 1
    component = 2
  []
  [llb1_x]
    type = LongitudinalLLB
    variable = mag1_x
    component = 0
    mag_x = mag1_x
    mag_y = mag1_y
    mag_z = mag1_z
  []
  [llb1_y]
    type = LongitudinalLLB
    variable = mag1_y
    component = 1
    mag_x = mag1_x
    mag_y = mag1_y
    mag_z = mag1_z
  []
  [llb1_z]
    type = LongitudinalLLB
    variable = mag1_z
    component = 2
    mag_x = mag1_x
    mag_y = mag1_y
    mag_z = mag1_z
  []
  [llb2_x]
    type = LongitudinalLLB
    variable = mag2_x
    component = 0
    mag_x = mag2_x
    mag_y = mag2_y
    mag_z = mag2_z
  []
  [llb2_y]
    type = LongitudinalLLB
    variable = mag2_y
    component = 1
    mag_x = mag2_x
    mag_y = mag2_y
    mag_z = mag2_z
  []
  [llb2_z]
    type = LongitudinalLLB
    variable = mag2_z
    component = 2
    mag_x = mag2_x
    mag_y = mag2_y
    mag_z = mag2_z
  []
[]

[Materials]
  [Landau_P]
    # Fedorova & Iniguez, PRB 106, 165122 (2022) is a 0 K fit. For a temperature T, scale
    # alpha1 by (1 - T/1100) and beta1 by (1 - T/1200); 300 K: alpha1 = -2046.03566,
    # beta1 = -10.3324728 (bulk P_i = 0.428376 C/m^2, A_i = 6.88632 deg), so p0 = 0.428376,
    # a0 = 6.88632, en = 0.0083604357, es = 0.0004931859; a 64 nm cycloid then needs beta = -0.82616
    # instead of -0.837476.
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
    prop_values = '1 8.72102022 4.27897978 2.78194711 0.0'
  []
  [Landau_H]
    type = GenericConstantMaterial
    prop_names = 'H110 H11_H110 H12_H110 H44_H110 H44P_H110'
    prop_values = '1 1.83452098e-05 -0.0123746380 0.188478964 0.0'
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
  []
  [stress]
    type = ComputeLinearElasticStress
  []
  [magnetic]
    type = GenericConstantMaterial
    prop_names = 'alpha De D0 K1 K1c Kt g0mu0Ms g0 Ae Ms beta alpha_long'
    prop_values = '0.8 78.3684 0.06261 -0.009030 -3.5249e-4 -2.4032e-5 48291.9 48291.9 2.0482 1.0 ${beta} 2.0868'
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

[Correctors]
  [renorm_m1]
    type = PointwiseRenormalizeVector
    v = 'mag1_x mag1_y mag1_z'
    norm = 1.0
    execute_on = TIMESTEP_END
  []
  [renorm_m2]
    type = PointwiseRenormalizeVector
    v = 'mag2_x mag2_y mag2_z'
    norm = 1.0
    execute_on = TIMESTEP_END
  []
[]

[Postprocessors]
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
  [Lx_avg]
    type = ElementAverageValue
    variable = Lx
    execute_on = 'initial timestep_end'
  []
  [Ly_avg]
    type = ElementAverageValue
    variable = Ly
    execute_on = 'initial timestep_end'
  []
  [Lz_avg]
    type = ElementAverageValue
    variable = Lz
    execute_on = 'initial timestep_end'
  []
  [Fexch]
    type = AFMExchangeStiffnessEnergy
    Neel_L_x = Lx
    Neel_L_y = Ly
    Neel_L_z = Lz
    execute_on = 'initial timestep_end'
  []
  [Fsuper]
    type = AFMSublatticeSuperexchangeEnergy
    execute_on = 'initial timestep_end'
  []
  [Fdmi]
    type = AFMSublatticeDMIEnergy
    execute_on = 'initial timestep_end'
  []
  [Fcycloid]
    type = AFMHomogeneousAsymSpinCurrentEnergy
    execute_on = 'initial timestep_end'
  []
  [Fep1]
    type = AFMEasyPlaneAnisotropyEnergy
    mag_x = mag1_x
    mag_y = mag1_y
    mag_z = mag1_z
    execute_on = 'initial timestep_end'
  []
  [Fsia1]
    type = AFMSingleIonCubicSixthAnisotropyEnergy
    mag_x = mag1_x
    mag_y = mag1_y
    mag_z = mag1_z
    execute_on = 'initial timestep_end'
  []
  [Fllb1]
    type = MagneticExcessLLBEnergy
    mag_x = mag1_x
    mag_y = mag1_y
    mag_z = mag1_z
    execute_on = 'initial timestep_end'
  []
  [Fep2]
    type = AFMEasyPlaneAnisotropyEnergy
    mag_x = mag2_x
    mag_y = mag2_y
    mag_z = mag2_z
    execute_on = 'initial timestep_end'
  []
  [Fsia2]
    type = AFMSingleIonCubicSixthAnisotropyEnergy
    mag_x = mag2_x
    mag_y = mag2_y
    mag_z = mag2_z
    execute_on = 'initial timestep_end'
  []
  [Fllb2]
    type = MagneticExcessLLBEnergy
    mag_x = mag2_x
    mag_y = mag2_y
    mag_z = mag2_z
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
  [Fmag]
    type = LinearCombinationPostprocessor
    pp_names = 'Fexch Fsuper Fdmi Fcycloid Fep1 Fep2 Fsia1 Fsia2 Fllb1 Fllb2'
    pp_coefs = '1 1 1 1 1 1 1 1 1 1'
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
