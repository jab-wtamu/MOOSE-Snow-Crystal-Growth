[Mesh]
  type = GeneratedMesh
  dim = 3
  nx = 30
  ny = 60
  nz = 80
  xmin = 0
  xmax = 100
  ymin = 0
  ymax = 300
  zmin = 0
  zmax = 300
  elem_type = HEX8
[]

[Variables]
  [u]
    order = FIRST
    family = LAGRANGE
  []

  [phi]
    order = FIRST
    family = LAGRANGE
  []

  [xi1]
    order = FIRST
    family = LAGRANGE
  []
[]

[ICs]
  [u_ic]
    type = ConstantIC
    variable = u
    value = 0.8
  []

  [phi_ic]
    type = FunctionIC
    variable = phi
    function = phi_seed
  []

  [xi1_ic]
    type = ConstantIC
    variable = xi1
    value = 0.0
  []
[]

[Functions]
  [phi_seed]
    type = ParsedFunction
    expression = '-tanh((sqrt(((x-50)^2+(y-150)^2)/(15^2)+((z-150)^2)/(4^2))-1)/sqrt(2))'
  []
[]

[Kernels]
  [u_time]
    type = TimeDerivative
    variable = u
  []

  [u_diffusion]
    type = MatAnisoDiffusion
    variable = u
    diffusivity = sng_Du
  []

  [u_latent_heat]
    type = SNGULatentHeat
    variable = u
    xi1 = xi1
    Lsat = 1.6
    A2_name = sng_A2
    B_name = sng_B
  []

  [phi_time]
    type = SNGPhiTime
    variable = phi
    A2_name = sng_A2
  []

  [phi_xi1]
    type = CoupledForce
    variable = phi
    v = xi1
    coef = 1.0
  []

  [xi1_reaction]
    type = Reaction
    variable = xi1
    rate = 1.0
  []

  [xi1_local_source]
    type = SNGXiLocalSource
    variable = xi1
    phi = phi
    u = u
    lambda = 3.0
    B_name = sng_B
  []

  [xi1_interface_flux]
    type = MatAnisoDiffusion
    variable = xi1
    v = phi
    diffusivity = sng_Kphi
  []

  [xi1_missing_anisotropy_flux]
    type = SNGAnisotropyFlux
    variable = xi1
    phi = phi
    flux_name = sng_anisotropy_flux
  []
[]

[Materials]
  [sng_demange_table_hybrid_anisotropy]
    type = SNGDemangeTableHybridAnisotropyMaterial
    phi = phi
    eps_xy = 0.1
    eps_z = 0.05
    Gamma = 0.5
    D_tilde = 1.8801
    regval = 1.0e-10
    fd_step = 1.0e-6
    deriv_angle_tol = 1.0e-6
    outputs = exodus
    output_properties = 'sng_A2 sng_B'
  []
[]

[Preconditioning]
  [SMP]
    type = SMP
    full = true
  []
[]

[Executioner]
  type = Transient
  scheme = bdf2
  solve_type = PJFNK
  dt = 0.0002
  end_time = 0.05
  nl_rel_tol = 1e-8
  nl_abs_tol = 1e-10
  l_tol = 1e-3
  l_max_its = 50
[]

[Outputs]
  checkpoint = false
  exodus = true
  time_step_interval = 50
[]
