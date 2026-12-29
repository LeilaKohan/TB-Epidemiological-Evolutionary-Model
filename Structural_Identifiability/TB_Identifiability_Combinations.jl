include("TB_Structural_Identifiability.jl")

loc_comb = assess_local_identifiability(
    tb_poly,
    funcs_to_check = [beta0*z1, gamma0*z2, phi, psi]
)

display(loc_comb)
