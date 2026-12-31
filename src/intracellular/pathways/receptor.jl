# receptor.jl — Conservative surface receptor binding, endocytosis, recycling, and turnover.

"""
    receptor_fluxes(L, R_free, R_L, R_int, s_R, k_on, k_off, k_int, f_rec, k_endo_exit, k_deg, k_ci = 0.0)

Elementary trafficking fluxes for a single cell-surface receptor in standalone ODE mode.
"""
@inline function receptor_fluxes(L, R_free, R_L, R_int, s_R,
                                 k_on, k_off, k_int, f_rec, k_endo_exit, k_deg,
                                 k_ci = 0.0)
    k_rec  = f_rec * k_endo_exit
    k_lyso = (1.0 - f_rec) * k_endo_exit
    return (
        synthesis = s_R,
        decay     = k_deg * R_free,
        bind      = k_on * L * R_free,
        unbind    = k_off * R_L,
        decay_L   = k_deg * R_L,
        internal  = k_int * R_L,
        recycle   = k_rec * R_int,
        lyso      = k_lyso * R_int,
        const_int = k_ci * R_free,
    )
end
