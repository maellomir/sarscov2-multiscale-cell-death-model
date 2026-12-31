# kinetics.jl — Cooperative Hill gating and oligomerization rate primitives.

"""
    hill(x, K, n::Integer)
    hill(x, K, n::AbstractFloat)

Cooperative Hill gate `x^n / (K^n + x^n)`, clamping `x` at zero for non-integer
`n` on stiff ODE trial steps.
"""
@inline function hill(x, K, n::Integer)
    xn = x^n
    return xn / (K^n + xn)
end

@inline function hill(x, K, n::AbstractFloat)
    xn = max(x, zero(x))^n
    return xn / (K^n + xn)
end

"""Cooperative flux `k * hill(x, K, n) * x` (apparent order `n + 1` for `x << K`)."""
@inline cooperative_flux(k, x, K, n::Integer) = k * hill(x, K, n) * x
@inline cooperative_flux(k, x, K, n::AbstractFloat) = k * hill(x, K, n) * x

"""
    cooperative_assembly(k, x, K, n)

Cooperative homo-oligomeric assembly rate `k * hill(x, K, n - 1) * x` with apparent
order `n` at low substrate (`x << K`) and first-order scaling at saturation.
"""
@inline cooperative_assembly(k, x, K, n) = k * hill(x, K, n - 1) * x
