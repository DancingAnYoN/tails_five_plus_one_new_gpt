# Gauge, Schwarzschild–Tangherlini reference and mass convention in 5+1.
module Geometry
using ..Types: Config, IA, IPHI, IPI, initial_horizon_radius
export tangherlini_fields, tangherlini_Bprime, fdot_horizon, lapse_shift,
       misner_sharp_mass, horizon_radius, horizon_mass, mmief_outgoing_delay

"""
Exact stationary 5+1 Schwarzschild–Tangherlini data in ingoing Kerr–Schild slicing.
The input mass parameter is m = μ/2, so the horizon is J = cbrt(2m).
"""
function tangherlini_fields(J::Real, m::Real)
    H = 2*m/J^3
    a = sqrt(1 + H)
    A = -3*H*(1 + H/2)/(J*a^3)
    B = H/(J*a)
    beta = H/(1 + H)
    return (a=a, B=B, A=A, beta=beta)
end

# Vacuum momentum constraint: A = B + J B′.
@inline function tangherlini_Bprime(J, m)
    g = tangherlini_fields(J,m)
    return (g.A - g.B)/J
end

"""Reconstruct the lapse and shift from J = r + f(t) and α = a(1-β)."""
function lapse_shift(a::Real,J::Real,B::Real,fdot::Real)
    q = a*J*B
    denominator = 1+q
    denominator > 0 || error("Invalid gauge denominator (1+aJB)<=0")
    beta = (fdot+q)/denominator
    alpha = a*(1-beta)
    alpha > 0 || error("Nonpositive lapse")
    return (alpha=alpha,beta=beta)
end

# m = J³/2 (1 - ∇J·∇J). Physical ADM normalization: M_ADM = 4πm/3
# in G₆ = 1 units. The first term is written to avoid subtracting two
# nearly equal numbers on a distant grid where a is close to 1.
@inline misner_sharp_mass(J,a,B) = J^3/2*((a-1)/a*((a+1)/a) + (J*B)^2)
@inline inverse_radial_metric_sq(J,m,B) = 1 - 2*m/J^3 + (J*B)^2
@inline momentum_A(J,B,Bprime,a,Phi,Pi) = B + J*Bprime - 2π*J*Phi*Pi/a
@inline horizon_radius(p::Config,f::Real) = initial_horizon_radius(p) + f
@inline horizon_mass(J::Real) = J^3/2

"""Horizon locking from ḟ = (κ₆/12)(J/a)²(Φ + Π)² at the inner grid point."""
@inline function fdot_horizon(u::Matrix{Float64}, f::Float64, p::Config)
    p.fixed_background && return 0.0
    J = horizon_radius(p,f)
    return (2π/3)*(J/u[1,IA])^2*(u[1,IPHI]+u[1,IPI])^2
end

"""
Observer-time delay of an outgoing ray on a stationary Tangherlini background.
Integrates (1 + μ/J³)/(1 - μ/J³) from J_ref to J; returns a signed delay.
"""
function mmief_outgoing_delay(J::Real, J_ref::Real, m::Real)
    m > 0 || throw(ArgumentError("Mass parameter must be positive"))
    Rh = cbrt(2*m)
    (J > Rh && J_ref > Rh) ||
        throw(ArgumentError("Both radii must be outside the horizon"))
    function primitive(x)
        return log(x-1)/3 - log(x*x+x+1)/6 - atan((2*x+1)/sqrt(3))/sqrt(3)
    end
    return J-J_ref + 2*Rh*(primitive(J/Rh)-primitive(J_ref/Rh))
end

end # module Geometry
