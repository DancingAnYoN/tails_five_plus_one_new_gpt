# Tangherlini black hole plus an approximately ingoing Gaussian, at f = 0.
module InitialData
using ..Types: Config, IA, IB, IPHI, IPI, IFIELD
using ..Grid: radial_grid
using ..FiniteDifferences: deriv4!
using ..Geometry: tangherlini_fields, tangherlini_Bprime, inverse_radial_metric_sq
using ..Constraints: mass_rhs
using ..ScalarField: gaussian
export initial_data

# For ingoing J²φ = g(t+r), ∂t φ = Φ + 2φ/r at f = ḟ = 0.
@inline ingoing_pi(r,a,B,phi,Phi) = Phi + 2*(1+a*r*B)*phi/r

"""
Initial constraint ODEs for δm = m-M0 and δB = B-B_vac(M0).
Take A to have the stationary Tangherlini form with the local m(r).
"""
function initial_ode(r::Float64, dm::Float64, dB::Float64, p::Config)
    m = p.M0 + dm
    B = tangherlini_fields(r,p.M0).B + dB
    inva2 = inverse_radial_metric_sq(r,m,B)
    (isfinite(inva2) && inva2 > 0) || error("Non-positive initial inverse a² at r=$r")
    a = inv(sqrt(inva2))
    A = tangherlini_fields(r,m).A
    phi, Phi = gaussian(r,p)
    1+a*r*B > 0 || error("Initial gauge denominator failed")
    Pi = ingoing_pi(r,a,B,phi,Phi)
    mp = mass_rhs(r,m,B,Phi,Pi)
    Bp = (A-B)/r + 2π*Phi*Pi/a - tangherlini_Bprime(r,p.M0)
    return mp,Bp
end

"""Build the initial slice, integrating the constraints or freezing the vacuum metric."""
function initial_data(p::Config)
    r = radial_grid(p)
    n = length(r)
    u = Matrix{Float64}(undef,n,5)
    dm, dB = zeros(n), zeros(n)
    if !p.fixed_background && !iszero(p.pulse_amplitude)
        h = p.dr
        # The scalar vanishes at the horizon, where m = M0 and aJB = 1.
        @inbounds for i in 1:n-1
            x = r[i]
            m0, b0 = dm[i], dB[i]
            k1m,k1b = initial_ode(x,m0,b0,p)
            k2m,k2b = initial_ode(x+h/2,m0+h*k1m/2,b0+h*k1b/2,p)
            k3m,k3b = initial_ode(x+h/2,m0+h*k2m/2,b0+h*k2b/2,p)
            k4m,k4b = initial_ode(x+h,m0+h*k3m,b0+h*k3b,p)
            dm[i+1] = m0 + h*(k1m+2*k2m+2*k3m+k4m)/6
            dB[i+1] = b0 + h*(k1b+2*k2b+2*k3b+k4b)/6
        end
    end
    @inbounds for i in eachindex(r)
        J = r[i]
        vacuum = tangherlini_fields(J,p.M0)
        B = vacuum.B+dB[i]
        a = p.fixed_background ? vacuum.a :
            inv(sqrt(inverse_radial_metric_sq(J,p.M0+dm[i],B)))
        u[i,IA] = a
        u[i,IB] = B
        u[i,IFIELD] = first(gaussian(J,p))
    end
    @views deriv4!(u[:,IPHI],u[:,IFIELD],p.dr)
    @inbounds for i in eachindex(r)
        u[i,IPI] = ingoing_pi(r[i],u[i,IA],u[i,IB],u[i,IFIELD],u[i,IPHI])
    end
    return r,u
end

end # module InitialData
