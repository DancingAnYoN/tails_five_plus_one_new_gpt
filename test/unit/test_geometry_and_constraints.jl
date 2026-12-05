using Test
using MMIEF
const GEO=MMIEF.Geometry
const CNS=MMIEF.Constraints

@testset "Exact geometrical identities" begin
    for J in (cbrt(2.0),2.0,3.0,5.0,10.0,80.0)
        s=GEO.tangherlini_fields(J,1.0)
        @test GEO.misner_sharp_mass(J,s.a,s.B) ≈ 1.0 atol=2e-10
        gauge=GEO.lapse_shift(s.a,J,s.B,0.0)
        @test gauge.beta ≈ s.beta atol=1e-12
        @test gauge.alpha ≈ s.a*(1-s.beta) atol=1e-12
        @test gauge.alpha > 0
    end
    p=Config(M0=4.0)
    @test initial_horizon_radius(p) == 2.0
    @test horizon_mass(initial_horizon_radius(p)) == p.M0
    @test GEO.tangherlini_fields(1.0,0.5).beta == 0.5
    @test GEO.tangherlini_fields(2.0,0.5).beta == 1/9
    @test maximum(abs,MMIEF.vacuum_test(dr=0.25,rmax=80.0)) < 1e-10
end

@testset "Constrained Gaussian initial geometry" begin
    p=Config(rmax=80.0,dr=0.125,tmax=1.0)
    r,u=MMIEF.initial_data(p)
    d=MMIEF.diagnostics(u,0.0,r,p)
    @test all(isfinite,u)
    @test d.M_out >= p.M0
    @test abs(d.horizon_error)<1e-12
    @test d.ham_l2 < 1e-3
    @test d.scalar_constraint_l2 < 1e-6
    u2=copy(u)
    CNS.project_hamiltonian!(u2,0.0,p,r)
    @test maximum(abs.(u2[:,1].-u[:,1])) < 1e-3
end

@testset "5+1 matter coefficients and radial mass identity" begin
    J, a, B, Bp = 2.3, 1.2, 0.15, -0.10
    Phi, Pi = 0.04, -0.03
    A = B + J*Bp - 2π*J*Phi*Pi/a
    ap = -3*(a^3-a)/(2J) - a^3*J*B*(2*A+3*B)/2 + π*a*J*(Phi^2+Pi^2)
    @test CNS.hamiltonian_residual(J,a,ap,B,A,Phi,Pi) ≈ 0 atol=1e-15
    m = GEO.misner_sharp_mass(J,a,B)
    mp = 3*m/J + J^3*(ap/a^3 + J*B*(B+J*Bp))
    @test CNS.mass_rhs(J,m,B,Phi,Pi) ≈ mp atol=1e-14

    p = Config()
    _, u = initial_data(p)
    u[1,3], u[1,4] = Phi, Pi
    @test GEO.fdot_horizon(u,0.0,p) ≈ (π/3)*(Phi+Pi)^2
    @test GEO.fdot_horizon(u,0.0,Config(fixed_background=true)) == 0
end
