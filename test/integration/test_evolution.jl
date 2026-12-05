using Test
using MMIEF

@testset "Stationary Tangherlini evolution" begin
    p=Config(rmax=80.0,dr=0.5,cfl=0.2,tmax=2.0,
             pulse_amplitude=0.0,output_dt=0.5,snapshot_dt=0.5)
    data=run_evolution(p;verbose=false)
    @test all(==(0.0),data.shifts)
    @test abs(data.masses_h[end]-p.M0)<1e-12
    @test maximum(abs,data.horizon_error)<1e-9
    @test maximum(abs.(data.final_state[:,1] .-
        [tangherlini_fields(r,p.M0).a for r in data.r])) < 1e-8
end

@testset "5+1 pulse absorption and fixed-geometry control" begin
    for solver in (run_evolution,run_constraint_solved), fixed in (false,true)
        p=Config(rmax=90.0,dr=0.25,cfl=0.2,tmax=35.0,pulse_amplitude=1e-4,
                 snapshot_dt=35.0,fixed_background=fixed)
        data=solver(p;verbose=false)
        @test data.times[end] ≈ p.tmax
        @test all(isfinite,data.final_state)
        @test all(length(y)==length(data.times) for y in data.signals)
        @test maximum(abs,data.signals[1]) > p.pulse_amplitude/10
        @test maximum(abs,data.horizon_error)<1e-11
        @test maximum(data.scalar_constraint_l2)<1e-16
        if fixed
            _, initial=initial_data(p)
            @test all(iszero,data.shifts)
            @test all(==(p.M0),data.masses_h)
            @test data.final_state[:,1:2]==initial[:,1:2]
        else
            @test data.masses_h[end] > p.M0
            @test all(>=(0.0),diff(data.masses_h))
            @test data.masses_h[end] < data.masses_out[1]
        end
    end
end
