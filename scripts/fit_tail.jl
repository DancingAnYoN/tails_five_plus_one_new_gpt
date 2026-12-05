# Fit fixed-radius signals in observer time T = t - f.
# No GLMakie needed. Both window limits on the CLI are in units of R0.
using MMIEF
using Printf
using TOML

function read_waveforms(run_dir::AbstractString)
    out = Dict{Float64,Tuple{Vector{Float64},Vector{Float64},Vector{Float64}}}()
    for line in Iterators.drop(eachline(joinpath(run_dir,"observers.csv")),1)
        t, T, J, phi = parse.(Float64,split(line,','))
        ts, Ts, signal = get!(() -> (Float64[],Float64[],Float64[]),out,J)
        push!(ts,t)
        push!(Ts,T)
        push!(signal,phi)
    end
    isempty(out) && error("No observer waveforms in $run_dir")
    return out
end

const ORDER_NAMES = ("A T^-gamma", "A T^-gamma exp(B/T)", "A T^-gamma exp(B/T + C/T^2)")

"""
    read_tail_fits(run_dir) -> Dict(J => parameters)

Fits written by `fit_tail` to tail_fit.csv: per observer, the first full-model
row (order 2), i.e. the fit on the requested window, as
(tmin, tmax, A, gamma, B, C, rms). Empty if the file does not exist.
"""
function read_tail_fits(run_dir::AbstractString)
    fits = Dict{Float64,NamedTuple}()
    path = joinpath(run_dir, "tail_fit.csv")
    isfile(path) || return fits
    lines = readlines(path)
    header = String.(strip.(split(lines[1], ',')))
    col(name) = something(findfirst(==(name), header), 0)
    for line in lines[2:end]
        isempty(strip(line)) && continue
        v = split(line, ',')
        num(name) = parse(Float64, v[col(name)])
        J = num("J")
        (num("order") == 2 && !haskey(fits, J)) || continue
        fits[J] = (tmin=num("tmin"), tmax=num("tmax"), A=num("A"), gamma=num("gamma"),
                   B=num("B"), C=num("C"), rms=num("rms_ln_residual"))
    end
    return fits
end

"""Value of a fitted tail A t^-γ exp(B/t + C/t²) (parameters from `read_tail_fits`) at t."""
tail_model(fp, t::Real) = fp.A * t^(-fp.gamma) * exp(fp.B/t + fp.C/t^2)

"""
    fit_tail(run_dir; tmin=200.0, tmax=Inf)

Fit each observer on the requested T/R0 window after applying the causal
outer-boundary cut in grid time t. Save the last requested fit in the run folder.
"""
function fit_tail(run_dir::AbstractString; tmin::Real=200.0, tmax::Real=Inf)
    0 < tmin < tmax || error("Require 0 < --tmin < --tmax")
    run_dir = abspath(run_dir)
    cfg = TOML.parsefile(joinpath(run_dir,"config.toml"))
    meta = TOML.parsefile(joinpath(run_dir,"metadata.toml"))
    get(meta,"spacetime_dimension",nothing) == 6 || error("Expected data from the 5+1 solver")
    R0 = meta["initial_horizon_radius"]
    rmax = cfg["rmax"]
    signals = read_waveforms(run_dir)
    rows = String[]
    fitted = Set{String}()
    for J in sort!(collect(keys(signals)))
        t, T, phi = signals[J]
        clean = searchsortedlast(t,rmax-J)
        file = joinpath(run_dir,@sprintf("tail_fit_J%g.csv",J))
        clean > 0 || continue
        lo, hi = tmin*R0, min(tmax*R0,T[clean])
        @printf("J/R0 = %g   T/R0 in [%g, %g]\n",J/R0,lo/R0,hi/R0)
        fits = try
            [fit_tail_model(view(T,1:clean),view(phi,1:clean);
                            tmin=lo,tmax=hi,order=k) for k in 0:2]
        catch err
            err isa ErrorException || rethrow()
            println("  ",err.msg)
            continue
        end
        for (k,f) in enumerate(fits)
            @printf("  %-28s gamma = %8.5f   RMS log residual = %.3e\n",
                    ORDER_NAMES[k],f.gamma,f.rms)
            push!(rows,@sprintf("%.17g,%.17g,%.17g,%d,%.17g,%.17g,%.17g,%.17g,%.6g,%.6g,%d",
                                 J,f.tmin,f.tmax,k-1,f.A,f.gamma,f.b1,f.b2,f.rms,f.maxabs,f.n))
        end
        push!(fitted,file)
        f = fits[end]
        template = (A=f.A,gamma=f.gamma,B=f.b1,C=f.b2)
        open(file,"w") do io
            println(io,"T,phi,phi_fit,ln_residual")
            for i in 1:clean
                lo <= T[i] <= hi || continue
                model = tail_model(template,T[i])
                @printf(io,"%.17g,%.17g,%.17g,%.6e\n",T[i],phi[i],model,log(phi[i]/model))
            end
        end
    end
    if isempty(rows)
        println("No usable fit windows. Any previous fits were kept.")
        return nothing
    end
    for J in keys(signals)
        file = joinpath(run_dir,@sprintf("tail_fit_J%g.csv",J))
        file in fitted || rm(file;force=true)
    end
    path = joinpath(run_dir,"tail_fit.csv")
    open(path,"w") do io
        println(io,"J,tmin,tmax,order,A,gamma,B,C,rms_ln_residual,max_ln_residual,n")
        foreach(r -> println(io,r),rows)
    end
    println("Saved ",path)
    return path
end

function fit_tail_main(args::Vector{String}=ARGS)
    (isempty(args) || "--help" in args) &&
        return println("Usage: julia --project=. scripts/fit_tail.jl RUN_DIR [--tmin 200] [--tmax 500]")
    iseven(length(args)-1) || error("Each option takes a value")
    values = Dict("--tmin"=>200.0,"--tmax"=>Inf)
    for i in 2:2:length(args)
        haskey(values,args[i]) || error("Unknown option $(args[i])")
        values[args[i]] = parse(Float64,args[i+1])
    end
    return fit_tail(args[1];tmin=values["--tmin"],tmax=values["--tmax"])
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    fit_tail_main(ARGS)
end
