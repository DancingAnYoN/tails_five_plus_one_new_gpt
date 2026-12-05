using MMIEF
using Printf

const PRESET_FLAGS = ("--smoke", "--quick", "--standard", "--long")

const RUN_OPTIONS_HELP = """
    --J J1[,J2,...]  fixed areal radii of the observers, in R0 (default 10,30,50)
    --tmax T         final coordinate time t_max, in R0 (default: preset value)
    --dr DR          grid spacing in R0 (default: preset value)
    --amplitude EPS  scalar pulse amplitude (default 1e-5)
    --fixed-background  evolve the scalar on a stationary Tangherlini metric
    --plot           afterwards render tail_loglog.png (log-log tail plot) with
                     scripts/render_tail.jl in the viz/ environment"""

# Parse one number given to option `name`, rejecting text, NaN and Inf.
function parse_option_number(s::AbstractString, name::AbstractString)
    x = tryparse(Float64, strip(s))
    (x !== nothing && isfinite(x)) || error("Invalid value \"$s\" for $name; expected a number")
    return x
end

"""Parse solver flags and numeric overrides, accepting --option=value."""
function parse_run_options(args::AbstractVector{<:AbstractString})
    flags = String[]
    observers = Float64[]
    values = Dict{String,Float64}()
    i = 1
    while i <= length(args)
        arg = String(args[i])
        name, value = arg, nothing
        if startswith(arg, "--") && occursin('=', arg)
            name, value = split(arg, '='; limit=2)
        end
        if name in ("--J", "--tmax", "--dr", "--amplitude")
            if value === nothing
                i < length(args) || error("$name needs a value; see --help")
                i += 1
                value = args[i]
            end
            if name == "--J"
                append!(observers, [parse_option_number(v, name) for v in split(value, ',')])
            else
                haskey(values,name) && error("Give $name only once")
                values[name] = parse_option_number(value,name)
            end
        else
            push!(flags,arg)
        end
        i += 1
    end
    return (flags=flags, J=isempty(observers) ? nothing : observers,
            tmax=get(values,"--tmax",nothing), dr=get(values,"--dr",nothing),
            amplitude=get(values,"--amplitude",nothing))
end

"""Apply overrides in units of R0. Round the outer boundary up to a grid point."""
function apply_run_options(p::Config, J, tmax;
                           dr=nothing, amplitude=nothing, fixed_background=p.fixed_background)
    R0 = initial_horizon_radius(p)
    observers = J === nothing ? copy(p.observers) : R0 .* J
    final_t = tmax === nothing ? p.tmax : R0*tmax
    h = dr === nothing ? p.dr : R0*dr
    isfinite(h) && h > 0 || error("--dr must be positive and finite")
    isfinite(final_t) && final_t > 0 || error("--tmax must be positive and finite")
    outer = R0+h*ceil((p.rmax-R0)/h-1e-9)
    all(Jobs -> R0 < Jobs < outer,observers) ||
        error("Observer radii must be between the horizon and the outer boundary")
    allunique(waveform_filename.(observers)) ||
        error("Observer radii must have distinct phi_J<J>.csv file names")
    settings = Dict{Symbol,Any}(k => getfield(p,k) for k in fieldnames(Config))
    settings[:observers] = observers
    settings[:tmax] = final_t
    settings[:dr] = h
    settings[:rmax] = outer
    settings[:fixed_background] = fixed_background
    amplitude === nothing || (settings[:pulse_amplitude] = amplitude)
    q = Config(; settings...)
    MMIEF.Grid.check_config(q)
    warn_outer_boundary(q)
    return q
end

"""
    run_tag(T, J) -> String

Parameter part of a run-folder name: `T600_J30`, or `T600_J10-30-50` for
several observers (values in R0, written with %g).
"""
run_tag(T::Real, J::AbstractVector{<:Real}) =
    @sprintf("T%g_J%s", T, join([@sprintf("%g", x) for x in J], "-"))

"""
    run_folder_name(base, p, opts) -> String

Folder name under results/ for a preset run. Without --J and --tmax it is the
preset name `base` (e.g. "standard", "constrained_quick_vacuum"). With either
option it gets the run parameters appended (e.g. "standard_T600_J30"), so a
customised run never overwrites the preset's own results.
"""
function run_folder_name(base::AbstractString, p::Config, opts)
    name = String(base)
    R0 = initial_horizon_radius(p)
    (opts.J === nothing && opts.tmax === nothing) ||
        (name *= "_" * run_tag(p.tmax/R0, p.observers ./ R0))
    opts.dr === nothing || (name *= @sprintf("_dr%g", p.dr/R0))
    opts.amplitude === nothing || (name *= @sprintf("_eps%g", p.pulse_amplitude))
    return name
end

"""
    render_in_viz(script_name, run_dir)

Run scripts/<script_name> on `run_dir` in a separate Julia process with the
viz/ environment, so GLMakie is never loaded into the core environment. A
failure (e.g. viz/ not instantiated, no OpenGL) is reported, not thrown: the
data are already saved.
"""
function render_in_viz(script_name::AbstractString, run_dir::AbstractString)
    root = normpath(joinpath(@__DIR__, ".."))
    script = joinpath(root, "scripts", script_name)
    cmd = `$(Base.julia_cmd()) --project=$(joinpath(root, "viz")) $script $run_dir`
    println("Rendering with $script_name in the viz environment (GLMakie start-up takes a while)...")
    try
        run(cmd)
    catch
        # The child process has already printed its own error above.
        println("Plot failed; the data are saved. If viz/ is not set up yet, see\n",
                "README section 2, then retry with:\n",
                "  julia --project=viz scripts/$script_name ", run_dir)
    end
    return nothing
end

"""Render tail_loglog.png for `run_dir` (scripts/render_tail.jl, viz environment)."""
render_tail_plot(run_dir::AbstractString) = render_in_viz("render_tail.jl", run_dir)

"""
Warn when an observer can see the outer boundary before t_max.

In the continuum, the scalar's ingoing characteristic has speed -1. After
Hamiltonian and momentum reconstruction the principal transport for B also
has speed -1. The radial mass solve propagates data outward from the horizon.
An observer moves inward in r, since r_obs = J - f and ḟ ≥ 0, so a signal
from rmax cannot reach it before t = rmax - J. The finite-difference stencil
can spread small errors beyond this continuum estimate. Compare outer radii
when assessing weak tails.
"""
function warn_outer_boundary(p::Config)
    R0 = initial_horizon_radius(p)
    for J in p.observers
        t_causal = p.rmax - J
        if p.tmax > t_causal
            @printf("""
            WARNING: tmax/R0 = %g exceeds (rmax - J)/R0 = %g for the observer at J/R0 = %g.
                     From t/R0 = %g on, phi(t,J) is causally connected to the outer
                     boundary at rmax/R0 = %g and may contain boundary reflections.
                     Compare with a larger preset before using the late-time data.
            """, p.tmax/p.R0, t_causal/p.R0, J/p.R0, t_causal/p.R0, p.rmax/R0)
        end
    end
end
