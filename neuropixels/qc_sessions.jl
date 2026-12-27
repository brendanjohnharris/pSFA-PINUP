#! /bin/bash
#=
exec julia +1.12 -t auto --color=yes "${BASH_SOURCE[0]}" "$@"
=#
using DrWatson
@quickactivate "neuropixels"
using DataFrames, Statistics, JSON
using MoreMaps
import Preferences
import DelimitedFiles: readdlm, writedlm
import TimeseriesBase: loadtimeseries

# * A session needs LFP from VISp. Among those that have it, outliers in the depth of the
# * shallowest probe or in median running speed are excluded by Tukey's rule: more than
# * 1.5 interquartile ranges beyond the quartiles of the cohort. Neuropixels sites are 10 μm
# * apart in depth, so surface_channel_index reads directly as insertion depth.
const WHISKER = 1.5

# * AllenNeuropixelsBase's cache root, read from its preference rather than by loading the
# * package, which would boot Python for the sake of two columns
const CACHE = Preferences.load_preference(
    Base.UUID("0b0e28cf-a3af-44db-8bea-1c4507018d35"), "datadir")

probeid(f) = parse(Int, split(f, '_')[2])

"""
Probe id => `surface_channel_index`, from the cached Visual Coding table. The SDK's
`get_probes()` drops this column, so read the CSV. Visual Behavior probes are absent from
it, which leaves their `surf_min` missing and disables the depth cut for that cohort.
"""
function probedepths()
    raw, hdr = readdlm(joinpath(CACHE, "Ecephys", "probes.csv"), ','; header = true)
    cols = vec(hdr)
    id, surf = findfirst(==("id"), cols), findfirst(==("surface_channel_index"), cols)
    return Dict(Int(raw[k, id]) => Int(raw[k, surf]) for k in axes(raw, 1))
end

"""
Shallowest probe, median running speed and whether VISp has LFP for one session directory,
or `nothing` if it holds no probes or no running trace.
"""
function sessionstats(dir, depths)
    files = filter(f -> startswith(f, "probe_") && endswith(f, ".tsv") && !endswith(f, ".empty.tsv"),
                   readdir(dir))
    run = joinpath(dir, "runspeed.tsv")
    (isempty(files) || !isfile(run)) && return nothing
    d = filter(!ismissing, [get(depths, probeid(f), missing) for f in files])
    return (; n_probes = length(files),
            has_visp = any(endswith("_VISp.tsv"), files),
            surf_min = isempty(d) ? missing : minimum(d),
            run_med = median(abs.(parent(loadtimeseries(run)))))
end

"""
Limits of Tukey's rule for `xs`, from the default quantiles of Statistics.jl (type 7).
Unbounded if every value is missing.
"""
function fences(xs)
    xs = collect(skipmissing(xs))
    isempty(xs) && return (-Inf, Inf)
    q1, q3 = quantile(xs, [0.25, 0.75])
    return (q1 - WHISKER * (q3 - q1), q3 + WHISKER * (q3 - q1))
end
isoutlier(x, (lo, hi)) = !ismissing(x) && !(lo ≤ x ≤ hi)

# * Nearest value either side of a limit: a session close to one deserves a second look
function margin(xs, cut)
    xs = collect(skipmissing(xs))
    below, above = filter(<(cut), xs), filter(≥(cut), xs)
    return (isempty(below) ? missing : maximum(below),
            isempty(above) ? missing : minimum(above))
end

let
    depths = probedepths()
    cohorts = filter(readdir(datadir(); join = true)) do d
        isdir(d) && basename(d) != "session_tables"
    end
    sessions = [(basename(c), s)
                for c in cohorts for s in readdir(c; join = true) if isdir(s)]
    @info "Scanning $(length(sessions)) session directories in $(length(cohorts)) cohorts"

    rows = map(Chart(LogLogger(), Threaded()), sessions) do (cohort, dir)
        stats = try
            sessionstats(dir, depths)
        catch e
            @warn "Could not read $dir" exception = e
            nothing
        end
        isnothing(stats) && return nothing
        return (; cohort, session = parse(Int, basename(dir)), stats...)
    end

    qc = DataFrame(filter(!isnothing, rows))
    qc = transform(groupby(qc, :cohort)) do g
        depth, speed = fences(g.surf_min[g.has_visp]), fences(g.run_med[g.has_visp])
        fails_depth = g.has_visp .& isoutlier.(g.surf_min, Ref(depth))
        fails_speed = g.has_visp .& isoutlier.(g.run_med, Ref(speed))
        return DataFrame(; fails_depth, fails_speed,
                         exclude = .!g.has_visp .| fails_depth .| fails_speed,
                         depth_lo = first(depth), depth_hi = last(depth),
                         speed_lo = first(speed), speed_hi = last(speed))
    end
    sort!(qc, [:cohort, :surf_min])

    # * Not session_tables/, which retrieve_data.jl scans for cohorts to download
    write(datadir("qc.json"), JSON.json(qc; allownan = true))
    # * The same table as CSV, limits included, for the pSFA notebooks and the manuscript's DATAMAP.md
    writedlm(datadir("qc.csv"), vcat(permutedims(names(qc)), coalesce.(Matrix(qc), "")), ',')

    for g in groupby(qc, :cohort)
        nodepth = count(ismissing, g.surf_min)
        @info "$(first(g.cohort)): $(sum(g.exclude))/$(nrow(g)) excluded " *
              "($(count(!, g.has_visp)) no VISp LFP, $(sum(g.fails_depth)) depth, " *
              "$(sum(g.fails_speed)) speed)" *
              (nodepth > 0 ? "; $nodepth without surface_channel_index" : "")
        for r in eachrow(g[g.exclude, :])
            why = !r.has_visp ? "no VISp LFP" :
                  r.fails_depth && r.fails_speed ? "depth+speed" :
                  r.fails_depth ? "depth" : "speed"
            @info "  $(r.session): surf_min=$(r.surf_min) " *
                  "run_med=$(round(r.run_med, digits = 2)) [$why]"
        end
        v = g[g.has_visp, :]
        for (name, col, cut) in (("minimum depth", v.surf_min, first(v.depth_lo)),
                                 ("maximum speed", v.run_med, first(v.speed_hi)))
            lo, hi = margin(col, cut)
            @info "  $name $(round(cut, digits = 2)) sits between $lo and $hi"
        end
    end
    @info "Wrote $(datadir("qc.json")) and qc.csv ($(nrow(qc)) sessions)"
end

# Read back as:
# qc = DataFrame(JSON.parse(read(DrWatson.datadir("qc.json"), String)))
# or, without Julia, the same table in data/qc.csv
