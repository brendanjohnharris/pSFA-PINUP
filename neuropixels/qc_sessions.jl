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

# * Both cuts are absolute rather than cohort-relative, so they transfer between cohorts
# * unchanged and can return "nothing is wrong here" where that is the right answer.
# * Neuropixels sites are 10 μm apart in depth, so surface_channel_index reads directly as
# * insertion depth: 200 channels is 2 mm, which for these penetrations is barely past
# * cortex. A median speed over 30 cm/s means the animal ran for most of the epoch.
const DEPTH_CUT = 200
const SPEED_CUT = 30.0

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
Shallowest probe and median running speed for one session directory, or `nothing` if it
holds no probes or no running trace.
"""
function sessionstats(dir, depths)
    files = filter(f -> startswith(f, "probe_") && endswith(f, ".tsv") && !endswith(f, ".empty.tsv"),
                   readdir(dir))
    run = joinpath(dir, "runspeed.tsv")
    (isempty(files) || !isfile(run)) && return nothing
    d = filter(!ismissing, [get(depths, probeid(f), missing) for f in files])
    return (; n_probes = length(files),
            surf_min = isempty(d) ? missing : minimum(d),
            run_med = median(abs.(parent(loadtimeseries(run)))))
end

# * Nearest value either side of a cut; the thresholds are only defensible while they sit
# * in a gap, so report the margin rather than asserting it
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
    qc.fails_depth = coalesce.(qc.surf_min .< DEPTH_CUT, false)
    qc.fails_speed = qc.run_med .> SPEED_CUT
    qc.exclude = qc.fails_depth .| qc.fails_speed
    sort!(qc, [:cohort, :surf_min])
    qc.depth_cut = fill(DEPTH_CUT, nrow(qc))
    qc.speed_cut = fill(SPEED_CUT, nrow(qc))

    # * Not session_tables/, which retrieve_data.jl scans for cohorts to download
    write(datadir("qc.json"), JSON.json(qc; allownan = true))
    # * The same table as CSV, cuts included, for the pSFA notebooks and the manuscript's DATAMAP.md
    writedlm(datadir("qc.csv"), vcat(permutedims(names(qc)), coalesce.(Matrix(qc), "")), ',')

    for g in groupby(qc, :cohort)
        nodepth = count(ismissing, g.surf_min)
        @info "$(first(g.cohort)): $(sum(g.exclude))/$(nrow(g)) excluded " *
              "($(sum(g.fails_depth)) depth, $(sum(g.fails_speed)) speed)" *
              (nodepth > 0 ? "; $nodepth without surface_channel_index" : "")
        for r in eachrow(g[g.exclude, :])
            why = r.fails_depth && r.fails_speed ? "depth+speed" :
                  r.fails_depth ? "depth" : "speed"
            @info "  $(r.session): surf_min=$(r.surf_min) " *
                  "run_med=$(round(r.run_med, digits = 2)) [$why]"
        end
        for (name, col, cut) in
            (("depth", g.surf_min, DEPTH_CUT), ("speed", g.run_med, SPEED_CUT))
            lo, hi = margin(col, cut)
            @info "  $name cut $cut sits between $lo and $hi"
        end
    end
    @info "Wrote $(datadir("qc.json")) and qc.csv ($(nrow(qc)) sessions)"
end

# Read back as:
# qc = DataFrame(JSON.parse(read(DrWatson.datadir("qc.json"), String)))
# or, without Julia, the same table in data/qc.csv
