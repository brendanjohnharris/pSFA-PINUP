#! /bin/bash
#=
LOG="$(basename "${BASH_SOURCE[0]}" .jl).log"
julia +1.12 -t auto "${BASH_SOURCE[0]}" "$@" 2>&1 | tee "$LOG"
exit ${PIPESTATUS[0]}
=#
using DrWatson
@quickactivate "neuropixels"
using MoreMaps
using Distributed

begin # * Add workers
    nprocs() == 1 && Threads.nthreads() > 3 && addprocs(3)
    @everywhere using DrWatson
    @everywhere DrWatson.@quickactivate "neuropixels"
    @everywhere using MoreMaps
    @everywhere using Distributed
    @everywhere using Preferences
    @everywhere import AllenNeuropixelsBase as AN
    @everywhere using IntervalSets
    @everywhere using PythonCall
    @everywhere using TimeseriesBase
    @everywhere using Statistics
    @everywhere import DrWatson
    @everywhere using JSON
    @everywhere using DataFrames
    @info "Using $(nprocs()) processes"
end

# * A DataFrame saved with JSON.json: JSON.jl 1.6 wrote its fields ("columns", "colindex"), 1.13 writes
# * a plain {name: column} table. Read either, since existing metadata.json files use the former.
@everywhere readdf(d) = haskey(d, "colindex") ? DataFrame(d["columns"], Symbol.(d["colindex"]["names"])) : DataFrame(d)

# * A session is fully downloaded when every probe with LFP data has a saved tsv.
# * Returns false for missing metadata or any missing probe, so partial sessions are redone.
@everywhere function session_complete(dir)
    metafile = joinpath(dir, "metadata.json")
    isfile(metafile) || return false
    probes = try
        readdf(JSON.parse(read(metafile, String); allownan = true)["probes"])
    catch e
        @warn "Could not read metadata for $dir; treating session as incomplete" exception = (e, catch_backtrace())
        return false
    end
    lfp_ids = [id for (id, has_lfp) in zip(probes.id, probes.has_lfp_data) if has_lfp === true]
    isempty(lfp_ids) && return false
    files = readdir(dir)
    return all(lfp_ids) do probeid
        # * probe ids may parse from metadata.json as Float64 (scientific notation);
        # * the tsv filenames use integer ids, so normalise before matching
        prefix = "probe_$(round(Int, probeid))_"
        any(f -> startswith(f, prefix) && endswith(f, ".tsv"), files)
    end
end

# * Each json in session_tables/ defines one cohort; data is saved to a matching
# * subdirectory of data/ (e.g. functional_connectivity.json -> data/functional_connectivity/)
session_table_files = filter(
    endswith(".json"),
    readdir(DrWatson.datadir("session_tables"); join = true)
)

for table_file in session_table_files
    table_name = first(splitext(basename(table_file)))
    DIR = DrWatson.datadir(table_name)
    mkpath(DIR)

    session_table = readdf(JSON.parse(read(table_file, String)))
    oursessions = session_table.ecephys_session_id
    @info "Processing session table '$table_name' ($(length(oursessions)) sessions)"

    # * Will take about 10 minutes if files are already downloaded
    map(Chart(Pmap(), LogLogger(length(oursessions))), oursessions) do s
        if session_complete(joinpath(DIR, string(s)))
            @info "Session $s already complete, skipping"
            return nothing
        end
        try
            @info "Loading session $s"
            session = AN.Session(s)
            probes = AN.getprobes(session)
            epochs = AN.getepochs(session)
            probestructures = AN.getprobestructures(session)

            # * Get longest spontaneous epoch
            spont_epochs = filter(e -> e.stimulus_name == "spontaneous", epochs)
            longest_spont_epoch = findmax(spont_epochs.stop_time - spont_epochs.start_time)[2]
            epoch_times = spont_epochs[longest_spont_epoch, :].start_time ..
                spont_epochs[longest_spont_epoch, :].stop_time

            # * Abort the session if there is no eye tracking; we compare LFP to pupil
            pupil = if session isa AN.VisualBehavior.Session
                session.pyObject.eye_tracking
            else
                session.pyObject.get_pupil_data()
            end
            if PythonCall.pyis(pupil, PythonCall.pybuiltins.None)
                @warn "Session $s has no eye-tracking data; aborting session"
                return nothing
            end

            # * Save session-level data
            mkpath(joinpath(DIR, string(s)))
            JSON.json(
                joinpath(DIR, string(s), "metadata.json"),
                DrWatson.tag!(
                    Dict(
                        "session" => s, "epochs" => epochs,
                        "probes" => probes,
                        "probestructures" => probestructures
                    )
                );
                allownan = true
            )

            pupiltimes = if session isa AN.VisualBehavior.Session
                pyconvert(Vector{Float64}, pupil["timestamps"].values)
            else
                pyconvert(Vector{Float64}, pupil.index)
            end
            height = pyconvert(Vector{Float64}, pupil["pupil_height"].values)
            width = pyconvert(Vector{Float64}, pupil["pupil_width"].values)
            pupilarea = pi .* 0.25 .* height .* width
            pupilarea = Timeseries(pupilarea, pupiltimes; name = "pupilarea")
            pupilarea = pupilarea[epoch_times]
            savetimeseries(joinpath(DIR, string(s), "pupilarea.tsv"), pupilarea)

            runspeed = session.pyObject.running_speed

            if session isa AN.VisualBehavior.Session
                runtimes = pyconvert(Vector{Float64}, runspeed.timestamps)
                runspeed = pyconvert(Vector{Float64}, runspeed.speed)
            else
                runtimes = mean([runspeed.start_time, runspeed.end_time])
                runtimes = pyconvert(Vector{Float64}, runtimes)
                runspeed = pyconvert(Vector{Float64}, runspeed.velocity)
            end
            runspeed = Timeseries(runspeed, runtimes; name = "runspeed")[epoch_times]
            savetimeseries(joinpath(DIR, string(s), "runspeed.tsv"), runspeed)

            for probeid in probes.id
                structure = probestructures[probeid]
                structure = structure[findfirst(contains("VIS"), structure)]
                @info "Loading probe $probeid, $structure"
                try
                    LFP = AN.getlfp(session, probeid; times = epoch_times)
                    chan_nums, chan_labels = AN.getchannellayers(session, lookup(LFP, :Chan))
                    goodidxs = 1 .≤ chan_nums .≤ 6
                    if length(goodidxs) != size(LFP, 2) || !any(goodidxs)
                        @warn "Probe $probeid ($structure): $(count(goodidxs)) usable layer 1-6 channels for $(size(LFP, 2)) LFP channels; skipping"
                        # * An empty table marks the probe as done, so session_complete stops sending the
                        # * session back for retrieval on every run. The ".empty" keeps it out of the
                        # * notebook's area files and out of qc_sessions.jl.
                        write(joinpath(DIR, string(s), "probe_$(probeid)_$(structure).empty.tsv"),
                              "# no usable layer 1-6 channels\n𝑡\n")
                        continue
                    end
                    # * Average on plain arrays, by position, and label the result once. Relabelling the
                    # * DimArray instead (`set(LFP, Chan => labels)`, then `groupby`) depends on its lookup
                    # * order: in DimensionalData 0.30, `set` to labels that sort the other way to the
                    # * channel ids reverses the data but not the labels, and channel ids run down the
                    # * probe. That mirrored every layer once AllenNeuropixelsBase began reporting the ids
                    # * as ReverseOrdered (its DimensionalData 0.30 `sortbydepth` fix).
                    X = parent(LFP)[:, goodidxs]
                    labels = chan_labels[goodidxs]
                    layers = sort(unique(labels))

                    # * Per-layer means, then the mean over all cortical (layer 1-6) channels -- the
                    # * mean over channels, not the mean of the layer means -- as an extra column
                    # * labelled by region only (e.g. "VISp", no layer number)
                    means = hcat([mean(X[:, labels .== l], dims = 2) for l in layers]..., mean(X, dims = 2))
                    LFP = TimeseriesBase.ToolsArray(means, (dims(LFP, 1), AN.Chan(vcat(layers, structure))))

                    savetimeseries(
                        joinpath(DIR, string(s), "probe_$(probeid)_$(structure).tsv"),
                        LFP
                    )

                catch e
                    @warn "Failed to load LFP for session $s, probe $probeid" exception = (e, catch_backtrace())
                end
                LFP = []
                GC.gc()
            end
            return s
        catch e
            @warn "Failed to load session $s" exception = (e, catch_backtrace())
            return nothing
        end
    end
end
