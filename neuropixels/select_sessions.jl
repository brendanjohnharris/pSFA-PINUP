#! /bin/bash
#=
exec julia +1.12 -t 1 --color=yes "${BASH_SOURCE[0]}" "$@"
=#
using DrWatson
@quickactivate "neuropixels"
using Preferences
using DataFrames, Statistics, JSON
import DataFrames.groupby
import AllenNeuropixelsBase as AN

@info "Loading session data from $(AN.datadir)"
targets = ["VISp"]
# targets = []


# * No eye tracking (NWB has no 'eye_tracking'), so no pupil signal to compare LFP against
noeyetracking = [715093703, 719161530, 721123822, 768515987, 840012044]
# * Every probe has has_lfp_data == false
nolfp = [839557629]
blacklist = vcat(noeyetracking, nolfp)

nonan = x -> sum(.!isnan.(x)) ./ length(x)

probetarget(X) = [(x == X) ? x : nothing for x in targets]

function has_target_location(x, y)
    isempty(targets) && return 1.0   # no targets => don't filter by location
    idxs = [!ismissing(yi) && yi ∈ targets for yi in y]
    return nonan(x[idxs])
end

function has_target_lfp(x, y)
    idxs = [!ismissing(yi) && yi ∈ targets for yi in y]
    return all(x[idxs])
end

function minimum_target_units(y, targets = targets)
    isempty(targets) && return 0   # no targets => no minimum-unit constraint
    idxs = [y .== t for t in targets]
    return minimum(sum.(idxs))
end

function skipnan(x)
    return x[.!isnan.(x)]
end

let # * Visual coding


    session_table = AN.getsessiontable()
    probes = AN.getprobes()
    mkpath(datadir())
    metrics = AN.getallunitmetrics()

    function numprobes(sessionid)
        return session_table[session_table[!, :id] .== sessionid, :probe_count][1]
    end

    function target_intersections(sessionid)
        isempty(targets) && return 1.0   # no targets => don't filter by intersection
        structures = session_table[
            session_table.id .== sessionid,
            :ecephys_structure_acronyms,
        ][1]
        targetsintersected = [x ∈ structures for x in targets]
        targetsnotintersected = [x ∉ structures for x in targets]
        @debug "Targets not intersected: $(targets[targetsnotintersected])"
        return mean(targetsintersected)
    end

    function probe_has_lfp(probeid)
        return probes[probes.id .== probeid, :].has_lfp_data |> only
    end

    probes_with_lfp(probeids) = sum(probe_has_lfp.(probeids))

    session_metrics = DataFrames.combine(
        groupby(metrics, :ecephys_session_id),
        :ecephys_session_id => numprobes ∘ unique => :num_probes,
        :ecephys_session_id => target_intersections ∘ unique => :target_intersections,
        :ecephys_probe_id => (probes_with_lfp ∘ unique) => :probes_with_lfp,
        :genotype => (x -> all(isequal.(x, ("wt/wt",)))) => :is_wt,
        :dorsal_ventral_ccf_coordinate => nonan => :has_location,
        [:dorsal_ventral_ccf_coordinate, :ecephys_structure_acronym] => has_target_location => :has_target_location,
        :max_drift => median ∘ skipnan,
        :presence_ratio => median ∘ skipnan,
        :isi_violations => median ∘ skipnan,
        :d_prime => median ∘ skipnan,
        :isolation_distance => median ∘ skipnan,
        :silhouette_score => median ∘ skipnan,
        :ecephys_structure_acronym => minimum_target_units => :minimum_target_units,
        :snr => median ∘ skipnan
    )

    session_metrics = session_metrics[
        :,
        .!(names(session_metrics) .∈ [names(session_table)]) .| (names(session_metrics) .== "ecephys_session_id"),
    ]
    session_metrics = innerjoin(
        rename(session_table, :id => :ecephys_session_id),
        session_metrics, on = :ecephys_session_id,
        makeunique = true
    )
    # :max_drift_median_skipnan => ByRow(<(30)),
    # :isi_violations_median_skipnan => ByRow(<(0.1)),
    # :presence_ratio_median_skipnan => ByRow(>(0.95)),
    # :snr_median_skipnan => ByRow(>(2.0)),
    #  :probes_with_lfp => ByRow(==(length(targets))),
    #  :equipment_name => ByRow(==("NP.1")),

    mkpath(datadir("session_tables"))

    let # * Functional connectivity
        functional_connectivity = subset(
            session_metrics,
            :ecephys_session_id => ByRow(!∈(blacklist)),
            :target_intersections => ByRow(==(1)),
            :session_type => ByRow(==("functional_connectivity")),
            :has_target_location => ByRow(==(1))
        )
        write(
            datadir("session_tables", "functional_connectivity.json"),
            JSON.json(functional_connectivity; allownan = true)
        )

        @info "Functional connectivity; $(size(functional_connectivity, 1)) sessions selected."
    end
end

# Read the dataframe as:
# session_table = let d = JSON.parse(read(DrWatson.datadir("session_table.json"), String))
# DataFrame(d["columns"], Symbol.(d["colindex"]["names"]))
# end
