module Rho3PeakStressSupport

using CSV
using DataFrames
using LinearAlgebra
using Statistics

include(joinpath(@__DIR__, "..", "uniform_chain_transition_curve",
    "run_transition_curve.jl"))
include(joinpath(FORWARD_DIR, "config", "rho3_size_scaling.jl"))

const DELTA_BANDS = (
    (name="low_delta", lower=0.001, upper=0.008, max_spacing=2.5e-5),
    (name="bridge", lower=0.008, upper=0.012, max_spacing=5e-5),
    (name="mid_peak", lower=0.012, upper=0.022, max_spacing=5e-5),
    (name="high_peak", lower=0.022, upper=0.035, max_spacing=5e-5),
)
const MAX_PEAKS_PER_BAND = 5
const REFERENCE_DELTA_SPACING = 1e-5
const INITIAL_MU_SPACING = 2.5e-5
const CONFIRM_MU_SPACING = 1.25e-5

function delta_frontier_count(lower::Real, upper::Real, max_spacing::Real)
    isfinite(lower) && lower > 0 ||
        throw(ArgumentError("lower Delta must be finite and positive"))
    isfinite(upper) && upper > lower ||
        throw(ArgumentError("upper Delta must be finite and greater than lower Delta"))
    isfinite(max_spacing) && max_spacing > 0 ||
        throw(ArgumentError("maximum Delta spacing must be finite and positive"))
    intervals = (upper - lower) / max_spacing
    nearest_integer = round(intervals)
    if isapprox(intervals, nearest_integer; rtol=1e-12, atol=1e-12)
        return Int(nearest_integer) + 1
    end
    return ceil(Int, intervals) + 1
end

function task_context()
    N = parse(Int, get(ENV, "FDS_SYSTEM_SIZE", "0"))
    N in (1250, 1500) ||
        error("FDS_SYSTEM_SIZE must be 1250 or 1500")
    campaign_value = get(ENV, "FDS_CAMPAIGN_ROOT", "")
    isempty(campaign_value) && error("FDS_CAMPAIGN_ROOT must be set")
    campaign_root = abspath(campaign_value)
    isdir(campaign_root) ||
        error("FDS_CAMPAIGN_ROOT must name an existing campaign directory")
    return N, campaign_root
end

function stress_config(N, campaign_root, output_root, run_name,
                       lower, upper, delta_count;
                       reference_stride=0, mu_spacing=nothing)
    settings = rho3_size_scaling_config(N)
    cfg = make_config(output_root, N)
    merge!(cfg, Dict{Symbol,Any}(
        :run_name => run_name,
        :output_root => joinpath(output_root, "runs"),
        :run_root_pointer_file => joinpath(output_root, "latest_run_root.txt"),
        :global_stop_file => joinpath(campaign_root, "STOP_REQUESTED"),
        :N => N,
        :rho => 3.0,
        :t1_fixed => 1.0,
        :t2_fixed => 3.0,
        :Delta => Float64(lower),
        :Delta_min => Float64(lower),
        :Delta_max => Float64(upper),
        :Delta_start => Float64(lower),
        :Delta_seed_count => Int(delta_count),
        :Delta_spacing_mode => :linear,
        :kappa_mode => :two_delta_over_N,
        :skip_mu0_localizer => true,
        :seed_window_factor => 2.0,
        :seed_min_window => 1e-5,
        :seed_points_per_window => settings[:seed_points_per_window],
        :reference_stride => Int(reference_stride),
        :reference_u_baseline_points => 101,
        :reference_mu_spacing_max => mu_spacing,
        :n_eval_workers => min(settings[:workers], Threads.nthreads()),
        :max_points_per_slice => 500_000,
        :max_total_points => 200_000_000,
        :onset_probe_budget => 0,
        :quiet_scan_logs => true,
    ))
    FDS.validate_config(cfg)
    return cfg
end

function execute_search(cfg, label)
    result = run_with_progress(cfg, label)
    result.status == "completed" ||
        error("$label did not complete: status=$(result.status)")
    return result
end

function peak_candidates(curve::DataFrame;
                         max_peaks_per_band=MAX_PEAKS_PER_BAND)
    required = (:N, :band, :Delta, :transitions)
    all(column -> column in propertynames(curve), required) ||
        throw(ArgumentError("fine-Delta curve is missing required columns"))
    candidates = NamedTuple[]
    overall_peak = maximum(Int.(curve.transitions))

    for band in unique(String.(curve.band))
        rows = sort(filter(row -> String(row.band) == band, curve), :Delta)
        deltas = Float64.(rows.Delta)
        counts = Int.(rows.transitions)
        local_peaks = NamedTuple[]
        index = 1
        while index <= length(counts)
            last_index = index
            while last_index < length(counts) &&
                  counts[last_index + 1] == counts[index]
                last_index += 1
            end
            count = counts[index]
            left_count = index > 1 ? counts[index - 1] : typemin(Int)
            right_count = last_index < length(counts) ?
                counts[last_index + 1] : typemin(Int)
            is_local_peak = count > 0 &&
                count >= left_count && count >= right_count &&
                (count > left_count || count > right_count)
            if is_local_peak
                center_index = cld(index + last_index, 2)
                left_flank = index > 1 ? left_count : count
                right_flank = last_index < length(counts) ?
                    right_count : count
                prominence = max(0, count - max(left_flank, right_flank))
                push!(local_peaks, (
                    first_index=index,
                    last_index=last_index,
                    center_index=center_index,
                    count=count,
                    prominence=prominence,
                    center_delta=deltas[center_index],
                ))
            end
            index = last_index + 1
        end

        if isempty(local_peaks) && maximum(counts) > 0
            first_peak = findfirst(==(maximum(counts)), counts)
            last_peak = findlast(==(maximum(counts)), counts)
            center_index = cld(first_peak + last_peak, 2)
            push!(local_peaks, (
                first_index=first_peak,
                last_index=last_peak,
                center_index=center_index,
                count=counts[center_index],
                prominence=counts[center_index],
                center_delta=deltas[center_index],
            ))
        end
        sort!(local_peaks; by=peak ->
            (-peak.count, -peak.prominence, peak.center_delta))

        for (rank, peak) in enumerate(local_peaks[1:min(
                max_peaks_per_band, length(local_peaks))])
            center_index = peak.center_index
            left_index = if center_index == 1
                1
            else
                center_index - 1
            end
            right_index = if center_index == length(deltas)
                length(deltas)
            else
                center_index + 1
            end
            if left_index == right_index
                throw(ArgumentError("Cannot bracket peak in band $band"))
            end
            push!(candidates, (
                N=Int(first(rows.N)),
                band=band,
                peak_rank=rank,
                peak_count=peak.count,
                peak_delta=peak.center_delta,
                plateau_delta_min=deltas[peak.first_index],
                plateau_delta_max=deltas[peak.last_index],
                delta_min=deltas[left_index],
                delta_max=deltas[right_index],
                is_global_peak=peak.count == overall_peak,
            ))
        end
    end
    return DataFrame(candidates)
end

function reference_plan(curve::DataFrame)
    candidates = peak_candidates(curve)
    isempty(candidates) &&
        error("No positive local peaks found in the fine-Delta scan")
    candidates.delta_frontiers = [
        delta_frontier_count(row.delta_min, row.delta_max,
            REFERENCE_DELTA_SPACING)
        for row in eachrow(candidates)
    ]
    candidates.initial_mu_spacing = fill(INITIAL_MU_SPACING, nrow(candidates))
    candidates.confirm_mu_spacing = fill(CONFIRM_MU_SPACING, nrow(candidates))
    return candidates
end

end
