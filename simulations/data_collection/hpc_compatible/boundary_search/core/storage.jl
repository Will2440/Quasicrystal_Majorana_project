module BoundaryStorage

using CSV, DataFrames, JLD2

export validate_storage_mode, save_slice_data, save_run_snapshot, rows_dataframe, pack_table, unpack_table

const STORAGE_SCHEMA_VERSION = 2

function validate_storage_mode(mode)
    mode in (:compact, :verbose) || error("storage_mode must be :compact or :verbose")
    return mode
end

function rows_dataframe(rows, empty_columns)
    return isempty(rows) ? DataFrame([column => Any[] for column in empty_columns]) : DataFrame(rows)
end

function pack_table(table::AbstractDataFrame)
    column_pairs = Pair{Symbol,Any}[]
    string_dictionaries = Dict{Symbol,Vector{String}}()
    for name in propertynames(table)
        column = table[!, name]
        if all(value -> ismissing(value) || value isa AbstractString, column)
            categories = unique(String[value for value in column if !ismissing(value)])
            if length(categories) * 2 < length(column)
                code_type = length(categories) <= typemax(UInt8) ? UInt8 :
                    length(categories) <= typemax(UInt16) ? UInt16 : UInt32
                category_indices = Dict(value => code_type(index) for (index, value) in enumerate(categories))
                codes = code_type[ismissing(value) ? 0 : category_indices[String(value)] for value in column]
                string_dictionaries[name] = categories
                push!(column_pairs, name => codes)
                continue
            end
        end
        push!(column_pairs, name => copy(column))
    end
    names = Tuple(first.(column_pairs))
    columns = NamedTuple{names}(Tuple(last.(column_pairs)))
    return (columns=columns, string_dictionaries=string_dictionaries)
end

function unpack_table(stored)
    stored isa AbstractDataFrame && return stored
    hasproperty(stored, :columns) && hasproperty(stored, :string_dictionaries) ||
        error("Unsupported compact JLD2 table representation")
    columns = stored.columns
    dictionaries = stored.string_dictionaries
    column_pairs = Pair{Symbol,Any}[]
    for name in propertynames(columns)
        column = getproperty(columns, name)
        if haskey(dictionaries, name)
            dictionary = dictionaries[name]
            decoded = Vector{Union{Missing,String}}(undef, length(column))
            for index in eachindex(column)
                code = Int(column[index])
                decoded[index] = code == 0 ? missing : dictionary[code]
            end
            push!(column_pairs, name => decoded)
        else
            push!(column_pairs, name => column)
        end
    end
    names = Tuple(first.(column_pairs))
    return DataFrame(NamedTuple{names}(Tuple(last.(column_pairs))))
end

function save_slice_data(directory, mode::Symbol, calc_lowest_evals::Bool,
                         observations, prediction_rows, exclusion_rows, fallback)
    validate_storage_mode(mode)
    if mode == :verbose
        CSV.write(joinpath(directory, "point_results.csv"),
            rows_dataframe(observations, [:execution_id, :u, :mu, :phase_label, :stage]))
        CSV.write(joinpath(directory, "predictions.csv"),
            rows_dataframe(prediction_rows, [:execution_id, :sweep_value, :track_id, :u, :mu]))
        CSV.write(joinpath(directory, "excluded_intervals.csv"),
            rows_dataframe([merge(row, (fallback=fallback,)) for row in exclusion_rows],
                [:execution_id, :sweep_value, :u_lo, :u_hi, :mu_lo, :mu_hi, :fallback]))
        return
    end

    points = rows_dataframe(observations, [:execution_id, :u, :mu, :phase_label, :stage])
    !calc_lowest_evals && :lowest_eigenvalues in propertynames(points) &&
        select!(points, DataFrames.Not(:lowest_eigenvalues))
    predictions = rows_dataframe(prediction_rows, [:execution_id, :sweep_value, :track_id, :u, :mu])
    exclusions = rows_dataframe([merge(row, (fallback=fallback,)) for row in exclusion_rows],
        [:execution_id, :sweep_value, :u_lo, :u_hi, :mu_lo, :mu_hi, :fallback])
    JLD2.jldopen(joinpath(directory, "slice_data.jld2"), "w"; compress=true) do file
        file["storage_schema_version"] = STORAGE_SCHEMA_VERSION
        file["point_results"] = pack_table(points)
        file["predictions"] = pack_table(predictions)
        file["excluded_intervals"] = pack_table(exclusions)
    end
end

function save_run_snapshot(path, metadata, summaries, boundaries, onset_brackets)
    tables = (
        storage_schema_version=STORAGE_SCHEMA_VERSION,
        slice_summary_table=pack_table(rows_dataframe(summaries,
            [:sequence_index, :execution_id, :sweep_value, :gap_count,
             :mu0_localizer_skipped])),
        transition_boundaries_table=pack_table(rows_dataframe(boundaries, [:sequence_index, :execution_id, :track_id, :u, :mu])),
        onset_brackets_table=pack_table(rows_dataframe(onset_brackets,
            [:sweep_parameter, :value_lo, :value_hi, :gap_count_lo, :gap_count_hi, :status]),
        ),
    )
    payload = merge(metadata, tables)
    JLD2.jldopen(path, "w"; compress=true) do file
        for (key, value) in pairs(payload)
            file[string(key)] = value
        end
    end
end

end
