module SliceSweep

using ..DynamicBandwidth
using ..SliceSearch
using ..KappaSurfaceLookup

export sweep_parameter, sweep_grid, sweep_progress, fixed_mu_critical, physical_parameters,
       kappas_for_parameters

sweep_parameter(cfg) = get(cfg, :sweep_parameter, :rho)

function kappas_for_parameters(cfg, rho::Real, delta::Real, t1::Real; surface=nothing)
    mode = get(cfg, :kappa_mode, :fixed)
    if mode in (:fixed, :user_defined)
        values = if haskey(cfg, :kappas)
            Float64.(collect(cfg[:kappas]))
        elseif haskey(cfg, :kappa_fixed)
            [Float64(cfg[:kappa_fixed])]
        else
            error("kappa_mode=:fixed requires :kappa_fixed or the legacy :kappas key")
        end
        length(values) == 1 && all(value -> isfinite(value) && value >= 0, values) ||
            error("fixed kappa must be exactly one finite nonnegative value")
        return values
    elseif mode in (:two_delta_over_N, :delta_over_L)
        length_sites = cfg[:N]
        length_sites isa Integer && length_sites > 0 ||
            error("N must be a positive integer for kappa_mode=:two_delta_over_N")
        isfinite(delta) && delta >= 0 ||
            error("Delta must be finite and nonnegative for kappa_mode=:two_delta_over_N")
        return [2 * Float64(delta) / length_sites]
    elseif mode == :two_delta_over_reference_N
        reference_length = get(cfg, :kappa_reference_N, nothing)
        reference_length isa Integer && reference_length > 0 ||
            error("kappa_mode=:two_delta_over_reference_N requires a positive integer :kappa_reference_N")
        isfinite(delta) && delta >= 0 ||
            error("Delta must be finite and nonnegative for kappa_mode=:two_delta_over_reference_N")
        return [2 * Float64(delta) / reference_length]
    elseif mode == :mu0_surface
        surface isa KappaSurface ||
            error("kappa_mode=:mu0_surface requires a loaded kappa surface")
        isfinite(rho) && rho > 0 || error("rho must be finite and positive for kappa_mode=:mu0_surface")
        isfinite(delta) && delta > 0 || error("Delta must be finite and positive for kappa_mode=:mu0_surface")
        isfinite(t1) && t1 > 0 || error("t1 must be finite and positive for kappa_mode=:mu0_surface")
        surface.N == cfg[:N] ||
            error("Kappa surface N=$(surface.N) does not match configured N=$(cfg[:N])")
        calibrated_delta = Float64(delta) / Float64(t1) * surface.t1
        kappa = estimate(surface, Float64(rho), calibrated_delta) *
            Float64(t1) / surface.t1
        isfinite(kappa) && kappa > 0 ||
            error("mu=0 kappa surface returned an invalid estimate")
        return [kappa]
    end
    error("Unknown kappa_mode: $mode (expected :fixed, :two_delta_over_N, or :mu0_surface)")
end

function sweep_grid(cfg)
    parameter = sweep_parameter(cfg)
    if parameter == :rho
        return SliceSearch.build_rho_grid(cfg[:rho_start], cfg[:rho_max],
            cfg[:n_rho_slices], cfg[:rho_spacing_mode];
            concentration=get(cfg, :rho_log_concentration, 4.0))
    elseif parameter == :Delta
        return SliceSearch.build_delta_grid(cfg[:Delta_start], cfg[:Delta_max],
            cfg[:n_Delta_slices], cfg[:Delta_spacing_mode];
            concentration=get(cfg, :Delta_exponential_concentration, 4.0))
    end
    error("Unknown sweep_parameter: $parameter (expected :rho or :Delta)")
end

function sweep_progress(value::Real, cfg)
    parameter = sweep_parameter(cfg)
    start = Float64(cfg[parameter == :rho ? :rho_start : :Delta_start])
    stop = Float64(cfg[parameter == :rho ? :rho_max : :Delta_max])
    start == stop && return 0.0
    return clamp((Float64(value) - start) / (stop - start), 0.0, 1.0)
end

function fixed_mu_critical(cfg, gamma::Real)
    sweep_parameter(cfg) == :Delta || return nothing
    t1, t2 = Float64(cfg[:t1_fixed]), Float64(cfg[:t2_fixed])
    isfinite(t1) && isfinite(t2) && t1 > 0 && t2 > 0 ||
        error("t1_fixed and t2_fixed must be finite and positive for a Delta sweep")
    return DynamicBandwidth.mu_critical_estimate(Float64(gamma), t1, t2)
end

function physical_parameters(value::Real, cfg, gamma::Real, fixed_critical=nothing)
    if sweep_parameter(cfg) == :rho
        rho = Float64(value)
        t1, t2 = DynamicBandwidth.tpair_from_rho(rho;
            sweep_mode=cfg[:sweep_mode], t1_fixed=Float64(cfg[:t1_fixed]),
            t2_fixed=Float64(cfg[:t2_fixed]))
        Delta = Float64(cfg[:Delta])
        mu_critical = DynamicBandwidth.mu_critical_estimate(Float64(gamma), t1, t2)
    elseif sweep_parameter(cfg) == :Delta
        t1, t2 = Float64(cfg[:t1_fixed]), Float64(cfg[:t2_fixed])
        rho, Delta = t2 / t1, Float64(value)
        mu_critical = isnothing(fixed_critical) ? fixed_mu_critical(cfg, gamma) : fixed_critical
    else
        error("Unknown sweep_parameter: $(sweep_parameter(cfg))")
    end
    return (rho=rho, Delta=Delta, t1=t1, t2=t2, mu_critical=Float64(mu_critical))
end

end