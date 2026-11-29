# ─────────────────────────────────────────────────────────────────────────────
# The scalar tracking loops: configuration, per-satellite state, and the
# per-integration `step_loop!`, called by Tracking and by a hardware correlator's loop:
#
#     step_loop!(tracking_loop, state, post_correlation_state, nco_history, application_sample_index)
#         -> (state, carrier_doppler, code_doppler)
#
# `nco_history` answers `calc_mean_nco_command(nco_history, a, b)` (a `ConstantNCOCommand` in software, the
# channel's `NCOTimeline` in hardware); `application_sample_index` is the device sample the
# batch's command takes effect at, `nothing` for each integration's end.
# ─────────────────────────────────────────────────────────────────────────────

# ── The conventional PLL/DLL ─────────────────────────────────────────────────

"""
Shared per-satellite state of [`ScalarTrackingLoop`](@ref) and
[`DelayCompensatedTrackingLoop`](@ref): reference Dopplers, loop
filters, their [`LoopBandwidths`](@ref), the key of the driver signal whose integrations
close the loops (see [`step_loop!`](@ref)), and the
[`CarrierLoopStaging`](@ref). `last_prompt_span` is where the last driver integration lies
on the integrations' grid (none initially), which times the FLL measurement between
successive prompts.
"""
struct ScalarLoopState{CA<:AbstractLoopFilter,CO<:AbstractLoopFilter}
    initial_carrier_doppler::typeof(1.0Hz)
    initial_code_doppler::typeof(1.0Hz)
    carrier_loop_filter::CA
    code_loop_filter::CO
    bandwidths::LoopBandwidths
    last_prompt_span::IntegrationSpan
    driver_key::UInt64
    staging::CarrierLoopStaging
end

function ScalarLoopState(
    loop_state::ScalarLoopState{CA,CO};
    carrier_loop_filter::Maybe{CA} = nothing,
    code_loop_filter::Maybe{CO} = nothing,
    bandwidths::Maybe{LoopBandwidths} = nothing,
    staging::Maybe{CarrierLoopStaging} = nothing,
    last_prompt_span::Maybe{IntegrationSpan} = nothing,
) where {CA<:AbstractLoopFilter,CO<:AbstractLoopFilter}
    ScalarLoopState{CA,CO}(
        loop_state.initial_carrier_doppler,
        loop_state.initial_code_doppler,
        isnothing(carrier_loop_filter) ? loop_state.carrier_loop_filter :
        carrier_loop_filter,
        isnothing(code_loop_filter) ? loop_state.code_loop_filter :
        code_loop_filter,
        isnothing(bandwidths) ? loop_state.bandwidths : bandwidths,
        something(last_prompt_span, loop_state.last_prompt_span),
        loop_state.driver_key,
        isnothing(staging) ? loop_state.staging : staging,
    )
end

# The key a scalar loop's state records its driver by: the signal's id as an
# integer, so the state stays a plain bits value of one type whatever the driver,
# and a host can keep the states of satellites with different drivers in one
# vector.
@inline _signal_key(signal::AbstractGNSSSignal) = UInt64(objectid(get_signal_id(signal)))

"""
$(SIGNATURES)

Conventional PLL and DLL loop. Configuration only; per-satellite
state is a [`ScalarLoopState`](@ref) from [`init_loop_state`](@ref).

`CA` and `CO` are the carrier and code loop filter types. The bandwidths (the PLL's
wide and narrow, the FLL path's and the DLL's; see [`CarrierLoopStage`](@ref))
default to `nothing`, **auto**: sized per satellite from its driver signal via
[`default_wide_carrier_loop_bandwidth`](@ref),
[`default_narrow_carrier_loop_bandwidth`](@ref),
[`default_fll_assist_loop_bandwidth`](@ref) and
[`default_code_loop_bandwidth`](@ref). Each is capped against the integration's
integration time at filter time (see [`LoopBandwidths`](@ref)), so longer
integration needs no re-tuning. Each is a loop noise bandwidth `B_n` (Kaplan & Hegarty), one-sided.

By default an FLL assists the PLL during pull-in (`ThirdOrderAssistedBilinearLF`; see
[`CarrierLoopStage`](@ref)). `ScalarTrackingLoop(ThirdOrderBilinearLF)` drops the FLL
and pulls in at the wide PLL.
"""
struct ScalarTrackingLoop{CA<:AbstractLoopFilter,CO<:AbstractLoopFilter} <:
       AbstractTrackingLoop
    bandwidths::_LoopBandwidthConfiguration
end

function ScalarTrackingLoop(
    ::Type{CA} = ThirdOrderAssistedBilinearLF,
    ::Type{CO} = SecondOrderBilinearLF;
    kwargs...,
) where {CA<:AbstractLoopFilter,CO<:AbstractLoopFilter}
    ScalarTrackingLoop{CA,CO}(_LoopBandwidthConfiguration(; kwargs...))
end

# Copy with the given (non-`nothing`) bandwidths replaced.
ScalarTrackingLoop(tracking_loop::ScalarTrackingLoop{CA,CO}; kwargs...) where {CA,CO} =
    ScalarTrackingLoop{CA,CO}(_LoopBandwidthConfiguration(tracking_loop.bandwidths; kwargs...))

"""
    init_loop_state(tracking_loop, driver_signal, carrier_doppler, code_doppler)

Per-satellite loop state for a satellite driven by `driver_signal`, starting
at the given Dopplers; auto bandwidths are resolved here from `driver_signal`. The
state records the driver by its signal id, so [`step_loop!`](@ref) tells its integrations
from the satellite's other signals', and starts the [`CarrierLoopStage`](@ref) staging. A
satellite's signals must therefore have distinct ids: two signals of the driver's id would
both close the loop.
Must be **pure**, its state type set by the tracking loop's type alone: hosts also call
it for template states, and keep the states of satellites with
different drivers together.
"""
function init_loop_state(
    tracking_loop::ScalarTrackingLoop{CA,CO},
    driver_signal::AbstractGNSSSignal,
    carrier_doppler,
    code_doppler,
) where {CA<:AbstractLoopFilter,CO<:AbstractLoopFilter}
    _init_scalar_loop_state(tracking_loop, driver_signal, carrier_doppler, code_doppler,
        reinit(CA), reinit(CO), LoopBandwidths(driver_signal))
end

# Whether the integration belongs to the signal the scalar state was initialised with.
@inline _is_driver_integration(loop_state, post_correlation_state::PostCorrelationState) = _is_driven_by(loop_state, post_correlation_state.signal)

# Whether the scalar state's satellite is driven by `signal`.
@inline _is_driven_by(loop_state, signal::AbstractGNSSSignal) =
    _signal_key(signal) == loop_state.driver_key

# A passenger integration through a loop it does not close: the state unchanged and the
# command in force where this integration's command would take effect.
@inline function _step_passenger(loop_state, post_correlation_state::PostCorrelationState, nco_history, application_sample_index::Union{Nothing,Integer})
    (; carrier_doppler, code_doppler) =
        get_nco_command(nco_history, something(application_sample_index, post_correlation_state.last_end_sample_index))
    loop_state, carrier_doppler, code_doppler
end

# The mean NCO command the replica ran on over the integration.
@inline _replica_command(post_correlation_state::PostCorrelationState, nco_history) =
    calc_mean_nco_command(nco_history, _integration_start(post_correlation_state), post_correlation_state.last_end_sample_index)

# An integration's discriminators under `replica_command`, the mean NCO command the replica
# ran on (`replica_carrier_doppler`, `replica_code_doppler`), with its coherent integration time and
# centre sample: `carrier_phase_error` (cycles), `carrier_frequency_error` (Hz, formed only
# if `form_fll`, else zero) and the DLL's `code_phase_error` (chips), normalised with the
# replica's code Doppler.
# The FLL reads the rotation since the prompt of the integration `previous_span` (none: no
# previous prompt) over the time between the two centres, which spans any gap before the
# integration.
@inline function _measure_discriminators(post_correlation_state::PostCorrelationState, replica_command::NCOCommand, previous_span::IntegrationSpan; form_fll::Bool)
    (; carrier_doppler, code_doppler) = replica_command
    filtered_correlator_bank = post_correlation_state.last_filtered_correlator_bank
    polarity = post_correlation_state.last_carrier_phase_polarity
    center = _integration_center(post_correlation_state)
    carrier_frequency_error =
        form_fll ?
        fll_disc(
            filtered_correlator_bank,
            post_correlation_state.previous_filtered_prompt,
            _prompt_interval(post_correlation_state, previous_span);
            polarity,
        ) : 0.0Hz
    (;
        coherent_integration_time = get_last_coherent_integration_time(post_correlation_state),
        center,
        replica_carrier_doppler = carrier_doppler,
        replica_code_doppler = code_doppler,
        carrier_phase_error = pll_disc(filtered_correlator_bank; polarity),
        carrier_frequency_error,
        code_phase_error = dll_disc(
            post_correlation_state.signal,
            filtered_correlator_bank,
            code_doppler,
            post_correlation_state.sampling_frequency,
        ),
    )
end

# The time between the centre of the integration `previous_span` and this one's; the
# coherent integration time without a previous integration.
@inline _prompt_interval(post_correlation_state::PostCorrelationState, previous_span::IntegrationSpan) =
    _has_span(previous_span) ?
    uconvert(s, _samples_since_center(previous_span, _integration_span(post_correlation_state)) / post_correlation_state.sampling_frequency) :
    get_last_coherent_integration_time(post_correlation_state)

# The scalar carrier filter's bandwidth for an integration of `coherent_integration_time`: the
# stage's PLL bandwidth, paired with the FLL path's for an FLL-assisted filter.
# Capped against the time the integration actually integrated, not the intended length:
# integrations stepped after a sync found mid-batch, and the truncated first post-sync
# integration, are short.
@inline function _carrier_loop_bandwidth(loop_state, coherent_integration_time)
    pll = calc_effective_carrier_loop_bandwidth(
        loop_state.staging.stage == NARROW_PLL ? loop_state.bandwidths.narrow_carrier :
        loop_state.bandwidths.wide_carrier,
        coherent_integration_time,
    )
    is_assisted(loop_state.carrier_loop_filter) || return pll
    pll, calc_effective_fll_assist_loop_bandwidth(loop_state.bandwidths.fll_assist, coherent_integration_time)
end

# One integration through a scalar loop (see `step_loop!`).
@inline function _step_scalar_loop(tracking_loop, loop_state, post_correlation_state::PostCorrelationState, nco_history, application_sample_index::Union{Nothing,Integer})
    form_fll = loop_state.staging.stage == FLL_ASSISTED_PLL
    discriminators = _measure_discriminators(
        post_correlation_state,
        _replica_command(post_correlation_state, nco_history),
        loop_state.last_prompt_span;
        form_fll,
    )
    if tracking_loop isa DelayCompensatedTrackingLoop && tracking_loop.compensate_delay
        discriminators = _compensate_delay(discriminators, loop_state, post_correlation_state, nco_history, application_sample_index; form_fll)
    end
    coherent_integration_time = discriminators.coherent_integration_time
    code_loop_bandwidth =
        calc_effective_code_loop_bandwidth(loop_state.bandwidths.code, coherent_integration_time)
    # An FLL-assisted filter takes both discriminators, any other the phase
    # discriminator alone.
    carrier_frequency_correction, carrier_loop_filter = filter_loop(
        loop_state.carrier_loop_filter,
        is_assisted(loop_state.carrier_loop_filter) ?
        (discriminators.carrier_phase_error, discriminators.carrier_frequency_error) :
        discriminators.carrier_phase_error,
        coherent_integration_time,
        _carrier_loop_bandwidth(loop_state, coherent_integration_time),
    )
    code_frequency_correction, code_loop_filter = filter_loop(
        loop_state.code_loop_filter,
        discriminators.code_phase_error,
        coherent_integration_time,
        code_loop_bandwidth,
    )
    carrier_doppler, code_doppler = calc_carrier_aided_dopplers(
        post_correlation_state.signal,
        loop_state.initial_carrier_doppler,
        loop_state.initial_code_doppler,
        uconvert(Hz, carrier_frequency_correction),
        uconvert(Hz, code_frequency_correction),
    )
    ScalarLoopState(
        loop_state;
        carrier_loop_filter,
        code_loop_filter,
        staging = _advance_staging(loop_state.staging, post_correlation_state),
        last_prompt_span = _integration_span(post_correlation_state),
    ),
    carrier_doppler,
    code_doppler
end

# ── The delay-compensated PLL/DLL ─────────────────────────────────

"""
    DelayCompensatedTrackingLoop(CA = ThirdOrderAssistedBilinearLF, CO = SecondOrderBilinearLF;
                             wide_carrier_loop_bandwidth = nothing,
                             narrow_carrier_loop_bandwidth = nothing,
                             fll_assist_loop_bandwidth = nothing,
                             code_loop_bandwidth = nothing,
                             compensate_delay = true)

PLL and DLL loop for a replica whose NCO commands are applied with a known delay;
the hardware-correlator receiver's default.

It is the `ScalarTrackingLoop(CA, CO)` (same filters, gains,
[`CarrierLoopStage`](@ref) staging and bandwidth defaults) with its internals
referenced to the device NCO. The one different default is the wide PLL bandwidth:
the narrow one ([`default_narrow_carrier_loop_bandwidth`](@ref)), as a wider
loop tolerates less feedback delay.

 1. **Every integration is attributed to the command that ran under it.** Both
    discriminators are measured against the applied replica, so `applied command +
    FLL discriminator` is an *absolute* Doppler measurement; the DLL is
    normalised with the applied code command. The conventional loop does this too.
 2. **The correction is sized for the moment it takes effect.** The filter is fed the
    discriminators *predicted at the new command's application sample*: the phase
    error (cycles) advanced by `∫ (f̂ − w(τ)) dτ` over the commands already
    scheduled, and the frequency measurement re-based onto the command running
    there (the latter only while an FLL assists).

With zero delay step 2 is the identity and the loop *is* the conventional
loop at the same bandwidths, inheriting its noise performance.

Spilker requires a loop's computation delay to be small compared to `1/B_n` (Parkinson
& Spilker, Vol. I, ch. 7) and gives no way to compensate a longer one; the compensation
above is the package's own. Its FLL reads the commands back
to the previous prompt's centre, so a host keeps its [`NCOTimeline`](@ref) history at
least that far back (see [`advance_timeline!`](@ref)).
`compensate_delay = false` drops step 2, making it arithmetically the
`ScalarTrackingLoop(CA, CO)`: the documented **negative control**,
which fails like it at a few integrations of delay.

`ThirdOrderBilinearLF` drops the FLL. As the loop pulls in at the narrow PLL
bandwidth, it then pulls in only small initial frequency errors.
"""
struct DelayCompensatedTrackingLoop{CA<:AbstractLoopFilter,CO<:AbstractLoopFilter} <: AbstractTrackingLoop
    bandwidths::_LoopBandwidthConfiguration
    compensate_delay::Bool
end

function DelayCompensatedTrackingLoop(
    ::Type{CA} = ThirdOrderAssistedBilinearLF,
    ::Type{CO} = SecondOrderBilinearLF;
    compensate_delay::Bool = true,
    kwargs...,
) where {CA<:AbstractLoopFilter,CO<:AbstractLoopFilter}
    DelayCompensatedTrackingLoop{CA,CO}(_LoopBandwidthConfiguration(; kwargs...), compensate_delay)
end

# Copy with the given (non-`nothing`) bandwidths and `compensate_delay` replaced.
DelayCompensatedTrackingLoop(
    tracking_loop::DelayCompensatedTrackingLoop{CA,CO};
    compensate_delay::Bool = tracking_loop.compensate_delay,
    kwargs...,
) where {CA,CO} =
    DelayCompensatedTrackingLoop{CA,CO}(_LoopBandwidthConfiguration(tracking_loop.bandwidths; kwargs...), compensate_delay)

function _init_scalar_loop_state(tracking_loop, driver_signal, carrier_doppler, code_doppler,
    carrier_loop_filter, code_loop_filter, defaults::LoopBandwidths)
    ScalarLoopState(
        carrier_doppler,
        code_doppler,
        carrier_loop_filter,
        code_loop_filter,
        _resolve_bandwidths(tracking_loop.bandwidths, defaults),
        IntegrationSpan(),
        _signal_key(driver_signal),
        CarrierLoopStaging(typeof(carrier_loop_filter)),
    )
end

# Delay compensation pulls in at the narrow bandwidth: a wider loop tolerates
# less feedback delay. All other initialization is shared with the scalar loop.
function init_loop_state(
    tracking_loop::DelayCompensatedTrackingLoop{CA,CO},
    driver_signal::AbstractGNSSSignal,
    carrier_doppler,
    code_doppler,
) where {CA,CO}
    defaults = _default_loop_bandwidths(tracking_loop, driver_signal)
    _init_scalar_loop_state(tracking_loop, driver_signal, carrier_doppler, code_doppler,
        reinit(CA), reinit(CO), defaults)
end

"""
    reinit_loop_state(tracking_loop, loop_state, carrier_doppler, code_doppler)

Re-initialise `loop_state` at the given Dopplers with zeroed loop filters, keeping the
bandwidths and the carrier loop's staging (see [`CarrierLoopStage`](@ref)): a
re-initialisation is a handover, not a re-acquisition, so after a change of
integration length, say, the loop holds its stage, the phase-lock indicator reads on,
and the bandwidths are capped for the new length.
"""
reinit_loop_state(
    ::Union{ScalarTrackingLoop,DelayCompensatedTrackingLoop},
    loop_state::ScalarLoopState,
    carrier_doppler,
    code_doppler,
) =
    ScalarLoopState(
        carrier_doppler,
        code_doppler,
        reinit(loop_state.carrier_loop_filter),
        reinit(loop_state.code_loop_filter),
        loop_state.bandwidths,
        IntegrationSpan(),
        loop_state.driver_key,
        loop_state.staging,
    )

# The phase error (cycles) the integration would show `shift` samples later under the
# scheduled commands, integrated from the integration's centre with the filter's Doppler
# estimate there before this integration's update, folded as by `wrap_phase_error`. The
# filter's latest integration is the previous driver integration (or none), which this
# one follows, so its centre lies half the coherent integration time after that one's end
# (or this one's start).
@inline function _predict_application_phase_error(
    phase_error,
    polarity,
    loop_state::ScalarLoopState,
    nco_history,
    center,
    shift,
    coherent_integration_time,
    sampling_frequency,
)
    f_hat = loop_state.initial_carrier_doppler +
        predict_frequency(loop_state.carrier_loop_filter, coherent_integration_time / 2)
    scheduled_carrier_doppler = calc_mean_nco_command(nco_history, center, center + shift).carrier_doppler
    wrap_phase_error(phase_error + ustrip(NoUnits, shift * (f_hat - scheduled_carrier_doppler) / sampling_frequency); polarity)
end

"""
    step_loop!(tracking_loop::Union{ScalarTrackingLoop,DelayCompensatedTrackingLoop}, loop_state,
              post_correlation_state::PostCorrelationState, nco_history, application_sample_index)
        -> (loop_state, carrier_doppler, code_doppler)

The latest integration of `post_correlation_state` through a scalar loop at the
bandwidths of its
[`CarrierLoopStage`](@ref), capped against the coherent integration time; the DLL
is normalised with the code command the integration ran on, and the Dopplers are aided
([`calc_carrier_aided_dopplers`](@ref)). `nco_history` describes the replica commands
the integration ran on. The conventional loop ignores `application_sample_index`: the
command is assumed to act before the next integration. The delay-compensated loop takes
it as where this batch's command takes effect (`nothing`: at the integration's end); see
[`DelayCompensatedTrackingLoop`](@ref).

A host hands every integration of a satellite to `step_loop!`, the driver's and its
passengers' alike; only the driver's, recognised by its signal id, step the loop, so no
two signals of a satellite may share an id. A passenger integration leaves the
state as it is and returns the command in force at the application sample (the
integration's end under `nothing`), so applying it changes nothing.
"""
@inline step_loop!(
    tracking_loop::Union{ScalarTrackingLoop,DelayCompensatedTrackingLoop},
    loop_state::ScalarLoopState,
    post_correlation_state::PostCorrelationState,
    nco_history,
    application_sample_index::Union{Nothing,Integer},
) =
    _is_driver_integration(loop_state, post_correlation_state) ?
    _step_scalar_loop(tracking_loop, loop_state, post_correlation_state, nco_history, application_sample_index) :
    _step_passenger(loop_state, post_correlation_state, nco_history, application_sample_index)

# The delay-compensated loop's discriminators: `measured` (see `_measure_discriminators`) moved
# onto the integration the delay-free loop would see where the command takes effect, the phase
# error predicted there and the FLL reading re-based onto the command running there.
@inline function _compensate_delay(
    measured,
    loop_state::ScalarLoopState,
    post_correlation_state::PostCorrelationState,
    nco_history,
    application_sample_index::Union{Nothing,Integer};
    form_fll::Bool,
)
    # Every integration of the batch maps onto the delay-free loop's integration this far ahead.
    shift = isnothing(application_sample_index) ? 0 : application_sample_index - post_correlation_state.last_command_issue_sample_index
    shift > 0 || return measured
    (; center, coherent_integration_time, carrier_frequency_error) = measured
    previous_span = loop_state.last_prompt_span
    carrier_phase_error = _predict_application_phase_error(
        measured.carrier_phase_error,
        post_correlation_state.last_carrier_phase_polarity,
        loop_state,
        nco_history,
        center,
        shift,
        coherent_integration_time,
        post_correlation_state.sampling_frequency,
    )
    # Re-base the FLL reading from the command between the prompts' centres onto
    # the command running `shift` samples ahead.
    if form_fll
        fll_command =
            _has_span(previous_span) ? calc_mean_nco_command(nco_history, _center(previous_span), center).carrier_doppler :
            measured.replica_carrier_doppler
        application_command = calc_mean_nco_command(
            nco_history,
            _integration_start(post_correlation_state) + shift,
            post_correlation_state.last_end_sample_index + shift,
        ).carrier_doppler
        carrier_frequency_error += fll_command - application_command
    end
    (; measured..., carrier_phase_error, carrier_frequency_error)
end

"""
    get_carrier_loop_stage(loop_state) -> CarrierLoopStage

The [`CarrierLoopStage`](@ref) of a scalar loop's per-satellite state, or
of a [`VectorTrackingLoop`](@ref)'s: `VECTOR_LOOP` while the satellite is in
the vector loop, the scalar loop's stage out of it.
"""
get_carrier_loop_stage(loop_state::ScalarLoopState) =
    loop_state.staging.stage

"""
    get_loop_bandwidths(tracking_loop::Union{ScalarTrackingLoop,DelayCompensatedTrackingLoop}, signal) -> LoopBandwidths
    get_loop_bandwidths(loop_state) -> LoopBandwidths

The [`LoopBandwidths`](@ref) a scalar loop gives a satellite whose driver is `signal`:
the loop's configured bandwidths, each one left unset at the signal's default. Or those
a scalar loop's per-satellite state runs at, or a [`VectorTrackingLoop`](@ref)'s, whose
scalar loop runs at them out of the vector loop (in it, the residual PLL runs at the
vector loop's `residual_pll_loop_bandwidth`).
"""
get_loop_bandwidths(tracking_loop::Union{ScalarTrackingLoop,DelayCompensatedTrackingLoop}, signal::AbstractGNSSSignal) =
    _resolve_bandwidths(tracking_loop.bandwidths, _default_loop_bandwidths(tracking_loop, signal))
get_loop_bandwidths(loop_state::ScalarLoopState) = loop_state.bandwidths

# The bandwidths a scalar loop falls back to for those it leaves unset: the signal's
# defaults, the delay-compensated loop pulling in at the narrow PLL bandwidth.
_default_loop_bandwidths(::ScalarTrackingLoop, signal::AbstractGNSSSignal) = LoopBandwidths(signal)
_default_loop_bandwidths(::DelayCompensatedTrackingLoop, signal::AbstractGNSSSignal) =
    LoopBandwidths(signal; wide_carrier = default_narrow_carrier_loop_bandwidth(signal))

"""
    calc_carrier_doppler_pull_in_range(tracking_loop, signal, T = get_code_period(signal)) -> Hz

The largest carrier Doppler error `tracking_loop` pulls in from (Kaplan and Hegarty's
pull-in range) for a satellite driven by `signal`, whose integrations lie `T` apart, by
default one code period, the integration before bit sync. Acquisition hands a satellite
over within it, so a host sizes its Doppler search bins from it.

  - An FLL-assisted carrier filter (`is_assisted`) pulls in through the FLL. Before sync
    [`fll_disc`](@ref TrackingLoops.fll_disc) is two-quadrant, recovering the rotation
    between two prompts only within ±π/2: `1 / (4T)`, 250 Hz at 1 ms.
  - A pure PLL has no frequency discriminator and pulls in at about its wide PLL
    bandwidth `B_n`, capped against `T` as the loop caps it
    ([`calc_effective_carrier_loop_bandwidth`](@ref TrackingLoops.calc_effective_carrier_loop_bandwidth)),
    which keeps it below the prompt's first null at `1 / (2T)`: an order of magnitude
    rather than a bound.

`T` is the time between the prompts' centres, the coherent integration time for
back-to-back integrations; a host that leaves gaps between them passes the longer
interval. A [`VectorTrackingLoop`](@ref) hands a satellite over to its scalar loop, whose
range it reports.
"""
function calc_carrier_doppler_pull_in_range(
    tracking_loop::Union{ScalarTrackingLoop{CA},DelayCompensatedTrackingLoop{CA}},
    signal::AbstractGNSSSignal,
    T = get_code_period(signal),
) where {CA}
    is_assisted(CA) && return uconvert(Hz, 1 / (4 * T))
    calc_effective_carrier_loop_bandwidth(get_loop_bandwidths(tracking_loop, signal).wide_carrier, T)
end

"""
    get_phase_lock_indicator(loop_state) -> Float64

The latest phase-lock indicator of a scalar loop's per-satellite state, or of
a [`VectorTrackingLoop`](@ref)'s (in the vector loop its residual PLL's, on the prompts
it rotated; out of it the inner loop's), which the carrier-loop staging reads (see
[`CarrierLoopStage`](@ref)): `⟨I² − Q²⟩ / A²` of the driver's prompts, an estimate
of `cos 2φ` for the carrier phase error `φ` (1 in lock, 0 for a spinning phase),
averaged over 0.1 s or 25 integrations, whichever is longer. The signal power
`A² = √(2 M₂² − M₄)`, from the prompts' moments `Mₖ = ⟨|P|ᵏ⟩`, is free of noise, so
unlike `⟨I² − Q²⟩ / ⟨I² + Q²⟩` a locked loop's reading gets noisier at low C/N₀,
not lower. `NaN` until the averages span that time.

The `cos 2φ` estimate is Van Dierendonck's (Parkinson & Spilker, Vol. I, ch. 8), who
divides the narrowband difference `NBD` by the narrowband power `NBP`, noise included,
both formed on sums of `M` integrations (his eqs. 118–119); here `I² − Q²` is NBD with
`M = 1`, formed on every integration, and the noise is out of the denominator. The
threshold of 0.5 is a phase error of about 30° if constant and about 34° RMS for
Gaussian phase noise (`exp(−2σ²) = 0.5`), about twice Kaplan & Hegarty's rule of thumb
of 15° (1σ), whose 3σ is 45°. Kaplan & Hegarty's lock detector compares `|I|` with
`|Q|` instead.
"""
get_phase_lock_indicator(loop_state::ScalarLoopState) =
    loop_state.staging.lock_detector.indicator

"""
    is_phase_locked(loop_state) -> Bool

Whether the carrier loop of a scalar loop's per-satellite state, or of a
[`VectorTrackingLoop`](@ref)'s, is phase-locked, as the loop itself decides it: a
scalar loop while its [`get_phase_lock_indicator`](@ref) reads at least 0.5, the
staging's threshold (`false` while `NaN`). In the vector loop it is the residual
PLL's lock, which also asks that the C/N₀ the rotated prompts' moments read be at
most 6 dB below the loop's `min_tracking_cn0`, as on bare noise the indicator
alone reads lock now and then. Out of the vector loop, the inner loop's.
"""
is_phase_locked(loop_state::ScalarLoopState) =
    get_phase_lock_indicator(loop_state) >= _PHASE_LOCK_THRESHOLD

"""
    calc_carrier_phase_correction(loop_state, nco_history, sample_index, sampling_frequency) -> Float64

The carrier phase (cycles) the loop estimates the incoming carrier to lead the
replica by at `sample_index` (of the integrations' grid at `sampling_frequency`), with
`nco_history` describing the commands the replica ran on up to there, an [`NCOTimeline`](@ref) or
a [`ConstantNCOCommand`](@ref). The replica's carrier phase plus this is the loop's
estimate of the incoming carrier phase, the carrier-phase measurement a host
reports (RINEX `L`).

A scalar loop steers its replica onto the incoming carrier, so the replica's
phase is its estimate and this is `0.0`, as for any loop state without a method of
its own; so is a [`VectorTrackingLoop`](@ref)'s out of the vector loop. In it the navigation filter sets the carrier NCO and
the residual PLL follows the carrier the NCO leaves without steering it, so
the replica's phase alone drifts off the carrier, by whole cycles over time:
this is the residual PLL's prediction at `sample_index`, from its latest prompt on,
counting every cycle, never folded (`0.0` before its first prompt). Meant for
a sample index at or after the end of the driver's latest integration, as a host's
replica phase after its last integration is.

Like a scalar PLL's replica phase, it is ambiguous by half a cycle under the
Costas discriminator, and [`is_phase_locked`](@ref) says whether it can be
trusted. It steps where the loop does not follow the carrier continuously,
which a RINEX host flags in the loss-of-lock indicator:

  - by half a cycle when the integration's `last_carrier_phase_polarity` turns
    four-quadrant (a synced pilot) and the residual PLL finds itself half a
    cycle off the polarity's frame;
  - on a release from the vector loop, when [`get_carrier_loop_stage`](@ref)
    leaves `VECTOR_LOOP`: the correction drops to zero while the scalar loop
    pulls its replica in afresh from where the NCO left it, so the phase steps
    by the residual and may slip.

A satellite added to the vector loop keeps its phase: the residual PLL starts
at zero on the phase-locked scalar loop's replica.
"""
calc_carrier_phase_correction(
    loop_state,
    nco_history,
    sample_index,
    sampling_frequency,
) = 0.0

# ── What a loop knows of the navigation solution ───────────────────────

"""
    get_navigation_solution(tracking_loop) -> Union{PVTSolution,Nothing}

The latest navigation solution (position, velocity, time, clock bias and drift, DOP,
the satellites used with their residuals, inter-system and inter-frequency biases),
or `nothing` for the scalar loops. For [`VectorTrackingLoop`](@ref) see its method.
"""
get_navigation_solution(::AbstractTrackingLoop) = nothing

"""
    get_navigation_status(tracking_loop) -> Union{VectorTrackingStatus,Nothing}

What the latest navigation update did ([`VectorTrackingStatus`](@ref)), or `nothing` for a
loop without one.
"""
get_navigation_status(::AbstractTrackingLoop) = nothing

"""
    get_navigation_update_index(tracking_loop) -> Union{Int,Nothing}

Number of navigation updates run, or `nothing` without them. Advances with each
attempted update and its [`get_navigation_status`](@ref).
An unsuccessful positioning attempt retains the previous [`get_navigation_solution`](@ref),
so a new update index does not by itself indicate a new fix.
"""
get_navigation_update_index(::AbstractTrackingLoop) = nothing

"""
    get_navigation_elapsed_time(tracking_loop) -> Union{typeof(1.0s),Nothing}

Elapsed time of the latest navigation update, in seconds since the shared origin
of the integrations' sample grid. Returns `nothing` before the first update or for a loop
without navigation updates. This advances even when a positioning attempt fails and
the previous solution is retained. Read `get_navigation_solution(tracking_loop).time` for
the solution's absolute timestamp.
"""
get_navigation_elapsed_time(::AbstractTrackingLoop) = nothing

"""
    get_satellite_report(tracking_loop, signal, prn) -> Union{SatelliteReport,Nothing}

A [`SatelliteReport`](@ref) of satellite `prn` of `signal`, or `nothing` for the
scalar loops or a satellite never seen.
"""
get_satellite_report(::AbstractTrackingLoop, ::AbstractGNSSSignal, ::Integer) = nothing

get_decoder(::AbstractTrackingLoop, ::AbstractGNSSSignal, ::Integer) = nothing
