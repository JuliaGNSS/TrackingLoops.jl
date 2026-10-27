# The per-record vector loop: a scalar FLL-assisted PLL/DLL that a vector-tracking
# filter can take over (see `VectorPLLAndDLL`).

"""
    VectorPLLAndDLL(signals...; inner = ConventionalAssistedPLLAndDLL(),
                    filter_config = NavigationFilterConfig(), vt_update_interval = 100ms,
                    lock_cn0_threshold = 30dBHz,
                    residual_pll_loop_filter_bandwidth = default_residual_pll_loop_filter_bandwidth(),
                    max_satellites_per_signal = 16,
                    approximate_year = year(now(UTC)),
                    enable_ionospheric_correction = true,
                    enable_tropospheric_correction = true)

Vector-tracking Doppler estimator for the ranging `signals`: each a signal that carries
navigation data (`GPSL1CA()`) or a pilot + data pair `driver => decoding_signal`
(`GalileoE1C() => GalileoE1B()`; see [Pilot + data pairs](@ref)). A decoding signal
must carry data and have its driver's chip rate. No signal may be given twice.

All satellites stepped with this estimator share one navigation engine which, inside
[`step_loop`](@ref), decodes the navigation data, solves the scalar PVT, seeds the
navigation filter from its first fix and then runs one filter cycle every
`vt_update_interval`, taking satellites over and handing them back. A host needs no
vector-specific code: it builds a satellite's state with
[`init_estimator_state`](@ref) for its driver and steps it with every record of the
satellite. Read the results, keyed by the driver, with
[`navigation_solution`](@ref), [`navigation_status`](@ref) (with the filter's
`position_std` and `clock_std`), [`satellite_report`](@ref) and
[`vector_loop_members`](@ref).

The engine reads the host's bit clock and C/N₀ estimator from the records (see
[What the records must carry](@ref)); the C/N₀, read at each navigation epoch for the
lock and the measurement weights, is capped at 80 dB-Hz. A satellite is in lock when
the driver's C/N₀ is at least `lock_cn0_threshold` and the decoding signal holds its
bit sync. A record without a PRN, or of a driver not among `signals`, throws an
`ArgumentError`; any other passenger is ignored, also the decoding signal of a pair
that does not drive this satellite. Step every signal of every satellite at least
once per `vt_update_interval / 2` (see [Stepping the satellites](@ref)).

Every driver record runs `inner` until the filter takes the satellite over, and again
once it is released. In the vector loop (see [The carrier in the vector
loop](@ref vector-carrier)):

  - the navigation filter alone sets the carrier NCO, to its predicted Doppler at the
    middle of the integration the command takes effect on;
  - a residual PLL (`TrackingLoops.ResidualPLL`) follows the carrier on the prompts the
    NCO leaves, without steering it; the scalar loop, its staging included, stands
    still. [`phase_lock_indicator`](@ref) and [`phase_locked`](@ref) are the residual
    PLL's, and [`carrier_loop_stage`](@ref) reports `VECTOR_LOOP`;
  - the code filter is frozen and the filter's code correction replaces its output:
    `code_doppler = init_code_doppler + code_freq_update +
    (carrier_doppler - init_carrier_doppler) · chip_rate_to_center_frequency_ratio`;
  - the DLL output (chips) and the FLL discriminator (Hz) are accumulated for the
    filter;
  - the engine decodes the decoding signal's prompts rotated by the residual PLL's
    phase, not the host's soft bits. The host's C/N₀ estimator should read power only:
    a coherent one such as [`NWPRCN0Estimator`](@ref) reads the turning prompts as a
    small loss.

A satellite is added at its scalar loop's Doppler and released at its residual PLL's
estimate of the incoming Doppler and its rate (out of lock, at the filter's), into a
restarted staging, FLL-assisted again.

`residual_pll_loop_filter_bandwidth` is the residual PLL's noise bandwidth, capped like
the scalar PLL's ([`effective_carrier_loop_filter_bandwidth`](@ref)). Under the
default `motion_model_order = 2` the prediction does not carry the user's acceleration, so
the residual PLL follows a manoeuvre by itself: a third-order loop's error to a jerk
`j` is `j / (λ ω₀³)` cycles (`ω₀ = 1.2 B_L`), 5.4° at 10 Hz for the 2.5 m/s³ of a
0.5 g manoeuvre built up over two seconds, 43° at 5 Hz. Narrower suits a gentler
platform or `motion_model_order = 3`.

The latest cycle's commands are taken up on the next driver integration, sized for where
they take effect: at `application_sample_index`, or at the integration's end under `NO_LANDING_SAMPLE`. A
integration of any other signal returns the command in force there.

`inner` must have an FLL-assisted carrier filter, which pulls a released satellite in
again: a `ConventionalPLLAndDLL{ThirdOrderAssistedBilinearLF}` (what
[`ConventionalAssistedPLLAndDLL`](@ref) builds) or an
[`NCOReferencedPLLAndDLL`](@ref). Anything else throws an `ArgumentError`, as does a
dataless signal given alone (pair a pilot such as GPS L1C-P or Galileo E1C with its
data component). `filter_config = nothing` only ever solves the scalar PVT.

Storage is allocated for `max_satellites_per_signal` satellites per ranging signal
(a `pilot => data` pair is one) and grows only past that; a dropped satellite leaves
its storage to the next one.
"""
struct VectorPLLAndDLL{E<:AbstractDopplerEstimator,N} <: AbstractDopplerEstimator
    inner::E
    navigation::N
    # Taken on by each satellite's state at `init_estimator_state`.
    residual_pll_loop_filter_bandwidth::typeof(1.0Hz)
end

# Whether an estimator's carrier filter has an FLL path: the FLL-assisted
# conventional loop and the NCO-referenced loop.
_has_fll_path(::AbstractDopplerEstimator) = false
_has_fll_path(::ConventionalPLLAndDLL{CA}) where {CA} = _has_fll_path(CA)
_has_fll_path(::NCOReferencedPLLAndDLL) = true

"""
    SatVectorPLLAndDLL

Per-satellite state of a [`VectorPLLAndDLL`](@ref), built by
[`init_estimator_state`](@ref) and advanced by [`step_loop`](@ref). Its fields are
internal and may change in any release. Inspect it with
[`phase_lock_indicator`](@ref), [`phase_locked`](@ref) and [`carrier_loop_stage`](@ref);
[`satellite_report`](@ref) has what the navigation engine knows of the satellite.
"""
struct SatVectorPLLAndDLL{S}
    # The inner loop's state plus the interface to the vector-tracking filter:
    #
    #   - `in_vector_loop`: whether the filter controls the NCOs; while `false` the inner
    #     loop runs and nothing is accumulated.
    #   - `code_disc_sum` / `fll_disc_sum`: `(count, sum)` of the DLL output (chips) and
    #     the FLL discriminator (Hz, records with a previous prompt only) since the
    #     filter last read them.
    #   - `previous_replica_half`: `(cycles, duration)` of the replica's carrier over the
    #     second half of the driver's last record (`NaN` before the first), which the
    #     residual PLL propagates its phase by, across a hand-over too.
    #   - `code_freq_update`: the code correction from the latest cycle.
    #   - `code_freq_update_history` / `code_update_landing_lead`: the last three code
    #     corrections, newest first, and how long after the cycle epoch the newest
    #     reached the replica; the next code measurement uses them to move the mid-cycle
    #     mean discriminator to the epoch. Kept by `reset_estimator_state` (see there).
    #   - `ramp` / `residual_pll`: the filter's carrier Doppler ramp and the residual
    #     PLL, set by the first command (which adds the satellite to the vector loop)
    #     and cleared out of it (`_has_carrier_ramp`).
    #   - `slot_index`, `registration`, `cycle_id`: where the navigation engine keeps
    #     this satellite (`0` until its first record), and the latest cycle taken up.
    inner::S
    in_vector_loop::Bool
    code_disc_sum::Tuple{Int,Float64}
    fll_disc_sum::Tuple{Int,typeof(1.0Hz)}
    previous_replica_half::Tuple{Float64,typeof(1.0s)}
    code_freq_update::typeof(1.0Hz)
    code_freq_update_history::NTuple{3,typeof(1.0Hz)}
    code_update_landing_lead::typeof(1.0s)
    ramp::CarrierRamp
    residual_pll::ResidualPLL
    slot_index::Int
    registration::Int
    cycle_id::Int
end

_is_driver_record(state::SatVectorPLLAndDLL, record::LoopRecord) =
    _is_driver_record(state.inner, record)
_is_driven_by(state::SatVectorPLLAndDLL, signal::AbstractGNSSSignal) =
    _is_driven_by(state.inner, signal)

# A satellite with the vector interface empty, on the slot of `registration`. The
# replica's last half record and the residual PLL's bandwidth are not part of it and
# are kept.
SatVectorPLLAndDLL(
    inner,
    in_vector_loop::Bool,
    slot_index::Int = 0,
    registration::Int = 0,
    cycle_id::Int = -1;
    previous_replica_half::Tuple{Float64,typeof(1.0s)} = (NaN, NaN * s),
    residual_pll_loop_filter_bandwidth::typeof(1.0Hz) = default_residual_pll_loop_filter_bandwidth(),
) =
    SatVectorPLLAndDLL(
        inner,
        in_vector_loop,
        (0, 0.0),
        (0, 0.0Hz),
        previous_replica_half,
        0.0Hz,
        (0.0Hz, 0.0Hz, 0.0Hz),
        0.0s,
        CarrierRamp(),
        ResidualPLL(residual_pll_loop_filter_bandwidth),
        slot_index,
        registration,
        cycle_id,
    )

function SatVectorPLLAndDLL(
    state::SatVectorPLLAndDLL{S};
    inner::Maybe{S} = nothing,
    in_vector_loop::Maybe{Bool} = nothing,
    code_disc_sum::Maybe{Tuple{Int,Float64}} = nothing,
    fll_disc_sum::Maybe{Tuple{Int,typeof(1.0Hz)}} = nothing,
    previous_replica_half::Maybe{Tuple{Float64,typeof(1.0s)}} = nothing,
    code_freq_update::Maybe{typeof(1.0Hz)} = nothing,
    code_freq_update_history::Maybe{NTuple{3,typeof(1.0Hz)}} = nothing,
    code_update_landing_lead::Maybe{typeof(1.0s)} = nothing,
    ramp::Maybe{CarrierRamp} = nothing,
    residual_pll::Maybe{ResidualPLL} = nothing,
    slot_index::Maybe{Int} = nothing,
    registration::Maybe{Int} = nothing,
    cycle_id::Maybe{Int} = nothing,
) where {S}
    SatVectorPLLAndDLL{S}(
        isnothing(inner) ? state.inner : inner,
        isnothing(in_vector_loop) ? state.in_vector_loop : in_vector_loop,
        isnothing(code_disc_sum) ? state.code_disc_sum : code_disc_sum,
        isnothing(fll_disc_sum) ? state.fll_disc_sum : fll_disc_sum,
        isnothing(previous_replica_half) ? state.previous_replica_half :
        previous_replica_half,
        isnothing(code_freq_update) ? state.code_freq_update : code_freq_update,
        isnothing(code_freq_update_history) ? state.code_freq_update_history :
        code_freq_update_history,
        isnothing(code_update_landing_lead) ? state.code_update_landing_lead :
        code_update_landing_lead,
        isnothing(ramp) ? state.ramp : ramp,
        isnothing(residual_pll) ? state.residual_pll : residual_pll,
        isnothing(slot_index) ? state.slot_index : slot_index,
        isnothing(registration) ? state.registration : registration,
        isnothing(cycle_id) ? state.cycle_id : cycle_id,
    )
end

# The state on a fresh slot, owing the pick-up of the latest cycle.
_registered(state::SatVectorPLLAndDLL, slot_index::Int, registration::Int) =
    SatVectorPLLAndDLL(state; slot_index, registration, cycle_id = -1)

"""
    init_estimator_state(estimator::VectorPLLAndDLL, driver_signal, carrier_doppler, code_doppler)

The inner loop's state with the vector interface empty (out of the vector loop,
nothing accumulated, no commands) and the residual PLL at the estimator's
`residual_pll_loop_filter_bandwidth`. The satellite registers with the navigation
engine on its first record.
"""
init_estimator_state(
    estimator::VectorPLLAndDLL,
    driver_signal::AbstractGNSSSignal,
    carrier_doppler,
    code_doppler,
) = SatVectorPLLAndDLL(
    init_estimator_state(estimator.inner, driver_signal, carrier_doppler, code_doppler),
    false;
    residual_pll_loop_filter_bandwidth = estimator.residual_pll_loop_filter_bandwidth,
)

"""
    reset_estimator_state(estimator::VectorPLLAndDLL, state, carrier_doppler, code_doppler)

Re-seed the inner loop from the converged Dopplers, zero the accumulators and drop
the code correction, keeping `in_vector_loop`, the carrier ramp, the residual PLL and
the satellite's place in the navigation engine. The converged Dopplers already contain
the code correction, so keeping it would apply it twice; the replica was still steered
by it, so the correction history and the feedback delay are kept. The carrier ramp replaces
the inner loop's carrier command rather than adding to it, so it stays.
"""
reset_estimator_state(
    estimator::VectorPLLAndDLL,
    state::SatVectorPLLAndDLL,
    carrier_doppler,
    code_doppler,
) = SatVectorPLLAndDLL(
    state;
    inner = reset_estimator_state(estimator.inner, state.inner, carrier_doppler, code_doppler),
    code_disc_sum = (0, 0.0),
    fll_disc_sum = (0, 0.0Hz),
    code_freq_update = 0.0Hz,
)

# In the vector loop the residual PLL's (see `VectorPLLAndDLL`), else the inner loop's.
carrier_loop_stage(state::SatVectorPLLAndDLL) =
    state.in_vector_loop ? VECTOR_LOOP : carrier_loop_stage(state.inner)
phase_lock_indicator(state::SatVectorPLLAndDLL) =
    state.in_vector_loop ? state.residual_pll.lock.lock_detector.indicator :
    phase_lock_indicator(state.inner)
phase_locked(state::SatVectorPLLAndDLL) =
    state.in_vector_loop ? state.residual_pll.lock.locked : phase_locked(state.inner)
function carrier_phase_correction(state::SatVectorPLLAndDLL, nco_history, sample, sampling_frequency)
    residual_pll = state.residual_pll
    state.in_vector_loop || return 0.0
    # Both are set by the first driver record.
    isnan(residual_pll.prompt_center) && return 0.0
    isnan(first(state.previous_replica_half)) && return 0.0
    fs = Float64(ustrip(Hz, sampling_frequency))
    _residual_phase_after(residual_pll, state.ramp, state.previous_replica_half, sample / fs, fs, nco_history)
end


# ─────────────────────────────────────────────────────────────────────────────
# What the navigation engine does to a satellite's state; each keeps its place in
# the engine.

# Into the vector loop with the vector interface cleared, so it never runs on stale
# values; a no-op if already in it.
_add_to_vector_loop(state::SatVectorPLLAndDLL) =
    state.in_vector_loop ? state :
    SatVectorPLLAndDLL(
        state.inner,
        true,
        state.slot_index,
        state.registration,
        state.cycle_id;
        state.previous_replica_half,
        residual_pll_loop_filter_bandwidth = state.residual_pll.bandwidth,
    )

# Out of the vector loop with the vector interface cleared and the inner loop as it
# stands, not re-seeded: it marks the release on the slot's copy of the state
# (`_mark_release!`; the satellite's own state hands over in `_take_up_cycle`) and
# registers a satellite out of the loop.
_release_from_vector_loop(state::SatVectorPLLAndDLL) =
    SatVectorPLLAndDLL(
        state.inner,
        false,
        state.slot_index,
        state.registration,
        state.cycle_id;
        state.previous_replica_half,
        residual_pll_loop_filter_bandwidth = state.residual_pll.bandwidth,
    )

# `_release_from_vector_loop` with the inner loop re-seeded at the sample `application_sample_index`
# (integrations' grid at `fs`, Hz) where the release takes effect: at the residual PLL's estimate of
# the incoming Doppler (ramp plus residual) and its rate, which a third-order carrier
# filter starts from. A residual PLL out of lock (or never stepped) knows no better than
# the filter, so then the replica's carrier command there and the ramp's rate. The code
# starts from the replica's code command. Unlike a reset, it restarts the staging, so the
# scalar loop pulls in again FLL-assisted at the wide bandwidth.
function _hand_over_to_scalar_loop(state::SatVectorPLLAndDLL, nco_history, application_sample_index, fs)
    (; carrier_doppler, code_doppler) = get_nco_command(nco_history, application_sample_index)
    time = application_sample_index / fs
    ramp, residual_pll = state.ramp, state.residual_pll
    rate = ramp.rate
    if residual_pll.lock.locked && !isnan(residual_pll.prompt_center)
        dt = time - residual_pll.prompt_center
        carrier_doppler =
            (_doppler_at(ramp, time) + _residual_doppler(residual_pll) + _residual_doppler_rate(residual_pll) * dt) * Hz
        rate += _residual_doppler_rate(residual_pll)
    end
    SatVectorPLLAndDLL(
        _release_from_vector_loop(state);
        inner = _reseed_inner(state.inner, carrier_doppler, code_doppler, rate),
    )
end

# The inner reset reads only the state, never the estimator's configuration, so a
# default estimator stands in. The carrier filter starts at the Doppler rate `rate`
# (Hz/s).
_reseed_inner(state::SatConventionalPLLAndDLL, carrier_doppler, code_doppler, rate) =
    SatConventionalPLLAndDLL(
        reset_estimator_state(ConventionalPLLAndDLL(), state, carrier_doppler, code_doppler);
        carrier_loop_filter = _carrier_filter_at_rate(state.carrier_loop_filter, rate),
        staging = CarrierLoopStaging(typeof(state.carrier_loop_filter)),
    )
_reseed_inner(state::SatNCOReferencedPLLAndDLL, carrier_doppler, code_doppler, rate) =
    SatNCOReferencedPLLAndDLL(
        reset_estimator_state(NCOReferencedPLLAndDLL(), state, carrier_doppler, code_doppler);
        carrier_loop_filter = _carrier_filter_at_rate(state.carrier_loop_filter, rate),
        staging = CarrierLoopStaging(typeof(state.carrier_loop_filter)),
    )

# A fresh carrier filter of `filter`'s type at the Doppler rate `rate` (Hz/s), kept in
# `x2` by a third-order one; one of lower order starts at zero.
_carrier_filter_at_rate(filter, rate) =
    hasfield(typeof(filter), :x2) ? _constructorof(typeof(filter))(zero(filter.x1), rate * Hz^2) :
    _constructorof(typeof(filter))()

# Set the latest cycle's command, landing `landing_lead` after the cycle epoch: the
# code correction (pushed onto `code_freq_update_history`) and the carrier `ramp`. A
# satellite just added starts its residual PLL from the scalar loop's carrier word at
# `landing`; a member keeps its residual PLL's estimate of the incoming Doppler.
function _set_vector_commands(
    state::SatVectorPLLAndDLL,
    code_freq_update,
    ramp::CarrierRamp,
    landing_lead,
    nco_history,
    application_sample_index,
)
    newest, previous, _ = state.code_freq_update_history
    residual_pll = if _has_carrier_ramp(state)
        _residual_pll_on_new_ramp(state.residual_pll, state.ramp, ramp)
    else
        scalar_doppler = ustrip(Hz, get_nco_command(nco_history, application_sample_index).carrier_doppler)
        _initialized_residual_pll(state.residual_pll, ramp, scalar_doppler, ramp.time, state.inner.staging)
    end
    SatVectorPLLAndDLL(
        state;
        code_freq_update,
        code_freq_update_history = (code_freq_update, newest, previous),
        code_update_landing_lead = landing_lead,
        ramp,
        residual_pll,
    )
end

# Whether the satellite has a carrier ramp: from the filter's first command until it
# leaves the vector loop. A member always has one; `_set_vector_commands` reads this to
# tell the first command from the later ones.
_has_carrier_ramp(state::SatVectorPLLAndDLL) = !isnan(state.ramp.time)

# Empty both accumulators once the filter has read them.
_reset_discriminator_accumulators(state::SatVectorPLLAndDLL) =
    SatVectorPLLAndDLL(state; code_disc_sum = (0, 0.0), fll_disc_sum = (0, 0.0Hz))

# The mean of a discriminator sum `(count, sum)`, or `nothing` if empty.
_disc_mean((count, disc_sum)) = count == 0 ? nothing : disc_sum / count

# `(cycles, duration)` the replica's carrier advanced by over each half of `record`,
# from the commands it ran on (Hz).
@inline function _replica_halves(record::LoopRecord, nco_history)
    fs = record.sampling_frequency
    record_end = record.sample_index
    half_samples = record.integrated_samples / 2
    center = record_end - half_samples
    first_command = calc_mean_nco_command(nco_history, record_end - record.integrated_samples, center).carrier_doppler
    second_command = calc_mean_nco_command(nco_history, center, record_end).carrier_doppler
    half_duration = convert(typeof(1.0s), half_samples / fs)
    first_cycles = Float64(uconvert(NoUnits, first_command * half_duration))
    second_cycles = Float64(uconvert(NoUnits, second_command * half_duration))
    (first = (first_cycles, half_duration), second = (second_cycles, half_duration))
end

# The FLL accumulator with `record`'s discriminator added. A record without a previous
# prompt (see `LoopRecord`) has no frequency measurement and is left out, not taken as
# 0 Hz.
@inline _accumulate_fll((count, disc_sum), fll_discriminator, record::LoopRecord) =
    iszero(record.previous_prompt) ? (count, disc_sum) :
    (count + 1, disc_sum + fll_discriminator)

# One record through the inner loop, or in the vector loop through `_step_vector_loop`.
@inline function _step_satellite(
    estimator::VectorPLLAndDLL,
    state::SatVectorPLLAndDLL,
    record::LoopRecord,
    nco_history,
    application_sample_index::Int64,
)
    replica_halves = _replica_halves(record, nco_history)
    if !state.in_vector_loop
        inner, carrier_doppler, code_doppler =
            step_loop(estimator.inner, state.inner, record, nco_history, application_sample_index)
        return SatVectorPLLAndDLL(state; inner, previous_replica_half = replica_halves.second),
        carrier_doppler,
        code_doppler
    end
    _step_vector_loop(state, record, nco_history, application_sample_index, replica_halves, estimator.navigation.lock_cn0_threshold_dbhz)
end

# An integration's DLL output (chips), normalised by the code command the replica ran on, as
# the inner loops measure it.
@inline function _code_discriminator(record::LoopRecord, nco_history)
    record_start = record.sample_index - record.integrated_samples
    applied_code = calc_mean_nco_command(nco_history, record_start, record.sample_index).code_doppler
    dll_disc(record.signal, record.filtered_correlator, applied_code, record.sampling_frequency)
end

# One integration of a member: the DLL accumulated, the carrier measured
# (`_measure_carrier`), and the next command: the ramp at the middle of the integration it
# takes effect on and, carrier-aided, the code correction. The inner loop and its staging
# stand still; a release re-seeds them.
@inline function _step_vector_loop(
    state::SatVectorPLLAndDLL,
    record::LoopRecord,
    nco_history,
    application_sample_index::Int64,
    replica_halves,
    lock_cn0_threshold_dbhz::Float64,
)
    inner = state.inner
    application_sample_index = application_sample_index == NO_LANDING_SAMPLE ? record.sample_index : application_sample_index
    residual_pll, fll_disc_sum = _measure_carrier(state, record, nco_history, replica_halves, lock_cn0_threshold_dbhz)
    # The command takes effect on a record taken to be this one's length.
    carrier = _doppler_at(state.ramp, (application_sample_index + record.integrated_samples / 2) / _sampling_frequency_hz(record))
    carrier_doppler, code_doppler = aid_dopplers(
        record.signal,
        inner.init_carrier_doppler,
        inner.init_code_doppler,
        carrier * Hz - inner.init_carrier_doppler,
        state.code_freq_update,
    )
    SatVectorPLLAndDLL(
        state;
        code_disc_sum = state.code_disc_sum .+ (1, _code_discriminator(record, nco_history)),
        fll_disc_sum,
        previous_replica_half = replica_halves.second,
        residual_pll,
    ),
    carrier_doppler,
    code_doppler
end

# A member's carrier: the FLL accumulated, the residual PLL stepped on the prompt and
# its lock tested (`_with_lock_test`). Returns the residual PLL and the FLL accumulator.
# Both span the previous prompt's centre to this one's, including any gap a host left
# between the integrations (the replica ran on through it on the commands in force).
@inline function _measure_carrier(
    state::SatVectorPLLAndDLL,
    record::LoopRecord,
    nco_history,
    replica_halves,
    lock_cn0_threshold_dbhz::Float64,
)
    fs = _sampling_frequency_hz(record)
    integration_time = record.integrated_samples / fs
    previous_cycles, previous_duration = state.previous_replica_half
    first_cycles, first_duration = replica_halves.first
    record_start = record.sample_index - record.integrated_samples
    # The previous record's end, known once the residual PLL has stepped on its prompt.
    previous_end = state.residual_pll.prompt_center + ustrip(s, previous_duration)
    gap = isnan(previous_end) ? 0.0 : record_start / fs - previous_end
    gap_cycles = 0.0
    if gap > 0.5 / fs
        gap_command = ustrip(Hz, calc_mean_nco_command(nco_history, previous_end * fs, record_start).carrier_doppler)
        gap_cycles = gap_command * gap
    else
        gap = 0.0
    end
    span = ustrip(s, previous_duration) + gap + ustrip(s, first_duration)
    # The incoming carrier against the replica between the prompts' centres; the replica
    # runs on the filter's command alone, so only the signal moves this.
    fll_discriminator = fll_disc(
        record.signal,
        record.filtered_correlator,
        record.previous_prompt,
        (isnan(span) ? integration_time : span) * s;
        polarity = record.carrier_phase_polarity,
    )
    residual_pll, wiped_prompt =
        _step_residual_pll(state.residual_pll, state.ramp, record, previous_cycles + gap_cycles + first_cycles)
    host_cn0_dbhz = Float64(ustrip(estimate_cn0(record.cn0_estimator, integration_time * s)))
    residual_pll = _with_lock_test(
        residual_pll,
        wiped_prompt,
        integration_time,
        _phase_lock_time_constant(record.signal, record.integrated_code_blocks),
        lock_cn0_threshold_dbhz,
        host_cn0_dbhz >= lock_cn0_threshold_dbhz,
    )
    residual_pll, _accumulate_fll(state.fll_disc_sum, fll_discriminator, record)
end

