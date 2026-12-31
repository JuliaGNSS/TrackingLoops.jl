# The navigation filter update, update by update, on the synthetic satellites of
# `vector_simulation.jl` with the navigation processor filled by hand: seeding from the scalar fix,
# the loop closure, membership and release, and the solution.
using PositionVelocityTime: predict_pseudoranges!, PVTSolution
using Geodesy: ENUfromECEF, wgs84

@testset "The tracking_loop's navigation processor" begin
    tracking_loop = VectorTrackingLoop(GPSL1CA(), GalileoE1B(); satellite_capacity_per_signal = 4)
    nav_processor = tracking_loop.navigation_processor
    @test length(nav_processor.groups) == 2
    @test nav_processor.groups[1].driver_signal isa GPSL1CA
    @test all(group -> length(group.slots) == 4, nav_processor.groups)
    @test all(group -> all(slot -> !slot.occupied && slot.slot_generation == 0, group.slots), nav_processor.groups)
    @test nav_processor.update_interval == 0.1s
    @test get_min_measurement_cn0(tracking_loop) == 30.0dBHz
    @test get_navigation_status(tracking_loop) == VectorTrackingStatus()
    @test !get_navigation_status(tracking_loop).vector_tracking_active
    @test get_navigation_solution(tracking_loop) === nav_processor.pvt
    @test isempty(get_vector_tracking_members(tracking_loop))
    @test get_satellite_report(tracking_loop, GPSL1CA(), 5) === nothing
    state = init_loop_state(tracking_loop, GPSL1CA(), 100.0Hz, 0.1Hz)
    @test (state.slot_index, state.slot_generation, state.applied_update_index) == (0, 0, -1)
    @test !state.vector_controlled
    @test VectorTrackingLoop(GPSL1CA(); navigation_update_interval = 20ms).navigation_processor.update_interval == 0.02s
    # The configuration reads back as built.
    config = NavFilterConfig(; motion_model_order = 3, measurement_deficit_timeout = 5.0s)
    configured = VectorTrackingLoop(GPSL1CA(); scalar_loop = ScalarTrackingLoop(; code_loop_bandwidth = 0.5Hz),
        nav_filter_config = config, navigation_update_interval = 20ms, min_measurement_cn0 = 35dBHz)
    @test get_navigation_update_interval(configured) == 0.02s
    @test get_min_measurement_cn0(configured) == 35dBHz
    @test_deprecated r"min_measurement_cn0" begin
        legacy = VectorTrackingLoop(GPSL1CA(); min_tracking_cn0 = 35dBHz)
        @test get_min_measurement_cn0(legacy) === get_min_measurement_cn0(configured)
    end
    @test_deprecated r"get_min_measurement_cn0" begin
        threshold = get_min_tracking_cn0(configured)
        @test threshold == 35dBHz
    end
    @test_throws ArgumentError VectorTrackingLoop(GPSL1CA();
        min_measurement_cn0 = 30dBHz, min_tracking_cn0 = 35dBHz)
    @test get_nav_filter_config(configured) === config
    # The handover runs on the scalar loop, so its pull-in range is the scalar loop's.
    @test calc_carrier_doppler_pull_in_range(configured, GPSL1CA()) ===
          calc_carrier_doppler_pull_in_range(get_scalar_loop(configured), GPSL1CA())
    configured_state = init_loop_state(configured, GPSL1CA(), 100.0Hz, 0.1Hz)
    @test get_loop_bandwidths(configured_state).code == 0.5Hz
    @test get_loop_bandwidths(configured_state) === get_loop_bandwidths(get_scalar_loop(configured), GPSL1CA())
    paired = VectorTrackingLoop(GPSL1CA(), BeiDouB1C_P() => BeiDouB1C_D(); scalar_loop = DelayCompensatedTrackingLoop())
    pairs = get_signal_pairs(paired)
    @test map(pair -> typeof(first(pair)) => typeof(last(pair)), pairs) ==
          (typeof(GPSL1CA()) => typeof(GPSL1CA()), typeof(BeiDouB1C_P()) => typeof(BeiDouB1C_D()))
    @test get_scalar_loop(paired) isa DelayCompensatedTrackingLoop
end

@testset "The tracking_loop rejects what it cannot track" begin
    @test_throws ArgumentError VectorTrackingLoop()
    @test_throws ArgumentError VectorTrackingLoop(GPSL1CA(), GPSL1CA())
    # A dataless pilot carries no bits to decode.
    @test_throws ArgumentError VectorTrackingLoop(GPSL1C_P())
    @test_throws ArgumentError VectorTrackingLoop(GalileoE1C())
    @test_throws ArgumentError VectorTrackingLoop(GPSL1CA(); navigation_update_interval = 0.0s)
    @test_throws ArgumentError VectorTrackingLoop(GPSL1CA(); navigation_update_interval = -0.1s)
    @test_throws ArgumentError VectorTrackingLoop(GPSL1CA(); navigation_update_interval = Inf * s)
    @test_throws ArgumentError VectorTrackingLoop(GPSL1CA(); satellite_capacity_per_signal = 0)
    # An integration of no satellite, or of a driver it was not built for.
    tracking_loop = VectorTrackingLoop(GPSL1CA())
    state = init_loop_state(tracking_loop, GPSL1CA(), 100.0Hz, 0.1Hz)
    correlator_bank = EarlyPromptLateCorrelatorBank(SVector{3,ComplexF64}(0.5, 1.0, 0.5), 0.5)
    output = CorrelatorBankOutput(correlator_bank, 4000, 4000, 0.0)
    nco_history = ConstantNCOCommand(100.0Hz, 0.1Hz)
    @test_throws ArgumentError step_loop!(tracking_loop, state,
        processed_state(GPSL1CA(), correlator_bank, complex(0.0), output, 1, 4e6Hz), nco_history, nothing)
    galileo = init_loop_state(tracking_loop, GalileoE1B(), 100.0Hz, 0.1Hz)
    @test_throws ArgumentError step_loop!(tracking_loop, galileo,
        processed_state(GalileoE1B(), correlator_bank, complex(0.0), output, 1, 4e6Hz; prn = 3), nco_history, nothing)
    # A passenger it does not decode is the host's business: it is ignored.
    @test step_loop!(tracking_loop, state,
        processed_state(GalileoE1B(), correlator_bank, complex(0.0), output, 1, 4e6Hz; prn = 3), nco_history,
        nothing) == (state, 100.0Hz, 0.1Hz)
end

@testset "A fresh scalar fix seeds the filter and closes the loops" begin
    rx = SimReceiver()
    vt = rx.vt
    results, _, diverged = run_simulation!(rx, 1)
    @test !diverged
    seed = results[1]
    @test seed.status.seeded
    @test seed.status.vector_tracking_active
    @test !seed.status.solution_from_nav_filter
    @test vt.vector_tracking_active
    @test seed.status.num_vector_tracking_members == length(rx.sats)
    # The emitted solution is the scalar fix, with no per-member report of the filter.
    @test length(seed.pvt.observations) == length(rx.sats)
    @test isempty(vt.vector_tracking_members)
    # Every fix satellite took itself into the loop with corrections, and joined with
    # empty accumulators to accumulate from now on.
    for (sat, slot) in zip(rx.sats, channel_slots(rx.group, rx.sats))
        @test sat.state.vector_controlled
        @test sat.state.discriminators.code_disc_sum == (0, 0.0)
        @test isfinite(sat.state.code_frequency_correction)
        @test sat.state.applied_update_index == vt.update_index
        @test slot.commanded_update_index == vt.update_index
        @test slot.release_reason == VT_NOT_RELEASED
    end
    # The receive epoch is the fix's, with the reference clock starting at zero.
    @test vt.nav_filter.receive_epoch == seed.pvt.time
    # The seeded state is the fix.
    user_pos, _, _ = TL.nav_filter_states(vt.nav_filter.x, vt.nav_filter.process_model.idxs)
    @test user_pos == SVector(seed.pvt.position.x, seed.pvt.position.y, seed.pvt.position.z)

    # Without a satellite ready for the scalar solve there is no fix and nothing to seed.
    rx = SimReceiver()
    for sat in rx.sats
        sat.in_view = true
    end
    fill_unready!(v, sat, epoch, application_sample_index, nav_processor) = (fill_slot!(v, sat, epoch, application_sample_index, nav_processor); set_snapshot!(v; positioning_ready = false))
    results, _, _ = run_simulation!(rx, 2; fill! = fill_unready!)
    @test all(r -> !r.status.vector_tracking_active && !r.status.seeded, results)
    @test all(sat -> !sat.state.vector_controlled, rx.sats)
end

@testset "A failed scalar attempt retains the previous fix without reseeding" begin
    rx = SimReceiver()
    _, sample, _ = run_simulation!(rx, 1)
    previous_fix = get_navigation_solution(rx.tracking_loop)
    @test previous_fix.time !== nothing
    foreach(slot -> TL._is_member(slot) && TL._mark_release!(slot, VT_FALLBACK, rx.vt.update_index), rx.group.slots)
    rx.vt.vector_tracking_active = false
    fill_unready!(slot, sat, epoch, application_sample_index, nav_processor) =
        (fill_slot!(slot, sat, epoch, application_sample_index, nav_processor); set_snapshot!(slot; positioning_ready = false))
    results, _, _ = run_simulation!(rx, 1; start_sample = sample, fill! = fill_unready!)
    @test get_navigation_solution(rx.tracking_loop) === previous_fix
    @test !only(results).status.seeded
    @test !only(results).status.vector_tracking_active
end

@testset "Without a feedback delay the corrections are the residuals at the updated state" begin
    rx = SimReceiver()
    run_simulation!(rx, 3)
    vt = rx.vt
    workspace = vt.workspace
    members = workspace.members
    idxs = vt.nav_filter.process_model.idxs
    Δt_nav = 0.1
    # The corrections the update left, recomputed from the updated state the way
    # GNSSReceiver computed them: all members at once, from the epoch's measurements.
    ξ = position_and_bias_vector(vt.nav_filter.x, idxs)
    predicted = predict_pseudoranges!(zeros(length(members)), [m.sat_pos for m in members], ξ,
        member_bias_columns(members, vt.nav_filter.layout))
    user_pos, user_vel, user_drift = TL.nav_filter_states(vt.nav_filter.x, idxs)
    for (j, member) in enumerate(members)
        sat = rx.sats[member.slot_index]
        slot = rx.group.slots[member.slot_index]
        @test slot.member_index == j
        reference_system = TL._reference_system(vt.nav_filter)
        measured = TL.calc_pseudorange(get_time_of_week(reference_system, vt.nav_filter.receive_epoch), member.transmit_time,
                       get_time_system_offset(workspace.prepared_observations[j].time_system, reference_system)) -
                   workspace.atmospheric_delays[j]
        # The carrier NCO is commanded the Doppler of the rate predicted where the
        # command takes effect — at the epoch, with the satellite there; the measured rate, a
        # mean over the past update interval, does not enter it.
        ephemeris = something(GNSSDecoder.get_broadcast_ephemeris(slot.snapshot.decoder))
        orbit = calc_satellite_position_and_velocity(ephemeris, member.transmit_time)
        rate_at_epoch = TL.calc_pseudorange_rate(user_pos, user_vel, user_drift,
            member.sat_pos, orbit.velocity, calc_satellite_clock_drift(ephemeris, member.transmit_time))
        @test SVector{3,Float64}(orbit.position) == member.sat_pos
        # The measurement the last update fused against the one the corrections use.
        @test measured === workspace.measured_pseudoranges[j]
        # The satellite applied the corrections where its command takes effect, at the epoch:
        # the range from the orbit evaluated there is the epoch's.
        @test sat.state.code_frequency_correction ≈
              TL.calc_code_frequency_correction(predicted[j], measured, member.chip_rate, Δt_nav) * Hz atol = 1e-6Hz
        @test sat.state.ramp.doppler ≈
              TL.predict_carrier_doppler(rate_at_epoch, member.wavelength) * Hz atol = 1e-6Hz
        @test sat.state.ramp.start_sample_index ≈ TL._epoch_sample_index(vt, vt.last_update_epoch_index, ustrip(Hz, SIM_FS)) atol = 1
        # The post-fit rate is predicted at the measurement's own instant.
        @test workspace.predicted_pseudorange_rates[j] ≈ TL.predict_pseudorange_rate(vt.nav_filter.x, idxs, member) atol = 1e-9
        @test sat.state.discriminators.feedback_delay == 0.0s
        # The accumulators were emptied at the epoch's snapshot.
        @test sat.state.discriminators.code_disc_sum == (0, 0.0)
        # Applied once: applying it again changes nothing.
        @test TL._apply_nav_filter_feedback(rx.tracking_loop, rx.group, slot, sat.state, feedback_integration(sat, 0),
            sim_nco_history(sat, nothing), Int64(0)) === sat.state
    end
end

@testset "A correction sized for a later application_sample_index" begin
    rx = SimReceiver()
    _, sample, _ = run_simulation!(rx, 3)
    vt = rx.vt
    slot = rx.group.slots[1]
    sat = rx.sats[1]
    j = slot.member_index
    member = vt.workspace.members[j]
    nco_history = sim_nco_history(sat, nothing)
    post_correlation_state = feedback_integration(sat, sample)
    at_epoch = TL._commands_at_application(vt, rx.group, slot, TL._sampling_frequency_hz(post_correlation_state), nco_history, Int64(sample))
    @test at_epoch[3] == 0.0
    @test at_epoch[1] ≈ ustrip(Hz, sat.state.code_frequency_correction) atol = 1e-9
    @test at_epoch[2].doppler ≈ sat.state.ramp.doppler atol = 1e-9Hz
    # 20 ms on, under the same commands: the range has moved on with the replica, so the
    # code correction barely changes, the ramp carries on, and the lead is the 20 ms.
    later = TL._commands_at_application(vt, rx.group, slot, TL._sampling_frequency_hz(post_correlation_state), nco_history, Int64(sample + 80_000))
    @test later[3] ≈ 0.02
    @test later[1] ≈ at_epoch[1] atol = 0.05
    @test ustrip(Hz, later[2].doppler) ≈
          TL._doppler_at(at_epoch[2], later[2].start_sample_index, TL._sampling_frequency_hz(post_correlation_state)) atol = 1e-3
    # It must take effect within 2.5 update intervals of the epoch.
    @test_throws ArgumentError TL._commands_at_application(vt, rx.group, slot, TL._sampling_frequency_hz(post_correlation_state), nco_history,
        Int64(sample + 1_100_000))
    @test_throws ArgumentError TL._commands_at_application(vt, rx.group, slot, TL._sampling_frequency_hz(post_correlation_state), nco_history,
        Int64(sample - 4000))
end

@testset "The solution of a running update" begin
    rx = SimReceiver()
    results, _, _ = run_simulation!(rx, 10)
    result = results[end]
    pvt = result.pvt
    @test result.status.vector_tracking_active
    @test result.status.solution_from_nav_filter
    @test !result.status.seeded
    @test pvt.time isa TAITime
    @test pvt.reference_system === GPST()
    @test pvt.dop !== nothing
    @test 0 < pvt.dop.GDOP < 10
    @test length(pvt.observations) == length(rx.sats)
    @test keys(get_vector_tracking_members(rx.tracking_loop)) == keys(pvt.observations)
    @test isempty(pvt.inter_system_biases)
    @test position_error(rx, result) < 0.5
    @test norm(SVector(pvt.velocity.x, pvt.velocity.y, pvt.velocity.z) - rx.truth.velocity) < 0.05
    @test 0.0u"m" < result.status.position_std < 10.0u"m"
    @test result.status.clock_bias_std > 0.0u"m"
    # The filter's clock drift is reported in m/s, the rate of the clock bias.
    @test ustrip(u"m/s", pvt.clock_drift) ≈ rx.truth.clock_drift atol = 0.05
    # Timestamps advance by the update interval.
    @test results[end].pvt.time - results[end-1].pvt.time ≈ 0.1 atol = 1e-6
    # The same solution object is returned and kept.
    @test pvt === get_navigation_solution(rx.tracking_loop)
    # Steered members' post-fit residuals are their discriminators alone: small.
    for info in values(pvt.observations)
        @test abs(info.residual) < 1.0u"m"
        @test abs(info.rate_residual) < 0.05u"m/s"
    end
end

@testset "Membership: out of lock coasts, a dropped satellite is released" begin
    rx = SimReceiver()
    _, sample, _ = run_simulation!(rx, 5)
    # Out of lock: still a member, unmeasured, still steered, in `get_vector_tracking_members` but
    # not in the solution's `sats`.
    prn = rx.sats[1].decoder.prn
    coast!(v, sat, epoch, application_sample_index, nav_processor) =
        (fill_slot!(v, sat, epoch, application_sample_index, nav_processor); v.prn == prn && set_snapshot!(v; measurement_ready = false))
    results, sample, _ = run_simulation!(rx, 1; fill! = coast!, start_sample = sample)
    key = (:GPSL1CA, prn)
    @test rx.sats[1].state.vector_controlled
    @test get_satellite_report(rx.tracking_loop, GPSL1CA(), prn).release_reason == VT_NOT_RELEASED
    @test !haskey(results[1].pvt.observations, key)
    @test haskey(get_vector_tracking_members(rx.tracking_loop), key)
    @test results[1].status.num_vector_tracking_members == length(rx.sats)
    @test !results[1].status.released
    # No integration for two update intervals: dropped, released as ineligible, and re-initialised at the
    # replica's Dopplers where its command takes effect.
    dropped = rx.group.slots[2]
    drop!(v, sat, epoch, application_sample_index, nav_processor) =
        (fill_slot!(v, sat, epoch, application_sample_index, nav_processor); v === dropped && drop_slot!(v))
    results, sample, _ = run_simulation!(rx, 1; fill! = drop!, start_sample = sample)
    sat = rx.sats[2]
    release_update_index = get_navigation_update_index(rx.tracking_loop)
    @test results[1].status.released
    @test dropped.release_reason == VT_INELIGIBLE
    @test get_satellite_report(rx.tracking_loop, GPSL1CA(), dropped.prn).release_reason == VT_INELIGIBLE
    @test get_satellite_report(rx.tracking_loop, GPSL1CA(), dropped.prn).release_update_index == release_update_index
    @test !dropped.occupied
    @test !dropped.vector_controlled
    @test !sat.state.vector_controlled
    @test sat.state.code_frequency_correction == 0.0Hz
    # Re-initialised at its residual PLL's estimate, a hair off the replica's command, which
    # the filter's ramp keeps on the carrier.
    @test sat.state.scalar_state.initial_carrier_doppler ≈ sat.carrier_doppler * Hz atol = 0.01Hz
    @test sat.state.scalar_state.initial_code_doppler == sat.code_doppler * Hz
    @test results[1].status.num_vector_tracking_members == length(rx.sats) - 1
    @test !haskey(get_vector_tracking_members(rx.tracking_loop), (:GPSL1CA, dropped.prn))
    @test all(v.release_reason == VT_NOT_RELEASED for v in channel_slots(rx.group, rx.sats) if v !== dropped)
end

@testset "A member that missed the epoch sits the update out" begin
    rx = SimReceiver()
    _, sample, _ = run_simulation!(rx, 5)
    late = rx.group.slots[3]
    miss!(v, sat, epoch, application_sample_index, nav_processor) =
        (fill_slot!(v, sat, epoch, application_sample_index, nav_processor); v === late && (v.snapshot_epoch_index = typemin(Int)))
    results, _, _ = run_simulation!(rx, 1; fill! = miss!, start_sample = sample)
    # Not stale, so not dropped: it keeps its place and its corrections, without new ones.
    @test late.occupied
    @test !late.in_update
    @test late.release_reason == VT_NOT_RELEASED
    @test late.commanded_update_index != rx.vt.update_index
    @test rx.sats[3].state.vector_controlled
    @test results[1].status.num_vector_tracking_members == length(rx.sats) - 1
    @test !results[1].status.released
end

@testset "An unsolvable epoch grows the measurement deficit timer, a solvable one pays it back" begin
    rx = SimReceiver()
    _, sample, _ = run_simulation!(rx, 3)
    # Three satellites in lock are too few for position and clock.
    starve!(v, sat, epoch, application_sample_index, nav_processor) =
        (fill_slot!(v, sat, epoch, application_sample_index, nav_processor); set_snapshot!(v; measurement_ready = v.prn in (rx.sats[1].decoder.prn, rx.sats[2].decoder.prn, rx.sats[3].decoder.prn)))
    results, sample, _ = run_simulation!(rx, 3; fill! = starve!, start_sample = sample)
    @test [r.status.measurement_deficit_duration for r in results] ≈ [0.1, 0.2, 0.3] .* s
    @test all(r -> r.status.vector_tracking_active, results)
    results, _, _ = run_simulation!(rx, 2; start_sample = sample)
    @test [r.status.measurement_deficit_duration for r in results] ≈ [0.25, 0.2] .* s
end

@testset "A released satellite takes over from the replica at application_sample_index" begin
    # Under a feedback delay the commands committed until the application sample are the vector loop's,
    # so the scalar loop re-initialises at the replica's there, not from the epoch's: the
    # code from its command, the carrier from the residual PLL's estimate on the ramp there.
    rx = SimReceiver(; inner = DelayCompensatedTrackingLoop(), integrations_per_update = 20, delay_integrations = 15)
    _, sample, diverged = run_simulation!(rx, 20)
    @test !diverged
    dropped = rx.group.slots[2]
    sat = rx.sats[2]
    drop!(v, sat, epoch, application_sample_index, nav_processor) =
        (fill_slot!(v, sat, epoch, application_sample_index, nav_processor); v === dropped && drop_slot!(v))
    _, sample, _ = run_simulation!(rx, 1; fill! = drop!, start_sample = sample)
    @test dropped.release_reason == VT_INELIGIBLE
    nco_command = get_nco_command(sat.timeline, sample + 15 * SAMPLES_PER_MS)
    application_carrier, application_code = nco_command.carrier_doppler, nco_command.code_doppler
    @test sat.state.scalar_state.initial_carrier_doppler ≈ application_carrier atol = 0.01Hz
    @test sat.state.scalar_state.initial_code_doppler == application_code
    @test sat.state.scalar_state.initial_carrier_doppler != dropped.snapshot.replica_carrier_doppler
end

@testset "A satellite is admitted only above the admission mask" begin
    rx = SimReceiver()
    _, sample, _ = run_simulation!(rx, 5)
    vt = rx.vt
    group = rx.group
    slot = group.slots[1]
    set_snapshot!(slot; vector_controlled = false, discriminators = TL.DiscriminatorAccumulator())
    user_pos = first(TL.nav_filter_states(vt.nav_filter.x, vt.nav_filter.process_model.idxs))
    here = ENUfromECEF(ECEF(user_pos...), wgs84)
    antipode = ENUfromECEF(ECEF((-user_pos)...), wgs84)
    @test TL._is_above_admission_mask(group.driver_signal, slot, here)
    @test !TL._is_above_admission_mask(group.driver_signal, slot, antipode)
    # Eligible and in lock, but below the mask: not admitted, so a satellite at the
    # horizon is not admitted and released every update. A member stays a member; the
    # elevation mask of the running update releases it.
    @test !TL._update_membership!(false, group, antipode, 1)
    @test !slot.vector_controlled
    @test all(v -> v.vector_controlled, channel_slots(group, rx.sats)[2:end])
    TL._update_membership!(false, group, here, 1)
    @test slot.vector_controlled
    # A running update admits it back at the filter's own position, and the satellite
    # applies the admission.
    rx.sats[1].state = TL._set_vector_controlled(rx.sats[1].state, false)
    results, _, _ = run_simulation!(rx, 1; start_sample = sample)
    @test rx.sats[1].state.vector_controlled
    @test results[1].status.num_vector_tracking_members == length(rx.sats)
end

@testset "A member below the horizon is released unmeasured" begin
    # The filter's solution moved to the antipode: every satellite is below its horizon.
    # The elevation mask runs before the measurement update, at the solution the update
    # starts from, so they are all released without being measured, and with no member
    # left the loop falls back.
    rx = SimReceiver()
    _, sample, _ = run_simulation!(rx, 5)
    pos = rx.vt.nav_filter.process_model.idxs.pos
    rx.vt.nav_filter.x[pos] .= -rx.vt.nav_filter.x[pos]
    results, sample, _ = run_simulation!(rx, 1; start_sample = sample)
    @test all(==(VT_BELOW_HORIZON), results[1].reasons)
    @test isempty(results[1].measured)
    @test results[1].status.fell_back
    @test results[1].status.solution_from_nav_filter
    # The releases stay reported through the re-seed and the re-admission, for a host
    # that reads the reports less often than the updates run.
    release_update_index = get_navigation_update_index(rx.tracking_loop)
    results, _, _ = run_simulation!(rx, 2; start_sample = sample)
    @test results[1].status.seeded
    @test all(sat -> sat.state.vector_controlled, rx.sats)
    reports = [get_satellite_report(rx.tracking_loop, GPSL1CA(), sat.decoder.prn) for sat in rx.sats]
    @test all(r -> r.vector_controlled && r.release_reason == VT_BELOW_HORIZON, reports)
    @test all(r -> r.release_update_index == release_update_index, reports)
end

@testset "Biases are reported only for what was measured" begin
    rx = SimReceiver(; signals = (GPSL1CA(), GalileoE1B()))
    # No Galileo satellite in lock: its clock coasts and is not reported.
    gps_only!(v, sat, epoch, application_sample_index, nav_processor) =
        (fill_slot!(v, sat, epoch, application_sample_index, nav_processor); sat.signal isa GalileoE1B && set_snapshot!(v; measurement_ready = false))
    results, sample, _ = run_simulation!(rx, 10; fill! = gps_only!)
    @test results[end].status.vector_tracking_active
    @test !haskey(results[end].pvt.inter_system_biases, GST())
    @test all(key -> first(key) === :GPSL1CA, keys(results[end].pvt.observations))
    results, _, _ = run_simulation!(rx, 3; start_sample = sample)
    @test haskey(results[end].pvt.inter_system_biases, GST())
end

@testset "A re-seed takes the receive epoch afresh from the fix" begin
    rx = SimReceiver()
    results, sample, _ = run_simulation!(rx, 5)
    before = results[end].pvt.time
    # The scalar solve takes over from a receive epoch a week off, which the re-seed must
    # not carry over.
    rx.vt.nav_filter.receive_epoch -= GNSSSignals.SECONDS_PER_WEEK
    foreach(slot -> TL._is_member(slot) && TL._mark_release!(slot, VT_FALLBACK, rx.vt.update_index), rx.group.slots)
    rx.vt.vector_tracking_active = false
    results, _, _ = run_simulation!(rx, 2; start_sample = sample)
    @test results[1].status.seeded
    @test results[2].status.vector_tracking_active
    @test results[2].pvt.time - before ≈ 0.2 atol = 1e-3
end

@testset "The measurement-buffer cache grows without undefined slots" begin
    rx = SimReceiver()
    run_simulation!(rx, 2)
    workspace = rx.vt.workspace
    n = length(workspace.measurement_updates)
    num_states = length(rx.vt.nav_filter.x)
    @test size(TL._measurement_workspace!(workspace, num_states, n + 3).z) == (n + 3,)
    @test size(TL._measurement_workspace!(workspace, num_states, n + 1).z) == (n + 1,)
    @test length(workspace.measurement_updates) == n + 3
end
