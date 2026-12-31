# Vector tracking from integrations alone: GPS L1 C/A satellites broadcasting real LNAV
# bits, every one stepped through `step_loop!` and nothing else (the pipeline harness of
# `vector_simulation.jl`). The tracking_loop syncs to the bits, decodes them, solves the
# scalar PVT, seeds its filter and takes the satellites over by itself.

pipeline_errors(receiver, results) = maximum(r -> position_error(receiver, r), results)
pipeline_code_errors(results) = maximum(r -> maximum(abs, r.code_errors), results)
pipeline_velocity_errors(receiver, results) = maximum(results) do r
    norm(SVector(r.pvt.velocity.x, r.pvt.velocity.y, r.pvt.velocity.z) - receiver.truth.velocity)
end
pipeline_slots(receiver) = receiver.vt.groups[1].slots[1:length(receiver.sats)]

# A receiver started cold and run until vector tracking has run for a few seconds.
const WARM_PIPELINE = let
    rx = PipelineReceiver(; num_sats = 8, tracking_loop_kw = (; satellite_capacity_per_signal = 8))
    results, sample, diverged = run_pipeline!(rx, 30.0)
    @assert !diverged && results[end].status.vector_tracking_active
    (; rx, results, sample)
end

# A copy of the warm receiver to run on. On Julia 1.10 `deepcopy` keeps no spare
# capacity of an empty vector, so the soft-bit synchronizers get theirs back: the first soft
# bit of every satellite would allocate otherwise.
function warm_pipeline()
    rx = deepcopy(WARM_PIPELINE.rx)
    for sat in rx.sats
        sizehint!(sat.loop.bit_synchronizer.soft_bits, 64)
    end
    rx
end

@testset "From integrations alone: bit sync, decoding, the scalar fix, the filter" begin
    rx = PipelineReceiver()
    results, sample, diverged = run_pipeline!(rx, 36.0)
    @test !diverged
    nav_processor = rx.vt
    # An update on every epoch: the integrations' grid starts at sample 0.
    @test length(results) == 360
    @test [r.time - rx.truth.t0 for r in results] ≈ 0.0:0.1:35.9
    # Every satellite found its bit edges, decoded its clock and ephemeris and is in
    # lock; the first fix came once the last of them had decoded subframe 3, 8 + 18 s
    # in, and seeded the filter.
    for slot in pipeline_slots(rx)
        @test slot.occupied
        @test slot.decoding.bit_synced
        @test TL.has_positioning_data(slot.decoding.decoder)
        @test slot.snapshot.measurement_ready && slot.snapshot.positioning_ready
        @test 40dBHz < slot.snapshot.cn0 < 50dBHz
    end
    seed = findfirst(r -> r.status.seeded, results)
    @test 26.0 < results[seed].time - rx.truth.t0 < 27.0
    @test all(r -> !r.status.vector_tracking_active && isempty(r.measured), results[1:seed-1])
    @test position_error(rx, results[seed]) < 10.0
    # Then the filter has every satellite: the solution near the truth, each replica
    # on its signal.
    tail = results[seed+50:end]
    @test all(r -> r.status.vector_tracking_active && r.status.num_vector_tracking_members == length(rx.sats), tail)
    @test all(r -> length(r.measured) == length(rx.sats), tail)
    @test all(r -> all(==(VT_NOT_RELEASED), r.reasons), tail)
    @test pipeline_errors(rx, tail) < 3.0
    @test pipeline_code_errors(tail) < 0.05
    @test all(sat -> sat.state.vector_controlled, rx.sats)
    @test 0.0u"m" < get_navigation_status(rx.tracking_loop).position_std < 3.0u"m"
    @test keys(get_vector_tracking_members(rx.tracking_loop)) == keys(get_navigation_solution(rx.tracking_loop).observations)
    # Each satellite applied every update once.
    @test all(sat -> sat.state.applied_update_index == nav_processor.update_index, rx.sats)
    @test nav_processor.next_slot_generation == length(rx.sats)
    # What a consumer reads off the tracking_loop: the update count and its epoch on the
    # integrations' grid, the solution with its DOP, and per satellite what the navigation processor
    # decoded and measured.
    tracking_loop = rx.tracking_loop
    @test get_navigation_update_index(tracking_loop) == length(results)
    @test get_navigation_elapsed_time(tracking_loop) ≈ 35.9s
    @test get_navigation_elapsed_time(tracking_loop) ≈ (results[end].time - rx.truth.t0) * s
    solution = get_navigation_solution(tracking_loop)
    @test solution.dop !== nothing && 0 < solution.dop.GDOP < 10
    for sat in rx.sats
        report = get_satellite_report(tracking_loop, GPSL1CA(), sat.decoder.prn)
        @test report isa SatelliteReport
        @test report.prn == sat.decoder.prn
        @test report.bit_or_secondary_code_synced && report.measurement_ready && report.positioning_ready
        @test report.vector_controlled
        @test report.release_reason == VT_NOT_RELEASED
        @test report.snapshot_time ≈ get_navigation_elapsed_time(tracking_loop)
        @test 40dBHz < report.cn0 < 50dBHz
        @test TL.has_positioning_data(get_decoder(tracking_loop, GPSL1CA(), sat.decoder.prn))
        @test get_broadcast_ephemeris(get_decoder(tracking_loop, GPSL1CA(), sat.decoder.prn)) == get_broadcast_ephemeris(sat.decoder)
    end
    @test get_satellite_report(tracking_loop, GPSL1CA(), 32) === nothing
    @test get_satellite_report(tracking_loop, GalileoE1B(), rx.sats[1].decoder.prn) === nothing
    report_of(e, signal, prn) = @allocated get_satellite_report(e, signal, prn)
    signal = GPSL1CA()
    report_of(tracking_loop, signal, rx.sats[1].decoder.prn)
    @test report_of(tracking_loop, signal, rx.sats[1].decoder.prn) == 0
    prn = rx.sats[1].decoder.prn
    snapshot = get_satellite_report(tracking_loop, signal, prn)
    slot = only(filter(slot -> slot.prn == prn, tracking_loop.navigation_processor.groups[1].slots))
    @test get_decoder(tracking_loop, signal, prn) === slot.decoding.decoder
    @test !hasproperty(snapshot, :decoder)
    original_cn0 = slot.snapshot.cn0
    slot.snapshot = TL.SatelliteSnapshot(slot.snapshot; cn0 = original_cn0 + 1u"dB")
    @test snapshot.cn0 == original_cn0
    @test get_satellite_report(tracking_loop, signal, prn).cn0 == original_cn0 + 1u"dB"
    slot.snapshot = TL.SatelliteSnapshot(slot.snapshot; cn0 = original_cn0)
end

@testset "From integrations alone, on a clean signal" begin
    rx = PipelineReceiver(; cn0_dbhz = 80.0)
    results, _, diverged = run_pipeline!(rx, 36.0)
    @test !diverged
    seed = findfirst(r -> r.status.seeded, results)
    @test seed !== nothing
    tail = results[seed+50:end]
    @test all(r -> r.status.vector_tracking_active, tail)
    @test pipeline_errors(rx, tail) < 0.3
    @test pipeline_velocity_errors(rx, tail) < 0.2
    @test pipeline_code_errors(tail) < 0.005
end

@testset "From integrations alone, an outage of some satellites is ridden through" begin
    rx = warm_pipeline()
    start = WARM_PIPELINE.sample
    t_start = start / 4e6
    # Three satellites lose their signal for four seconds: they drop out of lock and
    # stay in the loop, steered by the solution of the other five. (The C/N₀ estimate of
    # bare noise sits just below the lock threshold and now and then crosses it, which
    # measures a coasting satellite for an update.)
    outage(t, i) = t_start + 1 <= t <= t_start + 5 && i <= 3
    results, _, diverged = run_pipeline!(rx, 12.0; start_sample = start, outage)
    @test !diverged
    @test all(r -> r.status.vector_tracking_active && r.status.num_vector_tracking_members == length(rx.sats), results)
    @test all(r -> all(==(VT_NOT_RELEASED), r.reasons), results)
    during = filter(r -> t_start + 3 <= r.time - rx.truth.t0 <= t_start + 5, results)
    @test all(r -> length(r.measured) < length(rx.sats), during)
    @test count(r -> length(r.measured) == length(rx.sats) - 3, during) > length(during) / 2
    @test pipeline_errors(rx, during) < 6.0
    # Their replicas are still on the signal when it comes back.
    @test pipeline_code_errors(during) < 0.1
    after = filter(r -> r.time - rx.truth.t0 >= t_start + 9, results)
    @test all(r -> length(r.measured) == length(rx.sats), after)
    @test pipeline_errors(rx, after) < 6.0
    @test pipeline_code_errors(after) < 0.05
end

@testset "From integrations alone, a starved filter falls back and seeds again" begin
    # A one-second measurement deficit timeout, and six satellites faded 12 dB for two seconds,
    # below the 35 dB-Hz lock threshold: two measured are too few, so the loop falls back
    # to scalar tracking, whose loops keep the faded signals, and seeds anew from the
    # first scalar fix once they are back above it.
    rx = PipelineReceiver(; num_sats = 8, nav_filter_config = NavFilterConfig(; measurement_deficit_timeout = 1.0s),
        tracking_loop_kw = (; min_measurement_cn0 = 35dBHz))
    results, start, diverged = run_pipeline!(rx, 30.0)
    @test !diverged && results[end].status.vector_tracking_active
    t_start = start / 4e6
    fade(t, i) = t_start + 0.5 <= t <= t_start + 2.5 && i <= 6 ? 0.25 : 1.0
    results, _, diverged = run_pipeline!(rx, 6.0; start_sample = start, fade)
    @test !diverged
    fallback = findfirst(r -> r.status.fell_back, results)
    @test fallback !== nothing
    @test results[fallback].status.released
    @test all(==(VT_FALLBACK), results[fallback].reasons)
    @test !results[fallback].status.vector_tracking_active
    reseed = findfirst(r -> r.status.seeded, results)
    @test reseed !== nothing && reseed > fallback
    @test results[end].status.vector_tracking_active
    @test all(sat -> sat.state.vector_controlled, rx.sats)
end

@testset "A fallback releases a member that missed its epoch" begin
    # As above, but satellite 7, not faded, reaches the tracking_loop 190 ms late from just
    # before the epoch the filter falls back at: the others are past the next epoch by
    # then, so the update runs without it — and it is not stale yet. It is released all
    # the same, and its scalar loop tracks it until the filter seeds anew.
    rx = PipelineReceiver(; num_sats = 8, nav_filter_config = NavFilterConfig(; measurement_deficit_timeout = 1.0s),
        tracking_loop_kw = (; min_measurement_cn0 = 35dBHz))
    results, start, diverged = run_pipeline!(rx, 30.0)
    @test !diverged && results[end].status.vector_tracking_active
    t_start = start / 4e6
    fade(t, i) = t_start + 0.5 <= t <= t_start + 2.5 && i <= 6 ? 0.25 : 1.0
    # The update that coasted to the timeout is the last before the fallback.
    pause_start = Ref(Inf)
    paused(t, i) = begin
        if isinf(pause_start[]) && rx.vt.measurement_deficit_duration >= 0.95s
            pause_start[] = t + 0.05
        end
        i == 7 && pause_start[] <= t <= pause_start[] + 0.19
    end
    lagging = []
    on_tick(sample) = push!(lagging, (; t = sample / 4e6, status = rx.vt.status,
        in_loop = rx.vt.groups[1].slots[7].vector_controlled))
    results, _, diverged = run_pipeline!(rx, 6.0; start_sample = start, fade, paused, on_tick)
    @test !diverged
    fallback = findfirst(r -> r.status.fell_back, results)
    @test fallback !== nothing
    # Satellite 7 too, which sat the update out.
    @test all(==(VT_FALLBACK), results[fallback].reasons)
    reseed = findfirst(r -> r.status.seeded, results)
    @test reseed !== nothing && reseed > fallback
    # No satellite is in the loop while the scalar solve is in control.
    scalar = filter(l -> !l.status.vector_tracking_active, lagging)
    @test !isempty(scalar)
    @test all(l -> l.status.num_vector_tracking_members == 0 && !l.in_loop, scalar)
    @test results[end].status.vector_tracking_active
    @test all(sat -> sat.state.vector_controlled, rx.sats)
end

@testset "From integrations alone, under a feedback delay" begin
    # A 20 ms navigation filter update and the delay-compensated inner loop, the commands applied
    # 15 ms after the integration that computed them: each satellite sizes its corrections
    # for its own application sample.
    kw = (; num_sats = 8, inner = DelayCompensatedTrackingLoop(), tracking_loop_kw = (; navigation_update_interval = 20ms))
    rx0 = PipelineReceiver(; kw...)
    results0, _, diverged0 = run_pipeline!(rx0, 33.0)
    @test !diverged0
    rx = PipelineReceiver(; kw..., delay_integrations = 15)
    results, _, diverged = run_pipeline!(rx, 33.0)
    @test !diverged
    seed = findfirst(r -> r.status.seeded, results)
    @test seed !== nothing
    tail = results[seed+250:end]
    tail0 = results0[findfirst(r -> r.status.seeded, results0)+250:end]
    @test all(r -> r.status.vector_tracking_active, tail)
    @test pipeline_errors(rx, tail) < 2 * pipeline_errors(rx0, tail0) + 0.5
    @test pipeline_code_errors(tail) < 2 * pipeline_code_errors(tail0) + 0.01
    # The feedback delay is the hardware's delay plus the wait for the next integration after the update.
    @test all(sat -> 0.015 <= ustrip(s, sat.state.discriminators.feedback_delay) <= 0.018, rx.sats)
end

@testset "A dropped satellite frees its slot for the next" begin
    rx = warm_pipeline()
    nav_processor = rx.vt
    start = WARM_PIPELINE.sample
    slots = nav_processor.groups[1].slots
    @test length(slots) == 8
    gone = pop!(rx.sats)
    pop!(rx.last_ends)
    gone_slot = slots[gone.state.slot_index]
    # Two update intervals without an integration: dropped, released as ineligible, its slot free with
    # its storage kept.
    rx.measuring[] = true
    results, sample, diverged = run_pipeline!(rx, 0.5; start_sample = start)
    @test !diverged
    @test !gone_slot.occupied
    @test any(r -> r.status.released, results)
    gone_report = get_satellite_report(rx.tracking_loop, GPSL1CA(), gone.decoder.prn)
    @test gone_report === nothing || gone_report.release_reason in (VT_INELIGIBLE, VT_NOT_RELEASED)
    @test all(r -> r.status.num_vector_tracking_members == 7, results[end-2:end])
    # A satellite never seen before takes the free slot: no slot is added, and its
    # decoder starts from nothing.
    decoders, _ = fixture_decoders(GPSL1CA())
    newcomer_decoder = decoders[9]
    newcomer = SimSat(GPSL1CA(), newcomer_decoder, rx.tracking_loop, rx.truth, sim_time(rx, sample);
        cn0_dbhz = 45.0, stream = LNAVStream(newcomer_decoder.data))
    newcomer.next_end_sample = next_code_period_end(newcomer, sample)
    push!(rx.sats, newcomer)
    push!(rx.last_ends, sample)
    results, sample, diverged = run_pipeline!(rx, 1.0; start_sample = sample)
    @test !diverged
    @test length(slots) == 8
    @test newcomer.state.slot_index == gone.state.slot_index
    @test gone_slot.occupied
    @test gone_slot.prn == newcomer_decoder.prn
    @test gone_slot.decoding.decoder.prn == newcomer_decoder.prn
    @test !TL.has_positioning_data(gone_slot.decoding.decoder)
    @test nav_processor.next_slot_generation == 9
    # Dropping, freeing and taking the slot over allocated nothing, and neither did the
    # warm integrations and updates around it.
    @test rx.allocated[] == 0
    @test all(r -> r.status.vector_tracking_active, results)
    # With every slot taken, one more satellite grows the group.
    another = SimSat(GPSL1CA(), gone.decoder, rx.tracking_loop, rx.truth, sim_time(rx, sample);
        cn0_dbhz = 45.0, stream = gone.stream)
    another.next_end_sample = next_code_period_end(another, sample)
    push!(rx.sats, another)
    push!(rx.last_ends, sample)
    rx.measuring[] = false
    _, _, diverged = run_pipeline!(rx, 0.3; start_sample = sample)
    @test !diverged
    @test length(slots) == 9
    @test another.state.slot_index == 9
end

@testset "A re-acquired satellite gets its slot and its decoded data back" begin
    rx = warm_pipeline()
    nav_processor = rx.vt
    lost = rx.sats[2]
    index = lost.state.slot_index
    prn = lost.decoder.prn
    # Lost for half a second, no integration at all: dropped and released.
    deleteat!(rx.sats, 2)
    deleteat!(rx.last_ends, 2)
    _, sample, diverged = run_pipeline!(rx, 0.5; start_sample = WARM_PIPELINE.sample)
    @test !diverged
    slot = nav_processor.groups[1].slots[index]
    @test !slot.occupied
    # Re-acquired: a fresh state on the same PRN, which registers on its old slot.
    next_slot_generation = nav_processor.next_slot_generation
    reacquired = SimSat(GPSL1CA(), lost.decoder, rx.tracking_loop, rx.truth, sim_time(rx, sample);
        cn0_dbhz = 45.0, stream = lost.stream)
    reacquired.next_end_sample = next_code_period_end(reacquired, sample)
    push!(rx.sats, reacquired)
    push!(rx.last_ends, sample)
    results, _, diverged = run_pipeline!(rx, 14.0; start_sample = sample)
    @test !diverged
    @test nav_processor.next_slot_generation == next_slot_generation + 1
    @test reacquired.state.slot_index == index
    @test slot.occupied && slot.prn == prn
    # Its decoder restarted its sync but kept what it had decoded, so once the bit clock
    # has found the edges again the next subframe makes it ready — not a whole frame —
    # and the filter takes it back.
    @test slot.snapshot.positioning_ready
    @test reacquired.state.vector_controlled
    @test results[end].status.num_vector_tracking_members == length(rx.sats)
    @test all(r -> r.status.vector_tracking_active, results)
end

@testset "Satellites stepped past an epoch before it is pending rejoin the next" begin
    # Six of the eight satellites restart, as after a fallback, while the epoch they
    # left waits for a seventh, whose integrations the host holds back. They register past
    # that epoch and are not due at it. When the update runs without them, an epoch late,
    # they are past the next epoch as well: the host steps them before the satellite
    # that runs the update. They must not be locked out of the epochs after.
    rx = warm_pipeline()
    nav_processor = rx.vt
    function step_ticks!(sample, duration, sats)
        stop = sample + round(Int, duration * ustrip(Hz, SIM_FS))
        while sample < stop
            sample += SAMPLES_PER_MS
            foreach(i -> step_satellite!(rx, i, sample), sats)
        end
        sample
    end
    held, restarting = 7, 1:6
    others = setdiff(eachindex(rx.sats), held)
    sample = step_ticks!(WARM_PIPELINE.sample, 0.05, eachindex(rx.sats))
    epoch = nav_processor.pending_epoch_index
    sample = step_ticks!(sample, 0.1, others)
    @test nav_processor.pending_epoch_index == epoch
    for i in restarting
        rx.sats[i].state = TL._registered(rx.sats[i].state, 0, 0)
    end
    sample = step_ticks!(sample, 0.07, others)
    @test nav_processor.last_update_epoch_index == epoch
    @test all(i -> pipeline_slots(rx)[i].first_epoch_index == epoch + 1, restarting)
    # The held-back satellite catches up. Half a second on, every satellite snapshots
    # every epoch, and the updates run as the epochs are crossed, not an epoch late.
    results, sample, diverged = run_pipeline!(rx, 0.5; start_sample = sample)
    @test !diverged
    @test nav_processor.last_update_epoch_index == fld(sample, round(Int, 0.1 * ustrip(Hz, SIM_FS)))
    @test all(slot -> slot.snapshot_epoch_index == nav_processor.last_update_epoch_index, pipeline_slots(rx))
    # Once the restarted satellites have decoded a subframe again, the filter measures
    # all eight.
    results, _, diverged = run_pipeline!(rx, 12.0; start_sample = sample)
    @test !diverged
    @test length(results) == 120
    tail = results[end-19:end]
    @test all(r -> r.status.vector_tracking_active && length(r.measured) == length(rx.sats), tail)
    @test pipeline_errors(rx, tail) < 3.0
end

@testset "A warm minute allocates nothing" begin
    rx = warm_pipeline()
    rx.measuring[] = true
    results, _, diverged = run_pipeline!(rx, 60.0; start_sample = WARM_PIPELINE.sample)
    @test !diverged
    @test length(results) == 600
    @test all(r -> r.status.vector_tracking_active, results)
    @test rx.allocated[] == 0
end

# ─────────────────────────────────────────────────────────────────────────────
# The host's bit clock and C/N₀ estimator, and pilot + data pairs.

using PositionVelocityTime: calc_uncorrected_transmit_time

# Per satellite, the transmit time of its latest snapshot minus the true one at that
# epoch, as a range (m).
function snapshot_range_errors(rx)
    nav_processor = rx.vt
    group = nav_processor.groups[1]
    map(rx.sats) do sat
        slot = group.slots[sat.state.slot_index]
        t = rx.truth.t0 + slot.snapshot_epoch_index * TL._update_interval_seconds(nav_processor)
        u_true = uncorrected_time(sat, first(true_transmit(sat, rx.truth, t)))
        (calc_uncorrected_transmit_time(TL._signal_observation(group.driver_signal, slot)) - u_true) *
            TL.SPEED_OF_LIGHT
    end
end

first_fix(results) = results[findfirst(r -> r.status.seeded, results)]

@testset "A pilot + data pair ranges on the pilot and decodes the data" begin
    rx = PipelineReceiver(; pilot = true)
    results, sample, diverged = run_pipeline!(rx, 36.0)
    @test !diverged
    tracking_loop = rx.tracking_loop
    group = rx.vt.groups[1]
    @test group.driver_signal isa GPSL1C_P && group.decoding_signal isa GPSL1CA
    # The data's bit clock synced and its bits decoded; the pilot's C/N₀ sets the lock.
    for sat in rx.sats
        slot = group.slots[sat.state.slot_index]
        @test slot.decoding.bit_synced
        @test TL.has_positioning_data(slot.decoding.decoder)
        @test slot.snapshot.measurement_ready && slot.snapshot.positioning_ready
        report = get_satellite_report(tracking_loop, GPSL1C_P(), sat.decoder.prn)
        @test report.bit_or_secondary_code_synced && report.vector_controlled
        @test ustrip(report.cn0) ≈ ustrip(estimate_cn0(sat.loop, 1ms)) atol = 1.0
        @test get_satellite_report(tracking_loop, GPSL1CA(), sat.decoder.prn) === nothing
        @test get_satellite_report(tracking_loop, GPSL1C_P(), sat.decoder.prn).release_reason == VT_NOT_RELEASED
    end
    # The first fix comes once every satellite's data is decoded, as on the data alone.
    seed = findfirst(r -> r.status.seeded, results)
    @test 26.0 < results[seed].time - rx.truth.t0 < 27.0
    @test position_error(rx, results[seed]) < 10.0
    tail = results[seed+50:end]
    @test all(r -> r.status.vector_tracking_active && r.status.num_vector_tracking_members == length(rx.sats), tail)
    @test pipeline_errors(rx, tail) < 3.0
    @test pipeline_code_errors(tail) < 0.2
    # The solution and the members are keyed by the driver.
    @test all(key -> first(key) == :GPSL1C_P, keys(get_vector_tracking_members(tracking_loop)))
    @test all(key -> first(key) == :GPSL1C_P, keys(get_navigation_solution(tracking_loop).observations))
    # Warm, a pair's integrations step without allocating.
    for sat in Iterators.flatten((rx.sats, rx.passengers))
        sizehint!(sat.loop.bit_synchronizer.soft_bits, 64)
    end
    rx.measuring[] = true
    _, _, diverged = run_pipeline!(rx, 2.0; start_sample = sample)
    @test !diverged
    @test rx.allocated[] == 0
end

@testset "A pair's transmit time is the data's own, on a code $(pilot ? "ten times longer" : "of its own")" for pilot in (false, true)
    # On a clean signal the snapshot's transmit time is the true one to within the
    # sample the integration ends on, although the pilot's code is ten data codes long: the
    # data's bit clock counts the bits, the pilot's replica places the epoch in
    # one. And the scalar fix is the one the data alone gives.
    rx = PipelineReceiver(; pilot, cn0_dbhz = 80.0, num_sats = 6)
    results, _, diverged = run_pipeline!(rx, 27.0)
    @test !diverged
    @test all(e -> abs(e) < 1.0, snapshot_range_errors(rx))
    @test position_error(rx, first_fix(results)) < 2.0
end

@testset "At an epoch the data's integration may come before or after the pilot's" begin
    # The data's integrations reach the tracking_loop 25 ms after the pilot's, more than one
    # 10 ms pilot integration late — or the pilot's 25 ms after the data's. Every epoch's
    # snapshot is the same either way, and so is every scalar fix up to the one that
    # seeds the filter; the commands take effect 30 ms after their integration, after the late
    # integrations, so the replicas do not depend on when the integrations are stepped. (The
    # satellites register in the order their first integrations arrive, so the solve sums
    # them in another order: the fixes agree to the solver's convergence. It stops at a
    # step of ~2 µm (PositionVelocityTime's `x_tol` of 1e-13 against the ~2e7 m clock
    # bias), so the rounding of the other order — which also depends on the BLAS
    # kernels the CPU gets — can leave the fixes a few µm apart; a snapshot that
    # differed would move them by far more than the 0.1 mm allowed.)
    kw = (; pilot = true, num_sats = 6, inner = DelayCompensatedTrackingLoop(), delay_integrations = 30)
    runs = map(((0, 0), (0, 25), (25, 0))) do (driver_lag_ms, passenger_lag_ms)
        rx = PipelineReceiver(; kw..., driver_lag_ms, passenger_lag_ms)
        results, _, diverged = run_pipeline!(rx, 28.0)
        @test !diverged
        results
    end
    seeds = map(results -> findfirst(r -> r.status.seeded, results), runs)
    @test seeds[1] !== nothing && allequal(seeds)
    for results in runs[2:end]
        @test all(zip(results[1:seeds[1]], runs[1][1:seeds[1]])) do (a, b)
            norm(a.pvt.position - b.pvt.position) < 1e-4 && Set(a.measured) == Set(b.measured)
        end
        @test all(zip(results[1:seeds[1]], runs[1][1:seeds[1]])) do (a, b)
            a.time == b.time
        end
    end
end

@testset "A data component almost half an update interval behind its pilot keeps its phase" begin
    # The data's integrations reach the tracking_loop 45 ms after the pilot's, at 100 ms update intervals,
    # the commands applied 50 ms after their integration, after the late integrations: up to five
    # 10 ms pilot integrations later, which a slot's history of half an update interval and one integration
    # holds, all of it in use. Every data integration in the loop is rotated by the phase the
    # residual PLL estimated for its span; none falls back to the host's soft bits. Five
    # integrations of delay are more than the delay-compensated loop holds at the 9 Hz its
    # PLL is capped to at 10 ms (`B_n T = 0.09`), so the inner loop runs at 7 Hz.
    rx = PipelineReceiver(; pilot = true, num_sats = 6, passenger_lag_ms = 45,
        inner = DelayCompensatedTrackingLoop(; wide_carrier_loop_bandwidth = 7.0Hz, narrow_carrier_loop_bandwidth = 7.0Hz),
        delay_integrations = 50)
    results, sample, diverged = run_pipeline!(rx, 28.0)
    @test !diverged
    @test findfirst(r -> r.status.seeded, results) !== nothing
    group = rx.vt.groups[1]
    slots = [group.slots[sat.state.slot_index] for sat in rx.sats]
    @test all(slot -> length(slot.bit_accumulator.prompt_history.spans) == 6, slots)
    dropped = Ref(0)
    results, _, diverged = run_pipeline!(rx, 4.0; start_sample = sample, on_tick = _ ->
        (dropped[] += count(slot -> slot.vector_controlled && !slot.bit_accumulator.from_edge, slots)))
    @test !diverged
    @test all(r -> r.status.vector_tracking_active && r.status.num_vector_tracking_members == length(rx.sats), results)
    @test dropped[] == 0
    @test all(slot -> slot.bit_accumulator.prompt_history.count == 6, slots)
    @test pipeline_errors(rx, results) < 3.0
end

@testset "The soft bits decode the same whenever the host drains them" begin
    # After every integration, as a loop process publishes them, or once per millisecond
    # of integrations, as Tracking.jl's `track!` leaves them for its consumer: the navigation processor
    # decodes exactly the bits each integration added, either way.
    runs = map((true, false)) do drain_per_integration
        rx = PipelineReceiver(; num_sats = 6, drain_per_integration)
        results, _, diverged = run_pipeline!(rx, 28.0)
        @test !diverged
        rx, results
    end
    (rx1, results1), (rx2, results2) = runs
    @test any(r -> r.status.seeded, results1)
    @test [r.pvt.position for r in results1] == [r.pvt.position for r in results2]
    for (a, b) in zip(rx1.vt.groups[1].slots, rx2.vt.groups[1].slots)
        @test a.decoding.decoder.num_bits_since_time_reference ==
              b.decoding.decoder.num_bits_since_time_reference
    end
end

@testset "The navigation processor reads the C/N₀ estimator the host configured: $name" for (name, cn0_estimator) in (
    ("moments", () -> MomentsCN0Estimator(; num_averaged_integrations = 100)),
    ("NWPR", () -> NWPRCN0Estimator()),
)
    rx = PipelineReceiver(; num_sats = 6, cn0_estimator)
    results, _, diverged = run_pipeline!(rx, 28.0)
    @test !diverged
    @test any(r -> r.status.seeded, results)
    for sat in rx.sats
        @test sat.loop.cn0_estimator isa typeof(cn0_estimator())
        report = get_satellite_report(rx.tracking_loop, GPSL1CA(), sat.decoder.prn)
        @test report.measurement_ready
        @test 40dBHz < report.cn0 < 50dBHz
    end
end

@testset "Before the noise reference is ready a satellite is out of lock" begin
    # The noise-referenced C/N₀ estimator reads -Inf dB-Hz until the host has a noise
    # density for the signal: every satellite decodes, but none is in lock, so there
    # is no fix until the reference is there.
    rx = PipelineReceiver(; num_sats = 6, noise_ready_after = 28.0)
    results, sample, diverged = run_pipeline!(rx, 27.9)
    @test !diverged
    @test all(r -> isempty(r.measured) && !r.status.seeded, results)
    for sat in rx.sats
        report = get_satellite_report(rx.tracking_loop, GPSL1CA(), sat.decoder.prn)
        @test report.bit_or_secondary_code_synced && !report.measurement_ready && !report.positioning_ready
        @test ustrip(report.cn0) == -Inf
        @test TL.has_positioning_data(get_decoder(rx.tracking_loop, GPSL1CA(), sat.decoder.prn))
    end
    results, _, diverged = run_pipeline!(rx, 1.0; start_sample = sample)
    @test !diverged
    @test any(r -> r.status.seeded, results)
end

@testset "One host loop drives $name" for (name, tracking_loop, pilot) in (
    ("a scalar loop on pairs", ScalarTrackingLoop(ThirdOrderAssistedBilinearLF), true),
    ("a scalar loop on plain signals", DelayCompensatedTrackingLoop(), false),
    ("the vector loop on plain signals", nothing, false),
    ("the vector loop on pairs", nothing, true),
)
    # `pipeline_integration!` calls the same functions on every integration of every signal,
    # whichever tracking_loop it was given.
    rx = PipelineReceiver(; num_sats = 4, pilot, tracking_loop)
    results, _, diverged = run_pipeline!(rx, 3.0)
    @test !diverged
    if rx.tracking_loop isa VectorTrackingLoop
        @test length(results) == 30
    else
        @test isempty(results)
        @test get_navigation_solution(rx.tracking_loop) === nothing
        @test get_navigation_update_index(rx.tracking_loop) === nothing
    end
end
