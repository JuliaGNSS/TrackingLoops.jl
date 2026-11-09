# Every kind of navigation filter update allocates nothing once its buffers have grown: the
# scalar solve, a running update, a release, a rejoin, the fallback, and a re-seed from
# a fresh scalar fix, for one constellation and for two, with the navigation processor filled by hand
# (`vector_simulation.jl`). The pipeline's integrations and updates, next_slot_generation and freed
# slots are checked in `vector_pipeline.jl`.

# Fill every channel's slot for the epoch at `sample`, as `run_update!` does, then
# measure the update alone.
function measure_navigation(rx::SimReceiver, sample; fill! = fill_slot!)
    nav_processor = rx.vt
    nav_processor.pending_epoch_index = round(Int, sample / (rx.nominal_ms * SAMPLES_PER_MS))
    for (channels, group) in zip(rx.channels, rx.groups), (i, sat) in enumerate(channels)
        fill!(group.slots[i], sat, sample, nothing, nav_processor)
    end
    now = sample / ustrip(Hz, SIM_FS)
    @allocated TL._run_navigation_update!(nav_processor, now)
end

# The satellites apply the latest update, as they would on their next integration.
function apply_feedback!(rx::SimReceiver, sample)
    for (channels, group) in zip(rx.channels, rx.groups), (i, sat) in enumerate(channels)
        sat.state = TL._apply_nav_filter_feedback(rx.vt, group, group.slots[i], sat.state,
            feedback_integration(sat, sample), sim_nco_history(sat, nothing), Int64(sample))
    end
end

@testset "Navigation filter updates are allocation-free, $(length(signals)) signal group(s)" for signals in (
    (GPSL1CA(),),
    (GPSL1CA(), GalileoE1B()),
)
    samples_per_update = 100 * SAMPLES_PER_MS
    scalar = SimReceiver(; signals, nav_filter_config = nothing)
    _, sample, _ = run_simulation!(scalar, 3)
    @test measure_navigation(scalar, sample + samples_per_update) == 0

    rx = SimReceiver(; signals)
    _, sample, _ = run_simulation!(rx, 20)
    @test rx.vt.vector_tracking_active
    sample += samples_per_update
    @test measure_navigation(rx, sample) == 0
    apply_feedback!(rx, sample)
    # A skipped epoch rebuilds the process model in place.
    sample += 2samples_per_update
    @test measure_navigation(rx, sample) == 0
    @test rx.vt.nav_filter.process_model.propagation_interval == 0.2s
    apply_feedback!(rx, sample)

    slot = rx.group.slots[2]
    sample += samples_per_update
    @test measure_navigation(rx, sample; fill! = (v, sat, e, l, nav_processor) ->
        (fill_slot!(v, sat, e, l, nav_processor); v === slot && drop_slot!(v))) == 0
    @test slot.release_reason == VT_INELIGIBLE
    apply_feedback!(rx, sample)
    sample += samples_per_update
    @test measure_navigation(rx, sample) == 0
    apply_feedback!(rx, sample)
    @test rx.sats[2].state.vector_controlled

    unlocked!(v, sat, e, l, nav_processor) = (fill_slot!(v, sat, e, l, nav_processor); set_snapshot!(v; measurement_ready = false, positioning_ready = false))
    rx.vt.measurement_deficit_duration = 10.0s
    sample += samples_per_update
    @test measure_navigation(rx, sample; fill! = unlocked!) == 0
    @test !rx.vt.vector_tracking_active
    apply_feedback!(rx, sample)
    sample += samples_per_update
    @test measure_navigation(rx, sample; fill! = unlocked!) == 0
    apply_feedback!(rx, sample)

    sample += samples_per_update
    @test measure_navigation(rx, sample) == 0
    @test rx.vt.vector_tracking_active
    @test get_navigation_status(rx.tracking_loop).seeded
end

@testset "Navigation filter updates are allocation-free with $name" for (name, kw) in (
    ("the atmospheric corrections", (; atmosphere = true)),
    ("two bands", (; signals = (GPSL1CA(), GPSL2CM()), range_biases = (0.0, 4.0))),
)
    samples_per_update = 100 * SAMPLES_PER_MS
    scalar = SimReceiver(; kw..., nav_filter_config = nothing)
    _, sample, _ = run_simulation!(scalar, 3)
    @test measure_navigation(scalar, sample + samples_per_update) == 0
    rx = SimReceiver(; kw...)
    _, sample, _ = run_simulation!(rx, 20)
    @test rx.vt.vector_tracking_active
    @test measure_navigation(rx, sample + samples_per_update) == 0
end

@testset "Updates with a decoded GGTO are allocation-free" begin
    # Real Galileo satellites broadcast the GGTO and the fixtures do not, so it is set by
    # hand. Reading it allocates on Julia 1.10, which GNSSDecoder does not check for
    # allocations. The allocation-free loop process is built with juliac on 1.12 or later.
    # Here the GGTO also ties the Galileo clock to the GPS one.
    for nav_filter_config in (nothing, NavFilterConfig())
        rx = SimReceiver(; signals = (GPSL1CA(), GalileoE1B()), num_sats = (3, 1), nav_filter_config)
        galileo = only(rx.channels[2])
        galileo.decoder = with_zero_ggto(galileo.decoder)
        _, sample, _ = run_simulation!(rx, 20)
        @test rx.vt.vector_tracking_active == !isnothing(nav_filter_config)
        isnothing(nav_filter_config) ||
            @test !isempty(rx.vt.buffers.used_columns.constraints)
        @test measure_navigation(rx, sample + 100 * SAMPLES_PER_MS) == 0 skip = VERSION < v"1.11"
    end
end

@testset "A satellite applies an update without allocating" begin
    rx = SimReceiver()
    _, sample, _ = run_simulation!(rx, 5)
    sample += 100 * SAMPLES_PER_MS
    measure_navigation(rx, sample)
    group = rx.group
    sat = rx.sats[1]
    slot = group.slots[1]
    post_correlation_state = feedback_integration(sat, sample)
    nco_history = sim_nco_history(sat, nothing)
    state = sat.state
    apply_feedback(state) = @allocated TL._apply_nav_filter_feedback(rx.vt, group, slot, state, post_correlation_state, nco_history, Int64(sample))
    apply_feedback(state)
    @test apply_feedback(state) == 0
end
