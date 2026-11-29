# The loop model of GNSSReceiver's delay-aware tests: a carrier whose phase
# error advances by `2π (f_true − w) Δt` per integration under the replica command `w`,
# the command the tracking_loop issues, applied `d` integrations after the integration that
# produced it.
const LOOP_SIGNAL = GPSL1CA()
const LOOP_FS = 4e6Hz
const LOOP_N = 4000

# The delay a loop tolerates shrinks as its bandwidth grows: at 18 Hz the
# conventional loop holds through about 20 integrations of delay, at its default 50 Hz
# wide bandwidth through three. The delay tests run the loops at 75 Hz, wide and
# narrow, where the conventional loop holds through 4 integrations and 5 make it
# limit-cycle, while the delay-compensated loop holds through 5 and not through 6.
# Without an FLL it holds through 4: at 5 it still rings after 1800 integrations,
# and its pull-in transient nears the ±π/2 edge.
const WIDE_LOOP = (;
    wide_carrier_loop_bandwidth = 75.0Hz,
    narrow_carrier_loop_bandwidth = 75.0Hz,
)

# The delay-compensated loop pulls in at the narrow bandwidth by default; the
# conventional loop configured alike is the loop it extends.
const NCO_REFERENCED_WIDE = (; wide_carrier_loop_bandwidth = 18.0Hz)

loop_epl(late, prompt, early) =
    EarlyPromptLateCorrelatorBank(SVector{3,ComplexF64}(late, prompt, early), 0.5)

function simulate_delayed_loop(tracking_loop, d; f_true = 130.0, handover = 100.0, phi0 = 0.8, steps = 600)
    code_doppler = handover * Hz * get_chip_rate_to_center_frequency_ratio(LOOP_SIGNAL)
    state = init_loop_state(tracking_loop, LOOP_SIGNAL, handover * Hz, code_doppler)
    timeline = NCOTimeline()
    reset_timeline!(timeline, handover * Hz, code_doppler)
    dt = LOOP_N / ustrip(Hz, LOOP_FS)
    phase = phi0
    phases = Float64[]
    nco_history = Float64[]
    previous_prompt = complex(0.0, 0.0)
    for k = 0:steps-1
        a = k * LOOP_N
        b = a + LOOP_N
        w = ustrip(Hz, get_nco_command(timeline, a).carrier_doppler)
        mean_phase = phase + π * (f_true - w) * dt
        phase += 2π * (f_true - w) * dt
        # In radians, folded as the Costas discriminator reads it.
        push!(phases, 2π * TrackingLoops.wrap_phase_error(mean_phase / 2π))
        push!(nco_history, w)
        p = cis(mean_phase)
        output = CorrelatorBankOutput(loop_epl(0.5p, p, 0.5p), LOOP_N, b)
        application_sample_index = Int64(b + d * LOOP_N)
        post_correlation_state = processed_state(LOOP_SIGNAL, output.correlator_bank, previous_prompt, output, 1, LOOP_FS; prn = 1)
        state, carrier, code = step_loop!(tracking_loop, state, post_correlation_state, timeline, application_sample_index)
        previous_prompt = p
        schedule_command!(timeline, application_sample_index, carrier, code)
        advance_timeline!(timeline, b - LOOP_N)
    end
    phases, nco_history
end

@testset "With no delay the delay-compensated loop is the conventional loop" begin
    conventional =
        simulate_delayed_loop(ScalarTrackingLoop(ThirdOrderAssistedBilinearLF; NCO_REFERENCED_WIDE...), 0; steps = 1200)
    referenced = simulate_delayed_loop(DelayCompensatedTrackingLoop(), 0; steps = 1200)
    @test referenced[1] == conventional[1]
    @test referenced[2] == conventional[2]
    control = simulate_delayed_loop(DelayCompensatedTrackingLoop(; compensate_delay = false), 0; steps = 1200)
    @test control[2] == conventional[2]
    @test all(abs.(referenced[1][900:end]) .< 0.2)
    @test all(abs.(referenced[2][900:end] .- 130.0) .< 1.0)
    # Without an FLL too.
    conventional = simulate_delayed_loop(
        ScalarTrackingLoop(ThirdOrderBilinearLF; NCO_REFERENCED_WIDE...), 0; steps = 1200)
    referenced = simulate_delayed_loop(DelayCompensatedTrackingLoop(ThirdOrderBilinearLF), 0; steps = 1200)
    @test referenced[1] == conventional[1]
    @test referenced[2] == conventional[2]
end

@testset "The delay-compensated loop with $CA holds lock through $d integrations of delay" for
        (CA, max_delay) in ((ThirdOrderAssistedBilinearLF, 5), (ThirdOrderBilinearLF, 4)), d in 1:max_delay
    phases, nco_history = simulate_delayed_loop(DelayCompensatedTrackingLoop(CA; WIDE_LOOP...), d; steps = 2000)
    @test all(abs.(phases[1800:end]) .< 0.05)
    @test all(abs.(nco_history[1800:end] .- 130.0) .< 0.3)
    # The pull-in transient stays clear of the ±π/2 edge where the BPSK
    # discriminator slips.
    @test maximum(abs.(phases[100:end])) < 1.4
end

@testset "The default loop holds lock through three integrations of delay" begin
    phases, nco_history = simulate_delayed_loop(ScalarTrackingLoop(), 3; steps = 1200)
    @test all(abs.(phases[1100:end]) .< 0.05)
    @test all(abs.(nco_history[1100:end] .- 130.0) .< 0.3)
end

@testset "The conventional loop and the negative control limit-cycle at five integrations of delay" begin
    for tracking_loop in (
        ScalarTrackingLoop(ThirdOrderAssistedBilinearLF; WIDE_LOOP...),
        DelayCompensatedTrackingLoop(; compensate_delay = false, WIDE_LOOP...),
        ScalarTrackingLoop(ThirdOrderBilinearLF; WIDE_LOOP...),
        DelayCompensatedTrackingLoop(ThirdOrderBilinearLF; compensate_delay = false, WIDE_LOOP...),
    )
        phases, nco_history = simulate_delayed_loop(tracking_loop, 5; steps = 1200)
        tail = nco_history[600:end] .- 130.0
        @test sqrt(sum(abs2, tail) / length(tail)) > 20
        @test maximum(abs.(phases[600:end])) > 1.0
    end
end

@testset "Estimator state construction and reset" begin
    tracking_loop = DelayCompensatedTrackingLoop()
    state = init_loop_state(tracking_loop, GPSL1CA(), 1234.0Hz, 0.8Hz)
    @test state isa ScalarLoopState
    @test state.initial_carrier_doppler == 1234.0Hz
    # The delay-compensated loop pulls in at the narrow bandwidth by default.
    @test state.bandwidths.wide_carrier == 18.0Hz
    @test state.bandwidths.narrow_carrier == 18.0Hz
    @test state.bandwidths.fll_assist == 5.0Hz
    @test get_carrier_loop_stage(state) == FLL_ASSISTED_PLL
    @test state.carrier_loop_filter isa ThirdOrderAssistedBilinearLF
    @test !TrackingLoops._has_span(state.last_prompt_span)
    unassisted = init_loop_state(DelayCompensatedTrackingLoop(ThirdOrderBilinearLF), GPSL1CA(), 0.0Hz, 0.0Hz)
    @test unassisted.carrier_loop_filter isa ThirdOrderBilinearLF
    @test get_carrier_loop_stage(unassisted) == WIDE_PLL
    narrow = DelayCompensatedTrackingLoop(;
        wide_carrier_loop_bandwidth = 30.0Hz,
        narrow_carrier_loop_bandwidth = 12.0Hz,
        fll_assist_loop_bandwidth = 3.0Hz,
    )
    narrow_state = init_loop_state(narrow, GPSL1CA(), 0.0Hz, 0.0Hz)
    @test narrow_state.bandwidths.wide_carrier == 30.0Hz
    @test narrow_state.bandwidths.narrow_carrier == 12.0Hz
    @test narrow_state.bandwidths.fll_assist == 3.0Hz
    # The loop's bandwidths for a signal, the unset ones at its defaults, are its states'.
    @test get_loop_bandwidths(narrow, GPSL1CA()) ===
          LoopBandwidths(30.0Hz, 12.0Hz, 3.0Hz, default_code_loop_bandwidth(GPSL1CA())) ===
          get_loop_bandwidths(narrow_state)
    @test get_loop_bandwidths(ScalarTrackingLoop(), GPSL1CA()) === LoopBandwidths(GPSL1CA())
    # The delay-compensated loop reports the narrow PLL bandwidth it pulls in at.
    @test get_loop_bandwidths(DelayCompensatedTrackingLoop(), GPSL1CA()) ===
          get_loop_bandwidths(init_loop_state(DelayCompensatedTrackingLoop(), GPSL1CA(), 0.0Hz, 0.0Hz))
    reset_state = reinit_loop_state(narrow, narrow_state, 50.0Hz, 0.03Hz)
    @test reset_state.initial_carrier_doppler == 50.0Hz
    @test reset_state.bandwidths.narrow_carrier == 12.0Hz
    @test reset_state.carrier_loop_filter == ThirdOrderAssistedBilinearLF()
    conv = init_loop_state(ScalarTrackingLoop(ThirdOrderAssistedBilinearLF), GalileoE1B(), 0.0Hz, 0.0Hz)
    @test conv isa ScalarLoopState
    @test conv.bandwidths.wide_carrier ==
          default_wide_carrier_loop_bandwidth(GalileoE1B()) == 50.0Hz
    @test conv.bandwidths.narrow_carrier ==
          default_narrow_carrier_loop_bandwidth(GalileoE1B()) == 18.0Hz
    @test conv.bandwidths.fll_assist ==
          default_fll_assist_loop_bandwidth(GalileoE1B()) == 5.0Hz
    @test get_carrier_loop_stage(conv) == FLL_ASSISTED_PLL
    # A carrier filter without an FLL path starts at the wide PLL.
    @test get_carrier_loop_stage(init_loop_state(ScalarTrackingLoop(ThirdOrderBilinearLF), GPSL1CA(), 0.0Hz, 0.0Hz)) ==
          WIDE_PLL
    @test typeof(init_loop_state(ScalarTrackingLoop(), GPSL1CA(), 0.0Hz, 0.0Hz)) === typeof(conv)
    @test typeof(state) === typeof(conv)
    @test isbitstype(typeof(state))
    @test !TrackingLoops._has_span(conv.last_prompt_span)
    # The state records its driver by key, so it is of one type whatever the driver.
    @test conv.driver_key == TrackingLoops._signal_key(GalileoE1B()) != TrackingLoops._signal_key(GPSL1CA())
end

@testset "A tracking loop reports its carrier Doppler pull-in range" begin
    # FLL-assisted: the two-quadrant FLL's 1/(4T), at one code period by default.
    @test @inferred(calc_carrier_doppler_pull_in_range(ScalarTrackingLoop(), GPSL1CA())) ≈ 250.0Hz
    @test calc_carrier_doppler_pull_in_range(ScalarTrackingLoop(), GalileoE1B()) ≈ 62.5Hz
    @test calc_carrier_doppler_pull_in_range(DelayCompensatedTrackingLoop(), GPSL1CA()) ≈ 250.0Hz
    @test calc_carrier_doppler_pull_in_range(ScalarTrackingLoop(), GPSL1CA(), 2ms) ≈ 125.0Hz
    # Pure PLL: the wide PLL bandwidth, capped against T below the first null at 1/(2T).
    pll = ScalarTrackingLoop(ThirdOrderBilinearLF)
    @test calc_carrier_doppler_pull_in_range(pll, GPSL1CA()) ≈ 50.0Hz
    @test calc_carrier_doppler_pull_in_range(pll, GPSL1CA(), 20ms) ≈
          TrackingLoops.MAX_CARRIER_LOOP_BANDWIDTH_TIME_PRODUCT / 20ms
    @test calc_carrier_doppler_pull_in_range(pll, GPSL1CA(), 20ms) < 1 / (2 * 20ms)
    # The delay-compensated loop pulls in at its narrow PLL bandwidth.
    @test calc_carrier_doppler_pull_in_range(DelayCompensatedTrackingLoop(ThirdOrderBilinearLF), GPSL1CA()) ≈ 18.0Hz
end

@testset "Without an application sample index the delay-compensated loop is the conventional loop" begin
    # The software receiver's path: one fixed command per chunk and no application sample
    # sample, so the prediction branch is never entered.
    signal = LOOP_SIGNAL
    conventional = ScalarTrackingLoop(ThirdOrderAssistedBilinearLF; NCO_REFERENCED_WIDE...)
    referenced = DelayCompensatedTrackingLoop()
    conv_state = init_loop_state(conventional, signal, 100.0Hz, 0.1Hz)
    ref_state = init_loop_state(referenced, signal, 100.0Hz, 0.1Hz)
    carrier, code = 100.0, 0.1
    previous_prompt = complex(0.0, 0.0)
    for k = 1:300
        p = cis(0.3 + 0.002k)
        output = CorrelatorBankOutput(loop_epl(0.45p, p, 0.55p), LOOP_N, LOOP_N * k)
        post_correlation_state = processed_state(signal, output.correlator_bank, previous_prompt, output, 1, LOOP_FS)
        nco_history = ConstantNCOCommand(carrier * Hz, code * Hz)
        conv_state, conv_carrier, conv_code = step_loop!(conventional, conv_state, post_correlation_state, nco_history, nothing)
        ref_state, ref_carrier, ref_code = step_loop!(referenced, ref_state, post_correlation_state, nco_history, nothing)
        @test ref_carrier == conv_carrier
        @test ref_code == conv_code
        carrier, code = ustrip(Hz, conv_carrier), ustrip(Hz, conv_code)
        previous_prompt = p
    end
end

@testset "The negative control is the conventional loop at any delay" for d in (2, 4)
    conventional =
        simulate_delayed_loop(ScalarTrackingLoop(ThirdOrderAssistedBilinearLF; NCO_REFERENCED_WIDE...), d; steps = 300)
    control = simulate_delayed_loop(DelayCompensatedTrackingLoop(; compensate_delay = false), d; steps = 300)
    @test control == conventional
end

@testset "Resetting the conventional loop keeps its bandwidths" begin
    tracking_loop = ScalarTrackingLoop(ThirdOrderAssistedBilinearLF; code_loop_bandwidth = 0.5Hz)
    state = init_loop_state(tracking_loop, LOOP_SIGNAL, 0.0Hz, 0.0Hz)
    output = CorrelatorBankOutput(loop_epl(0.4, cis(0.2), 0.6), LOOP_N, LOOP_N)
    post_correlation_state = processed_state(LOOP_SIGNAL, output.correlator_bank, cis(0.1), output, 1, LOOP_FS)
    state, = step_loop!(tracking_loop, state, post_correlation_state, ConstantNCOCommand(0.0Hz, 0.0Hz), nothing)
    @test predict_frequency(state.carrier_loop_filter, 0.0s) != 0.0Hz
    reset = reinit_loop_state(tracking_loop, state, 42.0Hz, 0.02Hz)
    @test reset isa typeof(state)
    @test reset.initial_carrier_doppler == 42.0Hz
    @test reset.initial_code_doppler == 0.02Hz
    @test reset.carrier_loop_filter == ThirdOrderAssistedBilinearLF()
    @test reset.code_loop_filter == SecondOrderBilinearLF()
    @test reset.bandwidths.wide_carrier == state.bandwidths.wide_carrier
    @test reset.bandwidths.narrow_carrier == state.bandwidths.narrow_carrier
    @test reset.bandwidths.fll_assist == state.bandwidths.fll_assist
    @test reset.bandwidths.code == 0.5Hz
    @test state.last_prompt_span == TrackingLoops.IntegrationSpan(LOOP_N, LOOP_N)
    @test !TrackingLoops._has_span(reset.last_prompt_span)
    @test reset.driver_key == state.driver_key
    @test reset.staging === state.staging
end

@testset "$(nameof(typeof(tracking_loop))) is driven through the tracking_loop interface alone" for tracking_loop in (
    ScalarTrackingLoop(ThirdOrderAssistedBilinearLF),
    DelayCompensatedTrackingLoop(),
    VectorTrackingLoop(LOOP_SIGNAL),
    VectorTrackingLoop(LOOP_SIGNAL; scalar_loop = DelayCompensatedTrackingLoop()),
)
    # What a host calls, and nothing else: build, step an integration, reset.
    state = init_loop_state(tracking_loop, LOOP_SIGNAL, 100.0Hz, 0.0Hz)
    @test state isa typeof(init_loop_state(tracking_loop, LOOP_SIGNAL, 0.0Hz, 0.0Hz))
    output = CorrelatorBankOutput(loop_epl(0.5, 1.0, 0.5), LOOP_N, LOOP_N)
    # The integration names its satellite, which the vector loop's navigation processor needs.
    post_correlation_state = processed_state(LOOP_SIGNAL, output.correlator_bank, complex(0.0, 0.0), output, 1, LOOP_FS; prn = 5)
    stepped, carrier_doppler, code_doppler =
        @inferred step_loop!(tracking_loop, state, post_correlation_state, ConstantNCOCommand(100.0Hz, 0.0Hz), nothing)
    @test stepped isa typeof(state)
    @test carrier_doppler isa typeof(1.0Hz)
    @test code_doppler isa typeof(1.0Hz)
    @test @inferred(reinit_loop_state(tracking_loop, stepped, carrier_doppler, code_doppler)) isa
          typeof(state)
    # What it knows of the navigation solution: nothing, for a scalar loop.
    if tracking_loop isa VectorTrackingLoop
        @test get_navigation_update_index(tracking_loop) isa Int
        @test get_navigation_solution(tracking_loop) !== nothing
        @test get_satellite_report(tracking_loop, LOOP_SIGNAL, 5) isa SatelliteReport
    else
        @test get_navigation_solution(tracking_loop) === nothing
        @test get_navigation_status(tracking_loop) === nothing
        @test get_navigation_update_index(tracking_loop) === nothing
        @test get_navigation_elapsed_time(tracking_loop) === nothing
        @test get_satellite_report(tracking_loop, LOOP_SIGNAL, 5) === nothing
    end
end

@testset "$(nameof(typeof(tracking_loop))) leaves a passenger's integration to the host" for tracking_loop in (
    ScalarTrackingLoop(ThirdOrderAssistedBilinearLF),
    DelayCompensatedTrackingLoop(),
)
    # GPS L5: the pilot L5Q drives, the data component L5I rides along.
    driver, passenger = GPSL5Q(), GPSL5I()
    fs = 25e6Hz
    n = 25_000
    state = init_loop_state(tracking_loop, driver, 100.0Hz, 0.1Hz)
    output = CorrelatorBankOutput(loop_epl(0.5, 1.0, 0.5), n, n)
    post_correlation_state = processed_state(passenger, output.correlator_bank, complex(0.0), output, 1, fs; prn = 5)
    # The state unchanged, and the command in force…
    stepped, carrier, code = step_loop!(tracking_loop, state, post_correlation_state, ConstantNCOCommand(123.0Hz, 0.12Hz), nothing)
    @test stepped === state
    @test (carrier, code) == (123.0Hz, 0.12Hz)
    # …at the application sample.
    timeline = NCOTimeline()
    reset_timeline!(timeline, 100.0Hz, 0.1Hz)
    schedule_command!(timeline, 2n, 130.0Hz, 0.13Hz)
    @test step_loop!(tracking_loop, state, post_correlation_state, timeline, Int64(3n))[2:3] == (130.0Hz, 0.13Hz)
    @test step_loop!(tracking_loop, state, post_correlation_state, timeline, Int64(n))[2:3] == (100.0Hz, 0.1Hz)
    # Passenger integrations interleaved with the driver's leave its Doppler sequence as it
    # is, to the bit.
    function dopplers(with_passengers)
        state = init_loop_state(tracking_loop, driver, 100.0Hz, 0.1Hz)
        carrier, code = 100.0, 0.1
        previous_prompt = complex(0.0, 0.0)
        sequence = Tuple{typeof(1.0Hz),typeof(1.0Hz)}[]
        for k = 1:200
            p = cis(0.3 + 0.002k)
            output = CorrelatorBankOutput(loop_epl(0.45p, p, 0.55p), n, n * k)
            if with_passengers
                passenger_integration = processed_state(passenger, output.correlator_bank, complex(0.0), output, 1, fs)
                state, = step_loop!(tracking_loop, state, passenger_integration, ConstantNCOCommand(carrier * Hz, code * Hz), nothing)
            end
            post_correlation_state = processed_state(driver, output.correlator_bank, previous_prompt, output, 1, fs)
            state, c, d = step_loop!(tracking_loop, state, post_correlation_state, ConstantNCOCommand(carrier * Hz, code * Hz), nothing)
            push!(sequence, (c, d))
            carrier, code = ustrip(Hz, c), ustrip(Hz, d)
            previous_prompt = p
        end
        sequence, state
    end
    plain, plain_state = dopplers(false)
    interleaved, interleaved_state = dopplers(true)
    @test plain == interleaved
    @test plain_state == interleaved_state
    @test get_navigation_solution(tracking_loop) === nothing
end

# A scalar loop's discriminators for an integration without a command to compensate.
measured_discriminators(loop_state, post_correlation_state, nco_history; form_fll) =
    TrackingLoops._measure_discriminators(
        post_correlation_state,
        TrackingLoops._replica_command(post_correlation_state, nco_history),
        loop_state.last_prompt_span;
        form_fll,
    )

@testset "$(nameof(typeof(tracking_loop))) reads an integration of known sign four-quadrant" for tracking_loop in (
    ScalarTrackingLoop(ThirdOrderAssistedBilinearLF),
    DelayCompensatedTrackingLoop(),
)
    state = init_loop_state(tracking_loop, LOOP_SIGNAL, 0.0Hz, 0.0Hz)
    # The prompt 0.4 cycles ahead of the replica and of the previous prompt.
    output = CorrelatorBankOutput(loop_epl(0.5, cis(0.8π), 0.5), LOOP_N, LOOP_N)
    coherent_integration_time = LOOP_N / LOOP_FS
    discriminators(; kwargs...) = measured_discriminators(
        state,
        processed_state(LOOP_SIGNAL, output.correlator_bank, complex(1.0), output, 1, LOOP_FS; kwargs...),
        ConstantNCOCommand(0.0Hz, 0.0Hz);
        form_fll = true,
    )
    costas = discriminators()
    @test costas.carrier_phase_error ≈ -0.1
    @test costas.carrier_frequency_error ≈ -0.1 / coherent_integration_time
    four_quadrant = discriminators(; carrier_phase_polarity = 1)
    @test four_quadrant.carrier_phase_error ≈ 0.4
    @test four_quadrant.carrier_frequency_error ≈ 0.4 / coherent_integration_time
    # The prompt's sign negative: the error read around the inverted prompt.
    @test discriminators(; carrier_phase_polarity = -1).carrier_phase_error ≈ -0.1
end

@testset "$(nameof(typeof(tracking_loop))) reads the FLL over the time between the prompts' centres" for tracking_loop in (
    ScalarTrackingLoop(ThirdOrderAssistedBilinearLF),
    DelayCompensatedTrackingLoop(),
)
    # The prompt 0.1 cycles ahead of the previous one, integrated over `[0, LOOP_N)`; this
    # integration starts half an integration after the previous one ended.
    output = CorrelatorBankOutput(loop_epl(0.5, cis(0.2π), 0.5), LOOP_N, 5 * LOOP_N ÷ 2)
    coherent_integration_time = LOOP_N / LOOP_FS
    frequency_error(previous_span) = measured_discriminators(
        ScalarLoopState(init_loop_state(tracking_loop, LOOP_SIGNAL, 0.0Hz, 0.0Hz); last_prompt_span = previous_span),
        processed_state(LOOP_SIGNAL, output.correlator_bank, complex(1.0), output, 1, LOOP_FS),
        ConstantNCOCommand(0.0Hz, 0.0Hz);
        form_fll = true,
    ).carrier_frequency_error
    @test frequency_error(TrackingLoops.IntegrationSpan(LOOP_N, LOOP_N)) ≈ 0.1 / (1.5 * coherent_integration_time)
    # Without a previous integration, the integrations are taken to be back to back.
    @test frequency_error(TrackingLoops.IntegrationSpan()) ≈ 0.1 / coherent_integration_time
end

@testset "A phase error is folded into the PLL discriminator's range" begin
    # The Costas PLL reads ±1/4 cycle, the four-quadrant one ±1/2.
    @test @inferred(TrackingLoops.wrap_phase_error(0.3)) ≈ -0.2
    @test TrackingLoops.wrap_phase_error(0.1) == 0.1
    @test @inferred(TrackingLoops.wrap_phase_error(0.3; polarity = Int8(1))) ≈ 0.3
    @test TrackingLoops.wrap_phase_error(-0.3; polarity = -1) ≈ -0.3
    @test TrackingLoops.wrap_phase_error(0.7; polarity = 1) ≈ -0.3
end

@testset "$(nameof(typeof(tracking_loop))) drops the FLL at phase lock and then narrows" for tracking_loop in (
    ScalarTrackingLoop(ThirdOrderAssistedBilinearLF),
    DelayCompensatedTrackingLoop(),
)
    # The loop model of `simulate_delayed_loop` without delay: a 30 Hz handover error.
    state = init_loop_state(tracking_loop, LOOP_SIGNAL, 100.0Hz, 0.0Hz)
    dt = LOOP_N / ustrip(Hz, LOOP_FS)
    phase = 0.8
    carrier_command = 100.0
    previous_prompt = complex(0.0, 0.0)
    stages = CarrierLoopStage[]
    for k = 0:1499
        mean_phase = phase + π * (130.0 - carrier_command) * dt
        phase += 2π * (130.0 - carrier_command) * dt
        p = cis(mean_phase)
        output = CorrelatorBankOutput(loop_epl(0.5p, p, 0.5p), LOOP_N, LOOP_N * (k + 1))
        post_correlation_state = processed_state(LOOP_SIGNAL, output.correlator_bank, previous_prompt, output, 1, LOOP_FS)
        uses_fll = get_carrier_loop_stage(state) == FLL_ASSISTED_PLL
        # The FLL discriminator is formed only while the loop uses it.
        discriminators = measured_discriminators(
            state,
            post_correlation_state,
            ConstantNCOCommand(carrier_command * Hz, 0.0Hz);
            form_fll = uses_fll,
        )
        uses_fll || @test discriminators.carrier_frequency_error == 0.0Hz
        state, carrier, = step_loop!(tracking_loop, state, post_correlation_state, ConstantNCOCommand(carrier_command * Hz, 0.0Hz), nothing)
        push!(stages, get_carrier_loop_stage(state))
        carrier_command = ustrip(Hz, carrier)
        previous_prompt = p
    end
    @test issorted(stages)
    # The delay-compensated loop pulls in at 18 Hz, more slowly than the conventional
    # loop's 50 Hz.
    @test FLL_ASSISTED_PLL < stages[900] && last(stages) == NARROW_PLL
    @test get_phase_lock_indicator(state) > 0.99 && is_phase_locked(state)
    @test abs(carrier_command - 130.0) < 0.1
    # A reset keeps the staging, a fresh state starts it over.
    reset = reinit_loop_state(tracking_loop, state, 130.0Hz, 0.0Hz)
    @test reset.staging == state.staging
    @test get_carrier_loop_stage(reset) == NARROW_PLL
    # Before the averages span their time the indicator is `NaN`: not locked.
    @test !is_phase_locked(init_loop_state(tracking_loop, LOOP_SIGNAL, 130.0Hz, 0.0Hz))
    @test get_carrier_loop_stage(init_loop_state(tracking_loop, LOOP_SIGNAL, 130.0Hz, 0.0Hz)) ==
          FLL_ASSISTED_PLL
end
