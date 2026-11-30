# Entry point of the `juliac --trim=safe` check (see `check.jl`): vector tracking from
# integrations alone, on the synthetic GPS L1 C/A satellites of `../vector_simulation.jl`
# that broadcast real navigation bits — bit sync, decoding, the scalar fix, the seed
# and a steady state through a partial outage — printed so the trimmed executable's
# output can be compared against a regular Julia session. It is the loop process's
# workload: `process_correlator_bank_output!` and `step_loop!` on every integration of every channel, and
# nothing else.
using TrackingLoops, GNSSSignals, StaticArrays, Unitful, LinearAlgebra
using TrackingLoops: default_cn0_estimator
using Unitful: Hz, dBHz, s, ms

include(joinpath(@__DIR__, "..", "post_correlation_helpers.jl"))
include(joinpath(@__DIR__, "..", "vector_simulation.jl"))

# Every channel's integrations that end within the millisecond ending at `sample`.
function step_channels!(rx, sample, outage::Bool)
    for (i, sat) in enumerate(rx.sats)
        sat.in_view = !(outage && i <= 2)
        step_satellite!(rx, i, sample)
    end
    nothing
end

# One `print` per value: a long `print(io, xs...)` is not specialised on its
# arguments' types, which leaves the call dynamic.
function report(io, update_index, pvt, status)
    print(io, "update ", update_index, ":")
    for x in (pvt.position.x, pvt.position.y, pvt.position.z, pvt.velocity.x,
        pvt.velocity.y, pvt.velocity.z,
        status.position_std.val, status.measurement_deficit_duration.val)
        print(io, " ", x)
    end
    print(io, " ", length(pvt.observations))
    print(io, " ", status.num_vector_tracking_members)
    print(io, " ", status.vector_tracking_active)
    print(io, " ", status.seeded)
    t = pvt.time
    t === nothing || print(io, " ", t.second)
    println(io)
end

# The noise reference as a hardware host fills it: one probe per redraw from the estimator's
# own `Xoshiro`, each dump's correlator outputs appended over its own sample count.
function report_noise(io)
    signal = GPSL1CA()
    estimator = CorrelatorNoiseDensityEstimator()
    for k = 1:20
        probe = TrackingLoops.draw_noise_probe(estimator, signal, 0.0Hz)
        correlator_outputs = SVector(
            complex(probe.code_phase / 1023, 1.0),
            complex(1.0, ustrip(Hz, probe.carrier_frequency) / 5000),
            complex(0.5, 0.5),
        )
        TrackingLoops.append_noise_correlator_outputs!(estimator, probe, correlator_outputs, 3990 + k, 4e6Hz)
        print(io, "noise ", k)
        print(io, " ", probe.prn)
        print(io, " ", probe.code_phase)
        print(io, " ", ustrip(Hz, probe.carrier_frequency))
        println(io)
    end
    print(io, "noise density ", ustrip(Hz^-1, TrackingLoops.get_noise_density(estimator)))
    println(io)
end

# Satellites started from a template state as Tracking.jl starts them, one copy each, for
# every C/N₀ estimator: each copy syncs and estimates on its own buffers.
function report_copies(io)
    signal = GPSL1CA()
    for cn0_estimator in (NoiseReferencedCN0Estimator(), MomentsCN0Estimator(), NoCN0Estimator())
        report_copies(io, PostCorrelationState(signal, 1; cn0_estimator))
    end
    report_copies(io, PostCorrelationState(signal, 1; cn0_estimator = NWPRCN0Estimator()))
end

function report_copies(io, template)
    for prn in (5, 6)
        state = reset_post_correlation!(copy(template); prn)
        for k = 1:(100 * prn)
            p = 2000.0 * (isodd(div(k - 1, 20)) ? -1.0 : 1.0)
            correlator_bank = EarlyPromptLateCorrelatorBank(SVector{3,ComplexF64}(0.5p, p, 0.5p), 0.5)
            state = process_correlator_bank_output!(state, CorrelatorBankOutput(correlator_bank, 4000, 4000k), 4e6Hz, 1e-6 / Hz, true)
        end
        print(io, "copy ", prn)
        print(io, " ", length(get_soft_bits(state)))
        print(io, " ", ustrip(uconvert(dBHz, estimate_cn0(state))))
        println(io)
    end
    print(io, "template ", length(get_soft_bits(template)))
    println(io)
end

function (@main)(args::Vector{String})::Cint
    io = Core.stdout
    rx = PipelineReceiver(Val(false))
    nav_processor = rx.tracking_loop.navigation_processor
    last_update = nav_processor.update_index
    sample = 0
    # 33 s: the first fix comes 26.2 s in; a two-second outage of two satellites late on.
    for _ = 1:33_000
        sample += SAMPLES_PER_MS
        t = sample / 4e6
        step_channels!(rx, sample, 29.0 <= t <= 31.0)
        if nav_processor.update_index != last_update
            last_update = nav_processor.update_index
            status = nav_processor.status
            (status.seeded || last_update % 20 == 0) && report(io, last_update, nav_processor.pvt, status)
        end
    end
    report_noise(io)
    report_copies(io)
    return 0
end
