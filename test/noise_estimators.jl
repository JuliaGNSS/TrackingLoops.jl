using Random: Xoshiro, randn
using StaticArrays: SMatrix
using Unitful: s, ms, ustrip, uconvert

# One dump of `n` samples of CN(0, σ²) noise despread by a ±1 code, as the three
# shapes a producer can report it in. `σ²` is the per-sample variance, so the
# density every one of them must land on is `σ²/f_s`.
function white_noise_dump(σ², n, seed)
    rng = Xoshiro(seed)
    accumulation = complex(0.0, 0.0)
    sample_power = 0.0
    for _ = 1:n
        x = sqrt(σ² / 2) * complex(randn(rng), randn(rng))
        code = rand(rng, (-1.0, 1.0))
        accumulation += x * code
        sample_power += abs2(x)
    end
    (; accumulation, sample_power)
end

# A hardware-style source that keeps no window: it reports no density and no
# squared-magnitude count, and relies on every interface default.
struct ExternalOnlyNoiseDensityEstimator <: AbstractNoiseDensityEstimator end

# A stand-in for a software backend: Tracking.jl implements `despread_noise!` for
# its downconvert-and-correlate backends; here it appends one power-monitor
# observation over the slice so the forwarding of `update_noise!` is observable.
struct FakeDespreadBackend end

function TrackingLoops.despread_noise!(
    ::FakeDespreadBackend,
    estimator,
    measurement,
    sample_range,
    context,
)
    slice = view(measurement, sample_range)
    append_noise_observation!(
        estimator,
        calc_noise_observation_from_samples(sum(abs2, slice), length(slice), 4e6Hz),
    )
end

@testset "The three noise builders land on the same N₀ scale" begin
    fs = 4e6Hz
    σ² = 3.0
    n = 4000

    # The power monitor is the low-variance builder — `M = n` squared magnitudes — so it pins
    # the scale on a single dump.
    d = white_noise_dump(σ², n, 20260806)
    from_samples = calc_noise_observation_from_samples(d.sample_power, n, fs)
    @test ustrip(Hz^-1, from_samples.noise_density) ≈ ustrip(Hz^-1, σ² / fs) rtol = 0.05
    @test from_samples.num_squared_magnitudes == n
    @test from_samples.duration ≈ uconvert(s, n / fs)
    @test from_samples.prn == 0

    # A single despread dump is one squared magnitude with 100 % relative error, so average
    # many before comparing.
    estimator = CorrelatorNoiseDensityEstimator(; window_duration = 10.0s)
    for seed = 1:400
        dump = white_noise_dump(σ², 400, seed)
        append_noise_observation!(estimator, calc_noise_observation(dump.accumulation, 400, fs))
    end
    @test ustrip(Hz^-1, get_noise_density(estimator)) ≈ ustrip(Hz^-1, σ² / fs) rtol = 0.15

    # Pre-summing is the same density, and reduces to the single-dump builder at M = 1.
    one_dump = calc_noise_observation(d.accumulation, n, fs; prn = 7)
    @test one_dump.prn == 7
    presummed = calc_noise_observation_from_correlator_powers(abs2(d.accumulation), 1, n, fs; prn = 7)
    @test presummed.noise_density == one_dump.noise_density
    @test presummed.num_squared_magnitudes == one_dump.num_squared_magnitudes
    @test presummed.duration == one_dump.duration
    @test presummed.prn == one_dump.prn

    # `code_amplitude` undoes a multi-level code's integer scale.
    scaled = calc_noise_observation(3.0 * d.accumulation, n, fs; code_amplitude = 3)
    @test ustrip(Hz^-1, scaled.noise_density) ≈ ustrip(Hz^-1, one_dump.noise_density)
    scaled_corr = calc_noise_observation_from_correlator_powers(
        abs2(3.0 * d.accumulation),
        1,
        n,
        fs;
        code_amplitude = 3,
    )
    @test ustrip(Hz^-1, scaled_corr.noise_density) ≈ ustrip(Hz^-1, one_dump.noise_density)

    # The sampling frequency may be spelled in any unit or number type.
    @test typeof(calc_noise_observation(d.accumulation, n, 4.0e3Hz * 1000)) ===
          typeof(calc_noise_observation(d.accumulation, n, fs))
end

@testset "Simultaneous squared magnitudes report their own span, not M times it" begin
    fs = 4e6Hz
    obs = calc_noise_observation_from_correlator_powers(3.0, 3, 3 * 4000, fs; duration = 4000 / fs)
    @test obs.num_squared_magnitudes == 3
    @test obs.duration ≈ uconvert(s, 4000 / fs)
    @test ustrip(Hz^-1, obs.noise_density) ≈ ustrip(Hz^-1, 3.0 / (3 * 4000 * fs))
    # The default duration assumes consecutive despreads.
    consecutive = calc_noise_observation_from_correlator_powers(3.0, 3, 3 * 4000, fs)
    @test consecutive.duration ≈ 3 * obs.duration
end

@testset "The noise window is bounded in time and weighted by M" begin
    fs = 4e6Hz
    estimator = CorrelatorNoiseDensityEstimator(; window_duration = 10.0ms)
    for k = 1:50
        append_noise_observation!(
            estimator,
            calc_noise_observation_from_samples(4000.0 * k, 4000, fs),
        )
    end
    @test length(estimator.observations) == 10
    # Equal `M`, so the plain mean of `k = 41 … 50`, i.e. 45.5 / f_s.
    @test ustrip(Hz^-1, get_noise_density(estimator)) ≈ ustrip(Hz^-1, 45.5 / fs)
    @test get_num_squared_magnitudes(estimator) == 10 * 4000

    # An observation longer than the window is still kept.
    long = CorrelatorNoiseDensityEstimator(; window_duration = 1.0ms)
    append_noise_observation!(long, calc_noise_observation_from_samples(1.0e5, 100_000, fs))
    @test length(long.observations) == 1
    @test get_noise_density(long) > zero(NoiseDensity)
    # ... and is replaced once a newer one covers the window on its own.
    append_noise_observation!(long, calc_noise_observation_from_samples(2.0e5, 100_000, fs))
    @test length(long.observations) == 1
    @test ustrip(Hz^-1, get_noise_density(long)) ≈ ustrip(Hz^-1, 2.0 / fs)

    # `M` makes observations from different producers combinable.
    mixed = CorrelatorNoiseDensityEstimator(; window_duration = 10.0s)
    append_noise_observation!(mixed, calc_noise_observation_from_samples(4000.0, 4000, fs))
    append_noise_observation!(
        mixed,
        calc_noise_observation_from_correlator_powers(4000.0 * 1000, 1, 4000, fs),
    )
    @test ustrip(Hz^-1, get_noise_density(mixed)) ≈
          ustrip(Hz^-1, (4000 * 1.0 + 1 * 1000.0) / 4001 / fs)
    @test get_num_squared_magnitudes(mixed) == 4001
end

@testset "CorrelatorNoiseDensityEstimator validates its configuration" begin
    estimator = CorrelatorNoiseDensityEstimator(;
        window_duration = 500ms,
        early_late_to_prompt_spacing = 2,
        carrier_dither = 1000Hz,
        rng = Xoshiro(3),
    )
    @test estimator.window_duration === 0.5s
    @test estimator.early_late_to_prompt_spacing === 2.0
    @test estimator.carrier_dither === 1000.0Hz
    @test estimator.rng == Xoshiro(3)
    @test CorrelatorNoiseDensityEstimator(; carrier_dither = 0.0Hz).carrier_dither == 0.0Hz
    @test_throws ArgumentError CorrelatorNoiseDensityEstimator(; window_duration = 0.0s)
    @test_throws ArgumentError CorrelatorNoiseDensityEstimator(; window_duration = -1.0ms)
    @test_throws ArgumentError CorrelatorNoiseDensityEstimator(; early_late_to_prompt_spacing = 0.0)
    @test_throws ArgumentError CorrelatorNoiseDensityEstimator(; carrier_dither = -1.0Hz)
end

@testset "An empty noise window has no density" begin
    estimator = CorrelatorNoiseDensityEstimator()
    @test get_noise_density(estimator) == zero(NoiseDensity)
    @test length(estimator.observations) == 0
    @test get_num_squared_magnitudes(estimator) == 0
    append_noise_observation!(
        estimator,
        calc_noise_observation_from_samples(4000.0, 4000, 4e6Hz),
    )
    @test get_noise_density(estimator) > zero(NoiseDensity)

    # The reader returns the density type, empty or not.
    D = noise_density_type(estimator)
    @test D === NoiseDensity
    @test Base.return_types(get_noise_density, (typeof(estimator),)) == [D]
    empty_one = CorrelatorNoiseDensityEstimator()
    @test @inferred(get_noise_density_and_status(empty_one)) == (zero(D), NOISE_WINDOW_EMPTY)
    density, status = @inferred get_noise_density_and_status(estimator)
    @test status == NOISE_DENSITY_READY
    @test density == get_noise_density(estimator)
end

@testset "A zero measured floor is not a floor to divide by" begin
    dead = CorrelatorNoiseDensityEstimator()
    append_noise_observation!(dead, calc_noise_observation_from_samples(0.0, 4000, 4e6Hz))
    D = noise_density_type(dead)
    @test get_noise_density(dead) == zero(D)
    @test @inferred(get_noise_density_and_status(dead)) == (zero(D), NOISE_DENSITY_INVALID)

    for bad in (NaN, Inf)
        e = CorrelatorNoiseDensityEstimator()
        append_noise_observation!(e, NoiseObservation(bad / 1.0Hz, 1, 1.0e-3s, Int16(1)))
        @test @inferred(get_noise_density_and_status(e)) == (zero(D), NOISE_DENSITY_INVALID)
    end
end

@testset "A noise observation lands whatever number type the producer used" begin
    f32 = calc_noise_observation(complex(1.0f0, 0.0f0), 4000, 4.0f6Hz)
    @test f32 isa NoiseObservation{NoiseDensity,typeof(1.0s)}
    e32 = CorrelatorNoiseDensityEstimator()
    append_noise_observation!(e32, f32)
    @test length(e32.observations) == 1
    @test ustrip(Hz^-1, get_noise_density(e32)) ≈ 6.25e-11 rtol = 1e-6

    mixed = calc_noise_observation_from_correlator_powers(1.0, 1, 4000, 4_000_000Hz; duration = 1ms)
    @test mixed isa NoiseObservation{NoiseDensity,typeof(1.0s)}
    @test mixed.duration === 1.0e-3s

    # A hand-assembled observation is retyped on append rather than dropped.
    hand = NoiseObservation(1.0f-10 / 1.0f0Hz, 1, 1.0f-3s, Int16(3))
    @test !(hand isa NoiseObservation{NoiseDensity,typeof(1.0s)})
    converted = convert(NoiseObservation{NoiseDensity,typeof(1.0s)}, hand)
    @test converted isa NoiseObservation{NoiseDensity,typeof(1.0s)}
    @test converted.prn == 3
    # Converting an already-canonical observation is the identity.
    @test convert(NoiseObservation{NoiseDensity,typeof(1.0s)}, converted) === converted
    ehand = CorrelatorNoiseDensityEstimator()
    append_noise_observation!(ehand, hand)
    @test length(ehand.observations) == 1
    @test ustrip(Hz^-1, get_noise_density(ehand)) ≈ 1.0e-10 rtol = 1e-6
end

@testset "The noise estimator is mutated in place, never rebuilt" begin
    estimator = CorrelatorNoiseDensityEstimator()
    obs = calc_noise_observation_from_samples(4000.0, 4000, 4e6Hz)
    @test append_noise_observation!(estimator, obs) === estimator
    for T in (CorrelatorNoiseDensityEstimator, NoiseObservation, TrackingLoops.NoiseUpdateContext)
        @test !ismutabletype(T)
    end
end

@testset "The noise window's running totals stay exact" begin
    # The cached sums must equal the walk they replace, including after thousands
    # of mixed-size appends and drops (the case the periodic refresh exists for).
    exact_span(e) = sum(o.duration for o in e.observations)
    exact_squared_magnitudes(e) = sum(o.num_squared_magnitudes for o in e.observations)
    exact_density(e) =
        sum(o.num_squared_magnitudes * o.noise_density for o in e.observations) / exact_squared_magnitudes(e)

    rng = Xoshiro(17)
    window = 50.0ms
    estimator = CorrelatorNoiseDensityEstimator(; window_duration = window)
    for i = 1:5000
        duration = uconvert(s, (rand(rng) < 0.05 ? 200.0 : 1.0) * rand(rng) * ms)
        append_noise_observation!(
            estimator,
            NoiseObservation(
                (1.0 + 5rand(rng)) * 1e-10 / 1.0Hz,
                rand(rng, 1:64),
                duration,
                Int16(rand(rng, 1:32)),
            ),
        )
        i % 500 == 0 || continue
        @test estimator.totals[].span ≈ exact_span(estimator) rtol = 1e-10
        @test estimator.totals[].num_squared_magnitudes == exact_squared_magnitudes(estimator)
        @test get_num_squared_magnitudes(estimator) == exact_squared_magnitudes(estimator)
        @test get_noise_density(estimator) ≈ exact_density(estimator) rtol = 1e-10
    end
    # Minimal, but never short of the configured span.
    @test estimator.totals[].span >= window
    @test estimator.totals[].span - first(estimator.observations).duration < window
end

@testset "Appending to and reading the noise window is allocation-free" begin
    # Two very different counts separate a per-push allocation (which would grow
    # a hundredfold) from a fixed per-call one of the measurement harness.
    function push_many(estimator, obs, n)
        for _ = 1:n
            append_noise_observation!(estimator, obs)
        end
        estimator
    end
    function read_many(estimator, n)
        d = get_noise_density(estimator)
        for _ = 1:n
            d = get_noise_density(estimator)
        end
        d
    end
    estimator = CorrelatorNoiseDensityEstimator()
    obs = calc_noise_observation_from_samples(4000.0, 4000, 4e6Hz)
    push_many(estimator, obs, 5_000)
    few = @allocated push_many(estimator, obs, 10_000)
    many = @allocated push_many(estimator, obs, 200_000)
    @test many == few
    @test few <= 128

    read_many(estimator, 100)
    few_reads = @allocated read_many(estimator, 1_000)
    many_reads = @allocated read_many(estimator, 10_000)
    @test many_reads == few_reads
    @test few_reads <= 128
end

@testset "The abstract noise estimator interface has no-op defaults" begin
    estimator = ExternalOnlyNoiseDensityEstimator()
    @test update_noise!(estimator, nothing, 1:10, nothing) === estimator
    obs = calc_noise_observation_from_samples(4000.0, 4000, 4e6Hz)
    @test append_noise_observation!(estimator, obs) === estimator
    @test get_noise_density(estimator) == zero(NoiseDensity)
    @test noise_density_type(estimator) === NoiseDensity
    @test isnothing(get_num_squared_magnitudes(estimator))
    @test get_noise_density_and_status(estimator) == (zero(NoiseDensity), NOISE_WINDOW_EMPTY)
    @test (GPSL1CA = CorrelatorNoiseDensityEstimator(), E1B = estimator) isa NoiseDensityEstimators
end

@testset "update_noise! forwards to the backend's despread_noise!" begin
    estimator = CorrelatorNoiseDensityEstimator()
    samples = fill(complex(1.0, 1.0), 8000)
    context = TrackingLoops.NoiseUpdateContext(GPSL1CA(), 3, FakeDespreadBackend())
    @test context.chunk_index == 3
    @test update_noise!(estimator, samples, 1:4000, context) === estimator
    @test length(estimator.observations) == 1
    # |x|² = 2 per sample ⇒ N₀ = 2 / f_s.
    @test ustrip(Hz^-1, get_noise_density(estimator)) ≈ 2 / 4e6
end

@testset "The noise reference pools a despread's correlator outputs" begin
    # Single antenna: the scalar power of the correlator outputs.
    correlator_outputs = SVector(1.0 + 1.0im, 2.0 + 0.0im, 0.0 - 3.0im)
    @test TrackingLoops._pool_correlator_outputs(correlator_outputs, NumAnts(1)) == 2.0 + 4.0 + 9.0
    # An array: the summed outer products, one dimension up.
    array_correlator_outputs = SVector(
        SVector(1.0 + 0.0im, 0.0 + 1.0im),
        SVector(2.0 + 0.0im, 1.0 + 0.0im),
        SVector(0.0 + 0.0im, 1.0 - 1.0im),
    )
    pooled = TrackingLoops._pool_correlator_outputs(array_correlator_outputs, NumAnts(2))
    @test pooled isa SMatrix{2,2,ComplexF64}
    @test pooled ≈ sum(t * t' for t in array_correlator_outputs)
    @test pooled ≈ pooled'

    # One despread of 4000 samples with three correlators: the pooled power over all their
    # samples, spanning the despread's duration, under the PRN it used.
    signal = GPSL1CA()
    despread = NoiseDespread(NoiseProbe(signal, 7, 0.0, 1.023e6Hz, 0.0Hz), 1:4000, 4e6Hz)
    estimator = CorrelatorNoiseDensityEstimator()
    @test append_despread_noise!(estimator, despread, correlator_outputs) === estimator
    observation = only(estimator.observations)
    @test observation.noise_density ≈ (2.0 + 4.0 + 9.0) / (3 * 4000 * 4e6Hz)
    @test observation.num_squared_magnitudes == 3
    @test observation.duration ≈ 1.0e-3s
    @test observation.prn == 7
    array = CorrelatorNoiseDensityEstimator(; num_ants = NumAnts(2))
    append_despread_noise!(array, despread, array_correlator_outputs)
    @test only(array.observations).noise_density ≈ pooled / (3 * 4000 * 4e6Hz)

    # Three correlators `early_late_to_prompt_spacing` apart, one column per antenna.
    correlator_bank = get_noise_correlator_bank(CorrelatorNoiseDensityEstimator(; early_late_to_prompt_spacing = 2.0))
    @test correlator_bank isa EarlyPromptLateCorrelatorBank
    @test NumAnts(correlator_bank) === NumAnts(1)
    @test correlator_bank.preferred_early_late_to_prompt_spacing == 2.0
    @test NumAnts(get_noise_correlator_bank(array)) === NumAnts(2)
end

# Sums what a host reads off each planned despread, so the plan's iteration can be
# checked for allocations.
function sum_noise_despreads(estimator, signal, sample_range, fs, f_if)
    total = 0.0
    for despread in noise_despreads(estimator, signal, sample_range, fs, f_if)
        total += length(despread.sample_range) + despread.probe.code_phase
        total += ustrip(Hz, despread.probe.carrier_frequency)
    end
    total
end

function allocations_of_noise_despreads(estimator, signal, sample_range, fs, f_if)
    sum_noise_despreads(estimator, signal, sample_range, fs, f_if)
    @allocated sum_noise_despreads(estimator, signal, sample_range, fs, f_if)
end

@testset "noise_despreads plans the reference's despreads" begin
    signal = GPSL1CA()
    fs = 4e6Hz
    f_if = 100.0Hz

    # 10 ms at 4 MHz is ten code periods: ten equal, contiguous despreads of
    # one PRN, each drawing its code phase, then its carrier, from the estimator's rng.
    estimator = CorrelatorNoiseDensityEstimator(; rng = Xoshiro(3))
    despreads = collect(noise_despreads(estimator, signal, 101:40100, fs, f_if))
    @test length(despreads) == 10
    @test [d.sample_range for d in despreads] == [s:(s+3999) for s in 101:4000:36101]
    @test all(d -> d.probe.prn == 1 && d.probe.signal === signal, despreads)
    @test all(d -> d.probe.code_frequency == get_chip_rate(signal), despreads)
    @test all(d -> d.sampling_frequency === fs, despreads)
    rng = Xoshiro(3)
    for d in despreads
        @test d.probe.code_phase == rand(rng) * 1023
        @test d.probe.carrier_frequency == f_if + (2 * rand(rng) - 1) * 5000.0Hz
    end
    @test all(d -> 0 <= d.probe.code_phase < 1023, despreads)
    @test all(d -> abs(d.probe.carrier_frequency - f_if) <= 5000.0Hz, despreads)

    # Uneven slices still cover every sample once: 2.5 code periods round to three
    # despreads.
    despreads = collect(noise_despreads(estimator, signal, 1:10001, fs, f_if))
    @test [d.sample_range for d in despreads] == [1:3333, 3334:6667, 6668:10001]

    # A slice shorter than the code still yields one despread; an empty one none, and
    # at most one per sample.
    @test length(noise_despreads(estimator, signal, 1:400, fs, f_if)) == 1
    @test isempty(noise_despreads(estimator, signal, 5:4, fs, f_if))
    @test length(noise_despreads(estimator, signal, 1:3, 1e2Hz, f_if)) == 3

    # No dither, no carrier offset.
    undithered = CorrelatorNoiseDensityEstimator(; carrier_dither = 0.0Hz)
    undithered_despreads = noise_despreads(undithered, signal, 1:8000, fs, f_if)
    @test all(d -> d.probe.carrier_frequency == f_if, undithered_despreads)

    # The PRN rotates over the supported PRNs, carried in the newest observation.
    num_prns = last(get_supported_prns(signal))
    estimator = CorrelatorNoiseDensityEstimator()
    for (prn, expected) in ((5, 6), (num_prns, 1))
        append_noise_observation!(
            estimator,
            calc_noise_observation_from_samples(4000.0, 4000, fs; prn),
        )
        @test first(noise_despreads(estimator, signal, 1:4000, fs, f_if)).probe.prn == expected
    end
    despread = first(noise_despreads(estimator, signal, 1:4000, fs, f_if))
    append_despread_noise!(estimator, despread, SVector(1.0 + 0im, 1.0 + 0im, 1.0 + 0im))
    @test first(noise_despreads(estimator, signal, 1:4000, fs, f_if)).probe.prn == 2

    @test allocations_of_noise_despreads(estimator, signal, 1:40000, fs, f_if) == 0

    # A hardware host draws one probe per redraw, from the same rng in the same order,
    # and appends each dump over its own sample count.
    estimator = CorrelatorNoiseDensityEstimator(; rng = Xoshiro(3))
    probe = draw_noise_probe(estimator, signal, f_if)
    rng = Xoshiro(3)
    @test probe.prn == 1 && probe.signal === signal
    @test probe.code_phase == rand(rng) * 1023
    @test probe.carrier_frequency == f_if + (2 * rand(rng) - 1) * 5000.0Hz
    @test probe.code_frequency == get_chip_rate(signal)
    correlator_outputs = SVector(1.0 + 0im, 2.0 + 0im, 3.0 + 0im)
    @test append_noise_correlator_outputs!(estimator, probe, correlator_outputs, 3999, fs) === estimator
    observation = last(estimator.observations)
    @test observation.prn == 1
    @test observation.duration ≈ 3999 / fs
    @test observation.noise_density ≈ (1.0 + 4.0 + 9.0) / (3 * 3999 * fs)
    @test draw_noise_probe(estimator, signal, f_if).prn == 2
end

@testset "The noise builders take per-antenna input" begin
    fs = 4e6Hz
    n = 4000
    M = 3

    b = SVector{M,ComplexF64}(2.0 + 0.0im, 0.0 + 1.0im, 1.0 - 1.0im)
    obs = @inferred calc_noise_observation(b, n, fs)
    R = obs.noise_density
    @test R isa SMatrix{M,M}
    @test obs.num_squared_magnitudes == 1
    for m = 1:M, k = 1:M
        @test R[m, k] ≈ (b[m] * conj(b[k])) / (n * fs)
    end
    for m = 1:M
        @test real(R[m, m]) ≈ calc_noise_observation(b[m], n, fs).noise_density
    end

    pre_summed = b * b' + (2 * b) * (2 * b)'
    from_corr = @inferred calc_noise_observation_from_correlator_powers(pre_summed, 2, 2n, fs)
    @test from_corr.noise_density isa SMatrix{M,M}
    @test from_corr.noise_density ≈ pre_summed / (2n * fs)
    @test from_corr.num_squared_magnitudes == 2

    from_samples = @inferred calc_noise_observation_from_samples(pre_summed, n, fs)
    @test from_samples.noise_density isa SMatrix{M,M}
    @test from_samples.noise_density ≈ pre_summed / (n * fs)
    @test from_samples.num_squared_magnitudes == n

    estimator = CorrelatorNoiseDensityEstimator(; num_ants = NumAnts(M))
    @test noise_density_type(estimator) <: SMatrix{M,M}
    @test NumAnts(estimator) === NumAnts(M)
    @test NumAnts(CorrelatorNoiseDensityEstimator()) === NumAnts(1)
    @test NumAnts(NoiseDensity) === NumAnts(1)
    append_noise_observation!(estimator, obs)
    @test get_noise_density(estimator) ≈ R

    hand_built = NoiseObservation(
        SMatrix{M,M,ComplexF32,M * M}(b * b') / 4.0f6Hz,
        1,
        1.0ms,
        Int16(3),
    )
    append_noise_observation!(estimator, hand_built)
    @test length(estimator.observations) == 2
end

@testset "A noise covariance is withheld until it spans its own dimensions" begin
    # One software observation pools three correlators, i.e. three squared magnitudes; an `M×M`
    # covariance needs `M` squared magnitudes before it can answer every `wᴴR̂w`.
    fs = 4e6Hz
    function observation(M, seed)
        rng = Xoshiro(seed)
        correlator_outputs = [SVector{M}(randn(rng, ComplexF64, M)) for _ = 1:3]
        covariance = sum(t * t' for t in correlator_outputs)
        calc_noise_observation_from_correlator_powers(covariance, 3, 3 * 4000, fs; duration = 1ms)
    end
    for (M, expected_observations) in ((1, 1), (3, 1), (4, 2), (8, 3))
        estimator = CorrelatorNoiseDensityEstimator(; num_ants = NumAnts(M))
        ready_at = 0
        for k = 1:4
            if M == 1
                append_noise_observation!(
                    estimator,
                    calc_noise_observation_from_correlator_powers(3.0, 3, 3 * 4000, fs),
                )
            else
                append_noise_observation!(estimator, observation(M, k))
            end
            _, status = get_noise_density_and_status(estimator)
            if status == NOISE_DENSITY_READY && ready_at == 0
                ready_at = k
            end
        end
        @test ready_at == expected_observations
    end

    estimator = CorrelatorNoiseDensityEstimator(; num_ants = NumAnts(4))
    append_noise_observation!(estimator, observation(4, 1))
    @test get_num_squared_magnitudes(estimator) == 3
    @test get_noise_density(estimator) != zero(noise_density_type(estimator))
    density, status = get_noise_density_and_status(estimator)
    @test status == NOISE_WINDOW_FILLING
    @test density == zero(noise_density_type(estimator))

    # A dead input at four antennas measures a zero floor, which is not filling.
    dead = CorrelatorNoiseDensityEstimator(; num_ants = NumAnts(4))
    append_noise_observation!(
        dead,
        calc_noise_observation_from_correlator_powers(zero(SMatrix{4,4,ComplexF64,16}), 3, 12000, fs),
    )
    @test last(get_noise_density_and_status(dead)) == NOISE_DENSITY_INVALID
    # And a non-finite element is rejected outright.
    bad = CorrelatorNoiseDensityEstimator(; num_ants = NumAnts(2))
    append_noise_observation!(
        bad,
        calc_noise_observation_from_correlator_powers(
            SMatrix{2,2,ComplexF64,4}(1.0, 0.0, 0.0, NaN),
            3,
            12000,
            fs,
        ),
    )
    @test last(get_noise_density_and_status(bad)) == NOISE_DENSITY_INVALID

    @test TrackingLoops._sufficient_squared_magnitudes(zero(SMatrix{4,4,ComplexF64,16}), nothing)
    @test !TrackingLoops._sufficient_squared_magnitudes(zero(SMatrix{4,4,ComplexF64,16}), 3)
    @test TrackingLoops._sufficient_squared_magnitudes(zero(SMatrix{4,4,ComplexF64,16}), 4)
    @test TrackingLoops._sufficient_squared_magnitudes(1.0 / 1.0Hz, 1)
end

@testset "Noise PRN rotation stays inside a partial code family" begin
    signal = BeiDouB2bI()
    estimator = CorrelatorNoiseDensityEstimator()
    @test first(noise_despreads(estimator, signal, 1:4000, 4e6Hz, 0.0Hz)).probe.prn == 6
    for (prn, expected) in ((6, 7), (58, 6))
        append_noise_observation!(estimator,
            calc_noise_observation_from_samples(4000.0, 4000, 4e6Hz; prn))
        @test first(noise_despreads(estimator, signal, 1:4000, 4e6Hz, 0.0Hz)).probe.prn == expected
    end
end
