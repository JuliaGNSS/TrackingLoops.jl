```@meta
CurrentModule = TrackingLoops
```

# Tracking loops and loop filters

A tracking loop closes the carrier and code loops of one satellite, stepping once per
coherent integration of one of its signals: Kaplan and Hegarty's predetection
integration (one hardware dump or a sum of dumps), which the loop reads from the
signal's [`PostCorrelationState`](@ref) (see the [Glossary](@ref)).

A scalar loop's configuration (loop-filter types and bandwidths) is a plain value; its
per-satellite loop state lives with the satellite and is created with
[`init_loop_state`](@ref). A [`VectorTrackingLoop`](@ref) implements the same interface
and owns the shared navigation processor. Every loop is stepped with the same call,

```julia
loop_state, carrier_doppler, code_doppler =
    step_loop!(tracking_loop, loop_state, post_correlation_state, nco_history, application_sample_index)
```

where `post_correlation_state` is the signal's [`PostCorrelationState`](@ref) after its latest
integration, `nco_history` describes the replica frequencies the
integration was produced under (a [`ConstantNCOCommand`](@ref) for a software correlator,
the channel's [`NCOTimeline`](@ref) for a hardware one) and `application_sample_index` is
the sample the new command takes effect at, or `nothing` for
"at the end of each integration".

A host steps every integration of a satellite, of every signal it tracks. The state
remembers the driver it was initialised with: the driver's integrations close the
loops, and the scalar loops leave any other integration (a passenger, such as the
data component of a pilot + data pair) to the host, returning the state
unchanged and the command in force. The state knows the driver by its signal id, so a
satellite's signals must have distinct ids.

- [`ScalarTrackingLoop`](@ref): a PLL and a carrier-aided DLL. An FLL assists the
  PLL until phase lock (see [Carrier-loop staging](@ref)), to pull in larger
  initial frequency errors; `ScalarTrackingLoop(ThirdOrderBilinearLF)` drops it.
- [`DelayCompensatedTrackingLoop`](@ref): stays stable when its correction takes
  effect only several integrations later, as with a hardware NCO. With a fixed command
  and no application sample it is the scalar loop with the same filters at the same
  bandwidths.

The bandwidth rules ([`default_wide_carrier_loop_bandwidth`](@ref TrackingLoops.default_wide_carrier_loop_bandwidth),
[`calc_effective_carrier_loop_bandwidth`](@ref TrackingLoops.calc_effective_carrier_loop_bandwidth), …) keep the loops stable for a
given integration time; the integration-length rules
([`calc_num_code_periods_to_integrate`](@ref TrackingLoops.calc_num_code_periods_to_integrate), …) say how long a signal may be
integrated coherently once its bit or secondary code has been found.

## Post-correlation processing

[`process_correlator_bank_output!`](@ref) advances one signal component's
[`PostCorrelationState`](@ref) (its post-correlation filter, C/N₀ estimator and bit synchronizer) by
one integration and returns the state, with that integration as its latest. Pass it directly
to `step_loop!`. The soft bits it demodulates join the bit synchronizer's soft-bit vector
([`get_soft_bits`](@ref)), which the host empties with [`drain_soft_bits!`](@ref).

```@docs
PostCorrelationState
PostCorrelationState(::PostCorrelationState)
TrackingLoops.SyncEvent
process_correlator_bank_output!(::PostCorrelationState, ::CorrelatorBankOutput, ::Any, ::Any, ::Bool)
is_dataless_with_secondary_code(::AbstractGNSSSignal)
reset_post_correlation!(::PostCorrelationState)
reset_sync!(::PostCorrelationState)
get_secondary_code_phase(::PostCorrelationState)
get_num_code_periods_into_bit(::PostCorrelationState)
get_last_coherent_integration_time(::PostCorrelationState)
get_bit_polarity(::PostCorrelationState)
estimate_cn0(::PostCorrelationState)
```

## A host's lifecycle

Every host, Tracking.jl, HardwareLoopCore.jl or another, drives a satellite through
the same calls:

  - **Start tracking** (the acquisition handover: a satellite acquired, or a channel
    given a new satellite or PRN): a fresh
    [`PostCorrelationState`](@ref) per signal, [`reset_post_correlation!`](@ref) on
    the old one to reuse its buffers, or `reset_post_correlation!(copy(template); prn)`
    from a template state, and a fresh [`init_loop_state`](@ref) at the
    acquisition Dopplers; a hardware channel also [`reset_timeline!`](@ref)s its NCO
    timeline to the commanded Dopplers.
  - **Every coherent integration**: [`process_correlator_bank_output!`](@ref), then
    [`step_loop!`](@ref) with the returned state, then write the command it
    returns (on hardware: [`schedule_command!`](@ref), and [`confirm_command!`](@ref) or
    [`cancel_command!`](@ref) once the device answers).
  - **A cut in the integrations** (a lost dump, a gap in the samples): the bit edge is no
    longer known, so [`reset_sync!`](@ref) the signal's state; the loop state and the C/N₀
    history are kept.
  - **A handover** (a new integration length, a Doppler correction from outside):
    re-initialise with [`reinit_loop_state`](@ref) at the new Dopplers, keeping
    bandwidths and stage.
  - **Release** (the satellite dropped): nothing to call; drop or reuse the states.


## Two- and four-quadrant discriminators

The carrier discriminators are two-quadrant (Costas) by default: they read a
prompt and its negation alike, so a data bit or secondary-code chip flipping the
prompt's sign does not disturb them, over ±1/4 cycle for the PLL and ±1/(4T) for
the FLL. Where the replica wipes every sign modulation off the prompt (a
dataless signal synced to its secondary code) the prompt's sign is known, and
the loops switch to the four-quadrant discriminators, over ±1/2 cycle and
±1/(2T), worth up to 6 dB of tracking threshold. The latest integration's
`last_carrier_phase_polarity`, the prompt's sign, says so; [`process_correlator_bank_output!`](@ref)
computes it into the [`PostCorrelationState`](@ref), which carries it to the scalar and
vector loops alike. An integration whose polarity differs from the previous
integration's comes without a previous prompt, so the four-quadrant FLL never compares
prompts across the switch.

GPS L1C-P and L5Q, Galileo E1C, E5a-Q, E5b-Q and E6-C, and BeiDou B1C-P and
B2a-Q switch once their secondary code is synced; if the Costas loop slipped
half a cycle between the sync and the switch, the four-quadrant PLL pulls the
carrier phase over by half a cycle, after which the prompt agrees with the sign
again. Data signals never switch, nor, for now, do the pilots without a
secondary code (GPS L2 CL, Galileo E5a-QP), whose sync reads no sign.
The delay-compensated loop folds its predicted phase error into whichever range the
integration's PLL reads.

The sign rests on a contract with whoever correlates the integrations, a hardware
correlator as much as Tracking.jl: until the sync, these signals' integrations
([`is_dataless_with_secondary_code`](@ref)) are primary-only. A replica carrying
the same secondary chip on every code period is fine once the host multiplies the integrations
by that chip (Tracking.jl's carries chip 0 and multiplies by it). A negative chip
left in makes the sync read the wrong sign, and on the switch the four-quadrant PLL
pulls the carrier phase over by half a cycle.

## Tracking loops

```@docs
ScalarTrackingLoop
DelayCompensatedTrackingLoop
TrackingLoops.ScalarLoopState
get_carrier_loop_stage(::ScalarLoopState)
get_loop_bandwidths(::Union{ScalarTrackingLoop,DelayCompensatedTrackingLoop}, ::AbstractGNSSSignal)
calc_carrier_doppler_pull_in_range
TrackingLoops.calc_carrier_phase_correction(::Any, ::Any, ::Any, ::Any)
init_loop_state(::ScalarTrackingLoop{CA, CO}, ::AbstractGNSSSignal, ::Any, ::Any) where {CA<:AbstractLoopFilter, CO<:AbstractLoopFilter}
get_navigation_update_index(::AbstractTrackingLoop)
get_navigation_elapsed_time(::AbstractTrackingLoop)
get_navigation_solution(::AbstractTrackingLoop)
get_navigation_status(::AbstractTrackingLoop)
get_phase_lock_indicator(::ScalarLoopState)
is_phase_locked(::ScalarLoopState)
reinit_loop_state(::Union{ScalarTrackingLoop,DelayCompensatedTrackingLoop}, ::ScalarLoopState, ::Any, ::Any)
get_satellite_report(::AbstractTrackingLoop, ::AbstractGNSSSignal, ::Integer)
step_loop!(::Union{ScalarTrackingLoop,DelayCompensatedTrackingLoop}, ::ScalarLoopState, ::PostCorrelationState, ::Any, ::Union{Nothing,Integer})
```

## Carrier-loop staging

The scalar loops stage their carrier loop on phase lock: FLL-assisted at the
wide PLL bandwidth, then a pure PLL at the wide bandwidth, then narrow, each
stage moving on once the phase-lock indicator ([`get_phase_lock_indicator`](@ref TrackingLoops.get_phase_lock_indicator))
has read lock ([`is_phase_locked`](@ref TrackingLoops.is_phase_locked): at least 0.5, an RMS phase error of about
30°) long enough. The stages and when they advance are given under
[`CarrierLoopStage`](@ref TrackingLoops.CarrierLoopStage); in the vector loop, see [The carrier in the vector
loop](@ref vector-carrier).

A wider loop tolerates less feedback delay: at 50 Hz the conventional loop holds
through three integrations of delay. The [`DelayCompensatedTrackingLoop`](@ref), meant for
hardware correlators whose commands take effect integrations later, therefore pulls in at
the narrow 18 Hz by default.

```@docs
TrackingLoops.CarrierLoopStage
```

## Loop bandwidths

The PLL pulls in at a wide 50 Hz and narrows to 18 Hz once phase lock has held;
the FLL path of the FLL-assisted filter runs at 5 Hz while it is in use, and the
code loop at 1 Hz, all for every signal. All are one-sided noise bandwidths `B_n`
(Kaplan & Hegarty), so they plug into the usual jitter and dynamic-stress
formulas: the carrier filter is fed the phase error in cycles and the FLL error
in Hz. 18 Hz is not a typical bandwidth but Kaplan & Hegarty's stability limit of a
third-order PLL (Table 5.6), which their design example adopts as the widest safe
bandwidth at a predetection integration time of 5 ms (Pany Table 3.3 and Borre et al.,
about 20 Hz, are close). None of them scales it with the primary code period: thermal
jitter and dynamic stress, which set the bandwidth, do not depend on it.

### Stability cap

Stability does depend on the loop's update interval, the coherent integration time
`T` (Kaplan & Hegarty's predetection integration time), so at filter time every
bandwidth, default or explicit, is capped against it
([`calc_effective_carrier_loop_bandwidth`](@ref TrackingLoops.calc_effective_carrier_loop_bandwidth),
[`calc_effective_fll_assist_loop_bandwidth`](@ref TrackingLoops.calc_effective_fll_assist_loop_bandwidth),
[`calc_effective_code_loop_bandwidth`](@ref TrackingLoops.calc_effective_code_loop_bandwidth)). The cap only ever narrows a
loop.

```julia
Bn_pll  = min(Bn_pll_configured,  0.09  / T)   # wide and narrow alike
Bn_fll  = min(Bn_fll_configured,  0.02  / T)
Bn_code = min(Bn_code_configured, 0.018 / T)
```

The third-order carrier filter diverges at `B_n T ≈ 0.65`, FLL-assisted or not.
Below that, the loop's actual noise bandwidth runs wider than configured, measured
in closed loop on white phase noise of variance `σ²` as `var(φ) / (2 σ² T)` for the
loop's phase error `φ`:

| `B_n T`                                          | 0.018 | 0.036 | 0.072 | 0.09  | 0.18  | 0.36 |
|--------------------------------------------------|------:|------:|------:|------:|------:|-----:|
| `ThirdOrderBilinearLF`, or the FLL dropped       | 1.03× | 1.06× | 1.12× | 1.16× | 1.37× | 2.2× |
| `ThirdOrderAssistedBilinearLF`, FLL 5 Hz at 1 ms | 1.17× | 1.12× | 1.16× | 1.18× | 1.39× | 2.2× |

The FLL path adds its own noise, which counts most against a narrow PLL. The PLL
cap of 0.09 keeps the loop within 20 % of its configured bandwidth with about 7×
stability margin, at the wide and the narrow bandwidth alike. It is
`B_n T` at Kaplan & Hegarty's third-order stability limit in their design example
(18 Hz at 5 ms) and
matches GNSS-SDR's narrow post-sync bandwidths (5 Hz at 20 ms). A tighter cap on
the narrow bandwidth would buy little: at 20 ms and 30 dB-Hz the thermal jitter
is about 4° at 4.5 Hz and 2.6° at 2 Hz, while a TCXO's jitter (Allan deviation
1e-10, GPS L1) grows from about 6° to 13° and the jerk the loop tolerates falls
with `B_n³`. From 10 ms on, the cap sets wide and narrow alike. The resulting
defaults, `B_n` in Hz:

| Integration time | Signals                                  |  Wide | Narrow | FLL-assist |  Code |
|------------------|------------------------------------------|------:|-------:|-----------:|------:|
| 1 ms             | GPS L1 C/A, GPS L5, Galileo E5a, …       |    50 |     18 |          5 |     1 |
| 2 ms             | Galileo E5a-QP                           |    45 |     18 |          5 |     1 |
| 4 ms             | Galileo E1B / E1C                        |  22.5 |     18 |          5 |     1 |
| 10 ms            | GPS L1C, BeiDou B1C; L5I synced at 10 ms |     9 |      9 |          2 |     1 |
| 20 ms            | GPS L2 CM; L1 C/A, L5Q, E5a-I synced     |   4.5 |    4.5 |          1 |   0.9 |
| 1.5 s            | GPS L2 CL                                |  0.06 |   0.06 |      0.013 | 0.012 |

The code cap of 0.018 is conservative (see
[`MAX_CODE_LOOP_BANDWIDTH_TIME_PRODUCT`](@ref TrackingLoops.MAX_CODE_LOOP_BANDWIDTH_TIME_PRODUCT)); the default 1 Hz applies in full
up to 18 ms.

```@docs
TrackingLoops.MAX_CARRIER_LOOP_BANDWIDTH_TIME_PRODUCT
TrackingLoops.MAX_CODE_LOOP_BANDWIDTH_TIME_PRODUCT
TrackingLoops.MAX_FLL_ASSIST_LOOP_BANDWIDTH_TIME_PRODUCT
TrackingLoops.LoopBandwidths
TrackingLoops.calc_carrier_aided_dopplers(::AbstractGNSSSignal, ::Any, ::Any, ::Any, ::Any)
TrackingLoops.default_code_loop_bandwidth(::AbstractGNSSSignal)
TrackingLoops.default_fll_assist_loop_bandwidth(::AbstractGNSSSignal)
TrackingLoops.default_narrow_carrier_loop_bandwidth(::AbstractGNSSSignal)
TrackingLoops.default_wide_carrier_loop_bandwidth(::AbstractGNSSSignal)
TrackingLoops.calc_effective_carrier_loop_bandwidth(::Any, ::Any)
TrackingLoops.calc_effective_code_loop_bandwidth(::Any, ::Any)
TrackingLoops.calc_effective_fll_assist_loop_bandwidth(::Any, ::Any)
```

## Integration length

```@docs
TrackingLoops.calc_num_code_periods_for_bit_sync(::AbstractGNSSSignal, ::Integer, ::Any, ::Bool)
TrackingLoops.calc_num_code_periods_to_integrate(::AbstractGNSSSignal, ::Int, ::Bool)
TrackingLoops.default_num_code_periods_to_integrate(::AbstractGNSSSignal)
TrackingLoops.max_num_code_periods_to_integrate(::AbstractGNSSSignal)
```
