# Changelog

## [7.0.1](https://github.com/JuliaGNSS/TrackingLoops.jl/compare/v7.0.0...v7.0.1) (2026-12-29)


### Bug Fixes

* **loop:** return zero error for empty correlators ([e1ba5e2](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/e1ba5e2b825e91abf3b63ad882465cf4fa9dcdc4)), closes [JuliaGNSS/Tracking.jl#234](https://github.com/JuliaGNSS/Tracking.jl/issues/234)

# [7.0.0](https://github.com/JuliaGNSS/TrackingLoops.jl/compare/v6.1.0...v7.0.0) (2026-11-30)


* feat(loop)!: assist the scalar loop with an FLL by default ([da03efa](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/da03efa2adabaf7deaf9dfef55facd931e95fbe4))
* feat(loop)!: let the delay-compensated loop take its carrier filter ([f9e18a6](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/f9e18a662e0c9a7eb5f3546fd6142b5c09fc7d3d))
* feat(loop)!: state what a custom tracking loop implements and fall back to no carrier phase correction ([1102afa](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/1102afaae8e666f19d39c0535339b3c50d7ebdc4))
* feat(noise)!: draw noise probes and export only the names a caller writes ([b4cc738](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/b4cc738c95d8a307e3de64a024ec2205264a2329))
* feat(vector)!: keep a satellite's latest release reported with its update index ([e207def](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/e207def83317aab8c83128992b455747d73545dc))
* feat(vector)!: report satellites as immutable snapshots and lend the decoder separately ([b5b3a78](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/b5b3a78b3dec900c15ed7c56ff1cfa33b8cac082))
* fix(loop)!: build on TrackingLoopFilters 2 ([b4976a9](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/b4976a974fbd2df7135ba1afd587118ed9ae7119))
* fix(loop)!: measure the FLL discriminator over the time between prompt centres ([c57a897](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/c57a897fe2cfecef4746f16da9658971daae59b0))
* fix(vector)!: decide the bias layout and its DOP as calc_pvt does ([f6e1169](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/f6e1169f58080213a4a163ffd9f495407b5fbd9e))
* refactor!: call a symbol a bit and count its code periods with GNSSSignals ([2af7afc](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/2af7afcc6303f0d394494145bd3bed4dcb8c5e02))
* refactor!: drop the functions only the tests use ([650fc11](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/650fc1125e4e637f9865f7153e11fd45aa62b31e))
* refactor!: drop unused imports, arguments, locals and duplicate methods ([e6e7b38](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/e6e7b383bc0dcb8f8a47e10f0a91ffc75a1740db))
* refactor!: keep an integration's place on the grid in integers ([fc535df](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/fc535df1cf05098ba00fcafc425dca7715035b0e))
* refactor(api)!: name the bit synchronizer, the post-correlation processing and code periods ([48b5034](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/48b503464e1b23272a526ed71fbb882b2b0177de))
* refactor(api)!: name the C/N0 and noise-density estimators and their windows ([88745b1](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/88745b134b7dea3b41d6dfe234e60c638e9b333a))
* refactor(api)!: name the correlator bank and its correlator outputs ([1b7a055](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/1b7a05571ab7da6b4fc6321292d9c0c8e3bba14e))
* refactor(api)!: name the navigation processor, its updates and its measurements ([6ca25bc](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/6ca25bc5f09bb6b6358766f3fb59ada8af001aa6))
* refactor(api)!: name the tracking loops, their loop states and loop bandwidths ([dd4fbf9](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/dd4fbf9fee7a8f479e01d4235200095a3fcd9cec))
* refactor(cn0_estimators)!: drop the C/N₀ update context's bit synchronizer ([96c3f21](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/96c3f21bcc53b66f5b3f048d61ab20c8ad9540eb))
* refactor(cn0_estimators)!: drop the noise-referenced estimator's redundant window length ([ee04b5b](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/ee04b5b8999980aba65493320bc549ef705660d2))
* refactor(estimators)!: expose mutation and unify estimation windows ([64311e5](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/64311e59d8b2c2034e2527f7f29709feeb34c418))
* refactor(loop)!: re-initialise a scalar loop state with one method ([d967f82](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/d967f82e336220fa2cae43032d82fd462bdfcc97))
* refactor(loop)!: remove calculate_code_frequency_update ([4891323](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/489132309c9aa39a1b00fb41a20e740a67f77b57))
* refactor(loop)!: share the scalar loop state and step on the post-correlation state ([e977fc7](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/e977fc71c42d93d680c1cf2c3df736535b3ca970))
* refactor(nco)!: model physical commands in Hz and confirm their application ([507c095](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/507c09579c8afb8c539f9b9e308ef4e1e1b86355))
* refactor(noise)!: require a noise-density estimator's fill and read methods ([52ce4f9](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/52ce4f9d71cfc94fccb784755dc69395dff9e260))
* refactor(signals)!: derive sync detection, the default correlator bank and the prompt-sign history from GNSSSignals ([5f3ed44](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/5f3ed44d1911e93bf4b5de6b844b76f2783d8f94))
* refactor(sync)!: name the bit synchronizer's state and update after code periods ([d4e8112](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/d4e8112d555192240bb9ea2d62eae41f95d43da4))
* refactor(vector)!: always run the navigation filter ([474dc4f](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/474dc4f8d16e6c7943d201ed9c0cf88c60a6d66f))
* refactor(vector)!: bound the vector loop's scalar loop by type ([67ae056](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/67ae056ad6c0cf1a20009cc2cec493181e6ef2e9))
* refactor(vector)!: carry units on the carrier ramp, the residual PLL's correction and C/N₀ ([c124ab1](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/c124ab151320ac6e0bef53399bbb69c81a0a80cc))
* refactor(vector)!: drop the satellite report's tracked flag and document the readiness chain ([5f27529](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/5f27529b376f8790ab95a65ef809e7f1181ba217))
* refactor(vector)!: index the measurement epochs and name the navigation processor's fields ([c2b180f](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/c2b180fbddac305b3f80483d287eeb7c473ffeff))


### Bug Fixes

* **cn0_estimators:** clamp the moments estimator's signal power at zero ([2943f37](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/2943f375716b665a0e54ffd7a3a393e93dfc8e53)), closes [JuliaGNSS/Tracking.jl#217](https://github.com/JuliaGNSS/Tracking.jl/issues/217)
* **cn0_estimators:** report -Inf dB-Hz from an empty moments estimator or powerless prompts ([5da0caf](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/5da0caf3a7c143b1428a816abcfb2011f0677d3e))
* **noise:** probe only the PRNs a signal has codes for ([455d018](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/455d0181def4e9d8c913ae7153aecac6122b7252))


### Features

* **api:** let a host read a vector loop's configuration, the loop bandwidths and a signal's sync position ([3e33824](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/3e33824d65dbe515bb198173faf28310038f9355))
* **cn0_estimators:** estimate C/N₀ from a post-correlation state ([1245859](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/1245859106d006aad31b78bd52fb3334032997db))
* **loop:** report a tracking loop's carrier Doppler pull-in range ([74fea07](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/74fea079e101e9f141eaef3731b7fc228c47ce3e))
* **post-correlation:** copy a post-correlation state and every C/N₀ estimator onto buffers of their own ([178b221](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/178b221d2d792bb29e6129e51b297de68795b949))
* **post-correlation:** read the latest integration's coherent integration time ([735aefc](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/735aefc909d7c17ec708dc20d1844f4baec25bb2))
* **post-correlation:** set the driver's carrier-phase offset on a copy or a reset ([69b58fb](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/69b58fb9a75d0f70adee765a2104840ca67c58e6))


### BREAKING CHANGES

* SatelliteReport's release_reason no longer reverts to
VT_NOT_RELEASED at the next navigation update: it holds the satellite's
latest release until another satellite takes the slot, and the report's
new release_update_index field is the update that made it (0 before any).
A host that acts on every report whose release_reason is set acts only
when release_update_index is past the get_navigation_update_index it last
read.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* DelayCompensatedTrackingLoop has the type parameters {CA,CO}
instead of {CO}; code naming DelayCompensatedTrackingLoop{CO} names
DelayCompensatedTrackingLoop{CA,CO}. Constructor calls are unchanged.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* ScalarTrackingLoop() starts in the FLL-assisted stage instead
of the wide PLL. Pass ThirdOrderBilinearLF (from TrackingLoopFilters) as the
first argument to keep the unassisted loop.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* TrackingLoops requires TrackingLoopFilters 2, and the loop states' filter types change with it. The third-order filters have a third field and type parameter, Δt, so code that names a ScalarLoopState's filter types or builds a filter positionally must follow TrackingLoopFilters 2. The third-order carrier loops and the residual PLL now realise the configured B_n, which makes them about 6 % wider than before (ω₀ = B_n/0.7845 instead of 1.2·B_n), and every filter's output changes with the new order of output and propagation. To keep a previous loop's natural frequency, configure about 6 % less bandwidth, e.g. 80 Hz for 85 Hz. The loops also tolerate about one integration less feedback delay at a given B_n T: the delay-compensated loop holds through 4 integrations at B_n T ≈ 0.09, not 5. A hardware host at that margin should narrow its carrier bandwidths, e.g. to 7 Hz at 10 ms integrations.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* a custom AbstractNoiseDensityEstimator must implement
append_noise_observation!(estimator, ::NoiseObservation) and
get_noise_density(estimator) (a zero of noise_density_type while empty).
NoiseUpdateContext(signal, chunk_index, downconvert_and_correlate) is
NoiseUpdateContext(signal, downconvert_and_correlate). NoiseObservation{D,T}
is NoiseObservation{D} with a duration in typeof(1.0s), and
CorrelatorNoiseDensityEstimator{D,T,R} is CorrelatorNoiseDensityEstimator{D,R}.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* CN0UpdateContext has no bit_synchronizer field and its type
parameters are {S,N,T} instead of {S,B,N,T}: drop the second parameter from
methods that dispatch on it, e.g.
CN0UpdateContext{<:AbstractGNSSSignal,Nothing} for a missing noise density.
The bit-synchronizer form CN0UpdateContext(signal, bit_synchronizer,
num_code_periods, ...) reads the bit position off the bit synchronizer and
keeps only that.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* prompt_sign_history_type(GPSL5I()) is UInt16, and
prompt_sign_history_type of GalileoE5bI() and BeiDouB2aI() is UInt8, so the
BitSynchronizer and PostCorrelationState types of these signals change
their type parameter. Build them with prompt_sign_history_type(signal)
rather than a hard-coded width.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* VectorLoopState's replica tail (6.1.0's
previous_replica_half, now last_replica_tail) holds the replica's carrier
cycles only, not (cycles, duration).

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* NoiseReferencedCN0Estimator has no num_records field;
num_averaged_integrations names only the constructor keyword. Read
length(estimator.buffered_cn0) for the window length. Its positional
constructor takes (buffered_cn0, newest_index, num_buffered).

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* VectorTrackingLoop's scalar_loop must be a
ScalarTrackingLoop or a DelayCompensatedTrackingLoop; any other loop is a
TypeError rather than an ArgumentError. A ScalarTrackingLoop without an
FLL-assisted carrier filter is accepted and pulls a released satellite in
through its wide PLL.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* a custom tracking loop must implement
reinit_loop_state(tracking_loop, state, carrier_doppler, code_doppler); hosts
call it directly instead of falling back to init_loop_state.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* reinit_loop_state(tracking_loop, ::ScalarLoopState, …) is
defined only for ScalarTrackingLoop and DelayCompensatedTrackingLoop. A custom
tracking loop that relied on it for a ScalarLoopState implements its own
reinit_loop_state.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* pll_disc and fll_disc no longer take the signal.
TrackingLoops.pll_disc(signal, correlator; polarity) is
TrackingLoops.pll_disc(correlator_bank; polarity), and
TrackingLoops.fll_disc(signal, correlator, previous_prompt,
integration_time; polarity) is TrackingLoops.fll_disc(correlator_bank,
previous_prompt, prompt_interval; polarity), whose result is 0.0Hz without a
previous prompt.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* TrackingLoops.fll_disc takes the prompt_interval, the time
between the two prompts' centres, where it took the coherent integration
time; the two agree only for back-to-back integrations. A host that calls
fll_disc directly passes the time between the prompts' centres.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* SatelliteReport's cn0_dbhz::Float64 is cn0, a Unitful dB-Hz
value: read ustrip(report.cn0) for the number in dB-Hz. The internal
CarrierDopplerRamp, ResidualPLL and SatelliteSnapshot fields and the
navigation processor's min_tracking_cn0 carry units too; a host that reads them
qualified strips them with ustrip.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* SatelliteReport's tracked field is removed. A satellite
dropped for lack of integrations keeps its report, as of its last snapshot,
until its slot is reused. Only a vector member is released, with
release_reason VT_INELIGIBLE, and only at the update that drops it; a
satellite never in the vector loop keeps VT_NOT_RELEASED. A host that needs
to know whether it still steps a satellite keeps that itself, or compares
the report's snapshot_time with the current epoch.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* VectorTrackingLoop no longer accepts nav_filter_config = nothing,
and the navigation processor's enabled field is gone. For a receiver that
tracks without a navigation filter, step ScalarTrackingLoop (or
DelayCompensatedTrackingLoop) per satellite and solve the PVT with
PositionVelocityTime's calc_pvt.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* process_correlator_bank_output!(state, signal, prn, output,
fs, noise_density, noise_density_ready[, driver_carrier_phase_offset];
secondary_code_wiped) -> (state, prompt, filtered_correlator_bank,
num_code_periods, overshoot) is process_correlator_bank_output!(state,
correlator_bank_output, fs, noise_density, noise_density_ready; secondary_code_wiped,
command_issue_sample_index, sample_index_offset) -> state: write `state =
process_correlator_bank_output!(state, …)`, read get_prompt(
state.last_filtered_correlator_bank) for the prompt and
state.last_num_code_periods for the code periods, and test
state.last_sync_event == TrackingLoops.SYNC_LOST for the overshoot.
LoopRecord is removed: step_loop!(tracking_loop, loop_state,
post_correlation_state, nco_history, application_sample_index) takes the
state in place of the record. Its fields filtered_correlator,
previous_prompt, integrated_samples, sample_index, fold_end,
integrated_code_blocks, code_phase, sync_change and carrier_phase_polarity
are the state's last_filtered_correlator_bank, previous_filtered_prompt,
last_num_integrated_samples, last_end_sample_index,
last_command_issue_sample_index, last_num_code_periods, last_code_phase,
last_sync_event and last_carrier_phase_polarity; the constructor keywords
fold_end and sample_offset are process_correlator_bank_output!'s
command_issue_sample_index and sample_index_offset; sampling_frequency (in
Hz, typeof(1.0Hz)), prn, signal and cn0_estimator keep their names;
bit_synced is is_bit_or_secondary_code_synced(state), blocks_into_symbol is
the bit synchronizer's num_code_periods_into_bit and bit_polarity is the bit
synchronizer's, and the new soft bits are the end
of get_soft_bits(state). PostCorrelationState(signal;
num_prompts_for_cn0_estimation, cn0_estimator, post_corr_filter) is
PostCorrelationState(signal, prn; driver_carrier_phase_offset =
get_carrier_phase_offset(signal), correlator_bank =
get_default_correlator_bank(signal), cn0_estimator, post_corr_filter): give
a passenger (the data half of a pilot/data pair) the driver's offset there,
pass the correlator bank type the host processes, and pass cn0_estimator =
default_cn0_estimator(signal, n) for num_prompts_for_cn0_estimation = n
(the default, 100, needs nothing).
PostCorrelationState gains the type parameters S, first, and C, second, and
the fields signal, prn, driver_carrier_phase_offset, sampling_frequency and
the latest integration's; last_filtered_prompt is removed (read
get_prompt(state.last_filtered_correlator_bank)) and last_previous_prompt is
previous_filtered_prompt. A host that built an integration without
processing sets it with the keyword copy constructor
PostCorrelationState(state; sampling_frequency,
last_filtered_correlator_bank, …). A channel given another satellite of the
same signal calls reset_post_correlation!(state; prn).
ConventionalAssistedPLLAndDLL() is
ScalarTrackingLoop(ThirdOrderAssistedBilinearLF) with the same keywords.
SatNCOReferencedPLLAndDLL is removed: DelayCompensatedTrackingLoop's state is
a ScalarLoopState. The ScalarLoopState field driver is driver_key, and
ScalarLoopState has no keyword constructor and no field defaults: build it
with init_loop_state and change it with the keyword copy constructor
ScalarLoopState(loop_state; ...).
ScalarTrackingLoop keeps its bandwidth keywords, but its
wide_carrier_loop_bandwidth, narrow_carrier_loop_bandwidth,
fll_assist_loop_bandwidth and code_loop_bandwidth fields are
one bandwidths field. NO_LANDING_SAMPLE is removed: pass nothing as
step_loop!'s application sample. VectorTrackingLoop's keyword and field
inner are scalar_loop, now ScalarTrackingLoop(ThirdOrderAssistedBilinearLF)
by default, and the VectorLoopState field and keyword inner is scalar_state.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
Co-authored-by: Codex <codex@openai.com>
* SatelliteReport is immutable and not parametric. Its
decoder field is gone: borrow the decoder with get_decoder(tracking_loop,
signal, prn), which returns nothing for a scalar loop or an unknown
satellite. Its epoch field is snapshot_time, which reads NaN s instead of
nothing before the first snapshot: test it with isnan. A report keeps its values after
later integrations and calls, so a host no longer copies it.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
Co-authored-by: Codex <codex@openai.com>
* the VectorTrackingStatus field running is
vector_tracking_active, and so is the navigation processor's (NavigationProcessor)
field. The VectorTrackingLoop field navigation is navigation_processor. Internal
vector-tracking fields that tests or hosts may read are renamed:
NavigationProcessor's pending_epoch and a slot's snapshot_epoch,
first_epoch, driver_epoch, decoding_epoch and half_epoch are *_epoch_index;
ResidualPLL's prompt_center (s) is last_prompt_span, an IntegrationSpan of
the prompt's end sample index and sample count, and its prompt_phase is
predicted_prompt_phase; CarrierDopplerRamp's time and rate are
reference_time and doppler_rate; VectorTrackingObservation's time is
transmit_time.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
Co-authored-by: Codex <codex@openai.com>
* the BitSynchronizer fields found and polarity are
bit_or_secondary_code_synced and bit_polarity. TrackingLoops.buffer is
TrackingLoops.update_bit_sync!. TrackingLoops.reset(::BitSynchronizer) is
drain_soft_bits!, which also takes a PostCorrelationState and only empties
the soft bits; the sync is kept, as before.
TrackingLoops.apply(f, correlator_bank) is
TrackingLoops.map_correlator_outputs(f, correlator_bank).

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
Co-authored-by: Codex <codex@openai.com>
* Implement and call update! for C/N0 estimators, and
TrackingLoops.reset_cn0_estimator! (qualified API) for estimator resets.
Post-correlation filters, which are not changed in place, keep update.
Configure moments estimators with num_averaged_integrations and migrate
custom estimator storage to the documented observation-window fields
(newest_index, num_buffered). update!(::NWPRCN0Estimator, prompt) without an
update context is removed: pass a CN0UpdateContext.

Co-authored-by: Codex <codex@openai.com>
* these names are renamed, written as `old` is `new`; update
every use, including qualified TrackingLoops.name. `NavigationFilterConfig` is
`NavFilterConfig`. `navigation_solution` is `get_navigation_solution`,
`navigation_status` is `get_navigation_status`, `navigation_cycle` is
`get_navigation_update_index`, `navigation_epoch` is
`get_navigation_elapsed_time`, `satellite_report` is `get_satellite_report`
and `vector_loop_members` is `get_vector_tracking_members`.
`VTReleaseReason` is `VectorTrackingReleaseReason`, and `NavigationStatus` is
`VectorTrackingStatus`. The `VectorTrackingLoop` keywords `vt_update_interval`,
`lock_cn0_threshold` and `max_satellites_per_signal` are
`navigation_update_interval`, `min_tracking_cn0` and
`satellite_capacity_per_signal`, and `filter_config` is `nav_filter_config`. The `SatelliteReport` fields `bit_synced`,
`in_lock`, `pvt_ready` and `in_vector_loop` are `bit_or_secondary_code_synced`,
`measurement_ready`, `positioning_ready` and `vector_controlled`. The
`VectorTrackingStatus` fields `clock_std`, `time_with_insufficient_meas` and
`num_members` are `clock_bias_std`, `measurement_deficit_duration` and
`num_vector_tracking_members`, which counts members, one per satellite and
ranging signal, not satellites; `NavFilterConfig`'s `insufficient_meas_timeout`
is `measurement_deficit_timeout`. The `VectorLoopState` fields and keywords
`in_vector_loop`, `code_freq_update`, `registration`, `cycle_id` and
`previous_replica_half` are `vector_controlled`, `code_frequency_correction`,
`slot_generation`, `applied_update_index` and `last_replica_tail`; its
`code_freq_update_history` and `code_update_landing_lead` are its
discriminators' `code_frequency_correction_history` and `feedback_delay`.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
Co-authored-by: Codex <codex@openai.com>
* these names are renamed, written as `old` is `new`; update
every use, including qualified TrackingLoops.name. `NoiseRefCN0Estimator` is
`NoiseReferencedCN0Estimator`; `AbstractNoiseEstimator`, `CorrelatorNoiseEstimator`
and `NoiseEstimators` are `AbstractNoiseDensityEstimator`,
`CorrelatorNoiseDensityEstimator` and `NoiseDensityEstimators`;
`noise_observation` is `calc_noise_observation`,
`noise_observation_from_correlator` is `calc_noise_observation_from_correlator_powers`,
`noise_observation_from_samples` is `calc_noise_observation_from_samples` and
`noise_window_looks` is `get_num_squared_magnitudes`. The `num_sub_integrations` field of
`NoiseObservation` is `num_squared_magnitudes`, the
`CorrelatorNoiseDensityEstimator` keyword and field `tap_code_shift` is
`early_late_to_prompt_spacing`, and the `downconvert_and_correlator` field of
`NoiseUpdateContext` is `downconvert_and_correlate`. The
`bit_code_block_index` field of `CN0UpdateContext` (the integration's offset
inside the open bit) is `num_code_periods_into_bit`, as the bit synchronizer's
field it is read from. The `NWPRCN0Estimator`
keywords and fields `num_records`, `num_records_per_ratio`,
`num_narrowband_code_blocks` and `num_presync_narrowband_code_blocks` are
`num_averaged_integrations`, `num_integrations_per_ratio`,
`num_narrowband_code_periods` and `num_presync_narrowband_code_periods`, and the
`NoiseReferencedCN0Estimator` keyword
`num_records` is `num_averaged_integrations`. `update_noise!(estimator,
measurement, first_sample, last_sample, context)` is `update_noise!(estimator,
measurement, sample_range, context)`, and so is a host's `despread_noise!` method
(Tracking.jl's backends); pass `first_sample:last_sample`.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
Co-authored-by: Codex <codex@openai.com>
* these names are renamed, written as `old` is `new`; update
every use, including qualified TrackingLoops.name. `SignalLoopState` is
`PostCorrelationState`, `apply_record` is `process_correlator_bank_output!`,
`reset_signal_state` is `reset_post_correlation!` and `restart_bit_clock` is
`reset_sync!`. The `overlay_wiped` keyword of `process_correlator_bank_output!`
is `secondary_code_wiped`. `BitBuffer` is `BitSynchronizer`, and the
`bit_buffer` field and keyword of `PostCorrelationState` and the `bit_buffer`
field of `CN0UpdateContext` are `bit_synchronizer`.
`has_bit_or_secondary_code_been_found` is `is_bit_or_secondary_code_synced`.
`PhaseAccumulators` is `SyncHypothesisAccumulators`, `get_code_block_buffer_type`
is `prompt_sign_history_type`, `get_bit_edge_detection_confidence` is
`get_sync_detection_confidence`, `get_bit_edge_or_secondary_code_tolerance` is
`get_secondary_code_error_tolerance`, `detect_bit_or_secondary_code_sync` is
`detect_sync` and `calc_num_code_blocks_for_bit_buffer` is
`calc_num_code_periods_for_bit_sync`. The `BitSynchronizer` fields
`code_block_buffer`, `code_block_buffer_length`, `secondary_phase`,
`prompt_accumulator`, `prompt_accumulator_integrated_code_blocks` and `phase_acc`
are `prompt_sign_history`, `num_prompt_signs`, `secondary_code_phase`,
`bit_prompt_sum`, `num_code_periods_into_bit` and `hypothesis_accumulators`.
`SyncChange` is `SyncEvent`, and the `last_sync_change` field and keyword of
`PostCorrelationState` are `last_sync_event`. `calc_num_code_blocks_to_integrate`,
`default_num_code_blocks_to_integrate` and `max_num_code_blocks_to_integrate` are
`calc_num_code_periods_to_integrate`, `default_num_code_periods_to_integrate` and
`max_num_code_periods_to_integrate`. `CN0UpdateContext`'s field
`integration_time` is `coherent_integration_time`, and so are the arguments that
take it.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
Co-authored-by: Codex <codex@openai.com>
* these names are renamed, written as `old` is `new`; update
every use, including qualified TrackingLoops.name. `AbstractDopplerEstimator`
is `AbstractTrackingLoop`, `ConventionalPLLAndDLL` is `ScalarTrackingLoop`,
`NCOReferencedPLLAndDLL` is `DelayCompensatedTrackingLoop`, `VectorPLLAndDLL` is
`VectorTrackingLoop`, `SatConventionalPLLAndDLL` is `ScalarLoopState` and
`SatVectorPLLAndDLL` is `VectorLoopState`.
`init_estimator_state` is `init_loop_state`,
`reset_estimator_state` is `reinit_loop_state` and `step_loop` is `step_loop!`.
The first three positional arguments of `step_loop!` are named `tracking_loop`,
`loop_state` and `integration` in place of the estimator, state and record;
their order is unchanged. The `predict_landing` keyword and field of the
delay-compensated loop is `compensate_delay`. The `init_carrier_doppler` and
`init_code_doppler` fields and keywords of the scalar loop states are
`initial_carrier_doppler` and `initial_code_doppler`. `aid_dopplers` is
`calc_carrier_aided_dopplers`, `carrier_loop_stage` is `get_carrier_loop_stage`,
`carrier_phase_correction` is `calc_carrier_phase_correction`,
`phase_lock_indicator` is `get_phase_lock_indicator` and `phase_locked` is
`is_phase_locked`. Every `*_loop_filter_bandwidth` is `*_loop_bandwidth`: the
`wide_carrier_`, `narrow_carrier_`, `fll_assist_` and `code_loop_filter_bandwidth`
keywords and fields of the scalar loops, the vector loop's
`residual_pll_loop_filter_bandwidth`, `default_wide_carrier_`,
`default_narrow_carrier_`, `default_fll_assist_`, `default_code_` and
`default_residual_pll_loop_filter_bandwidth` (now `default_*_loop_bandwidth`),
and `effective_carrier_loop_filter_bandwidth`,
`effective_fll_assist_loop_filter_bandwidth` and
`effective_code_loop_filter_bandwidth`, which are
`calc_effective_carrier_loop_bandwidth`,
`calc_effective_fll_assist_loop_bandwidth` and
`calc_effective_code_loop_bandwidth`. `default_wide_carrier_loop_bandwidth`
and `calc_effective_carrier_loop_bandwidth` are no longer exported: write
them as `TrackingLoops.default_wide_carrier_loop_bandwidth` and
`TrackingLoops.calc_effective_carrier_loop_bandwidth`, or import them.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
Co-authored-by: Codex <codex@openai.com>
* these names are renamed, written as `old` is `new`; update
every use, including qualified TrackingLoops.name. `AbstractCorrelator`,
`AbstractEarlyPromptLateCorrelator`, `EarlyPromptLateCorrelator` and
`VeryEarlyPromptLateCorrelator` are `AbstractCorrelatorBank`,
`AbstractEarlyPromptLateCorrelatorBank`, `EarlyPromptLateCorrelatorBank` and
`VeryEarlyPromptLateCorrelatorBank`, whose `accumulators` field and argument is
`correlator_outputs`; `get_default_correlator` is
`get_default_correlator_bank`; `CorrelatorOutput` is `CorrelatorBankOutput`,
whose `correlator` field is `correlator_bank`, whose `integrated_samples`
field is `num_integrated_samples` and whose `sample_index` field and
constructor argument is `end_sample_index`; `get_accumulators` is
`get_correlator_outputs`. `NumAccumulators` is `NumCorrelators`,
`get_num_accumulators` is `get_num_correlators`, `get_initial_accumulator` is
`zero_correlator_outputs`, `update_accumulator` is `set_correlator_outputs`,
the non-mutating setter, `get_correlator_sample_shifts` is
`calc_correlator_sample_offsets`, `calc_preferred_code_shift_to_sample_shift` is
`calc_correlator_sample_offset` and `get_early_late_sample_spacing` is
`calc_early_late_sample_spacing`. The `preferred_early_late_to_prompt_code_shift`
and `preferred_very_early_late_to_prompt_code_shift` keywords and fields are
`preferred_early_late_to_prompt_spacing` and
`preferred_very_early_late_to_prompt_spacing`; the values remain distances from
the prompt in chips.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
Co-authored-by: Codex <codex@openai.com>
* TrackingLoops.calculate_code_frequency_update is removed.
Write filter_loop(code_loop_filter, dll_disc(signal, correlator, code_doppler,
sampling_frequency), integration_time, loop_bandwidth) for the same step.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* release_reason is removed: read
satellite_report(estimator, signal, prn).release_reason, where the report is
nothing for a satellite the estimator does not know (release_reason returned
VT_NOT_RELEASED). get_noise_density returns a zero of noise_density_type
instead of nothing for an empty window: read the density with its state,
`density, status = TrackingLoops.get_noise_density_and_status(estimator)`,
and test the status instead of isnothing; a custom estimator's
get_noise_density returns a zero of noise_density_type while its window is
empty. These are no longer exported; write TrackingLoops.name or
import them by name: NumAccumulators, AbstractCorrelator,
AbstractEarlyPromptLateCorrelator, get_very_early, get_very_late,
get_num_accumulators, get_prompt_index, get_early_late_sample_spacing,
get_correlator_sample_shifts, update_accumulator, normalize, pll_disc,
fll_disc, dll_disc, AbstractPostCorrFilter, get_weights, update, BitBuffer,
PhaseAccumulators, SyncResult, get_code_block_buffer_type,
detect_bit_or_secondary_code_sync, uses_soft_bit_edge_detection,
uses_soft_secondary_code_detection, get_bit_edge_detection_confidence,
get_bit_edge_or_secondary_code_tolerance, AbstractCN0Estimator,
CN0UpdateContext, requires_noise_density, default_cn0_estimator,
AbstractNoiseEstimator, NoiseEstimators, NoiseObservation, NoiseDensity,
noise_observation, noise_observation_from_samples, update_noise!,
get_noise_density, noise_density_type, noise_window_looks,
max_num_code_blocks_to_integrate, default_num_code_blocks_to_integrate,
calc_num_code_blocks_to_integrate, calc_num_code_blocks_for_bit_buffer,
MAX_CARRIER_LOOP_BANDWIDTH_TIME_PRODUCT,
MAX_CODE_LOOP_BANDWIDTH_TIME_PRODUCT,
MAX_FLL_ASSIST_LOOP_BANDWIDTH_TIME_PRODUCT,
default_narrow_carrier_loop_filter_bandwidth,
default_fll_assist_loop_filter_bandwidth,
default_code_loop_filter_bandwidth,
default_residual_pll_loop_filter_bandwidth,
effective_fll_assist_loop_filter_bandwidth,
effective_code_loop_filter_bandwidth, LoopBandwidths, CarrierLoopStage,
carrier_phase_correction, aid_dopplers,
calculate_code_frequency_update, SatConventionalPLLAndDLL,
SatNCOReferencedPLLAndDLL, SatVectorPLLAndDLL, NavigationStatus,
VTReleaseReason, SatelliteReport, SyncChange, SYNC_UNCHANGED, SYNC_FOUND,
SYNC_LOST and noise_observation_from_correlator.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* FixedNCOWord is ConstantNCOCommand, schedule_word! is
schedule_command!, which returns whether the command was scheduled: on
false the timeline is full and the host must not write the command to the
device. promote_words! is advance_timeline!, nco_word_at is get_nco_command
and mean_nco_word is calc_mean_nco_command, which returns an NCOCommand. The
loops read the command in force at a sample with get_nco_command, where they
took the mean over the empty span from that sample to itself.
reschedule_word!(timeline, from, to) is confirm_command!(timeline,
predicted, actual), which keeps the commands queued after the new sample;
cancel a command the device rejected with cancel_command!. scheduled_words,
word_changes_within and isempty(::NCOTimeline) are removed. NCOCommand,
ConstantNCOCommand, reset_timeline! and schedule_command! take frequencies
(e.g. 100.0Hz), and calc_mean_nco_command and get_nco_command return
commands in Hz: a host that passed or read plain Float64 Hz multiplies by
Hz or strips with ustrip(Hz, …).

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
Co-authored-by: Codex <codex@openai.com>
* CN0UpdateContext's field and constructor argument
num_code_blocks_per_bit is gone; read get_code_periods_per_bit(signal). The
full constructor takes the fields without the count.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* TrackingLoops requires PositionVelocityTime 8, GNSSDecoder
6 and GNSSSignals 5, and navigation_solution returns PositionVelocityTime
8's PVTSolution: among other changes, it has no clock_bias (its epoch is
time), its satellites are observations of ObservationResiduals, the receiver
clock drift is clock_drift in m/s in place of the dimensionless
relative_clock_drift, applied_broadcast_inter_system_biases lists the
broadcast offsets the update took, and its GDOP is √(PDOP² + TDOP²).
satellite_report's decoder is a GNSSDecoder 6 state. See those packages'
release notes for the rest.
apply_record's driver carrier phase offset is in cycles, as GNSSSignals 5's
get_carrier_phase_offset gives it.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
Co-authored-by: Codex <codex@openai.com>
* BitBuffer() is BitBuffer{UInt128}(), and the positional
BitBuffer(code_block_buffer, code_block_buffer_length, found,
prompt_accumulator, prompt_accumulator_integrated_code_blocks[, soft_bits])
is the type's full constructor BitBuffer{B}(...). The positional convenience
CN0UpdateContext(signal, num_code_blocks, num_code_blocks_per_bit,
bit_code_block_index, bit_buffer) is removed: pass the noise density and the
integration time as well, or call CN0UpdateContext(signal, bit_buffer,
num_code_blocks). get_initial_accumulator takes NumAccumulators(M).
length(estimator) of a CorrelatorNoiseEstimator is
length(estimator.buffered). estimator_state_type(estimator, signal) is
removed: write typeof(init_estimator_state(estimator, signal, 0.0Hz,
0.0Hz)). position_uncertainty(estimator) and clock_uncertainty(estimator)
are removed: read navigation_status(estimator).position_std and .clock_std.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>

# [6.1.0](https://github.com/JuliaGNSS/TrackingLoops.jl/compare/v6.0.0...v6.1.0) (2026-10-22)


### Features

* **vector:** report the carrier phase correction the residual PLL estimates ([2b82c9f](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/2b82c9fe2b967885fcd09b38fd98cc65f817baf4))

# [6.0.0](https://github.com/JuliaGNSS/TrackingLoops.jl/compare/v5.1.2...v6.0.0) (2026-10-21)


* feat(estimators)!: carry the bit clock's sync polarity on LoopRecord ([1abc7be](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/1abc7bef9fb3689ae0ddd0f8c6207ce949d8e2fa))
* feat(vector)!: set the carrier NCO from the navigation filter alone ([8f41ff3](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/8f41ff3bd9c1399fc30342e81c98578b1bef5da8))
* refactor(vector)!: rename member_sats to vector_loop_members ([8fe05b9](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/8fe05b920ad995673d009e88c359b524de9e4503))
* refactor(vector)!: rename VectorPLLAndDLL's cycle_time to vt_update_interval ([ad4e0a6](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/ad4e0a6f63945d23bdde95aa8ca4d12b239c8ef1))
* refactor(vector)!: rename VectorTracking to NavigationFilterConfig ([785e5f0](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/785e5f0de2061c85a6661ddcf29a84d4a65da746))
* refactor(vector)!: rename VTStatus to NavigationStatus and its enabled to seeded ([8938ac5](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/8938ac5805253a21d1e720d8de6a54f0fe934c6d))


### Bug Fixes

* **vector:** apply the elevation mask before the measurement update ([2813e9d](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/2813e9d058c8fa6fc6053e4f1756a7552da5d00e))


### Features

* **estimators:** report whether the carrier loop is phase-locked ([874f104](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/874f104dfc13d88b4464814e1f45c3cfb13175d6))


### BREAKING CHANGES

* member_sats is vector_loop_members. Call
vector_loop_members(estimator) where member_sats(estimator) was called;
the result is unchanged.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* VectorTracking is NavigationFilterConfig and
VectorPLLAndDLL's config keyword is filter_config. Construct
NavigationFilterConfig(; ...) where VectorTracking(; ...) was
constructed and pass it as filter_config = ... where config = ... was
passed; filter_config = nothing still solves the scalar PVT only. The
keywords and the defaults are unchanged.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* VectorPLLAndDLL's cycle_time keyword is
vt_update_interval. Pass vt_update_interval = … where cycle_time = … was
passed; the value and its meaning are unchanged.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* VTStatus is NavigationStatus and its enabled field is
seeded. Replace VTStatus with NavigationStatus and status.enabled with
status.seeded; the other fields are unchanged.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* the vector loop's FLL branch is gone, and with it
VectorPLLAndDLL's vector_fll_loop_filter_bandwidth keyword,
LoopBandwidths' vector_fll field and keyword,
default_vector_fll_loop_filter_bandwidth,
effective_vector_fll_loop_filter_bandwidth and
MAX_VECTOR_FLL_LOOP_BANDWIDTH_CYCLE_PRODUCT. Drop them; set the residual
PLL's bandwidth with VectorPLLAndDLL's residual_pll_loop_filter_bandwidth
keyword instead. While a satellite is in the vector loop,
carrier_loop_stage reports VECTOR_LOOP, a new CarrierLoopStage value,
where it reported NARROW_PLL (compare against VECTOR_LOOP there), and
phase_lock_indicator reads the residual PLL's indicator, on the prompts
it rotated, where it read the frozen inner loop's. A fallback releases,
as VT_FALLBACK, every satellite still in the vector loop, those that
missed the cycle's epoch too, which stayed in the loop before.
CarrierLoopStaging's fields changed: its phase-lock averages and
indicator are a PhaseLockDetector in its lock_detector field. Code that
reads them, or builds a staging field by field, follows;
CarrierLoopStaging(filter_type) is unchanged.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* LoopRecord gains a last field, bit_polarity. A host
calling LoopRecord's full positional constructor passes it (0 before the
sync); the other constructors set it.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>

## [5.1.2](https://github.com/JuliaGNSS/TrackingLoops.jl/compare/v5.1.1...v5.1.2) (2026-10-20)


### Bug Fixes

* **vector:** never lock a satellite stepped past an epoch out of the next ones ([610b7a7](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/610b7a793bac6e25e5d961f41c63861656eeb7da))

## [5.1.1](https://github.com/JuliaGNSS/TrackingLoops.jl/compare/v5.1.0...v5.1.1) (2026-10-18)


### Bug Fixes

* **vector:** predict the pseudorange rate as the derivative of the modelled pseudorange ([0e3eb0b](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/0e3eb0bb599d8e2a670ac9f68f0688573b4d1e49))

# [5.1.0](https://github.com/JuliaGNSS/TrackingLoops.jl/compare/v5.0.2...v5.1.0) (2026-10-16)


### Features

* **vector:** run the vector loop's FLL branch at its own 1 Hz bandwidth ([f033f58](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/f033f58246d080caa62e90ce1dc7240dd8f0d4c9))

## [5.0.2](https://github.com/JuliaGNSS/TrackingLoops.jl/compare/v5.0.1...v5.0.2) (2026-10-15)


### Bug Fixes

* **vector:** measure the pseudorange rate from the replica's phase advance over the cycle ([271eda3](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/271eda3ee0e88bc94be4153e2e6b14691eb9934b))

## [5.0.1](https://github.com/JuliaGNSS/TrackingLoops.jl/compare/v5.0.0...v5.0.1) (2026-10-15)


### Bug Fixes

* **vector:** require GNSSDecoder 5.0.3 so a B1C slot taken over by another satellite syncs on its PRN ([c064408](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/c0644081bec58479e432e902e9a8a9270a21e259)), closes [JuliaGNSS/GNSSDecoder.jl#105](https://github.com/JuliaGNSS/GNSSDecoder.jl/issues/105)

# [5.0.0](https://github.com/JuliaGNSS/TrackingLoops.jl/compare/v4.0.1...v5.0.0) (2026-10-14)


* feat(estimators)!: read a synced pilot's records with the four-quadrant discriminators ([0479192](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/047919249e30b8c007e1550fc5a2e0d0d92d7d78))
* feat(estimators)!: stage the carrier loop on phase lock with wide, narrow and FLL-assist bandwidths ([5541252](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/55412526b18844f3cd0c0e32475ddae1d41823b5))
* refactor(discriminators)!: return the PLL phase error in cycles ([24bd911](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/24bd9114eff13964635b42584ef342e9e39bb4a3))
* refactor(loop_filters)!: remove calculate_carrier_frequency_update ([8f92ab0](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/8f92ab0241c3aa65ee25e2081266138ba2bc2923))


### Features

* **discriminators:** add four-quadrant PLL and FLL discriminators ([4f28322](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/4f283227b865535322645f9fead24bbf9a786aa1))


### BREAKING CHANGES

* the carrier bandwidth is split by the stage it applies to.
The estimator keyword and field carrier_loop_filter_bandwidth of
ConventionalPLLAndDLL, ConventionalAssistedPLLAndDLL and
NCOReferencedPLLAndDLL becomes wide_carrier_loop_filter_bandwidth, next to
the new narrow_carrier_loop_filter_bandwidth and
fll_assist_loop_filter_bandwidth; their all-positional constructors take
(wide, narrow, fll_assist, code), and NCOReferencedPLLAndDLL's
predict_landing after them. default_carrier_loop_filter_bandwidth is
replaced by default_wide_carrier_loop_filter_bandwidth (50 Hz),
default_narrow_carrier_loop_filter_bandwidth (18 Hz) and
default_fll_assist_loop_filter_bandwidth (5 Hz); a method of the first does
not widen the NCO-referenced loop, which pulls in at the narrow default.
SatConventionalPLLAndDLL's and SatNCOReferencedPLLAndDLL's
carrier_loop_filter_bandwidth and code_loop_filter_bandwidth fields become
one field bandwidths::LoopBandwidths: read state.bandwidths.wide_carrier,
.narrow_carrier, .fll_assist and .code, and pass bandwidths =
LoopBandwidths(...) to SatConventionalPLLAndDLL's keyword constructors. Both
gain a trailing staging field, read with carrier_loop_stage(state) and
phase_lock_indicator(state), which their keyword constructors start; code
building them positionally must pass the bandwidths and the staging,
TrackingLoops.CarrierLoopStaging(typeof(carrier_loop_filter)) (not
exported). The loops no
longer run the PLL at one 18 Hz with the FLL fed on every record: they pull
in at 50 Hz FLL-assisted, drop the FLL and narrow to 18 Hz on phase lock, so
tracking results differ. For one PLL bandwidth throughout, pass the same
wide and narrow bandwidth. reset_estimator_state keeps the staging, so after
it the loop runs on at the stage it had reached; a release from the vector
loop restarts it. A wider loop tolerates
less command delay: at the default 50 Hz the conventional loop holds through
three records of delay, and at 85 Hz the NCO-referenced loop through five
instead of six once the FLL is dropped.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* fold_record and apply_record take the pre-sync prompts of a
dataless signal with a secondary code (GPS L1C-P and L5Q, Galileo E1C,
E5a-Q, E5b-Q and E6-C, BeiDou B1C-P and B2a-Q) as primary-only, correlated
with a replica that carries no secondary code; a host whose pre-sync replica
carries a secondary chip on every block (as Tracking.jl's carries chip 0)
multiplies such a signal's pre-sync records by that chip, or the
four-quadrant PLL reads a half-cycle error for the PRNs whose chip is
negative. The new is_dataless_with_secondary_code(signal) picks those
signals, so that a host and the carrier phase polarity agree on them. Other
signals need no change. fold_record's positional argument
correlated_pre_sync and apply_record's keyword correlated_pre_sync are
replaced by the keyword overlay_wiped, which defaults to the bit buffer
having synced before the record: pass overlay_wiped = false where
correlated_pre_sync = true was passed, drop correlated_pre_sync = false, and
drop the positional argument from a fold_record call. The LoopRecord
constructor that takes a SignalLoopState no longer takes a previous prompt:
call LoopRecord(signal, filtered_correlator, output, state,
sampling_frequency) in place of LoopRecord(signal, filtered_correlator,
previous_prompt, output, state, sampling_frequency), and drop the read of
state.last_filtered_prompt before apply_record. LoopRecord gains the
trailing field carrier_phase_polarity::Int8, and SignalLoopState the
trailing fields last_previous_prompt::ComplexF64 and
last_carrier_phase_polarity::Int8; code calling their all-positional
constructors must append Int8(0), respectively a zero prompt and Int8(0).
The other LoopRecord constructors default the polarity. The new
SignalLoopState(state; bit_buffer, cn0_estimator, ...) replaces the fields
passed and keeps the others, so code that rebuilds a state to swap a part of
it can use it and need not list every field. A host that builds
records without a SignalLoopState passes carrier_phase_polarity as the ninth
value fold_record returns, and a zero previous prompt where it differs from
the previous record's, to get the four-quadrant discriminators; without it
it tracks as before. Code destructuring fold_record's result positionally
receives the additional value last. wrap_half_cycle is renamed
wrap_phase_error and no longer exported, as only the NCO-referenced loop
needs it: call TrackingLoops.wrap_phase_error(x), which folds into ±1/4
cycle as wrap_half_cycle(x) did, and TrackingLoops.wrap_phase_error(x;
polarity) with a nonzero polarity into ±1/2 cycle.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* pll_disc returns the carrier phase error in cycles (±1/4
cycle) instead of radians (±π/2). Multiply its result by 2π where radians
are needed, and drop a division by 2π where it was fed to a loop filter.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* calculate_carrier_frequency_update is removed. Step a
carrier loop through an estimator's step_loop, or call the loop filter
directly: filter_loop(carrier_loop_filter, phase_error, integration_time,
bandwidth) with the PLL discriminator's phase error in cycles, and with
(phase_error, fll_disc(...)) as the input of a ThirdOrderAssistedBilinearLF.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>

## [4.0.1](https://github.com/JuliaGNSS/TrackingLoops.jl/compare/v4.0.0...v4.0.1) (2026-10-11)


### Bug Fixes

* **bit_buffer:** let the bit-edge noise scale forget a transient ([e7b36e1](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/e7b36e1ffe75497e81a991bd8ebacecc7598dd40))

# [4.0.0](https://github.com/JuliaGNSS/TrackingLoops.jl/compare/v3.0.1...v4.0.0) (2026-10-10)


* feat(vector)!: range on a pilot and decode its data component ([542765b](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/542765b3338b6a273cf7780a4e2a3623e61146e4)), closes [#36](https://github.com/JuliaGNSS/TrackingLoops.jl/issues/36)
* fix(loop_filters)!: give the carrier loop its configured bandwidth, by default a capped 18 Hz ([55e764f](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/55e764ffa8c6347aa5405afebd0bcbab44a8c339)), closes [Tracking.jl#244](https://github.com/Tracking.jl/issues/244) [#245](https://github.com/JuliaGNSS/TrackingLoops.jl/issues/245)


### Bug Fixes

* **discriminators:** return the FLL discriminator in Hz whatever the integration time's unit ([947ed42](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/947ed429c4e16c2325b252d9920b20cd114dfdfc))
* **vector:** leave another pair's data component to the satellite it rides on ([1d64a7a](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/1d64a7a625e831c0f5824a8738692df6b0b3f941))


### BREAKING CHANGES

* VectorPLLAndDLL reads the bit sync, soft bits and C/N₀ from
the records, so build them with `LoopRecord(signal, filtered, previous_prompt,
output, state::SignalLoopState, fs; prn)` after `apply_record`, and call
`step_loop` on every record of a satellite. Its C/N₀ comes from the host's
estimator (NoiseRefCN0Estimator by default, out of lock until it has a noise
density); the `num_prompts_for_cn0_estimation` keyword is gone. A dataless
signal must be paired with its data component. SatConventionalPLLAndDLL and
SatNCOReferencedPLLAndDLL gain a trailing `driver` field, the key of the
driver signal `init_estimator_state` records (`0`, the keyword default, takes
every record to be the driver's); build states with `init_estimator_state`.
SignalLoopState and LoopRecord gained fields. A record of a signal the vector
estimator does not know is ignored unless it is the satellite's driver.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* carrier loops now have the bandwidth they are configured
with, and the default is a flat 18 Hz capped at `0.09 / T_int`. Before,
a loop's actual noise bandwidth was about 5–6× the configured one (about
105 Hz for a 1 ms GPS L1 C/A loop), and the default was `0.018 / T`
divided by the number of coherently integrated code blocks. This applies
to `ConventionalPLLAndDLL`, `ConventionalAssistedPLLAndDLL`,
`NCOReferencedPLLAndDLL`, the inner loop of `VectorPLLAndDLL` and
`calculate_carrier_frequency_update`; `pll_disc` is unchanged.
`default_carrier_loop_filter_bandwidth` returns 18 Hz for every signal,
e.g. instead of 4.5 Hz for Galileo E1B and 1.8 Hz for GPS L1C, and a
carrier bandwidth (default or explicit) is no longer divided by N but
capped at `0.09 / T_int`: an explicit 18 Hz on GPS L1 C/A integrated
over 20 ms runs at 4.5 Hz instead of 0.9 Hz. The 1 ms loops are about
5–6× narrower than before, with less thermal jitter but less dynamic
tolerance, a smaller pull-in range and slower settling. Code that set
`carrier_loop_filter_bandwidth`, or relied on the defaults, for a given
dynamic behaviour must re-tune it; to get approximately the previous
loop back, configure 85 Hz, e.g.
`ConventionalAssistedPLLAndDLL(; carrier_loop_filter_bandwidth = 85.0Hz)`.
Code that overrode `default_carrier_loop_filter_bandwidth` assuming its
value would be divided by N must now return the bandwidth it wants at the
actual integration length. `MAX_LOOP_BANDWIDTH_TIME_PRODUCT` is removed:
use `MAX_CODE_LOOP_BANDWIDTH_TIME_PRODUCT` (the same 0.018) for the code
loop, and `MAX_CARRIER_LOOP_BANDWIDTH_TIME_PRODUCT` (0.09) with
`effective_carrier_loop_filter_bandwidth` for the carrier loop.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>

## [3.0.1](https://github.com/JuliaGNSS/TrackingLoops.jl/compare/v3.0.0...v3.0.1) (2026-10-06)


### Bug Fixes

* **vector:** keep the fixed seed for a singular fix design ([bf2d8df](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/bf2d8dfe50fa66bde62af319a394a06b7d46f439))
* **vector:** seed the filter covariance from the geometry of the scalar fix ([f01d865](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/f01d865d9d01bd539ac7eb1c753ab3f87f4d47c3)), closes [#16](https://github.com/JuliaGNSS/TrackingLoops.jl/issues/16)

# [3.0.0](https://github.com/JuliaGNSS/TrackingLoops.jl/compare/v2.0.0...v3.0.0) (2026-10-05)


* feat(vector)!: run the whole vector-tracking pipeline inside the estimator ([0531407](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/05314072560b6cf34d02014563db5ad20740581e))


### Bug Fixes

* **vector:** release a satellite that rejoins after being dropped while in the vector loop ([feb1e57](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/feb1e57402cd3579c7956acd702ea6476cfc1b8b))


### Features

* let every estimator report the navigation solution, its cycle and its satellites ([525ab35](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/525ab35c031b4b0927e8625e60826ecc15e8f12f))
* let records identify their satellite and replica code phase ([61fe804](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/61fe804288b4f47ec4c7b38df9d5695d91c16a49))


### BREAKING CHANGES

* `VectorPLLAndDLL(inner)` is now
`VectorPLLAndDLL(signals...; inner = ConventionalAssistedPLLAndDLL(), config,
cycle_time = 100ms, lock_cn0_threshold = 30dBHz, max_satellites_per_signal,
approximate_year, enable_ionospheric_correction,
enable_tropospheric_correction)`: list every ranging signal the satellites
use, and pass what used to go to `VectorTrackingState` here. The records it
is stepped with must carry `prn` and `code_phase` (`LoopRecord(...; prn,
sample_offset)`, `CorrelatorOutput(..., code_phase)`) on a time grid shared
by all satellites; a dataless pilot signal is rejected. `VTSat`,
`VTSignalGroup`, `VectorTrackingState` and `update_navigation!` are removed:
step every satellite through `step_loop`, and read
`navigation_solution(estimator)` and `navigation_status(estimator)` instead
of `update_navigation!`'s `(pvt, status)`, `release_reason(estimator,
signal, prn)` instead of `VTSat.release_reason`, and `member_sats(estimator)`
instead of `vt.member_sats`. `position_uncertainty` and `clock_uncertainty`
take the estimator. `decode_soft_bits!` is removed: the estimator decodes
the bits itself. `enable_vector_tracking`, `disable_vector_tracking`,
`set_vector_corrections`, `release_from_vector_tracking`,
`reset_discriminator_accumulators`, `mean_code_discriminator` and
`mean_carrier_discriminator` are no longer exported: the engine drives the
satellite states itself.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>

# [2.0.0](https://github.com/JuliaGNSS/TrackingLoops.jl/compare/v1.1.2...v2.0.0) (2026-10-04)


* build!: depend on PositionVelocityTime, GNSSDecoder and KalmanFilters ([10d8103](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/10d810301a866e6012895e896fae1ba719c624ec))


### Bug Fixes

* **vector:** admit a satellite only once it stands a degree above the horizon ([2490df1](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/2490df16ff7a506a9c7fa589c51a37541da14dbd))
* **vector:** hand a released satellite over at the replica where its command lands ([aad163a](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/aad163a385351e4bec6c111e8f5b9372ea846006))
* **vector:** keep the code-phase advance right across resets and long NCO delays ([f81e5ec](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/f81e5ecefcc2a3ae5dffd9992352638335a58a18))
* **vector:** propagate each cycle by its measured length ([92503d6](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/92503d65457d07b294f6a3a4eb96ecf8c3581e2e))
* **vector:** report only the biases a cycle measured ([815c57f](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/815c57f7b3f9b9ea0dfaf4bd4a978d2fd9671384))
* **vector:** seed from a fresh fix without stale members or a stale epoch offset ([6f383cc](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/6f383ccff6bf802e2b67a82b56e75e63ea392e1d))


### Features

* add the per-record VectorPLLAndDLL around a chosen scalar loop ([f358026](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/f358026d2a22022f819fe8978dadcf00b183e5c2))
* add the vector-tracking filter model ([3c80f7c](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/3c80f7c370a7bcfb478ca647bbc30eed51ee73a3))
* close the loops with update_navigation! ([58d3dee](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/58d3deeb9b76f53bc5f16af1d20cc63c6c48ad4f))


### Performance Improvements

* **vector:** reuse the cycle's predictions when a correction lands at the epoch ([bc43700](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/bc437007c60522cce5eb8c17ee7f8a4bbe604c50))


### BREAKING CHANGES

* TrackingLoops no longer installs on Windows, because
GNSSDecoder's Aff3ct dependency has no Windows build. Linux, macOS and
FreeBSD are unaffected. Stay on TrackingLoops 1.x on Windows.

Co-Authored-By: Claude Opus 5.5 (1M context) <noreply@anthropic.com>

## [1.1.2](https://github.com/JuliaGNSS/TrackingLoops.jl/compare/v1.1.1...v1.1.2) (2026-10-03)


### Bug Fixes

* **discriminators:** refuse VEML taps that all miss the correlation peak ([d16a236](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/d16a23610d52ad6f2b97ad460c0b80d331accaad))

## [1.1.1](https://github.com/JuliaGNSS/TrackingLoops.jl/compare/v1.1.0...v1.1.1) (2026-09-30)

No changes to the package. Replaces the accidental 2.0.0 release.

# [1.1.0](https://github.com/JuliaGNSS/TrackingLoops.jl/compare/v1.0.1...v1.1.0) (2026-09-24)


### Bug Fixes

* **nco_timeline:** refuse a zero capacity and share mean_nco_word's boundary ([0cc577f](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/0cc577fff0f64c38c4d273dacc87e8cfe3eb73f7))
* **record:** empty every C/N₀ estimator when a channel is re-armed ([76d56f3](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/76d56f3217912591917bae52a65811e7d1ea565b))


### Features

* export CorrelatorNoiseEstimator ([d5d9530](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/d5d95302b5794670705410ab36985ade30dcf22a))
* **record:** report a bit-boundary overshoot from apply_record ([850e0ca](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/850e0cad3d6e39a928e566a90ebebdef7f927cea))

## [1.0.1](https://github.com/JuliaGNSS/TrackingLoops.jl/compare/v1.0.0...v1.0.1) (2026-09-23)


### Bug Fixes

* **docs:** name the owner of every cross-reference that leaves this package ([658a5cf](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/658a5cf7a3a9086e4ed861710498be577d1cc863))

# 1.0.0 (2026-09-23)


### Features

* the per-record tracking-loop arithmetic, extracted from Tracking.jl ([76c5269](https://github.com/JuliaGNSS/TrackingLoops.jl/commit/76c5269c7ba37b44d5129fae7f1ec24146bb3848))
