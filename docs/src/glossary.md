```@meta
CurrentModule = TrackingLoops
```

# Glossary

The package's terms and the textbook terms they stand for (Kaplan & Hegarty,
*Understanding GPS: Principles and Applications*, 2nd ed. (2006), the edition all cited
section numbers come from; Misra & Enge, *Global Positioning System*; Spilker et al.,
*Global Positioning System: Theory and Applications*; Groves, *Principles of GNSS,
Inertial, and Multisensor Integrated Navigation Systems*, 2nd ed.).

- **Integration** (coherent integration): Kaplan and Hegarty's predetection
  integration, the correlator outputs of one signal summed over one or more primary
  code periods ahead of the discriminators; one hardware dump or a sum of dumps.
  A [`PostCorrelationState`](@ref) holds the latest one of a signal. Its length, the
  *coherent integration time* `T`, is Kaplan and Hegarty's predetection integration
  time, Misra and Enge's coherent averaging time `T_CO` and Van Dierendonck's
  predetection integration interval `T_I`.
  TrackingLoops shortens it to *integration* because it has no noncoherent
  integration: its noncoherent discriminators combine early and late powers within one
  integration. Where both kinds occur, as in acquisition, which sums integrations
  noncoherently, say *coherent integration* and *noncoherent integration*.
- **Prompt**: the on-time correlator, the *punctual* one in some texts.
- **Correlator spacing**: the package's `*_to_prompt_spacing` is one-sided, from prompt
  to early (or late), in chips. Kaplan and Hegarty's early-late spacing `D` is twice it;
  [`dll_disc`](@ref TrackingLoops.dll_disc) normalises its output for any `D`.
- **Batch, chunk**: what a host processes at once. A chunk is a span of samples a
  software receiver correlates in one call (Tracking.jl's `track!`); a batch is the
  integrations of one signal a host hands over together, which share a command issue
  sample index. Neither changes what an integration measures.
- **Bit vs symbol**: outside GNSSDecoder a *bit* is a navigation bit as tracked,
  i.e. a channel symbol before error-correction decoding where the signal has FEC
  (GPS L5, L2C, Galileo E1B, BeiDou B-CNAV), as in GNSSSignals. The textbooks call
  such a value a *symbol*; the package keeps *bit* (`get_soft_bits`) on purpose.
- **Secondary code**: the code overlaid on the primary code, also *Neuman-Hofman
  (NH) code*, and the *product code* with it. A *pilot* is a dataless component.
- **Driver, passenger**: of a satellite's signals on one carrier, the *driver* is
  the one whose integrations close the carrier and code loops; a *passenger* rides on
  the driver's replica and is only demodulated or used for C/N₀. For GPS L1 C/A,
  a signal without a pilot, the signal is its own driver. For a pilot + data pair
  (GPS L5Q + L5I, Galileo E1C + E1B) the pilot drives and the data component is the
  passenger (the *decoding signal* in vector tracking).
- **Vector tracking**: the tracking loops of all satellites closed through one
  navigation filter instead of each on its own (*scalar tracking*): Kaplan and
  Hegarty's *integrated tracker* (§9.2.4.8), "sometimes referred to as vector
  tracking". In the code it is Spilker's *vector delay lock loop* (VDLL, Vol. I,
  ch. 7), which leaves the carrier to its own loops; here the filter commands the
  carrier NCOs too, from the pseudoranges alone without `use_pseudorange_rates`.
  Fusing the pseudorange rates too (`use_pseudorange_rates`, the
  default) makes it a *vector delay/frequency lock loop* (VDFLL), the name Lashley, Bevly
  and Hung use (*Performance Analysis of Vector Tracking Algorithms for Weak GPS Signals
  in High Dynamics*, IEEE J. Sel. Topics Signal Process., 2009), not one from the
  textbooks.
- **Navigation processor**: Groves's name for the part that turns the tracking
  measurements into a navigation solution and, in vector tracking, closes the loops. Its
  *navigation filter* is the Kalman filter with the *process model* (`F`, `Q`) and the
  *measurement model*.
- **Discriminator accumulation**: a member's DLL and FLL discriminators summed over
  its integrations between two updates, whose means the filter takes as measurements:
  the optional averaging *prefilter* of Kaplan and Hegarty's integrated tracker
  (§9.2.4.8), which brings the discriminator rate down to the filter's.
- **Slot**: the navigation processor's per-satellite record in vector tracking (a
  receiver channel in the textbook sense, holding both the driver and the decoding
  signal); a host's hardware channel is per signal.
- **Member**: a satellite in the vector loop, on one ranging signal.
- **Used measurements**: the members whose measurements a navigation filter update
  takes: measurement-ready, with accumulated discriminators, above the horizon. No
  measurement gate selects among them yet; a planned one would take these as its
  candidates.
- **Snapshot**: what a satellite latches at a measurement epoch for the next
  update: replica code phase, carrier Doppler, C/N₀, decoder and bit clock, and the
  discriminators it accumulated.
- **Measurement epoch**: the time point a navigation update estimates the state
  at, a multiple of the update interval `Δt_nav` on the integrations' sample grid.
- **Update**: one navigation update at a measurement epoch: the navigation filter's time
  update and measurement update, or the scalar PVT while the filter does not run;
  `Δt_nav` is the nominal interval between two. The time an update actually
  propagates over, `k·Δt_nav` after `k − 1` skipped epochs, is its *propagation
  interval*. *Cycles* are carrier-phase cycles only.
- **Admission, release**: a satellite is *admitted* to the vector loop once it is
  decoded, healthy, in lock and above the *elevation mask* (`ADMISSION_ELEVATION_MASK`),
  and *released* to its scalar loop when it no longer is or drops below the horizon;
  the update that releases every member after an outage *falls back* to the scalar
  PVT. The filter is *seeded* from a scalar fix.
- **Feedback delay**: the time from a measurement to the *application sample index*
  where a hardware NCO applies the command computed from it: in a scalar loop from the
  *command issue sample index* where the loop computed the command, in the vector loop
  from the measurement epoch of the update that computed it. Spilker's *computation
  delay*, which he requires to be small compared to `1/B_n` for the scalar loops and
  the VDLL (Vol. I, ch. 7); a loop that does not compensate it stays stable only while
  it is short against `1/B_n`.
- **Carrier aiding**: the code loop driven by the carrier Doppler scaled by the
  chip rate over the carrier frequency (Misra and Enge's *rate aiding*). Not the
  *carrier smoothing* of pseudoranges, which some texts also call carrier aiding.
- **Time update, measurement update**: the navigation filter's two Kalman steps,
  *extrapolation* and *update* in some texts. The *innovation* is the prefit
  residual, the measurement against the prediction before the update.
- **Residual PLL**: in vector tracking, the PLL that tracks the residual carrier phase
  of a member against the navigation filter's carrier ramp; it never steers the NCO.
- **Ramp**: the carrier Doppler ramp the navigation filter commands a member's NCO
  with, the predicted Doppler and its rate over the next update interval.
- **Staging**: the scalar carrier loop's stages (FLL-assisted PLL, wide PLL, narrow
  PLL) and the phase-lock indicator that moves it between them
  ([`CarrierLoopStage`](@ref)). The FLL-assisted stage is the *pull-in*: the PLL with
  the FLL assisting it (Kaplan and Hegarty's FLL-assisted PLL, Fig. 5.21(b)), not
  their AFC loop, which is a plain FLL.
- **Loop bandwidth**: the closed-loop noise bandwidth `B_n` (Kaplan & Hegarty's
  `B_n`, one-sided), as every `*_loop_bandwidth` keyword sets it; its product with the
  predetection integration time `T`, `B_n T`, bounds a loop's stability.
- **Units**: values of the API, configuration and loop states carry linear units
  (`Hz`, `s`, `m`), NCO commands included; the navigation filter's matrices and the
  other numeric kernels work on plain numbers, sample indices are integers, and cycles
  and chips are plain.
- **C/N₀**: in dB-Hz where it is a value of the API (the estimators, the satellite
  reports, `min_measurement_cn0`), `-Inf` dB-Hz for no estimate and never `NaN`, as
  Unitful's comparison of a `NaN` level passes every threshold. Nothing computes on
  the dB values: averaging, weighting and margins work on the linear C/N₀ in Hz.

- **`last_` and `previous_`**: in a state, `last_x` is `x` of the latest
  integration and `previous_x` that of the integration before it, next to a `last_`
  field (`previous_filtered_prompt` beside `last_filtered_correlator_bank`, the two
  prompts of the FLL). Locals are not bound by it.

## Sign conventions

- **DLL discriminator** ([`dll_disc`](@ref TrackingLoops.dll_disc)): positive when the
  early correlator outweighs the late one, i.e. the replica code lags the incoming
  code; the code NCO then runs faster. In chips.
- **Carrier Doppler**: positive for a closing satellite (the received frequency above
  the nominal one).
- **Pseudorange rate**: positive while the satellite recedes, as PositionVelocityTime
  reports it; a carrier Doppler `f_D` corresponds to a pseudorange rate `-λ f_D`.
- **Carrier phase**: accumulates the carrier Doppler, so it grows while the satellite
  closes; Misra and Enge's carrier phase grows with range instead.
- **Innovation and post-fit residual**: measured minus predicted (observed minus
  computed), as PositionVelocityTime reports residuals. Axelrad and Brown (Parkinson &
  Spilker, Vol. I, ch. 9) and Misra and Enge define a *residual* as predicted minus
  measured, the opposite sign.
