"""
$(SIGNATURES)

Code phase error in chips from the noncoherent early-minus-late envelope normalized
discriminator `(2 - d) / 2 * (E - L) / (E + L)` for early-late spacing `d` in chips
(`1/2 * (E - L) / (E + L)` at 1 chip). `d` is Kaplan & Hegarty's `D`, the early-to-late
distance, twice the correlator bank's early-late-to-prompt spacing. Positive when the early correlator outweighs the
late one: the replica code lags the incoming code, and the code NCO must run faster.
Returns zero if both early and late correlators are zero.

See: Kaplan & Hegarty, "Understanding GPS: Principles and Applications", 2nd ed.,
Table 5.5; GNSS-SDR tracking_discriminators.cc.
"""
function dll_disc(
    signal::AbstractGNSSSignal,
    correlator_bank::EarlyPromptLateCorrelatorBank,
    code_doppler,
    sampling_freq,
)
    code_freq = code_doppler + get_chip_rate(signal)
    code_phase_delta = code_freq / sampling_freq
    E = abs(get_early(correlator_bank))
    L = abs(get_late(correlator_bank))
    distance_between_early_and_late =
        calc_early_late_sample_spacing(correlator_bank, sampling_freq, code_freq) *
        code_phase_delta
    envelope = E + L
    iszero(envelope) && return 0.0
    (2 - distance_between_early_and_late) / 2 * (E - L) / envelope
end

# Piecewise-linear sine-BOC(1,1) autocorrelation envelope |R(τ)| (infinite bandwidth,
# long-code approximation): the main peak falls from 1 with slope −3 to the zero crossing
# at 1/3 chips, the (negative) side lobe's envelope rises with slope +3 to 1/2 at
# 0.5 chips and falls with slope −1 to zero at 1 chip.
_boc11_envelope(offset) =
    offset < 1 / 3 ? 1 - 3 * offset :
    offset < 1 / 2 ? 3 * offset - 1 : offset < 1 ? 1 - offset : 0.0

# Mean of the one-sided derivatives, so a correlator exactly on a knot (e.g. the side-lobe
# vertex at 0.5 chips under coarse sampling) gets the slope its ± excursions produce.
function _boc11_envelope_slope(offset)
    right = offset < 1 / 3 ? -3.0 : offset < 1 / 2 ? 3.0 : offset < 1 ? -1.0 : 0.0
    left = offset <= 1 / 3 ? -3.0 : offset <= 1 / 2 ? 3.0 : offset <= 1 ? -1.0 : 0.0
    (left + right) / 2
end

# VEML S-curve slope at the origin for inner and outer correlator offsets in chips: each
# correlator pair contributes −2·slope·τ to the numerator and 2·|R| to the denominator.
_veml_discriminator_slope(inner_offset, outer_offset) =
    -(_boc11_envelope_slope(inner_offset) + _boc11_envelope_slope(outer_offset)) /
    (_boc11_envelope(inner_offset) + _boc11_envelope(outer_offset))

"""
$(SIGNATURES)

Code phase error in chips from the noncoherent very-early-minus-late envelope
normalized discriminator `(VE + E - VL - L) / (VE + E + VL + L)` for
BOC(1,1)-dominant signals (Galileo E1, GPS L1C, BeiDou B1C), divided by its S-curve
slope so the output is in chips.
The slope (`4 / (2 − 3·0.15 − 0.6) ≈ 4.2` for the default ±0.15/±0.6 chip correlators) is
evaluated on the piecewise-linear sine-BOC(1,1) envelope at the sample-quantized correlator
offsets, as GNSS-SDR's `CalculateSlopeAbs` on `SinBocCorrelationFunction` does.
Against full CBOC/TMBOC a residual gain error remains; the discriminator is linear
only within the inner correlator offset.
Returns zero if all four early and late correlators are zero.

Throws an `ArgumentError` if both quantized correlator offsets are one chip or more (slope
undefined), which a coarse sampling rate can cause for shifts just below one chip.

Raw discriminator form from:
https://gnss-sdr.org/docs/sp-blocks/tracking/#implementation-galileo_e1_dll_pll_veml_tracking
"""
function dll_disc(
    signal::AbstractGNSSSignal,
    correlator_bank::VeryEarlyPromptLateCorrelatorBank,
    code_doppler,
    sampling_freq,
)
    code_freq = code_doppler + get_chip_rate(signal)
    code_phase_delta = upreferred(code_freq / sampling_freq)
    inner_offset =
        calc_correlator_sample_offset(
            correlator_bank.preferred_early_late_to_prompt_spacing,
            sampling_freq,
            code_freq,
        ) * code_phase_delta
    outer_offset =
        calc_correlator_sample_offset(
            correlator_bank.preferred_very_early_late_to_prompt_spacing,
            sampling_freq,
            code_freq,
        ) * code_phase_delta
    # Constant message: this path is compiled with `juliac --trim`.
    min(inner_offset, outer_offset) < 1 || throw(
        ArgumentError(
            "VEML dll_disc: both correlator offsets are one chip or more at this sampling " *
            "frequency, where the BOC(1,1) correlation peak has vanished; " *
            "use code shifts below one chip.",
        ),
    )
    slope = _veml_discriminator_slope(inner_offset, outer_offset)
    VE = abs(get_very_early(correlator_bank))
    E = abs(get_early(correlator_bank))
    L = abs(get_late(correlator_bank))
    VL = abs(get_very_late(correlator_bank))
    envelope = VE + E + VL + L
    iszero(envelope) && return 0.0
    raw = (VE + E - VL - L) / envelope
    # A locally flat S-curve cannot be calibrated; functional layouts have slope > 0.
    slope == 0 ? raw : raw / slope
end

"""
$(SIGNATURES)

Carrier phase error in cycles, the unit the carrier loop filter takes alongside the
FLL's Hz. With `polarity = 0` (default) it is the two-quadrant Costas discriminator
`atan(Q / I) / 2π`: insensitive to data or secondary-code sign flips, range ±1/4
cycle. With the prompt's sign as `polarity` (±1) it is the four-quadrant
`atan(Q, I) / 2π` of `polarity * prompt`, range ±1/2 cycle, worth up to 6 dB of
tracking threshold. A wrong `polarity` reads as half a cycle of error, so pass ±1
only where the prompt's sign is known: a dataless signal, synced to its secondary
code. A zero prompt carries no phase information and returns zero in either mode.

See: Kaplan & Hegarty, "Understanding GPS: Principles and Applications", 2nd ed.,
Tables 5.2 and 5.3.
"""
function pll_disc(correlator_bank; polarity::Real = 0)
    p = get_prompt(correlator_bank)
    iszero(p) && return 0.0
    iszero(polarity) && return atan(imag(p) / real(p)) / 2π
    q = polarity * p
    atan(imag(q), real(q)) / 2π
end

"""
    wrap_phase_error(phase_error; polarity = 0)

Fold a carrier-phase error in cycles into the range of [`pll_disc`](@ref) with the
same `polarity`: ±1/4 cycle for the Costas PLL (`polarity = 0`; a bit flip turns
the prompt by half a cycle), ±1/2 for the four-quadrant one. Exact inside it.
"""
wrap_phase_error(phase_error; polarity::Real = 0) =
    rem(phase_error, iszero(polarity) ? 0.5 : 1.0, RoundNearest)

"""
$(SIGNATURES)

Carrier frequency error in `Hz`, whatever unit the time carries, from the rotation
between the previous and current prompt over `prompt_interval`, the time between the two
prompts' centres (the coherent integration time for back-to-back integrations); zero
if either prompt is zero. With `polarity = 0` (default) the two-quadrant
`atan(cross / dot)`, insensitive to a sign flip between the prompts, range
±1 / (4 · `prompt_interval`). With `polarity = ±1` the four-quadrant `atan(cross, dot)`,
range ±1 / (2 · `prompt_interval`); it needs both prompts to share their sign, as for
[`pll_disc`](@ref). Which sign does not matter (it cancels in the product), only
whether `polarity` is nonzero.

See: Kaplan & Hegarty, "Understanding GPS: Principles and Applications", 2nd ed.,
Table 5.4, for the four-quadrant form (`ATAN2(dot, cross) / (t₂ − t₁)`); the two-quadrant
`atan(cross / dot)` is not in that table (it is PocketSDR's Costas FLL). Kaplan & Hegarty
take disjoint prompt pairs, reusing no prompt in the next discriminator; here each prompt
is paired with the previous one, so every prompt enters two consecutive discriminators
and their noise is correlated.
"""
function fll_disc(
    correlator_bank,
    previous_prompt,
    prompt_interval;
    polarity::Real = 0,
)
    current_prompt = get_prompt(correlator_bank)
    if iszero(previous_prompt) || iszero(current_prompt)
        return 0.0Hz
    end

    result = conj(previous_prompt) * current_prompt
    cross = imag(result)
    dot = real(result)

    # Two-quadrant: `cross / dot` is ±Inf where `dot` is zero, which `atan` maps to ±π/2.
    rotation = iszero(polarity) ? atan(cross / dot) : atan(cross, dot)
    return uconvert(Hz, rotation / (2 * pi * prompt_interval))
end
