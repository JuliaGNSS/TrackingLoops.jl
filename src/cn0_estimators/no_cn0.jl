"""
$(SIGNATURES)

A C/N₀ estimator that estimates nothing: it keeps no state, does no work per
integration, and reports `-Inf dB-Hz`. Use it to say **"this signal's C/N₀ is not
measured"** rather than publish a number that cannot be trusted — for a
non-driver signal whose C/N₀ nobody reads (e.g.
`cn0_estimator = (NWPRCN0Estimator(), NoCN0Estimator())` on a multi-signal
`Tracking.TrackedSat`), or as [`NWPRCN0Estimator`](@ref)'s
`fallback` in place of the [`MomentsCN0Estimator`](@ref), which reads noise as
20–30 dB-Hz about half the time, where no coherent window exists
(`NWPRCN0Estimator(; fallback = NoCN0Estimator())`). The per-integration saving is under
1 % of a correlation, so this is for honesty, not speed.

`-Inf` and not `NaN` because, with Unitful's `Level` comparison,
`NaN dB-Hz >= threshold` is `true` for every threshold, so a `NaN` would clear
every lock detector. `-Inf` compares `false` against any finite threshold. This
is the package-wide convention for a missing estimate.
"""
struct NoCN0Estimator <: AbstractCN0Estimator end

"""
$(SIGNATURES)

Ignore the prompt and return the estimator unchanged — [`NoCN0Estimator`](@ref)
holds no state.
"""
update!(estimator::NoCN0Estimator, prompt) = estimator

"""
$(SIGNATURES)

Always `-Inf dB-Hz`; see [`NoCN0Estimator`](@ref) for why that value and not
`NaN`.
"""
estimate_cn0(::NoCN0Estimator, coherent_integration_time) = -Inf * dBHz

reset_cn0_estimator!(e::NoCN0Estimator) = e

Base.copy(e::NoCN0Estimator) = e
