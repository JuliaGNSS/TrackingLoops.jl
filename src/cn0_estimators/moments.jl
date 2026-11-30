"""
$(SIGNATURES)

    MomentsCN0Estimator(; num_averaged_integrations = 100)

Estimate C/N₀ from the second and fourth moments of the latest `num_averaged_integrations` prompts.

The signal power is `√(2 M₂² − M₄)` with `Mₖ = ⟨|P|ᵏ⟩`, clamped at zero: on noise
alone `2 M₂² − M₄` is negative in ~41 % of 100-prompt windows, and such a window
reads no signal rather than a power mirrored from the noise.
"""
struct MomentsCN0Estimator <: AbstractCN0Estimator
    prompt_buffer::Vector{ComplexF64}
    newest_index::Int
    num_buffered::Int
end

function MomentsCN0Estimator(; num_averaged_integrations::Integer = 100)
    num_averaged_integrations > 0 || throw(ArgumentError("`num_averaged_integrations` must be positive"))
    MomentsCN0Estimator(zeros(ComplexF64, num_averaged_integrations), 0, 0)
end

length(estimator::MomentsCN0Estimator) = estimator.num_buffered

"""
$(SIGNATURES)

Writes the prompt into the estimator's buffer and returns the updated estimator,
which replaces `estimator`.
The moment ratio needs no side information, so this estimator implements only
the prompt-only form of `TrackingLoops.update!`; see
[`update!(::AbstractCN0Estimator, ::Any, ::CN0UpdateContext)`](@ref) for the
extension point that also receives the navigation-bit context.
"""
function update!(estimator::MomentsCN0Estimator, prompt)
    buffer_length = length(estimator.prompt_buffer)
    next_index = mod(estimator.newest_index, buffer_length) + 1
    estimator.prompt_buffer[next_index] = prompt
    num_buffered = min(length(estimator) + 1, buffer_length)
    MomentsCN0Estimator(estimator.prompt_buffer, next_index, num_buffered)
end

"""
$(SIGNATURES)

Estimates the CN0 based on the struct `MomentsCN0Estimator`: `-Inf` dB-Hz, no estimate,
from an empty buffer, from prompts without power or from prompts whose moments leave
no signal power (`2 M₂² ≤ M₄`).
"""
function estimate_cn0(estimator::MomentsCN0Estimator, coherent_integration_time)
    length(estimator) == 0 && return -Inf * dBHz
    prompt_buffer = estimator.prompt_buffer
    M₂ = 1 / length(estimator) * sum(abs2, prompt_buffer)
    M₄ = 1 / length(estimator) * sum(x -> abs2(x)^2, prompt_buffer)
    Pd = sqrt(max(2 * M₂^2 - M₄, 0.0))
    noise_power = max(M₂ - Pd, 0.0) # `Pd ≤ M₂` as `M₄ ≥ M₂²`, up to rounding
    SNR = Pd / noise_power
    isnan(SNR) && return -Inf * dBHz
    dBHz(SNR / coherent_integration_time)
end

reset_cn0_estimator!(e::MomentsCN0Estimator) =
    (fill!(e.prompt_buffer, zero(ComplexF64)); MomentsCN0Estimator(e.prompt_buffer, 0, 0))

Base.copy(e::MomentsCN0Estimator) = MomentsCN0Estimator(copy(e.prompt_buffer), e.newest_index, e.num_buffered)
