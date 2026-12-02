# =============================================================================
#  04_CrossSectionCalculations.jl — T_RENTo-Sea
#  Parton–parton cross sections σ_ij(ŝ): screened leading-order pQCD 2→2 matrix elements integrated over t,
#  with a regulated running coupling and the infrared damping factor (ŝ/(ŝ + s0))^ξ.
#
#  All I_ij(ŝ, m, n_f) take m = μ_D² (Debye screening mass squared, GeV²) and return the screened LO squared
#  matrix element integrated over t, normalized so that
#
#      σ_ij(ŝ) = π α_s² / ŝ² · I_ij(ŝ, μ_D², n_f)      [GeV⁻²].
#
#  Requires 01_SettingUp.jl
# =============================================================================


# =============================================================================
#  SCREENED LO pQCD INTEGRALS  I_ij(ŝ, m = μ_D², n_f)
# =============================================================================

"""    L1p(ŝ, m) = ln((m + ŝ)/m), computed as log1p(ŝ/m) so it stays accurate for ŝ ≪ m."""
L1p(ŝ, m) = log1p(ŝ / m)

"""    I_qqp(ŝ, m, nf)  — q q′ → q q′ (different flavors)."""
I_qqp(ŝ, m, nf) = 4 * ŝ * (2m^2 + 3m * ŝ + 2ŝ^2) / (9 * m * (m + ŝ)) - 8 / 9 * (m + ŝ) * L1p(ŝ, m)

"""    I_qq(ŝ, m, nf)  — q q → q q (same flavor), before the identical-particle factor."""
I_qq(ŝ, m, nf) = 4 / 27 * (
    6 * ŝ * (2m^2 + 3m * ŝ + 2ŝ^2) / (m * (m + ŝ))
        - 4 * (6m^2 + 9m * ŝ + 4ŝ^2) / (2m + ŝ) * L1p(ŝ, m)
)

"""    I_gq(ŝ, m, nf)  — g q → g q."""
I_gq(ŝ, m, nf) = 1 / 9 * (
    18ŝ^2 / m - 9m^2 / (m + ŝ) + 5m + 11ŝ
        - (18m + 14ŝ - 4m^2 / ŝ) * L1p(ŝ, m)
)

"""    I_qqbar(ŝ, m, nf)  — q q̄ → q q̄, q′ q̄′ (n_f flavors) and g g, summed."""
I_qqbar(ŝ, m, nf) = 4 * (
    6ŝ^5 - 4m^4 * ŝ - 56m^3 * ŝ^2 - 71m^2 * ŝ^3 - 10m * ŝ^4
        + nf * (4m^3 * ŝ^2 + 6m^2 * ŝ^3 + 2m * ŝ^4)
        + 2m * (2m^4 + 17m^3 * ŝ + 26m^2 * ŝ^2 + 17m * ŝ^3 + 6ŝ^4) * L1p(ŝ, m)
) / (27 * m * ŝ * (2m + ŝ) * (m + ŝ))

"""    I_gg(ŝ, m, nf)  — g g → g g and g g → q q̄ (n_f flavors), summed."""
I_gg(ŝ, m, nf) = (
    2m * ŝ * (m + ŝ) * (2m + ŝ) * (153 - 7nf)
        + 216ŝ^2 * (m + ŝ) * (2m + ŝ)
        + 8m * (m + ŝ) * (2m^2 * nf + 2m * nf * ŝ - 54m * ŝ + nf * ŝ^2 - 27ŝ^2) * L1p(ŝ, m)
) / (24 * m * (m + ŝ) * (2m + ŝ))

# ---- identical-final-state pieces contained in I_gg and I_qqbar (same screening prescription) ----
"""    J_gggg(ŝ, m, nf)  — the g g → g g part of I_gg."""
J_gggg(ŝ, m, nf) = 3 / 4 * ŝ * (17m + 12ŝ) / m - 9ŝ * L1p(ŝ, m)

"""    J_qqbar_gg(ŝ, m, nf)  — the q q̄ → g g part of I_qqbar."""
J_qqbar_gg(ŝ, m, nf) = 16 / 27 * (-7ŝ * (2m + ŝ) + 4 * (2m^2 + 2m * ŝ + ŝ^2) * L1p(ŝ, m)) / (2m + ŝ)


# =============================================================================
#  SYMMETRY FACTOR 1/2 FOR IDENTICAL FINAL-STATE PARTICLES
# =============================================================================
"""    I_qq_sym(ŝ, m, nf) = ½ I_qq  — q q → q q."""
I_qq_sym(ŝ, m, nf) = 0.5 * I_qq(ŝ, m, nf)

"""    I_gg_sym(ŝ, m, nf) = I_gg − ½ J_gggg  — factor ½ on g g → g g only."""
I_gg_sym(ŝ, m, nf) = I_gg(ŝ, m, nf) - 0.5 * J_gggg(ŝ, m, nf)

"""    I_qqbar_sym(ŝ, m, nf) = I_qqbar − ½ J_qqbar_gg  — factor ½ on q q̄ → g g only."""
I_qqbar_sym(ŝ, m, nf) = I_qqbar(ŝ, m, nf) - 0.5 * J_qqbar_gg(ŝ, m, nf)


# =============================================================================
#  CHANNEL SELECTION AND EFFECTIVE CROSS SECTION
# =============================================================================

"""
    choose_I_input(f_i, f_j) -> Function

Integral I_ij for the incoming flavors f_i, f_j (PDG codes or flavor symbols):
g g → I_gg_sym,  g q → I_gq,  q q̄ → I_qqbar_sym,  q q → I_qq_sym,  q q′ → I_qqp.
"""
choose_I_input(f_i::Symbol, f_j::Symbol) = choose_I_input(PDG[f_i], PDG[f_j])

function choose_I_input(f_i, f_j)
    if f_i == 0 && f_j == 0                        # gg
        return I_gg_sym
    elseif f_i == 0 || f_j == 0                    # gq
        return I_gq
    elseif abs(f_i) == abs(f_j) && f_i == -f_j     # qq̄
        return I_qqbar_sym
    elseif abs(f_i) == abs(f_j)                    # qq
        return I_qq_sym
    else                                           # qq′
        return I_qqp
    end
end

"""
    sigma_eff(fi, fj, xi, xj, s, nf, s0, pd = P_DAMP) -> σ [fm²]

Damped parton–parton cross section for flavors fi, fj with momentum fractions xi, xj at collision energy s:

    ŝ      = x_i x_j s
    α_s    = 4π / (β0 ln((ŝ + s0)/Λ²)),   β0 = 11 − (2/3) n_f      [= 12π / ((33 − 2n_f) ln((ŝ + s0)/Λ²))]
    μ_D²   = s0/4                                                   (MUD_FRAC[] · s0)
    σ_ij   = (ŝ/(ŝ + s0))^ξ · π α_s² / ŝ² · I_ij(ŝ, μ_D², n_f)

converted from GeV⁻² to fm². ξ = pd (default 2); ξ > 1 is needed for σ → 0 as ŝ → 0. The single infrared scale
s0 sets both the damping and the screening (μ_D² equals the largest p_T² = ŝ/4 at the threshold ŝ = s0).
Negative values (I_qq̄ < 0 for ŝ ≲ μ_D²) are clamped to 0.
"""
function sigma_eff(fi, fj, xi, xj, s, nf, s0, pd = P_DAMP)
    ŝ = xi * xj * s
    muD2 = MUD_FRAC[] * s0
    beta0 = 11 - (2 / 3) * nf
    αs = 4π / (beta0 * log((ŝ + s0) / Lambda^2))
    I = choose_I_input(fi, fj)
    σ = (π * αs^2 / ŝ^2) * I(ŝ, muD2, nf) * GeV2_to_fm2
    damp = (ŝ / (ŝ + s0))^pd
    return max(damp * σ, 0.0)
end
