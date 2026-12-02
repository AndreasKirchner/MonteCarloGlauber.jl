# =============================================================================
#  05_PairwiseCollisionGeometry.jl — T_RENTo-Sea
#  Colliding two parton-resolved nuclei and building the reduced thickness:
#    - impact parameter: shift nucleus A by −b/2 and nucleus B by +b/2 along x
#    - parton–parton collisions: P_coll = 1 − exp(−σ_kl T_kl(b_kl)), Gaussian partons of width ν
#    - participant thickness T_{A,B}(r) = Σ_k x_k T_p(r − r_k) over colliding partons only
#    - reduced thickness T_R = ((T_A^p + T_B^p)/2)^{1/p}
#
#  Requires 01_SettingUp.jl, 04_CrossSectionCalculations.jl
# =============================================================================


# =============================================================================
#  IMPACT PARAMETER
# =============================================================================

"""
    shift_nuclei(P1, P2, b) -> (P1′, P2′)

Place two parton lists at impact parameter b: nucleus 1 shifted by −b/2 and nucleus 2 by +b/2 along x.
"""
shift_nuclei(P1, P2, b) = (
    [(p[1] - b / 2, p[2], p[3], p[4]) for p in P1],
    [(p[1] + b / 2, p[2], p[3], p[4]) for p in P2],
)

"""
    displace_nuclei(partons1, partons2; b_max = 20.0) -> (P1, P2, b)

Random impact parameter, uniform in transverse area (dP ∝ b db) on [0, b_max]: b = b_max √u, u ~ U(0, 1).
"""
function displace_nuclei(partons1, partons2; b_max = 20.0)
    b = b_max * sqrt(rand())
    P1, P2 = shift_nuclei(partons1, partons2, b)
    return P1, P2, b
end


# =============================================================================
#  PARTON–PARTON COLLISIONS
# =============================================================================

"""
    collide(PA, PB, nu, s; nf = 4, s0 = s0_cal, pdamp = P_DAMP, cutoff_sigma = 8.0) -> (wA, wB, N_coll)

Every parton pair (k ∈ A, l ∈ B) collides with probability

    P_coll = 1 − exp(−σ_kl T_kl),    T_kl = exp(−b_kl² / 4ν²) / (4πν²),

where σ_kl = sigma_eff(f_k, f_l, x_k, x_l, s, n_f, s0, ξ) and b_kl is the transverse distance between the two
partons. T_kl = ∫ T_p(r − r_k) T_p(r − r_l) d²r is the overlap of two Gaussian partons of width ν
(T_p as in add_thickness!). Pairs farther apart than cutoff_sigma · ν are
skipped: partons of B are binned into cells of that size and each parton of A checks the 9 neighbouring cells.

Returns Boolean masks of the colliding (participant) partons in A and B, and the number of binary collisions.
"""
function collide(PA, PB, nu, s; nf = 4, s0 = s0_cal, pdamp = P_DAMP, cutoff_sigma = 8.0)
    rc = cutoff_sigma * nu; rc2 = rc^2
    inv4nu2 = 1 / (4nu^2); pref = 1 / (4π * nu^2)
    wA = falses(length(PA)); wB = falses(length(PB)); Nc = 0
    cells = Dict{Tuple{Int, Int}, Vector{Int}}()
    for j in eachindex(PB)
        push!(get!(cells, (floor(Int, PB[j][1] / rc), floor(Int, PB[j][2] / rc)), Int[]), j)
    end
    for i in eachindex(PA)
        xi, yi, mi, fi = PA[i]
        cx, cy = floor(Int, xi / rc), floor(Int, yi / rc)
        for dx in -1:1, dy in -1:1
            js = get(cells, (cx + dx, cy + dy), nothing)
            js === nothing && continue
            for j in js
                xj, yj, mj, fj = PB[j]
                b2 = (xi - xj)^2 + (yi - yj)^2
                b2 > rc2 && continue
                if rand() < 1 - exp(-sigma_eff(fi, fj, mi, mj, s, nf, s0, pdamp) * pref * exp(-b2 * inv4nu2))
                    wA[i] = true; wB[j] = true; Nc += 1
                end
            end
        end
    end
    return wA, wB, Nc
end

"""
    any_collision(PA, PB, nu, s; nf = 4, s0 = s0_cal, pdamp = P_DAMP, cutoff_sigma = 8.0) -> Bool

Same collision rule as `collide`, but returns as soon as one parton pair collides. Used for σ_inel^PbPb.
"""
function any_collision(PA, PB, nu, s; nf = 4, s0 = s0_cal, pdamp = P_DAMP, cutoff_sigma = 8.0)
    rc = cutoff_sigma * nu; rc2 = rc^2
    inv4nu2 = 1 / (4nu^2); pref = 1 / (4π * nu^2)
    cells = Dict{Tuple{Int, Int}, Vector{Int}}()
    for j in eachindex(PB)
        push!(get!(cells, (floor(Int, PB[j][1] / rc), floor(Int, PB[j][2] / rc)), Int[]), j)
    end
    for i in eachindex(PA)
        xi, yi, mi, fi = PA[i]
        cx, cy = floor(Int, xi / rc), floor(Int, yi / rc)
        for dx in -1:1, dy in -1:1
            js = get(cells, (cx + dx, cy + dy), nothing)
            js === nothing && continue
            for j in js
                xj, yj, mj, fj = PB[j]
                b2 = (xi - xj)^2 + (yi - yj)^2
                b2 > rc2 && continue
                rand() < 1 - exp(-sigma_eff(fi, fj, mi, mj, s, nf, s0, pdamp) * pref * exp(-b2 * inv4nu2)) && return true
            end
        end
    end
    return false
end

"""
    opacity_pp(PA, PB, nu, s, nf, s0, cutoff_sigma, pd = P_DAMP) -> Ω

Opacity of one p+p configuration, Ω = Σ_{k,l} σ_kl T_kl(b_kl), so that P(inelastic) = 1 − e^{−Ω}.
Used for σ_inel^pp and the s0 calibration.
"""
function opacity_pp(PA, PB, nu, s, nf, s0, cutoff_sigma, pd = P_DAMP)
    inv4nu2 = 1 / (4nu^2); pref = 1 / (4π * nu^2); rc2 = (cutoff_sigma * nu)^2
    Ω = 0.0
    for (xi, yi, mi, fi) in PA, (xj, yj, mj, fj) in PB
        b2 = (xi - xj)^2 + (yi - yj)^2
        b2 > rc2 && continue
        Ω += sigma_eff(fi, fj, mi, mj, s, nf, s0, pd) * pref * exp(-b2 * inv4nu2)
    end
    return Ω
end


# =============================================================================
#  THICKNESS FUNCTIONS
# =============================================================================

"""
    add_thickness!(T, X, Y, partons, nu; nsig = 8.0) -> T

Add the participant thickness of `partons` to the grid T (axes X, Y):

    T(r) += Σ_k x_k T_p(r − r_k),    T_p(r) = exp(−r²/2ν²) / (2πν²),

so each parton deposits a Gaussian of width ν weighted by its momentum fraction x_k (paper Eq. 8).
Each Gaussian is evaluated only within nsig · ν of its center.
"""
function add_thickness!(T, X, Y, partons, nu; nsig = 8.0)
    dx, dy = step(X), step(Y)
    x0, y0 = first(X), first(Y)
    nx, ny = length(X), length(Y)
    rc = nsig * nu
    norm_p = 1 / (2π * nu^2)
    inv2nu2 = 1 / (2 * nu^2)
    @inbounds for p in partons
        xp, yp, wp = p[1], p[2], p[3]
        ix1 = max(1, floor(Int, (xp - rc - x0) / dx) + 1)
        ix2 = min(nx, ceil(Int, (xp + rc - x0) / dx) + 1)
        iy1 = max(1, floor(Int, (yp - rc - y0) / dy) + 1)
        iy2 = min(ny, ceil(Int, (yp + rc - y0) / dy) + 1)
        for iy in iy1:iy2
            ey = (Y[iy] - yp)^2
            for ix in ix1:ix2
                T[ix, iy] += wp * norm_p * exp(-((X[ix] - xp)^2 + ey) * inv2nu2)
            end
        end
    end
    return T
end

"""    thickness(partons, nu)  — participant thickness of `partons` on the default grid (X, Y)."""
thickness(partons, nu) = add_thickness!(zeros(length(X), length(Y)), X, Y, partons, nu)

"""
    reduced_thickness(TA, TB, p)

Generalized mean of the two participant thicknesses,

    T_R = ((T_A^p + T_B^p) / 2)^{1/p},

with p = 0 → geometric mean √(T_A T_B) (baseline), and for p < 0, T_R = 0 wherever T_A or T_B vanishes.
"""
function reduced_thickness(TA, TB, p)
    if p == 0
        return sqrt.(TA .* TB)
    elseif p < 0
        return map((ta, tb) -> (ta > 0 && tb > 0) ? ((ta^p + tb^p) / 2)^(1 / p) : 0.0, TA, TB)
    else
        return ((TA .^ p .+ TB .^ p) ./ 2) .^ (1 / p)
    end
end
