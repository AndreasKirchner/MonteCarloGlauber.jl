# =============================================================================
#  08_ComparisonModels.jl — T_RENTo-Sea
#  The two models T_RENTo-Sea is compared with, in the same event format as event_fluct
#  (fields A, B, width, N_coll, N_part), so model_TR, grid_ecc, hole_area_fraction and power_spectrum apply:
#
#    nucleon-level T_RENTo:       Gaussian nucleons of width w, Gamma weights with shape k
#    fixed-constituent T_RENTo:   n_c Gaussian constituents of width v per nucleon, Gamma weights with
#                                 shape k = 1/(n_c σ_fluct²)
#
#  Paper settings (same nuclei as T_RENTo-Sea: fixed_nucleus(), d_min = 0.4 fm, w = 0.4 fm):
#    nucleon-level      k = 1.19 (σ_fluct = 0.918)
#    fixed-constituent  n_c = 5, v = ν = 0.15 fm, σ_fluct = 0.93 → k = 0.231
#  Published calibrations (appendix controls, TRENTo's own nuclei via trento_positions):
#    nucleon-level      w = 0.956 fm, k = 1.19, d_min = 1.27 fm
#    fixed-constituent  n_c = 5, w = 0.92 fm, v = 0.43 fm, σ_fluct = 0.93, d_min = 0.81 fm
#
#  In both models the nucleon–nucleon cross section σ_gg is fit so that σ_inel^NN = SIGMA_NN.
#
#  Requires 01–03 (constants, fixed_nucleus, dist); the events are analyzed with 06
# =============================================================================
using Distributions: Gamma

const SIGMA_NN = 6.7     # fm² — σ_inel^NN at 5 TeV (4.2 fm² at 200 GeV)

# ---- parameter sets ----
const NL = (w = W_NUC, k = 1.19)                               # nucleon-level, paper
const NL_PUB = (w = 0.956, k = 1.19, d_min = 1.27)                 # nucleon-level, published
const FC = (n_c = 5, W = W_NUC, v = nu, σ_fluct = 0.93)        # fixed-constituent, paper
const FC_PUB = (n_c = 5, W = 0.92, v = 0.43, σ_fluct = 0.93, d_min = 0.81)   # fixed-constituent, published


# =============================================================================
#  TRENTo NUCLEI (published calibrations only)
# =============================================================================

"""
    ws_radius(R, a; rmax = R + 10a)

Radius from r² ρ_WS(r) by rejection sampling (as in ws_draw, radius only).
"""
function ws_radius(R, a; rmax = R + 10a)
    while true
        r = rmax * rand()
        rand() < (r / rmax)^2 / (1 + exp((r - R) / a)) && return r
    end
    return
end

const MAX_ANGLE_TRIES = 1000

"""
    trento_positions(nA, R, a, d_min) -> Vector{NTuple{2,Float64}}

TRENTo's nucleus construction: nA radii from Woods–Saxon (one radius R for all nucleons, no neutron skin),
sorted, each given an isotropic direction redrawn (up to MAX_ANGLE_TRIES) until it is at least d_min from every
nucleon already placed; recentered, transverse (x, y) returned.
"""
function trento_positions(nA, R, a, d_min)
    pos = NTuple{3, Float64}[]
    sizehint!(pos, nA)
    for r in sort!([ws_radius(R, a) for _ in 1:nA])
        xyz = (0.0, 0.0, 0.0)
        for _ in 1:MAX_ANGLE_TRIES
            cθ = 2rand() - 1; sθ = sqrt(1 - cθ^2); φ = 2π * rand()
            xyz = (r * sθ * cos(φ), r * sθ * sin(φ), r * cθ)
            all(dist(xyz, q) >= d_min for q in pos) && break
        end
        push!(pos, xyz)
    end
    c = ntuple(k -> sum(q[k] for q in pos) / nA, 3)
    return [(q[1] - c[1], q[2] - c[2]) for q in pos]
end


# =============================================================================
#  NUCLEON-LEVEL T_RENTo
# =============================================================================

"""
    Ein(x; n = 4001)

Ein(x) = ∫_0^x (1 − e^{−t}) / t dt (trapezoid rule). For Gaussian nucleons of width w,
σ_inel^NN = 4π w² Ein(σ_gg / 4π w²).
"""
function Ein(x; n = 4001)
    t = range(0.0, x; length = n)
    f = [ti == 0 ? 1.0 : -expm1(-ti) / ti for ti in t]
    return step(t) * (sum(f) - (f[1] + f[end]) / 2)
end

"""
    sigma_gg_gaussian(σNN, w)

σ_gg such that 4π w² Ein(σ_gg / 4π w²) = σNN (bisection in log σ_gg).
"""
function sigma_gg_gaussian(σNN, w)
    target = σNN / (4π * w^2)
    lo, hi = 1.0e-8, 1.0e4
    for _ in 1:200
        mid = sqrt(lo * hi)
        Ein(mid) < target ? (lo = mid) : (hi = mid)
    end
    return 4π * w^2 * sqrt(lo * hi)
end

"""
    collide_gaussian(xyA, xyB, σgg, w) -> (wA, wB, N_coll)

Nucleon–nucleon collisions with P = 1 − exp(−σ_gg T_NN(b)),  T_NN(b) = exp(−b²/4w²)/(4πw²); pairs beyond 8w skipped.
"""
function collide_gaussian(xyA, xyB, σgg, w)
    wA, wB = falses(length(xyA)), falses(length(xyB))
    Nc = 0
    inv4w2, pref, b2cut = 1 / (4w^2), 1 / (4π * w^2), (8w)^2
    for i in eachindex(xyA), j in eachindex(xyB)
        b2 = (xyA[i][1] - xyB[j][1])^2 + (xyA[i][2] - xyB[j][2])^2
        b2 > b2cut && continue
        if rand() < -expm1(-σgg * pref * exp(-b2 * inv4w2))
            wA[i] = true; wB[j] = true; Nc += 1
        end
    end
    return wA, wB, Nc
end

const SIGMA_GG_NL = sigma_gg_gaussian(SIGMA_NN, NL.w)
const SIGMA_GG_NL_PUB = sigma_gg_gaussian(SIGMA_NN, NL_PUB.w)

"""
    event_nucleon_level(b; w = NL.w, k = NL.k, σgg = SIGMA_GG_NL, posA = nothing, posB = nothing) -> event

Nucleon-level T_RENTo event: every wounded nucleon deposits a Gaussian of width w with weight γ ~ Gamma(k, 1/k)
(mean 1). Nucleon positions default to fresh fixed_nucleus() draws (same geometry as T_RENTo-Sea); pass
trento_positions(A, R_p, a, NL_PUB.d_min) for TRENTo's own nuclei.
"""
function event_nucleon_level(b; w = NL.w, k = NL.k, σgg = SIGMA_GG_NL, posA = nothing, posB = nothing)
    pA = posA === nothing ? fixed_nucleus() : posA
    pB = posB === nothing ? fixed_nucleus() : posB
    xyA = [(q[1] - b / 2, q[2]) for q in pA]
    xyB = [(q[1] + b / 2, q[2]) for q in pB]
    wA, wB, Nc = collide_gaussian(xyA, xyB, σgg, w)
    γ = Gamma(k, 1 / k)
    return (;
        A = [(q[1], q[2], rand(γ)) for q in xyA[wA]], B = [(q[1], q[2], rand(γ)) for q in xyB[wB]],
        width = w, N_coll = Nc, N_part = count(wA) + count(wB),
    )
end


# =============================================================================
#  FIXED-CONSTITUENT T_RENTo
# =============================================================================

"""
    constituents(xc, yc, P; rng) -> n_c positions

P.n_c constituents around the nucleon center (xc, yc), Gaussian with width r = √(W² − v²) per direction, so that
the nucleon width including the constituent width v is W.
"""
constituents(xc, yc, P; rng = Random.default_rng()) =
    (r = sqrt(P.W^2 - P.v^2); [(xc + r * randn(rng), yc + r * randn(rng)) for _ in 1:P.n_c])

"""
    Tpp_constituents(cA, cB, P)

Nucleon–nucleon overlap from constituents: T = Σ_{i∈A, j∈B} exp(−b_ij²/4v²) / (4π v² n_c²).
"""
function Tpp_constituents(cA, cB, P)
    S, inv4v2 = 0.0, 1 / (4 * P.v^2)
    for (xa, ya) in cA, (xb, yb) in cB
        S += exp(-((xa - xb)^2 + (ya - yb)^2) * inv4v2)
    end
    return S / (4π * P.v^2 * P.n_c^2)
end

"""
    sigma_gg_constituents(σNN, P; npairs = 200_000, seed = 2026)

σ_gg such that π b_max² ⟨1 − exp(−σ_gg T)⟩ = σNN over npairs random nucleon pairs (b_max = 6W, seeded),
by bisection in log σ_gg.
"""
function sigma_gg_constituents(σNN, P; npairs = 200_000, seed = 2026)
    rng = Xoshiro(seed); bmax = 6 * P.W
    T = [
        begin
            bb = bmax * sqrt(rand(rng))
            Tpp_constituents(constituents(-bb / 2, 0.0, P; rng), constituents(bb / 2, 0.0, P; rng), P)
        end for _ in 1:npairs
    ]
    σ(g) = π * bmax^2 * mean(x -> -expm1(-g * x), T)
    lo, hi = 1.0e-6, 1.0e6
    σ(hi) < σNN && error("σ_gg bracket too small for σ_NN = $σNN fm²")
    for _ in 1:200
        mid = sqrt(lo * hi)
        σ(mid) < σNN ? (lo = mid) : (hi = mid)
    end
    return sqrt(lo * hi)
end

"""
    collide_constituents(cenA, cenB, cA, cB, σgg, P) -> (wA, wB, N_coll)

Nucleon–nucleon collisions with P = 1 − exp(−σ_gg T(cA_i, cB_j)); pairs of centers beyond 6W + 4r skipped.
"""
function collide_constituents(cenA, cenB, cA, cB, σgg, P)
    wA, wB = falses(length(cA)), falses(length(cB))
    Nc = 0
    b2cut = (6 * P.W + 4 * sqrt(P.W^2 - P.v^2))^2
    for i in eachindex(cA), j in eachindex(cB)
        (cenA[i][1] - cenB[j][1])^2 + (cenA[i][2] - cenB[j][2])^2 > b2cut && continue
        if rand() < -expm1(-σgg * Tpp_constituents(cA[i], cB[j], P))
            wA[i] = true; wB[j] = true; Nc += 1
        end
    end
    return wA, wB, Nc
end

const SIGMA_GG_FC = sigma_gg_constituents(SIGMA_NN, FC)       # ≈ 515 fm² at 5 TeV
const SIGMA_GG_FC_PUB = sigma_gg_constituents(SIGMA_NN, FC_PUB)

"""
    event_fixed_constituent(b; P = FC, σgg = SIGMA_GG_FC, posA = nothing, posB = nothing) -> event

Fixed-constituent T_RENTo event: every constituent of a wounded nucleon deposits a Gaussian of width v with weight
γ / n_c, γ ~ Gamma(k, 1/k), k = 1/(n_c σ_fluct²). Nucleon positions default to fresh fixed_nucleus() draws; pass
trento_positions(A, R_p, a, FC_PUB.d_min) with P = FC_PUB, σgg = SIGMA_GG_FC_PUB for the published model.
"""
function event_fixed_constituent(b; P = FC, σgg = SIGMA_GG_FC, posA = nothing, posB = nothing)
    pA = posA === nothing ? fixed_nucleus() : posA
    pB = posB === nothing ? fixed_nucleus() : posB
    xyA = [(q[1] - b / 2, q[2]) for q in pA]
    xyB = [(q[1] + b / 2, q[2]) for q in pB]
    cA = [constituents(q[1], q[2], P) for q in xyA]
    cB = [constituents(q[1], q[2], P) for q in xyB]
    wA, wB, Nc = collide_constituents(xyA, xyB, cA, cB, σgg, P)
    k = 1 / (P.n_c * P.σ_fluct^2)
    γ = Gamma(k, 1 / k)
    return (;
        A = [(c[1], c[2], rand(γ) / P.n_c) for i in findall(wA) for c in cA[i]],
        B = [(c[1], c[2], rand(γ) / P.n_c) for i in findall(wB) for c in cB[i]],
        width = P.v, N_coll = Nc, N_part = count(wA) + count(wB),
    )
end
