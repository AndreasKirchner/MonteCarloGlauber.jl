# =============================================================================
#  07_FullCollisionSimulation.jl — T_RENTo-Sea
#  End to end: event generation, inelastic cross sections, the s0 calibration, other collision energies, and
#  sweeps of ε_n{2} and holes over impact parameter.
#
#    event_fluct       one Pb+Pb event (parton-level deposition, or whole-nucleon deposition for the ablation)
#    sigma_pp_cfgs     σ_inel^pp from fixed p+p configurations;  calibrate_s0  bisection in s0
#    sigma_AA_inel     σ_inel^PbPb
#    energy_setup      samplers, w0 and s0 at another √s (e.g. 200 GeV)
#    sweep_ecc         ε_n and hole fractions at a list of b
#    run_example       a short end-to-end run
#
#  Requires 01–06
# =============================================================================


# =============================================================================
#  EVENTS
# =============================================================================

"""
    event_fluct(b; S = S_NPDF, wfun = wx, s0 = s0_cal, pdamp = P_DAMP, νc = nu, sval = s,
                whole = false, posA = nothing, posB = nothing) -> event

One T_RENTo-Sea Pb+Pb event at impact parameter b:
  1. parton content of both nuclei from sampler set S (build_nucleus),
  2. nucleon positions from Woods–Saxon (spatial_construction), or the given posA / posB (e.g. fixed_nucleus()),
  3. nuclei shifted to ∓b/2, partons placed with width wfun (w(x) by default),
  4. parton–parton collisions with parton width νc, damping scale s0 and exponent pdamp at energy sval.

Deposition:
  whole = false (the model): only colliding partons deposit,
  whole = true  (ablation):  every parton of a wounded nucleon (≥ 1 colliding parton) deposits.

Returns (; A, B, width, N_coll, N_part, N_wn): depositing partons of each nucleus, parton width, number of binary
parton collisions, number of depositing partons, and number of wounded nucleons.
"""
function event_fluct(
        b; S = S_NPDF, wfun = wx, s0 = s0_cal, pdamp = P_DAMP, νc = nu, sval = s,
        whole = false, posA = nothing, posB = nothing
    )
    momA, flA, typA = build_nucleus(S)
    momB, flB, typB = build_nucleus(S)
    pA = posA === nothing ? spatial_construction(typA, R_p, R_n, a, d_min) : posA
    pB = posB === nothing ? spatial_construction(typB, R_p, R_n, a, d_min) : posB
    PA = distribute_partons(momA, flA, [(q[1] - b / 2, q[2]) for q in pA], wfun)
    PB = distribute_partons(momB, flB, [(q[1] + b / 2, q[2]) for q in pB], wfun)
    wA, wB, Nc = collide(PA, PB, νc, sval; s0 = s0, pdamp = pdamp)

    # wounded nucleons: at least one colliding parton
    idA = reduce(vcat, [fill(t, length(momA[t])) for t in eachindex(momA)])
    idB = reduce(vcat, [fill(t, length(momB[t])) for t in eachindex(momB)])
    nA = falses(length(momA)); nA[idA[wA]] .= true
    nB = falses(length(momB)); nB[idB[wB]] .= true
    Nwn = count(nA) + count(nB)
    if whole
        dA, dB = nA[idA], nB[idB]
        return (; A = PA[dA], B = PB[dB], width = νc, N_coll = Nc, N_part = count(dA) + count(dB), N_wn = Nwn)
    end
    return (; A = PA[wA], B = PB[wB], width = νc, N_coll = Nc, N_part = count(wA) + count(wB), N_wn = Nwn)
end

"""
    ev_retry(evfn, b; max_tries = 100)

Event from the generator `evfn(b)`, redrawn until it has at least one collision (N_coll > 0).
"""
function ev_retry(evfn, b; max_tries = 100)
    for _ in 1:max_tries
        ev = evfn(b)
        ev.N_coll > 0 && return ev
    end
    error("no collision at b = $b fm in $max_tries tries")
end


# =============================================================================
#  INELASTIC CROSS SECTIONS AND THE s0 CALIBRATION
# =============================================================================
const B_MAX_PP = 5.0      # fm — p+p overlap negligible beyond this
const SIGMA_PBPB_DATA = 767.0    # fm² — ALICE hadronic σ^PbPb at √s_NN = 5.02 TeV (7.67 ± 0.25 b)
const SIGMA_PBPB_ERR = 25.0     # fm²

"""
    pp_configs(S, n_cfg, wfun; seed = 777) -> Vector of (PA, PB)

n_cfg fixed p+p configurations: two free nucleons from sampler set S (use S_PDF), partons placed with width wfun,
at impact parameters b = B_MAX_PP √u. Each configuration is seeded (seed + index), so the same configurations
are reused at every s0 and σ_inel^pp(s0) is smooth for the bisection.
"""
function pp_configs(S, n_cfg, wfun; seed = 777)
    cfgs = Vector{Tuple{Vector{PartonT}, Vector{PartonT}}}(undef, n_cfg)
    Threads.@threads :static for ev in 1:n_cfg
        Random.seed!(seed + ev)
        mA, fA = build_nucleon(S)
        mB, fB = build_nucleon(S)
        b = B_MAX_PP * sqrt(rand())
        cfgs[ev] = (
            distribute_partons([mA], [fA], [(-b / 2, 0.0, 0.0)], wfun),
            distribute_partons([mB], [fB], [(b / 2, 0.0, 0.0)], wfun),
        )
    end
    Random.seed!()
    return cfgs
end

"""
    sigma_pp_cfgs(cfgs, s0, nu_c; sval = s, nf = 4, cutoff_sigma = 8.0, pdamp = P_DAMP) -> (σ, δσ) [fm²]

Inelastic p+p cross section from the configurations `cfgs`:

    σ_inel^pp = π b_max² ⟨1 − e^{−Ω}⟩,    Ω = Σ_{k,l} σ_kl T_kl  (opacity_pp),

with its statistical error.
"""
function sigma_pp_cfgs(cfgs, s0, nu_c; sval = s, nf = 4, cutoff_sigma = 8.0, pdamp = P_DAMP)
    ν::Float64 = nu_c; sv::Float64 = sval; pd::Float64 = pdamp
    P = zeros(length(cfgs))
    Threads.@threads for ev in eachindex(cfgs)
        PA, PB = cfgs[ev]
        P[ev] = 1 - exp(-opacity_pp(PA, PB, ν, sv, nf, s0, cutoff_sigma, pd))
    end
    return π * B_MAX_PP^2 * mean(P), π * B_MAX_PP^2 * std(P) / sqrt(length(P))
end

"""
    calibrate_s0(wfun, nu_c; S = S_PDF, sval = s, target = SIGMA_PP_TARGET, n_cfg = 50_000,
                 lo = 0.5, hi = 120.0, iters = 20, pdamp = P_DAMP) -> (s0*, σ, δσ)

The damping scale s0* that reproduces σ_inel^pp = target at energy sval. σ_inel^pp decreases with s0, so s0* is
found by bisection in ln s0 on [lo, hi] over one fixed set of n_cfg configurations. Baseline result:
s0* = 6.28 GeV² at 5 TeV (target 6.7 fm²), 3.19 GeV² at 200 GeV (target 4.2 fm²).
"""
function calibrate_s0(
        wfun, nu_c; S = S_PDF, sval = s, target = SIGMA_PP_TARGET, n_cfg = 50_000,
        lo = 0.5, hi = 120.0, iters = 20, pdamp = P_DAMP
    )
    cfgs = pp_configs(S, n_cfg, wfun)
    l, h = log(lo), log(hi)
    for _ in 1:iters
        mid = (l + h) / 2
        sigma_pp_cfgs(cfgs, exp(mid), nu_c; sval = sval, pdamp = pdamp)[1] > target ? (l = mid) : (h = mid)
    end
    s0s = exp((l + h) / 2)
    (s0s < 1.01lo || s0s > 0.99hi) && @warn "s0* = $(round(s0s, digits = 2)) GeV² sits at the bisection bracket [$lo, $hi]; widen it"
    σ, err = sigma_pp_cfgs(cfgs, s0s, nu_c; sval = sval, pdamp = pdamp)
    return s0s, σ, err
end

"""
    sigma_pp_inel(n_events, wfun; S = S_PDF, s0 = s0_cal, nu_c = nu, sval = s, pdamp = P_DAMP) -> (σ, δσ)

σ_inel^pp from fresh (unseeded) configurations, no bisection.
"""
sigma_pp_inel(n_events, wfun; S = S_PDF, s0 = s0_cal, nu_c = nu, sval = s, pdamp = P_DAMP) =
    sigma_pp_cfgs(pp_configs(S, n_events, wfun; seed = rand(1:(10^8))), s0, nu_c; sval = sval, pdamp = pdamp)

"""
    sigma_AA_inel(n_trials, wfun; S = S_NPDF, s0 = s0_cal, nu_c = nu, sval = s, b_max = 20.0, pdamp = P_DAMP)
        -> (σ, δσ) [fm²]

Inelastic Pb+Pb cross section: π b_max² × (fraction of random-b trials with at least one parton collision),
with the binomial error. Baseline: 784 ± 4 fm² (ALICE: 767 ± 25 fm²).
"""
function sigma_AA_inel(n_trials, wfun; S = S_NPDF, s0 = s0_cal, nu_c = nu, sval = s, b_max = 20.0, pdamp = P_DAMP)
    hits = zeros(Int, n_trials)
    Threads.@threads for t in 1:n_trials
        NA = PartonLevelNucleus(S; wfun = wfun)
        NB = PartonLevelNucleus(S; wfun = wfun)
        PA, PB, _ = displace_nuclei(NA, NB; b_max = b_max)
        hits[t] = any_collision(PA, PB, nu_c, sval; s0 = s0, pdamp = pdamp)
    end
    pf = mean(hits)
    return π * b_max^2 * pf, π * b_max^2 * sqrt(pf * (1 - pf) / n_trials)
end


# =============================================================================
#  OTHER COLLISION ENERGIES
# =============================================================================

"""
    energy_setup(sqrt_s; target, w = W_NUC, ν = nu, n_cfg = 20_000) -> (; s, S, Sp, wfun, w0, s0, σpp, δσpp)

Everything T_RENTo-Sea needs at √s_NN = sqrt_s (GeV): nPDF and free-proton sampler sets on [Q²/s, 1], w0 re-solved
from w and ν with the new x distribution (10⁴ nucleons, seeded), and s0 recalibrated to σ_inel^pp = target.
Example: energy_setup(200.0; target = SIGMA_PP_200) gives s0 ≈ 3.19 GeV².
"""
function energy_setup(sqrt_s; target, w = W_NUC, ν = nu, n_cfg = 20_000)
    sv = sqrt_s^2
    S = npdf_samplers(sv)
    Sp = pdf_samplers(sv)
    Random.seed!(2026)
    xs = reduce(vcat, first(build_nucleon(S)) for _ in 1:10_000)
    Random.seed!()
    w0 = solve_w0(w, ν, diffusion_term(xs))
    wf = x -> w_of_x(x; w0 = w0)
    s0v, σ, δσ = calibrate_s0(wf, ν; S = Sp, sval = sv, target = target, n_cfg = n_cfg, lo = 0.05, hi = 60.0)
    return (; s = sv, S, Sp, wfun = wf, w0, s0 = s0v, σpp = σ, δσpp = δσ)
end


# =============================================================================
#  SWEEPS OVER IMPACT PARAMETER
# =============================================================================

"""
    sweep_ecc(evfn, Bs, N; ns = (2, 3, 4, 5), p_mean = 0) -> (; ecc, H, Nc)

N events at each impact parameter in Bs from the generator `evfn(b)`: ε_n of T_R (grid_ecc on the default grid),
hole area fraction and N_coll per event. ecc[ib, e, kn] feeds eps2_rows(ecc, kn) for ε_n{2}.
"""
function sweep_ecc(evfn, Bs, N; ns = (2, 3, 4, 5), p_mean = 0)
    jobs = [(ib, e) for ib in eachindex(Bs) for e in 1:N]
    ecc = fill(NaN, length(Bs), N, length(ns)); H = fill(NaN, length(Bs), N)
    Nc = zeros(Int, length(Bs), N)
    Threads.@threads for j in eachindex(jobs)
        ib, e = jobs[j]
        ev = ev_retry(evfn, Bs[ib]); Nc[ib, e] = ev.N_coll
        T = model_TR(ev, X, Y; p_mean = p_mean)
        ε, _, _, _ = grid_ecc(T, XV, YV; ns = ns)
        ecc[ib, e, :] .= ε; H[ib, e] = hole_area_fraction(T)
    end
    return (; ecc, H, Nc)
end


# =============================================================================
#  EXAMPLE
# =============================================================================

"""
    run_example(; N = 50, Bs = [0.0, 7.0])

Short end-to-end check: one event at b = 7 fm, σ_inel^pp at the baseline s0, then ε_2{2}, ε_3{2} and the hole
fraction from N events at each b in Bs. For the paper, use N = 1000 and run Julia with threads (julia -t auto).
"""
function run_example(; N = 50, Bs = [0.0, 7.0])
    ev = ev_retry(event_fluct, 7.0)
    @printf("b = 7 fm: N_coll = %d, participant partons = %d, wounded nucleons = %d\n", ev.N_coll, ev.N_part, ev.N_wn)

    σ, δσ = sigma_pp_inel(5_000, wx)
    @printf("σ_inel^pp = %.2f ± %.2f fm² at s0 = %.2f GeV² (target %.1f fm²)\n", σ, δσ, s0_cal, SIGMA_PP_TARGET)

    sw = sweep_ecc(event_fluct, Bs, N)
    for (kn, n) in ((1, 2), (2, 3))
        v, e = eps2_rows(sw.ecc, kn)
        println("ε_$n{2}: ", join([@sprintf("b = %.0f fm: %.3f ± %.3f", Bs[i], v[i], e[i]) for i in eachindex(Bs)], ",  "))
    end
    println("holes:  ", join([@sprintf("b = %.0f fm: %.3f", Bs[i], mean(filter(!isnan, sw.H[i, :]))) for i in eachindex(Bs)], ",  "))
    return sw
end
