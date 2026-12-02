# =============================================================================
#  02_FluctuatingConstituentSampling.jl — T_RENTo-Sea
#  Sampling one nucleon parton by parton from the (n)PDF number densities:
#    - inverse-CDF samplers for x on the log grid [x_min, 1]
#    - number integrals N_i = ∫ f_i dx, which set the species weights λ_i = N_i / Σ_j N_j
#    - momentum integrals ∫ x f_i dx, which set the stopping target T
#    - the nucleon draw: valence uud, then one gluon or one q q̄ pair per draw, with two stopping rules
#    - sampler sets for free protons (CT18ANLO) and bound protons (EPPS21) at any √s
#
#  Requires 01_SettingUp.jl
# =============================================================================


# =============================================================================
#  INVERSE-CDF SAMPLING
# =============================================================================

"""
    build_sampler(xgrid, Q, density) -> () -> x

Inverse-CDF sampler for the number density `density(x, Q)` on `xgrid`. The CDF is built by the trapezoid rule,

    F(x_i) = Σ_{j ≤ i} ½ [f(x_j) + f(x_{j−1})] (x_j − x_{j−1}),   normalized so that F(x_max) = 1,

with negative density values clipped to 0. Each call draws u ~ U(0, 1) and returns F⁻¹(u) by linear interpolation.
"""
function build_sampler(xgrid, Q, density)
    cdf = zeros(length(xgrid))
    for i in 2:length(xgrid)
        dx = xgrid[i] - xgrid[i - 1]
        trap_slice = 0.5 * (max(density(xgrid[i], Q), 0.0) + max(density(xgrid[i - 1], Q), 0.0)) * dx
        cdf[i] = cdf[i - 1] + trap_slice
    end
    cdf ./= cdf[end]

    return function ()
        u = rand()
        i = clamp(searchsortedfirst(cdf, u), 2, length(xgrid))
        t = (u - cdf[i - 1]) / (cdf[i] - cdf[i - 1] + eps())   # eps() avoids 0/0 where the density vanishes
        return xgrid[i - 1] + t * (xgrid[i] - xgrid[i - 1])
    end
end

"""
    number_integral(xgrid, Q, density)

Number of partons N_i = ∫_{x_min}^1 f_i(x, Q) dx (trapezoid rule, negative values clipped to 0).
For valence quarks N_{u_v} ≈ 2 and N_{d_v} ≈ 1.
"""
function number_integral(xgrid, Q, density)
    Norm_factor = 0.0
    for i in 2:length(xgrid)
        dx = xgrid[i] - xgrid[i - 1]
        Norm_factor += 0.5 * (max(density(xgrid[i], Q), 0.0) + max(density(xgrid[i - 1], Q), 0.0)) * dx
    end
    return Norm_factor
end

"""
    momentum_integral(xg, Q, density)

Momentum carried by one species, ∫_{x_min}^1 x f_i(x, Q) dx (trapezoid rule, negative values clipped to 0).
"""
function momentum_integral(xg, Q, density)
    M = 0.0
    for i in 2:length(xg)
        M += 0.5 * (xg[i] * max(density(xg[i], Q), 0.0) + xg[i - 1] * max(density(xg[i - 1], Q), 0.0)) * (xg[i] - xg[i - 1])
    end
    return M
end

"""
    total_momentum(xg, Q, uv, dv, g, seaf)

Stopping target T = ∫ Σ_i x f_i dx on [x_min, 1] for the species that are sampled:

    T = ∫ x (u_v + d_v + g) dx + 2 Σ_{q = ū, d̄, s, c} ∫ x f_q dx,

where the factor 2 counts the sea quark and antiquark, both drawn from the q̄ density.
T ≈ 1.000 for CT18ANLO and ≈ 0.978 for EPPS21 at √s = 5 TeV.
"""
total_momentum(xg, Q, uv, dv, g, seaf) =
    momentum_integral(xg, Q, uv) + momentum_integral(xg, Q, dv) + momentum_integral(xg, Q, g) +
    2sum(momentum_integral(xg, Q, (x, Q) -> seaf(x, Q, id)) for id in sea_quarks_ids)

"""
    cat_draw_species(w_i, sea_for_sampling_ids) -> Int

Categorical draw of one sea species (PDG code) from `sea_for_sampling_ids` = (g, ū, d̄, s, c) with
probabilities λ_i = N_i / Σ_j N_j.
"""
function cat_draw_species(w_i, sea_for_sampling_ids)
    u = rand()
    tester = 0.0
    for (id, wt) in zip(sea_for_sampling_ids, w_i)
        tester += wt
        if tester >= u
            return id
        end
    end
    return sea_for_sampling_ids[end]
end


# =============================================================================
#  SAMPLER SETS
# =============================================================================

# stopping target T per sampler set, keyed by its u_v sampler (filled by sampler_set)
MOM_TARGET = IdDict{Any, Float64}()

"""
    sampler_set(xg, uv, dv, g, seaf) -> NamedTuple (u_val, d_val, gluons, sea, w_i)

Everything needed to draw nucleons from one PDF set on the grid `xg`: inverse-CDF samplers for u_v, d_v, g and
each sea species, and the species weights λ_i = N_i / Σ_j N_j for (g, ū, d̄, s, c). Also stores the stopping
target T = total_momentum(...) in `MOM_TARGET`.
"""
function sampler_set(xg, uv, dv, g, seaf)
    Ns = (
        number_integral(xg, Q, g),
        (number_integral(xg, Q, (x, Q) -> seaf(x, Q, id)) for id in sea_quarks_ids)...,
    )
    S = (
        u_val = build_sampler(xg, Q, uv),
        d_val = build_sampler(xg, Q, dv),
        gluons = build_sampler(xg, Q, g),
        sea = Dict(id => build_sampler(xg, Q, (x, Q) -> seaf(x, Q, id)) for id in sea_quarks_ids),
        w_i = Ns ./ sum(Ns),
    )
    MOM_TARGET[S.u_val] = total_momentum(xg, Q, uv, dv, g, seaf)
    return S
end

"""
    npdf_samplers(s_val; ngrid = 5000)

Bound-proton (EPPS21) sampler set at squared collision energy s_val in GeV² (e.g. 200.0^2), on a log grid
starting at x_min = Q²/s_val.
"""
npdf_samplers(s_val; ngrid = 5000) =
    sampler_set(10 .^ range(log10(Q2 / s_val), 0.0; length = ngrid), u_valence, d_valence, g_density, sea_density)

"""
    pdf_samplers(s_val; ngrid = 5000)

Free-proton (CT18ANLO) sampler set at squared collision energy s_val in GeV² (e.g. 200.0^2), on a log grid
starting at x_min = Q²/s_val.
"""
pdf_samplers(s_val; ngrid = 5000) =
    sampler_set(10 .^ range(log10(Q2 / s_val), 0.0; length = ngrid), u_valence_p, d_valence_p, g_density_p, sea_density_p)


# =============================================================================
#  NUCLEON SAMPLING
# =============================================================================

"""
    draw_nucleon(u_val, d_val, gluons, sea, w_i, sea_for_sampling_ids; target = 1.0, closest = false)
        -> (xs, flavors, x_tot)

Draw one proton parton by parton. The valence quarks u u d come first; then each draw picks a species with
probability λ_i and adds either one gluon or one q q̄ pair (both x drawn from the q̄ density), until

    x_tot = Σ_k x_k ≥ target.

`closest = false`: stop there (the "x_tot ≥ 1" rule, with target = 1).
`closest = true`:  keep or drop the last draw, whichever leaves x_tot closer to `target` (use target = T).
Returns the raw fractions, flavors and x_tot, before any rescaling.
"""
function draw_nucleon(u_val, d_val, gluons, sea, w_i, sea_for_sampling_ids; target = 1.0, closest = false)
    xs = Float64[u_val(), u_val(), d_val()]
    fl = Symbol[flavor_symbol(2), flavor_symbol(2), flavor_symbol(1)]
    tot = sum(xs); nlast = 0
    while tot < target
        id = cat_draw_species(w_i, sea_for_sampling_ids)
        if id == 0
            push!(xs, gluons()); push!(fl, flavor_symbol(0)); nlast = 1
        else
            push!(xs, sea[id]()); push!(fl, flavor_symbol(id))
            push!(xs, sea[id]()); push!(fl, flavor_symbol(-id)); nlast = 2
        end
        tot = sum(xs)
    end
    if closest && nlast > 0
        tdrop = tot - sum(@view xs[(end - nlast + 1):end])
        if abs(tdrop - target) < abs(tot - target)
            resize!(xs, length(xs) - nlast); resize!(fl, length(fl) - nlast); tot = tdrop
        end
    end
    return xs, fl, tot
end

"""
    build_nucleon(u_val, d_val, gluons, sea, w_i, sea_for_sampling_ids; closest = STOP_CLOSEST) -> (xs, flavors)
    build_nucleon(S; closest = STOP_CLOSEST)

One proton with momentum fractions rescaled to Σ_k x_k = 1,  x_k → x_k / x_tot.

  closest = true  (paper): stop at the PDF momentum integral T of this sampler set (`MOM_TARGET`) and keep/drop
                           the last draw, whichever is closer to T. The species momentum fractions then equal the
                           PDF ones.
  closest = false:         stop once x_tot ≥ 1.

The two rules differ negligibly: recalibrating to σ_inel^pp gives s0 = 6.28 vs 6.30 GeV².
"""
function build_nucleon(u_val, d_val, gluons, sea, w_i, sea_for_sampling_ids; closest = STOP_CLOSEST)
    target = closest ? get(MOM_TARGET, u_val, 1.0) : 1.0
    xs, fl, tot = draw_nucleon(
        u_val, d_val, gluons, sea, w_i, sea_for_sampling_ids;
        target = target, closest = closest
    )
    return xs ./ tot, fl
end

build_nucleon(S; closest = STOP_CLOSEST) =
    build_nucleon(S.u_val, S.d_val, S.gluons, S.sea, S.w_i, sea_for_sampling_ids; closest = closest)


# =============================================================================
#  DEFAULT SAMPLER SETS AT √s = 5 TeV
# =============================================================================
S_NPDF = nothing     # EPPS21, bound protons   — built by TrentoSea.init!()
S_PDF = nothing     # CT18ANLO, free protons  — built by TrentoSea.init!()

build_nucleon(::Nothing; kwargs...) =
    error("T_RENTo-Sea is not initialized: call TrentoSea.init!(pdf_path = \"/path/to/LHAPDF_sets\") first")
