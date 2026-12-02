# =============================================================================
#  03_NucleusConstruction.jl — T_RENTo-Sea
#  Building a Pb-208 nucleus parton by parton:
#    - parton content: Z protons from 02_FluctuatingConstituentSampling, N neutrons by isospin flip
#    - nucleon positions: Woods–Saxon rejection sampling (R_p for protons, R_n for neutrons), hard core d_min
#    - parton positions: Rayleigh-distributed around each nucleon center with an x-dependent width w(x)
#    - w0 from the nucleon width w and the parton width ν
#
#  Requires 01_SettingUp.jl, 02_FluctuatingConstituentSampling.jl
# =============================================================================


# =============================================================================
#  PARTON CONTENT
# =============================================================================

"""
    isospin_flip(flavors) -> Vector{Symbol}

Proton → neutron by isospin symmetry: u ↔ d and ū ↔ d̄; all other flavors are unchanged.
"""
function isospin_flip(flavors)
    swap(fl) = fl == :u ? :d : fl == :d ? :u :
        fl == :ubar ? :dbar : fl == :dbar ? :ubar : fl
    return Symbol[swap(fl) for fl in flavors]
end

"""
    build_nucleus(S) -> (nucleus_mom, nucleus_flavs, nucleon_type)

Parton content of Pb-208 from the sampler set `S`: Z protons drawn with `build_nucleon`, then N = A − Z neutrons
drawn the same way and isospin-flipped. Each nucleon's momentum fractions sum to 1, so Σ x over the nucleus = A.
`nucleon_type[t]` is :p or :n.
"""
function build_nucleus(S)
    nucleus_mom = Vector{Vector{Float64}}()
    nucleus_flavs = Vector{Vector{Symbol}}()
    nucleon_type = Symbol[]
    for k in 1:Z
        m, f = build_nucleon(S)
        push!(nucleus_mom, m); push!(nucleus_flavs, f); push!(nucleon_type, :p)
    end
    for k in 1:N
        m, f = build_nucleon(S)
        push!(nucleus_mom, m); push!(nucleus_flavs, isospin_flip(f)); push!(nucleon_type, :n)
    end
    return nucleus_mom, nucleus_flavs, nucleon_type
end


# =============================================================================
#  NUCLEON POSITIONS — Woods–Saxon rejection sampling
# =============================================================================

"""    dist(p1, p2)  — 3D distance between two points."""
dist(p1, p2) = sqrt((p1[1] - p2[1])^2 + (p1[2] - p2[2])^2 + (p1[3] - p2[3])^2)

"""
    ws_draw(R, a; rmax = R + 10a) -> (x, y, z)

One position from the Woods–Saxon density ρ(r) ∝ 1 / (1 + exp((r − R)/a)) by rejection sampling of the radial
distribution r² ρ(r) on [0, rmax]: draw r ~ U(0, rmax) and accept with probability

    (r/rmax)² / (1 + exp((r − R)/a)),

then pick an isotropic direction (cos θ ~ U(−1, 1), φ ~ U(0, 2π)).
"""
function ws_draw(R, a; rmax = R + 10a)
    while true
        r = rmax * rand()
        if rand() < (r / rmax)^2 / (1 + exp((r - R) / a))
            cθ = 2rand() - 1; sθ = sqrt(1 - cθ^2); φ = 2π * rand()
            return (r * sθ * cos(φ), r * sθ * sin(φ), r * cθ)
        end
    end
    return
end

"""
    spatial_construction(nucleon_type, R_p, R_n, a, d_min) -> Vector{NTuple{3,Float64}}

Nucleon positions for one nucleus. Nucleons are placed in random p/n order, each drawn from its own Woods–Saxon
distribution (radius R_p for protons, R_n for neutrons, diffuseness a) and redrawn until it is at least d_min
from every nucleon already placed (hard core). The nucleus is then recentered on its center of mass.
"""
function spatial_construction(nucleon_type, R_p, R_n, a, d_min)
    positions = Vector{NTuple{3, Float64}}(undef, length(nucleon_type))
    placed = NTuple{3, Float64}[]
    sizehint!(placed, length(nucleon_type))
    for t in randperm(length(nucleon_type))
        R = nucleon_type[t] == :p ? R_p : R_n
        while true
            xyz = ws_draw(R, a)
            if all(dist(xyz, loc) >= d_min for loc in placed)
                positions[t] = xyz; push!(placed, xyz); break
            end
        end
    end
    cx, cy, cz = (sum(p[k] for p in positions) / length(positions) for k in 1:3)
    return [(p[1] - cx, p[2] - cy, p[3] - cz) for p in positions]
end

# p/n order of build_nucleus: Z protons, then N neutrons
const TYP_PB = vcat(fill(:p, Z), fill(:n, N))

"""
    fixed_nucleus() -> Vector{NTuple{3,Float64}}

One set of 208 recentered Pb nucleon positions, in the p/n order of `build_nucleus`. Used to give several models
the same nucleon geometry.
"""
fixed_nucleus() = spatial_construction(TYP_PB, R_p, R_n, a, d_min)


# =============================================================================
#  PARTON PLACEMENT WIDTH  w(x)
# =============================================================================

"""
    w_of_x(x; w0, αp = ALPHAP_G, x0 = X0_W)

x-dependent parton placement width (Gribov diffusion, Regge slope α'_g):

    w(x) = sqrt(w0² + 2α'_g ln(x0/x))   for x < x0,
    w(x) = w0                           for x ≥ x0.
"""
w_of_x(x; w0, αp = ALPHAP_G, x0 = X0_W) = x < x0 ? sqrt(w0^2 + 2αp * log(x0 / x)) : w0

"""
    diffusion_term(xs; αp = ALPHAP_G, x0 = X0_W)

Momentum-weighted diffusion term D = 2α'_g ⟨max[ln(x0/x), 0]⟩_x over the sampled fractions `xs`,
with ⟨g⟩_x = Σ_i x_i g(x_i) / Σ_i x_i.
"""
diffusion_term(xs; αp = ALPHAP_G, x0 = X0_W) = 2αp * sum(x * max(log(x0 / x), 0) for x in xs) / sum(xs)

"""
    solve_w0(w, ν, D)

w0 such that the momentum-weighted nucleon width, including the parton width ν, equals w (paper Eq. 20):

    w0² = w² − ν² − 2α'_g ⟨max[ln(x0/x), 0]⟩_x = w² − ν² − D.
"""
function solve_w0(w, ν, D)
    w0sq = w^2 - ν^2 - D
    w0sq > 0 || error("w = $w fm too small for ν = $ν fm (w0² = $w0sq fm²)")
    return sqrt(w0sq)
end


# =============================================================================
#  PARTON POSITIONS
# =============================================================================

"""
    distribute_partons(nucleus_mom, nucleus_flavs, positions, wfun) -> Vector{PartonT}

Place every parton in the transverse plane (Lorentz-contracted nuclei: only x, y matter). A parton with momentum
fraction x_k in nucleon t sits at a Rayleigh-distributed offset from the nucleon center (x_t, y_t),

    δ = w(x_k) sqrt(−2 ln(1 − u)),   φ ~ U(0, 2π),   u ~ U(0, 1),

i.e. a 2D Gaussian of width w(x_k) per Cartesian direction. `wfun` is either a function of x (e.g. w(x)) or a
number (constant width). Returns (x, y, x_k, flavor) for each parton.
"""
function distribute_partons(nucleus_mom, nucleus_flavs, positions, wfun)
    parton_pos = PartonT[]
    for t in eachindex(positions)
        x_n, y_n = positions[t][1], positions[t][2]
        for k in eachindex(nucleus_mom[t])
            xk = nucleus_mom[t][k]
            wk = wfun isa Function ? wfun(xk) : wfun
            delta = wk * sqrt(-2 * log(1 - rand()))
            phi = 2π * rand()
            push!(parton_pos, (x_n + delta * cos(phi), y_n + delta * sin(phi), xk, nucleus_flavs[t][k]))
        end
    end
    return parton_pos
end


# =============================================================================
#  BASELINE w0  (w = 0.4 fm, ν = 0.15 fm, x0 = 0.01)
# =============================================================================
xs_A = nothing     # 10⁴ nPDF nucleons      — set by TrentoSea.init!()
D_DIFF = nothing     # fm²                    — set by TrentoSea.init!()
W0_X = nothing     # ≈ 0.37 fm              — set by TrentoSea.init!()

"""    wx(x)  — baseline placement width w(x) with w0 = W0_X."""
wx(x) = w_of_x(x; w0 = W0_X)


# =============================================================================
#  FULL PARTON-RESOLVED NUCLEUS
# =============================================================================

"""
    PartonLevelNucleus(S; wfun = wx, positions = nothing) -> Vector{PartonT}

One parton-resolved Pb-208 nucleus: parton content from sampler set `S` (build_nucleus), nucleon positions from
`spatial_construction` (or the given `positions`, e.g. from `fixed_nucleus()`), and parton placement with
width `wfun`.
"""
function PartonLevelNucleus(S; wfun = wx, positions = nothing)
    momenta, flavors, type = build_nucleus(S)
    pos = positions === nothing ? spatial_construction(type, R_p, R_n, a, d_min) : positions
    return distribute_partons(momenta, flavors, pos, wfun)
end
