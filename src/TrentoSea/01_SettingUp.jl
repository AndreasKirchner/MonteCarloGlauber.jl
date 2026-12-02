# =============================================================================
#  01_SettingUp.jl — T_RENTo-Sea
#  Packages, physical constants and model parameters, the LHAPDF interface (free-proton CT18ANLO and
#  EPPS21 Pb-208), and the parton number densities f_i(x, Q) used by every later file.
#
#  J. Reinach and A. Kirchner, "Introducing Parton-Level Fluctuations in the TRENTo-Sea Model",
#  arXiv:2611.33662 [nucl-th]
#
#  Load order:  01_SettingUp → 02_FluctuatingConstituentSampling → 03_NucleusConstruction →
#               04_CrossSectionCalculations → 05_PairwiseCollisionGeometry → 06_CoM_Eccentricity →
#               07_FullCollisionSimulation → 08_ComparisonModels
#
#  Requirements:  julia> import Pkg; Pkg.add(["LHAPDF_jll", "FFTW", "Distributions"])
#                 (FFTW is loaded in 06_CoM_Eccentricity, Distributions in 08_ComparisonModels)
#  PDF sets:      CT18ANLO and EPPS21nlo_CT18Anlo_Pb208 in the folder LHAPDF_DATA_PATH points to
# =============================================================================

# =============================================================================
#  PACKAGES
# =============================================================================
using LHAPDF_jll, Random, Statistics, Printf


# =============================================================================
#  CONSTANTS AND MODEL PARAMETERS
# =============================================================================

# ---- nucleus: Pb-208 ----
const A = 208
const Z = 82
const N = A - Z

# ---- LHAPDF library and shelf assignments ----
const LIB = LHAPDF_jll.libLHAPDF
const SHELF_BASE = 1     # CT18ANLO — free-proton baseline  x f_i^p
const SHELF_NUC  = 2     # EPPS21 Pb208 grid — averaged nucleus  x f_i^A / A

# ---- collision energy and resolution scale ----
s  = 2.5e7               # GeV² = (5 TeV)²  (40 000 = (200 GeV)²)
Q2 = 5                   # GeV² — resolution scale, between soft and hard probing (= −q²)
const Q = sqrt(Q2)
x_min = Q2 / s           # smallest momentum fraction that can be resolved: x_min = Q²/s = 2×10⁻⁷ at 5 TeV

# ---- momentum-fraction grid for the inverse-CDF samplers ----
const n_grid = 20000
const xgrid  = 10 .^ range(log10(x_min), 0.0; length = n_grid)     # log-spaced on [x_min, 1]

# ---- parton species (PDG codes) ----
const sea_quarks_ids       = (-2, -1, 3, 4)       # (ū, d̄, s, c): sea q and q̄ are both drawn from the q̄ density
const sea_for_sampling_ids = (0, -2, -1, 3, 4)    # (g, ū, d̄, s, c): categorical sea/gluon draw
const PDG = Dict(:g=>0, :d=>1, :u=>2, :s=>3, :c=>4, :b=>5,
                 :dbar=>-1, :ubar=>-2, :sbar=>-3, :cbar=>-4, :bbar=>-5)

# ---- nuclear geometry (Woods–Saxon, Moreland thesis) ----
R_p   = 6.62             # fm — proton radius
R_n   = R_p + 0.21       # fm — neutron radius; rms neutron skin Δr_np = 0.15 fm for equal a
a     = 0.546            # fm — Woods–Saxon diffuseness
d_min = 0.4              # fm — minimum nucleon–nucleon distance

# ---- parton widths ----
W_NUC = 0.4              # fm — nucleon width w:  w² = ν² + Σ_i x_i w²(x_i) / Σ_i x_i
nu    = 0.15             # fm — parton width ν

# ---- x-dependent parton placement width (Gribov diffusion / Regge slope) ----
#   w(x) = sqrt(w0² + 2α'_g ln(x0/x)) for x < x0,  w0 for x ≥ x0;  w0 is solved in 03_NucleusConstruction
const ALPHAP_G = 0.0062  # fm² — α'_g = 0.16 GeV⁻² × 0.0389 fm² GeV²
const X0_W     = 0.01    # x0, where diffusion starts

# ---- QCD / cross-section constants ----
const Lambda      = 0.3      # GeV — Λ_QCD (with n_f = 4)
const GeV2_to_fm2 = 0.0389   # 1 GeV⁻² = 0.0389 fm²
s0_cal = 6.28                # GeV² — IR damping scale s0, calibrated to σ_inel^pp (ξ = 2, closest-to-T rule)
const P_DAMP   = 2.0         # damping exponent ξ in (ŝ/(ŝ + s0))^ξ
const MUD_FRAC = Ref(0.25)   # Debye mass μ_D² = MUD_FRAC[] · s0 = s0/4

# ---- calibration targets ----
const SIGMA_PP_TARGET = 6.7  # fm² — σ_inel^pp at √s = 5 TeV
const SIGMA_PP_200    = 4.2  # fm² — σ_inel^pp at √s = 200 GeV

# ---- nucleon stopping rule (02_FluctuatingConstituentSampling) ----
#   true  = stop at the PDF momentum integral T, keep/drop the last draw, whichever is closer to T (used for the paper)
#   false = stop once Σx ≥ 1
#   Both rescale to Σx = 1 afterwards; numerical differences are negligible (s0 = 6.28 vs 6.30 GeV²).
const STOP_CLOSEST = true

# ---- transverse grid for thicknesses ----
X = -10.0:0.03:10.0      # fm
Y = -10.0:0.03:10.0      # fm
const XV = collect(X)
const YV = collect(Y)

# one parton = (x position, y position, momentum fraction, flavor)
const PartonT = Tuple{Float64, Float64, Float64, Symbol}


# =============================================================================
#  LHAPDF INTERFACE
# =============================================================================

"""
    flav_index(flavor) -> Int

Position of a PDG flavor code in LHAPDF's 13-element (−6…6) array. The gluon may be passed as 0 or 21.
"""
flav_index(flavor::Integer) = (flavor == 21 ? 0 : flavor) + 7

"""
    getf(arr, flavor)

Entry of the 13-flavor array `arr` that belongs to `flavor`.
"""
getf(arr, flavor::Integer) = arr[flav_index(flavor)]

# Cached and locked: LHAPDF's Fortran state and the Dict are not thread-safe.
const _evolve_cache = Dict{Tuple{Int,Float64,Float64}, Vector{Cdouble}}()
const _evolve_lock  = ReentrantLock()

"""
    _evolve(nset, x, Q) -> Vector{Cdouble}

All 13 flavors x f_i(x, Q) from LHAPDF shelf `nset`. Results are cached per (nset, x, Q).
"""
function _evolve(nset::Integer, x::Real, Q::Real)
    key = (Int(nset), Float64(x), Float64(Q))
    return lock(_evolve_lock) do
        get!(_evolve_cache, key) do
            f = Vector{Cdouble}(undef, 13)
            ccall((:evolvepdfm_, LIB), Cvoid,
                  (Ref{Cint}, Ref{Cdouble}, Ref{Cdouble}, Ptr{Cdouble}),
                  Ref{Cint}(Cint(nset)), Ref{Cdouble}(x), Ref{Cdouble}(Q), f)
            f
        end
    end
end

"""
    init_pdf(nset, name, mem)

Load member `mem` of the LHAPDF set `name` onto shelf `nset` (member 0 = central), and drop that shelf's
cached evaluations.
"""
function init_pdf(nset::Integer, name::AbstractString, mem::Integer)
    ccall((:initpdfsetbynamem_, LIB), Cvoid,
          (Ref{Cint}, Cstring, Csize_t),
          Ref{Cint}(Cint(nset)), name, ncodeunits(name))
    ccall((:initpdfm_, LIB), Cvoid,
          (Ref{Cint}, Ref{Cint}),
          Ref{Cint}(Cint(nset)), Ref{Cint}(Cint(mem)))
    lock(_evolve_lock) do
        filter!(kv -> kv[1][1] != nset, _evolve_cache)
    end
    return nothing
end

"""
    xfx(x, Q, flavor)

Free-proton momentum density x f_i^p(x, Q) from the set on shelf SHELF_BASE (CT18ANLO).
"""
xfx(x::Real, Q::Real, flavor::Integer) = getf(_evolve(SHELF_BASE, x, Q), flavor)

"""
    xf_pA(x, Q, flavor)

Bound-proton momentum density x f_i^{p/A}(x, Q), unfolded from the EPPS21 grid, which returns the averaged
nucleus g_i = x f_i^A / A. With isospin symmetry (f_u^{n/A} = f_d^{p/A}, f_d^{n/A} = f_u^{p/A}),

    A g_u = Z x f_u^{p/A} + N x f_d^{p/A},    A g_d = N x f_u^{p/A} + Z x f_d^{p/A},

which is inverted for u, d, ū, d̄. Gluons and s, c, b are the same for p and n and pass through.
"""
function xf_pA(x::Real, Q::Real, flavor::Integer)
    g   = _evolve(SHELF_NUC, x, Q)
    det = Z^2 - N^2                      # Pb: 82² − 126² = −9152
    if flavor == 2                       # u    <- (u_A, d_A)
        return A * (Z*getf(g, 2)  - N*getf(g, 1))  / det
    elseif flavor == 1                   # d    <- (d_A, u_A)
        return A * (Z*getf(g, 1)  - N*getf(g, 2))  / det
    elseif flavor == -2                  # ubar <- (ubar_A, dbar_A)
        return A * (Z*getf(g, -2) - N*getf(g, -1)) / det
    elseif flavor == -1                  # dbar <- (dbar_A, ubar_A)
        return A * (Z*getf(g, -1) - N*getf(g, -2)) / det
    else                                 # g, s, c, b (+ antiquarks)
        return getf(g, flavor)
    end
end

"""
    R_iA(x, Q, flavor)

Bound-proton nuclear modification R_i^A(x, Q) = x f_i^{p/A}(x, Q) / x f_i^p(x, Q). Returns 1 where the free PDF vanishes.
"""
function R_iA(x::Real, Q::Real, flavor::Integer)
    num = xf_pA(x, Q, flavor)
    den = xfx(x, Q, flavor)
    return den == 0 ? one(den) : num / den
end


# =============================================================================
#  FLAVOR HELPERS
# =============================================================================

"""
    flavor_symbol(id) -> Symbol

PDG code → flavor symbol (:g, :u, :d, :s, :c, :b and :ubar, :dbar, :sbar, :cbar).
"""
flavor_symbol(id) = id == 0 ? :g : id ==  1 ? :d : id ==  2 ? :u :
                    id == 3 ? :s : id ==  4 ? :c : id == -1 ? :dbar :
                    id == -2 ? :ubar : id == -3 ? :sbar : id == -4 ? :cbar :
                    id == 5 ? :b : :sea


# =============================================================================
#  PDF NUMBER DENSITIES  f_i(x, Q) = x f_i(x, Q) / x
# =============================================================================

# ---- bound nucleons (EPPS21):  f_i^{p/A} = R_i^A f_i^p ----
"""    f_iA(x, Q, flavor)  — bound-proton number density f_i^{p/A}(x, Q) = R_i^A(x, Q) x f_i^p(x, Q) / x."""
f_iA(x, Q, flavor) = R_iA(x, Q, flavor) * xfx(x, Q, flavor) / x

"""    u_valence(x, Q)  — bound-proton u_v = f_u − f_ū."""
u_valence(x, Q) = f_iA(x, Q, 2) - f_iA(x, Q, -2)

"""    d_valence(x, Q)  — bound-proton d_v = f_d − f_d̄."""
d_valence(x, Q) = f_iA(x, Q, 1) - f_iA(x, Q, -1)

"""    g_density(x, Q)  — bound-proton gluon number density."""
g_density(x, Q) = f_iA(x, Q, 0)

"""    sea_density(x, Q, id)  — bound-proton number density of sea species `id`."""
sea_density(x, Q, id) = f_iA(x, Q, id)

# ---- free protons (CT18ANLO, R = 1), also used for the pp calibration ----
"""    f_p(x, Q, flavor)  — free-proton number density f_i^p(x, Q) = x f_i^p(x, Q) / x."""
f_p(x, Q, flavor) = xfx(x, Q, flavor) / x

"""    u_valence_p(x, Q)  — free-proton u_v."""
u_valence_p(x, Q) = f_p(x, Q, 2) - f_p(x, Q, -2)

"""    d_valence_p(x, Q)  — free-proton d_v."""
d_valence_p(x, Q) = f_p(x, Q, 1) - f_p(x, Q, -1)

"""    g_density_p(x, Q)  — free-proton gluon number density."""
g_density_p(x, Q) = f_p(x, Q, 0)

"""    sea_density_p(x, Q, id)  — free-proton number density of sea species `id`."""
sea_density_p(x, Q, id) = f_p(x, Q, id)
