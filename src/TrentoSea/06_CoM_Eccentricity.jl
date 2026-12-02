# =============================================================================
#  06_CoM_Eccentricity.jl — T_RENTo-Sea
#  Observables of the reduced thickness T_R:
#    - center of mass and eccentricities ε_n, participant-plane angles Ψ_n
#    - ε_n{2} = √⟨ε_n²⟩ over events, with its statistical error
#    - hole area fraction
#    - aligned fluctuation power spectrum ⟨P(k)⟩ and the mean integrated thickness ⟨M⟩
#
#  An "event" is a NamedTuple with fields A, B (participant partons (x, y, x_k, …) of each nucleus),
#  width (Gaussian width of each source) and N_coll; the event generators are event_fluct in
#  07_FullCollisionSimulation.jl and the two comparison models in 08_ComparisonModels.jl.
#
#  Requires 01_SettingUp.jl, 05_PairwiseCollisionGeometry.jl
# =============================================================================
using FFTW


# =============================================================================
#  T_R OF ONE EVENT
# =============================================================================

"""
    model_TR(ev, Xg, Yg; p_mean = 0)

Reduced thickness of event `ev` on the grid (Xg, Yg): participant thicknesses T_A, T_B from ev.A, ev.B with
width ev.width, combined with the generalized mean p = p_mean.
"""
function model_TR(ev, Xg, Yg; p_mean = 0)
    T_A = add_thickness!(zeros(length(Xg), length(Yg)), Xg, Yg, ev.A, ev.width)
    T_B = add_thickness!(zeros(length(Xg), length(Yg)), Xg, Yg, ev.B, ev.width)
    return reduced_thickness(T_A, T_B, p_mean)
end


# =============================================================================
#  CENTER OF MASS AND ECCENTRICITIES
# =============================================================================

"""
    grid_ecc(T, Xv, Yv; ns = (2, 3)) -> (ε, Ψ, x_c, y_c)

Eccentricities of the profile T (grid axes Xv, Yv) about its center of mass

    x_c = Σ T x / Σ T,    y_c = Σ T y / Σ T,

with r, φ measured from (x_c, y_c):

    ε_n = |Σ T r^n e^{inφ}| / Σ T r^n,    Ψ_n = atan(Q_y, Q_x) / n,

where Q_x + i Q_y = Σ T r^n e^{inφ}. Returns NaNs for an empty profile.
"""
function grid_ecc(T, Xv, Yv; ns = (2, 3))
    M = sum(T)
    M > 0 || return (fill(NaN, length(ns)), fill(NaN, length(ns)), NaN, NaN)
    xc = sum(T .* Xv) / M
    yc = sum(T .* Yv') / M
    Q0 = zeros(length(ns)); Qx = zeros(length(ns)); Qy = zeros(length(ns))
    @inbounds for iy in eachindex(Yv), ix in eachindex(Xv)
        t = T[ix, iy]
        t == 0 && continue
        dxp = Xv[ix] - xc; dyp = Yv[iy] - yc
        r = hypot(dxp, dyp); φ = atan(dyp, dxp)
        for (m, n) in enumerate(ns)
            wgt = t * r^n
            Q0[m] += wgt; Qx[m] += wgt*cos(n*φ); Qy[m] += wgt*sin(n*φ)
        end
    end
    ε = [hypot(Qx[m], Qy[m]) / Q0[m] for m in eachindex(ns)]
    ψ = [atan(Qy[m], Qx[m]) / ns[m] for m in eachindex(ns)]
    return ε, ψ, xc, yc
end

"""
    eps2_rows(E, kn) -> (ε_n{2}, δε_n{2})

Two-particle-cumulant eccentricity for each row (impact parameter) of the array E[b, event, harmonic]:

    ε_n{2} = √⟨ε_n²⟩,    δε_n{2} = σ(ε_n²) / (2 √N ε_n{2}),

for the harmonic in column kn, skipping NaNs.
"""
function eps2_rows(E, kn)
    v = zeros(size(E, 1)); e = zeros(size(E, 1))
    for ib in axes(E, 1)
        e2 = filter(!isnan, E[ib, :, kn]) .^ 2
        v[ib] = sqrt(mean(e2)); e[ib] = std(e2) / sqrt(length(e2)) / (2v[ib])
    end
    return v, e
end


# =============================================================================
#  HOLES
# =============================================================================

"""
    hole_area_fraction(T; edge = 0.05, floor_ = 0.02)

Fraction of the fireball area that is empty. The fireball region Ω is the union over grid rows of the span where
T_R > edge · T_R^max (5% of the event maximum); holes are the cells of Ω with T_R < floor_ · T_R^max (2%):

    f_hole = #{cells in Ω with T_R < 0.02 T_R^max} / #{cells in Ω}.
"""
function hole_area_fraction(T; edge = 0.05, floor_ = 0.02)
    m = maximum(T); m > 0 || return NaN
    nsup = 0; nhole = 0
    for iy in axes(T, 2)
        col = @view T[:, iy]
        idx = findall(>(edge*m), col); isempty(idx) && continue
        seg = @view col[first(idx):last(idx)]
        nsup += length(seg); nhole += count(<(floor_*m), seg)
    end
    return nsup > 0 ? nhole / nsup : NaN
end


# =============================================================================
#  ALIGNED FLUCTUATION POWER SPECTRUM
#    ±15 fm grid, so wide nucleon-level profiles vanish at the FFT boundary; radial bins Δk = 2π/L up to 3/ν.
# =============================================================================
const X6     = -15.0:0.03:15.0
const X6V    = collect(X6)
const NX6    = length(X6)
const DX6    = step(X6)
const DK6    = 2π / (NX6 * DX6)
const KMAX6  = 3.0 / nu
const NKB6   = floor(Int, KMAX6 / DK6)
const K6     = collect(DK6 .* (1:NKB6))                       # bin centers k (fm⁻¹)
const KBIN6  = [(j = round(Int, hypot(kx, ky) / DK6); 1 <= j <= NKB6 ? j : 0)
                for kx in 2π .* fftfreq(NX6, 1 / DX6), ky in 2π .* fftfreq(NX6, 1 / DX6)]
const NMODE6 = [count(==(j), KBIN6) for j in 1:NKB6]          # Fourier modes per radial bin

"""
    rotate_blobs(bl, xc, yc, c, sn)

Recenter sources (x, y, x_k, …) on (xc, yc) and rotate by −Ψ (c = cos Ψ, sn = sin Ψ):
x′ = c (x − x_c) + sn (y − y_c),  y′ = −sn (x − x_c) + c (y − y_c).
"""
rotate_blobs(bl, xc, yc, c, sn) = [(c*(q[1] - xc) + sn*(q[2] - yc), -sn*(q[1] - xc) + c*(q[2] - yc), q[3]) for q in bl]

"""
    aligned_TR6(ev; p_mean = 0)

T_R of event `ev` on the ±15 fm grid, recentered on its center of mass and rotated so that Ψ_2 lies along x.
The frame (x_c, y_c, Ψ_2) is always taken from the p = 0 profile; the sources are rotated and T_R is rebuilt.
"""
function aligned_TR6(ev; p_mean = 0)
    T0 = model_TR(ev, X6, X6; p_mean = 0)
    _, ψ, xc, yc = grid_ecc(T0, X6V, X6V; ns = (2,))
    c, sn = cos(ψ[1]), sin(ψ[1])
    evr = (; A = rotate_blobs(ev.A, xc, yc, c, sn), B = rotate_blobs(ev.B, xc, yc, c, sn), width = ev.width)
    return model_TR(evr, X6, X6; p_mean = p_mean)
end

"""
    power_spectrum(evfn, b; Nev = 1000, p_mean = 0, per_event = false, max_tries = 100) -> (Pk, M, Mse)

Aligned fluctuation power spectrum at impact parameter b over Nev events from the generator `evfn(b)`
(events with N_coll = 0 are redrawn). With δT = T_R − ⟨T_R⟩ on the aligned grid,

    P(k⃗) = ⟨|FFT δT|²⟩ Δx² / N_x² · N / (N − 1),

averaged over the modes in each radial bin |k⃗| ∈ K6. Also returns ⟨M⟩ = ⟨∫ T_R d²r⟩ and its standard error; the
paper shows ⟨P(k)⟩ / ⟨M⟩² (fm⁻²). With per_event = true each T_R is divided by its own M before the FFT
(normalization check; ⟨M⟩ is still the unnormalized mean).
"""
function power_spectrum(evfn, b; Nev = 1000, p_mean = 0, per_event = false, max_tries = 100)
    S1, S2 = zeros(ComplexF64, NX6, NX6), zeros(NX6, NX6)
    Ms = zeros(Nev)
    lk = ReentrantLock()
    Threads.@threads for e in 1:Nev
        ev = evfn(b); t = 1
        while ev.N_coll == 0
            t < max_tries || error("no collision at b = $b fm in $max_tries tries")
            ev = evfn(b); t += 1
        end
        T = aligned_TR6(ev; p_mean = p_mean)
        Ms[e] = sum(T) * DX6^2
        F = fft(per_event ? T ./ Ms[e] : T)
        lock(lk) do
            S1 .+= F; S2 .+= abs2.(F)
        end
    end
    P2 = (S2 ./ Nev .- abs2.(S1 ./ Nev)) .* (DX6^2 / NX6^2 * Nev / (Nev - 1))
    acc = zeros(NKB6)
    for idx in eachindex(P2)
        j = KBIN6[idx]; j > 0 && (acc[j] += P2[idx])
    end
    return (; Pk = acc ./ NMODE6, M = mean(Ms), Mse = std(Ms) / sqrt(Nev))
end

"""
    kbands(r) -> (mean over k < 2, 2 ≤ k < 10, k ≥ 10 fm⁻¹)

Average of a spectrum (or spectrum ratio) on the K6 bins in three k bands.
"""
kbands(r) = (mean(r[K6 .< 2]), mean(r[2 .<= K6 .< 10]), mean(r[K6 .>= 10]))
