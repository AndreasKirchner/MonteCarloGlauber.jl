# T``_\mathrm{R}``ENTo-Sea

A parton-level extension of the T``_\mathrm{R}``ENTo initial-condition model for heavy-ion collisions, written in Julia.
Each nucleon is built parton by parton from (nuclear) parton distribution functions, nuclei collide at the parton
level with screened leading-order pQCD cross sections, and only the partons that collide deposit energy.

> J. Reinach and A. Kirchner, *Introducing Parton-Level Fluctuations in the TRENTo-Sea Model*,
> [arXiv:2611.33662](https://arxiv.org/abs/2611.33662) [nucl-th].

## Contents

The files live in `src/TrentoSea/` and are loaded in this order by the `TrentoSea` submodule; each one uses the functions defined before it.

| File | What it does |
|---|---|
| `01_SettingUp.jl` | Packages, constants and model parameters, LHAPDF interface (CT18ANLO and EPPS21 Pb-208), number densities $f_i(x,Q)$ |
| `02_FluctuatingConstituentSampling.jl` | Inverse-CDF samplers, species weights, stopping target $T$, nucleon sampling with both stopping rules |
| `03_NucleusConstruction.jl` | Isospin flip, Woods–Saxon rejection sampling with a hard core, $w(x)$ parton placement, $w_0$ |
| `04_CrossSectionCalculations.jl` | Screened LO pQCD $\sigma_{ij}(\hat s)$ with the infrared damping $(\hat s/(\hat s+s_0))^\xi$ |
| `05_PairwiseCollisionGeometry.jl` | Impact parameter, parton–parton collisions, participant thicknesses, reduced thickness $T_R$ |
| `06_CoM_Eccentricity.jl` | Center of mass, $\varepsilon_n$ and $\varepsilon_n\{2\}$, hole fraction, aligned power spectrum $P(k)$ |
| `07_FullCollisionSimulation.jl` | Event generator, $\sigma_{\rm inel}^{pp}$ and $\sigma_{\rm inel}^{\rm PbPb}$, $s_0$ calibration, other energies, sweeps, example |
| `08_ComparisonModels.jl` | Nucleon-level and fixed-constituent T``_\mathrm{R}``ENTo in the same event format |

Every function has a docstring: in the Julia REPL, type `?` followed by the function name (e.g. `?TrentoSea.event_fluct`).

## Installation

**1. Julia package**

```julia
import Pkg
Pkg.add(url = "https://github.com/AndreasKirchner/MonteCarloGlauber.jl")
```

**2. PDF sets.** `LHAPDF_jll` provides the LHAPDF library but no PDF data. Download these two sets from the
[LHAPDF set list](https://lhapdf.hepforge.org/pdfsets.html) and unpack them into one folder:

- `CT18ANLO` (free proton)
- `EPPS21nlo_CT18Anlo_Pb208` (Pb-208)

**3.** Point the code at that folder when you initialize T_RENTo-Sea (once per Julia session):

```julia
TrentoSea.init!(pdf_path = "/path/to/your/LHAPDF_sets")
```

## Quick start

Start Julia with threads (the sweeps, cross sections and power spectrum are parallel):

```bash
julia -t auto
```

```julia
using MonteCarloGlauber
using MonteCarloGlauber.TrentoSea
TrentoSea.init!(pdf_path = "/path/to/your/LHAPDF_sets")

run_example()      # one event, σ_inel^pp, and ε_2{2}, ε_3{2}, holes at b = 0 and 7 fm
```

## Tutorial

### 1. One event

```julia
ev = ev_retry(event_fluct, 7.0)          # Pb+Pb at b = 7 fm, redrawn until N_coll > 0
ev.N_coll, ev.N_part, ev.N_wn            # binary collisions, participant partons, wounded nucleons

TR = model_TR(ev, TrentoSea.X, TrentoSea.Y; p_mean = 0)      # reduced thickness on the default grid (±10 fm, 0.03 fm)
ε, Ψ, xc, yc = grid_ecc(TR, TrentoSea.XV, TrentoSea.YV; ns = (2, 3))
hole_area_fraction(TR)
```

`ev.A` and `ev.B` hold the depositing partons as `(x, y, x_k, flavor)`.

### 2. PDFs vs nPDFs

Two sampler sets are built by `TrentoSea.init!`:

| Sampler set | PDF | Use |
|---|---|---|
| `S_NPDF` | EPPS21 bound proton, $f_i^{p/A} = R_i^A f_i^p$ | default for Pb nuclei |
| `S_PDF` | CT18ANLO free proton | free-proton comparison, and the $pp$ calibration of $s_0$ |

Pass either one to anything that builds nucleons:

```julia
ev_npdf = ev_retry(b -> event_fluct(b; S = S_NPDF), 7.0)
ev_pdf  = ev_retry(b -> event_fluct(b; S = S_PDF),  7.0)

xs, flavors = build_nucleon(S_NPDF)      # one bound proton, Σ xs = 1
R_iA(1e-3, TrentoSea.Q, 0)                         # EPPS21 gluon modification R_g^A at x = 10⁻³, Q² = 5 GeV²
```

Neutrons are always built from the proton samplers by isospin symmetry ($u \leftrightarrow d$, $\bar u \leftrightarrow \bar d$).

For a full plain-language walkthrough of how the PDF sets are loaded, unfolded, tabulated and swapped, see
[Loading PDF and nPDF sets](trento_sea_pdfs.md).

### 3. Other members or other PDF sets

PDF sets live on two LHAPDF "shelves": shelf `TrentoSea.SHELF_BASE` (1) holds the free proton and shelf `TrentoSea.SHELF_NUC` (2)
holds the nucleus. To use an EPPS21 error member (member 0 is the central fit; the set's `.info` file lists the
members), load it and **rebuild the sampler set**, since the samplers are tabulated when they are built:

```julia
init_pdf(TrentoSea.SHELF_NUC, "EPPS21nlo_CT18Anlo_Pb208", 5)     # member 5
S_member = sampler_set(xgrid, u_valence, d_valence, g_density, sea_density)
ev = ev_retry(b -> event_fluct(b; S = S_member), 7.0)

init_pdf(TrentoSea.SHELF_NUC, "EPPS21nlo_CT18Anlo_Pb208", 0)     # back to the central member
```

A different nuclear set is loaded the same way. `xf_pA` assumes the set returns the per-nucleon average
$x f_i^A / A$ for Pb-208 ($Z = 82$, $A = 208$) and unfolds the bound proton from it; check that the set you load uses
the same convention. If the free-proton set on shelf 1 changes, recalibrate $s_0$ (section 6).

### 4. Stopping rule

A nucleon gets the valence quarks $uud$, then one gluon or one $q\bar q$ pair per draw (species chosen with
$\lambda_i = N_i/\sum_j N_j$), until its momentum fractions reach a target. Two rules are implemented:

| `closest` | Stops when | Then |
|---|---|---|
| `true` (default, used in the paper) | $x_{\rm tot}$ reaches the PDF momentum integral $T=\int\sum_i x f_i\,dx$; the last draw is kept or dropped, whichever lands closer to $T$ | $x_k \to x_k/x_{\rm tot}$ |
| `false` | $x_{\rm tot} \ge 1$ | $x_k \to x_k/x_{\rm tot}$ |

$T \approx 1.000$ for CT18ANLO and $\approx 0.978$ for EPPS21 at 5 TeV. The two rules differ negligibly: recalibrating
to $\sigma_{\rm inel}^{pp}$ gives $s_0 = 6.28$ vs $6.30$ GeV². Switch globally with `STOP_CLOSEST` in `src/TrentoSea/01_SettingUp.jl`,
or per call:

```julia
build_nucleon(S_NPDF; closest = false)
```

### 5. Other collision energies

```julia
E200 = energy_setup(200.0; target = TrentoSea.SIGMA_PP_200)     # samplers on [Q²/s, 1], w0 and s0 (≈ 3.19 GeV²) at 200 GeV
ev   = ev_retry(b -> event_fluct(b; S = E200.S, wfun = E200.wfun, s0 = E200.s0, sval = E200.s), 7.0)
```

### 6. Calibrating $s_0$

$s_0$ is the only free parameter. It is fixed by the inelastic $pp$ cross section,
$\sigma_{\rm inel}^{pp} = \pi b_{\max}^2 \langle 1 - e^{-\Omega}\rangle$ with $\Omega = \sum_{kl}\sigma_{kl}T_{kl}$:

```julia
s0_star, σpp, δσpp = calibrate_s0(wx, TrentoSea.nu)              # free protons, 5 TeV, target 6.7 fm² → s0 ≈ 6.28 GeV²
σAA, δσAA = sigma_AA_inel(20_000, wx; s0 = s0_star)     # check: ≈ 784 fm² (ALICE 767 ± 25 fm²)
```

Any change to $\nu$, $w$, $x_0$, $\xi$ or $\mu_D^2$ needs its own $s_0$. For a different $(w, \nu)$:

```julia
w0  = solve_w0(0.5, 0.15, TrentoSea.D_DIFF)                      # w = 0.5 fm, ν = 0.15 fm
wf  = x -> w_of_x(x; w0 = w0)
s0v = calibrate_s0(wf, 0.15)[1]
evfn = b -> event_fluct(b; wfun = wf, s0 = s0v, νc = 0.15)
```

### 7. Eccentricities, holes and power spectrum

```julia
using Statistics
Bs = [0.0, 4.0, 8.0, 12.0]
sw = sweep_ecc(event_fluct, Bs, 1000)                  # 1000 events per b
ε2, δε2 = eps2_rows(sw.ecc, 1)                         # ε_2{2} = √⟨ε_2²⟩ at each b (column 1 = n = 2)
holes   = [mean(filter(!isnan, sw.H[i, :])) for i in eachindex(Bs)]

ps = power_spectrum(event_fluct, 1.5; Nev = 1000)      # aligned ⟨P(k)⟩ at b = 1.5 fm
Pk_norm = ps.Pk ./ ps.M^2                              # ⟨P(k)⟩/⟨M⟩² (fm⁻²) on the k bins TrentoSea.K6
```

### 8. Ablations and comparison models

```julia
event_fluct(7.0; whole = true)          # every parton of a wounded nucleon deposits (whole-nucleon ablation)

event_nucleon_level(7.0)                # nucleon-level T_RENTo, w = 0.4 fm, k = 1.19
event_fixed_constituent(7.0)            # n_c = 5, v = 0.15 fm, σ_fluct = 0.93

# same nuclei for every model
posA, posB = fixed_nucleus(), fixed_nucleus()
event_fluct(7.0; posA, posB); event_nucleon_level(7.0; posA, posB); event_fixed_constituent(7.0; posA, posB)
```

All three return the same event format, so every function in `06_CoM_Eccentricity.jl` applies to each of them.

## Parameters

Baseline values, all set in `src/TrentoSea/01_SettingUp.jl`:

| Quantity | Symbol | Value |
|---|---|---|
| Collision energy | $\sqrt{s_{NN}}$ | 5 TeV |
| Resolution scale | $Q^2$ | 5 GeV² ($x_{\min} = Q^2/s = 2\times10^{-7}$) |
| IR damping scale | $s_0$ | 6.28 GeV² |
| Damping exponent | $\xi$ | 2 |
| Debye mass | $\mu_D^2$ | $s_0/4$ |
| QCD scale | $\Lambda_{\rm QCD}$, $n_f$ | 0.3 GeV, 4 |
| Parton width | $\nu$ | 0.15 fm |
| Nucleon width | $w$ | 0.4 fm ($w_0 \approx 0.37$ fm) |
| Regge slope | $\alpha'_g$ | 0.16 GeV⁻² |
| Diffusion onset | $x_0$ | 0.01 |
| Generalized mean | $p$ | 0 |
| Woods–Saxon | $R_p$, $R_n$, $a$ | 6.62 fm, 6.83 fm, 0.546 fm |
| Minimum nucleon distance | $d_{\min}$ | 0.4 fm |
| $pp$ target | $\sigma_{\rm inel}^{pp}$ | 6.7 fm² (5 TeV), 4.2 fm² (200 GeV) |

## Citation

If you use this code, please cite arXiv:2611.33662.
