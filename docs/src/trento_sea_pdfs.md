# Loading PDF and nPDF sets in T``_\mathrm{R}``ENTo-Sea

This guide explains, in plain language, where T``_\mathrm{R}``ENTo-Sea gets its parton distributions, how it loads them,
and how to change them. The code is in `src/TrentoSea/01_SettingUp.jl` and `src/TrentoSea/02_FluctuatingConstituentSampling.jl`.

---

## 1. What the code needs from a PDF

A parton distribution function (PDF) tells you how many quarks and gluons of each kind a proton contains, and
how much of the proton's momentum each one tends to carry. The momentum share is the momentum fraction $x$,
between 0 and 1. The PDF also depends on how finely the proton is resolved, set by the scale $Q^2$. We use
$Q^2 = 5$ GeV² throughout.

T``_\mathrm{R}``ENTo-Sea uses a PDF to build each nucleon parton by parton. It draws the momentum fractions of the
valence quarks, gluons and sea quarks at random, with the probabilities the PDF gives. It needs two kinds of PDF:

- **A free-proton PDF**, for a proton on its own. We use **CT18ANLO**. It is used for the "PDF" version of the
  model, and always for calibrating $s_0$ against proton–proton collisions.
- **A nuclear PDF (nPDF)**, for a proton bound inside a lead nucleus. We use **EPPS21** for Pb-208, which is built
  on top of CT18ANLO. Binding changes the parton content. The biggest effect is **shadowing**: there are fewer
  gluons and sea quarks at small $x$ than in a free proton. This is the default for Pb nuclei.

## 2. LHAPDF: where the numbers come from

PDFs are not formulas. They are tables of numbers produced by global fits to experimental data. The standard
library for reading these tables is **LHAPDF**. The Julia package `LHAPDF_jll` installs the library, but **not the
tables themselves**. Those have to be downloaded separately.

Each PDF set is a folder containing:

- an `.info` file describing the set (its name, number of members, $x$ and $Q$ range, and so on)
- one data file per **member**. Member 0 is the central (best) fit; the other members describe the
  uncertainty of the fit.

### Getting the two sets

1. Go to the LHAPDF set list: https://lhapdf.hepforge.org/pdfsets.html
2. Download `CT18ANLO` and `EPPS21nlo_CT18Anlo_Pb208`.
3. Unpack both into the same folder, for example `~/LHAPDF_sets/`, so that you have
   `~/LHAPDF_sets/CT18ANLO/` and `~/LHAPDF_sets/EPPS21nlo_CT18Anlo_Pb208/`.
4. Tell the code where that folder is when you initialize T_RENTo-Sea:

   ```julia
   TrentoSea.init!(pdf_path = "/path/to/your/LHAPDF_sets")
   ```

   This must run **before** any PDF is loaded.

## 3. Shelves: two sets loaded at once

LHAPDF can hold several sets in memory at the same time, each in its own numbered slot. In this code those slots
are called **shelves**:

| Shelf | Constant | Holds |
|---|---|---|
| 1 | `SHELF_BASE` | the free proton (CT18ANLO) |
| 2 | `SHELF_NUC` | the nucleus (EPPS21 Pb-208) |

`TrentoSea.init!` loads both with member 0:

```julia
init_pdf(SHELF_BASE, "CT18ANLO", 0)
init_pdf(SHELF_NUC,  "EPPS21nlo_CT18Anlo_Pb208", 0)
```

`init_pdf(shelf, name, member)` puts member `member` of set `name` on shelf `shelf`. Each call replaces whatever
was on that shelf before.

### Caching

Asking LHAPDF for a value is relatively slow, and the sampler construction asks for the same values many times.
So `_evolve` stores every answer it gets. `init_pdf` clears the stored answers for its shelf whenever it loads a
new set or member, so values from an old set are never reused by mistake. The store is also locked, because LHAPDF
itself is not safe to call from several threads at once.

## 4. From LHAPDF tables to what the model samples

### 4.1 The free proton

LHAPDF returns $x f_i(x, Q)$, the momentum density of parton species $i$, rather than $f_i$ itself.
`xfx(x, Q, flavor)` reads shelf 1, where `flavor` is the standard particle code: 0 = gluon, 1 = d, 2 = u, 3 = s,
4 = c, and negative numbers for antiquarks.

To draw partons we need the **number density** $f_i(x)$, how many partons of species $i$ there are per unit $x$.
So the code divides by $x$: `f_p(x, Q, flavor) = xfx(x, Q, flavor) / x`.

### 4.2 The bound proton

The EPPS21 Pb-208 table does not give the bound proton directly. It gives the **average nucleon** in lead:
the parton content of the whole nucleus divided by 208. Since lead has 82 protons and 126 neutrons, the
up-quark entry in that table mixes up quarks from protons with up quarks from neutrons.

The code separates them using **isospin symmetry**: a neutron looks like a proton with its up and down quarks
swapped. Writing the table entry as a weighted average over 82 protons and 126 neutrons gives two equations for
$u$ and $d$ (and two more for $\bar u$ and $\bar d$), which `xf_pA` solves for the bound proton. Gluons and the
strange and charm quarks are the same in protons and neutrons, so they pass through unchanged.

The ratio of bound to free proton is the **nuclear modification factor**,
$R_i^A(x, Q) = x f_i^{p/A} / x f_i^p$, computed by `R_iA`. A value below 1 means shadowing (fewer partons than in
a free proton) and a value above 1 means antishadowing. The bound-proton number density used by the model is then
`f_iA = R_iA × xfx / x`.

### 4.3 The species the model uses

| Function (bound / free) | Meaning |
|---|---|
| `u_valence` / `u_valence_p` | valence up quarks: $u - \bar u$ (about 2 per proton) |
| `d_valence` / `d_valence_p` | valence down quarks: $d - \bar d$ (about 1 per proton) |
| `g_density` / `g_density_p` | gluons |
| `sea_density(x, Q, id)` / `sea_density_p` | sea antiquarks $\bar u$, $\bar d$ and the $s$, $c$ quarks |

Sea quarks and antiquarks are always produced in pairs, and both members of a pair are drawn from the antiquark
density. This assumes the sea quark and antiquark distributions are the same, which is a good approximation.

## 5. Sampler sets

Drawing random numbers directly from LHAPDF would be far too slow. Instead `sampler_set` **tabulates** each
distribution once on a grid of 20 000 log-spaced $x$ values from $x_{\min} = Q^2/s$ to 1, and builds a fast
random-number generator (an inverse-CDF sampler) from each table. A sampler set contains:

- one sampler each for valence $u$, valence $d$ and gluons, and one per sea species
- the weights $\lambda_i$: how often each species should be picked when adding sea partons, proportional to the
  number of partons of that species in the PDF
- the stopping target $T$: the total momentum the sampled species carry in the PDF on $[x_{\min}, 1]$. It is about
  1.000 for CT18ANLO and about 0.978 for EPPS21 at 5 TeV.

Two sampler sets are built by `TrentoSea.init!`:

| Name | Built from | Used for |
|---|---|---|
| `S_NPDF` | the bound proton (shelf 2, via shelf 1) | Pb nuclei in the default model |
| `S_PDF` | the free proton (shelf 1) | the "PDF" model variant and the $s_0$ calibration |

Every function that builds nucleons or events takes a sampler set, usually as the keyword `S`:

```julia
build_nucleon(S_NPDF)                        # one bound proton
event_fluct(7.0; S = S_PDF)                  # a Pb+Pb event with free-proton PDFs
```

**Important:** a sampler set is a snapshot. It stores tables made from whatever was on the shelves **when it was
built**. Loading a new set or member with `init_pdf` does **not** change existing sampler sets. You have to build
a new one.

## 6. Common tasks

### Use a different member (for example, the EPPS21 uncertainty)

```julia
init_pdf(TrentoSea.SHELF_NUC, "EPPS21nlo_CT18Anlo_Pb208", 7)                     # load member 7
S7 = sampler_set(xgrid, u_valence, d_valence, g_density, sea_density)  # rebuild the samplers
ev = event_fluct(7.0; S = S7)
init_pdf(TrentoSea.SHELF_NUC, "EPPS21nlo_CT18Anlo_Pb208", 0)                     # restore the central member
```

The set's `.info` file says how many members there are and how the uncertainty should be computed from them.
Building a sampler set takes some time, so for an uncertainty band, build all the sets you need first and then run
the events.

### Use a different nuclear PDF set

Download the set, unpack it into the same folder, then load it on shelf 2 and rebuild:

```julia
init_pdf(TrentoSea.SHELF_NUC, "<name of the set folder>", 0)
S_new = sampler_set(xgrid, u_valence, d_valence, g_density, sea_density)
```

Check two things first:

1. **The set must describe Pb-208 the same way EPPS21 does**: as the average nucleon of the whole nucleus,
   $x f_i^A / A$. The unfolding in `xf_pA` assumes exactly this, with $Z = 82$ and $A = 208$. If a set gives the
   bound proton directly, the unfolding must be removed.
2. **A different free-proton baseline.** EPPS21 is defined relative to CT18A. If you change the free-proton set on
   shelf 1, $R_i^A$ changes too, and $s_0$ has to be recalibrated (below).

### Use a different nucleus

The PDF set and the nucleus constants have to match. Load the nPDF set for that nucleus, change `A` and `Z` in
`01_SettingUp.jl` (and the Woods–Saxon parameters $R_p$, $R_n$, $a$), and rebuild everything. This has not been
tested beyond Pb-208.

### Use a different collision energy

The energy sets the smallest momentum fraction that can be resolved, $x_{\min} = Q^2/s$. Lower energy means a
larger $x_{\min}$ and fewer small-$x$ partons. The samplers have to be rebuilt on the new grid:

```julia
S200  = npdf_samplers(200.0^2)       # bound proton at √s = 200 GeV
Sp200 = pdf_samplers(200.0^2)        # free proton at √s = 200 GeV
```

`energy_setup(200.0; target = SIGMA_PP_200)` in `07_FullCollisionSimulation.jl` does this together with the new
$w_0$ and $s_0$.

### Change $Q^2$

$Q^2$ is set once in `src/TrentoSea/01_SettingUp.jl` and used everywhere. After changing it, restart Julia (the package recompiles) and call `TrentoSea.init!` again,
since the $x$ grid, both sampler sets and the calibrated $s_0$ all depend on it.

## 7. When $s_0$ has to be recalibrated

$s_0$ is calibrated against the proton–proton cross section using **free-proton** samplers (`S_PDF`). Recalibrate
(`calibrate_s0`) whenever you change anything that enters a proton–proton collision:

- the free-proton set or member on shelf 1
- $Q^2$ or the collision energy
- the widths $\nu$ or $w$, $x_0$, the damping exponent $\xi$, or $\mu_D^2$
- the stopping rule (the effect is negligible, but strictly it applies)

Changing only the nuclear set or member on shelf 2 does **not** require recalibration: $s_0$ is a property of the
parton–parton interaction, fixed in proton–proton collisions, and the nucleus inherits it.

## 8. Troubleshooting

| Symptom | Likely cause |
|---|---|
| LHAPDF error that the set cannot be found | `pdf_path` passed to `TrentoSea.init!` is wrong, or the folder name differs from the name passed to `init_pdf` |
| "T_RENTo-Sea is not initialized" | `TrentoSea.init!` has not been called in this Julia session |
| Results unchanged after loading a new member | the old sampler set is still being used; rebuild it with `sampler_set` |
| Negative densities at very small $x$ | valence $q - \bar q$ is a difference of two nearly equal numbers there; the samplers clip negative values to 0 |
| Results look wrong below some $x$ | $x_{\min}$ is below the range the set was fitted on (see `XMin` in its `.info` file); LHAPDF then extrapolates |
