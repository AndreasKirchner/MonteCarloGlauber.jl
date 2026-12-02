"""
    TrentoSea

T_RENTo-Sea: a parton-level extension of the T_RENTo initial-condition model. Each nucleon is built parton by
parton from (nuclear) parton distribution functions, nuclei collide at the parton level with screened
leading-order pQCD cross sections, and only the partons that collide deposit energy.

J. Reinach and A. Kirchner, "Introducing Parton-Level Fluctuations in the TRENTo-Sea Model",
arXiv:2611.33662 [nucl-th].

Usage:

    using MonteCarloGlauber
    using MonteCarloGlauber.TrentoSea
    TrentoSea.init!(pdf_path = "/path/to/LHAPDF_sets")
    ev = ev_retry(event_fluct, 7.0)
"""
module TrentoSea

include("01_SettingUp.jl")
include("02_FluctuatingConstituentSampling.jl")
include("03_NucleusConstruction.jl")
include("04_CrossSectionCalculations.jl")
include("05_PairwiseCollisionGeometry.jl")
include("06_CoM_Eccentricity.jl")
include("07_FullCollisionSimulation.jl")
include("08_ComparisonModels.jl")


"""
    TrentoSea.init!(; pdf_path = ENV["LHAPDF_DATA_PATH"], base = "CT18ANLO",
                      nuclear = "EPPS21nlo_CT18Anlo_Pb208", member = 0, verbose = true)

Load the PDF sets and build everything that depends on them. Call once per Julia session, before any event:

  1. point LHAPDF to `pdf_path`, the folder holding the unpacked sets,
  2. load member 0 of the free-proton set `base` on shelf SHELF_BASE and member `member` of the nuclear set
     `nuclear` on shelf SHELF_NUC,
  3. build the default sampler sets S_NPDF (bound protons) and S_PDF (free protons) at √s = 5 TeV,
  4. solve the baseline w0 from w = W_NUC and ν = nu with 10⁴ nPDF nucleons (seeded), which sets wx(x).
"""
function init!(; pdf_path = get(ENV, "LHAPDF_DATA_PATH", nothing), base = "CT18ANLO",
                 nuclear = "EPPS21nlo_CT18Anlo_Pb208", member = 0, verbose = true)
    pdf_path === nothing &&
        error("no PDF folder given: call TrentoSea.init!(pdf_path = \"/path/to/LHAPDF_sets\")")
    isdir(pdf_path) || error("PDF folder not found: $pdf_path")
    ENV["LHAPDF_DATA_PATH"] = pdf_path

    init_pdf(SHELF_BASE, base, 0)
    init_pdf(SHELF_NUC, nuclear, member)

    global S_NPDF = sampler_set(xgrid, u_valence,   d_valence,   g_density,   sea_density)
    global S_PDF  = sampler_set(xgrid, u_valence_p, d_valence_p, g_density_p, sea_density_p)
    verbose && @printf("Stopping targets: CT18ANLO T = %.4f, EPPS21 Pb T = %.4f (rule: %s)\n",
        MOM_TARGET[S_PDF.u_val], MOM_TARGET[S_NPDF.u_val], STOP_CLOSEST ? "closest to T" : "until Σx ≥ 1")

    Random.seed!(2026)
    global xs_A   = reduce(vcat, first(build_nucleon(S_NPDF)) for _ in 1:10_000)
    global D_DIFF = diffusion_term(xs_A)
    global W0_X   = solve_w0(W_NUC, nu, D_DIFF)
    Random.seed!()
    verbose && @printf("Diffusion term 2α'⟨ln(x0/x)⟩_x = %.5f fm²,  baseline w0 = %.4f fm\n", D_DIFF, W0_X)
    return nothing
end


# ---- user-facing names ----
export S_NPDF, S_PDF, init_pdf, sampler_set, npdf_samplers, pdf_samplers, xgrid, R_iA,
       u_valence, d_valence, g_density, sea_density, u_valence_p, d_valence_p, g_density_p, sea_density_p,
       build_nucleon, build_nucleus, fixed_nucleus, PartonLevelNucleus, w_of_x, solve_w0, wx,
       event_fluct, ev_retry, model_TR, grid_ecc, eps2_rows, hole_area_fraction, power_spectrum, kbands,
       calibrate_s0, sigma_pp_inel, sigma_AA_inel, energy_setup, sweep_ecc, run_example,
       event_nucleon_level, event_fixed_constituent

end # module TrentoSea
