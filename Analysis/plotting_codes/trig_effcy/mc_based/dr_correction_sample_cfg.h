// dr_correction_sample_cfg.h
//
// SINGLE SOURCE OF TRUTH for the MC trigger-efficiency sample identities used by the whole
// DeltaR-correction chain (mc_trigger_efficiency.md §3.3 Step 3 / §3.4 Step 4):
//
//   plot_mc_trig_eff.cxx        measures eps_dR / eps_single and WRITES the per-cell large-dR
//                               plateau ROOT file
//   fit_dr_corrections.cxx      READS that plateau file, guards it, normalizes and FITS
//   plot_dr_correction_fits.cxx re-opens the fit file in a FRESH process and draws it
//
// The three stages must agree BYTE-FOR-BYTE on the input directory, the file label and the plot
// root, or the fit stage silently fits one sample's histograms against another sample's plateaus.
// Hence one table, included by all three.
//
// `is_full_sample` is the sample IDENTITY flag that drives the plateau guard (a FULL sample must
// have |plateau-1| <= 0.1 in every (pair pT, pair eta) cell; a 10 000-event TEST sample is exempt
// because its high-pair-pT cells are noise-dominated). It is a property of the PRODUCTION, never
// a hand-maintained list of measured numbers.

#ifndef DR_CORRECTION_SAMPLE_CFG_H
#define DR_CORRECTION_SAMPLE_CFG_H

#include <TMath.h>
#include <TGraphErrors.h>
#include <TF1.h>
#include <algorithm>
#include <cstdlib>
#include <stdexcept>
#include <string>
#include <vector>
#include "../../../Utilities/MCTrigEffPairPtBinning.h"
#include "../../../Utilities/MCTrigEffBinningSpace.h"
#include "../../../Utilities/Mu4EffLowPtStitch.h"
#include "../../../MuonObjectsParamsAndHelpers/FullSimSampleType.h"
#include "../../../MuonObjectsParamsAndHelpers/PbPbBaseClass.h"   // centrality bin edges (ctr_bin)
#include "../../../MuonObjectsParamsAndHelpers/ParamsSet.h"       // pair_pt_coarse_bins, pair_eta_fiducial_max (D20 rule text)
#include <TString.h>

struct DrCorrSample {
    std::string key;             // sample token used on the command line
    std::string sample_dir;      // the sample's ROOT directory (raw NTUP level). Products live in
                                 // its subtrees -- compose with the FullSimMCTrigEff*Dir /
                                 // DrCorr*File helpers, NEVER by appending a basename to this.
    std::string products_dir;    // root of the mc_trig_eff/ PRODUCT tree (= sample_dir, except under the opt-in
                                 // MCTRIGEFF_MU4_SINGLES_VARIANT, see DrCorrMu4SinglesVariant). Inputs (NTUPs) stay in sample_dir.
    std::string mc_label;        // file label inside the product names
    int         overlay_year;    // HIJING-overlay conditions year (24 default / 23); see below
    std::string plot_root;       // ".../<beam>_trigger_efficiency/" -- the sample's plot root
    std::string plot_leaf;       // "" or "pbpb<yy>/" -- the conditions-year leaf (overlay only)
    std::string out_base;        // plot_root + "mc_based<tag>/" + plot_leaf: the variant tree
    std::string singles_base;    // where the Step-1 singles figures go (shared by the variants)
    std::string singles_text;    // their headline: the sample without the chain tokens
    std::string sample_text;     // canvas headline (without the working point)
    std::string eps_dr_text;     // Step-3 symbol (2mu4 product vs mu4 cross term)
    bool        is_full_sample;  // true = FULL production -> plateau guard is ENFORCED
    // CENTRALITY BIN (HIJING overlay only; GetDrCorrCtrBin below). ctr_bin indexes the "default"
    // Pb+Pb centrality binning of PbPbBaseClass.h; 0 = 0-5 %, the nominal (doc D2).
    int         ctr_bin = 0;
    int         ctr_lo  = -1, ctr_hi = -1;  // edges [%]; -1 for the pp-collision samples
    std::string ctr_tag;         // DATA object token "_ctr<lo>_<hi>" (overlay) or "" (pp)
    std::string ctr_file_suffix; // PRODUCT-name / plot-leaf token; FULL overlay: ALWAYS the tag (2026-11-12); TEST: "" for ctr_bin 0 (keeps the
                                 // nominal 0-5 % names byte-identical), else == ctr_tag
    // D18 centrality UNIT (overlay FULL dR fits only; GetDrCorrSampleCtrUnit): the "default" classes whose Step-3/4 histograms
    // are SUMMED into this unit. {ctr_bin} for a class; several for a merged group (ctr_bin >= the number of classes).
    std::vector<int> ctr_members;
};

// UNMEASURABLE-CELL SCREEN -- shared by the fit stage (which refuses to fit such a cell) and the
// plot stage (which refuses to draw one). eps_dR is a ratio that must tend to 1 at large dR, so a
// plateau far below 1 is not a normalization offset but an empty cell; dividing by 0.01 inflates
// the curve 100x rather than normalizing it. Likewise a plateau whose error exceeds itself carries
// no information. User policy: such cells are NOT plotted and their count IS reported.
inline bool DrCorrPlateauUsable(double plateau, double err) {
    constexpr double kPlateauMinUsable = 0.5;
    return plateau > 0. && plateau >= kPlateauMinUsable && !(err >= plateau);
}

// RUNAWAY-BASELINE SCREEN (user decision 2026-09-10). `DrCorrPlateauUsable` above bounds the
// baseline only FROM BELOW, because it was written against a COLLAPSING one ("dividing by 0.01
// inflates the curve 100x"). It is structurally blind to the opposite failure, which is real:
// in the crossx-consumed expo/OS/Tight series the cell pair-pT [52.2,74.2) x pair-eta [1.0,1.5)
// had lambda railed at its 3.0 limit, and MINUIT bought that nearly-straight-line fit by driving
// the free baseline to C = 3.9755 +- 1.1774 against a plateau the SAME cell measured as 0.8225.
// Since eps_dR = f/C, the delivered correction was 0.159 at dR=0 and 0.323 at dR=1 -- it never
// approached 1, which it must by construction -- and the pp24 weight 1/(eps1*eps2*eps_dR) was
// inflated 3.1-6.3x for every affected pair.
//
// C is the baseline the curve is normalized BY, so it must be consistent with the plateau the
// cell actually MEASURED. Measured over the 63 accepted cells of that series, C/plateau has
// median 1.003 and a 5th-95th percentile of 0.950-1.234; the pathological cell sits at 4.834 and
// the next-worst at 1.991 (a cell whose PLATEAU is a marginal 0.539, not a runaway C). A
// two-sided factor-1.5 window is therefore generous by a wide margin and still isolates both.
// A cell rejected here falls through to the polyu / interp / raw-bin tiers, which exist for
// exactly this and were being reached in 0 of 63 cells because the expo screen accepted almost
// everything.
//
// NOT a bound on the delivered correction f/C. That is a DIFFERENT question and remains open:
// 26 of those 63 cells deliver f/C < 0.5 somewhere in dR < 1 (down to 0.036), which the C screen
// cannot see because their C is perfectly normal. See the parent tracking doc.
//
// SKIPPED WHEN THE PLATEAU ITSELF IS POORLY MEASURED (user decision 2026-11-15, mu4_fine_q_eta_no_dr_scale.md D49): the
// screen judges C against the measured plateau, so it is only as good as that plateau. When the plateau's relative
// error exceeds kDrCorrPlateauMaxRelErrForScreen the comparison cannot tell a runaway C from a statistical fluctuation of
// the far-dR points, and the fitted C (constrained by the dR < 1 points) is the better-measured baseline. Forcing case:
// OS 9-eta^pair cell [52.2,74.2) GeV x eta^pair (2.0,2.2): plateau 0.546 +- 0.118 (21.6 %) vs a well-behaved expo fit with
// C = 1.143 +- 0.012 -> rejected, the cell fell to the raw-bin placeholder. Threshold: every other OS cell below
// 74.24 GeV (3- and 9-eta^pair groupings) has <= 9.5 %, so any value in (0.095, 0.216) gives the same routing there.
inline constexpr double kDrCorrBaselineMaxRatio = 1.5;
inline constexpr double kDrCorrPlateauMaxRelErrForScreen = 0.15;
// pp ONLY (user 2026-11-15): in the HIJING overlay the same rule would re-admit tens of cells per centrality bin, some
// with a clearly runaway C (5.75 vs a plateau of 0.66), so Pb+Pb keeps the unconditional screen until its own 3-vs-9 /
// fit-acceptance work. `imprecise_skip` = DrCorrBaselineImpreciseSkip(sample key).
inline bool DrCorrBaselineImpreciseSkip(const std::string& key) { return key == "pp" || key == "pp_full"; }
inline bool DrCorrBaselineScreenApplies(double measured_plateau, double measured_plateau_err, bool imprecise_skip) {
    if (!(measured_plateau > 0.)) return false;
    return !(imprecise_skip && measured_plateau_err > kDrCorrPlateauMaxRelErrForScreen * measured_plateau);
}
inline bool DrCorrBaselineConsistent(double C, double measured_plateau, double measured_plateau_err, bool imprecise_skip) {
    // no measured plateau, or (pp) one too poorly measured to judge C -> screen inapplicable, not failed
    if (!DrCorrBaselineScreenApplies(measured_plateau, measured_plateau_err, imprecise_skip)) return true;
    const double r = C / measured_plateau;
    return r <= kDrCorrBaselineMaxRatio && r >= 1.0 / kDrCorrBaselineMaxRatio;
}

inline std::string DrCorrOutTag(bool use_tight_wp) {
    // Binning-space token LAST: mc_based_truth_binned/truth_binned_only (MCTrigEffBinningSpace.h).
    return MCTrigEffPairPt::PtFileSuffix() + std::string(use_tight_wp ? "" : "_medium")
         + MCTrigEffBinning::PlotTreeSuffix();
}

// HIJING-OVERLAY KEYS (user decision D39, 2026-11-11; docs/tracking/mu4_fine_q_eta_no_dr_scale.md):
//   "overlay"       = the Pb+Pb-2024 FULL production, config set b0to12p (the PRODUCTION sample;
//                     label hijing_overlay_pbpb24_full, plot leaf pbpb24_full<ctr>/). overlay_year
//                     must be 24 (throws otherwise).
//   "overlay_test"  = the LEGACY 10 000-event TEST samples: `overlay_year` (user, 2026-09-16) 24
//                     (DEFAULT, Pb+Pb 2024 conditions, pythia_fullsim_hijing_overlay_test_sample/) or
//                     23 (Pb+Pb 2023 conditions, ..._pbpb23/, the sample of every overlay result up to
//                     2026-09). Label hijing_overlay_pbpb<yy>, plot leaf pbpb<yy><ctr>/ -- byte-identical
//                     to the names the "overlay" key produced before 2026-11-11.
// Directory, label, headline and plot root all derive from key + year (FullSimSampleType.h), so the
// productions can never share a file or a figure. overlay_year is ignored for the pp / noovl keys.
// Every "is this the HIJING overlay?" test goes through DrCorrIsOverlay -- never a literal key compare.
// STEP 4 (single-leg eps_single(dR) = P(leg fires mu4 | another offline muon at dR)) exists ONLY for the Pb+Pb-conditions
// samples (overlay, overlay_test, noovl): Pb+Pb triggers on HLT_mu4 and needs the single-leg term of the union. pp
// triggers on 2mu4, whose pair-level eps_dR (Step 3) already carries it, so pp Step 4 was a validation only and was
// REMOVED (user 2026-11-15, mu4_fine_q_eta_no_dr_scale.md D48): filler, fitter and plotter refuse / skip it for pp.
inline bool DrCorrHasStep4(const std::string& key) { return !(key == "pp" || key == "pp_full"); }
// STEP PLOT-DIRECTORY NAMES -- the ONE place they are spelled (shell twin: pipelines/run_dr_correction_fits.sh `step_fit_dir`).
// Pb+Pb-conditions samples (single-mu4 trigger; user 2026-11-16, pbpb_overlay_full_efficiencies.md D15) name the physics of
// each step: Step 3 = the CROSS TERM P(both legs mu4)/(eps1 eps2), Step 4 = the SINGLE-mu4 leg ratio. pp (2mu4: Step 3 = the
// pair eps_dR, no Step 4) keeps its historical names. `which` = step1 | step2 | step3 | step4 | step3_fit | step4_fit;
// returned WITHOUT a trailing slash (step1 is a stem: callers append "/mc_vs_data/" or "_data_mc/").
inline std::string DrCorrStepDir(const std::string& key, const std::string& which)
{
    const bool pbpb = DrCorrHasStep4(key);
    if (which == "step1")     return pbpb ? "step1_single_mu4"               : "step1_singles";
    if (which == "step2")     return pbpb ? "step2_dr_binned_single_mu4"     : "step2_dr_binned_singles";
    if (which == "step3")     return pbpb ? "step3_cross_term_dr_correction" : "step3_dr_correction";
    if (which == "step4")     return pbpb ? "step4_single_mu4_dr_correction" : "step4_dr_correction_singles";
    if (which == "step3_fit") return pbpb ? "step3_cross_term_dr_fit"        : "step3_dr_fit";
    if (which == "step4_fit") return pbpb ? "step4_single_mu4_dr_fit"        : "step4_dr_fit";
    throw std::invalid_argument("DrCorrStepDir: unknown step directory '" + which + "'");
}
inline std::string DrCorrFitDir(const std::string& key, int step)
{
    if (step != 3 && step != 4) throw std::invalid_argument("DrCorrFitDir: step must be 3 or 4");
    return DrCorrStepDir(key, step == 3 ? "step3_fit" : "step4_fit");
}
inline bool DrCorrIsOverlay(const std::string& key) { return key == "overlay" || key == "overlay_test"; }
inline bool DrCorrIsOverlayTest(const std::string& key) { return key == "overlay_test"; }
// D15 (user 2026-11-16, pbpb_overlay_full_efficiencies.md): the Pb+Pb overlay FULL has NO C / measured-plateau
// consistency screen (DrCorrBaselineConsistent) -- built for the pp 2mu4 inefficiency fits, it rejects sound fits of
// the Pb+Pb cross term / single-mu4 enhancement whose far-dR "plateau" is carried by a few high-weight pairs. The
// collapsed-baseline screen DrCorrPlateauUsable and fit_ok still apply. Callers: `DrCorrBaselineScreenOff(key) || ...`.
inline bool DrCorrBaselineScreenOff(const std::string& key) { return DrCorrIsOverlay(key) && !DrCorrIsOverlayTest(key); }
// D15: the Pb+Pb overlay FULL applies FITTED eps_dR only -- no interpolation, no raw-bin fallback; a rejected cell gets
// eps_dR = 1 (user). Same sample set as above, kept as its own question.
inline bool DrCorrFitOnly(const std::string& key) { return DrCorrIsOverlay(key) && !DrCorrIsOverlayTest(key); }
// D16 (user 2026-11-16) GOODNESS-OF-FIT ACCEPTANCE for the fit-only samples: a cell fit whose chi2 on its OWN fitted points
// (the stored g_stepN_pt*_eta*, after the D16 N_eff merging) has p-value < kDrCorrFitMinPValue is rejected (-> eps_dR = 1, as
// any rejected cell). 1e-3 (~3.3 sigma): the errors are binomial-conditional and the median cell chi2/ndf is 1.1-1.6, so the cut
// removes only shapes that clearly do not describe their points; it was checked against the per-cell closure (R10).
inline constexpr double kDrCorrFitMinPValue = 1e-3;
// chi2 p-value of TF1 f on graph g (EX0; ndf = points - free parameters); -1 if not computable (ndf <= 0 or no points)
inline double DrCorrFitPValue(const TF1* f, const TGraphErrors* g)
{
    if (!f || !g || g->GetN() == 0) return -1.;
    double c2 = 0.;
    for (int i = 0; i < g->GetN(); ++i) {
        if (!(g->GetEY()[i] > 0.)) continue;
        const double r = (g->GetY()[i] - f->Eval(g->GetX()[i])) / g->GetEY()[i];
        c2 += r * r;
    }
    const int ndf = g->GetN() - f->GetNumberFreeParameters();
    return ndf > 0 ? TMath::Prob(c2, ndf) : -1.;
}
inline bool DrCorrGoFAccepted(const std::string& key, const TF1* f, const TGraphErrors* g)
{
    if (!DrCorrFitOnly(key)) return true;
    const double p = DrCorrFitPValue(f, g);
    return p < 0. || p >= kDrCorrFitMinPValue;   // ndf <= 0: no GoF information -> not rejected on it
}
inline std::string DrCorrSiblingTree(const DrCorrSample& s, const std::string& name);

// `ctr_bin` (2026-10-15): index into the "default" Pb+Pb centrality binning of PbPbBaseClass.h
// (edges and the "_ctr<lo>_<hi>" tags are read from there, never retyped here). The HIJING
// overlay's MC selection (ev_centrality / avg_centrality in [lo, hi)) and its DATA reference
// (objects tagged "_ctr<lo>_<hi>") both follow it. 0 = 0-5 %, the nominal: its product names,
// plot leaf and texts are UNCHANGED. Any other bin suffixes every product name (right after the
// label) and the plot leaf with "_ctr<lo>_<hi>". The pp-collision samples have no centrality ->
// a non-zero ctr_bin THROWS.
struct DrCorrCtrBin { int lo, hi; std::string tag; std::vector<int> members; };
// D18 (user 2026-11-23, pbpb_overlay_full_efficiencies.md): MERGED CENTRALITY GROUPS of the Pb+Pb overlay FULL dR fits, as
// contiguous runs [first, last] of "default" classes (indices, never edge values: the edges are read from PbPbBaseClass).
// Unit index = (number of default classes) + position in this list. Today (default 0-5|5-10|10-20|20-30|30-50|50-80):
// 0-10 %, 20-80 %, 0-80 % (= centrality-integrated). A merged unit's histograms are the members' SUMMED (merge_pbpb_dr_ctr_hists.cxx)
// -- every member keeps its own single-muon eps in its Step-3/4 inverse weight.
struct DrCorrCtrGroupDef { int first, last; };
inline const std::vector<DrCorrCtrGroupDef>& DrCorrPbPbCtrGroupDefs()
{
    static const std::vector<DrCorrCtrGroupDef> g = {{0, 1}, {3, 5}, {0, 5}};
    return g;
}
inline DrCorrCtrBin GetDrCorrCtrBin(int ctr_bin, int overlay_year, bool allow_group = false)
{
    struct Helper : public PbPbBaseClass<Helper> {
        friend class PbPbBaseClass<Helper>;
        int yr = 24;
        int RunYear() const { return yr; }
        using PbPbBaseClass<Helper>::InitializePbPb;
        using PbPbBaseClass<Helper>::nCtrBins;
        using PbPbBaseClass<Helper>::ctr_bin_edges;
        using PbPbBaseClass<Helper>::ctr_bins;
    };
    Helper h;
    h.yr = overlay_year;
    h.ctr_binning_version = "default";
    h.InitializePbPb();
    const int ng = allow_group ? (int)DrCorrPbPbCtrGroupDefs().size() : 0;
    if (ctr_bin < 0 || ctr_bin >= h.nCtrBins + ng)
        throw std::runtime_error("GetDrCorrCtrBin: ctr_bin " + std::to_string(ctr_bin)
                                 + " outside [0, " + std::to_string(h.nCtrBins + ng) + ")"
                                 + (allow_group ? "" : " (merged D18 groups only via GetDrCorrSampleCtrUnit)"));
    if (ctr_bin < h.nCtrBins)
        return {h.ctr_bin_edges.at(ctr_bin), h.ctr_bin_edges.at(ctr_bin + 1), h.ctr_bins.at(ctr_bin), {ctr_bin}};
    const DrCorrCtrGroupDef& gd = DrCorrPbPbCtrGroupDefs().at(ctr_bin - h.nCtrBins);
    if (gd.first < 0 || gd.last >= h.nCtrBins || gd.last <= gd.first)
        throw std::runtime_error("GetDrCorrCtrBin: invalid merged centrality group definition");
    DrCorrCtrBin cb{h.ctr_bin_edges.at(gd.first), h.ctr_bin_edges.at(gd.last + 1), "", {}};
    cb.tag = "_ctr" + std::to_string(cb.lo) + "_" + std::to_string(cb.hi);   // PbPbBaseClass tag format
    for (int k = gd.first; k <= gd.last; ++k) cb.members.push_back(k);
    return cb;
}
// Number of "default" centrality classes (PbPbBaseClass) and of D18 units (classes + merged groups).
inline int DrCorrNCtrClasses(int overlay_year = 24)
{
    int n = 0;
    while (true) { try { GetDrCorrCtrBin(n, overlay_year); ++n; } catch (const std::runtime_error&) { break; } }
    return n;
}
inline int DrCorrNCtrUnits(int overlay_year = 24) { return DrCorrNCtrClasses(overlay_year) + (int)DrCorrPbPbCtrGroupDefs().size(); }


// MCTRIGEFF_MU4_SINGLES_VARIANT (opt-in; pbpb_mu4_fullpt_monotonic_fit.md step 6): the MC mu4 single-muon fits of the overlay FULL
// ΔR chain are taken from a full-pT joint-centrality fit (fit_pbpb_mu4_ctr_fullpt_mono.cxx, method tag) instead of the production
// per-class fits. Whitelisted: a typo must throw, never silently fall back to nominal. "" = unset = nominal.
inline std::string DrCorrMu4SinglesVariant()
{
    const char* e = std::getenv("MCTRIGEFF_MU4_SINGLES_VARIANT");
    if (!e || !*e) return "";
    const std::string v(e);
    if (v != "fp_D_l8_w2_d03") throw std::runtime_error("MCTRIGEFF_MU4_SINGLES_VARIANT = '" + v + "' is not a known variant (fp_D_l8_w2_d03)");
    return v;
}
// For macros OUTSIDE the variant chain that read the overlay MC singles and write to fixed (nominal) paths: refuse the variant env,
// so they can never read variant singles and write / label nominal products with them.
inline void DrCorrRequireNoMu4Variant(const char* who)
{
    if (!DrCorrMu4SinglesVariant().empty())
        throw std::runtime_error(std::string(who) + ": MCTRIGEFF_MU4_SINGLES_VARIANT is set -- this macro reads the NOMINAL MC singles and writes nominal outputs; unset it");
}
// Scope guard for comparison plotters: original = true unsets the variant env until the guard dies (then restores it), so a
// GetDrCorrSample* call inside the scope composes the NOMINAL chain's paths.
struct DrCorrMu4VariantEnvGuard {
    std::string saved;
    explicit DrCorrMu4VariantEnvGuard(bool original) : saved(DrCorrMu4SinglesVariant())
    { if (original) unsetenv("MCTRIGEFF_MU4_SINGLES_VARIANT"); }
    ~DrCorrMu4VariantEnvGuard() { if (!saved.empty()) setenv("MCTRIGEFF_MU4_SINGLES_VARIANT", saved.c_str(), 1); }
};

inline DrCorrSample GetDrCorrSampleImpl(const std::string& key, bool use_tight_wp, int overlay_year, int ctr_bin,
                                        bool allow_ctr_group)
{
    DrCorrSample s;
    s.key = key;
    s.overlay_year = overlay_year;
    s.ctr_bin = ctr_bin;
    if (!DrCorrIsOverlay(key) && ctr_bin != 0)
        throw std::runtime_error("GetDrCorrSample: ctr_bin applies to the HIJING overlay only; "
                                 "sample '" + key + "' has no centrality, got ctr_bin "
                                 + std::to_string(ctr_bin));
    if (key == "pp") {
        // pp24 fullsim TEST sample (24 x 10k). Superseded by "pp_full"; kept so the older
        // outputs remain reproducible.
        s.sample_dir     = FullSimSampleInputDir(FullSimSampleType::pp, /*is_test_sample=*/true);
        s.mc_label       = "pp24";
        s.plot_root      = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/pp_trigger_efficiency/";
        // Canvas headlines carry the PHYSICAL sample identity only (beam, energy, run
        // conditions) -- production bookkeeping ("fullsim", "FULL sample", r-tags) means
        // nothing to a physics audience and is kept in this doc / the file names instead.
        // The only exception is the r17663 diagnostic below, whose whole point IS the tag.
        s.sample_text    = "Pythia8 pp, #sqrt{s} = 5.36 TeV (2024 conditions)";
        s.eps_dr_text    = "#varepsilon_{#DeltaR}^{2mu4}";
        s.is_full_sample = false;
    } else if (key == "pp_full") {
        s.sample_dir     = FullSimSampleInputDir(FullSimSampleType::pp, /*is_test_sample=*/false);
        s.mc_label       = "pp24_full";
        s.plot_root      = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/pp_trigger_efficiency/";
        // Same PHYSICS as the "pp" test sample above, hence the same headline: the test/full
        // distinction is a production fact, not a property the reader of the figure can act on.
        s.sample_text    = "Pythia8 pp, #sqrt{s} = 5.36 TeV (2024 conditions)";
        s.eps_dr_text    = "#varepsilon_{#DeltaR}^{2mu4}";
        s.is_full_sample = true;
    } else if (DrCorrIsOverlay(key)) {
        const bool is_test = DrCorrIsOverlayTest(key);
        FullSimCheckOverlaySample(is_test, overlay_year);   // "overlay" (FULL) = 2024 conditions only
        // CENTRALITY: ONE bin per call (ctr_bin). ALL Pb+Pb efficiencies are binned in centrality over 0-80 %
        // (D39a; pbpb_overlay_full_efficiencies.md; MC 50-80 % = the b 9-12 fm tail only, flagged); the multi-bin
        // loop is in the DRIVERS (run_mc_trigeff_round7.sh / run_dr_correction_fits.sh take CTR_BIN; loop it over the PbPbBaseClass
        // "default" bins) -- this table stays one (sample, bin) identity.
        const DrCorrCtrBin cb = GetDrCorrCtrBin(ctr_bin, overlay_year, allow_ctr_group);
        if (cb.members.size() > 1 && is_test)
            throw std::runtime_error("GetDrCorrSample: merged centrality units (D18) exist for the FULL overlay only");
        s.ctr_members     = cb.members;
        s.ctr_lo          = cb.lo;
        s.ctr_hi          = cb.hi;
        s.ctr_tag         = cb.tag;
        // FULL production: EVERY bin carries its tag, 0-5 % included (pbpb_overlay_full_efficiencies.md: every
        // production result is centrality-binned, an untagged name would read as centrality-integrated). The legacy
        // TEST samples keep "" for bin 0 (their products stay byte-identical).
        s.ctr_file_suffix = (ctr_bin == 0 && is_test) ? "" : cb.tag;
        s.sample_dir     = FullSimSampleInputDir(FullSimSampleType::hijing, is_test, overlay_year);
        s.mc_label       = FullSimOverlayProductLabel(is_test, overlay_year);   // ..._pbpb24_full | ..._pbpb<yy>
        // The conditions year is the LEAF of the plot root, exactly as the data-side trees put it
        // (pbpb_trigger_efficiency/mu4/no_corr/pbpb<yy>), so the overlay productions' plot sets sit
        // side by side under one variant tree and never interleave; the FULL production's leaf is
        // pbpb24_full (the TEST leaves are pbpb24_test / pbpb23_test since 2026-11-23, D18).
        s.plot_root      = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/pbpb_trigger_efficiency/";
        // TEST leaf pbpb<yy>_test (user 2026-11-23, D18: TEST results live under mc_based/pbpb<yy>_test, the FULL production is
        // THE sample; more FULL statistics later overwrite in place). Until 2026-11-23 the TEST leaf was pbpb<yy>.
        s.plot_leaf      = "pbpb" + std::to_string(overlay_year) + (is_test ? "_test" : "_full") + s.ctr_file_suffix + "/";
        s.sample_text    = "Pythia8 + HIJING overlay, Pb+Pb #sqrt{s_{NN}} = 5.36 TeV, "
                         + std::to_string(s.ctr_lo) + "-" + std::to_string(s.ctr_hi)
                         + "% (20" + std::to_string(overlay_year) + " conditions)";
        s.eps_dr_text    = "#varepsilon_{#DeltaR}^{cross}";
        s.is_full_sample = !is_test;   // FULL production -> plateau guard ENFORCED; TEST = 10 000 events
    } else if (key == "noovl") {
        s.sample_dir     = FullSimSampleInputDir(FullSimSampleType::noovl, /*is_test_sample=*/true);
        s.mc_label       = FullSimSampleLabel(FullSimSampleType::noovl);
        s.plot_root      = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/r17663_no_overlay_trigger_efficiency/";
        // The ONE headline that keeps a production tag (user decision 2026-08-04): this plot set
        // exists to compare reconstruction CONFIGURATIONS, so the tag is the subject of the
        // figure rather than bookkeeping. The series labels are still physical.
        s.sample_text    = "Pythia8 pp, #sqrt{s} = 5.36 TeV, Pb+Pb reconstruction conditions, "
                           "no overlay (r17663)";
        s.eps_dr_text    = "#varepsilon_{#DeltaR}^{2mu4}";
        s.is_full_sample = false;   // 10 000-event TEST sample
    } else {
        throw std::runtime_error("GetDrCorrSample: sample must be 'pp', 'pp_full', 'overlay', "
                                 "'overlay_test' or 'noovl', got '" + key + "'");
    }
    // OPT-IN MU4 SINGLES VARIANT (pbpb_mu4_fullpt_monotonic_fit.md step 6, USER 2026-12-10): overlay FULL only. EVERY chain
    // product (singles_fits, hists, dr_correction, closure) and every plot moves to a separate tree, so the nominal products
    // (read by the Pb+Pb crossx / R_AA) are never touched. Unset = nominal (byte-identical paths).
    s.products_dir = s.sample_dir;
    if (const std::string v = DrCorrMu4SinglesVariant(); !v.empty()) {
        if (key != "overlay")
            throw std::runtime_error("MCTRIGEFF_MU4_SINGLES_VARIANT is defined for the overlay FULL sample only (got " + key + ")");
        s.products_dir = s.sample_dir + "mu4_singles_variants/" + v + "/";
        s.plot_root   += "mu4_singles_" + v + "/";
        s.sample_text += ", #varepsilon_{mu4}^{MC} " + v;
    }
    // VARIANT LAYOUT (below): the WP / binning variant is a top-level tree under the plot root;
    // the overlay's conditions year is the leaf INSIDE it (D8 of fullsim_sample_dir_layout.md).
    s.out_base = DrCorrSiblingTree(s, "mc_based" + DrCorrOutTag(use_tight_wp));
    s.singles_base = s.out_base;
    s.singles_text = s.sample_text;
    // pp24 Tight reco-binned: one tree, one subdirectory per (mu4 eps form, pair-pT axis), because
    // the four chains share the Step-1 singles (docs/tracking/mu4_fine_q_eta_no_dr_scale.md).
    if (key == "pp_full" && use_tight_wp && !MCTrigEffBinning::IsTruth() && !MCTrigEffPairPt::UseFourBin()) {
        s.singles_base = DrCorrSiblingTree(s, "mc_based");
        // the ONE live chain (applied eps, coarse pair-pT cells; doc D40) writes directly into mc_based/ (user 2026-11-11);
        // archived alternatives (fit-only, fine cells) keep a subdirectory so they can never overwrite it
        const bool live = !Mu4Stitch::FitOnlyEnv() && !MCTrigEffPairPt::UseFineLowPt();
        if (!live)
            s.out_base = s.singles_base + (Mu4Stitch::FitOnlyEnv() ? "mu4_fit_only" : "mu4_interp_units")
                       + (MCTrigEffPairPt::UseFineLowPt() ? "_pair_pt_fine/" : "_pair_pt_coarse/");
        // the eps is the fit everywhere when the interpolation-unit list is empty (D45, 2026-11-12)
        s.sample_text += std::string((Mu4Stitch::FitOnlyEnv() || Mu4FineQEta::InterpUnits().empty()) ? ", #varepsilon_{mu4} fit" : ", #varepsilon_{mu4} interp.")
                       + (MCTrigEffPairPt::UseFineLowPt() ? ", fine p_{T}^{pair} cells" : ", coarse p_{T}^{pair} cells");
    }
    return s;
}
// One "default" Pb+Pb centrality class (or pp): every consumer except the D18 dR-fit chain.
inline DrCorrSample GetDrCorrSample(const std::string& key, bool use_tight_wp, int overlay_year = 24, int ctr_bin = 0)
{
    return GetDrCorrSampleImpl(key, use_tight_wp, overlay_year, ctr_bin, false);
}
// D18: a class OR a merged centrality group (unit index >= DrCorrNCtrClasses). ONLY the dR-fit chain of the overlay FULL
// (merge_pbpb_dr_ctr_hists, fit_dr_corrections, the D18 evaluator and plotter) asks for a merged unit.
inline DrCorrSample GetDrCorrSampleCtrUnit(const std::string& key, bool use_tight_wp, int overlay_year, int ctr_unit)
{
    return GetDrCorrSampleImpl(key, use_tight_wp, overlay_year, ctr_unit, true);
}

// A SIBLING top-level tree of the variant tree, e.g. "mc_statistics_pt8bins" next to
// "mc_based": plot_root + "<name>/" + plot_leaf. Every product set that sits BESIDE the mc_based
// tree composes its directory here, so the year leaf can never be dropped or doubled.
inline std::string DrCorrSiblingTree(const DrCorrSample& s, const std::string& name)
{
    return s.plot_root + name + "/" + s.plot_leaf;
}

// WP-dependent file suffix (Tight nominal = unsuffixed; Medium = _medium_wp), used for every
// file name in the chain. Registry: Analysis/docs/muon_wp_registry.md.
inline std::string DrCorrWpSuffix(bool use_tight_wp) { return use_tight_wp ? "" : "_medium_wp"; }

// ---------------------------------------------------------------------------------------------
// PRODUCT FILES of the chain, each in its subtree of the sample directory (FullSimSampleType.h
// "PER-SAMPLE DIRECTORY LAYOUT"). Every stage composes its input and output names HERE, so a
// producer and its consumers cannot disagree about where a file lives.
//
// The Step-1..4 histogram file written by FillMCTrigEffHists. `variant` is everything that
// follows the WP token in the basename, e.g. "" (Steps 1-2), "_step3", "_step4", "_sanity",
// "_corrected", "_corrected_sfclosure_step3", "_nogapcut", or the 4-bin token followed by one
// of those -- the caller keeps composing it, only the directory and the prefix are fixed here.
inline std::string DrCorrHistFile(const DrCorrSample& s, bool use_tight_wp,
                                  const std::string& variant = "")
{
    return FullSimMCTrigEffHistsDir(s.products_dir) + "mc_trig_eff_hists_" + s.mc_label
         + s.ctr_file_suffix + DrCorrWpSuffix(use_tight_wp) + MCTrigEffBinning::FileSuffix()
         + variant + ".root";
}

// The MC single-muon turn-on fit file (FitMCSinglesEffcy), `corr_suffix` = "" | "_corrected" |
// "_corrected_sfclosure". Carries the sample label since 2026-09-16 (RW 3c).
inline std::string DrCorrSinglesFitFile(const DrCorrSample& s, bool use_tight_wp,
                                        const std::string& corr_suffix = "")
{
    return FullSimMCSinglesFitFile(s.products_dir, s.mc_label + s.ctr_file_suffix, corr_suffix,
                                   DrCorrWpSuffix(use_tight_wp) + MCTrigEffBinning::FileSuffix());
}

// The MC closure output (FillMCTrigEffClosure); `variant` = the plateau-mode / binning tokens
// that follow the WP token, composed by the caller exactly as before.
inline std::string DrCorrClosureFile(const DrCorrSample& s, bool use_tight_wp,
                                     const std::string& variant = "")
{
    return FullSimMCTrigEffClosureDir(s.products_dir) + "mc_trig_eff_closure_" + s.mc_label
         + s.ctr_file_suffix + DrCorrWpSuffix(use_tight_wp) + MCTrigEffBinning::FileSuffix()
         + variant + ".root";
}

// The single-value pair trigger efficiency map (FillMCTrigEffPairEff) is named by
// PairTrigEff::FileName(s.sample_dir, s.mc_label, wp) in Utilities/PairTrigEffEvaluator.h.

// DATA tag-and-probe REFERENCE of a sample (Step-1 comparison, corrected-MC study): the data
// taken under the SAME conditions the sample simulates -- pp24 data for every pp-collision sample
// (pp, pp_full, and the r17663 no-overlay diagnostic, which simulates pp collisions), Pb+Pb data
// of the overlay's CONDITIONS YEAR for the HIJING overlay (23 -> pbpb_2023, the D2 choice for the
// r17618 sample; 24 -> pbpb_2024, like-for-like for the r17864 sample). Returned as the data
// directory + the year text, so a caller composes the file it needs without retyping the year.
inline std::string DrCorrDataRefDir(const DrCorrSample& s)
{
    if (DrCorrIsOverlay(s.key))
        return "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/pbpb_20" + std::to_string(s.overlay_year) + "/";
    return "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/pp_2024/";
}
inline std::string DrCorrDataRefTag(const DrCorrSample& s)     // file-name stem token
{
    if (DrCorrIsOverlay(s.key)) return "pbpb_20" + std::to_string(s.overlay_year);
    return "pp_2024";
}
inline std::string DrCorrDataRefText(const DrCorrSample& s)    // legend / headline
{
    if (DrCorrIsOverlay(s.key)) return "Pb+Pb 20" + std::to_string(s.overlay_year) + " data, "
                                 + std::to_string(s.ctr_lo) + "-" + std::to_string(s.ctr_hi) + "%";
    return "pp 2024 data";
}

// The pp24-fullsim PAIR reconstruction efficiency map (build_pp24_fullsim_pair_reco_eff.C),
// consumed by the pp24 crossx RDF stage. Not a trigger product, but it lives in the same sample
// directory and is named from the same label.
inline std::string DrCorrPairRecoEffFile(const DrCorrSample& s)
{
    return FullSimRecoEffDir(s.sample_dir) + "pair_reco_eff_" + s.mc_label + ".root";
}

// VARIANT LAYOUT (user, 2026-08-05): every non-nominal variant lives in its OWN TOP-LEVEL plot
// directory -- `mc_based`, `mc_based_medium`, `mc_based_pt4bin`, `mc_based_pt4bin_medium` --
// instead of a `medium/` or `pt4bin/` subdirectory sprinkled through every step directory. One
// variant = one self-contained tree, so a whole plot set can be diffed, copied or deleted as a
// unit and two variants can never interleave inside one directory (which is exactly how the
// 4-bin fit plots ended up mixed with the 8-bin ones on 2026-08-04).
// Retired: the per-directory WP subdirectory. The working point is now in the top-level base
// (DrCorrOutTag), so this must return "" -- keeping it non-empty would nest medium/ INSIDE
// mc_based_medium/.
inline std::string DrCorrWpDir(bool /*use_tight_wp*/) { return ""; }

// The per-(pair pT, pair eta) large-dR plateau file: WRITTEN by plot_mc_trig_eff.cxx (the step
// that measures it) and READ by fit_dr_corrections.cxx. It is the machine-readable source --
// the .txt tables beside the plots are for humans and must never be parsed by code.
inline std::string DrCorrPlateauFile(const DrCorrSample& s, bool use_tight_wp)
{
    // The pair-pT-binning token keeps a 4-bin comparison run from overwriting the nominal
    // plateau map -- and, more importantly, keeps the fit stage's cell-count consistency guard
    // from silently pairing an 8-bin plateau file with 4-bin histograms.
    return FullSimMCTrigEffDrCorrDir(s.products_dir) + "dr_correction_plateaus_" + s.mc_label
         + s.ctr_file_suffix + DrCorrWpSuffix(use_tight_wp) + MCTrigEffBinning::FileSuffix()
         + MCTrigEffPairPt::FileSuffix() + ".root";
}

// ---------------------------------------------------------------------------------------------
// SIGN SERIES of the dR correction (added 2026-08-11; the SIGN-INTEGRATED series was REMOVED
// 2026-10-15, user).
//   "ss" same sign        (repo convention: muon_pair_tree_sign1 = same sign)
//   "os" opposite sign    (muon_pair_tree_sign2 = opposite sign)
// The token enters (a) the histogram-name prefix, (b) the plateau-file key tag, (c) the fit-FILE
// name and (d) the report-file names. It deliberately does NOT enter the keys INSIDE a fit file:
// the sign is already in the file name, so both series carry identical internal keys and every
// consumer reads them the same way. There is NO empty/"sign-integrated" token any more: asking for
// one THROWS, so a stale call site cannot silently look up a file that is no longer produced.
// Canvas/report wording is always the SPELLED-OUT physics ("same sign" / "opposite sign"); bare
// SS/OS and sign1/sign2 are forbidden on a figure (.claude/conventions/atlas-plotting.md).
inline std::string DrCorrSignText(const std::string& sign)
{
    if (sign == "ss")  return "same sign";
    if (sign == "os")  return "opposite sign";
    throw std::runtime_error("DrCorrSignText: sign must be \"ss\" or \"os\" (the sign-integrated "
                             "series was removed 2026-10-15), got '" + sign + "'");
}

// Report-file token, e.g. fit_report.txt -> fit_report_same_sign.txt. Physically named so a
// same-sign report can never be mistaken for -- or clobber -- the opposite-sign one.
inline std::string DrCorrSignFileTag(const std::string& sign)
{
    std::string t = DrCorrSignText(sign);
    for (char& c : t) if (c == ' ') c = '_';
    return "_" + t;
}

// ---------------------------------------------------------------------------------------------
// PLATEAU MODE of the dR fit (added 2026-08-11; reduced to three tokens 2026-10-15, user).
//   "nocorr"      -- THE DEFAULT. The RAW, un-normalized eps_dR is fitted with a FREE additive
//                    baseline C. The baseline is then determined by the dR < 1 data itself and the
//                    [2, 3.5] window NEVER enters the fit. Motivation (user, 2026-08-11): the
//                    inverse-weighted dR distribution shows structure out to large dR -- worst in
//                    the pair-eta bins that enclose the detector gap -- so a plateau measured far
//                    away may not be the right baseline for the small-dR region the correction is
//                    about. The 9 filled pair-eta bins are MERGED into THREE SIGN-INDEPENDENT
//                    |eta^pair| BINS: |eta| < 1.0 (barrel), 1.0 <= |eta| < 2.0 and
//                    2.0 <= |eta| < 2.2 (the source axis's top edge). History: added 2026-08-24 as
//                    a signed negative-endcap / barrel / positive-endcap grouping, SUPERSEDED
//                    2026-09-03 -- the dR correlation barely depends on the SIGN of pair eta, while
//                    the |eta|>2-vs-<2 split inside the endcap is a much bigger effect
//                    (docs/tracking/mc_trigeff_dr_binning_approaches.md). The 9-bin pair-eta grid
//                    is the CROSS-SECTION's presentation binning and was never chosen for eps_dR's
//                    statistics, so grouping it triples the pairs per fit while keeping the one
//                    distinction that is physically motivated. The barrel group is one contiguous
//                    source range; each forward group FOLDS its negative- and positive-eta source
//                    bins together (dr_correction_cell_groups.h). Until 2026-10-15 this mode was
//                    called "nocorr_etamerge" (its fit files "_nocorr_etamerge").
//   "nocorr_9eta" -- the SAME raw fit on the UN-merged 9 pair-eta bins (until 2026-10-15 this mode
//                    was called "nocorr"; its fit files "_nocorr").
//   "corr"        -- plateau-NORMALIZED fit: each cell's eps_dR is divided by ITS OWN large-dR
//                    plateau (dR in [2, 3.5], MCTrigEffPlateauWindow.h) and the normalized curve is
//                    fitted with a shape that tends to 1. Retained for STEP 4 ONLY (the single-leg
//                    correction, which is defined as a ratio to the plateau); removed from step 3
//                    on 2026-10-15 (user).
// REMOVED 2026-10-15 (user): the modes that merged the LAST TWO pair-pT bins into one cell
// ("nocorr_ptmerge", "nocorr_etamerge_ptmerge"). Every pair-pT axis is now the filled one.
// NEITHER MERGE WAS EVER A NEW BINNING: the filled histograms are untouched and the source bins are
// PROJECTED TOGETHER at the fit stage (dr_correction_cell_groups.h).
// The mode is the TOP level of the plot tree (step<N>_dr_fit/<mode dir>/<method>/) and a token in
// the fit file name; both are built HERE so the fit stage, the plot stage and the driver script
// cannot disagree about them. There is no empty token: the mode is always spelled.
//   "nocorr_2eta"       -- D18 (user 2026-11-23; Pb+Pb overlay FULL ONLY): the same raw fit, pair eta folded into TWO
//                          |eta^pair| cells, barrel |eta| < 1.0 / endcap 1.0 - top (dr_correction_cell_groups.h). The Pb+Pb
//                          production grouping; each centrality UNIT (GetDrCorrSampleCtrUnit) fitted on it.
//   "nocorr_2eta_ptint" -- D18 same-sign STUDY: the same 2 |eta^pair| cells, the whole pair-pT axis as ONE cell.
inline std::string DrCorrPlateauModeDir(const std::string& mode)
{
    if (mode == "corr")              return "plateau_corrected/";
    if (mode == "nocorr")            return "3_paireta_bin/";
    if (mode == "nocorr_9eta")       return "9_paireta_bin/";
    if (mode == "nocorr_2eta")       return "2_paireta_bin/";
    if (mode == "nocorr_2eta_ptint") return "2_paireta_bin_pair_pt_integrated/";
    throw std::runtime_error("DrCorrPlateauModeDir: plateau mode must be \"nocorr\", \"nocorr_9eta\", \"nocorr_2eta\", "
                             "\"nocorr_2eta_ptint\" or (step 4 only) \"corr\", got '" + mode + "'");
}
// D18 barrel / endcap fold (both D18 modes)?
inline bool DrCorrModeBarrelEndcap(const std::string& mode)
{
    DrCorrPlateauModeDir(mode);                       // validates the token
    return mode == "nocorr_2eta" || mode == "nocorr_2eta_ptint";
}
// D18 pair-pT-integrated study mode (the whole pair-pT axis = one fit cell)?
inline bool DrCorrModeMergePt(const std::string& mode)
{
    DrCorrPlateauModeDir(mode);                       // validates the token
    return mode == "nocorr_2eta_ptint";
}

// THE TWO QUESTIONS every stage actually asks about a plateau mode. Ask these -- never compare the
// token to a literal: "nocorr" and "nocorr_9eta" are BOTH no-plateau-correction modes, and a
// `== "nocorr"` test silently answers NO for the second, applying a plateau where it must not be.
inline bool DrCorrModeNoPlateau(const std::string& mode)
{
    DrCorrPlateauModeDir(mode);                       // validates the token
    return mode != "corr";                            // every nocorr* mode
}

// Does this mode FOLD the 9 filled pair-eta bins into sign-independent |eta^pair| bins (3 for "nocorr", 2 for the D18
// modes; the boundaries: DrEtaAbsMergeInteriorBoundariesForMode in dr_correction_cell_groups.h)?
inline bool DrCorrModeMergeEta(const std::string& mode)
{
    DrCorrPlateauModeDir(mode);                       // validates the token
    return mode == "nocorr" || DrCorrModeBarrelEndcap(mode);
}

// File-name token. "corr" (step 4) carries none, exactly as before.
inline std::string DrCorrPlateauModeTag(const std::string& mode)
{
    DrCorrPlateauModeDir(mode);                       // validates the token
    if (mode == "corr")        return "";
    if (mode == "nocorr")      return "_nocorr";
    if (mode == "nocorr_9eta") return "_nocorr_9eta";
    return "_" + mode;                                // _nocorr_2eta, _nocorr_2eta_ptint
}

// Fit output, one file per (sample, WP, step, method, sign, plateau mode). `sign` and
// `plateau_mode` are REQUIRED: both used to default to the removed sign-integrated / plateau-
// corrected nominal, and a defaulted call would now name a file that is no longer produced.
// The directory the dR FIT files are READ from (and written to). Default = the sample's mc_trig_eff/dr_correction/.
// OPT-IN READ OVERRIDE (raa_real_pbpb_efficiencies_202612.md §3a, 2026-12-03): env MCTRIGEFF_DRCORR_FIT_DIR = a directory
// INSIDE this sample's mc_trig_eff/ (e.g. a dated backup of a previous fit production) -- used to fill a cross-section on a
// frozen fit set while the nominal files are being refitted. A directory outside the sample's mc_trig_eff/ THROWS (so a
// process reading another sample, e.g. the Pb+Pb overlay, can never pick it up silently). The consumer stamps the
// directory into its output (DrCorrFitDirStamp).
inline std::string DrCorrFitDir(const DrCorrSample& s)
{
    const char* ov = std::getenv("MCTRIGEFF_DRCORR_FIT_DIR");
    if (!ov || !*ov) return FullSimMCTrigEffDrCorrDir(s.products_dir);
    std::string d(ov);
    if (d.back() != '/') d += '/';
    const std::string root = FullSimMCTrigEffDir(s.products_dir);
    if (d.compare(0, root.size(), root) != 0)
        throw std::runtime_error("MCTRIGEFF_DRCORR_FIT_DIR = " + d + " is not inside " + root + " (sample " + s.mc_label + ")");
    return d;
}
inline std::string DrCorrFitDirStamp(const DrCorrSample& s)
{
    const char* ov = std::getenv("MCTRIGEFF_DRCORR_FIT_DIR");
    const std::string v = DrCorrMu4SinglesVariant();
    return (ov && *ov ? "OVERRIDE (MCTRIGEFF_DRCORR_FIT_DIR) " : v.empty() ? "nominal " : "MU4 SINGLES VARIANT " + v + " ") + DrCorrFitDir(s);
}

inline std::string DrCorrFitFile(const DrCorrSample& s, bool use_tight_wp, int step,
                                 const std::string& method, const std::string& sign,
                                 const std::string& plateau_mode)
{
    DrCorrSignText(sign);                             // validates the token
    return DrCorrFitDir(s) + "dr_correction_fits_" + s.mc_label
         + s.ctr_file_suffix + DrCorrWpSuffix(use_tight_wp) + MCTrigEffBinning::FileSuffix()
         + MCTrigEffPairPt::FileSuffix() + "_step" + std::to_string(step) + "_" + method
         + "_" + sign + DrCorrPlateauModeTag(plateau_mode) + ".root";
}

// ---------------------------------------------------------------------------------------------
// D20 (user 2026-11-24, pbpb_overlay_full_efficiencies.md D20; supersedes the D18 per-pT-bin units): THE CENTRALITY UNIT EACH
// (pair-pT bin, |eta^pair| cell) IS SERVED BY (Pb+Pb overlay FULL, OPPOSITE sign, plateau mode "nocorr_2eta", Steps 3 AND 4 alike).
// Statistics run out with pair pT, so the cells coarsen with it. Named by coarse pair-pT bin INDEX (1-based,
// ParamsSet::pair_pt_coarse_bins, N_COARSE_PAIR_PT_BINS = 8), |eta^pair| cell INDEX (1 = barrel, 2 = endcap: the fold at
// DrCorrD18EtaBoundaries) and unit index (GetDrCorrSampleCtrUnit); the physical ranges are composed from the axes by
// DrCorrD20CellText() and printed by PbPbDrCorrD20Evaluator::Load (never retyped here):
//   bins 1-4, both cells : each default centrality class (+ the D20 (iii) neighbour-mean backup of an isolated rejected class)
//   bin  5, barrel       : the units 0-10 %, 10-20 % (a class), 20-80 %
//   bin  5, endcap       : 0-80 % (centrality-integrated)
//   bin  6, both cells   : 0-80 % -- OPTION A (use the fit) / OPTION B (no dR correction)
//   bins 7-8, barrel     : 0-80 % -- OPTION A / OPTION B
//   bins 7-8, endcap     : no dR correction (eps_dR = 1)
// units empty = no correction; option_dependent = the cell's correction exists in option A only. Each rule's units must
// PARTITION the default classes (checked in DrCorrD20CtrUnit).
struct DrCorrD20CellRule { int pt_bin_first, pt_bin_last, eta_cell; std::vector<int> units; bool option_dependent; };
inline const std::vector<DrCorrD20CellRule>& DrCorrD20CellRules()
{
    // units: 0..5 = default classes, 6 = 0-10 %, 7 = 20-80 %, 8 = 0-80 % (DrCorrPbPbCtrGroupDefs order)
    static const std::vector<DrCorrD20CellRule> r = {
        {1, 4, 1, {0, 1, 2, 3, 4, 5}, false}, {1, 4, 2, {0, 1, 2, 3, 4, 5}, false},
        {5, 5, 1, {6, 2, 7}, false},          {5, 5, 2, {8}, false},
        {6, 6, 1, {8}, true},                 {6, 6, 2, {8}, true},
        {7, 8, 1, {8}, true},                 {7, 8, 2, {}, false}};
    return r;
}
inline constexpr int kDrCorrD20NPtBins = 8;    // the rule above is written for the 8-bin coarse axis; any other axis THROWS
inline constexpr int kDrCorrD20NEtaCells = 2;  // barrel / endcap
static_assert(kDrCorrD20NPtBins == ParamsSet::N_COARSE_PAIR_PT_BINS, "D20 rule written for another coarse pair-pT axis");
// The high-pT option of D20 (ii): 'A' = the 0-80 % fit is used, 'B' = no dR correction in the option-dependent cells.
inline void DrCorrD20CheckOption(char opt)
{
    if (opt != 'A' && opt != 'B') throw std::runtime_error(std::string("D20: high-pT option must be 'A' or 'B', got '") + opt + "'");
}
// D21 (user 2026-11-24, TEMPORARY -- to be discussed with colleagues; NOT propagated): the nominal high-pT option is B = NO dR
// correction in the option-dependent cells (pair pT > 52.23 GeV). Every consumer that applies eps_dR to data takes it from here.
inline constexpr char kDrCorrD20NominalOption = 'B';
// D22 (user 2026-11-25; swaps the D20 (i) form choice): THE Pb+Pb overlay FULL dR-fit FORM ROLES, Steps 3 AND 4, opposite AND
// same sign: NOMINAL = polyu_enh_rp05, FORM SYSTEMATIC (temporary) = expo_enh. Every Pb+Pb consumer (closure series, same-sign
// applied set, figure / table texts, driver) reads the roles here; a future swap = these two lines. Fitting is role-blind (both forms
// are fitted). pp and the overlay TEST sample do not use these roles.
inline const char* DrCorrPbPbNominalForm()  { return "polyu_enh_rp05"; }
inline const char* DrCorrPbPbFormSystForm() { return "expo_enh"; }
// Short name of a fitted enhancement form, for legends ("<short> fits").
inline std::string DrCorrFormShortText(const std::string& form)
{
    if (form == "expo_enh") return "exp.";
    if (form == "polyu_enh_rp05") return "poly.";
    throw std::runtime_error("DrCorrFormShortText: no short name for form '" + form + "'");
}
// The fitted function of an enhancement form, for figure headers (form-intrinsic; fit_dr_corrections.cxx MakeMethodCfg is the
// definition, R_max = 0.3 / R_p = 0.5 its kEnhRmax / kEnhRp05).
inline std::string DrCorrEnhFormEqText(const std::string& form)
{
    if (form == "expo_enh") return "f = C + A exp[#minusln(100) (#DeltaR/R_{e})^{p}], R_{e} #leq 0.3";
    if (form == "polyu_enh_rp05") return "f = C + u^{2}[A + a_{3}(u#minus1) + a_{4}(u^{2}#minus1)], u = max(0, 1 #minus #DeltaR/0.5)";
    throw std::runtime_error("DrCorrEnhFormEqText: no equation for form '" + form + "'");
}
// The D22 role of a form, in words ("nominal" / "form systematic"); a form without a role THROWS.
inline std::string DrCorrPbPbFormRoleText(const std::string& form)
{
    if (std::string(DrCorrPbPbNominalForm()) == DrCorrPbPbFormSystForm()) throw std::runtime_error("D22: nominal form == form-systematic form");
    if (form == DrCorrPbPbNominalForm()) return "nominal";
    if (form == DrCorrPbPbFormSystForm()) return "form systematic";
    throw std::runtime_error("DrCorrPbPbFormRoleText: form '" + form + "' has no D22 role");
}
// A form argument given by ROLE ("nominal" | "form_syst") -> the form name; any other string passes through unchanged (the caller
// validates it). Lets the driver choose by role without retyping the form.
inline std::string DrCorrPbPbResolveForm(const std::string& f)
{
    if (f == "nominal") return DrCorrPbPbNominalForm();
    if (f == "form_syst") return DrCorrPbPbFormSystForm();
    return f;
}
// The rule of one (pair-pT bin, |eta^pair| cell); exactly one must match.
inline const DrCorrD20CellRule& DrCorrD20Rule(int pt_bin, int eta_cell)
{
    const DrCorrD20CellRule* found = nullptr;
    for (const auto& r : DrCorrD20CellRules())
        if (pt_bin >= r.pt_bin_first && pt_bin <= r.pt_bin_last && eta_cell == r.eta_cell) {
            if (found) throw std::runtime_error("DrCorrD20Rule: overlapping rules");
            found = &r;
        }
    if (!found) throw std::runtime_error("DrCorrD20Rule: (pair-pT bin " + std::to_string(pt_bin) + ", |eta| cell "
                                         + std::to_string(eta_cell) + ") not covered by the D20 rule");
    return *found;
}
// The lower pair-pT edge of the option-dependent cells (derived from the rule, never retyped): first coarse bin with an
// option-dependent cell; all bins above must be option-dependent or uncorrected (checked).
inline double DrCorrD20OptionPtMin()
{
    static const ParamsSet pms{};
    int first = -1;
    for (int ib = 1; ib <= kDrCorrD20NPtBins; ++ib) {
        bool dep = false, plain = false;
        for (int iz = 1; iz <= kDrCorrD20NEtaCells; ++iz) {
            const DrCorrD20CellRule& r = DrCorrD20Rule(ib, iz);
            dep = dep || r.option_dependent;
            plain = plain || (!r.option_dependent && !r.units.empty());
        }
        if (dep && first < 0) first = ib;
        if (first > 0 && plain) throw std::runtime_error("DrCorrD20OptionPtMin: a corrected option-independent cell above the option-dependent range");
    }
    if (first < 0) throw std::runtime_error("DrCorrD20OptionPtMin: no option-dependent cell");
    return pms.pair_pt_coarse_bins.at(first - 1);
}
// Is the cell corrected at all under option `opt`?
inline bool DrCorrD20CellCorrected(int pt_bin, int eta_cell, char opt)
{
    DrCorrD20CheckOption(opt);
    const DrCorrD20CellRule& r = DrCorrD20Rule(pt_bin, eta_cell);
    return !r.units.empty() && !(r.option_dependent && opt == 'B');
}
// The unit whose fit serves a pair of default class `ctr_class` in this cell (independent of the option; -1 = the rule has no unit).
inline int DrCorrD20CtrUnit(int pt_bin, int eta_cell, int ctr_class, int overlay_year = 24)
{
    const int nc = DrCorrNCtrClasses(overlay_year);
    if (ctr_class < 0 || ctr_class >= nc) throw std::runtime_error("DrCorrD20CtrUnit: ctr_class out of range");
    const DrCorrD20CellRule& r = DrCorrD20Rule(pt_bin, eta_cell);
    if (r.units.empty()) return -1;
    int found = -1, n = 0;
    std::vector<int> cover(nc, 0);
    for (int u : r.units) {
        const DrCorrCtrBin cb = GetDrCorrCtrBin(u, overlay_year, true);
        for (int m : cb.members) { ++cover.at(m); if (m == ctr_class) { found = u; ++n; } }
    }
    for (int k = 0; k < nc; ++k)
        if (cover[k] != 1)
            throw std::runtime_error("DrCorrD20CtrUnit: the D20 units of (pair-pT bin " + std::to_string(pt_bin) + ", |eta| cell "
                                     + std::to_string(eta_cell) + ") do not partition the centrality classes (class "
                                     + std::to_string(k) + " covered " + std::to_string(cover[k]) + "x)");
    if (n != 1) throw std::runtime_error("DrCorrD20CtrUnit: internal inconsistency");
    return found;
}
// D20 (iii): the neighbour-mean backup exists only where the cell is served by the individual default classes.
inline bool DrCorrD20PerClassCell(int pt_bin, int eta_cell, int overlay_year = 24)
{
    const DrCorrD20CellRule& r = DrCorrD20Rule(pt_bin, eta_cell);
    const int nc = DrCorrNCtrClasses(overlay_year);
    if ((int)r.units.size() != nc) return false;
    for (int k = 0; k < nc; ++k) if (r.units[k] != k) return false;
    return true;
}
// The units of one pair-pT bin over both |eta| cells (plotting); and every unit any rule uses (drivers / plotters).
inline std::vector<int> DrCorrD20UnitsForPtBin(int pt_bin)
{
    std::vector<int> u;
    for (int iz = 1; iz <= kDrCorrD20NEtaCells; ++iz)
        for (int x : DrCorrD20Rule(pt_bin, iz).units) if (std::find(u.begin(), u.end(), x) == u.end()) u.push_back(x);
    std::sort(u.begin(), u.end());
    return u;
}
inline std::vector<int> DrCorrD20AllUnits()
{
    std::vector<int> u;
    for (const auto& r : DrCorrD20CellRules())
        for (int x : r.units) if (std::find(u.begin(), u.end(), x) == u.end()) u.push_back(x);
    std::sort(u.begin(), u.end());
    return u;
}
// The D18 plateau mode of the production fits and of the same-sign pT-integrated study.
inline const char* DrCorrD18Mode()      { return "nocorr_2eta"; }
inline const char* DrCorrD18PtIntMode() { return "nocorr_2eta_ptint"; }
// The centrality-integrated unit (members = every default class) the same-sign study is fitted in -- derived, never a literal.
inline int DrCorrD18IntegratedUnit(int overlay_year = 24)
{
    const int nc = DrCorrNCtrClasses(overlay_year);
    for (int u = nc; u < DrCorrNCtrUnits(overlay_year); ++u)
        if ((int)GetDrCorrCtrBin(u, overlay_year, true).members.size() == nc) return u;
    throw std::runtime_error("DrCorrD18IntegratedUnit: no merged unit spans every centrality class");
}
// D18 (user 2026-11-23) / D31 (user 2026-12-10, pbpb_overlay_full_efficiencies.md): THE barrel / endcap |eta^pair| boundary of
// the fold (dr_correction_cell_groups.h looks it up as an existing edge of the filled axis). 1.05 = the END of the RPC barrel /
// TGC endcap overlap 1.0-1.05 (KB ATLAS_Run2_muon_reconstruction.md). It is NOT an edge of the 9-bin crossx pair-eta axis, so the
// overlay FULL Step-3/4 histograms are FILLED on DrCorrBarrelEndcapFilledEtaEdges() (D18 used 1.0, an existing edge of that axis).
// Consumers that EVALUATE fits take the edge from the fit file (a frozen pre-D31 snapshot keeps its own 1.0 cells).
inline const std::vector<double>& DrCorrD18EtaBoundaries()
{
    static const std::vector<double> b = {1.05};
    return b;
}
// D31: name of the TNamed in a Pb+Pb closure file that records the barrel / endcap edge of the dR cells it evaluated (from the fit
// files); the closure plotters label with it (DrCorrD20CellText(edge)), never with the constant.
inline const char* DrCorrClosureBarrelEdgeKey() { return "dr_cell_barrel_edge"; }
// D31: the SIGNED pair-eta axis the overlay FULL Step-3/4 histograms are filled on: {-max, -b..., +b..., +max}, b =
// DrCorrD18EtaBoundaries, max = ParamsSet::pair_eta_fiducial_max (the pair-level fiducial cut). Folding it in |eta^pair| gives
// exactly the barrel / endcap cells. pp and the overlay TEST keep CommonEffcyConfig::pair_eta_proj_ranges_coarse_incl_gap.
inline std::vector<double> DrCorrBarrelEndcapFilledEtaEdges()
{
    const auto& b = DrCorrD18EtaBoundaries();
    const double emax = ParamsSet::pair_eta_fiducial_max;
    std::vector<double> e = {-emax};
    for (auto it = b.rbegin(); it != b.rend(); ++it) e.push_back(-*it);
    for (double x : b) e.push_back(x);
    e.push_back(emax);
    for (size_t i = 1; i < e.size(); ++i)
        if (!(e[i] > e[i - 1])) throw std::runtime_error("DrCorrBarrelEndcapFilledEtaEdges: edges not increasing");
    return e;
}
// The D20 OS cell definition in physics words, for figure headers -- composed from the canonical axes and the rule (never retyped).
// Three lines: [0] the cells and the option-independent pair-pT ranges, [1] the option-dependent ranges (fitted cells; the D21
// temporary nominal has no dR correction there), [2] the neighbour-mean backup. No "option A / B" wording (user 2026-11-24). Pair-pT ranges with the same per-cell content are grouped.
// barrel_edge: the |eta^pair| edge of the cells actually evaluated (D31: a closure built from a frozen pre-D31 fit dir has 1.0 --
// its plotters pass the edge stamped in the closure file, DrCorrClosureBarrelEdgeKey); <= 0 = the production DrCorrD18EtaBoundaries.
inline std::vector<std::string> DrCorrD20CellText(double barrel_edge = -1.0)
{
    static const ParamsSet pms{};
    const auto& e = pms.pair_pt_coarse_bins;
    if ((int)e.size() - 1 != kDrCorrD20NPtBins) throw std::runtime_error("DrCorrD20CellText: pair-pT axis != the D20 rule's");
    const double eb = barrel_edge > 0.0 ? barrel_edge : DrCorrD18EtaBoundaries().at(0);
    const double emax = ParamsSet::pair_eta_fiducial_max;   // the folded axis's top edge (dr_correction_cell_groups.h)
    auto units = [&](const DrCorrD20CellRule& r) {
        if (r.units.empty()) return std::string("none");
        std::string t;
        for (size_t i = 0; i < r.units.size(); ++i) { const DrCorrCtrBin cb = GetDrCorrCtrBin(r.units[i], 24, true); t += Form("%s%d-%d%%", i ? "/" : "", cb.lo, cb.hi); }
        return t;
    };
    std::string l0 = Form("cells: barrel |#eta^{pair}| < %.3g, endcap %.3g < |#eta^{pair}| < %.3g; own centrality class", eb, eb, emax), l1;
    int first_pc_hi = -1;
    for (int ib = 1; ib <= kDrCorrD20NPtBins; ++ib)
        if (DrCorrD20PerClassCell(ib, 1) && DrCorrD20PerClassCell(ib, 2)) first_pc_hi = ib; else break;
    if (first_pc_hi > 0) l0 += Form(" below %.4g GeV", e.at(first_pc_hi));
    for (int ib = first_pc_hi + 1; ib <= kDrCorrD20NPtBins;) {
        const DrCorrD20CellRule &b = DrCorrD20Rule(ib, 1), &en = DrCorrD20Rule(ib, 2);
        int last = ib;   // group consecutive bins with the same (barrel, endcap) rules
        while (last + 1 <= kDrCorrD20NPtBins && &DrCorrD20Rule(last + 1, 1) == &b && &DrCorrD20Rule(last + 1, 2) == &en) ++last;
        const std::string g = Form("%.4g-%.4g GeV: barrel %s, endcap %s", e.at(ib - 1), e.at(last), units(b).c_str(), units(en).c_str());
        std::string& l = (b.option_dependent || en.option_dependent) ? l1 : l0;
        l += (&l == &l0 ? "; " : (l.empty() ? "" : "; ")) + g;
        ib = last + 1;
    }
    l1 += Form(";   nominal (temporary): no #DeltaR correction for p_{T}^{pair} > %.4g GeV", DrCorrD20OptionPtMin());
    return {l0, l1, "rejected fit (GoF p < 10^{-3} or failed): #varepsilon_{#DeltaR} = (f_{lower} + f_{higher centrality neighbour})/2 if both neighbours are accepted, else 1 in that step only"};
}
// Config set b0to12 (until 2026-12-15): the overlay MC's most peripheral class was filled only by the b 9-12 fm tail
// (pbpb_overlay_full_efficiencies.md §2) -> every figure of a centrality range INCLUDING that class carried "*" + this footnote.
// Since b0to12p (2026-12-16, b > 12 fm included) the class is fully populated: no star, no footnote (empty string).
inline bool DrCorrMCTopClassPartial() { const auto zb = OverlayPbPb24ConfigSet(FullSimOverlayProductionConfigSet());
    return std::none_of(zb.begin(), zb.end(), [](const std::pair<int, int>& p) { return p.second == 3; }); }
inline const char* DrCorrMCCtrFootnote() { return DrCorrMCTopClassPartial() ? "* MC: b < 12 fm only (#approx 50-65%)" : ""; }
inline bool DrCorrCtrHasTopClass(const DrCorrSample& s, int overlay_year = 24)
{
    return DrCorrMCTopClassPartial() && s.ctr_hi == GetDrCorrCtrBin(DrCorrNCtrClasses(overlay_year) - 1, overlay_year).hi;
}
// D18 plot trees (user 2026-11-23): <plot root>/mc_based<WP/binning tag>/{opposite_sign,same_sign}/ -- NO sample leaf: the FULL
// production is THE Pb+Pb sample (more statistics later overwrite these plots in place).
inline std::string DrCorrD18PlotBase(const DrCorrSample& s, bool use_tight_wp)
{
    if (!DrCorrFitOnly(s.key)) throw std::runtime_error("DrCorrD18PlotBase: the D18 plot tree is the overlay FULL's only");
    return s.plot_root + "mc_based" + DrCorrOutTag(use_tight_wp) + "/";
}

// ---------------------------------------------------------------------------------------------
// THE pp24 CROSSX APPLICATION OF THE PAIR TRIGGER EFFICIENCY (user, 2026-09-17;
// docs/tracking/pp24_trig_eff_hybrid_application.md Physics Procedure §2-3). Named HERE so the
// choice is made in ONE place and no consumer retypes it. Every edge value quoted in the comments
// of this block and of the two evaluator headers is ILLUSTRATIVE of the 2026-09 axis
// (ParamsSet::pair_pt_coarse_bins, 8 log bins 9 -> 150 GeV): the code reads the axes and prints
// the ranges it resolved at load time; the comments are not a second source. Consumed by
// Utilities/DrCorrectionCrossxEvaluator.h (region A) and Utilities/PairTrigEffCrossxEvaluator.h
// (the hybrid). The other methods, sign series and plateau modes are still produced by the fit
// stage -- they are the comparison, not the deliverable.
//
// The weight is a HYBRID over the canonical coarse pair-pT axis (ParamsSet::pair_pt_coarse_bins,
// N = 8 bins):
//   REGION A, bins 1..N-2 ([9, 74.24) GeV):  eps^nc_data(1) * eps^nc_data(2) * eps_dR(dR; cell)
//       eps_dR from the NO-PLATEAU-CORRECTION fit (free baseline C, eps_dR = f/C for dR < 1;
//       plateau mode "nocorr_9eta" = 9 signed eta^pair cells since 2026-11-15, D50; the 3-group fold before),
//       OPPOSITE-sign series, on the 9 signed eta^pair cells (DrCorrCrossxMode below). The
//       primary fit form per cell is DrCorrCrossxMethod() ("expo"), EXCEPT -- in the
//       OPPOSITE-SIGN series ONLY -- the cells named by DrCorrCrossxPolyCells(sign), whose primary
//       is the constrained polynomial (user choice on the 2026-09-10 OS fit figures, extended
//       2026-11-12: the polynomial describes the points where expo rails at p = 8). The
//       SAME-SIGN series is expo -> interp in EVERY cell, no polynomial anywhere (user,
//       2026-09-17): DrCorrCrossxPolyCells("ss") is empty. The ONLY fallback is
//       DrCorrCrossxFallbackMethod() ("interp"); there is NO raw-bin tier any more, and a cell
//       with neither its primary nor the interpolation accepted THROWS at load time.
//   REGION B, bins N-1..N ([74.24, 150) GeV): eps^pair_MC(cell) * SF(1) * SF(2)
//       the SINGLE-VALUE pair 2mu4 efficiency (Utilities/PairTrigEffEvaluator.h, PURE form) in
//       the SIGNAL mass window, opposite sign, on the UN-MERGED cells, times the product of the
//       two single-muon DATA/MC scale factors SF = eps^nc_data / eps_MC. It is a PAIR-level
//       efficiency, NOT a dR correction: it must never be multiplied by the single-muon
//       efficiencies themselves (docs/tracking/mc_trigeff_single_value_pair_eff.md D4).
//
// Previous application (2026-08-17 .. 2026-09-17): the last-two-pair-pT-bins-merged fit (mode
// removed 2026-10-15) in every bin, expo -> polyu -> raw-bin placeholder. Retired because the raw tier delivered eps_dR down to 0.044 and the
// polynomial tier was never reached (mc_trigger_efficiency.md R35).
inline const char* DrCorrCrossxMethod()         { return "expo"; }            // region-A primary
inline const char* DrCorrCrossxPolyMethod()     { return "polyu_fixedRp"; }   // primary in the poly cells
inline const char* DrCorrCrossxFallbackMethod() { return "interp"; }          // the ONLY fallback
inline const char* DrCorrCrossxSign()           { return "os"; }
// D50 (user 2026-11-15, mu4_fine_q_eta_no_dr_scale.md): the APPLIED region-A grouping = the 9 SIGNED eta^pair cells
// ("nocorr_9eta"; better MC closure than the 3-group fold, R16). The 3-group |eta^pair| fold ("nocorr") stays the
// COMPARISON grouping (DrCorrCrossxAltMode). pp only -- the Pb+Pb overlay choice of grouping is a separate to-do.
inline const char* DrCorrCrossxMode()           { return "nocorr_9eta"; }
inline const char* DrCorrCrossxAltMode()        { return "nocorr"; }
inline bool        DrCorrIsCrossxGrouping(const std::string& m) { return m == DrCorrCrossxMode() || m == DrCorrCrossxAltMode(); }
// The region-A cells whose PRIMARY is the polynomial, PER SIGN SERIES, as (|eta^pair| GROUP of the 3-group fold
// MakeDrEtaGroups, 1-based) x (coarse pair-pT bins, 1-based on ParamsSet::pair_pt_coarse_bins). Named by INDEX so the
// choice follows the canonical axes; the physical ranges are printed from the axes at load time.
//   "os" (user 2026-11-12, mu4_fine_q_eta_no_dr_scale.md D47; was pair-pT bins 2-4 x the last group, 2026-09-17):
//         group 3 (|eta^pair| 2.0-2.2): pair-pT bins 1-4 = [9, 36.7) GeV
//         group 1 (|eta^pair| 0-1):     pair-pT bins 1-2 = [9, 18.2) GeV
//   "ss"  NONE -- the same-sign series is always expo -> interp. (Today the same-sign PAIRS are
//         weighted with the opposite-sign numbers, doc D2, so no "ss" series is loaded by the
//         crossx; this entry binds the rule for the day D2 is reverted.)
// A grouping with SIGNED eta^pair cells (the "nocorr_9eta" study) applies the rule of the fold group each cell lies in
// (DrCorrectionCrossxEvaluator). Any other series token throws: the choice was made per series on the fit figures and
// must not be inherited by a series nobody looked at.
struct DrCorrPolyCells { int abs_eta_group; std::vector<int> pt_bins; };
inline const std::vector<DrCorrPolyCells>& DrCorrCrossxPolyCells(const std::string& sign)
{
    static const std::vector<DrCorrPolyCells> os = {{3, {1, 2, 3, 4}}, {1, {1, 2}}};
    static const std::vector<DrCorrPolyCells> ss = {};
    if (sign == "os") return os;
    if (sign == "ss") return ss;
    throw std::runtime_error("DrCorrCrossxPolyCells: the polynomial-primary cells are defined per "
                             "sign series (\"os\" / \"ss\"), got '" + sign + "'");
}
inline bool DrCorrCrossxIsPolyCell(const std::string& sign, int pt_bin, int abs_eta_group)
{
    for (const auto& c : DrCorrCrossxPolyCells(sign))
        if (c.abs_eta_group == abs_eta_group && std::find(c.pt_bins.begin(), c.pt_bins.end(), pt_bin) != c.pt_bins.end())
            return true;
    return false;
}
// SAME-SIGN pairs (user 2026-12-03, docs/tracking/pp24_dr_fit_plateau_reach_highpt.md item 3): region A uses the
// SAME-SIGN eps_dR fits (expo -> interp, DrCorrCrossxPolyCells("ss") = none). Replaces D2 in region A.
inline const char* DrCorrCrossxSignFor(bool same_sign) { return same_sign ? "ss" : "os"; }
// THE CROSSX PROCEDURE (FINAL, USER D11 2026-12-03, pp24_dr_fit_plateau_reach_highpt.md § 3f): "dr_fit_cascade" =
// eps1 eps2 eps_dR over the WHOLE 9-150 GeV range, both signs on their own fits (OS: poly in DrCorrCrossxPolyCells, expo
// elsewhere; SS: expo), cascade own 9-eta -> own 3-|eta| parent -> other sign 9-eta -> other sign 3-|eta| -> none (eps_dR = 1,
// WARNING); no interpolation, no single value. OBSOLETE for the crossx, kept ONLY as MC-closure COMPARISON series:
// "single_value" = region B eps^pair_MC x SF1 x SF2 (D1-D3) | "dr_fit" = region B high-pT tiers -> interp -> single value.
inline const char* PairTrigEffCrossxRegionBMode() { return "dr_fit_cascade"; }
inline bool PairTrigEffIsRegionBMode(const std::string& m) { return m == "dr_fit_cascade" || m == "single_value" || m == "dr_fit"; }
// Region B: the single-value pair efficiency's (sign, mass window, cell mode).
inline const char* PairTrigEffCrossxSign()   { return "os"; }
inline const char* PairTrigEffCrossxWindow() { return "sig"; }
inline const char* PairTrigEffCrossxMode()   { return "nomerge"; }
// ⚠ TEMPORARY (user, 2026-09-17; D1 of pp24_trig_eff_hybrid_application.md). ONE region-B cell,
// [105.53,150) x |eta| [2.0,2.2) opposite sign, holds 3 raw MC pairs and is refused by the
// delivery gate. Until the additional high-pT MC statistics being requested arrive, a REFUSED
// un-merged cell is served from the pT-MERGED cell of the same |eta| group ([74.24,150) x
// [2.0,2.2), 62 raw pairs). Once that sample is in, set this to "" (no fallback) so the |eta|
// group goes back to the nominal un-merged cells -- do NOT widen it.
inline const char* PairTrigEffCrossxRefusedCellFallbackMode() { return "ptmerge"; }

#endif // DR_CORRECTION_SAMPLE_CFG_H
