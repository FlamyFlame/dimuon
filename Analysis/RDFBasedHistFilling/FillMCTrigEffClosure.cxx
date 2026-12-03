// =============================================================================
// FillMCTrigEffClosure.cxx
//
// MC CLOSURE of the pp24 2mu4 trigger correction
// (docs/tracking/mc_trig_eff_closure.md -- Physics Procedure §2, §3.1-§3.3;
//  executes mc_trigger_efficiency.md Remaining Work 8).
//
// THE TEST. MC is the only sample carrying BOTH an unbiased denominator (every event stored,
// `StoreAllEvents`) and the per-pair trigger decision. So the correction chain can be closed on
// itself: take the pairs that PASS 2mu4, weight each by the inverse of the per-pair trigger
// probability THE ANALYSIS ACTUALLY APPLIES, and check that the result reproduces the ALL-PAIRS
// (no trigger requirement) spectrum -- differentially, not just inclusively:
//
//       Sum_{pairs passing 2mu4}  w_MC / [ eps_MC(1) * eps_MC(2) * eps_dR(dR) ]
//   C = ---------------------------------------------------------------------  = 1 ?
//                            Sum_{all pairs}  w_MC
//
// binned in (pair pT, pair eta).
//
// WHICH SINGLE-MUON EFFICIENCY IS APPLIED -- eps_MC (user, 2026-08-18; doc D4). The test is
// SELF-CONTAINED: every ingredient of the weight comes from the same MC sample, so the residual is
// the dR correction, its fit and the cell lookup ALONE. Round 1 applied the DATA tag-and-probe
// eps^nc -- the mixed configuration the cross-section uses -- and measured 1.270; R1 established
// that the whole offset is <r_1 r_2>, the MC/data single-muon over-efficiency, and not the dR
// correction. On an MC sample that configuration cannot close at 1 BY CONSTRUCTION, and it
// confounds the two effects, which is why the applied eps is now the MC one.
//
// THE eps^nc_data DIAGNOSTIC (not a plotted series; the ROLES ARE SWAPPED relative to round 1).
// The same numerator is booked a second time with eps^nc_data in place of eps_MC, so the two
// together still SEPARATE the two things a single closure number confounds:
//     closure(eps_MC)                       -> does the dR correction + its fit close?  [PLOTTED]
//     closure(eps_data) / closure(eps_MC)   -> <r_1 * r_2>, r_j = eps_MC(leg j)/eps_data(leg j),
//                                              weighted by w/(eps_MC1 eps_MC2 eps_dR): the known
//                                              MC/data single-muon over-efficiency
//                                              (mc_trigger_efficiency.md R3/R8)
// It is the mean of the PRODUCT of the two legs' ratios, NOT <r^2>: reading a per-leg value as
// sqrt(<r_1 r_2>) is only valid where both legs sample the same q*eta regime. For an
// OPPOSITE-SIGN pair the two legs sit in MIRRORED q*eta bins (q*eta_1 ~ -q*eta_2), and the
// forward-negative MC turn-on is anomalous while its mirror is not (R8/R10/R14) -- so the
// square-root reading holds in the barrel and NOT in the endcap panels.
// Without it a reader of the figure cannot tell a broken dR correction from the MC trigger
// simulation being more efficient than the detector. Both numerators are written to the output
// file and printed per pair-eta bin; the FIGURE carries the eps_MC series only.
//
// SCOPE: pp / 2mu4 / OPPOSITE SIGN only (user). Pb+Pb needs the mu4 UNION weight and its Step-4
// single-leg correction, and its full overlay production is still in flight. Same sign is excluded
// because its no-plateau-correction fits fail in many cells and the analysis is opposite-sign.
//
// TWO SAMPLE VERSIONS, filled in ONE event loop:
//   "all_os"  every opposite-sign pair passing the MC trigger-efficiency pair selection
//   "signal"  the same, plus the DATA-LIKE single-b RECO signal cuts
//
// TWO eps_dR CELL-GROUPING APPROACHES, one per RUN (the `plateau_mode` argument; user
// 2026-08-24, docs/tracking/mc_trigeff_dr_binning_approaches.md; reduced from four to two
// 2026-10-15 when the approaches merging the last two pair-pT bins were removed). They differ ONLY
// in how the (pair pT, pair eta) plane is partitioned before the Step-3 fit:
//   "nocorr"       filled pair-pT axis x 3 sign-independent |eta^pair| bins -- the default
//                  (until 2026-10-15 called "nocorr_etamerge")
//   "nocorr_9eta"  filled pair-pT axis x 9 pair-eta bins -- the un-folded reference
//                  (until 2026-10-15 called "nocorr")
//
// THE DELIVERED CORRECTION IS THE SAME CASCADE IN BOTH: expo fit -> polyu fit where the
// exponential is rejected -> the `interp` interpolation where both are -> the raw measured bins
// where every tier is (Utilities/DrCorrectionCascadeEvaluator.h). That is what makes the two
// comparable: what differs between the figures is the CELL GROUPING, not the cascade. The
// 9-eta reference ADDITIONALLY books the two parametric forms as separate series, whose
// figures go to their own subdirectory -- they answer how much the two forms disagree cell by
// cell (mc_trigger_efficiency.md R26, OPEN), which the single delivered series cannot show.
//
// THE HISTOGRAM AXES ARE THE pp24 CROSS-SECTION's, NOT THE CORRECTION's (user 2026-08-24; doc D8,
// superseding mc_trig_eff_closure.md D2): ParamsSet::pT_bins_150 (16 log bins, 9-150 GeV) x the 9
// CommonEffcyConfig::pair_eta_proj_ranges_coarse_incl_gap panels, IN EVERY APPROACH. The point of
// the comparison is which approach corrects the cross-section most accurately, so both must be
// read out in the cross-section's own cells; figures on different x-axes could not be
// compared. The correction is still looked up PER PAIR in its own cell grid, so no physics moves
// with the presentation binning.
//
// ERRORS. The numerator is a re-weighted SUBSET of the denominator, so the closure ratio needs the
// CONDITIONAL (binomial-correct) error, not TH1::Divide's independent propagation (which is too
// long by ~sqrt((1+eps)/(1-eps)) -- mc_trigger_efficiency.md R12). With a_i = w_i/p_i, p_i =
// eps1*eps2*eps_dR the PREDICTED per-pair trigger probability and pi_i the TRUE one,
//     Var(N) = Sum_all a^2 pi (1 - pi)  ->  estimated from the FIRED pairs as Sum_fired a^2 (1-pi)
// and pi_i is estimated to first order as R*p_i (R = the bin's closure ratio), giving
//     Var = A - R*B ,  A = Sum_fired a^2 ,  B = Sum_fired a^2 p ,  sigma_C = sqrt(Var)/D.
// A and B are booked HERE; the division and the R factor are applied at the plot stage by
// SetConditionalRatioErrors (dr_correction_ratio.h -- the repo's ONE implementation, which also
// carries the k=n boundary fallback). R is close to 1 INCLUSIVELY in the applied (eps_MC)
// configuration -- 0.994 -- but that is not the relevant scale: PER CELL it spans 0.52 to 1.38, so
// dropping the factor (Var = A - B) still shifts the variance by (R-1)*B, OVERSTATING sigma where
// R > 1 (up to 1.11x measured) and UNDERSTATING it where R < 1 (up to 2.98x) -- the second
// direction being the dangerous one, and common in the statistics-poor high-pair-pT cells.
// (In the round-1 data-eps configuration, where R was 1.27 inclusively, the same numbers were
// 1.32x and 2.46x.)
//
// PROVENANCE: reads the ntuple-processing output (`*_mc_trig*.root`) ONLY, never raw NTUPs, and
// builds its selection from Utilities/MCTrigEffPairSelection.h so it cannot drift from the sample
// the dR correction was measured on.
//
// Usage (from Analysis/RDFBasedHistFilling/):
//   root -l -b -q 'FillMCTrigEffClosure.cxx+("pp_full", true)'                       // Tight, nocorr (3 |eta| bins)
//   root -l -b -q 'FillMCTrigEffClosure.cxx+("pp_full", false)'                      // Medium
//   root -l -b -q 'FillMCTrigEffClosure.cxx+("pp_full", true, "nocorr_9eta")'
//   MCTRIGEFF_PAIRPT_4BIN=1 root -l -b -q 'FillMCTrigEffClosure.cxx+("pp_full", true)'
//
// Output: <sample dir>/mc_trig_eff_closure_<label><wp><ptbin><mode>.root
// =============================================================================

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <functional>
#include <iostream>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include <TFile.h>
#include <TH2D.h>
#include <TNamed.h>
#include <TSystem.h>
#include <ROOT/RDataFrame.hxx>

using namespace std;

#include "../MuonObjectsParamsAndHelpers/ParamsSet.h"
#include "../Utilities/SingleMuEffEvaluator.h"
#include "../Utilities/MCTrigEffPairPtBinning.h"
#include "../Utilities/MCTrigEffPairSelection.h"
#include "../plotting_codes/trig_effcy/mc_based/dr_correction_apply.h"
#include "../Utilities/DrCorrectionCascadeEvaluator.h"
#include "../Utilities/PairTrigEffEvaluator.h"
#include "../Utilities/PairTrigEffCrossxEvaluator.h"
#include "../Utilities/Mu4EffLowPtStitch.h"
#include "CommonEffcyConfig.h"

namespace MCTrigEffClosure {

// THE DELIVERED SERIES, in every approach: the cross-method cascade
// expo -> polyu_fixedRp -> interp -> raw bins (Utilities/DrCorrectionCascadeEvaluator.h;
// docs/tracking/mc_trigeff_dr_binning_approaches.md PP-3). It is NOT a fit form -- naming it after
// one would misdescribe the cells routed to another -- so it is named for what it is.
const char* kCascadeKey = "cascade";
// THE pp24 CROSS-SECTION's OWN per-pair trigger weight (PairTrigEffCrossxEvaluator, the hybrid of
// pp24_trig_eff_hybrid_application.md), fed eps_MC for the single-muon inputs (closure D4: the test
// is self-contained) -> region A eps_MC1 eps_MC2 eps_dR^crossx, region B eps^pair_MC x (eps_MC/eps_MC)^2
// = eps^pair_MC. Booked in the crossx plateau mode and (2026-11-12, D47) in the nocorr_9eta study with ITS region-A
// grouping (PairTrigEffCrossxEvaluator dr_mode), and
// on the signal version (eps^pair is a signal-window quantity, kPairEffVersion).
// pair_eta_w_shape_reco_eff_closure.md, user 2026-10-15.
const char* kCrossxHybridKey = "crossx_hybrid";

// The two PARAMETRIC forms, booked as SEPARATE series in the 9-eta `nocorr_9eta` approach ONLY
// (user, 2026-08-24). They answer a different question from the cascade: how much the two forms
// disagree cell by cell (mc_trigger_efficiency.md R26, OPEN). Their figures go to their own
// subdirectory so they cannot be mistaken for the delivered correction.
const std::vector<std::string> kSeparateFormMethods = {"expo", "polyu_fixedRp"};

// Which approaches get the separate-form series. Only the 9-eta reference: in the folded
// approach the point of the figure is the delivered correction, not a form comparison.
inline bool WantsSeparateFormSeries(const std::string& plateau_mode) {
    return plateau_mode == "nocorr_9eta";   // the un-folded 9-bin reference (called "nocorr" until 2026-10-15)
}

// Sample versions. "signal" is a strict SUBSET of "all_os".
const std::vector<std::string> kVersions = {"all_os", "signal"};

// The dR-correction series: the closure sample is opposite sign, so the correction that belongs on
// it is the opposite-sign one (doc D1). The token is the repo's (mc_trigger_efficiency.md
// DrCorrSignText): "os" = opposite sign = muon_pair_tree_sign2.
// The SIGN SERIES is a run argument since 2026-12-03 (pp24_dr_fit_plateau_reach_highpt.md: same-sign pairs get their own
// dR fits): "os" = muon_pair_tree_sign2 (default, unchanged output name), "ss" = muon_pair_tree_sign1 (output "_ss").
// The version keys ("all_os", "signal") are kept for both, so the plotters read either file; in an "ss" file "all_os"
// means ALL SAME-SIGN pairs.
inline const char* PairTreeOfSign(const std::string& s)
{
    if (s == "os") return "muon_pair_tree_sign2";
    if (s == "ss") return "muon_pair_tree_sign1";
    throw std::invalid_argument("FillMCTrigEffClosure: sign must be \"os\" or \"ss\", got '" + s + "'");
}

// The PLATEAU MODE is an ARGUMENT -- the closure is produced for EACH of the two
// no-plateau-correction approaches, one run and one output file each. It is passed EXPLICITLY
// to every evaluator and into the provenance stamp: `DrCorrectionEvaluator::Load` takes the mode
// as a REQUIRED argument, so relying on that default while the stamp spells a token out would
// make the stamp lie the moment the default moved.
const char* kDefaultPlateauMode = "nocorr";   // the 3-|eta| fold (macro default argument only; the crossx applies nocorr_9eta since D50)

// ONE corrected numerator of the figure: which eps_dR it applies, and how to report it. The two
// variants differ ONLY in how this list is built (one entry per fit form, or one cascade entry),
// so nothing downstream -- the RDF columns, the booking, the printouts -- has to know which
// variant is running.
struct SeriesEval {
    std::string key;                                    // histogram + RDF column token
    std::function<double(double, double, double)> eval;  // (dR, pair pT, pair eta) -> eps_dR
    std::function<void()> print_stats;
    const TH2D* grid = nullptr;                          // the cell axes this eps_dR is defined on
    std::string provenance;
};

// ---- THE SINGLE-VALUE PAIR EFFICIENCY SERIES (docs/tracking/mc_trigeff_single_value_pair_eff.md)
// The ALTERNATIVE procedure: one measured number per (pair pT, |eta^pair|, sign) cell inside a
// mass window replaces the dR correction, and replaces the
// per-pair weight outright. It carries NO dR dependence, so it is NOT a SeriesEval and is
// deliberately kept in its own list rather than overloaded onto one: SeriesEval's cell grid is
// checked against the dR correction's, and this object lives on a different (folded |eta|) grid.
struct PairSeriesEval {
    std::string key;                     // histogram + RDF column token
    std::string window;                  // mass-window token: which cells were measured
    std::string mode;                    // cell mode: "nomerge" / "ptmerge"
    std::string cov;                     // coverage token = window + the mode's suffix
    PairTrigEffEvaluator* ev = nullptr;
    std::string provenance;
};

// WHICH (mass window, cell mode) COMBINATIONS ARE BUILT. Both windows on the canonical cells, and
// the pair-pT-merged variant for the SIGNAL window only -- the merge is the alternative the user
// asked for in the signal window, and a merged `wide` series would answer no question the two
// existing ones do not (the mass-window comparison is made on the canonical cells).
const std::vector<std::pair<std::string, std::string>> kPairCells = {
    {"sig",  "nomerge"},
    {"wide", "nomerge"},
    {"sig",  "ptmerge"},
};

// BOOKED FOR THE `signal` VERSION ONLY, and that is a physics statement, not an economy: the mass
// window is part of the single-value efficiency's DEFINITION, so applying it to the all-opposite-
// sign sample would correct pairs of one mass mixture with a number measured on another. The
// dR-correction series carry no such restriction and are booked for both versions as before.
const char* kPairEffVersion = "signal";

// DATA tag-and-probe reference for pp: the DEFAULT-form fit file (Mu4FineQEta::PPDataFitFile, the one the
// crossx reads; doc D34). {WP} is "" (Tight) or "_medium_wp": the data reference MUST be at the same working
// point as the MC (mc_trigger_efficiency.md §3.0(d)).
const std::string kDataPPFitTmpl = Mu4FineQEta::PPDataFitFile("{WP}");

std::string SubstWP(std::string s, const std::string& wp_suf)
{
    const std::string tok = "{WP}";
    const size_t p = s.find(tok);
    if (p == std::string::npos) throw std::runtime_error("SubstWP: no {WP} in " + s);
    return s.replace(p, tok.size(), wp_suf);
}

// Contiguous (lo,hi) ranges -> bin edges (same helper as FillMCTrigEffHists.cxx).
inline std::vector<double> RangesToEdges(const QEtaBinning& ranges)
{
    std::vector<double> e;
    for (size_t i = 0; i < ranges.size(); ++i) {
        if (i == 0) e.push_back(ranges[i].first);
        else if (std::fabs(ranges[i].first - ranges[i - 1].second) > 1e-6)
            throw std::runtime_error("RangesToEdges: non-contiguous ranges");
        e.push_back(ranges[i].second);
    }
    return e;
}

}  // namespace MCTrigEffClosure

// =============================================================================
void FillMCTrigEffClosure(const std::string& sample = "pp_full", bool use_tight_wp = true,
                          const std::string& plateau_mode = MCTrigEffClosure::kDefaultPlateauMode,
                          const std::string& sign = "os")
{
    using namespace MCTrigEffClosure;
    const char* kPairTree   = PairTreeOfSign(sign);   // validates `sign`
    const char* kSignSeries = sign.c_str();

    // Only the two NO-PLATEAU-CORRECTION modes have the free baseline C the applied form
    // eps_dR = f(dR) is defined in terms of; DrCorrectionEvaluator refuses the others anyway,
    // but failing here says so before any file is opened.
    if (!DrCorrModeNoPlateau(plateau_mode))
        throw std::invalid_argument("FillMCTrigEffClosure: plateau mode '" + plateau_mode +
                                    "' has no free baseline C -- use 'nocorr' or "
                                    "'nocorr_9eta'.");

    // ---------------------------------------------------------------- configuration
    // Sample identity comes from the SAME table the whole dR-correction chain reads, so the
    // closure cannot end up pairing one sample's tree with another sample's fits.
    const DrCorrSample cfg = GetDrCorrSample(sample, use_tight_wp);
    if (cfg.key != "pp" && cfg.key != "pp_full")
        throw std::invalid_argument(
            "FillMCTrigEffClosure: pp only. The Pb+Pb weight is the mu4 UNION "
            "eps_dR^single*(eps1+eps2) - eps1*eps2*eps_dR^cross, not the 2mu4 product this macro "
            "closes, and the full HIJING overlay production is not available (doc Scope).");

    const std::string wp_suf  = DrCorrWpSuffix(use_tight_wp);
    const std::string wp_col  = use_tight_wp ? "pass_tight" : "pass_medium";
    const std::string wp_text = use_tight_wp ? "Tight" : "Medium";

    // The pair file is not in DrCorrSample (that table serves the fit chain), so it is built here
    // from the same directory + the ntuple-processing naming.
    const std::string pair_file = cfg.sample_dir
        + "muon_pairs_pythia_fullsim_pp24_no_data_resonance_cuts_mc_trig"
        + (cfg.key == "pp_full" ? "_full" : "") + ".root";

    std::cout << "\n================ FillMCTrigEffClosure: " << sample << " / " << wp_text
              << " muons / " << (sign == "ss" ? "same sign" : "opposite sign") << " / eps_dR mode '" << plateau_mode
              << "' ================\n"
              << "  pair file : " << pair_file << "\n"
              << "  pair pT   : " << MCTrigEffPairPt::Describe() << std::endl;

    // ------------------------------------------------------- binnings (never retyped; doc D8)
    // THE HISTOGRAM AXES ARE THE pp24 CROSS-SECTION's, NOT THE CORRECTION's (user, 2026-08-24;
    // docs/tracking/mc_trigeff_dr_binning_approaches.md PP-1 / D8, superseding
    // mc_trig_eff_closure.md D2):
    //   pair pT  = ParamsSet::pT_bins_150  -- 16 log bins, 9 -> 150 GeV, the crossx "9-150 GeV"
    //              version (h2d_crossx_pair_pt_pair_eta_binned_w_signal_cuts -- the unsuffixed DEFAULT family,
    //              on ParamsSet::pT_bins_150 = 16 log bins 9->150 since 2026-09-08; the former
    //              _pt_150 name now denotes the 9->120 alternative -- in
    //              RDFBasedHistFillingPP.cxx)
    //   pair eta = the 9 CommonEffcyConfig::pair_eta_proj_ranges_coarse_incl_gap panels, the same
    //              ranges SingleBCrossxPlotterBase::DrawPairPtByEta slices the cross-section in
    // This is INDEPENDENT of how many cells the correction is fitted in, and deliberately so: approaches
    // drawn on different x-axes could not be compared, and none of them would be
    // on the axis the decision is about. The correction is looked up PER PAIR in its own cell grid
    // (below), so nothing about the physics changes when the presentation binning does.
    ParamsSet pms;
    static const CommonEffcyConfig ecfg{};
    const std::vector<double> pt_edges  = pms.pT_bins_150;
    const std::vector<double> eta_edges = RangesToEdges(ecfg.pair_eta_proj_ranges_coarse_incl_gap);

    // THE CORRECTION's OWN CELL GRID -- what the sample has to be restricted to, because outside it
    // no correction exists. Built with the SAME grouping helpers the fit stage used, so it cannot
    // describe a different grouping from the one that was fitted.
    std::vector<double> cell_pt_edges = MCTrigEffPairPt::Edges(pms);
    // FOLD-AWARE COVERAGE CHECK (2026-09-03, docs/tracking/mc_trigeff_dr_binning_approaches.md
    // D11). MakeDrEtaGroups(..., true).edges is the |eta| axis 0 -> eta_max (sign-independent
    // fold), not the signed -eta_max -> eta_max axis the presentation binning uses -- comparing
    // the two directly would throw for a merge-eta mode even when the cells fully cover the
    // presentation region. Fixed by comparing in |eta| space for a folded mode: the presentation
    // axis is symmetric about 0 (RangesToEdges of pair_eta_proj_ranges_coarse_incl_gap, checked
    // just below), so its |eta| extent is [0, eta_edges.back()] regardless of sign.
    const bool eta_folded = DrCorrModeMergeEta(plateau_mode);
    std::vector<double> cell_eta_edges = eta_edges;
    if (eta_folded) {
        TAxis tmp((int)cell_eta_edges.size() - 1, cell_eta_edges.data());
        cell_eta_edges = MakeDrEtaGroups(&tmp, true).edges;
    }
    const double pt_lo  = cell_pt_edges.front(),  pt_hi  = cell_pt_edges.back();
    const double eta_lo = cell_eta_edges.front(), eta_hi = cell_eta_edges.back();

    if (eta_folded && std::fabs(eta_edges.front() + eta_edges.back()) > 1e-6)
        throw std::runtime_error("FillMCTrigEffClosure: the crossx presentation pair-eta axis is "
            "not symmetric about 0 -- the |eta| fold's coverage check is not well defined for it.");
    const double eta_lo_ref = eta_folded ? 0.0 : eta_edges.front();
    const double eta_hi_ref = eta_edges.back();   // already the max |eta| either way (symmetric)

    // The presentation axis and the correction cells must COVER THE SAME REGION, or the closure
    // would either include pairs the correction does not reach or exclude pairs the cross-section
    // does. Both are 9 -> 150 GeV and -2.4 -> 2.4 (or, folded, 0 -> 2.4) today; this is the guard
    // that says so if either ever moves (.claude/CLAUDE.md Binnings: a mismatch here is silent --
    // every histogram fills).
    if (std::fabs(pt_edges.front() - pt_lo)     > 1e-6 ||
        std::fabs(pt_edges.back()  - pt_hi)     > 1e-6 ||
        std::fabs(eta_lo_ref       - eta_lo)    > 1e-6 ||
        std::fabs(eta_hi_ref       - eta_hi)    > 1e-6)
        throw std::runtime_error(Form("FillMCTrigEffClosure: the crossx presentation axis covers "
            "pair pT [%g, %g] x pair eta [%g, %g] but the correction cells cover [%g, %g] x "
            "[%g, %g] -- the closure would be filled outside the region the correction defines.",
            pt_edges.front(), pt_edges.back(), eta_lo_ref, eta_hi_ref,
            pt_lo, pt_hi, eta_lo, eta_hi));
    std::cout << "  plot axes : pair pT = ParamsSet::pT_bins_150 (" << pt_edges.size() - 1
              << " log bins, " << pt_lo << "-" << pt_hi << " GeV) x " << eta_edges.size() - 1
              << " pair-eta panels  [the pp24 CROSSX binning, doc D8]\n"
              << "  eps_dR cells : " << cell_pt_edges.size() - 1 << " pair pT x "
              << cell_eta_edges.size() - 1 << " pair eta" << std::endl;

    // ---------------------------------------------------------------- efficiency lookups
    // Heap: the lambdas below are captured by LAZY RDF nodes and must outlive the booking scope.
    // TRUTH binning space (MCTrigEffBinningSpace.h): the data diagnostic does NOT exist there --
    // data has no truth to evaluate eps^nc at -- so it is neither loaded nor booked.
    const bool truth_bin = MCTrigEffBinning::IsTruth();
    std::cout << "  binning   : " << MCTrigEffBinning::Describe() << std::endl;
    // mu4 eps form (mu4_low_pt_interp_dr_fine_pt.md §2): the pp24 low-pT stitch in the reco
    // space; the truth-binned chain keeps the fit (out of that doc's scope).
    const bool mu4_stitch = !truth_bin;
    SingleMuEffEvaluator* eps_data = nullptr;
    if (!truth_bin) {
        eps_data = new SingleMuEffEvaluator();
        eps_data->Load(SingleMuEffEvaluator::Src::kDataTagAndProbe,
                       SubstWP(kDataPPFitTmpl, wp_suf), mu4_stitch, "");   // pp: no centrality token
    }
    // eps_MC -- the APPLIED efficiency since round 2 (doc D4); eps^nc_data above is the
    // DIAGNOSTIC numerator. SAME struct for both, hence the same clamp/cap/floor guards -- a guard
    // difference between the two would show up in their ratio as if it were physics.
    auto* eps_mc = new SingleMuEffEvaluator();
    eps_mc->Load(SingleMuEffEvaluator::Src::kMCDirect, DrCorrSinglesFitFile(cfg, use_tight_wp), mu4_stitch);
    // The applied eps_MC must be the one the Step-3 numerator was inverse-weighted with, or the
    // closure tests a dR correction against a different single-muon efficiency than it was
    // derived for. The Step-3 file carries the form (absent = fit only, every product before
    // 2026-10-31).
    // The opt-in signal-leg spectra (below) apply no efficiency at all, so they do not need this guard.
    const char* leg_env = gSystem->Getenv("MCTRIGEFF_CLOSURE_LEG_SPECTRA");
    const bool leg_spectra = leg_env && std::string(leg_env) == "1";
    if (!leg_spectra) {
        const std::string s3 = DrCorrHistFile(cfg, use_tight_wp, MCTrigEffPairPt::FileSuffix() + "_step3");
        std::unique_ptr<TFile> f3(TFile::Open(s3.c_str(), "READ"));
        if (!f3 || f3->IsZombie())
            throw std::runtime_error("FillMCTrigEffClosure: cannot open the Step-3 histograms " + s3);
        auto* tn = dynamic_cast<TNamed*>(f3->Get(Mu4Stitch::FormKey()));
        const std::string s3_form = tn ? tn->GetTitle() : Mu4Stitch::ReadForm(nullptr);
        const std::string ap_form = eps_mc->Token();
        if (s3_form != ap_form)
            throw std::runtime_error("FillMCTrigEffClosure: the Step-3 dR inputs " + s3 + " were "
                "inverse-weighted with mu4 eps form '" + s3_form + "' but this closure applies '"
                + ap_form + "' -- refill Step 3 with the same form");
        std::cout << "  mu4 eps form: " << ap_form << " (matches " << s3 << ")" << std::endl;
        // the forward MC exclusion (D28): the closure population must be the one the dR correction was measured on
        const std::string s3_ex = Mu4FineQEta::ReadExclusion(f3.get()), ap_ex = Mu4FineQEta::ExclusionToken(eps_mc->fine_q_eta);
        if (s3_ex != ap_ex)
            throw std::runtime_error("FillMCTrigEffClosure: the Step-3 dR inputs " + s3 + " were measured with forward MC exclusion '"
                                     + s3_ex + "' but this closure selects '" + ap_ex + "' -- refill Step 3");
    }

    // ---- eps_dR: one SeriesEval per corrected numerator (doc §3.2) --------------------------
    // "nocorr_9eta"  -> the cascade PLUS one entry per parametric fit form, drawn as separate series.
    // "nocorr"       -> ONE entry, the cross-section's own expo->polyu->raw cascade.
    // The cell-grid guard is applied to whichever h_fit_ok each entry was built on, so neither
    // variant can end up correcting a pair with another cell's curve while every histogram still
    // fills (.claude/CLAUDE.md §Binnings).
    std::vector<std::string> dr_fit_files;   // every dR fit file a series applies (token check below)
    auto stamp = [](const std::string& f) {
        Long_t id = 0, sz = 0, fl = 0, mt = 0;
        if (gSystem->GetPathInfo(f.c_str(), &id, &sz, &fl, &mt) != 0)
            return std::string(Form("%s (MISSING)", f.c_str()));
        return std::string(Form("%s (mtime %ld, %ld B)", f.c_str(), mt, sz));
    };

    std::vector<SeriesEval> series;
    {
        // THE DELIVERED SERIES -- the same cross-method cascade in every approach (doc PP-3), so
        // the comparison between the two measures the CELL GROUPING and not the cascade. Built by
        // the shared DrCorrectionCascadeEvaluator rather than a copy of its routing logic: a second
        // implementation could drift silently, since every histogram would still fill (the lesson
        // doc D3b records for the pair selection).
        auto* e = new DrCorrectionCascadeEvaluator();
        e->Load(cfg, use_tight_wp, kSignSeries, plateau_mode);
        series.push_back({kCascadeKey,
                          [e](double dr, double ppt, double peta) { return e->Eval(dr, ppt, peta); },
                          [e]() { e->PrintStats(); },
                          e->Grid(),
                          std::string(" | ") + kCascadeKey + ": " + e->Describe() + "; "
                          + [&] {
                              std::string t;
                              for (const auto& m : e->methods) {
                                  dr_fit_files.push_back(DrCorrFitFile(cfg, use_tight_wp, 3, m, kSignSeries, plateau_mode));
                                  t += stamp(dr_fit_files.back()) + "; ";
                              }
                              return t;
                          }()});
    }
    // The 9-eta reference additionally carries the two PARAMETRIC FORMS as separate series
    // (doc PP-4): where they disagree is a direct read-out of the OPEN R26, which the single
    // cascade series cannot show.
    if (WantsSeparateFormSeries(plateau_mode)) {
        for (const auto& m : kSeparateFormMethods) {
            auto* e = new DrCorrectionEvaluator();
            e->Load(cfg, use_tight_wp, m, kSignSeries, plateau_mode);
            dr_fit_files.push_back(DrCorrFitFile(cfg, use_tight_wp, 3, m, kSignSeries, plateau_mode));
            series.push_back({m,
                              [e](double dr, double ppt, double peta) { return e->Eval(dr, ppt, peta); },
                              [e]() { e->PrintStats(); },
                              e->h_fit_ok.get(),
                              Form(" | %s: %s; cells with a curve %d, RAW-BIN PLACEHOLDER %d, "
                                   "no correction %d (of the rejected, %d had fit_ok=1 but an "
                                   "unusable baseline C)",
                                   m.c_str(),
                                   stamp(DrCorrFitFile(cfg, use_tight_wp, 3, m, kSignSeries,
                                                       plateau_mode)).c_str(),
                                   e->n_cells_fitted, e->n_cells_raw, e->n_cells_dead,
                                   e->n_cells_bad_C)});
        }
    }

    // The dR fits APPLIED here must come from a Step 3 with the same mu4 eps form and the same forward MC
    // exclusion (D28) as this closure; fit_dr_corrections copies both tokens from its Step-3 input.
    for (const auto& path : leg_spectra ? std::vector<std::string>{} : dr_fit_files) {   // leg spectra apply no efficiency
        std::unique_ptr<TFile> ff(TFile::Open(path.c_str(), "READ"));
        if (!ff || ff->IsZombie()) throw std::runtime_error("FillMCTrigEffClosure: cannot open dR fit file " + path);
        const std::string fx = Mu4FineQEta::ReadExclusion(ff.get()), ax = Mu4FineQEta::ExclusionToken(eps_mc->fine_q_eta);
        const std::string fm = Mu4Stitch::ReadForm(ff.get()), am = eps_mc->Token();
        if (fx != ax || fm != am)
            throw std::runtime_error("FillMCTrigEffClosure: dR fit file " + path + " has forward MC exclusion '" + fx + "', mu4 eps form '"
                                     + fm + "' but this closure uses '" + ax + "', '" + am + "' -- refit the dR corrections");
    }
    // Every series must be defined on THE CORRECTION's cell grid -- not on the presentation axis,
    // which is the cross-section's and deliberately finer (doc D8). A series whose fit file
    // describes another grid would correct a pair with another cell's curve while every histogram
    // still fills (.claude/CLAUDE.md Binnings).
    for (const auto& S : series) {
        const TH2D* g = S.grid;
        if (g->GetNbinsX() != (int)cell_pt_edges.size() - 1 ||
            g->GetNbinsY() != (int)cell_eta_edges.size() - 1)
            throw std::runtime_error("FillMCTrigEffClosure: the " + S.key + " fit file has " +
                std::to_string(g->GetNbinsX()) + "x" + std::to_string(g->GetNbinsY()) +
                " cells but plateau mode '" + plateau_mode + "' groups the canonical binning into "
                + std::to_string(cell_pt_edges.size() - 1) + "x"
                + std::to_string(cell_eta_edges.size() - 1) +
                " -- 4-bin/8-bin mismatch (MCTRIGEFF_PAIRPT_4BIN), or the wrong plateau mode?");
        for (size_t i = 0; i < cell_pt_edges.size(); ++i)
            if (std::fabs(g->GetXaxis()->GetBinLowEdge(i + 1) - cell_pt_edges[i]) > 1e-6)
                throw std::runtime_error("FillMCTrigEffClosure: pair-pT cell edges differ between "
                                         "the " + S.key + " fit file and ParamsSet (mode '"
                                         + plateau_mode + "') -- stale fit file?");
        for (size_t i = 0; i < cell_eta_edges.size(); ++i)
            if (std::fabs(g->GetYaxis()->GetBinLowEdge(i + 1) - cell_eta_edges[i]) > 1e-6)
                throw std::runtime_error("FillMCTrigEffClosure: pair-eta cell edges differ between "
                                         "the " + S.key + " fit file and CommonEffcyConfig (mode '"
                                         + plateau_mode + "') -- stale fit file?");
    }

    // ---- the single-value pair-efficiency series ------------------------------------------------
    // One per (mass window, cell mode). Their own canonical-binning guard runs inside
    // PairTrigEffEvaluator::Load, against ParamsSet::pair_pt_coarse_bins and the live |eta| fold,
    // so a stale file throws there rather than being silently read as today's cells.
    const std::string pair_eff_file = PairTrigEff::FileName(cfg.sample_dir, cfg.mc_label, wp_suf);
    // THE RAW eps^pair ONLY (user, 2026-09-08). The MC closure is an MC-only test, so the applied
    // weight must be the measured number itself. The data/MC difference is a DATA-application
    // question -- the plan is to correct eps^pair by the product of the two single-muon data/MC
    // scale factors, still under discussion -- and it cannot and must not enter here: any such
    // factor cancels identically in an MC closure, so including it would only obscure what the
    // test measures. (The earlier `paireffK_*` series, which re-factorized the weight as
    // eps(1) eps(2) K, is withdrawn for the same reason; K itself is still written to
    // pair_trig_eff_*.root as a DIAGNOSTIC of how much of the pair inefficiency is single-muon
    // turn-on rather than close-by correlation.)
    std::vector<PairSeriesEval> pair_series;
    if (!kPairCells.empty() && !leg_spectra) {   // same forward MC exclusion (D28) as this closure's population
        std::unique_ptr<TFile> fp(TFile::Open(pair_eff_file.c_str(), "READ"));
        if (!fp || fp->IsZombie()) throw std::runtime_error("FillMCTrigEffClosure: cannot open " + pair_eff_file);
        const std::string pe_ex = Mu4FineQEta::ReadExclusion(fp.get()), ap_ex = Mu4FineQEta::ExclusionToken(eps_mc->fine_q_eta);
        if (pe_ex != ap_ex)
            throw std::runtime_error("FillMCTrigEffClosure: " + pair_eff_file + " was measured with forward MC exclusion '" + pe_ex
                                     + "' but this closure selects '" + ap_ex + "' -- refill the single-value pair efficiency");
    }
    for (const auto& WM : kPairCells) {
        const std::string suf = PairTrigEff::Mode(WM.second).suffix;
        const std::string key = "paireff_" + WM.first + suf;
        auto* pe = new PairTrigEffEvaluator();
        pe->Load(pair_eff_file, kSignSeries, WM.first, PairTrigEffEvaluator::ApplyForm::kPure,
                 WM.second);
        pair_series.push_back({key, WM.first, WM.second, WM.first + suf, pe,
                               " | " + key + ": " + pe->Describe() + "; " + stamp(pair_eff_file)});
    }

    // ---------------------------------------------------------------- the pair sample
    ROOT::RDataFrame df(kPairTree, pair_file);
    // PAIR-level WP flag: pair_pass_X = m1.pass_X && m2.pass_X && ip_pair_ok, i.e. both per-muon
    // nominal-muon flags PLUS the pp SAME-VERTEX pair requirement. Checked here, BEFORE the event
    // loop (ROOT swallows exceptions thrown inside one and still exits 0).
    const std::string pair_wp_col = MCTrigEffPairSel::PairWpBranch(use_tight_wp);
    MCTrigEffPairSel::RequirePairWpColumn(df.GetColumnNames(), pair_wp_col,
                                          pair_file + ":" + kPairTree);
    ROOT::RDF::RNode d = df;
    d = d.Alias("pair_wp", pair_wp_col)
         .Alias("m1_pt", "m1.pt").Alias("m1_eta", "m1.eta").Alias("m1_charge", "m1.charge")
         .Alias("m1_wp", "m1." + wp_col)
         .Alias("m1_truth_pt", "m1.truth_pt").Alias("m1_truth_eta", "m1.truth_eta")
         .Alias("m2_pt", "m2.pt").Alias("m2_eta", "m2.eta").Alias("m2_charge", "m2.charge")
         .Alias("m2_wp", "m2." + wp_col)
         .Alias("m2_truth_pt", "m2.truth_pt").Alias("m2_truth_eta", "m2.truth_eta");
    // Binning-space columns: every efficiency lookup and every histogram axis below reads b_* /
    // b1_* / b2_*; the selections (base selection, signal cuts) stay reco.
    d = MCTrigEffBinning::DefinePairColumns(d);

    // EXACTLY the sample the dR correction was measured on (doc §3.1 / D3).
    // forward exclusion follows the q*eta binning of eps_MC (the singles the dR fit used; doc D28)
    const std::string base_sel = MCTrigEffPairSel::Step3PairSelection(true, eps_mc->fine_q_eta);
    d = d.Filter(base_sel, "MC trigger-efficiency pair selection");

    // Outside the cell grid no correction exists, so those pairs cannot be part of a closure test
    // of it. The fraction dropped is reported below.
    //
    // The pair-eta bound is NOT redundant with the per-leg |eta| < 2.4: pair eta is the
    // pseudorapidity of the SUM 4-vector, which is not bounded by the two legs' pseudorapidities
    // and used to exceed the axis top edge for a small number of forward collinear pairs
    // (measured: 16 of 1.36 M triggered pairs, when that edge was still 2.4). SINCE 2026-09-07 the
    // pair-level gap cut |eta^pair| < ParamsSet::pair_eta_fiducial_max = 2.2 is already inside
    // base_sel, so this bound is now redundant on the nominal path and the quoted count is
    // historical -- it is kept because it is derived from the CELL GRID, which a folded or
    // otherwise-regrouped mode can narrow further. Without it such pairs sit in the overflow -- excluded
    // from every drawn panel -- while still being counted as "no correction available", which
    // reads like a lookup failure when it is simply a pair outside the measured region.
    // This Filter runs on the SIGNED `pair_eta` branch, so its bounds must be in SIGNED space --
    // eta_lo/eta_hi are the |eta| bounds of the (possibly folded) correction cells and must NOT be
    // used directly here for a folded mode (0/eta_hi would keep only pair_eta >= 0, silently dropping
    // every negative-eta pair). A folded cell grid covers |eta| in [0, eta_hi], i.e. signed
    // pair_eta in [-eta_hi, +eta_hi]; the 9-eta grid is already signed.
    const double eta_filt_lo = eta_folded ? -eta_hi : eta_lo;
    const double eta_filt_hi = eta_hi;   // upper bound is the same in both spaces (eta_hi = eta_max)
    auto d_all_pt = d;                       // kept only to count what the cell window removes
    d = d.Filter(Form("b_pair_pt >= %.10g && b_pair_pt < %.10g && "
                      "b_pair_eta >= %.10g && b_pair_eta < %.10g",
                      pt_lo, pt_hi, eta_filt_lo, eta_filt_hi),
                 "pair pT and pair eta inside the correction cells");

    std::map<std::string, ROOT::RDF::RNode> versions;
    versions.emplace("all_os", d);
    versions.emplace("signal", d.Filter(MCTrigEffPairSel::SingleBSignalCutsReco(),
                                        "data-like single-b signal cuts"));

    // ---------------------------------------------------------------- OPT-IN: signal-leg spectra
    // MCTRIGEFF_CLOSURE_LEG_SPECTRA=1 (mu4_fine_q_eta_no_dr_scale.md D24): the per-LEG (pT, q*eta)
    // spectrum of the closure's SIGNAL denominator -- the same pairs, the same selection, the same MC
    // weight as h_closure_signal_den, no trigger requirement -- one 2D histogram per charge. It is the
    // pT weight w_i of the per-slice single-muon fit-impact metrics (bias b, excess spread r^2). Writes
    // its OWN file (suffix _signal_leg_spectra) and returns: nothing nominal is booked or overwritten.
    if (leg_spectra) {
        const int npt = 760;   // log bins 4 -> 80 GeV (finer than any single-muon fit point), integrated downstream
        std::vector<double> lpt(npt + 1);
        for (int i = 0; i <= npt; ++i) lpt[i] = 4.0 * std::pow(80.0 / 4.0, double(i) / npt);
        const int nqe = 480;   // 0.01 in q*eta over [-2.4, 2.4]: every 0.1 analysis slice is a whole number of bins
        auto sig = versions.at("signal")
                       .Define("qeta1", "float(b1_charge) * b1_eta").Define("qeta2", "float(b2_charge) * b2_eta");
        std::vector<ROOT::RDF::RResultPtr<TH2D>> hs;
        const char* chg[2] = {"muplus", "muminus"};
        for (int ic = 0; ic < 2; ++ic) {
            const int q = ic == 0 ? +1 : -1;
            const std::string nm = std::string("h_signal_leg_pt_vs_q_eta_") + chg[ic];
            ROOT::RDF::TH2DModel m(nm.c_str(), ";p_{T} [GeV];q#upoint#eta", npt, lpt.data(), nqe, -2.4, 2.4);
            // both legs of a pair enter; each leg in its own charge's histogram
            auto n1 = sig.Filter(Form("b1_charge == %d", q)).Histo2D(m, "b1_pt", "qeta1", "weight");
            ROOT::RDF::TH2DModel m2((nm + "_leg2").c_str(), "", npt, lpt.data(), nqe, -2.4, 2.4);
            auto n2 = sig.Filter(Form("b2_charge == %d", q)).Histo2D(m2, "b2_pt", "qeta2", "weight");
            hs.push_back(n1); hs.push_back(n2);
        }
        auto npairs = versions.at("signal").Count();
        const std::string out_ls = DrCorrClosureFile(cfg, use_tight_wp, "_signal_leg_spectra");
        gSystem->mkdir(gSystem->DirName(out_ls.c_str()), kTRUE);
        TFile fls(out_ls.c_str(), "RECREATE");
        if (fls.IsZombie()) throw std::runtime_error("FillMCTrigEffClosure: cannot open " + out_ls);
        for (int ic = 0; ic < 2; ++ic) {
            auto* h = (TH2D*)hs[2 * ic]->Clone(std::string("h_signal_leg_pt_vs_q_eta_").append(chg[ic]).c_str());
            h->Add(hs[2 * ic + 1].GetPtr());
            h->Write();
        }
        TNamed("provenance", Form("per-leg (b_pt, b_charge*b_eta) of the closure SIGNAL denominator: pair tree %s:%s | "
                                  "base selection: %s | pair cells pT [%g,%g) eta [%g,%g) | signal cuts: %s | weight = MC weight | "
                                  "binning space: %s | pairs: %llu",
                                  pair_file.c_str(), kPairTree, base_sel.c_str(), pt_lo, pt_hi, eta_filt_lo, eta_filt_hi,
                                  MCTrigEffPairSel::SingleBSignalCutsReco().c_str(), MCTrigEffBinning::Describe().c_str(),
                                  (unsigned long long)*npairs)).Write();
        MCTrigEffBinning::WriteStamp(&fls);
        fls.Close();
        std::cout << "  [leg spectra] " << *npairs << " signal pairs -> " << out_ls << std::endl;
        return;
    }

    // ---------------------------------------------------------------- the per-pair weight
    // Evaluated ONCE, on the triggered node, before the version split ("signal" is a subset of
    // "all_os", so splitting first would evaluate every efficiency twice).
    ROOT::RDF::RNode dn = d.Filter("pass2mu4", "pair passes 2mu4");
    if (eps_data)
        dn = dn.Define("eps1", [ev = eps_data](float pt, float eta, int q) { return ev->Eval(pt, eta, q); },
                       {"b1_pt", "b1_eta", "b1_charge"})
               .Define("eps2", [ev = eps_data](float pt, float eta, int q) { return ev->Eval(pt, eta, q); },
                       {"b2_pt", "b2_eta", "b2_charge"});
    dn = dn.Define("epsmc1", [ev = eps_mc](float pt, float eta, int q) { return ev->Eval(pt, eta, q); },
                   {"b1_pt", "b1_eta", "b1_charge"})
           .Define("epsmc2", [ev = eps_mc](float pt, float eta, int q) { return ev->Eval(pt, eta, q); },
                   {"b2_pt", "b2_eta", "b2_charge"});
    for (const auto& S : series) {
        const std::string k = S.key;
        dn = dn.Define("edr_" + k,
                       [ev = S.eval](float dr, float ppt, float peta) {
                           return ev(dr, ppt, peta);
                       },
                       {"b_dr", "b_pair_pt", "b_pair_eta"})
               // p = the per-pair trigger probability the correction predicts; w = its inverse,
               // times the MC weight. NOTHING else enters -- no reco efficiency, no acceptance.
               // p is consumed as a Bernoulli probability by the conditional error
               // (B = sum a^2 p). eps_MC <= 1 by construction but eps_dR is only capped at
               // kMaxCorr, so p CAN exceed 1 where the dR correction is large; counted here
               // rather than clamped, because clamping p would silently alter the weight too.
               .Define("p_" + k,  "epsmc1 * epsmc2 * edr_" + k)
               .Define("pgt1_" + k, "p_" + k + " > 1.0 ? 1.0 : 0.0")
               .Define("w_" + k,  "weight / p_" + k)
               .Define("wA_" + k, "w_" + k + " * w_" + k)
               .Define("wB_" + k, "w_" + k + " * w_" + k + " * p_" + k);
        // eps^nc_data DIAGNOSTIC (header comment): identical in every respect except which
        // single-muon efficiency goes into the weight, so the ratio of the two numerators
        // is <r_1 r_2> and nothing else. Reco space only.
        if (eps_data)
            dn = dn.Define("pdata_" + k, "eps1 * eps2 * edr_" + k)
                   .Define("wdata_" + k, "weight / pdata_" + k);
    }
    // The single-value series. `pe_<k>` is the measured cell value or -1 where the cell carries no
    // number (below the delivered pair-pT range, or empty): such a pair gets weight 0 rather than
    // an invented correction, and the coverage-restricted denominator booked below is what lets
    // the plotter tell "not covered" apart from "does not close".
    for (const auto& P : pair_series) {
        const std::string k = P.key;
        dn = dn.Define("pe_" + k,
                       [ev = P.ev](float ppt, float peta) {
                           return ev->Covered(ppt, peta) ? ev->Eval(ppt, peta) : -1.0;
                       },
                       {"b_pair_pt", "b_pair_eta"})
               // p = the per-pair trigger probability THIS procedure predicts; w = its inverse
               // times the MC weight. The measured number REPLACES the whole product -- there is no
               // single-muon efficiency in this weight at all, which is the point of the procedure.
               .Define("p_" + k, "pe_" + k + " > 0 ? pe_" + k + " : 0.0")
               .Define("w_" + k,  "p_" + k + " > 0 ? weight / p_" + k + " : 0.0")
               .Define("wA_" + k, "w_" + k + " * w_" + k)
               .Define("wB_" + k, "w_" + k + " * w_" + k + " * p_" + k)
               // Same invariant, same estimator as the dR series: p is consumed as a Bernoulli
               // probability by the conditional error, so a p > 1 is counted rather than clamped.
               // eps^pair <= 1 by construction, but K can exceed 1 as a fluctuation.
               .Define("pgt1_" + k, "p_" + k + " > 1.0 ? 1.0 : 0.0");
    }
    // the 9-eta STUDY gets the same hybrid with ITS region-A grouping (applied routing, D46/D47), so the two groupings
    // can be compared as the cross-section would apply them
    // Study booking only where the hybrid's inputs exist: Tight, the canonical pair-pT cells (no _pt4bin / _ptfine
    // fits for the hybrid's region A guard); other 9-eta variants skip it (printed).
    static const ParamsSet pms_hyb{};
    // Since D50 (2026-11-15) nocorr_9eta IS the crossx grouping and the 3-group fold "nocorr" is the comparison; both book
    // the hybrid. The 9-eta fits exist for Tight on the canonical pair-pT cells only, so 9-eta booking keeps that guard.
    const bool canonical_tight = use_tight_wp && !MCTrigEffPairPt::UseFineLowPt()
                                 && MCTrigEffPairPt::Edges(pms_hyb) == pms_hyb.pair_pt_coarse_bins;
    const bool book_hybrid = DrCorrIsCrossxGrouping(plateau_mode) && (plateau_mode == "nocorr" || canonical_tight);
    if (plateau_mode == "nocorr_9eta" && !book_hybrid)
        std::cout << "FillMCTrigEffClosure: nocorr_9eta crossx_hybrid series NOT booked (Tight + canonical pair-pT cells only)" << std::endl;
    PairTrigEffCrossxEvaluator* hybrid = nullptr;
    // pp24_dr_fit_plateau_reach_highpt.md §3e: the hybrid with EACH region-B procedure, beside the configured one
    // (crossx_hybrid = PairTrigEffCrossxRegionBMode()); canonical coarse grid only (region-B dR fits are coarse-only).
    std::vector<std::pair<std::string, std::string>> hybrid_keys;   // (key, region-B mode)
    // the fine low-pT closure grid has no D11 cascade (coarse-only): it keeps the legacy "single_value" region B
    if (book_hybrid) hybrid_keys.push_back({kCrossxHybridKey, MCTrigEffPairPt::UseFineLowPt() ? "single_value"
                                                                                           : PairTrigEffCrossxRegionBMode()});
    if (book_hybrid && !MCTrigEffPairPt::UseFineLowPt())
        for (const char* m : {"single_value", "dr_fit"})
            hybrid_keys.push_back({std::string(kCrossxHybridKey) + "_regB_" + m, m});
    std::vector<PairTrigEffCrossxEvaluator*> hybrids;
    for (const auto& HK : hybrid_keys) {
        hybrid = new PairTrigEffCrossxEvaluator();
        hybrids.push_back(hybrid);
        // The fine low-pT pair-pT variant is opt-in (MCTRIGEFF_PAIRPT_FINE); the crossx itself never
        // passes it, so its binning guard stays on the canonical coarse axis.
        hybrid->Load(cfg, use_tight_wp, MCTrigEffPairPt::UseFineLowPt(), plateau_mode, HK.second);
        const std::string k = HK.first;
        dn = dn.Define("p_" + k,
                       [ev = hybrid](float dr, float ppt, float peta, double e1, double e2,
                                     float pt1, float eta1, int q1, float pt2, float eta2, int q2) {
                           return ev->Eval(dr, ppt, peta, e1, e2, pt1, eta1, q1, pt2, eta2, q2);
                       },
                       {"b_dr", "b_pair_pt", "b_pair_eta", "epsmc1", "epsmc2",
                        "b1_pt", "b1_eta", "b1_charge", "b2_pt", "b2_eta", "b2_charge"})
               .Define("w_" + k,  "weight / p_" + k)
               .Define("wA_" + k, "w_" + k + " * w_" + k)
               .Define("wB_" + k, "w_" + k + " * w_" + k + " * p_" + k);
    }
    // COVERAGE, on the DENOMINATOR node: the sum of w over the pairs a given window's cells
    // actually reach. A presentation bin where this differs from the full denominator is only
    // PARTLY covered, and drawing the single-value ratio there would show a coverage artefact as
    // if it were non-closure (doc PP-4).
    // One coverage column per (mass window, cell mode) actually used: merging the top pair-pT cells
    // CHANGES which pairs are covered (it is what lets the forward 4-pair cell clear the delivery
    // gate), so a single per-window coverage denominator would silently be the wrong reference for
    // the merged series.
    ROOT::RDF::RNode dcov = d;
    for (const auto& WM : kPairCells) {
        auto* pe = new PairTrigEffEvaluator();
        pe->Load(pair_eff_file, kSignSeries, WM.first, PairTrigEffEvaluator::ApplyForm::kPure,
                 WM.second);
        dcov = dcov.Define("wcov_" + WM.first + PairTrigEff::Mode(WM.second).suffix,
                           [ev = pe](float ppt, float peta, double wgt) {
                               return ev->Covered(ppt, peta) ? wgt : 0.0;
                           },
                           {"b_pair_pt", "b_pair_eta", "weight"});
    }
    // Only the version the single-value series are booked for; an all-OS coverage denominator
    // would never be read (kPairEffVersion == "signal") and would invite the mistake of pairing it
    // with a signal-region numerator.
    std::map<std::string, ROOT::RDF::RNode> cov_versions;
    cov_versions.emplace(kPairEffVersion, dcov.Filter(MCTrigEffPairSel::SingleBSignalCutsReco(),
                                               "data-like single-b signal cuts (coverage)"));

    std::map<std::string, ROOT::RDF::RNode> trig_versions;
    trig_versions.emplace("all_os", dn);
    trig_versions.emplace("signal", dn.Filter(MCTrigEffPairSel::SingleBSignalCutsReco(),
                                              "data-like single-b signal cuts (triggered)"));

    // ---------------------------------------------------------------- booking
    const int npt = static_cast<int>(pt_edges.size()) - 1;
    const int net = static_cast<int>(eta_edges.size()) - 1;
    const std::string ttl = ";p_{T}^{pair} [GeV];#eta^{pair};#Sigma w";
    auto model = [&](const std::string& n) {
        return ROOT::RDF::TH2DModel(n.c_str(), ttl.c_str(), npt, pt_edges.data(),
                                    net, eta_edges.data());
    };

    std::map<std::string, ROOT::RDF::RResultPtr<TH2D>> books;
    for (const auto& v : kVersions) {
        const std::string pre = "h_closure_" + v + "_";
        books.emplace(pre + "den",
                      versions.at(v).Histo2D(model(pre + "den"), "b_pair_pt", "b_pair_eta", "weight"));
        // Uncorrected triggered yield: not a plotted series, but it is what makes the closure
        // interpretable (how big a correction is being asked for in this bin).
        books.emplace(pre + "numraw",
                      trig_versions.at(v).Histo2D(model(pre + "numraw"), "b_pair_pt", "b_pair_eta",
                                                  "weight"));
        // NAMED BY WHICH SINGLE-MUON EFFICIENCY WENT INTO THE WEIGHT. Round 2 swapped the two
        // roles (doc D4), and a name that only said "num" would mean different things in files
        // written on either side of that change -- with no way to tell them apart afterwards.
        for (const auto& S : series) {
            const std::string k = S.key;
            books.emplace(pre + "num_epsmc_" + k,
                          trig_versions.at(v).Histo2D(model(pre + "num_epsmc_" + k),
                                                      "b_pair_pt", "b_pair_eta", "w_" + k));
            books.emplace(pre + "numA_epsmc_" + k,
                          trig_versions.at(v).Histo2D(model(pre + "numA_epsmc_" + k),
                                                      "b_pair_pt", "b_pair_eta", "wA_" + k));
            books.emplace(pre + "numB_epsmc_" + k,
                          trig_versions.at(v).Histo2D(model(pre + "numB_epsmc_" + k),
                                                      "b_pair_pt", "b_pair_eta", "wB_" + k));
            if (eps_data)
                books.emplace(pre + "num_epsdata_" + k,
                              trig_versions.at(v).Histo2D(model(pre + "num_epsdata_" + k),
                                                          "b_pair_pt", "b_pair_eta", "wdata_" + k));
        }
        if (v == kPairEffVersion) {
            for (const auto& P : pair_series) {
                const std::string k = P.key;
                books.emplace(pre + "num_" + k,
                              trig_versions.at(v).Histo2D(model(pre + "num_" + k),
                                                          "b_pair_pt", "b_pair_eta", "w_" + k));
                books.emplace(pre + "numA_" + k,
                              trig_versions.at(v).Histo2D(model(pre + "numA_" + k),
                                                          "b_pair_pt", "b_pair_eta", "wA_" + k));
                books.emplace(pre + "numB_" + k,
                              trig_versions.at(v).Histo2D(model(pre + "numB_" + k),
                                                          "b_pair_pt", "b_pair_eta", "wB_" + k));
            }
            for (const auto& WM : kPairCells) {
                const std::string ct = WM.first + PairTrigEff::Mode(WM.second).suffix;
                books.emplace(pre + "den_paireff_" + ct,
                              cov_versions.at(v).Histo2D(model(pre + "den_paireff_" + ct),
                                                         "b_pair_pt", "b_pair_eta", "wcov_" + ct));
            }
        }
    }
    // The cross-section's hybrid weight is booked for BOTH versions (user 2026-11-03: the crossx
    // procedure is the DEFAULT closure figure). For all-OS pairs, region B applies the SIGNAL-window
    // eps^pair to every pair -- exactly what the crossx does to pairs outside the window
    // (pp24_trig_eff_hybrid_application.md D3).
    for (const auto& HK : hybrid_keys) {
        const std::string k = HK.first;
        for (const auto& v : kVersions) {
            const std::string pre = "h_closure_" + v + "_";
            for (const std::string& c : {std::string("num_epsmc_"), std::string("numA_epsmc_"), std::string("numB_epsmc_")}) {
                const std::string col = (c == "num_epsmc_") ? "w_" + k : (c == "numA_epsmc_") ? "wA_" + k : "wB_" + k;
                books.emplace(pre + c + k,
                              trig_versions.at(v).Histo2D(model(pre + c + k), "b_pair_pt", "b_pair_eta", col));
            }
        }
    }
    // MASS VIEW (pair_eta_w_shape_reco_eff_closure.md, user 2026-10-15): the same closure on
    // (pT_bins_150 x m_mumu), SIGNAL version only -- the all-OS version has no mass window. The mass
    // axis is ParamsSet::SignalMinvRecoEffcyBins(), the canonical signal-window binning (= the
    // reco-eff cells). Same weights, same nodes as the (pT, eta) books; eps_MC numerators only.
    {
        const std::string vm = "signal";
        const std::vector<double> m_edges = ParamsSet::SignalMinvRecoEffcyBins();
        const int nm = static_cast<int>(m_edges.size()) - 1;
        auto model_m = [&](const std::string& n) {
            return ROOT::RDF::TH2DModel(n.c_str(), ";p_{T}^{pair} [GeV];m_{#mu#mu} [GeV];#Sigma w",
                                        npt, pt_edges.data(), nm, m_edges.data());
        };
        const std::string pre = "h_closure_" + vm + "_minv_";
        std::vector<std::string> mkeys;
        for (const auto& S : series) mkeys.push_back(S.key);
        if (book_hybrid) mkeys.push_back(kCrossxHybridKey);
        books.emplace(pre + "den",
                      versions.at(vm).Histo2D(model_m(pre + "den"), "b_pair_pt", "b_minv", "weight"));
        books.emplace(pre + "numraw",
                      trig_versions.at(vm).Histo2D(model_m(pre + "numraw"), "b_pair_pt", "b_minv", "weight"));
        for (const auto& k : mkeys) {
            books.emplace(pre + "num_epsmc_" + k,
                          trig_versions.at(vm).Histo2D(model_m(pre + "num_epsmc_" + k), "b_pair_pt", "b_minv", "w_" + k));
            books.emplace(pre + "numA_epsmc_" + k,
                          trig_versions.at(vm).Histo2D(model_m(pre + "numA_epsmc_" + k), "b_pair_pt", "b_minv", "wA_" + k));
            books.emplace(pre + "numB_epsmc_" + k,
                          trig_versions.at(vm).Histo2D(model_m(pre + "numB_epsmc_" + k), "b_pair_pt", "b_minv", "wB_" + k));
        }
    }
    auto n_sel     = d_all_pt.Count();
    auto n_in_cells = d.Count();
    std::map<std::string, ROOT::RDF::RResultPtr<double>> n_pgt1;
    for (const auto& S : series)
        n_pgt1.emplace(S.key, dn.Sum<double>("pgt1_" + S.key));
    // On the SAME node the series are booked on (`kPairEffVersion`), not the wider all-OS one --
    // a count that named the series but described a superset of it would be misleading.
    for (const auto& P : pair_series)
        n_pgt1.emplace(P.key, trig_versions.at(kPairEffVersion).Sum<double>("pgt1_" + P.key));

    // ---------------------------------------------------------------- run + write
    // The mode token is part of the NAME: the two variants are different measurements on the same
    // sample, and a shared file name would let one overwrite the other silently.
    // + the legacy mu4-form token (`_mu4fitonly` under MCTRIGEFF_MU4_FIT_ONLY), so the reference
    // closure of mu4_low_pt_interp_dr_fine_pt.md can never overwrite the nominal one.
    const std::string out_name = DrCorrClosureFile(cfg, use_tight_wp,
                                   MCTrigEffPairPt::FileSuffix() + DrCorrPlateauModeTag(plateau_mode)
                                   + (sign == "ss" ? "_ss" : ""));
    gSystem->mkdir(gSystem->DirName(out_name.c_str()), kTRUE);
    TFile fout(out_name.c_str(), "RECREATE");
    if (fout.IsZombie()) throw std::runtime_error("FillMCTrigEffClosure: cannot open " + out_name);
    for (auto& kv : books) kv.second->Write(kv.first.c_str());
    TNamed(Mu4Stitch::FormKey(), eps_mc->Token().c_str()).Write();
    Mu4FineQEta::WriteExclusion(&fout, Mu4FineQEta::ExclusionToken(eps_mc->fine_q_eta));

    // Provenance travels WITH the histograms: which eps went into the weight, which fit series and
    // plateau mode, and the selection strings -- so a consumer never has to guess.
    // A consumer that opens ONLY this file must be able to see which fit files it was built from
    // (identity AND mtime -- a concurrent re-fit would otherwise be invisible) and how many cells
    // fell back to the TEMPORARY raw-bin placeholder. Each series stamped its own inputs when it
    // was built (`stamp` handles a missing file explicitly: GetPathInfo leaves mt/sz
    // UNINITIALIZED on failure, and writing that garbage would defeat the point of stamping).
    std::string dr_prov;
    for (const auto& S : series) dr_prov += S.provenance;
    for (const auto& P : pair_series) dr_prov += P.provenance;
    // EVERY efficiency input gets path+mtime+size, not just the dR fits: a concurrent session
    // rewrites the single-muon turn-ons too, and a consumer holding only this file has no other
    // way to tell which version it was weighted by.
    const std::string eps_prov =
        " | eps_MC file (APPLIED, num_epsmc_*): "
      + stamp(DrCorrSinglesFitFile(cfg, use_tight_wp))
      + (eps_data ? " | eps^nc_data file (DIAGNOSTIC, num_epsdata_*): "
                    + stamp(SubstWP(kDataPPFitTmpl, wp_suf))
                  : std::string(" | no eps^nc_data diagnostic (truth binning space)"))
      + " | binning space: " + MCTrigEffBinning::Describe();
    TNamed("provenance",
           Form("MC closure of the pp 2mu4 trigger correction "
                "(docs/tracking/mc_trigeff_dr_binning_approaches.md; machinery: mc_trig_eff_closure.md)"
                " | sample=%s label=%s WP=%s | tree=%s"
                " | APPLIED weight = w_MC / [eps_MC(1) * eps_MC(2) * eps_dR(dR)]  (self-contained,"
                " closure doc D4); the eps^nc_data numerator is the diagnostic, their ratio is"
                " <r_1 r_2>"
                " | eps_dR = Step-3 %s fits, plateau mode '%s',"
                " applied as f (NOT divided by the baseline C), f held at f(%g) above"
                " | eps_dR CELLS: %d pair pT x %d pair eta (%s) | HISTOGRAM AXES (the pp24 CROSSX"
                " binning, doc D8): ParamsSet::pT_bins_150, %d log bins %g-%g GeV x %d pair-eta"
                " panels | base selection: %s | signal cuts: %s%s%s",
                sample.c_str(), cfg.mc_label.c_str(), wp_text.c_str(), kPairTree,
                kSignSeries, plateau_mode.c_str(),
                DrCorrectionEvaluator::kDrMax,
                (int)cell_pt_edges.size() - 1, (int)cell_eta_edges.size() - 1,
                (MCTrigEffPairPt::Describe()
                 + (DrCorrModeMergeEta(plateau_mode)
                        ? " [pair eta MERGED into the 3 detector regions]" : "")).c_str(),
                (int)pt_edges.size() - 1, pt_edges.front(), pt_edges.back(),
                (int)eta_edges.size() - 1,
                (base_sel + " [pair_wp = " + pair_wp_col + "]").c_str(),
                MCTrigEffPairSel::SingleBSignalCutsReco().c_str(),
                eps_prov.c_str(), dr_prov.c_str()))
        .Write();
    MCTrigEffBinning::WriteStamp(&fout);
    fout.Close();

    std::cout << "\nFillMCTrigEffClosure: wrote " << books.size() << " TH2D to " << out_name
              << std::endl;

    // ---------------------------------------------------------------- guard statistics
    eps_mc->PrintStats(cfg.mc_label);
    if (eps_data) eps_data->PrintStats(cfg.mc_label);
    for (const auto& S : series)
        std::cout << "  predicted per-pair probability p = eps_MC(1)*eps_MC(2)*eps_dR > 1 in "
                  << (long long)*n_pgt1.at(S.key) << " triggered pairs (" << S.key
                  << ") -- p is used as a Bernoulli probability by the conditional error"
                  << std::endl;
    for (const auto& P : pair_series)
        std::cout << "  predicted per-pair probability p > 1 in "
                  << (long long)*n_pgt1.at(P.key) << " triggered pairs (" << P.key << ")"
                  << std::endl;
    for (const auto& S : series) S.print_stats();
    for (size_t ih = 0; ih < hybrids.size(); ++ih) {
        std::cout << "---- hybrid series " << hybrid_keys[ih].first << std::endl;
        hybrids[ih]->PrintStats();
    }
    std::cout << "  selected pairs: " << *n_sel << " ; inside the correction cells (pair pT ["
              << pt_lo << ", " << pt_hi << "), pair eta [" << eta_filt_lo << ", "
              << eta_filt_hi << ")): " << *n_in_cells << " ("
              << (*n_sel ? 100.0 * (*n_in_cells) / (*n_sel) : 0.0) << "%)" << std::endl;

    // ---------------------------------------------------------------- inclusive closure
    // The INCLUSIVE number is a weak test (it can close while the differential one does not --
    // that is the whole reason the plot is differential), but a wildly-off inclusive value means
    // something is broken before any plot is looked at.
    std::cout << "\n===== inclusive closure (integral over all cells), sample=" << cfg.mc_label
              << ", WP=" << wp_text << ", eps_dR mode '" << plateau_mode << "' =====" << std::endl;
    for (const auto& v : kVersions) {
        const std::string pre = "h_closure_" + v + "_";
        const double den = books.at(pre + "den")->Integral();
        const double raw = books.at(pre + "numraw")->Integral();
        std::cout << "  " << std::setw(7) << std::left << v
                  << " : uncorrected 2mu4 / all = " << (den > 0 ? raw / den : -1.);
        for (const auto& S : series)
            std::cout << " | corrected(" << S.key << ")/all = "
                      << (den > 0 ? books.at(pre + "num_epsmc_" + S.key)->Integral() / den : -1.);
        if (eps_data)
            for (const auto& S : series)
                std::cout << " [eps^nc_data diagnostic (" << S.key << ") "
                          << (den > 0 ? books.at(pre + "num_epsdata_" + S.key)->Integral() / den : -1.)
                          << "]";
        if (v == kPairEffVersion)
            for (const auto& P : pair_series)
                std::cout << "\n            single-value " << P.key << ": corrected/all = "
                          << (den > 0 ? books.at(pre + "num_" + P.key)->Integral() / den : -1.)
                          << "  [coverage: covered/all denominator = "
                          << (den > 0 ? books.at(pre + "den_paireff_" + P.cov)->Integral() / den
                                      : -1.)
                          << "]";
        std::cout << std::endl;
    }

    // Per pair-eta bin: which of the two effects a non-unit closure comes from. The eps_MC column
    // is the FIGURE (the applied, self-contained configuration -- the dR correction alone); the
    // `eps^nc data` column is the diagnostic; their ratio is <r_1*r_2> (see the header).
    std::cout << "\n===== closure per pair-eta bin, series \"" << series.front().key
              << "\" =====\n"
              << "  (the ratio column is <r_1*r_2>, r_j = eps_MC/eps_data of leg j -- NOT <r^2>:\n"
                 "   sqrt() gives a per-leg value only where both legs sample the same q*eta regime)\n"
              << "  " << std::setw(16) << std::left << "eta^pair"
              << std::setw(18) << "eps_MC (applied)" << std::setw(16) << "eps^nc data"
              << "ratio = <r_1*r_2>" << std::endl;
    if (eps_data) {
        const std::string pre = "h_closure_all_os_";
        auto* hd = books.at(pre + "den").GetPtr();
        auto* hm = books.at(pre + "num_epsmc_" + series.front().key).GetPtr();
        auto* hn = books.at(pre + "num_epsdata_" + series.front().key).GetPtr();
        for (int iz = 1; iz <= net; ++iz) {
            const double D = hd->Integral(1, npt, iz, iz);
            const double N = hn->Integral(1, npt, iz, iz);
            const double M = hm->Integral(1, npt, iz, iz);
            std::cout << "  " << std::setw(16) << std::left
                      << Form("[%.1f, %.1f)", eta_edges[iz - 1], eta_edges[iz])
                      << std::setw(18) << (D > 0 ? M / D : -1.)
                      << std::setw(16) << (D > 0 ? N / D : -1.)
                      << (M > 0 ? N / M : -1.) << std::endl;
        }
    }
    std::cout << "done." << std::endl;
}
