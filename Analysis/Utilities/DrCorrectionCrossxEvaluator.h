#ifndef DR_CORRECTION_CROSSX_EVALUATOR_H
#define DR_CORRECTION_CROSSX_EVALUATOR_H

#include <algorithm>
#include <atomic>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include <memory>

#include <TAxis.h>
#include <TFile.h>
#include <TSystem.h>

#include "MCTrigEffPairPtBinning.h"
#include "MCTrigEffBinningSpace.h"
#include "Mu4EffLowPtStitch.h"
#include "../MuonObjectsParamsAndHelpers/ParamsSet.h"
#include "../RDFBasedHistFilling/CommonEffcyConfig.h"
#include "../plotting_codes/trig_effcy/mc_based/dr_correction_apply.h"

// =================================================================================================
// DrCorrectionCrossxEvaluator -- the pair-trigger dR correlation correction eps_dR(dR) AS THE
// pp24 CROSS-SECTION APPLIES IT, in REGION A of the hybrid weight
// (docs/tracking/pp24_trig_eff_hybrid_application.md Physics Procedure §2, §3a-b):
//
//     eps_trig^pair = eps^nc_data(1) * eps^nc_data(2) * eps_dR(dR; cell)     pair pT in bins 1..N-2
//
// of the canonical coarse pair-pT axis (ParamsSet::pair_pt_coarse_bins, N = 8 -> [9, 74.24) GeV).
// The top two bins are REGION B, served by the single-value pair efficiency instead
// (Utilities/PairTrigEffCrossxEvaluator.h), and are NOT delivered by this struct: asking it for a
// pair there THROWS.
//
// WHAT IT ADDS OVER DrCorrectionEvaluator. That struct delivers ONE fit method per instance. The
// cross-section is required (user, 2026-09-17) to use a per-cell PRIMARY FORM plus ONE fallback:
//
//     per region-A (pair pT, |eta^pair|) cell:
//        primary  = the EXPONENTIAL   f = C + A exp[-(dR/lambda)^p]              (DrCorrCrossxMethod)
//                   EXCEPT the cells DrCorrCrossxPolyCells(sign) ((|eta^pair| group, pair-pT bins)), whose
//                   primary is the constrained POLYNOMIAL
//                   f = C + u^2 [A + a3(u-1) + a4(u^2-1)]                          (DrCorrCrossxPolyMethod)
//                   -- a choice made PER SIGN SERIES: "os" = |eta^pair| 2.0-2.2 x [9, 36.7) GeV and |eta^pair| 0-1
//                   x [9, 18.2) GeV (user 2026-11-12, mu4_fine_q_eta_no_dr_scale.md D47), NONE for "ss"
//                   (the same-sign series is always expo -> interp; user, 2026-09-17)
//        fallback = the linear INTERPOLATION through the measured points          (DrCorrCrossxFallbackMethod)
//                   if the primary is rejected
//        nothing else: a cell with neither accepted THROWS at load time. The raw-bin placeholder
//                   of DrCorrectionEvaluator is UNREACHABLE from here.
//
// "Accepted" is the producer's own verdict `h_step3_fit_ok == 1` AND DrCorrectionEvaluator's two
// baseline screens (`DrCorrPlateauUsable`, `DrCorrBaselineConsistent`), fit-sanity tests on C.
// All of that lives inside DrCorrectionEvaluator: a cell it could not deliver has
// `HasCurve() == false`, which is exactly the signal this cascade branches on.
//
// CONFIGURATION is not a free parameter here: it is read from the named crossx choices in
// dr_correction_sample_cfg.h -- DrCorrCrossxMode() = "nocorr_9eta" since 2026-11-15 (D50; no plateau correction, the
// canonical 8 pair-pT bins x the 9 signed eta^pair cells; the 3-|eta^pair| fold "nocorr" = DrCorrCrossxAltMode() is the
// comparison), DrCorrCrossxSign() =
// "os" (opposite sign, matching the OS cross-section; same-sign pairs are TEMPORARILY weighted
// with these same numbers -- doc D2), and the three method tokens. Nothing is retyped.
//
// BINNING GUARD. The correction cells and the cross-section's pair kinematics must be the same
// binning, or a pair is corrected by another cell's curve while every histogram still fills
// (.claude/CLAUDE.md §Binnings). The guard below compares each fit file's own axes, edge by edge,
// against ParamsSet::pair_pt_coarse_bins and the live MakeDrEtaGroups fold of
// CommonEffcyConfig::pair_eta_proj_ranges_coarse_incl_gap, and THROWS on any mismatch -- it never
// silently rebins.
//
// eps_dR = f, NOT f/C, since 2026-11-06 (docs/tracking/mu4_fine_q_eta_no_dr_scale.md §2); the C screens
// stay as fit-sanity tests. FINE LOW-pT VARIANT (closure ONLY; docs/tracking/mu4_low_pt_interp_dr_fine_pt.md §3d). With
// `fine_low_pt` the fit files are the `_ptfine` ones (MCTRIGEFF_PAIRPT_FINE must be set, since the
// file names follow it) and the guard compares against ParamsSet::pair_pt_reco_effcy_bins.
// Region A = the fine bins below the SAME split edge (coarse edge N-2); the polynomial-primary
// cells are the fine bins whose PARENT coarse bin is named by DrCorrCrossxPolyCells (user
// 2026-10-31: inherit the parent's form for the closure); a fine cell with neither its primary nor
// `interp` accepted takes the PARENT coarse cell's delivered eps_dR (user 2026-10-31; route kParent).
// The cross-section never passes it.
//
// The correction is defined for dR < 1 only (the fit domain) and is exactly 1 above; that, the dR
// clamp into the stored TF1 range, and the floor/cap counters all come from DrCorrectionEvaluator
// and are deliberately not duplicated.
// =================================================================================================
struct DrCorrectionCrossxEvaluator {

    DrCorrectionEvaluator expo;      // DrCorrCrossxMethod()
    DrCorrectionEvaluator poly;      // DrCorrCrossxPolyMethod()
    DrCorrectionEvaluator interp;    // DrCorrCrossxFallbackMethod()
    std::string mode, sign;

    enum Route { kExpo = 0, kPoly = 1, kInterp = 2, kParent = 3, kRawStudy = 4, kRawStudyPoly = 5, kRegionB = -1,
                 kRegionBNone = -2, kNoFit = -3 };
    // FITS-ONLY (pp24_dr_fit_plateau_reach_highpt.md § 3f, USER D11 2026-12-03, the FINAL crossx rules): every cell of the grid
    // (region A AND region B) is served by its designated fit form only (OS: polynomial in DrCorrCrossxPolyCells, expo elsewhere;
    // SS: expo); a cell whose fit is not accepted is kNoFit -- never interp, never a throw. The CALLER (PairTrigEffCrossxEvaluator,
    // mode "dr_fit_cascade") resolves kNoFit by the other grouping / the other sign (HasFit).
    bool fits_only = false;
    int  n_cells_nofit = 0;
    // kRegionBNone: region-B cell (served only with serve_region_b) with neither expo nor interp accepted -- the CALLER
    // (PairTrigEffCrossxEvaluator, region-B mode "dr_fit") must use its single-value fallback there (HasRegionBCurve).
    bool serve_region_b = false;   // pp24_dr_fit_plateau_reach_highpt.md: region B by the high-pT dR tiers
    int  n_cells_region_b = 0, n_cells_region_b_none = 0;
    // kRawStudy / kRawStudyPoly: the raw-bin placeholder of the cell's PRIMARY evaluator (expo / poly), comparison grouping only
    // Per-cell routing decided ONCE at load time; kRegionB marks the top two pair-pT bins, which
    // this struct does not serve.
    std::vector<std::vector<int>> route;
    int n_pt_region_a = 0;           // = N - 2: the pair-pT bins this struct delivers

    // ATOMIC: Eval() runs inside RDF lambdas and RDataFrame is used with ImplicitMT enabled
    // (RDFBasedHistFillingBaseClass.cxx). A plain ++ here is a data race -- harmless to the
    // returned value (every lookup is a const read of a histogram or TF1) but it would corrupt
    // exactly the census that tells us which curve each pair was corrected by.
    std::atomic<long long> n_eval{0}, n_expo{0}, n_poly{0}, n_interp{0}, n_outside{0}, n_parent{0}, n_raw_study{0};
    // FINE GRID ONLY (closure, user 2026-10-31): a fine cell with neither its primary nor `interp`
    // accepted takes its PARENT coarse cell's delivered eps_dR -- the coarse crossx evaluator,
    // loaded on demand. On the coarse grid (the crossx) such a cell still throws.
    std::unique_ptr<DrCorrectionCrossxEvaluator> parent;
    int n_cells_parent = 0;
    // Per-CELL census, decided once at load time.
    int n_cells_expo = 0, n_cells_poly = 0, n_cells_interp = 0;   // as ROUTED
    int n_cells_poly_primary = 0;                                   // how many cells ASK for poly
    int n_cells_raw_study = 0;                                      // STUDY grouping only (see Load)

    // The cell edges this correction is defined on, exposed so the caller can state them.
    std::vector<double> pt_cell_edges, eta_cell_edges;

    bool fine_low_pt = false;

    // `mode_in`: the cell grouping. The cross-section uses DrCorrCrossxMode() (since 2026-11-15, D50: the 9 SIGNED
    // eta^pair cells "nocorr_9eta"; each signed cell takes the polynomial rule of the fold group it lies in). The
    // COMPARISON grouping DrCorrCrossxAltMode() ("nocorr", the 3-group |eta^pair| fold, the crossx grouping until D50) is
    // accepted for comparisons: a cell with neither its primary nor `interp` accepted is routed to
    // DrCorrectionEvaluator's own raw-bin placeholder (kRawStudy, counted and printed) instead of throwing -- the
    // comparison must be drawable; the cross-section's grouping still throws there.
    // `sign_in`: the series (DrCorrCrossxSignFor; "ss" since 2026-12-03 for same-sign pairs). `serve_region_b`: also route the
    // region-B pair-pT bins (expo high-pT tiers -> interp; no polynomial there; a cell with neither = kRegionBNone).
    void Load(const DrCorrSample& cfg, bool use_tight_wp, bool fine_low_pt_in = false,
              const std::string& mode_in = DrCorrCrossxMode(), const std::string& sign_in = DrCorrCrossxSign(),
              bool serve_region_b_in = false, bool fits_only_in = false)
    {
        mode = mode_in;
        serve_region_b = serve_region_b_in;
        fits_only = fits_only_in;
        if (fits_only && (!serve_region_b || fine_low_pt_in))
            throw std::runtime_error("DrCorrectionCrossxEvaluator: fits-only routing (D11) is defined on the coarse grid over the "
                                     "whole pair-pT range (serve_region_b = true)");
        if (serve_region_b && fine_low_pt_in)
            throw std::runtime_error("DrCorrectionCrossxEvaluator: region B by dR fits is defined on the coarse grid only");
        if (!DrCorrIsCrossxGrouping(mode))
            throw std::runtime_error("DrCorrectionCrossxEvaluator: grouping '" + mode + "' is neither the crossx one ('"
                                     + DrCorrCrossxMode() + "') nor the comparison one ('" + DrCorrCrossxAltMode() + "')");
        const bool study = (mode != DrCorrCrossxMode());   // the COMPARISON grouping (3-group fold since D50)
        if (mode == "nocorr_9eta" && fine_low_pt_in)
            throw std::runtime_error("DrCorrectionCrossxEvaluator: the 9-eta^pair grouping has no fine pair-pT variant");
        sign = sign_in;
        if (sign != "os" && sign != "ss")
            throw std::runtime_error("DrCorrectionCrossxEvaluator: sign series must be \"os\" or \"ss\", got '" + sign + "'");
        fine_low_pt = fine_low_pt_in;
        if (fine_low_pt != MCTrigEffPairPt::UseFineLowPt())
            throw std::runtime_error(std::string("DrCorrectionCrossxEvaluator: fine_low_pt = ")
                + (fine_low_pt ? "true" : "false") + " but MCTRIGEFF_PAIRPT_FINE is "
                + (MCTrigEffPairPt::UseFineLowPt() ? "set" : "unset")
                + " -- the fit-file names follow the environment, the guard follows the argument");

        // Each loader prints its OWN census over EVERY cell of its fit file, including the two
        // region-B pair-pT bins this struct never serves (there the folded-eta (`nocorr`) fit files do carry
        // rejected cells and DrCorrectionEvaluator builds its raw-bin placeholder for them). The
        // routing census printed AFTER them is the one that describes what the cross-section uses.
        expo  .Load(cfg, use_tight_wp, DrCorrCrossxMethod(),         sign, mode);
        poly  .Load(cfg, use_tight_wp, DrCorrCrossxPolyMethod(),     sign, mode);
        interp.Load(cfg, use_tight_wp, DrCorrCrossxFallbackMethod(), sign, mode);

        CheckSameGrid();
        CheckCanonicalBinning();
        CheckMu4Form(cfg, use_tight_wp);

        const int npt  = expo.h_fit_ok->GetNbinsX();
        const int neta = expo.h_fit_ok->GetNbinsY();
        static const ParamsSet pms_split{};
        const std::vector<double>& coarse = pms_split.pair_pt_coarse_bins;
        const int n_coarse = (int)coarse.size() - 1;
        if (n_coarse < 3)
            throw std::runtime_error("DrCorrectionCrossxEvaluator: the coarse pair-pT axis has "
                                     + std::to_string(n_coarse) + " bins; the hybrid needs at least 3 "
                                     "(region A = all but the last two)");
        // Region A ends at the coarse split edge (N-2) on EITHER grid: on the coarse grid that is
        // bin N-2, on the fine grid the fine edge equal to it (fine edges contain the coarse ones).
        const double p_split = coarse[n_coarse - 2];
        n_pt_region_a = -1;
        for (int k = 0; k < (int)pt_cell_edges.size(); ++k)
            if (std::fabs(pt_cell_edges[k] - p_split) < 1e-6) n_pt_region_a = k;
        if (n_pt_region_a < 1)
            throw std::runtime_error(Form("DrCorrectionCrossxEvaluator: the split edge %g GeV is not "
                                          "an edge of the fit files' pair-pT axis", p_split));
        const TAxis* ax = expo.h_fit_ok->GetXaxis();
        const TAxis* ay = expo.h_fit_ok->GetYaxis();

        // The poly-primary cells: named (|eta^pair| GROUP of the 3-group fold, COARSE pair-pT bins). Validated against the
        // coarse region A and the fold (an index past them would silently name nothing). On the fine grid a cell inherits
        // its PARENT coarse bin's choice; in the signed 9-eta study a cell inherits the fold group it lies in.
        const auto& poly_cells = DrCorrCrossxPolyCells(sign);   // per SIGN series
        static const CommonEffcyConfig ecfg_fold{};
        std::vector<double> eta_src;
        eta_src.push_back(ecfg_fold.pair_eta_proj_ranges_coarse_incl_gap.front().first);
        for (const auto& r : ecfg_fold.pair_eta_proj_ranges_coarse_incl_gap) eta_src.push_back(r.second);
        TAxis eta_src_ax((int)eta_src.size() - 1, eta_src.data());
        const std::vector<double> fold = MakeDrEtaGroups(&eta_src_ax, true).edges;   // |eta^pair| group edges
        const int n_fold = (int)fold.size() - 1;
        for (const auto& c : poly_cells) {
            if (c.abs_eta_group < 1 || c.abs_eta_group > n_fold)
                throw std::runtime_error("DrCorrectionCrossxEvaluator: DrCorrCrossxPolyCells names |eta^pair| group "
                    + std::to_string(c.abs_eta_group) + ", outside the fold (1.." + std::to_string(n_fold) + ")");
            for (int b : c.pt_bins)
                if (b < 1 || b > n_coarse - 2)
                    throw std::runtime_error("DrCorrectionCrossxEvaluator: DrCorrCrossxPolyCells names "
                        "pair-pT bin " + std::to_string(b) + ", outside region A (1.."
                        + std::to_string(n_coarse - 2) + ")");
        }
        TAxis coarse_ax(n_coarse, coarse.data());
        auto parent_coarse_bin = [&](int iy) { return coarse_ax.FindFixBin(ax->GetBinCenter(iy)); };
        // fold group of cell iz: the cell itself in a folded grouping; else the group holding the cell's |eta| range
        auto fold_group = [&](int iz) {
            if (expo.eta_folded) return iz;
            const double lo = ay->GetBinLowEdge(iz), hi = ay->GetBinUpEdge(iz);
            const double alo = (lo < 0. && hi > 0.) ? 0. : std::min(std::fabs(lo), std::fabs(hi));
            const double ahi = std::max(std::fabs(lo), std::fabs(hi));
            for (int g = 1; g <= n_fold; ++g)
                if (alo >= fold[g - 1] - 1e-6 && ahi <= fold[g] + 1e-6) return g;
            throw std::runtime_error(Form("DrCorrectionCrossxEvaluator: eta^pair cell [%g,%g) straddles a |eta^pair| group edge", lo, hi));
        };
        auto is_poly_primary = [&](int iy, int iz) {
            return DrCorrCrossxIsPolyCell(sign, parent_coarse_bin(iy), fold_group(iz));
        };
        std::cout << "DrCorrectionCrossxEvaluator: polynomial-primary cells for the " << DrCorrSignText(sign) << " series:"
                  << (poly_cells.empty() ? " none (expo -> interp everywhere)" : "");
        for (const auto& c : poly_cells) {
            std::cout << " [|eta^pair| " << fold[c.abs_eta_group - 1] << "-" << fold[c.abs_eta_group] << " x pair-pT bins";
            for (int b : c.pt_bins) std::cout << " " << b;
            std::cout << "]";
        }
        std::cout << std::endl;

        route.assign(npt, std::vector<int>(neta, kRegionB));
        std::cout << "DrCorrectionCrossxEvaluator [" << cfg.mc_label << " / " << DrCorrSignText(sign)
                  << " / " << mode << "]: region A = pair-pT bins 1.." << n_pt_region_a << " = ["
                  << ax->GetBinLowEdge(1) << ", " << ax->GetBinUpEdge(n_pt_region_a)
                  << ") GeV x " << neta << " |eta^pair| groups; bins " << n_pt_region_a + 1 << ".."
                  << npt << " = [" << ax->GetBinLowEdge(n_pt_region_a + 1) << ", "
                  << ax->GetBinUpEdge(npt) << ") GeV are REGION B ("
                  << (serve_region_b ? "served here by the high-pT dR fit tiers" : "single-value pair efficiency, not served here")
                  << ")" << std::endl;
        for (int iy = 1; iy <= n_pt_region_a; ++iy)
            for (int iz = 1; iz <= neta; ++iz) {
                const bool want_poly = is_poly_primary(iy, iz);
                if (want_poly) ++n_cells_poly_primary;
                DrCorrectionEvaluator& primary = want_poly ? poly : expo;
                const char* primary_name = want_poly ? DrCorrCrossxPolyMethod() : DrCorrCrossxMethod();
                const std::string cell = Form("pair pT [%g,%g) x |eta^pair| [%g,%g)",
                                              ax->GetBinLowEdge(iy), ax->GetBinUpEdge(iy),
                                              ay->GetBinLowEdge(iz), ay->GetBinUpEdge(iz));
                if (primary.cells[iy - 1][iz - 1].HasCurve()) {
                    route[iy - 1][iz - 1] = want_poly ? kPoly : kExpo;
                    if (want_poly) { ++n_cells_poly; std::cout << "  cell " << cell << ": POLYNOMIAL primary (user-named "
                                                               << (fine_low_pt ? "PARENT coarse " : "") << "cell)" << std::endl; }
                    else             ++n_cells_expo;
                } else if (fits_only) {
                    route[iy - 1][iz - 1] = kNoFit;
                    ++n_cells_nofit;
                    std::cout << "  ** cell " << cell << ": " << primary_name << " NOT ACCEPTED -> no fit here (caller's "
                                 "D11 cascade)" << std::endl;
                } else if (interp.cells[iy - 1][iz - 1].HasCurve()) {
                    route[iy - 1][iz - 1] = kInterp;
                    ++n_cells_interp;
                    std::cout << "  ** cell " << cell << ": primary " << primary_name
                              << " REJECTED -> FALLBACK to " << DrCorrCrossxFallbackMethod() << std::endl;
                } else if (fine_low_pt) {
                    if (!parent) LoadParent(cfg, use_tight_wp);
                    route[iy - 1][iz - 1] = kParent;
                    ++n_cells_parent;
                    std::cout << "  ** cell " << cell << ": primary " << primary_name << " AND "
                              << DrCorrCrossxFallbackMethod() << " REJECTED -> the PARENT coarse cell's "
                                 "eps_dR (fine-grid closure only)" << std::endl;
                } else if (study) {
                    route[iy - 1][iz - 1] = want_poly ? kRawStudyPoly : kRawStudy;
                    ++n_cells_raw_study;
                    std::cout << "  ** cell " << cell << ": primary " << primary_name << " AND "
                              << DrCorrCrossxFallbackMethod() << " REJECTED -> raw-bin placeholder (" << mode
                              << " STUDY only)" << std::endl;
                } else {
                    throw std::runtime_error("DrCorrectionCrossxEvaluator: region-A cell " + cell
                        + " has neither its primary (" + primary_name + ") nor the fallback ("
                        + DrCorrCrossxFallbackMethod() + ") accepted. There is deliberately NO "
                        "raw-bin tier (user, 2026-09-17): refit / inspect the cell instead of "
                        "delivering an unmeasured correction.");
                }
            }
        if (serve_region_b) {
            // REGION B by the high-pT dR tiers (pp24_dr_fit_plateau_reach_highpt.md §3c): expo (whatever tier the fit stage
            // delivered) -> interp; no polynomial; neither -> kRegionBNone (the caller's single-value fallback, never a throw).
            for (int iy = n_pt_region_a + 1; iy <= npt; ++iy)
                for (int iz = 1; iz <= neta; ++iz) {
                    const std::string cell = Form("pair pT [%g,%g) x eta^pair [%g,%g)", ax->GetBinLowEdge(iy), ax->GetBinUpEdge(iy),
                                                  ay->GetBinLowEdge(iz), ay->GetBinUpEdge(iz));
                    ++n_cells_region_b;
                    if (expo.cells[iy - 1][iz - 1].HasCurve()) {
                        route[iy - 1][iz - 1] = kExpo;
                        std::cout << "  region-B cell " << cell << ": " << DrCorrCrossxMethod() << " (high-pT tier "
                                  << expo.HiPtTier(iy, iz) << ")" << std::endl;
                    } else if (fits_only) {
                        route[iy - 1][iz - 1] = kNoFit;
                        ++n_cells_nofit;
                        std::cout << "  ** region-B cell " << cell << ": " << DrCorrCrossxMethod() << " NOT ACCEPTED -> no fit "
                                     "here (caller's D11 cascade)" << std::endl;
                    } else if (interp.cells[iy - 1][iz - 1].HasCurve()) {
                        route[iy - 1][iz - 1] = kInterp;
                        std::cout << "  ** region-B cell " << cell << ": " << DrCorrCrossxMethod() << " REJECTED -> "
                                  << DrCorrCrossxFallbackMethod() << std::endl;
                    } else {
                        route[iy - 1][iz - 1] = kRegionBNone;
                        ++n_cells_region_b_none;
                        std::cout << "  ** region-B cell " << cell << ": NO accepted dR curve -> the caller's single-value "
                                     "fallback" << std::endl;
                    }
                }
        }
        std::cout << "DrCorrectionCrossxEvaluator: " << n_pt_region_a * neta << " region-A cells routed -- "
                  << n_cells_expo << " on " << DrCorrCrossxMethod() << ", " << n_cells_poly << " on "
                  << DrCorrCrossxPolyMethod() << " (" << n_cells_poly_primary << " asked for it), "
                  << n_cells_interp << " on the " << DrCorrCrossxFallbackMethod() << " fallback"
                  << (fine_low_pt ? Form(", %d on the PARENT coarse cell", n_cells_parent) : "")
                  << (study ? Form(", %d on the raw-bin placeholder (comparison grouping)", n_cells_raw_study) : "")
                  << (fits_only ? Form("; FITS-ONLY (D11): %d cells of the whole grid with NO accepted fit", n_cells_nofit) : "")
                  << std::endl;
        ReportDeliveredExtrema(neta);
    }

    // eps_dR for one REGION-A pair. Arguments in the SAME order as DrCorrectionEvaluator::Eval.
    double Eval(double dr, double pair_pt, double pair_eta)
    {
        ++n_eval;
        const int iy = expo.h_fit_ok->GetXaxis()->FindBin(pair_pt);
        // FOLD-AWARE: in the folded `nocorr` grouping the Y axis is |eta^pair| (0 -> 2.2) and a
        // SIGNED lookup would send every negative-eta pair to the underflow bin (nocorr_9eta: signed axis, signed lookup) -- half the sample
        // silently uncorrected (mc_trigeff_single_value_pair_eff.md R5). Shared helper, one definition.
        const int iz = expo.h_fit_ok->GetYaxis()->FindBin(
            DrCorrectionEvaluator::CellLookupEta(pair_eta, expo.eta_folded));
        if (iy < 1 || iy > expo.h_fit_ok->GetNbinsX() ||
            iz < 1 || iz > expo.h_fit_ok->GetNbinsY()) {
            // Outside the cell grid there is no correction; the caller (the hybrid) is expected
            // to have restricted region A to the grid, so this is COUNTED and must come out 0.
            ++n_outside;
            return 1.0;
        }
        const int r = route[iy - 1][iz - 1];
        if (r == kRegionB)
            throw std::runtime_error(Form("DrCorrectionCrossxEvaluator::Eval: pair pT = %.2f GeV is in "
                "region B (the single-value pair efficiency), which this struct does not serve. "
                "Route the pair through PairTrigEffCrossxEvaluator.", pair_pt));
        if (r == kNoFit)
            throw std::runtime_error(Form("DrCorrectionCrossxEvaluator::Eval: cell at pair pT = %.2f GeV, eta^pair = %.2f has "
                "no accepted fit (fits-only routing) -- ask HasFit() first", pair_pt, pair_eta));
        if (r == kRegionBNone)
            throw std::runtime_error(Form("DrCorrectionCrossxEvaluator::Eval: region-B cell at pair pT = %.2f GeV, eta^pair = "
                "%.2f has no accepted dR curve -- ask HasRegionBCurve() first", pair_pt, pair_eta));
        if (r == kPoly)   { ++n_poly;   return poly  .Eval(dr, pair_pt, pair_eta); }
        if (r == kInterp) { ++n_interp; return interp.Eval(dr, pair_pt, pair_eta); }
        if (r == kParent) { ++n_parent; return parent->Eval(dr, pair_pt, pair_eta); }
        if (r == kRawStudy)     { ++n_raw_study; return expo.Eval(dr, pair_pt, pair_eta); }   // the primary's raw placeholder
        if (r == kRawStudyPoly) { ++n_raw_study; return poly.Eval(dr, pair_pt, pair_eta); }
        ++n_expo;
        return expo.Eval(dr, pair_pt, pair_eta);
    }

    // Region-B mode "dr_fit": does the cell of this pair deliver a dR curve? (false -> the caller's single-value fallback)
    bool HasRegionBCurve(double pair_pt, double pair_eta) const
    {
        if (!serve_region_b) return false;
        const int iy = expo.h_fit_ok->GetXaxis()->FindBin(pair_pt);
        const int iz = expo.h_fit_ok->GetYaxis()->FindBin(DrCorrectionEvaluator::CellLookupEta(pair_eta, expo.eta_folded));
        if (iy <= n_pt_region_a || iy > expo.h_fit_ok->GetNbinsX() || iz < 1 || iz > expo.h_fit_ok->GetNbinsY()) return false;
        const int r = route[iy - 1][iz - 1];
        return r == kExpo || r == kInterp;
    }

    // Fits-only routing (D11): does the cell of (pair_pt, pair_eta) have its designated fit accepted? Outside the grid: false.
    bool HasFit(double pair_pt, double pair_eta) const
    {
        const int iy = expo.h_fit_ok->GetXaxis()->FindBin(pair_pt);
        const int iz = expo.h_fit_ok->GetYaxis()->FindBin(DrCorrectionEvaluator::CellLookupEta(pair_eta, expo.eta_folded));
        if (iy < 1 || iy > expo.h_fit_ok->GetNbinsX() || iz < 1 || iz > expo.h_fit_ok->GetNbinsY()) return false;
        const int r = route[iy - 1][iz - 1];
        return r == kExpo || r == kPoly;
    }
    // The fit form serving the cell (for census / plot legends); "none" if no accepted fit.
    std::string FormAt(double pair_pt, double pair_eta) const
    {
        if (!HasFit(pair_pt, pair_eta)) return "none";
        const int iy = expo.h_fit_ok->GetXaxis()->FindBin(pair_pt);
        const int iz = expo.h_fit_ok->GetYaxis()->FindBin(DrCorrectionEvaluator::CellLookupEta(pair_eta, expo.eta_folded));
        return route[iy - 1][iz - 1] == kPoly ? DrCorrCrossxPolyMethod() : DrCorrCrossxMethod();
    }

    void PrintStats()
    {
        const long long N = n_eval;
        auto pct = [&](long long n) { return N ? 100.0 * n / N : 0.0; };
        std::cout << "DrCorrectionCrossxEvaluator (region A): " << N << " evaluations -- "
                  << n_expo << " on " << DrCorrCrossxMethod() << " (" << pct(n_expo) << "%), "
                  << n_poly << " on " << DrCorrCrossxPolyMethod() << " (" << pct(n_poly) << "%), "
                  << n_interp << " on the " << DrCorrCrossxFallbackMethod() << " fallback ("
                  << pct(n_interp) << "%), " << n_parent << " on the PARENT coarse cell ("
                  << pct(n_parent) << "%), " << n_raw_study << " on the raw-bin placeholder (comparison grouping only; "
                  << pct(n_raw_study) << "%), " << n_outside << " OUTSIDE the cell grid ("
                  << pct(n_outside) << "%, eps_dR = 1; must be 0 -- the hybrid restricts region A "
                     "to the grid)" << std::endl;
        expo.PrintStats();
        if (n_poly   > 0) poly  .PrintStats();
        if (n_interp > 0) interp.PrintStats();
        if (n_parent > 0 && parent) { std::cout << "  -- PARENT coarse evaluator (kParent route):" << std::endl;
                                      parent->PrintStats(); }
    }

    // THE EXTREMUM OF WHAT THIS CASCADE ACTUALLY DELIVERS over every region-A cell and route.
    // Each DrCorrectionEvaluator prints its own span, but over ALL the cells it fitted -- including
    // region-B cells of the fit file that this struct never uses, and cells routed elsewhere. So
    // neither component's printout bounds what the cross-section is actually divided by.
    //
    // WHY THE BOUND MATTERS PHYSICALLY: eps_dR^2mu4 is the probability that a CLOSE-BY pair fires
    // 2mu4 relative to two independent legs. Close-by muons can only LOSE efficiency, so
    // eps_dR <= 1 is a physics requirement; a delivered value above 1 is an artefact that
    // SUPPRESSES those pairs in the cross-section. Nothing is clipped here (the bound on the
    // delivered eps_dR is OPEN, mc_trigger_efficiency.md R12/R35) but it can never be invisible.
    void ReportDeliveredExtrema(int neta)
    {
        // The scan is a DIAGNOSTIC over cell centres, not over pairs; keep it out of the census.
        const auto se = expo.SnapshotCounters();
        const auto sp = poly.SnapshotCounters();
        const auto si = interp.SnapshotCounters();
        // the kParent route evaluates through the parent's sub-evaluators: keep their census clean too
        using Snap = DrCorrectionEvaluator::Counters;
        Snap pe{}, pp{}, pi{};
        if (parent) { pe = parent->expo.SnapshotCounters(); pp = parent->poly.SnapshotCounters();
                      pi = parent->interp.SnapshotCounters(); }
        double lo = 1e300, hi = -1e300;
        int lo_y = 0, lo_z = 0, hi_y = 0, hi_z = 0; double hi_dr = 0.;
        const TAxis* ax = expo.h_fit_ok->GetXaxis();
        const TAxis* ay = expo.h_fit_ok->GetYaxis();
        for (int iy = 1; iy <= n_pt_region_a; ++iy)
            for (int iz = 1; iz <= neta; ++iz) {
                if (route[iy - 1][iz - 1] == kNoFit) continue;   // not delivered by this struct (caller's D11 cascade)
                const double pt  = ax->GetBinCenter(iy);
                const double eta = ay->GetBinCenter(iz);
                for (int k = 0; k < 200; ++k) {
                    const double dr = DrCorrectionEvaluator::kDrMax * k / 200.0;
                    const double v  = EvalNoCount(dr, pt, eta);
                    if (v < lo) { lo = v; lo_y = iy; lo_z = iz; }
                    if (v > hi) { hi = v; hi_y = iy; hi_z = iz; hi_dr = dr; }
                }
            }
        std::cout << "     DELIVERED eps_dR over the " << n_pt_region_a * neta << " region-A cells and "
                     "all routes spans [" << lo << " (pair pT bin " << lo_y << ", |eta| group " << lo_z
                  << "), " << hi << " (pair pT bin " << hi_y << ", |eta| group " << hi_z
                  << ", dR = " << hi_dr << ")]" << std::endl;
        expo.RestoreCounters(se);
        poly.RestoreCounters(sp);
        interp.RestoreCounters(si);
        if (parent) { parent->expo.RestoreCounters(pe); parent->poly.RestoreCounters(pp);
                      parent->interp.RestoreCounters(pi); }
        if (hi > 1.0)
            std::cout << "  ** WARNING: a delivered eps_dR ABOVE 1. A 2mu4 close-by correction is "
                         "a LOSS, so eps_dR <= 1 is a physics requirement -- that cell is a fit "
                         "ARTEFACT, and w_trig = 1/(e1 e2 eps_dR) SUPPRESSES its pairs. Nothing is "
                         "clipped here; this is OPEN (mc_trigger_efficiency.md R26/R35) and must be "
                         "stated wherever the cross-section is quoted." << std::endl;
    }

private:
    // Eval without touching the counters, for the load-time scan. Region-A cells only.
    double EvalNoCount(double dr, double pair_pt, double pair_eta)
    {
        const int iy = expo.h_fit_ok->GetXaxis()->FindBin(pair_pt);
        const int iz = expo.h_fit_ok->GetYaxis()->FindBin(
            DrCorrectionEvaluator::CellLookupEta(pair_eta, expo.eta_folded));
        if (iy < 1 || iy > n_pt_region_a || iz < 1 || iz > expo.h_fit_ok->GetNbinsY()) return 1.0;
        const int r = route[iy - 1][iz - 1];
        if (r == kPoly)   return poly  .Eval(dr, pair_pt, pair_eta);
        if (r == kInterp) return interp.Eval(dr, pair_pt, pair_eta);
        if (r == kParent) return parent->EvalNoCount(dr, pair_pt, pair_eta);
        if (r == kRawStudyPoly) return poly.Eval(dr, pair_pt, pair_eta);
        return expo.Eval(dr, pair_pt, pair_eta);   // kExpo, kRawStudy
    }

    // The coarse crossx evaluator, for the kParent route. Its fit files are named by the pair-pT
    // variant in the ENVIRONMENT, so MCTRIGEFF_PAIRPT_FINE is lifted for the duration of its Load
    // only (it reads nothing env-dependent afterwards) and restored, even if the Load throws.
    void LoadParent(const DrCorrSample& cfg, bool use_tight_wp)
    {
        const char* v = gSystem->Getenv("MCTRIGEFF_PAIRPT_FINE");
        const std::string saved = v ? v : "";
        gSystem->Unsetenv("MCTRIGEFF_PAIRPT_FINE");
        std::cout << "DrCorrectionCrossxEvaluator: loading the PARENT coarse evaluator --" << std::endl;
        try {
            parent = std::make_unique<DrCorrectionCrossxEvaluator>();
            parent->Load(cfg, use_tight_wp, false);
        } catch (...) {
            gSystem->Setenv("MCTRIGEFF_PAIRPT_FINE", saved.c_str());
            throw;
        }
        gSystem->Setenv("MCTRIGEFF_PAIRPT_FINE", saved.c_str());
    }

    // The dR correction must have been derived with the mu4 eps form the caller applies (pp24:
    // the low-pT stitch, mu4_low_pt_interp_dr_fine_pt.md §2; truth space: the fit). A fit file
    // without the stamp predates the stitch = fit only. Otherwise the weight mixes a stitched
    // eps1*eps2 with a dR correction measured relative to fitted ones -- silently.
    void CheckMu4Form(const DrCorrSample& cfg, bool use_tight_wp) const
    {
        // the expected token is the one of the MC singles file the crossx applies (its fit form + whether an
        // interpolation unit applies, reco space only) -- so a stale / other-form singles file next to current dR
        // products is refused here, not silently used as the region-B SF denominator (review 2026-11-11)
        const std::string sf = DrCorrSinglesFitFile(cfg, use_tight_wp);
        std::unique_ptr<TFile> fs(TFile::Open(sf.c_str(), "READ"));
        if (!fs || fs->IsZombie()) throw std::runtime_error("DrCorrectionCrossxEvaluator: cannot open " + sf);
        const std::string want = Mu4Stitch::FileFormToken(fs.get(), !MCTrigEffBinning::IsTruth());
        for (const char* m : {DrCorrCrossxMethod(), DrCorrCrossxPolyMethod(), DrCorrCrossxFallbackMethod()}) {
            const std::string fp = DrCorrFitFile(cfg, use_tight_wp, 3, m, sign, mode);
            std::unique_ptr<TFile> f(TFile::Open(fp.c_str(), "READ"));
            if (!f || f->IsZombie())
                throw std::runtime_error("DrCorrectionCrossxEvaluator: cannot open " + fp);
            const std::string got = Mu4Stitch::ReadForm(f.get());
            if (got != want)
                throw std::runtime_error("DrCorrectionCrossxEvaluator: " + fp + " was derived with mu4 eps form '"
                    + got + "' but the applied form is '" + want + "' -- refit Step 3 with the same form");
        }
        std::cout << "DrCorrectionCrossxEvaluator: mu4 eps form of the dR fits = " << want << std::endl;
    }

    void CheckSameGrid() const
    {
        auto same = [&](const DrCorrectionEvaluator& a, const DrCorrectionEvaluator& b) {
            return a.h_fit_ok->GetNbinsX() == b.h_fit_ok->GetNbinsX() &&
                   a.h_fit_ok->GetNbinsY() == b.h_fit_ok->GetNbinsY();
        };
        if (!same(expo, poly) || !same(expo, interp))
            throw std::runtime_error(std::string("DrCorrectionCrossxEvaluator: the ")
                + DrCorrCrossxMethod() + ", " + DrCorrCrossxPolyMethod() + " and "
                + DrCorrCrossxFallbackMethod()
                + " fit files have different cell grids -- one of them is stale");
    }

    // The cell grid the fits were produced on MUST be the canonical binning. Read from ParamsSet /
    // CommonEffcyConfig; never retyped. Checked on ALL THREE files: CheckSameGrid compares only
    // bin COUNTS, so a stale file with the same number of cells but different edges would
    // otherwise correct a pair with another cell's curve -- silently, since every histogram still
    // fills (.claude/CLAUDE.md §Binnings).
    void CheckCanonicalBinning()
    {
        static const ParamsSet pms{};
        static const CommonEffcyConfig cfg{};

        // ParamsSet::pair_pt_coarse_bins DIRECTLY, not MCTrigEffPairPt::Edges(pms): the latter
        // returns the 4-bin comparison variant when MCTRIGEFF_PAIRPT_4BIN is set in the
        // environment, and a trigger-efficiency STUDY's environment variable must never be able to
        // move the cross-section's binning guard.
        std::vector<double> pt = fine_low_pt ? pms.pair_pt_reco_effcy_bins : pms.pair_pt_coarse_bins;
        std::vector<double> eta;
        eta.push_back(cfg.pair_eta_proj_ranges_coarse_incl_gap.front().first);
        for (const auto& r : cfg.pair_eta_proj_ranges_coarse_incl_gap) eta.push_back(r.second);
        // A FOLDED mode's fit file carries the |eta| group axis (0 -> eta_max), not the signed
        // 9-bin one. Built with the SAME MakeDrEtaGroups fold the fit stage used, so it cannot
        // describe a different grouping.
        if (DrCorrModeMergeEta(mode)) {
            TAxis src((int)eta.size() - 1, eta.data());
            eta = MakeDrEtaGroups(&src, true).edges;
        }

        auto check = [](const TAxis* ax, const std::vector<double>& edges, const std::string& what) {
            if (ax->GetNbins() != (int)edges.size() - 1)
                throw std::runtime_error("DrCorrectionCrossxEvaluator: the fit file has "
                    + std::to_string(ax->GetNbins()) + " " + what + " cells but the canonical "
                    "binning has " + std::to_string(edges.size() - 1)
                    + " -- stale fit file, or the wrong plateau mode");
            for (size_t i = 0; i < edges.size(); ++i) {
                const double got = (i + 1 <= (size_t)ax->GetNbins())
                                 ? ax->GetBinLowEdge(i + 1) : ax->GetBinUpEdge(ax->GetNbins());
                if (std::fabs(got - edges[i]) > 1e-6)
                    throw std::runtime_error("DrCorrectionCrossxEvaluator: " + what + " edge "
                        + std::to_string(i) + " is " + std::to_string(got)
                        + " in the fit file but " + std::to_string(edges[i])
                        + " canonically -- stale fit file");
            }
        };
        for (const DrCorrectionEvaluator* e : {&expo, &poly, &interp}) {
            check(e->h_fit_ok->GetXaxis(), pt,  "pair-pT (" + e->method + ")");
            check(e->h_fit_ok->GetYaxis(), eta, "pair-eta (" + e->method + ")");
        }
        pt_cell_edges  = pt;
        eta_cell_edges = eta;
    }
};

#endif  // DR_CORRECTION_CROSSX_EVALUATOR_H
