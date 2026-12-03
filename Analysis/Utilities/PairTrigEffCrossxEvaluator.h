#ifndef PAIR_TRIG_EFF_CROSSX_EVALUATOR_H
#define PAIR_TRIG_EFF_CROSSX_EVALUATOR_H

#include <atomic>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include <TAxis.h>
#include <TString.h>

#include "../MuonObjectsParamsAndHelpers/ParamsSet.h"
#include "../plotting_codes/trig_effcy/mc_based/dr_correction_sample_cfg.h"
#include "DrCorrectionCrossxEvaluator.h"
#include "PairTrigEffEvaluator.h"
#include "SingleMuEffEvaluator.h"

// =================================================================================================
// PairTrigEffCrossxEvaluator -- THE pp24 PER-PAIR 2mu4 TRIGGER EFFICIENCY, as the cross-section
// applies it (docs/tracking/pp24_trig_eff_hybrid_application.md, Physics Procedure §2):
//
//   pair pT in [p_lo, p_split)  REGION A:  eps_trig = eps^nc_data(1) eps^nc_data(2) eps_dR(dR; cell)
//   pair pT in [p_split, p_hi)  REGION B:  eps_trig = eps^pair_MC(cell) * SF(1) * SF(2)
//                                          SF(i) = eps^nc_data(pT_i, q_i eta_i) / eps_MC(pT_i, q_i eta_i)
//   w_trig = 1 / eps_trig
//
// with p_lo, p_split, p_hi = ParamsSet::pair_pt_coarse_bins edges 0, N-2 and N (9, 74.24, 150 GeV
// on the 8-bin axis): region B is the LAST TWO canonical coarse bins. Never retyped.
//
// REGION A is DrCorrectionCrossxEvaluator (expo primary / polynomial primary in the user-named
// forward cells / interpolation fallback / no raw tier; opposite sign; 3-group |eta^pair| fold;
// no a-priori plateau). The single-muon efficiencies are the DATA tag-and-probe turn-ons, passed
// in by the caller (they are RDF columns already).
//
// REGION B is the SINGLE-VALUE pair 2mu4 efficiency measured on the pp24 fullsim in the SIGNAL
// mass window (Utilities/PairTrigEffEvaluator.h, PURE form S1/S0) -- a PAIR-level efficiency, NOT
// a dR correction. It therefore replaces the whole eps1*eps2*eps_dR product and must never be
// multiplied by the single-muon efficiencies. Being pure MC it carries the MC/data pair
// over-efficiency (<r1 r2> = 1.27, mc_trig_eff_closure.md R1); that is removed by the product of
// the two single-muon DATA/MC SCALE FACTORS, evaluated per leg at the exact (pT, q*eta) from the
// SAME two turn-on sets the analysis already has (data T&P; MC direct = FitMCSinglesEffcy, the
// eps_MC the Step-3 inverse weighting divides by). Per pair, not cell-averaged: the user's
// decision (mc_trigeff_single_value_pair_eff.md D4) is explicitly NOT the calibrated K form.
//
// FOUR STATED LIMITATIONS, all user decisions of 2026-09-17 (doc D1-D4):
//   D1 TEMPORARY: one region-B cell ([105.53,150) x |eta| [2.0,2.2), 3 raw MC pairs) is refused by
//      the delivery gate and is served from the pT-MERGED cell of its |eta| group
//      (PairTrigEffCrossxRefusedCellFallbackMode). Revert when the requested high-pT MC arrives.
//   D2 TEMPORARY: SAME-SIGN pairs get these OPPOSITE-sign numbers (the SS cells above 74 GeV are
//      unmeasurable in the present MC). Revert to the SS series when the SS-filtered MC arrives.
//   D3: the region-B number is the SIGNAL-WINDOW one for EVERY pair, including pairs outside
//      1.08-2.9 GeV in the template-fit and generic passes (the 1-4 GeV window differs by 10-21 %).
//   D4: no raw-bin tier anywhere; a region-A cell with nothing usable throws at load time.
//
// GUARDS: the region split is checked to be a cell edge of BOTH inputs; the delivered eps_trig is
// capped at 1 (an efficiency) with the cap COUNTED; pairs outside [p_lo, p_hi) get NO pair-level
// correction (eps1*eps2 only, as before this change) and are COUNTED -- the signal region has no
// upper pair-pT cut, so a handful of pairs above 150 GeV exist and land in histogram overflow.
// =================================================================================================
// 2026-12-03 (docs/tracking/pp24_dr_fit_plateau_reach_highpt.md, user): SAME-SIGN pairs use the SAME-SIGN eps_dR fits in
// region A (dr_ss; D2 kept only for the region-B single-value numbers), and region B has a second procedure, "dr_fit":
// eps1 eps2 eps_dR(dR; cell, sign) with the high-pT fit tiers (expo -> interp), the single-value number only in a cell with
// no accepted dR curve (counted). The mode is PairTrigEffCrossxRegionBMode() unless the caller passes one (closure study).
//
// 2026-12-03 FINAL (USER D11, pp24_dr_fit_plateau_reach_highpt.md § 3f) -- region-B mode "dr_fit_cascade", the DEFAULT
// (PairTrigEffCrossxRegionBMode()). The single-value procedure above (region B, D1-D3) is OBSOLETE for the cross-section and
// is kept only as the "single_value" / "dr_fit" COMPARISON series of the MC closure. In "dr_fit_cascade":
//   eps_trig = eps1 eps2 eps_dR(dR; cell, sign) for EVERY pair in [p_lo, p_hi) (region A and B alike), where the fit serving
//   (sign s, coarse pair-pT bin, 9 signed eta^pair cell) is the FIRST ACCEPTED of
//     (1) sign s, 9-eta cell  (2) sign s, 3-|eta^pair| parent group  (3) other sign, 9-eta cell  (4) other sign, 3-|eta| parent
//   each in its own series' designated form (OS: polynomial in DrCorrCrossxPolyCells, expo elsewhere; SS: expo), interpolation
//   never; (5) none accepted: eps_dR = 1 (eps1 eps2 only), WARNING at load time + counted per pair (human attention).
//   Resolved ONCE at load time per cell; no single-value file and no MC singles (SF) are loaded.
struct PairTrigEffCrossxEvaluator {

    // ---- D11 cascade (mode "dr_fit_cascade")
    DrCorrectionCrossxEvaluator dr3, dr3_ss;        // 3-|eta^pair| parent groups, fits-only (loaded with the 9-eta grouping)
    bool cascade = false, have_3 = false;
    // src[s][iy-1][iz-1], s = 0 OS / 1 SS, on the dr grid: candidate 0..3 as above, -1 = none
    std::vector<std::vector<std::vector<int>>> src;
    int n_cells_none = 0;
    std::atomic<long long> n_src[2][5]{};           // per sign: candidates 0..3, [4] = none (eps_dR = 1)
    static const char* SrcText(int k)
    {
        static const char* t[5] = {"own sign, 9-eta cell", "own sign, 3-|eta| parent", "OTHER sign, 9-eta cell",
                                   "OTHER sign, 3-|eta| parent", "NONE (eps_dR = 1)"};
        return t[(k < 0 || k > 3) ? 4 : k];
    }
    DrCorrectionCrossxEvaluator* Candidate(bool ss, int k)
    {
        switch (k) {
            case 0: return ss ? &dr_ss : &dr;
            case 1: return have_3 ? (ss ? &dr3_ss : &dr3) : nullptr;
            case 2: return ss ? &dr : &dr_ss;
            case 3: return have_3 ? (ss ? &dr3 : &dr3_ss) : nullptr;
        }
        return nullptr;
    }
    // The resolved source of a pair's cell (for plots / census): -1 = none or outside the grid.
    int SourceOf(bool ss, double pair_pt, double pair_eta) const
    {
        if (!cascade) return -1;
        const TAxis* ax = dr.expo.h_fit_ok->GetXaxis();
        const TAxis* ay = dr.expo.h_fit_ok->GetYaxis();
        const int iy = ax->FindBin(pair_pt);
        const int iz = ay->FindBin(DrCorrectionEvaluator::CellLookupEta(pair_eta, dr.expo.eta_folded));
        if (iy < 1 || iy > ax->GetNbins() || iz < 1 || iz > ay->GetNbins()) return -1;
        return src[ss ? 1 : 0][iy - 1][iz - 1];
    }

    DrCorrectionCrossxEvaluator dr;                 // region A (and region B in mode "dr_fit"), opposite sign
    DrCorrectionCrossxEvaluator dr_ss;              // the same, same sign (not loaded on the fine low-pT closure grid)
    bool have_ss = false;
    std::string regb_mode;
    PairTrigEffEvaluator        sv;                 // region B, the nominal (un-merged) cells
    PairTrigEffEvaluator        sv_fallback;        // region B, D1 -- loaded only if configured
    bool                        have_fallback = false;
    SingleMuEffEvaluator        eps_mc;             // for the SF

    double p_lo = 0., p_split = 0., p_hi = 0.;
    int    n_pt_total = 0;                          // N
    // Region-B routing, decided ONCE at load time, indexed [pt bin - (N-2) - 1][eta group - 1]:
    // 0 = nominal cell, 1 = the D1 merged fallback.
    std::vector<std::vector<int>> route_b;
    // D1 is a decision about ONE named cell (doc §3c: "Any other refusal THROWS"). More than one
    // refused cell means the single-value file changed underneath this configuration, and the
    // user must re-decide rather than have the merged cell quietly serve a second one.
    static constexpr int kMaxFallbackCells = 1;
    int n_cells_fallback = 0;

    // ATOMIC: Eval() runs inside RDF lambdas under ImplicitMT.
    std::atomic<long long> n_eval{0}, n_a{0}, n_b{0}, n_b_fallback{0}, n_outside{0}, n_cap{0};
    std::atomic<long long> n_ss{0}, n_b_dr{0}, n_b_dr_sv_fallback{0};

    // `fine_low_pt`: region A on the fine low-pT pair-pT grid (MC closure ONLY, MCTRIGEFF_PAIRPT_FINE;
    // docs/tracking/mu4_low_pt_interp_dr_fine_pt.md §3d). Region B is unchanged either way.
    // `dr_mode`: the eps_dR cell grouping of region A -- the crossx's DrCorrCrossxMode() ("nocorr_9eta", 9 signed eta^pair
    // cells, since 2026-11-15 D50), or the 3-|eta^pair| fold DrCorrCrossxAltMode() ("nocorr", COMPARISON, MC closure only).
    void Load(const DrCorrSample& cfg, bool use_tight_wp, bool fine_low_pt = false,
              const std::string& dr_mode = DrCorrCrossxMode(),
              const std::string& regb_mode_in = PairTrigEffCrossxRegionBMode())
    {
        regb_mode = regb_mode_in;
        if (!PairTrigEffIsRegionBMode(regb_mode))
            throw std::runtime_error("PairTrigEffCrossxEvaluator: unknown region-B mode '" + regb_mode + "'");
        cascade = (regb_mode == "dr_fit_cascade");
        if (cascade && fine_low_pt)
            throw std::runtime_error("PairTrigEffCrossxEvaluator: the D11 cascade is defined on the canonical coarse pair-pT grid "
                                     "only (the fine low-pT closure uses a legacy region-B mode)");
        const bool regb_dr = (regb_mode == "dr_fit") || cascade;
        static const ParamsSet pms{};
        const std::vector<double>& e = pms.pair_pt_coarse_bins;
        n_pt_total = (int)e.size() - 1;
        if (n_pt_total < 3)
            throw std::runtime_error("PairTrigEffCrossxEvaluator: pair_pt_coarse_bins has fewer than 3 bins");
        p_lo = e.front(); p_split = e[n_pt_total - 2]; p_hi = e.back();

        // ---- region A
        dr.Load(cfg, use_tight_wp, fine_low_pt, dr_mode, DrCorrCrossxSignFor(false), regb_dr, cascade);
        have_ss = !fine_low_pt;
        if (have_ss) dr_ss.Load(cfg, use_tight_wp, fine_low_pt, dr_mode, DrCorrCrossxSignFor(true), regb_dr, cascade);
        // D11: the 3-|eta^pair| parent groups are a live input when the applied grouping is the 9-eta one
        have_3 = cascade && dr_mode == DrCorrCrossxMode() && DrCorrCrossxMode() != std::string(DrCorrCrossxAltMode());
        if (have_3) {
            dr3   .Load(cfg, use_tight_wp, false, DrCorrCrossxAltMode(), DrCorrCrossxSignFor(false), true, true);
            dr3_ss.Load(cfg, use_tight_wp, false, DrCorrCrossxAltMode(), DrCorrCrossxSignFor(true),  true, true);
        }
        for (const DrCorrectionCrossxEvaluator* d : {&dr, &dr_ss}) {
            if (d == &dr_ss && !have_ss) continue;
            if ((!fine_low_pt && d->n_pt_region_a != n_pt_total - 2) ||
                std::fabs(d->pt_cell_edges[d->n_pt_region_a] - p_split) > 1e-6)
                throw std::runtime_error("PairTrigEffCrossxEvaluator: the dR cascade's region A does not end "
                                         "at the canonical split edge -- stale fit file");
        }
        if (cascade) { ResolveCascade(cfg); return; }   // D11: no single-value file, no MC singles

        // ---- region B
        const std::string sv_file = PairTrigEff::FileName(cfg.sample_dir, cfg.mc_label,
                                                          DrCorrWpSuffix(use_tight_wp));
        sv.Load(sv_file, PairTrigEffCrossxSign(), PairTrigEffCrossxWindow(),
                PairTrigEffEvaluator::ApplyForm::kPure, PairTrigEffCrossxMode());
        const std::string fb_mode = PairTrigEffCrossxRefusedCellFallbackMode();
        have_fallback = !fb_mode.empty();
        if (have_fallback)
            sv_fallback.Load(sv_file, PairTrigEffCrossxSign(), PairTrigEffCrossxWindow(),
                             PairTrigEffEvaluator::ApplyForm::kPure, fb_mode);
        // The single-value file's pair-pT axis is ParamsSet::pair_pt_coarse_bins (checked inside
        // its loader), so the split edge is one of its edges by construction; the first DELIVERED
        // bin of that file must not lie above region B's first bin, or region B would be refused
        // wholesale.
        {
            const TAxis* ax = sv.Hist()->GetXaxis();
            const int first_b = ax->FindFixBin(p_split);      // bins are [lo, hi): the bin STARTING at the split
            if (first_b != n_pt_total - 1 || std::fabs(ax->GetBinLowEdge(first_b) - p_split) > 1e-6)
                throw std::runtime_error("PairTrigEffCrossxEvaluator: the region split " + std::to_string(p_split)
                    + " is not a cell edge of the single-value file");
            if (PairTrigEff::FirstDeliveredPtBin(PairTrigEffCrossxMode()) > first_b)
                throw std::runtime_error("PairTrigEffCrossxEvaluator: the single-value file delivers from bin "
                    + std::to_string(PairTrigEff::FirstDeliveredPtBin(PairTrigEffCrossxMode()))
                    + " but region B starts at bin " + std::to_string(first_b));
        }

        // ---- the MC single-muon efficiency for the SF
        // SF denominator: eps_MC as applied in the MC chain (default form; D36 interpolation units in reco space, truth space
        // keeps the fit); its form is checked against the dR products by DrCorrectionCrossxEvaluator::CheckMu4Form.
        eps_mc.Load(SingleMuEffEvaluator::Src::kMCDirect, DrCorrSinglesFitFile(cfg, use_tight_wp),
                    !MCTrigEffBinning::IsTruth());

        // ---- region-B census: every cell either delivered, served by the D1 fallback, or a throw.
        const TAxis* ax = sv.Hist()->GetXaxis();
        const TAxis* ay = sv.Hist()->GetYaxis();
        const int neta = ay->GetNbins();
        route_b.assign(2, std::vector<int>(neta, 0));
        std::cout << "PairTrigEffCrossxEvaluator [" << cfg.mc_label << "]: region A = [" << p_lo << ", "
                  << p_split << ") GeV (dR procedure), region B = [" << p_split << ", " << p_hi
                  << ") GeV (single-value pair efficiency x SF1 x SF2, " << sv.Describe() << ")" << std::endl;
        for (int k = 0; k < 2; ++k) {
            const int ix = n_pt_total - 1 + k;             // 1-based bin of region B
            const double pt = ax->GetBinCenter(ix);
            for (int iz = 1; iz <= neta; ++iz) {
                const double eta = ay->GetBinCenter(iz);
                const std::string cell = Form("pair pT [%g,%g) x |eta^pair| [%g,%g)",
                                              ax->GetBinLowEdge(ix), ax->GetBinUpEdge(ix),
                                              ay->GetBinLowEdge(iz), ay->GetBinUpEdge(iz));
                const auto st = sv.Status(pt, eta);
                if (st == PairTrigEffEvaluator::Reject::kDelivered) {
                    std::cout << "  cell " << cell << ": eps^pair = " << sv.Eval(pt, eta) << " +- "
                              << sv.Error(pt, eta) << " (" << sv.NRawPass(pt, eta) << " / "
                              << sv.NRaw(pt, eta) << " raw pairs)" << std::endl;
                    continue;
                }
                if (have_fallback && sv_fallback.Covered(pt, eta)) {
                    route_b[k][iz - 1] = 1;
                    if (++n_cells_fallback > kMaxFallbackCells)
                        throw std::runtime_error("PairTrigEffCrossxEvaluator: a SECOND region-B cell ("
                            + cell + ") is refused by the delivery gate. The D1 fallback is a "
                            "user decision about exactly one cell -- the single-value file has "
                            "changed; re-decide (docs/tracking/pp24_trig_eff_hybrid_application.md D1).");
                    std::cout << "  ** cell " << cell << ": REFUSED by the delivery gate ("
                              << PairTrigEffEvaluator::StatusText(st) << ", " << sv.NRaw(pt, eta)
                              << " raw pairs) -> TEMPORARY D1 fallback to the '" << fb_mode
                              << "' cell of this |eta| group: eps^pair = " << sv_fallback.Eval(pt, eta)
                              << " +- " << sv_fallback.Error(pt, eta) << " (" << sv_fallback.NRawPass(pt, eta)
                              << " / " << sv_fallback.NRaw(pt, eta) << " raw pairs). Revert when the "
                                 "requested high-pT MC statistics arrive." << std::endl;
                    continue;
                }
                throw std::runtime_error("PairTrigEffCrossxEvaluator: region-B cell " + cell
                    + " is not delivered (" + PairTrigEffEvaluator::StatusText(st) + ")"
                    + (have_fallback ? " and the '" + fb_mode + "' fallback cell is not delivered either"
                                     : " and no fallback is configured")
                    + " -- the cross-section cannot be corrected there.");
            }
        }
    }

    // eps_trig^pair for one pair. `e1d`/`e2d` are the DATA single-muon turn-ons the caller already
    // evaluated (RDF columns effcy1/effcy2); the leg kinematics are needed for the MC twin.
    double Eval(double dr_, double pair_pt, double pair_eta, double e1d, double e2d,
                float pt1, float eta1, int q1, float pt2, float eta2, int q2)
    {
        ++n_eval;
        if (!(pair_pt >= p_lo && pair_pt < p_hi)) {
            // No cell covers the pair: no PAIR-level correction, singles product only (the
            // behaviour every pair outside the coarse grid had before this change). Counted.
            ++n_outside;
            return e1d * e2d;
        }
        double v;
        const bool ss = (q1 * q2 > 0);
        if (cascade) {
            if (ss) ++n_ss;
            if (pair_pt < p_split) ++n_a; else { ++n_b; ++n_b_dr; }
            const int k = SourceOf(ss, pair_pt, pair_eta);
            if (k == -1 && !InGrid(pair_pt, pair_eta)) { ++n_outside; return e1d * e2d; }   // |eta^pair| outside the cells
            ++n_src[ss ? 1 : 0][k < 0 ? 4 : k];
            v = (k < 0) ? e1d * e2d : e1d * e2d * Candidate(ss, k)->Eval(dr_, pair_pt, pair_eta);
            if (v > 1.0) { v = 1.0; ++n_cap; }
            return v;
        }
        if (ss) {
            ++n_ss;
            if (!have_ss)
                throw std::runtime_error("PairTrigEffCrossxEvaluator: same-sign pair on the fine low-pT grid, which has no "
                                         "same-sign dR fits");
        }
        DrCorrectionCrossxEvaluator& d = ss ? dr_ss : dr;
        if (pair_pt < p_split) {
            ++n_a;
            v = e1d * e2d * d.Eval(dr_, pair_pt, pair_eta);
        } else if (regb_mode == "dr_fit" && d.HasRegionBCurve(pair_pt, pair_eta)) {
            ++n_b; ++n_b_dr;
            v = e1d * e2d * d.Eval(dr_, pair_pt, pair_eta);
        } else {
            ++n_b;
            if (regb_mode == "dr_fit") ++n_b_dr_sv_fallback;
            const int ix = sv.Hist()->GetXaxis()->FindFixBin(pair_pt);
            const int iz = sv.Hist()->GetYaxis()->FindFixBin(std::fabs(pair_eta));
            const int k  = ix - (n_pt_total - 1);
            // The |eta^pair| < 2.2 pair-level fiducial cut puts every selected pair inside the
            // group axis; a pair outside it has no cell and no correction was ever defined for it.
            if (k < 0 || k > 1 || iz < 1 || iz > (int)route_b[0].size()) { ++n_outside; return e1d * e2d; }
            const bool fb = route_b[k][iz - 1] == 1;
            if (fb) ++n_b_fallback;
            const double eps_pair = fb ? sv_fallback.Eval(pair_pt, pair_eta) : sv.Eval(pair_pt, pair_eta);
            // Numerator and denominator are evaluated by their own conventions: the data turn-on
            // (caller) is the TFormula at the exact pT, uncapped in pT, cap 1, floor 0.01; the MC
            // twin clamps pT into its fit range [4.5, 60], cap 1, floor 0.02. Measured effect for
            // legs above 60 GeV: <= 1 % per leg (doc R5); floors never active (legs >= 4.5 GeV).
            const double sf1 = e1d / eps_mc.Eval(pt1, eta1, q1);
            const double sf2 = e2d / eps_mc.Eval(pt2, eta2, q2);
            v = eps_pair * sf1 * sf2;
        }
        if (v > 1.0) { v = 1.0; ++n_cap; }
        return v;
    }

    void PrintStats()
    {
        const long long N = n_eval;
        auto pct = [&](long long n) { return N ? 100.0 * n / N : 0.0; };
        std::cout << "PairTrigEffCrossxEvaluator: " << N << " evaluations -- region A " << n_a << " ("
                  << pct(n_a) << "%), region B " << n_b << " (" << pct(n_b) << "%; of which "
                  << n_b_fallback << " on the TEMPORARY D1 pT-merged fallback cell), "
                  << n_outside << " outside [" << p_lo << ", " << p_hi << ") GeV or the |eta| groups ("
                  << pct(n_outside) << "%, singles product only), " << n_cap
                  << " capped at eps_trig = 1 (" << pct(n_cap) << "%)" << std::endl;
        std::cout << "PairTrigEffCrossxEvaluator: region-B mode '" << regb_mode << "'; same-sign pairs " << n_ss
                  << " (region A on the same-sign dR fits); region B on dR fits " << n_b_dr
                  << ", on the single-value fallback in dR mode " << n_b_dr_sv_fallback << std::endl;
        if (cascade) {
            for (int s = 0; s < 2; ++s) {
                std::cout << "PairTrigEffCrossxEvaluator D11 cascade, " << (s ? "same" : "opposite") << "-sign pairs:";
                for (int k = 0; k < 5; ++k) std::cout << " [" << SrcText(k) << "] " << n_src[s][k];
                std::cout << std::endl;
            }
            long long nn = n_src[0][4] + n_src[1][4];
            if (nn > 0)
                std::cout << "  ** WARNING: " << nn << " pairs got NO dR correction (no accepted fit for either sign or "
                             "grouping) -- requires human attention (pp24_dr_fit_plateau_reach_highpt.md D11)" << std::endl;
        }
        dr.PrintStats();
        if (have_ss) dr_ss.PrintStats();
        if (have_3) { dr3.PrintStats(); dr3_ss.PrintStats(); }
        if (!cascade) eps_mc.PrintStats("region-B SF denominator");
    }

private:
    bool InGrid(double pair_pt, double pair_eta) const
    {
        const TAxis* ax = dr.expo.h_fit_ok->GetXaxis();
        const TAxis* ay = dr.expo.h_fit_ok->GetYaxis();
        const int iy = ax->FindBin(pair_pt);
        const int iz = ay->FindBin(DrCorrectionEvaluator::CellLookupEta(pair_eta, dr.expo.eta_folded));
        return iy >= 1 && iy <= ax->GetNbins() && iz >= 1 && iz <= ay->GetNbins();
    }

    // D11: resolve every (sign, pair-pT bin, eta^pair cell) of the applied grid ONCE, print the non-default routes.
    void ResolveCascade(const DrCorrSample& cfg)
    {
        const TAxis* ax = dr.expo.h_fit_ok->GetXaxis();
        const TAxis* ay = dr.expo.h_fit_ok->GetYaxis();
        const int npt = ax->GetNbins(), neta = ay->GetNbins();
        if (npt != n_pt_total)
            throw std::runtime_error("PairTrigEffCrossxEvaluator: the dR grid has " + std::to_string(npt)
                                     + " pair-pT bins, the canonical axis " + std::to_string(n_pt_total));
        src.assign(2, std::vector<std::vector<int>>(npt, std::vector<int>(neta, -1)));
        n_cells_none = 0;
        int n_moved[2] = {0, 0};
        std::cout << "PairTrigEffCrossxEvaluator [" << cfg.mc_label << "]: D11 dR-fit cascade over [" << p_lo << ", " << p_hi
                  << ") GeV (region A and B), grouping '" << dr.mode << "'" << (have_3 ? " -> 3-|eta^pair| parents '"
                  + std::string(DrCorrCrossxAltMode()) + "'" : "") << " -> other sign; no single-value, no interpolation" << std::endl;
        for (int s = 0; s < 2; ++s)
            for (int iy = 1; iy <= npt; ++iy)
                for (int iz = 1; iz <= neta; ++iz) {
                    const double pt = ax->GetBinCenter(iy), eta = ay->GetBinCenter(iz);
                    int k = -1;
                    for (int c = 0; c < 4 && k < 0; ++c) {
                        DrCorrectionCrossxEvaluator* e = Candidate(s == 1, c);
                        if (e && e->HasFit(pt, eta)) k = c;
                    }
                    src[s][iy - 1][iz - 1] = k;
                    if (k == 0) continue;
                    ++n_moved[s];
                    const std::string cell = Form("%s pair pT [%g,%g) x eta^pair [%g,%g)", s ? "SS" : "OS",
                                                  ax->GetBinLowEdge(iy), ax->GetBinUpEdge(iy),
                                                  ay->GetBinLowEdge(iz), ay->GetBinUpEdge(iz));
                    if (k < 0) {
                        ++n_cells_none;
                        std::cout << "  ** WARNING: " << cell << ": NO accepted dR fit for either sign or grouping -> eps_dR = 1 "
                                     "(REQUIRES HUMAN ATTENTION, D11)" << std::endl;
                    } else {
                        std::cout << "  ** " << cell << ": own 9-eta fit not accepted -> " << SrcText(k) << " ("
                                  << Candidate(s == 1, k)->FormAt(pt, eta) << ")" << std::endl;
                    }
                }
        std::cout << "PairTrigEffCrossxEvaluator: D11 cascade resolved " << 2 * npt * neta << " cells -- OS " << n_moved[0]
                  << " / SS " << n_moved[1] << " off their own 9-eta fit, " << n_cells_none << " with NO fit" << std::endl;
    }
public:
};

#endif  // PAIR_TRIG_EFF_CROSSX_EVALUATOR_H
