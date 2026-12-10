#ifndef DR_CORRECTION_APPLY_H
#define DR_CORRECTION_APPLY_H

#include <algorithm>
#include <atomic>
#include <cmath>
#include <iostream>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include <TAxis.h>
#include <TF1.h>
#include <TFile.h>
#include <TGraph.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TH3D.h>
#include <TString.h>

#include "dr_correction_sample_cfg.h"
#include "dr_correction_ratio.h"
#include "dr_correction_cell_groups.h"
#include "../../../RDFBasedHistFilling/CommonEffcyConfig.h"
#include "../../../MuonObjectsParamsAndHelpers/ParamsSet.h"

// =================================================================================================
// APPLYING eps_dR: turn the per-(pair pT, pair eta) Step-3 fits into a number for ONE pair.
//
// This is the CONSUMER side of fit_dr_corrections.cxx. The fit stage measures and fits; this reads
// the persisted result back and answers "what is eps_dR for a pair at this dR, in this cell?".
//
// THE FORM APPLIED (user, 2026-08-13; docs/tracking/mc_trig_eff_closure.md §3.2):
//
//     eps_dR(dR) = f_cell(dR)              for dR <  1
//     eps_dR(dR) = f_cell(1)                for dR >= 1
//
// (user 2026-11-06, docs/tracking/mu4_fine_q_eta_no_dr_scale.md §2.) Until then the curve was divided
// by its baseline C and set to 1 above dR = 1. That was wrong: with C != 1 the division moves the
// whole dR < 1 curve away from the measured ratio and biases the closure (C = 1.126 gave a closure
// above 1 at 25.8-36.7 GeV, |eta^pair| 2-2.2). C stays in this file only as a fit-sanity screen.
//
// taken from the NO-PLATEAU-CORRECTION fit, whose shape f(dR) = C + A exp[-(dR/lambda)^p] carries
// its own free asymptote C determined by the dR < 1 data alone. Holding f(1) flat above dR = 1
// keeps the correction continuous there.
//
// THE THREE CURVE FLAVOURS THIS STRUCT CAN DELIVER (one per `method`), all in the SAME form
// f(dR), so a cascade can put them in one chain without special-casing any of them:
//   `expo`           f = C + A exp[-(dR/lambda)^p]          C = the fitted free asymptote
//   `polyu_fixedRp`  f = C + u^2[A + a3(u-1) + a4(u^2-1)]   C = the fitted free asymptote
//                    (the same quartic as C + a2 u^2 + a3 u^3 + a4 u^4, with
//                    a2 = A - a3 - a4; carried in A = f(0)-C since 2026-09-08 so the
//                    Step-3 restriction f(0) <= C is a limit on one parameter)
//   `interp`         linear interpolation through the measured points below R_p, FLAT at the last
//                    measured knot above it (fit_dr_corrections.cxx's `flat_val`)
//                                                          C = that flat-branch value
// The interpolation was added 2026-08-24 (user; docs/tracking/mc_trigeff_dr_binning_approaches.md
// §PP-3) because it is the third tier of the delivered cascade, REPLACING the raw-bin placeholder
// below. It is one of the three resolutions mc_trigger_efficiency.md R26 names ("per-cell
// interpolation"), and it enters on exactly the same footing as the two fits: a curve with
// its own flat branch. It carries no parameter errors, so its baseline screen is
// DrCorrPlateauUsable(C, 0) -- i.e. the "is C a sane normalization?" half of the test, which is
// the only half that is defined without an error.
//
// WHICH VARIANT pp24 CROSSX APPLIES (user, 2026-09-17; named in dr_correction_sample_cfg.h so no
// consumer retypes it): plateau mode DrCorrCrossxMode() = `nocorr_9eta` since 2026-11-15 (D50; the no-plateau-correction
// fit on the 9 signed eta^pair cells; until then `nocorr`, the 3-group |eta^pair| fold, now DrCorrCrossxAltMode()), series `os` =
// DrCorrCrossxSign(), primary `expo` = DrCorrCrossxMethod() with `polyu_fixedRp` primary in three
// named forward cells and `interp` as the ONLY fallback -- and ONLY in coarse pair-pT bins 1..N-2;
// the last two bins are served by the single-value pair efficiency instead
// (Utilities/PairTrigEffCrossxEvaluator.h, docs/tracking/pp24_trig_eff_hybrid_application.md).
// The raw-bin placeholder below is therefore UNREACHABLE from the cross-section; it remains for
// the MC closure. Load() takes the plateau mode as a REQUIRED argument (2026-10-15: the token
// "nocorr" changed meaning, so a default would silently move a caller between the 3-bin fold and
// the 9-bin reference).
//
// WHY THE NO-PLATEAU-CORRECTION VARIANT and not the nominal plateau-normalized one: the measured
// eps_dR carries structure out to large dR, worst in the pair-eta bins that enclose the detector
// gap, so the far-away [2, 3.5] plateau is not necessarily the right baseline for the small-dR
// region the correction is about (mc_trigger_efficiency.md R27: one cell has C = 0.849 +- 0.013
// against a plateau of 0.997 -- a 15% difference in exactly that region).
//
// ---------------------------------------------------------------------------------------------
// ⚠ TEMPORARY PLACEHOLDER -- THE RAW-BIN FALLBACK. A cell whose fit was REJECTED
// (h_step3_fit_ok == 0) falls back to the RAW MEASURED eps_dR of that cell:
//
//     eps_dR(dR) = eps_dR^raw(bin containing dR) ,  dR < 1 ; the last bin's value above
//
// C_raw (its mean over dR in [0.5, 1.0]) no longer divides it and is only reported.
//
// THIS IS A STOP-GAP, NOT THE FINAL SOLUTION. It exists only so the closure can be produced at all
// while mc_trigger_efficiency.md R26 is OPEN and awaiting a user decision (both parametric fit
// forms fail badly in a substantial minority of cells, and `usable` carries no chi2 term, so a
// badly-fitted cell is published as fit_ok = 1 while some perfectly measurable cells are rejected).
// Once R26 is decided -- a chi2 screen in `usable`, per-cell interpolation, or a fit form that can
// describe the measured shape -- this branch must be REPLACED, not extended.
// ---------------------------------------------------------------------------------------------
//
// Guards: dR is clamped into the stored TF1 range before evaluation (a TF1 read back from a file
// returns 0 outside it -- pp_trig_eff_highpt_jump.md), and the returned correction is floored at
// kMinCorr and capped at kMaxCorr with every firing COUNTED and printed. A correction <= 0 would
// flip the sign of a per-pair weight; a silent clamp would hide it.
//
// THE BASELINE SCREEN. `fit_ok == 1` is necessary but NOT sufficient here: it says the fit
// converged and is positive, and it carries no chi2 term (parent doc R26, OPEN). C is the cell's
// fitted level, so it keeps, as a fit-sanity test, the repo's existing unusable-normalization screen
// `DrCorrPlateauUsable(C, err_C)` on top -- the same test, for the same reason, that
// dr_correction_sample_cfg.h applies to a measured plateau. A cell that fails it is NOT silently
// used: it is announced and falls through to the raw-bin placeholder.
// =================================================================================================
// THE acceptance of one cell fit of a FIT-ONLY sample (Pb+Pb overlay FULL; D15 + D16): fit_ok = 1, a stored TF1, the fitted
// baseline C usable (DrCorrPlateauUsable on C and its error; the free baseline is the LAST parameter) and the D16 GoF p-value
// >= kDrCorrFitMinPValue on the cell's own fitted points. No C / measured-plateau screen (D15). Shared by
// DrCorrectionEvaluator (which applies it) and the D18 plotter (accepted fit drawn, rejected cell = points only), so the
// figures and the closure cannot disagree about which cells carry a correction. `why` = the rejection reason ("" if accepted).
inline bool DrCorrFitOnlyCellAccepted(double fit_ok, const TF1* f, const TGraphErrors* g, std::string* why = nullptr)
{
    auto r = [&](const char* w) { if (why) *why = w; return false; };
    if (why) why->clear();
    if (!(fit_ok > 0.5)) return r("fit_ok = 0");
    if (!f || f->GetNpar() < 1) return r("no TF1 stored");
    const int ip = f->GetNpar() - 1;
    if (!DrCorrPlateauUsable(f->GetParameter(ip), f->GetParError(ip))) return r("baseline C unusable");
    const double p = DrCorrFitPValue(f, g);
    if (p >= 0. && p < kDrCorrFitMinPValue) return r("GoF p < 1e-3");
    return true;
}

struct DrCorrectionEvaluator {

    // Beyond this dR no correction is measured and none is assumed. MUST equal the fit domain's
    // upper edge (kFitHi in fit_dr_corrections.cxx) -- the fits contain no information above it.
    static constexpr double kDrMax   = 1.0;
    static constexpr double kMinCorr = 0.02;   // a trigger correction can never be <= 0
    static constexpr double kMaxCorr = 5.0;    // pathology guard, not a physics choice

    struct Cell {
        TF1*    fit   = nullptr;   // parametric methods; owned by the open TFile
        TGraph* knots = nullptr;   // `interp`; owned by the open TFile
        double  C     = 0.;        // the baseline of whichever of the two is set (see the header)
        TH1D*   raw   = nullptr;   // TEMPORARY PLACEHOLDER: raw measured eps_dR of this cell
        double  C_raw = 0.;        // its dR in [0.5, 1.0] mean
        // "does this cell deliver a measured CURVE?" -- the question every cascade branches on.
        bool HasCurve() const { return fit != nullptr || knots != nullptr; }
    };

    std::vector<std::vector<Cell>> cells;      // [iy-1][iz-1]
    std::unique_ptr<TH2D> h_fit_ok;            // also supplies the cell axes
    std::unique_ptr<TH2D> h_plateau;           // the cell's OWN measured plateau; screens C
    // pp24_dr_fit_plateau_reach_highpt.md §3c/§3d (D4): high-pT tier of each cell (0 = region-A fit, 1/2/3 = H1/H2/H3,
    // -1 = none); absent in older files / other methods. A tier cell is NOT screened against the measured dR 2-3.5
    // plateau (unpopulated above the region split, pp24_mc_effs_rerun_additional_samples.md R2/R5).
    std::unique_ptr<TH2D> h_hipt_tier;
    int HiPtTier(int iy, int iz) const { return h_hipt_tier ? (int)std::lround(h_hipt_tier->GetBinContent(iy, iz)) : 0; }
    int n_cells_tier_screen_skipped = 0;
    std::string method, sign, label, mode;
    // Step 3 (cross / 2mu4 term, DEFAULT) or Step 4 (single leg, eps_dR^single). Step 4 is read with the SAME
    // no-plateau-correction convention as Step 3 (raw f, flat f(1) above dR = 1); used by the Pb+Pb union closure
    // (docs/tracking/pbpb_overlay_full_efficiencies.md, 2026-11-13). pp consumers never pass it.
    int step = 3;
    // Set from DrCorrModeMergeEta(mode) at Load() time. A folded |eta| grouping's Y axis (of
    // h_fit_ok) runs 0 -> eta_max, NOT -eta_max -> eta_max, so Eval() below must look the cell up
    // by |pair_eta|, never by the signed value -- a signed lookup on that axis would send every
    // negative-eta pair to the underflow bin and silently deliver eps_dR = 1 (no correction) to
    // half the sample.
    bool eta_folded = false;

    // ATOMIC (2026-09-17): Eval() runs inside RDF lambdas under ImplicitMT (the crossx and the
    // closure); plain ++ lost ~0.4 % of the counts (outer atomic census 1250918 vs inner 1245904)
    // and made the "0 floored / 0 capped / 0 outside (must be 0)" guards untrustworthy. The
    // delivered values were never affected (const TF1 / histogram reads).
    std::atomic<long long> n_eval{0}, n_flat{0}, n_fit{0}, n_raw{0}, n_rawempty{0}, n_none{0};
    std::atomic<long long> n_floor{0}, n_cap{0}, n_outside{0};
    // Per-CELL census (as opposed to per-evaluation), so a consumer of the output file can be told
    // how much of the map is a placeholder rather than a fit.
    int n_cells_fitted = 0, n_cells_raw = 0, n_cells_dead = 0;
    int n_cells_bad_C  = 0;   // fit_ok = 1 but the fitted baseline C failed the screen
    int n_cells_screen_skipped = 0;   // ACCEPTED with the C/plateau screen skipped (pp, imprecise plateau, D49)
    int n_cells_gof_rejected = 0;     // D16: fit p-value < kDrCorrFitMinPValue (fit-only samples)
    int n_cells_fit_only_unity = 0;   // D15 (Pb+Pb overlay FULL): no accepted fit -> eps_dR = 1 (no raw / interp fallback)
    // Extrema of the DELIVERED correction over the accepted cells (reported, not screened).
    double max_corr = -1e300, min_corr = 1e300;
    int max_corr_iy = 0, max_corr_iz = 0, min_corr_iy = 0, min_corr_iz = 0;

    // ------------------------------------------------------------------ construction
    // `sign` is the series token ("os" for opposite sign). `plateau_mode` must be one of the
    // NO-PLATEAU-CORRECTION modes -- the applied form above is defined in terms of the FREE
    // baseline C, which only those fits have:
    //   "nocorr"       the 9 pair-eta bins merged into 3 sign-independent |eta^pair| bins:
    //                  |eta| < 1.0 (barrel), 1.0 <= |eta| < 2.0 and 2.0 <= |eta| < the source
    //                  axis's top edge (2.2 since 2026-09-07, tracking
    //                  ParamsSet::pair_eta_fiducial_max; see dr_correction_cell_groups.h). Eval()
    //                  below looks the cell up by |pair_eta| whenever this mode is loaded. This is
    //                  the pp24 crossx variant (DrCorrCrossxMode()); until 2026-10-15 it was called
    //                  "nocorr_etamerge".
    //   "nocorr_9eta"  the same fit on the un-merged 9 pair-eta cells (the reference of the
    //                  2-approach closure comparison in
    //                  docs/tracking/mc_trigeff_dr_binning_approaches.md); until 2026-10-15 it was
    //                  called "nocorr".
    // The last-two-pair-pT-bins merge ("*_ptmerge" dR modes) was REMOVED 2026-10-15 (user).
    // plateau_mode has NO default: the meaning of "nocorr" changed on 2026-10-15 and a default
    // would silently move a caller from one correction to the other.
    void Load(const DrCorrSample& cfg, bool use_tight_wp, const std::string& method_in,
              const std::string& sign_in, const std::string& plateau_mode, int step_in = 3)
    {
        if (step_in != 3 && step_in != 4) throw std::runtime_error("DrCorrectionEvaluator: step must be 3 or 4");
        step = step_in;
        method = method_in;
        sign   = sign_in;
        mode   = plateau_mode;
        label  = cfg.mc_label;
        eta_folded = DrCorrModeMergeEta(plateau_mode);

        if (DrCorrModeMergePt(plateau_mode))   // D18: the pT-integrated mode is a same-sign STUDY, never applied
            throw std::runtime_error("DrCorrectionEvaluator: plateau mode '" + plateau_mode + "' is the pair-pT-integrated "
                                     "same-sign study (D18) -- it is never applied");
        if (!DrCorrModeNoPlateau(plateau_mode))
            throw std::runtime_error("DrCorrectionEvaluator: plateau mode '" + plateau_mode +
                                     "' has no free baseline C, so its baseline screen is undefined "
                                     "for it. Use 'nocorr' or 'nocorr_9eta'.");

        const std::string fit_path =
            DrCorrFitFile(cfg, use_tight_wp, step, method, sign, plateau_mode);
        TFile* ff = TFile::Open(fit_path.c_str(), "READ");
        if (!ff || ff->IsZombie())
            throw std::runtime_error("DrCorrectionEvaluator: cannot open " + fit_path +
                                     " -- run fit_dr_corrections with plateau mode '"
                                     + plateau_mode + "' and sign '" + sign + "' first");
        MCTrigEffBinning::CheckStamp(ff, "DrCorrectionEvaluator fit file");

        auto* ok = dynamic_cast<TH2D*>(ff->Get(Form("h_step%d_fit_ok", step)));
        if (!ok)
            throw std::runtime_error("DrCorrectionEvaluator: no h_stepN_fit_ok in " + fit_path);
        h_fit_ok.reset(static_cast<TH2D*>(ok->Clone("h_fit_ok_clone")));
        h_fit_ok->SetDirectory(nullptr);

        // The cell's OWN MEASURED plateau, written by the fit stage beside fit_ok. It is the
        // reference the fitted baseline C is screened against below (user decision 2026-09-10).
        // Absent only in a fit file older than that stage, in which case the ratio screen is
        // skipped rather than guessed -- see the comment at the screen itself.
        auto* plat_h = dynamic_cast<TH2D*>(ff->Get(Form("h_step%d_plateau", step)));
        if (plat_h) {
            h_plateau.reset(static_cast<TH2D*>(plat_h->Clone("h_plateau_clone")));
            h_plateau->SetDirectory(nullptr);
        } else {
            std::cout << "  ** WARNING: no h_stepN_plateau in " << fit_path
                      << " -- the C-vs-measured-plateau screen is INACTIVE for this file."
                      << std::endl;
        }

        if (auto* ht = dynamic_cast<TH2D*>(ff->Get(Form("h_step%d_hipt_tier", step)))) {
            h_hipt_tier.reset(static_cast<TH2D*>(ht->Clone("h_hipt_tier_clone")));
            h_hipt_tier->SetDirectory(nullptr);
        }
        const int npt = h_fit_ok->GetNbinsX(), neta = h_fit_ok->GetNbinsY();
        cells.assign(npt, std::vector<Cell>(neta));
        // The cell's own measured plateau, or 0 when the fit file predates it (screen inapplicable).
        auto measured_plateau = [&](int ix, int iz_) -> double {
            return h_plateau ? h_plateau->GetBinContent(ix, iz_) : 0.;
        };
        const bool imprecise_skip = DrCorrBaselineImpreciseSkip(cfg.key);   // D49: pp only
        // D15 (user 2026-11-16): Pb+Pb overlay FULL = FITTED eps_dR only, no C / measured-plateau screen; a cell without an
        // accepted fit (fit_ok = 0, or C failing DrCorrPlateauUsable) gets eps_dR = 1 -- never the interp tier / raw bins.
        const bool screen_off = DrCorrBaselineScreenOff(cfg.key);
        const bool fit_only   = DrCorrFitOnly(cfg.key);
        if (fit_only && method == "interp")
            throw std::runtime_error("DrCorrectionEvaluator: method 'interp' is not allowed for " + cfg.key
                                     + " (D15: fitted eps_dR only)");
        // D49 bypass made VISIBLE: every cell accepted without the C / plateau consistency test is counted and printed
        // (the screen exists for runaway C; a skipped one must never pass silently).
        auto note_screen_skip = [&](int ix, int iz_, double C, const char* what) {
            const double mp = h_plateau ? h_plateau->GetBinContent(ix, iz_) : 0.;
            const double me = h_plateau ? h_plateau->GetBinError(ix, iz_) : 0.;
            if (!(mp > 0.) || DrCorrBaselineScreenApplies(mp, me, imprecise_skip)) return;
            ++n_cells_screen_skipped;
            std::cout << "  ** cell (pair pT bin " << ix << ", pair eta bin " << iz_ << "): " << what << " baseline C = " << C
                      << " ACCEPTED WITHOUT the C / plateau screen -- measured plateau " << mp << " +- " << me
                      << " (rel. err " << me / mp << " > " << kDrCorrPlateauMaxRelErrForScreen << "), C / plateau = "
                      << C / mp << " (D49)" << std::endl;
        };
        auto measured_plateau_err = [&](int ix, int iz_) -> double {
            return h_plateau ? h_plateau->GetBinError(ix, iz_) : 0.;
        };

        // The RAW measured curves come from the SAME histogram file the fit stage read, projected
        // with the SAME per-cell projection + conditional errors (dr_correction_ratio.h). Opened
        // lazily -- a run in which every cell is fitted never needs it.
        TFile* fh = nullptr;
        TH3D *h3n = nullptr, *h3d = nullptr, *h3a = nullptr, *h3b = nullptr;
        // The pair-pT cells are the filled axis (identity grouping); the pair-ETA grouping is
        // needed by the raw-bin fallback below: with the 9 filled pair-eta bins folded into 3
        // sign-independent |eta| bins, a forward cell `iz` spans TWO disjoint filled-bin
        // sub-ranges (a negative-eta one and a positive-eta one), and projecting bin `iz` alone
        // would silently deliver half of it (dr_correction_cell_groups.h).
        DrAxisGroups Gpt, Geta;
        const std::string hist_path = DrCorrHistFile(cfg, use_tight_wp,
                                                     MCTrigEffPairPt::FileSuffix() + "_step" + std::to_string(step));
        const std::string hp = std::string(step == 3 ? "h_mc_dr_" : "h_mc_single_dr_") + sign + "_zoom_vs_pt_eta_";

        int& n_fitted  = n_cells_fitted;
        int& n_fallback = n_cells_raw;
        int& n_dead    = n_cells_dead;
        for (int iy = 1; iy <= npt; ++iy) {
            for (int iz = 1; iz <= neta; ++iz) {
                Cell& c = cells[iy - 1][iz - 1];
                if (h_fit_ok->GetBinContent(iy, iz) > 0.5 && method == "interp") {
                    // The interpolation is persisted as a TGraph of knots, not a TF1. Its baseline
                    // is the FLAT BRANCH the producer pinned to the last measured knot below R_p,
                    // which is what the fitted C is for the parametric forms -- so the screens
                    // mean the same thing here.
                    auto* gk = dynamic_cast<TGraph*>(ff->Get(Form("gknots_step%d_pt%d_eta%d", step,
                                                                  iy, iz)));
                    if (gk && gk->GetN() > 1) {
                        const double C = gk->Eval(kDrMax);   // the flat branch, by construction
                        // No parameter errors exist for an interpolation, so the screen is the
                        // error-free half of DrCorrPlateauUsable: "is C a sane normalization?".
                        // Passing 0 makes its `err >= plateau` clause vacuous, which is the honest
                        // reading -- not a silently weaker test smuggled in as the same one.
                        if (DrCorrPlateauUsable(C, 0.) && (screen_off || DrCorrBaselineConsistent(C, measured_plateau(iy, iz), measured_plateau_err(iy, iz), imprecise_skip))) {
                            c.knots = gk; c.C = C; ++n_cells_fitted;
                            note_screen_skip(iy, iz, C, "interpolation");
                            for (int k = 0; k <= 200; ++k) {
                                const double x = kDrMax * k / 200.0;
                                const double v = gk->Eval(x);
                                if (v > max_corr) { max_corr = v; max_corr_iy = iy; max_corr_iz = iz; }
                                if (v < min_corr) { min_corr = v; min_corr_iy = iy; min_corr_iz = iz; }
                            }
                            continue;
                        }
                        ++n_cells_bad_C;
                        std::cout << "  ** cell (pair pT bin " << iy << ", pair eta bin " << iz
                                  << ") has fit_ok = 1 but an UNUSABLE interpolation baseline C = "
                                  << C << " -> rejected, falling back to the raw bins" << std::endl;
                    }
                } else if (h_fit_ok->GetBinContent(iy, iz) > 0.5) {
                    auto* f = dynamic_cast<TF1*>(ff->Get(Form("f_step%d_pt%d_eta%d", step, iy, iz)));
                    // The free baseline is the LAST parameter in both nocorr formulas
                    // (fit_dr_corrections.cxx MakeMethodCfg: expo -> [3], polyu_fixedRp -> [4]).
                    if (f && f->GetNpar() > 0) {
                        const int    ip = f->GetNpar() - 1;
                        const double C  = f->GetParameter(ip);
                        const double eC = f->GetParError(ip);
                        // C is no longer divided by (2026-11-06) but stays a fit-sanity test: a fit with a
                        // collapsed or runaway baseline is a bad curve. The history of the screen:
                        // C WAS THE NORMALIZATION, so it needs the SAME sanity screen the repo
                        // already applies to a measured plateau -- `DrCorrPlateauUsable`, whose
                        // own comment states the reason exactly: "eps_dR is a ratio that must tend
                        // to 1 at large dR, so a plateau far below 1 is not a normalization offset
                        // but an empty cell; dividing by 0.01 inflates the curve 100x rather than
                        // normalizing it."  `C > 0` alone is NOT enough: a `polyu_fixedRp` cell was
                        // accepted with C = 0.0534, which inflated f/C to 21.1 over dR < 1, was
                        // truncated by kMaxCorr, and drove one delivered closure point to
                        // 0.193 +- 0.031 -- 26 sigma from 1, an artefact of the fit, not a
                        // measurement (mc_trig_eff_closure.md R2; parent doc R26: `usable` carries
                        // no chi2 term, so such a fit is published with fit_ok = 1).
                        // A cell rejected here falls through to the raw-bin placeholder below,
                        // which is the same route any other rejected fit takes.
                        // ...and C must also be CONSISTENT WITH THE PLATEAU THIS CELL MEASURED.
                        // DrCorrPlateauUsable bounds C only from below; a runaway C passes it and
                        // silently inflates 1/eps_dR. See DrCorrBaselineConsistent for the case
                        // that forced this (C = 3.98 against a measured plateau of 0.82).
                        // D16: fit-only samples also need goodness of fit on the cell's own fitted points
                        const bool gof_ok = DrCorrGoFAccepted(cfg.key, f,
                            dynamic_cast<TGraphErrors*>(ff->Get(Form("g_step%d_pt%d_eta%d", step, iy, iz))));
                        if (!gof_ok) {
                            ++n_cells_gof_rejected;
                            std::cout << "  ** D16 cell (pair pT bin " << iy << ", pair eta bin " << iz << "): fit p-value "
                                      << DrCorrFitPValue(f, dynamic_cast<TGraphErrors*>(ff->Get(Form("g_step%d_pt%d_eta%d", step, iy, iz))))
                                      << " < " << kDrCorrFitMinPValue << " -> rejected" << std::endl;
                        }
                        const bool tier_cell = HiPtTier(iy, iz) > 0;   // D4: no C / measured-plateau screen
                        if (tier_cell && !DrCorrBaselineConsistent(C, measured_plateau(iy, iz), measured_plateau_err(iy, iz), imprecise_skip)) {
                            ++n_cells_tier_screen_skipped;
                            std::cout << "  ** high-pT tier H" << HiPtTier(iy, iz) << " cell (pair pT bin " << iy << ", pair eta bin "
                                      << iz << "): C = " << C << " ACCEPTED WITHOUT the C / plateau screen (measured plateau "
                                      << measured_plateau(iy, iz) << " +- " << measured_plateau_err(iy, iz) << ", D4)" << std::endl;
                        }
                        if (gof_ok && DrCorrPlateauUsable(C, eC) && (screen_off || tier_cell || DrCorrBaselineConsistent(C, measured_plateau(iy, iz), measured_plateau_err(iy, iz), imprecise_skip))) {
                            if (fit_only && !DrCorrFitOnlyCellAccepted(h_fit_ok->GetBinContent(iy, iz), f,
                                    dynamic_cast<TGraphErrors*>(ff->Get(Form("g_step%d_pt%d_eta%d", step, iy, iz)))))
                                throw std::runtime_error("DrCorrectionEvaluator: internal inconsistency -- cell accepted here but rejected "
                                                         "by DrCorrFitOnlyCellAccepted");
                            c.fit = f; c.C = C; ++n_fitted;
                            note_screen_skip(iy, iz, C, "fitted");
                            // The screen bounds the DENOMINATOR C, not the delivered correction
                            // f/C. Those are different questions, and a C that only just clears
                            // the screen (e.g. 0.553 +- 0.339, a 61 % relative error) can still
                            // put f/C above 2. Whether a hard bound on the correction itself
                            // should be imposed is a PHYSICS decision entangled with the parent
                            // doc's open R26, so nothing is rejected on it here -- but the
                            // extremum is measured and PRINTED, so it can never be invisible.
                            for (int k = 0; k <= 200; ++k) {
                                const double x = kDrMax * k / 200.0;
                                const double v = f->Eval(x);
                                if (v > max_corr) { max_corr = v; max_corr_iy = iy; max_corr_iz = iz; }
                                if (v < min_corr) { min_corr = v; min_corr_iy = iy; min_corr_iz = iz; }
                            }
                            continue;
                        }
                        if (gof_ok || !DrCorrPlateauUsable(C, eC)) {   // (a GoF-only rejection was printed above)
                        ++n_cells_bad_C;
                        const double mp = measured_plateau(iy, iz);
                        const bool   runaway = !screen_off && !DrCorrBaselineConsistent(C, mp, measured_plateau_err(iy, iz), imprecise_skip);
                        std::cout << "  ** cell (pair pT bin " << iy << ", pair eta bin " << iz
                                  << ") has fit_ok = 1 but an UNUSABLE fitted baseline C = "
                                  << C << " +- " << eC;
                        if (runaway)
                            std::cout << " -- INCONSISTENT with the plateau this cell MEASURED ("
                                      << mp << "; ratio " << (mp > 0. ? C / mp : -1.)
                                      << ", allowed " << 1.0 / kDrCorrBaselineMaxRatio << " - "
                                      << kDrCorrBaselineMaxRatio << ")";
                        std::cout << (fit_only ? " -> rejected (D15: eps_dR = 1)" : " -> rejected, falling back to the next tier") << std::endl;
                        }
                    }
                }
                if (fit_only) {   // D15: no fallback tier -- eps_dR = 1 in this cell (Cell default: no fit, no raw)
                    // the shared acceptance (DrCorrFitOnlyCellAccepted, also used by the D18 plotter) must agree: REJECTED here
                    if (DrCorrFitOnlyCellAccepted(h_fit_ok->GetBinContent(iy, iz),
                                                  dynamic_cast<TF1*>(ff->Get(Form("f_step%d_pt%d_eta%d", step, iy, iz))),
                                                  dynamic_cast<TGraphErrors*>(ff->Get(Form("g_step%d_pt%d_eta%d", step, iy, iz)))))
                        throw std::runtime_error("DrCorrectionEvaluator: internal inconsistency -- cell rejected here but accepted by "
                                                 "DrCorrFitOnlyCellAccepted");
                    ++n_dead; ++n_cells_fit_only_unity;
                    std::cout << "  ** D15 cell (pair pT bin " << iy << ", pair eta bin " << iz << "): no accepted fit ("
                              << (h_fit_ok->GetBinContent(iy, iz) < 0.5 ? "fit_ok = 0"
                                  : ff->Get(Form("f_step%d_pt%d_eta%d", step, iy, iz)) ? "baseline C unusable or GoF p < 1e-3" : "fit_ok = 1 but NO TF1 stored")
                              << ") -> eps_dR = 1" << std::endl;
                    continue;
                }
                // ---- TEMPORARY PLACEHOLDER (see the header comment) ----
                if (!fh) {
                    fh = TFile::Open(hist_path.c_str(), "READ");
                    if (!fh || fh->IsZombie())
                        throw std::runtime_error("DrCorrectionEvaluator: a cell has no usable fit "
                                                 "and the raw fallback needs " + hist_path);
                    h3n = dynamic_cast<TH3D*>(fh->Get((hp + "num").c_str()));
                    h3d = dynamic_cast<TH3D*>(fh->Get((hp + "denom").c_str()));
                    h3a = dynamic_cast<TH3D*>(fh->Get((hp + "errA").c_str()));
                    h3b = dynamic_cast<TH3D*>(fh->Get((hp + "errB").c_str()));
                    if (!h3n || !h3d || !h3a || !h3b)
                        throw std::runtime_error("DrCorrectionEvaluator: missing " + hp +
                                                 "{num,denom,errA,errB} in " + hist_path);
                    Gpt  = MakeDrIdentityGroups(h3n->GetYaxis());
                    Geta = MakeDrEtaGroups(h3n->GetZaxis(),
                                           DrCorrModeMergeEta(plateau_mode), plateau_mode);
                    if (Gpt.n != npt || Geta.n != neta)
                        throw std::runtime_error("DrCorrectionEvaluator: the fit file has "
                            + std::to_string(npt) + "x" + std::to_string(neta)
                            + " cells but plateau mode '" + plateau_mode + "' groups " + hist_path
                            + " into " + std::to_string(Gpt.n) + "x" + std::to_string(Geta.n)
                            + " -- fit file and mode disagree");
                }
                TH1D* r = DrGroupCellRatio(h3n, h3d, h3a, h3b, nullptr, nullptr, Gpt, Geta, iy, iz,
                                           Form("rawcorr_pt%d_eta%d", iy, iz));
                double sum = 0.; int nb = 0;
                for (int i = 1; i <= r->GetNbinsX(); ++i) {
                    const double x = r->GetBinCenter(i);
                    if (x < 0.5 || x > kDrMax) continue;
                    if (r->GetBinError(i) <= 0.) continue;   // no information in this bin
                    sum += r->GetBinContent(i); ++nb;
                }
                if (nb > 0 && sum > 0.) { c.raw = r; c.C_raw = sum / nb; ++n_fallback; }
                else                    { delete r; ++n_dead; }
            }
        }
        std::cout << "DrCorrectionEvaluator [" << label << " / " << method << " / "
                  << DrCorrSignText(sign) << " / "
                  << plateau_mode
                  << "]: " << npt << "x" << neta << " cells -- " << n_fitted
                  << (method == "interp" ? " interpolated, " : " fitted, ")
                  << n_fallback << " on the RAW-BIN PLACEHOLDER, " << n_dead
                  << " with no correction at all (eps_dR = 1); of the rejected, "
                  << n_cells_bad_C << " had fit_ok = 1 but an unusable baseline C; "
                  << n_cells_screen_skipped << " accepted with the C / plateau screen bypassed (imprecise plateau, D49)"
                  << (fit_only ? "; D15 fit-only (Pb+Pb): " + std::to_string(n_cells_fit_only_unity) + " cell(s) without an accepted fit -> eps_dR = 1 (" + std::to_string(n_cells_gof_rejected) + " by the D16 GoF cut), C / plateau screen OFF" : std::string())
                  << std::endl;
        if (n_fitted > 0)
            std::cout << "     delivered eps_dR over the ACCEPTED cells spans ["
                      << min_corr << " (pair pT bin " << min_corr_iy << ", pair eta bin "
                      << min_corr_iz << "), " << max_corr << " (pair pT bin " << max_corr_iy
                      << ", pair eta bin " << max_corr_iz << ")]"
                      << (max_corr > 1.5 && !fit_only ? "  <-- ABOVE 1.5: a 2mu4 close-by correction is a LOSS,"
                                           " so this is a fit artefact, not a measurement"
                                         : "")
                      << std::endl;
        if (n_fallback > 0)
            std::cout << "  ** " << n_fallback << " cell(s) use the TEMPORARY raw-bin fallback "
                         "(mc_trig_eff_closure.md §3.3) -- not a final solution." << std::endl;
    }

    // ------------------------------------------------------------------ evaluation
    // THE ONE PLACE THE pair-eta CELL LOOKUP VALUE IS FORMED, for every consumer of a Step-3 fit
    // map. A folded |eta| grouping's Y axis runs 0 -> eta_max, so a SIGNED lookup sends every
    // negative-eta pair into the underflow bin, where it is counted "outside the cell grid" and
    // silently gets eps_dR = 1 -- half the sample left uncorrected, with no crash and no warning.
    // That bug was fixed here on 2026-09-03 (mc_trigeff_dr_binning_approaches.md D11) but NOT in
    // DrCorrectionCascadeEvaluator or DrCorrectionCrossxEvaluator, which reimplemented the same
    // two lines; it was found again on 2026-09-08 in the cascade class, where it had corrupted
    // every folded-eta (`nocorr`) closure. Hence a shared helper: the fold can no longer be forgotten by
    // the next class that needs a cell index.
    static double CellLookupEta(double pair_eta, bool folded)
    {
        return folded ? std::fabs(pair_eta) : pair_eta;
    }

    double Eval(double dr, double pair_pt, double pair_eta)
    {
        ++n_eval;
        // Above dR = 1 the curve is held at its dR = 1 value (see the file header).
        if (dr >= kDrMax) ++n_flat;
        const double dr_in = std::min(dr, kDrMax);

        const int iy = h_fit_ok->GetXaxis()->FindBin(pair_pt);
        // A folded |eta| grouping's Y axis runs 0 -> eta_max (see `eta_folded` above);
        // the 9-bin mode keeps the signed -eta_max -> eta_max axis.
        const int iz = h_fit_ok->GetYaxis()->FindBin(CellLookupEta(pair_eta, eta_folded));
        if (iy < 1 || iy > h_fit_ok->GetNbinsX() || iz < 1 || iz > h_fit_ok->GetNbinsY()) {
            // Outside the measured cells there is no correction. The caller is expected to have
            // restricted the sample to the cell grid, so this is COUNTED and must come out 0.
            ++n_outside;
            return 1.0;
        }

        const Cell& c = cells[iy - 1][iz - 1];
        double v = 1.0;
        if (c.fit) {
            const double x = std::min(std::max(dr_in, c.fit->GetXmin()), c.fit->GetXmax());
            v = c.fit->Eval(x);
            ++n_fit;
        } else if (c.knots) {
            // A TGraph EXTRAPOLATES LINEARLY outside its knots, so dR is clamped into [0, kDrMax]
            // exactly as it is clamped into a TF1's range above. The producer already pinned
            // dR = 0 to the first measured value for the same reason.
            const double x = std::max(dr_in, 0.0);
            v = c.knots->Eval(x);
            ++n_fit;
        } else if (c.raw) {
            // A cell on the placeholder, but the individual raw BIN this pair lands in may still
            // carry no information (zero denominator) -> no correction. Counted separately, so the
            // printed placeholder fraction is not inflated by pairs that got eps_dR = 1 anyway.
            const int b = c.raw->FindBin(std::min(dr_in, kDrMax * (1. - 1e-9)));
            const double y = c.raw->GetBinContent(b);
            if (b >= 1 && b <= c.raw->GetNbinsX() && c.raw->GetBinError(b) > 0. && y > 0.) {
                v = y;
                ++n_raw;
            } else {
                ++n_rawempty;
            }
        } else {
            ++n_none;
        }

        if (v < kMinCorr) { v = kMinCorr; ++n_floor; }
        if (v > kMaxCorr) { v = kMaxCorr; ++n_cap; }
        return v;
    }

    // The load-time scans (DrCorrectionCrossxEvaluator::ReportDeliveredExtrema) call Eval over a
    // grid of cell centres to bound the DELIVERED correction. Those calls are diagnostics, not
    // pairs: left in the counters they inflate exactly the census that says how much of the map is
    // a placeholder (measured: 99 raw-bin + 101 empty-bin evaluations added to a real 71, i.e. the
    // placeholder share came out 2.2x too high). A caller that scans therefore snapshots the
    // counters and restores them afterwards.
    struct Counters {
        long long n_eval, n_flat, n_fit, n_raw, n_rawempty, n_none, n_floor, n_cap, n_outside;
    };
    Counters SnapshotCounters() const
    {
        return {n_eval, n_flat, n_fit, n_raw, n_rawempty, n_none, n_floor, n_cap, n_outside};
    }
    void RestoreCounters(const Counters& c)
    {
        n_eval = c.n_eval; n_flat = c.n_flat; n_fit = c.n_fit; n_raw = c.n_raw;
        n_rawempty = c.n_rawempty; n_none = c.n_none; n_floor = c.n_floor; n_cap = c.n_cap;
        n_outside = c.n_outside;
    }

    void PrintStats() const
    {
        const Counters c = SnapshotCounters();
        auto pct = [&](long long n) { return c.n_eval ? 100.0 * n / c.n_eval : 0.0; };
        std::cout << "DrCorrectionEvaluator [" << label << " / " << method << "]: "
                  << c.n_eval << " evaluations -- "
                  << c.n_flat << " at dR >= " << kDrMax << " (" << pct(c.n_flat) << "%, held at f(1)), "
                  << c.n_fit  << " from a fit (" << pct(c.n_fit) << "%), "
                  << c.n_raw  << " from the RAW-BIN PLACEHOLDER (" << pct(c.n_raw) << "%), "
                  << c.n_rawempty << " in an empty bin of a placeholder cell (" << pct(c.n_rawempty)
                  << "%, no correction), "
                  << c.n_none << " with no correction available (" << pct(c.n_none) << "%); "
                  << c.n_floor << " floored at " << kMinCorr << ", " << c.n_cap << " capped at "
                  << kMaxCorr << ", " << c.n_outside << " outside the cell grid (must be 0)"
                  << std::endl;
    }
};

// =================================================================================================
// D20 (user 2026-11-24, pbpb_overlay_full_efficiencies.md D20; supersedes the D18 evaluator): the Pb+Pb overlay FULL OPPOSITE-SIGN
// eps_dR of ONE (step, form, high-pT option) for pairs of ONE default centrality class, on the barrel / endcap |eta^pair| cells
// (mode "nocorr_2eta"). Per (coarse pair-pT bin, |eta^pair| cell) the D20 rule (DrCorrD20CellRules) decides the SOURCE:
//   kOwn           the accepted fit of the centrality unit serving the cell (own class < 36.7 GeV, merged unit above);
//   kNeighbourMean (per-class cells only) the cell's own fit is rejected while BOTH centrality neighbours are accepted:
//                  eps_dR(dR) = [f_{k-1}(dR) + f_{k+1}(dR)] / 2   (D20 (iii); per step -- the other step is not touched);
//   kUnity         eps_dR = 1: the rule has no correction (endcap >= 74.2 GeV), option B in an option-dependent cell, or
//                  (COUNTED + printed, not covered by D20) a rejected fit without the two accepted neighbours.
// Inside one unit the per-cell acceptance of DrCorrectionEvaluator (fit-only: fit_ok, C usable, GoF) applies unchanged.
// =================================================================================================
struct PbPbDrCorrD20Evaluator {
    enum Kind { kOwn, kNeighbourMean, kUnity };
    struct Src { Kind kind = kUnity; int unit = -1, lo = -1, hi = -1; std::string why; };
    int ctr_class = -1, step = 3;
    char option = 'A';
    std::string method, sign = "os";
    std::map<int, std::unique_ptr<DrCorrectionEvaluator>> by_unit;   // unit -> its fits
    std::vector<std::vector<Src>> src;                                // [pt bin - 1][|eta| cell - 1]
    std::unique_ptr<TAxis> pt_axis;
    int n_cells_uncovered = 0;                                        // rejected, no D20 backup -> 1 (must be reported)
    std::atomic<long long> n_outside{0}, n_own{0}, n_mean{0}, n_unity{0};

    DrCorrectionEvaluator* Unit(int u, bool use_tight_wp, int overlay_year)
    {
        auto it = by_unit.find(u);
        if (it != by_unit.end()) return it->second.get();
        const DrCorrSample cfg = GetDrCorrSampleCtrUnit("overlay", use_tight_wp, overlay_year, u);
        auto ev = std::make_unique<DrCorrectionEvaluator>();
        ev->Load(cfg, use_tight_wp, method, sign, DrCorrD18Mode(), step);
        const TAxis* ax = ev->h_fit_ok->GetXaxis();
        if (ax->GetNbins() != pt_axis->GetNbins())
            throw std::runtime_error("PbPbDrCorrD20Evaluator: fit file of unit " + std::to_string(u) + " has another pair-pT axis");
        for (int i = 1; i <= ax->GetNbins() + 1; ++i)
            if (std::fabs(ax->GetBinLowEdge(i) - pt_axis->GetBinLowEdge(i)) > 1e-6 * std::fabs(pt_axis->GetBinLowEdge(i)))
                throw std::runtime_error("PbPbDrCorrD20Evaluator: fit-file pair-pT edges != ParamsSet::pair_pt_coarse_bins");
        const TAxis* ay = ev->h_fit_ok->GetYaxis();
        // the barrel / endcap edge is the fit file's own (D31: Eval assigns cells on this axis; a frozen pre-D31 snapshot keeps 1.0),
        // required identical over every unit below
        if (ay->GetNbins() != kDrCorrD20NEtaCells || std::fabs(ay->GetBinLowEdge(1)) > 1e-6)
            throw std::runtime_error("PbPbDrCorrD20Evaluator: unit " + std::to_string(u) + " is not on the barrel / endcap cells");
        if (!by_unit.empty()) {   // every unit on the same |eta^pair| cells
            const TAxis* ay0 = by_unit.begin()->second->h_fit_ok->GetYaxis();
            for (int i = 1; i <= ay->GetNbins() + 1; ++i)
                if (std::fabs(ay->GetBinLowEdge(i) - ay0->GetBinLowEdge(i)) > 1e-6)
                    throw std::runtime_error("PbPbDrCorrD20Evaluator: unit " + std::to_string(u) + " has another |eta^pair| cell axis");
        }
        DrCorrectionEvaluator* p = ev.get();
        by_unit[u] = std::move(ev);
        return p;
    }
    bool Accepted(int u, int ib, int iz) const { return by_unit.at(u)->cells.at(ib - 1).at(iz - 1).fit != nullptr; }

    void Load(int ctr_class_in, bool use_tight_wp, const std::string& method_in, int step_in, char option_in, int overlay_year = 24)
    {
        DrCorrD20CheckOption(option_in);
        ctr_class = ctr_class_in; step = step_in; method = method_in; option = option_in;
        static const ParamsSet pms{};
        const auto& e = pms.pair_pt_coarse_bins;
        if ((int)e.size() - 1 != kDrCorrD20NPtBins)
            throw std::runtime_error("PbPbDrCorrD20Evaluator: the D20 rule is written for " + std::to_string(kDrCorrD20NPtBins)
                                     + " coarse pair-pT bins, ParamsSet::pair_pt_coarse_bins has " + std::to_string((int)e.size() - 1));
        pt_axis.reset(new TAxis((int)e.size() - 1, e.data()));
        const int nc = DrCorrNCtrClasses(overlay_year);
        src.assign(kDrCorrD20NPtBins, std::vector<Src>(kDrCorrD20NEtaCells));
        for (int ib = 1; ib <= kDrCorrD20NPtBins; ++ib)
            for (int iz = 1; iz <= kDrCorrD20NEtaCells; ++iz) {
                Src& s = src[ib - 1][iz - 1];
                if (!DrCorrD20CellCorrected(ib, iz, option)) {
                    s.kind = kUnity;
                    s.why = DrCorrD20Rule(ib, iz).units.empty() ? "no correction (D20)" : "option B: no correction";
                    continue;
                }
                const int u = DrCorrD20CtrUnit(ib, iz, ctr_class, overlay_year);
                Unit(u, use_tight_wp, overlay_year);
                s.unit = u;
                if (Accepted(u, ib, iz)) { s.kind = kOwn; continue; }
                const int k = ctr_class;
                if (DrCorrD20PerClassCell(ib, iz, overlay_year) && k > 0 && k < nc - 1) {
                    Unit(k - 1, use_tight_wp, overlay_year); Unit(k + 1, use_tight_wp, overlay_year);
                    if (Accepted(k - 1, ib, iz) && Accepted(k + 1, ib, iz)) {
                        s.kind = kNeighbourMean; s.lo = k - 1; s.hi = k + 1;
                        s.why = "fit rejected -> (f_lower + f_higher neighbour)/2";
                        continue;
                    }
                }
                s.kind = kUnity; ++n_cells_uncovered;
                s.why = "fit rejected, NO D20 backup (edge class or a neighbour also rejected / merged unit)";
            }
        std::cout << "PbPbDrCorrD20Evaluator [step " << step << " / " << method << " / option " << option << " / class " << ctr_class << "]:\n";
        for (int ib = 1; ib <= kDrCorrD20NPtBins; ++ib)
            for (int iz = 1; iz <= kDrCorrD20NEtaCells; ++iz) {
                const Src& s = src[ib - 1][iz - 1];
                std::cout << Form("    pair pT [%.4g, %.4g) GeV, |eta| cell %d: ", e[ib - 1], e[ib], iz)
                          << (s.kind == kOwn ? Form("fit of unit %d", s.unit)
                              : s.kind == kNeighbourMean ? Form("BACKUP mean of units %d and %d", s.lo, s.hi) : "eps_dR = 1")
                          << (s.why.empty() ? "" : "  (" + s.why + ")") << std::endl;
            }
        if (n_cells_uncovered > 0)
            std::cout << "  ** PbPbDrCorrD20Evaluator: " << n_cells_uncovered << " cell(s) with a rejected fit and NO D20 backup -> eps_dR = 1"
                      << " (Scenario II / edge class: USER decision)" << std::endl;
    }
    // 'F' own fit, 'M' neighbour mean, '1' eps_dR = 1 (closure census + plotter)
    char Code(int ib, int iz) const
    {
        const Kind k = src.at(ib - 1).at(iz - 1).kind;
        return k == kOwn ? 'F' : k == kNeighbourMean ? 'M' : '1';
    }
    const Src& Source(int ib, int iz) const { return src.at(ib - 1).at(iz - 1); }
    // the (pT x |eta^pair|) cell grid every unit shares (for the consumers' axis checks)
    const TH2D* CellGrid() const
    {
        if (by_unit.empty()) throw std::runtime_error("PbPbDrCorrD20Evaluator: no unit loaded");
        return by_unit.begin()->second->h_fit_ok.get();
    }
    double Eval(double dr, double pair_pt, double pair_eta)
    {
        const int ib = pt_axis->FindBin(pair_pt);
        const int iz = CellGrid()->GetYaxis()->FindBin(std::fabs(pair_eta));
        if (ib < 1 || ib > kDrCorrD20NPtBins || iz < 1 || iz > kDrCorrD20NEtaCells) { ++n_outside; return 1.0; }
        const Src& s = src[ib - 1][iz - 1];
        if (s.kind == kOwn) { ++n_own; return by_unit.at(s.unit)->Eval(dr, pair_pt, pair_eta); }
        if (s.kind == kNeighbourMean) {
            ++n_mean;
            return 0.5 * (by_unit.at(s.lo)->Eval(dr, pair_pt, pair_eta) + by_unit.at(s.hi)->Eval(dr, pair_pt, pair_eta));
        }
        ++n_unity;
        return 1.0;
    }
    void PrintStats() const
    {
        std::cout << "PbPbDrCorrD20Evaluator [step " << step << " / " << method << " / option " << option << " / class " << ctr_class
                  << "]: own fit " << n_own.load() << ", neighbour mean " << n_mean.load() << ", eps_dR = 1 " << n_unity.load() << ", "
                  << n_outside.load() << " outside the cell grid (must be 0)" << std::endl;
        for (const auto& kv : by_unit) { std::cout << "   unit " << kv.first << ": "; kv.second->PrintStats(); }
    }
};

// =================================================================================================
// D20 (iv) (user 2026-11-24): the Pb+Pb SAME-SIGN eps_dR for the data application -- PRELIMINARY / HIGHLY UNRELIABLE (few high-weight
// pairs dominate the SS fits; restudy needed). The 0-80 % (DrCorrD18IntegratedUnit) per-(coarse pair pT, barrel/endcap) SS fits of
// one form, with JOINT cell rejection: a cell is corrected only if BOTH its Step-3 AND its Step-4 SS fit are accepted; otherwise
// eps_dR = 1 for both steps in that cell. Every centrality class uses the same 0-80 % values.
// =================================================================================================
struct PbPbDrCorrSSD20Evaluator {
    std::string method;
    std::unique_ptr<DrCorrectionEvaluator> s3, s4;
    std::vector<std::vector<bool>> applied;   // [pt bin - 1][|eta| cell - 1]
    std::vector<std::vector<std::pair<bool, bool>>> accepted34;   // the two steps' own acceptance (S3, S4)
    void Load(bool use_tight_wp, const std::string& method_in, int overlay_year = 24)
    {
        method = method_in;
        const DrCorrSample cfg = GetDrCorrSampleCtrUnit("overlay", use_tight_wp, overlay_year, DrCorrD18IntegratedUnit(overlay_year));
        s3 = std::make_unique<DrCorrectionEvaluator>(); s3->Load(cfg, use_tight_wp, method, "ss", DrCorrD18Mode(), 3);
        s4 = std::make_unique<DrCorrectionEvaluator>(); s4->Load(cfg, use_tight_wp, method, "ss", DrCorrD18Mode(), 4);
        const int npt = s3->h_fit_ok->GetNbinsX(), net = s3->h_fit_ok->GetNbinsY();
        if (npt != s4->h_fit_ok->GetNbinsX() || net != s4->h_fit_ok->GetNbinsY() || net != kDrCorrD20NEtaCells)
            throw std::runtime_error("PbPbDrCorrSSD20Evaluator: Step-3 / Step-4 SS cell grids differ or are not barrel / endcap");
        for (int i = 1; i <= net + 1; ++i)
            if (std::fabs(s3->h_fit_ok->GetYaxis()->GetBinLowEdge(i) - s4->h_fit_ok->GetYaxis()->GetBinLowEdge(i)) > 1e-6)
                throw std::runtime_error("PbPbDrCorrSSD20Evaluator: Step-3 / Step-4 SS |eta^pair| edges differ");
        applied.assign(npt, std::vector<bool>(net, false));
        accepted34.assign(npt, std::vector<std::pair<bool, bool>>(net, {false, false}));
        std::cout << "PbPbDrCorrSSD20Evaluator [" << method << ", SS, 0-80 %, joint S3/S4 rejection]:" << std::endl;
        for (int ib = 1; ib <= npt; ++ib)
            for (int iz = 1; iz <= net; ++iz) {
                const bool a3 = s3->cells[ib - 1][iz - 1].fit != nullptr, a4 = s4->cells[ib - 1][iz - 1].fit != nullptr;
                applied[ib - 1][iz - 1] = a3 && a4;
                accepted34[ib - 1][iz - 1] = {a3, a4};
                std::cout << Form("    pair pT bin %d, |eta| cell %d: S3 %s, S4 %s -> %s", ib, iz, a3 ? "accepted" : "rejected",
                                  a4 ? "accepted" : "rejected", a3 && a4 ? "applied" : "eps_dR = 1 (both steps)") << std::endl;
            }
    }
    bool Applied(int ib, int iz) const { return applied.at(ib - 1).at(iz - 1); }
    double Eval(int step, double dr, double pair_pt, double pair_eta)
    {
        if (step != 3 && step != 4) throw std::runtime_error("PbPbDrCorrSSD20Evaluator: step must be 3 or 4");
        const int ib = s3->h_fit_ok->GetXaxis()->FindBin(pair_pt), iz = s3->h_fit_ok->GetYaxis()->FindBin(std::fabs(pair_eta));
        if (ib < 1 || ib > (int)applied.size() || iz < 1 || iz > kDrCorrD20NEtaCells || !applied[ib - 1][iz - 1]) return 1.0;
        return (step == 3 ? s3 : s4)->Eval(dr, pair_pt, pair_eta);
    }
};

// The cross-section's polynomial-primary cells in physics words, for figure headers: composed from
// the canonical pair-pT axis, DrCorrCrossxPolyCells and the |eta^pair| fold -- never retyped
// (.claude/CLAUDE.md §Binnings). Assumes each entry's pT bins are contiguous (checked).
inline std::string DrCorrCrossxPolyCellsText()
{
    static const ParamsSet pms{};
    static const CommonEffcyConfig ecfg{};
    const auto& e = pms.pair_pt_coarse_bins;
    const auto& cells = DrCorrCrossxPolyCells(DrCorrCrossxSign());
    if (cells.empty()) return "no polynomial cells";
    std::vector<double> eta;
    eta.push_back(ecfg.pair_eta_proj_ranges_coarse_incl_gap.front().first);
    for (const auto& r : ecfg.pair_eta_proj_ranges_coarse_incl_gap) eta.push_back(r.second);
    TAxis src((int)eta.size() - 1, eta.data());
    const std::vector<double> g = MakeDrEtaGroups(&src, true).edges;
    std::string out = "polynomial for";
    for (size_t i = 0; i < cells.size(); ++i) {
        const auto& pb = cells[i].pt_bins;
        const int bmin = *std::min_element(pb.begin(), pb.end()), bmax = *std::max_element(pb.begin(), pb.end());
        if (bmax - bmin + 1 != (int)pb.size())
            throw std::runtime_error("DrCorrCrossxPolyCellsText: the polynomial pT bins are not contiguous");
        const int ig = cells[i].abs_eta_group;
        out += std::string(i ? " and" : "") + Form(" %.4g < p_{T}^{pair} < %.4g GeV at %.3g < |#eta^{pair}| < %.3g",
                                                   e.at(bmin - 1), e.at(bmax), g.at(ig - 1), g.at(ig));
    }
    return out;
}

#endif  // DR_CORRECTION_APPLY_H
