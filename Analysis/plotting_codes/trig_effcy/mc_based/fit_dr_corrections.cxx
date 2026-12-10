// fit_dr_corrections.cxx
//
// FIT STAGE of the DeltaR-correction chain (mc_trigger_efficiency.md §3.3 Step 3 / §3.4 Step 4,
// round-7 Autonomy-Contract item 6).
//
//   plot_mc_trig_eff.cxx  -> measures eps_dR / eps_single AND writes the per-(pair pT, pair eta)
//                            large-dR plateau to  dr_correction_plateaus_<label><wp>.root
//   THIS MACRO            -> reads that plateau ROOT file, GUARDS it, divides each cell's dR
//                            curve by its own plateau, and fits the normalized curve
//   plot_dr_correction_fits.cxx -> re-opens the fit file in a FRESH process and draws it
//
// WHAT IS FITTED
//   Step 3: eps_dR^cross(dR)  (PbPb, the cross term dressing eps1*eps2 in the union weight) or
//           eps_dR^2mu4(dR)   (pp, the 2mu4 product correction).
//   Step 4: eps_dR^single(dR) (the single-leg correction dressing the PbPb union LINEAR terms).
//   Per (pair pT, pair eta) cell from the 3D histograms ONLY: a dR correction is only ever applied per
//   (pair pT, eta^pair) cell, never inclusively, so no inclusive curve is fitted (removed 2026-12-07,
//   pp24_dr_fit_plateau_reach_highpt.md Stage 2 S5). Errors are the round-7 CONDITIONAL ones (dr_correction_ratio.h): with the
//   pre-round-7 errors every chi2/ndf was ~0.25 and every function looked good (R12).
//
// PLATEAU NORMALIZATION -- and why it is read from a ROOT file
//   The correction is only defined up to the large-dR normalization: well-separated muons must
//   decorrelate, so eps -> plateau there, and the physical content is the small-dR shape
//   RELATIVE to that plateau. Each cell is therefore divided by ITS OWN plateau before fitting.
//   The plateau is measured by the step above and travels as DATA. Nothing here parses a .txt
//   or a .md table: a number retyped by hand is wrong the moment the chain is re-run.
//
// PLATEAU MODE (`plateau_mode` argument, added 2026-08-11; reduced to three tokens 2026-10-15)
//   "nocorr"      THE DEFAULT. The plateau is NOT applied. The RAW, un-normalized eps_dR is fitted
//            with a FREE additive baseline C -- expo becomes C + A exp(-(dR/lambda)^p), polyu
//            becomes C + u^2(a2 + a3 u + a4 u^2), and the interpolation pins its flat branch to the
//            LAST MEASURED knot instead of to 1. The baseline is then determined by the dR < 1 data
//            ITSELF and the [2, 3.5] window never enters the fit.
//            WHY (user, 2026-08-11): the inverse-weighted dR distribution carries structure out
//            to large dR -- worst in the pair-eta bins that enclose the detector gap -- so a
//            plateau measured far from the small-dR region may not be the right baseline for it.
//            CONSEQUENCE FOR THE GUARD, stated here because a silently vanishing guard is worse
//            than no guard: in this mode NOTHING is normalized by the plateau, so |plateau-1| can
//            no longer disqualify a cell and a cell whose far-dR plateau is unmeasurable is still
//            perfectly fittable. The plateau is still MEASURED and REPORTED per cell (clearly
//            labelled as not used); only its CONSEQUENCES are switched off. A cell is skipped
//            in this mode for exactly two reasons: too few points, or a failed/unphysical fit.
//            The 9 pair-eta bins are MERGED into THREE SIGN-INDEPENDENT |eta^pair| BINS: the
//            barrel group, then the two groups above the interior |eta| boundaries of
//            DrEtaAbsMergeInteriorBoundaries(). The OUTER edge is deliberately NOT typed here --
//            MakeDrEtaGroups reads it off the filled pair-eta axis, so it follows
//            CommonEffcyConfig::pair_eta_proj_ranges_coarse_incl_gap automatically and cannot drift
//            from it (.claude/CLAUDE.md 'Binnings' rule 1). The SIGN-INDEPENDENT fold replaced the
//            original signed negative-endcap/barrel/positive-endcap grouping on 2026-09-03 (user;
//            the earlier grouping was added 2026-08-24) -- see dr_correction_cell_groups.h, which is
//            the authority for both the boundaries and the fold. The grid is 8 x 3 = 24 cells. The
//            9-bin pair-eta grid is the CROSS-SECTION's presentation binning, never chosen for
//            eps_dR's statistics, and grouping it triples the pairs per fit while keeping the one
//            distinction that is NOW physically motivated (the dR correlation barely depends on the
//            SIGN of pair eta, but the |eta|>2-vs-<2 split inside the endcap is much bigger than any
//            negative/positive asymmetry). The barrel group is one contiguous source range; each
//            forward group FOLDS its negative- and positive-eta source bins together. It is a
//            PROJECTION of the source bins (num/denom/errA/errB summed before the ratio), so the
//            filled histograms and CommonEffcyConfig::pair_eta_proj_ranges_coarse_incl_gap are
//            UNCHANGED; every |eta| boundary is LOOKED UP as a symmetric pair of existing edges and
//            it THROWS if either side is missing (dr_correction_cell_groups.h). The pp24 crossx
//            applied this mode in coarse pair-pT bins 1..N-2 until 2026-11-15 (now the comparison, DrCorrCrossxAltMode()). Until 2026-10-15
//            it was called "nocorr_etamerge".
//   "nocorr_9eta" The SAME raw fit on the UN-merged 9 pair-eta bins (until 2026-10-15: "nocorr"). The pp24 crossx
//            applies THIS mode (DrCorrCrossxMode()) since 2026-11-15 (D50).
//   "corr"   Plateau-NORMALIZED, STEP 4 ONLY (removed from step 3 on 2026-10-15, user): the curve is
//            divided by the plateau and the fitted shape tends to 1. Everything under PLATEAU
//            NORMALIZATION above describes it.
//   The plateau map on disk describes the UN-grouped grid, so in the folded mode it is RE-MEASURED
//   here on the grouped cells (same estimator, same window) and -- as in every no-plateau-correction
//   mode -- reported and applied to NOTHING.
//   REMOVED 2026-10-15 (user): the modes that merged the LAST TWO pair-pT bins into one cell.
//   ASK THE PREDICATES, never `plateau_mode == "nocorr"`: "nocorr" and "nocorr_9eta" are BOTH
//   no-plateau-correction modes (DrCorrModeNoPlateau / DrCorrModeMergeEta).
//   The mode is the TOP level of the plot tree and a file-name token, both built in
//   dr_correction_sample_cfg.h (DrCorrPlateauModeDir / DrCorrPlateauModeTag).
//
// FULL-SAMPLE GUARD (REPORT ONLY since 2026-10-15)
//   The large-dR plateau of every cell is measured and listed. TWO TIERS: |plateau - 1| > 0.10 is
//   FLAGGED; |plateau - 1| > 0.15 is a FAILURE. Neither tier is ENFORCED any more: the fatal tier
//   used to apply to the sign-INTEGRATED, plateau-corrected series of a FULL production (the then
//   nominal deliverable), and both of those were removed 2026-10-15 (user). Only the sign-separated
//   series remain, and each carries a FRACTION of the statistics (same sign ~13% of the selected
//   pairs), so a failing cell is a statement about that subsample. The report is written in every
//   mode; the unmeasurable-cell screen (DrCorrPlateauUsable) and the `fit_ok` flag still apply, so
//   nothing unusable is ever published. FULL-vs-TEST comes from the sample identity in
//   dr_correction_sample_cfg.h, never from a list of measured numbers.
//
// SIGN SERIES (`sign` argument; "ss" = same sign, "os" = opposite sign -- the sign-integrated ""
//   series was REMOVED 2026-10-15 and `sign` must be one of the two)
//   The same measurement restricted to one dimuon charge combination. Everything is identical
//   except the input histogram prefix, the plateau key tag, the output file name and the report
//   names (dr_correction_sample_cfg.h).
//   A sample whose per-sign histograms/plateaus do not exist yet (e.g. an overlay production
//   filled before the per-sign booking) SKIPS the series with a printed note -- never a throw.
//
// SHAPE CONSTRAINT
//   Step 4 must be flat for dR >~ 0.3, Step 3 for dR >~ 0.5 (kFlatOnsetStep{3,4}).
//
// METHODS (one output file and one plot subdirectory each)
//   powerlaw_fixedRp : f = 1 + A*max(0, 1 - dR/Rp)^n     Rp FIXED at the flat onset.
//                      Exactly 1 and continuous for dR >= Rp -- the constraint is built in.
//   powerlaw_floatRp : same, Rp free within [0.6, 1.6] x the nominal onset.
//   expo             : f = 1 + A*exp(-(dR/lambda)^p)     smooth, approaches 1 asymptotically.
//                      STEP 3 ONLY, since 2026-09-07 (user): A <= 0 and p >= 1, so the
//                      small-dR plateau lies BELOW the large-dR one and, for p > 1, the
//                      turning point sits at dR > 0 (equivalently f'(0) = 0). Both are
//                      CLOSURES of strict inequalities, so a cell railed at A = 0 or at
//                      p = 1 is the boundary case, not a curve satisfying the
//                      requirement. See the block comment at
//                      the parameter limits for why those two requirements coincide here,
//                      and why Step 4 is excluded.
//   polyu_fixedRp    : f = 1 + u^2*(A + a3*(u-1) + a4*(u^2-1)),  u = max(0, 1 - dR/Rp).
//                      Identically the quartic 1 + a2 u^2 + a3 u^3 + a4 u^4 with
//                      a2 = A - a3 - a4; the leading coefficient is carried as
//                      A = f(0) - baseline BECAUSE THAT IS THE CONSTRAINED QUANTITY.
//                      STEP 3 ONLY, since 2026-09-08 (user): A <= 0, i.e. "at dR = 0 the
//                      efficiency cannot exceed the plateau". Same requirement, same
//                      symbol and same meaning as `expo`'s A; see the block comment at the
//                      parameter limits for the reparametrization and why Step 4 is excluded.
//   interp           : linear interpolation through the measured points below Rp, hard 1 above
//                      (stored as a TGraph of knots -- no free parameters, no chi2).
//
// PERSISTENCE (two traps this repo has already been bitten by)
//   1. A fit is a CONTINUOUS function: evaluate it at the exact dR, never resample-to-nearest.
//   2. Compiled/lambda-based TF1s return 0 outside their range on READ-BACK -- that silently
//      floored a single-muon efficiency and produced a spurious pp cross-section jump
//      (pp_trig_eff_highpt_jump.md). Every TF1 written here is TFORMULA-STRING based and is
//      given a generous range [0, kTF1RangeHi]; the consumer must still CLAMP at the point of
//      use rather than trust range behaviour. plot_dr_correction_fits.cxx re-opens these files
//      in a separate process and re-evaluates them, inside and outside the fit range, as a
//      standing read-back test.
//
// Compile/run (ACLiC, from this directory):
//   root -l -b -q -e '.L fit_dr_corrections.cxx+'                         // compile only
//   root -l -b -q 'fit_dr_corrections.cxx+("pp_full", true, 3, "expo", "os")'          // default "nocorr"
//   root -l -b -q 'fit_dr_corrections.cxx+("pp_full", true, 3, "expo", "ss", "nocorr_9eta")'
//   root -l -b -q 'fit_dr_corrections.cxx+("pp_full", true, 4, "expo", "os", "corr")'   // step 4
//   root -l -b -q 'fit_dr_corrections_all.cxx...'  -> see fit_dr_corrections_all() below

#include <TAxis.h>
#include <TF1.h>
#include <TFile.h>
#include <TFitResult.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TH3D.h>
#include <TNamed.h>
#include <TROOT.h>
#include <TSystem.h>
#include <TMath.h>

#include "dr_correction_sample_cfg.h"
#include "../../../Utilities/Mu4EffLowPtStitch.h"
#include "dr_correction_ratio.h"
#include "dr_correction_plateau.h"
#include "dr_correction_cell_groups.h"
#include "../../../MuonObjectsParamsAndHelpers/OverlayEventGeometryRDF.h"   // D26 provenance stamp
#include "dr_correction_coarse_dr.h"
#include "../../../Utilities/MCTrigEffPlateauWindow.h"
#include "dr_correction_reach.h"   // plateau-reach constraint + high-pT tiers (pp24_dr_fit_plateau_reach_highpt.md)

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <regex>
#include <stdexcept>
#include <string>
#include <vector>

// ---------------------------------------------------------------- shared constants

// Flat-onset radius Rp: beyond it the correction is 1 by construction (user requirement).
// Step 4 (single leg) recovers sooner than Step 3 (both legs), because the cross term needs BOTH
// muons out of the shared L1 RoI / MS sector.
constexpr double kFlatOnsetStep3 = 0.5;
constexpr double kFlatOnsetStep4 = 0.3;

// ---- Pb+Pb SMALL-dR ENHANCEMENT forms (pbpb_overlay_full_efficiencies.md D13, user 2026-11-14) ----
// HIJING overlay FULL, no-plateau-correction modes ONLY (the methods throw elsewhere). In Pb+Pb both
// the cross term (Step 3) and the single-leg ratio (Step 4) are ENHANCED at small dR, confined to
// dR < 0.3, so the pp inefficiency-only expo (A <= 0) cannot follow them. The constraint is FLIPPED:
//   expo_enh       : f = C + A exp[-ln(100) (dR/R_e)^p],  A in [0,5], p in [1,8], R_e in [0.05, R_max]
//                    R_e = the dR where the excess has fallen to 1 % of A -> "back on the plateau
//                    by R_max" is the BOX limit R_e <= R_max (smooth, no kink).
//   polyu_enh_rp05 : the polyu quartic C + u^2[A + a3(u-1) + a4(u^2-1)], u = max(0, 1 - dR/R_p),
//                    A = f(0) - C in [0,50], R_p FIXED = 0.5, so the curve can also follow the dip at
//                    dR 0.25-0.45 seen after the enhancement; it does NOT enforce "plateau by 0.3".
// (polyu_enh = the same quartic with R_p = R_max = 0.3 was REMOVED 2026-11-16, D15: unconstrained shapes.)
// D15 (user 2026-11-16): for the overlay FULL these two are the ONLY allowed methods -- expo / polyu_fixedRp
// (pp 2mu4 low-dR-inefficiency forms) and interp (no interpolation of eps_dR in Pb+Pb) throw there.
// R_max = 0.3 (HARD, user), widened for an individual cell ONLY through kEnhRmaxOverride below
// (empty: no cell has required it).
constexpr double kEnhRmax = 0.3;
constexpr double kEnhRp05 = 0.5;
constexpr double kLn100   = 4.605170185988091;   // ln(100): R_e = dR where the excess is 1 % of A
// iy/iz = fit-cell indices of the plateau mode `mode` (nocorr: 3 |eta^pair| cells, nocorr_9eta: 9)
struct EnhRmaxOverride { int step; std::string mode; int iy, iz, ctr_bin; double rmax; };
const std::vector<EnhRmaxOverride> kEnhRmaxOverride = {};
inline bool IsEnhMethod(const std::string& m)
{
    return m == "expo_enh" || m == "polyu_enh_rp05";
}
inline double EnhRmax(int step, const std::string& mode, int iy, int iz, int ctr_bin)
{
    for (const auto& o : kEnhRmaxOverride)
        if (o.step == step && o.mode == mode && o.iy == iy && o.iz == iz && o.ctr_bin == ctr_bin) return o.rmax;
    return kEnhRmax;
}

// The zoom histogram spans dR in [0,1] with 20 bins; that is the fit domain. The bins inside
// the PLATEAU WINDOW (MCTrigEffPlateauWindow.h) are what DEFINED the plateau, so re-fitting
// them would just re-fit the normalization.
constexpr double kFitLo = 0.0;
constexpr double kFitHi = 1.0;

// Generous stored range (see the read-back trap in the header comment).
constexpr double kTF1RangeHi = 10.0;

// Guard thresholds on |plateau - 1| for a FULL sample (user decision 2026-08-04, two-tier):
//   > kPlateauFlagTol  -> FLAGGED: listed loudly in the report and on stdout, but NOT fatal.
//   > kPlateauGuardTol -> FAILURE: the macro throws.
// The 0.10 tier is deliberately loose already; 0.15 is the "this cell is not usable" line. The
// gap between them is the band where the inverse-weighting closure is imperfect but the cell is
// still normalizable -- those cells carry |plateau-1| as a systematic
// (docs/systematic_uncertainties.md §1a).
constexpr double kPlateauGuardTol = 0.15;
constexpr double kPlateauFlagTol  = 0.10;


namespace {

struct StepCfg {
    int         step;
    std::string file_suffix;   // input hist file suffix
    std::string h_prefix;      // histogram name prefix
    bool        has_cov;       // Step 4 carries the leg-leg covariance terms
    double      flat_onset;    // Rp
    std::string quantity;      // short name used in the plateau file / provenance
};

// THE ONE PLACE where the sign token enters the histogram names. FillMCTrigEffHists.cxx books the
// per-sign copies next to the sign-integrated histograms (which stay in the file, unfitted)
// with "<sign>_" inserted directly after the common
// prefix: h_mc_dr_ -> h_mc_dr_ss_ , h_mc_single_dr_ -> h_mc_single_dr_os_ .
StepCfg MakeStepCfg(int step, const std::string& sign)
{
    DrCorrSignText(sign);                                  // throws unless "ss" / "os"
    const std::string sg = sign + "_";
    // file_suffix is the DrCorrHistFile `variant` token (the helper appends ".root")
    if (step == 3) return {3, "_step3", "h_mc_dr_" + sg,        false, kFlatOnsetStep3, "eps_dR"};
    if (step == 4) return {4, "_step4", "h_mc_single_dr_" + sg, true,  kFlatOnsetStep4, "eps_single"};
    throw std::runtime_error("fit_dr_corrections: step must be 3 or 4, got "
                             + std::to_string(step));
}

struct MethodCfg {
    std::string name;
    std::string formula;   // empty => interpolation, no TF1
    int         npar;      // total TF1 parameters (fixed ones included)
    int         nfree;     // free parameters -- drives the "too few points" guard
    bool        float_rp;
};

// `u` below is the reduced separation u = max(0, 1 - dR/Rp): u = 1 at dR = 0, u = 0 at and
// beyond the flat onset Rp. Writing every shape in u makes "exactly 1 beyond Rp" automatic
// instead of a piecewise `if` that TFormula would have to carry.

// `nocorr` = the plateau is NOT applied, so the fitted shape must supply its own asymptote:
// the leading constant 1 of every formula becomes a FREE parameter C, appended as the LAST
// parameter so the meaning of [0], [1], ... is the same in both modes.
MethodCfg MakeMethodCfg(const std::string& m, bool nocorr = false)
{
    // TFormula strings ONLY (never a C++ lambda) so the TF1s survive write/read -- see the
    // read-back trap in the header comment.
    // ---- REJECTED (user 2026-08-04): the two power laws are NOT SMOOTH ----------------------
    // f = 1 + A u^n with u = max(0, 1 - dR/Rp) is continuous in VALUE at Rp but its slope is
    // -A n u^(n-1)/Rp, which DIVERGES for n < 1 -- a cusp. The fitted n rails to its lower limit
    // 0.2 in a large fraction of cells (pp step3 11/37, step4 9/37; overlay step3 19/37,
    // step4 17/37), so this is the typical case, not an edge case. Retained only so an old
    // output can be reproduced; NOT in the driver's default METHODS list.
    if (m == "powerlaw_fixedRp")   // f = 1 + A u^n ,          Rp fixed        -- REJECTED
        return nocorr
            ? MethodCfg{m, "[3]+[0]*TMath::Power(TMath::Max(0.,1.-x/[2]),[1])", 4, 3, false}
            : MethodCfg{m, "1+[0]*TMath::Power(TMath::Max(0.,1.-x/[2]),[1])",   3, 2, false};
    if (m == "powerlaw_floatRp")   // f = 1 + A u^n ,          Rp free         -- REJECTED
        return nocorr
            ? MethodCfg{m, "[3]+[0]*TMath::Power(TMath::Max(0.,1.-x/[2]),[1])", 4, 4, true}
            : MethodCfg{m, "1+[0]*TMath::Power(TMath::Max(0.,1.-x/[2]),[1])",   3, 3, true};
    // ---- NOMINAL (user 2026-08-04) ----------------------------------------------------------
    // Smooth everywhere and -> 1 as dR -> infinity. It approaches 1 ASYMPTOTICALLY rather than
    // reaching it exactly at Rp; that is fine -- "flat for dR >~ 0.5" is an ESTIMATE, not a
    // strict bound. Measured residual |f-1| at dR = 1 over pp cells: median 0.0000, 90th pct
    // 0.0143 (step3) / 0.0000 (step4); the large overlay residuals sit in cells already marked
    // fit_ok = 0. Preferred over polyu because it has no high-order polynomial terms that could
    // fit procedure artefacts rather than real shape.
    if (m == "expo")               // f = 1 + A exp(-(dR/lambda)^p) -- NOMINAL
                                   // nocorr: f = C + A exp(-(dR/lambda)^p), C free
        return nocorr
            ? MethodCfg{m, "[3]+[0]*TMath::Exp(-TMath::Power(x/[1],[2]))", 4, 4, false}
            : MethodCfg{m, "1+[0]*TMath::Exp(-TMath::Power(x/[1],[2]))",   3, 3, false};
    // BACKUP: C^1 at Rp by construction and flexible enough for a non-monotonic small-dR shape,
    // but the higher-order terms can also absorb shapes that are procedure artefacts rather than
    // physics -- which is why `expo` is nominal and this is the cross-check.
    if (m == "polyu_fixedRp") {     // f = C + u^2(A + a3(u-1) + a4(u^2-1)) -- C^1 at Rp (value
                                   // AND slope -> 0), and flexible enough for a non-monotonic
                                   // small-dR shape, which the single power law cannot do.
        // WRITTEN IN A = f(0) - C, NOT IN a2 (user restriction, 2026-09-08). The quartic is
        // unchanged as a FUNCTION FAMILY: expanding gives C + a2 u^2 + a3 u^3 + a4 u^4 with
        // a2 = A - a3 - a4, and a3/a4 still ARE the u^3/u^4 coefficients. Only the leading
        // coefficient is traded, because u(0) = 1 makes the user's requirement
        // "f(0) <= the plateau" the LINEAR constraint a2 + a3 + a4 <= 0 -- not a box constraint
        // on any one of the three, so MINUIT cannot express it as a limit until the constrained
        // combination IS a parameter. It then becomes the single limit A <= 0 imposed below.
        const std::string u = "TMath::Max(0.,1.-x/[3])";
        const std::string body = "TMath::Power(" + u + ",2)*([0]+[1]*(" + u + "-1)+[2]*("
                                 "TMath::Power(" + u + ",2)-1))";
        return nocorr ? MethodCfg{m, "[4]+" + body, 5, 4, false}
                      : MethodCfg{m, "1+"   + body, 4, 3, false};
    }
    if (m == "interp")             // linear interpolation of the measured points, 1 above Rp
        return {m, "", 0, 0, false};
    // ---- Pb+Pb enhancement forms (D13; see kEnhRmax). nocorr ONLY: the baseline C is free. ----
    if (IsEnhMethod(m)) {
        if (!nocorr)
            throw std::runtime_error("fit_dr_corrections: method '" + m + "' is defined for the "
                                     "no-plateau-correction modes only (D13)");
        if (m == "expo_enh")       // f = C + A exp[-ln100 (dR/R_e)^p]
            return {m, Form("[3]+[0]*TMath::Exp(-%.15g*TMath::Power(x/[1],[2]))", kLn100), 4, 4, false};
        const std::string u = "TMath::Max(0.,1.-x/[3])";   // R_p = [3], FIXED
        return {m, "[4]+TMath::Power(" + u + ",2)*([0]+[1]*(" + u + "-1)+[2]*(TMath::Power(" + u
                   + ",2)-1))", 5, 4, false};
    }
    throw std::runtime_error("fit_dr_corrections: unknown method '" + m +
                             "' (powerlaw_fixedRp | powerlaw_floatRp | expo | polyu_fixedRp | "
                             "interp | expo_enh | polyu_enh_rp05)");
}

template <typename T>
T* GetObj(TFile* f, const std::string& name)
{
    T* o = dynamic_cast<T*>(f->Get(name.c_str()));
    if (!o) throw std::runtime_error("fit_dr_corrections: missing object '" + name + "' in "
                                     + f->GetName());
    return o;
}

TFile* OpenRead(const std::string& path)
{
    TFile* f = TFile::Open(path.c_str(), "READ");
    if (!f || f->IsZombie())
        throw std::runtime_error("fit_dr_corrections: cannot open " + path);
    return f;
}

TH2D* BookLike(const TH2D* like, const std::string& name, const std::string& ztitle)
{
    auto* h = (TH2D*)like->Clone(name.c_str());
    h->SetDirectory(nullptr);
    h->Reset();
    h->SetTitle((";p_{T}^{pair} [GeV];#eta^{pair};" + ztitle).c_str());
    return h;
}

// A free parameter that came out sitting ON one of its fit limits is NOT a measurement: MINUIT
// parks it on the boundary and still returns a parabolic error, which then spans the limit
// ("#lambda = 0.02 +- 0.058"). Such a parameter is flagged here and on the canvas
// (plot_dr_correction_fits.cxx uses the identical test on the PERSISTED TF1, whose limits survive
// the write/read). The limits themselves are never touched -- changing them would move the
// nominal correction.
bool ParAtLimit(TF1* f, int ip)
{
    double lo = 0., hi = 0.;
    f->GetParLimits(ip, lo, hi);
    if (!(lo < hi)) return false;          // unbounded, or FixParameter (which sets lo == hi)
    const double tol = 1e-3 * (hi - lo);
    const double v   = f->GetParameter(ip);
    return std::fabs(v - lo) <= tol || std::fabs(v - hi) <= tol;
}

// ---- D27 (pbpb_overlay_full_efficiencies.md, user 2026-12-03): NO RISE BELOW THE FIRST MEASURED dR POINT ----
// Below the first fitted point x1 there is no measurement; an enhancement fit whose first points rise can shoot up to an
// unphysical f(0) there. Capped form: f~(dR) = min(f(dR), f(x1)) for dR < x1, f for dR >= x1 (constant at the last measured
// level where f would rise, f's own value where it comes down). Returns a NEW TF1 (same name, parameters, errors, limits,
// chi2/NDF; the free baseline C stays the LAST parameter) if f rises anywhere on [0, x1), else nullptr (f kept as it is).
// The cap is written into the formula, so a consumer reading the persisted TF1 needs no change.
TF1* CapBelowFirstPoint(TF1* f, const std::string& formula, double x1)
{
    if (!(x1 > 0.)) return nullptr;
    const double f1 = f->Eval(x1);
    bool rises = false;
    for (int k = 0; k < 200 && !rises; ++k) rises = f->Eval(x1 * k / 200.0) > f1 * (1.0 + 1e-9);
    if (!rises) return nullptr;
    const std::string xs = Form("%.17g", x1);
    // the variable is the token x only (TMath::Max / TMath::Exp contain an 'x' inside an identifier: \b excludes them)
    const std::string at_x1 = std::regex_replace(formula, std::regex("\\bx\\b"), "(" + xs + ")");
    if (at_x1 == formula) throw std::runtime_error("CapBelowFirstPoint: no variable x in formula '" + formula + "'");
    const std::string capped = "TMath::Min(" + formula + ",(" + at_x1 + ")+1e30*(x>=" + xs + "))";
    double xlo = 0., xhi = 0.;
    f->GetRange(xlo, xhi);
    auto* fc = new TF1(f->GetName(), capped.c_str(), xlo, xhi);
    if (fc->GetNpar() != f->GetNpar())
        throw std::runtime_error("CapBelowFirstPoint: capped formula changed the parameter count");
    for (int ip = 0; ip < f->GetNpar(); ++ip) {
        double lo = 0., hi = 0.;
        f->GetParLimits(ip, lo, hi);
        fc->SetParName(ip, f->GetParName(ip));
        fc->SetParLimits(ip, lo, hi);   // raw copy: keeps FixParameter (lo == hi) -> same GetNumberFreeParameters
        fc->SetParameter(ip, f->GetParameter(ip));
        fc->SetParError(ip, f->GetParError(ip));
    }
    fc->SetChisquare(f->GetChisquare());
    fc->SetNDF(f->GetNDF());
    // self-check: identical at and above x1, never above f(x1) below it
    for (int k = 0; k <= 200; ++k) {
        const double x = 1.0 * k / 200.0;
        const double v = fc->Eval(x), r = f->Eval(x);
        const bool good = (x >= x1) ? std::fabs(v - r) <= 1e-12 * std::max(1.0, std::fabs(r))
                                    : (v <= f1 * (1.0 + 1e-12) && v <= r * (1.0 + 1e-12) + 1e-15);
        if (!good) throw std::runtime_error(Form("CapBelowFirstPoint: self-check failed at dR = %.4f (capped %.6g, fit %.6g)", x, v, r));
    }
    if (fc->GetNumberFreeParameters() != f->GetNumberFreeParameters())
        throw std::runtime_error("CapBelowFirstPoint: number of free parameters changed");
    return fc;
}

// "#lambda" -> "lambda", "R_{p}" -> "R_p": the reports are plain text, the canvas is LaTeX.
std::string ParPlainName(const char* n)
{
    std::string s;
    for (const char* p = n; *p; ++p)
        if (*p != '#' && *p != '{' && *p != '}') s += *p;
    return s;
}

std::string CellName(const std::string& base, int step, int iy, int iz)
{
    return Form("%s_step%d_pt%d_eta%d", base.c_str(), step, iy, iz);
}

}  // namespace

// ================================================================= main

// step   : 3 (cross / 2mu4 term) or 4 (single leg)
// method : powerlaw_fixedRp | powerlaw_floatRp | expo | interp
// sign   : "ss" (same sign) | "os" (opposite sign)
// plateau_mode : "nocorr" (DEFAULT: fit the raw eps_dR with a free baseline C, pair-eta folded into
//                three sign-independent |eta^pair| bins) | "nocorr_9eta" (same, 9 pair-eta bins) |
//                "corr" (STEP 4 only: divide by the large-dR plateau) -- see the PLATEAU MODE block
void fit_dr_corrections(const std::string& sample = "pp_full", bool use_tight_wp = true,
                        int step = 3, const std::string& method = "expo",
                        const std::string& sign = "os",
                        const std::string& plateau_mode = "nocorr", int overlay_year = 24,
                        int ctr_bin = 0)   // HIJING overlay centrality bin (GetDrCorrCtrBin); pp: must be 0
{
    gROOT->SetBatch(kTRUE);

    // D18: `ctr_bin` is a centrality UNIT for the overlay FULL (a default class, or a merged group whose histograms
    // merge_pbpb_dr_ctr_hists.cxx summed); every other sample: a class / 0 exactly as before.
    const DrCorrSample cfg = GetDrCorrSampleCtrUnit(sample, use_tight_wp, overlay_year, ctr_bin);
    if (step == 4 && !DrCorrHasStep4(cfg.key))   // D48 (user 2026-11-15): pp has no Step 4
        throw std::invalid_argument("fit_dr_corrections: Step 4 (single-leg eps_single) is Pb+Pb-only; sample '" + sample
                                    + "' is pp (2mu4: Step 3 only)");
    const StepCfg      S   = MakeStepCfg(step, sign);
    // THE mode switch. Both predicates validate the token (they throw on anything else). Never
    // compare `plateau_mode` to a literal here: "nocorr_9eta" is ALSO a no-plateau-correction
    // mode, and a `== "nocorr"` test would silently apply the plateau to it.
    const bool         nocorr   = DrCorrModeNoPlateau(plateau_mode);
    const bool         etamerge = DrCorrModeMergeEta(plateau_mode);
    const std::string  mode_dir = DrCorrPlateauModeDir(plateau_mode);
    const std::string  mode_text = std::string(nocorr
        ? "NO plateau correction (raw eps, free baseline C)" : "plateau-normalized")
        + (etamerge ? (DrCorrModeBarrelEndcap(plateau_mode) ? ", pair-eta MERGED into two sign-independent |eta| bins (barrel / endcap, D18)"
                                                             : ", pair-eta MERGED into three sign-independent |eta| bins") : "")
        + (DrCorrModeMergePt(plateau_mode) ? ", pair pT INTEGRATED (D18 same-sign study)" : "");
    const MethodCfg    M   = MakeMethodCfg(method, nocorr);
    // Effective flat onset of THIS fit, written into the report and the provenance ("Rp="), which the plotter reads for the
    // equation and the read-back test.
    const bool   enh = IsEnhMethod(method);
    const bool   overlay_full = DrCorrIsOverlay(sample) && !DrCorrIsOverlayTest(sample);
    if (enh && !overlay_full)
        throw std::runtime_error("fit_dr_corrections: method '" + method + "' is the Pb+Pb overlay "
                                 "FULL enhancement form (D13); sample '" + sample + "' is not it");
    // D15 (user 2026-11-16): Pb+Pb overlay FULL = the enhancement forms ONLY (no expo / polyu_fixedRp / interp)
    if (overlay_full && !enh)
        throw std::runtime_error("fit_dr_corrections: method '" + method + "' is not allowed for the Pb+Pb overlay FULL "
                                 "(D15: expo_enh | polyu_enh_rp05 only)");
    // D18 (user 2026-11-23): the overlay FULL is fitted on the barrel / endcap |eta^pair| cells ONLY ("nocorr_2eta", and the
    // pair-pT-integrated same-sign study "nocorr_2eta_ptint"); the 3- and 9-|eta^pair| groupings are retired there, and the
    // D18 modes exist for nothing else.
    if (overlay_full != DrCorrModeBarrelEndcap(plateau_mode))
        throw std::runtime_error("fit_dr_corrections: plateau mode '" + plateau_mode + "' with sample '" + sample
                                 + "' -- D18: the overlay FULL uses nocorr_2eta / nocorr_2eta_ptint only, and only it uses them");
    // enhancement forms: R_max (0.3; a per-cell override is reported per cell) or 0.5 (polyu_enh_rp05)
    const double rp_eff = enh ? (method == "polyu_enh_rp05" ? kEnhRp05 : kEnhRmax) : S.flat_onset;
    const std::string  wp_suf  = DrCorrWpSuffix(use_tight_wp);
    const std::string  wp_text = use_tight_wp ? "Tight muons" : "Medium muons";
    const std::string  sign_text = DrCorrSignText(sign);          // throws on an unknown token
    const std::string  sign_ftag = DrCorrSignFileTag(sign);
    const std::string  series    = sign_text;

    std::cout << "\n================ fit_dr_corrections: " << sample << " / step " << step
              << " / " << method << " / " << wp_text << " / " << series << " / " << mode_text
              << " ================\n";

    // The ONE place the plateau mode enters the output PATH: everything this job writes below
    // (the guard report and the per-method report directory) hangs off `sdir`.
    const std::string sdir = cfg.out_base + DrCorrFitDir(cfg.key, step) + "/" + mode_dir;

    // The pair-pT-binning token must be in BOTH input names: without it a 4-bin run reads the
    // NOMINAL 8-bin histograms while its plateau map is 4x9 (the cell-count guard below catches
    // that, but only after the fact).
    const std::string plateau_path = DrCorrPlateauFile(cfg, use_tight_wp);
    const std::string hist_path = DrCorrHistFile(cfg, use_tight_wp,
                                                 MCTrigEffPairPt::FileSuffix() + S.file_suffix);
    // Plateau-file key tag. The SIGN is part of it (h_step3_ss_plateau / prov_step3_ss), because
    // the plateau file holds all three series side by side. The keys WRITTEN below keep the plain
    // "step<N>" tag -- the sign is in the fit FILE name, so every consumer reads one set of names.
    const std::string ptag = "step" + std::to_string(step) + "_" + sign;
    // where the REPORTED plateau comes from (D18 overlay FULL: measured from the histogram file itself)
    const std::string plateau_src = overlay_full ? hist_path + " [full-dR hists, measured here, D18]" : plateau_path;
    const std::string tag  = "step" + std::to_string(step);

    // ---- availability probe for the SIGN series (non-fatal by design) -------------------------
    // A production filled before the per-sign booking (e.g. the HIJING overlay) has neither the
    // per-sign histograms nor the per-sign plateaus. Skipping with a printed note keeps a driver
    // loop over samples running; throwing here would take the other samples down too.
    {
        bool have_plateau = overlay_full, have_hists = false;   // D18: the overlay FULL measures its plateaus HERE (below)
        if (!overlay_full) if (TFile* p1 = TFile::Open(plateau_path.c_str(), "READ")) {
            if (!p1->IsZombie()) have_plateau = p1->Get(("h_" + ptag + "_plateau").c_str());
            p1->Close();
        }
        if (TFile* p2 = TFile::Open(hist_path.c_str(), "READ")) {
            if (!p2->IsZombie())
                have_hists = p2->Get((S.h_prefix + "zoom_vs_pt_eta_num").c_str());
            p2->Close();
        }
        if (!have_plateau || !have_hists) {
            std::cout << "  SKIPPED: sample '" << sample << "' has no " << sign_text
                      << " inputs yet (" << (have_plateau ? "" : "no h_" + ptag + "_plateau in "
                                                                 + plateau_path + "  ")
                      << (have_hists ? "" : "no " + S.h_prefix + "zoom_vs_pt_eta_num in "
                                            + hist_path)
                      << ").\n  Re-fill the histograms with the per-sign booking to produce it."
                         "\n";
            return;
        }
    }

    // ---------------------------------------------------------------- 1. plateaus (ROOT file)
    // D18 (overlay FULL): NOT read. A merged centrality unit has no plot_mc_trig_eff plateau file, and in the folded
    // no-plateau-correction modes the map is RE-MEASURED from this file's own full-dR histograms anyway (section 2b, the SAME
    // estimator, dr_correction_plateau.h); the inclusive plateau is measured there too. The plateau is reported, never applied.
    TH2D *hplat = nullptr, *hpnb = nullptr, *hpsys = nullptr;
    double plat_incl = 0., plat_incl_err = 0.;
    if (!overlay_full) {
    TFile* fpl = OpenRead(plateau_path);
    MCTrigEffBinning::CheckStamp(fpl, "fit_dr_corrections plateau file");
    hplat = GetObj<TH2D>(fpl, "h_" + ptag + "_plateau");
    hpnb  = GetObj<TH2D>(fpl, "h_" + ptag + "_plateau_nbins");
    TH1D* hpinc = GetObj<TH1D>(fpl, "h_" + ptag + "_plateau_inclusive");
    // PROVENANCE. Every sample shares the same (pair pT, pair eta) binning, so an edge check
    // could never catch a cross-sample mix-up; the only thing that can is the stamp the producer
    // wrote. Refuse to normalize one sample's curves by another sample's (or another WP's)
    // plateaus.
    {
        TNamed* prov = GetObj<TNamed>(fpl, "prov_" + ptag);
        const std::string title = prov->GetTitle();
        if (title.find("sample=" + sample + ";") == std::string::npos ||
            title.find("WP=" + wp_text + ";") == std::string::npos)
            throw std::runtime_error("fit_dr_corrections: plateau file " + plateau_path
                + " was written for a DIFFERENT sample/WP -- its stamp is '" + title
                + "', this job is sample=" + sample + ", WP=" + wp_text);
    }
    hplat = (TH2D*)hplat->Clone(("plat_" + ptag).c_str()); hplat->SetDirectory(nullptr);
    hpnb  = (TH2D*)hpnb ->Clone(("pnb_"  + ptag).c_str()); hpnb ->SetDirectory(nullptr);
    // Plateau-window normalization systematic |p[kLo,kHi] - p[kSystLo,kSystHi]| (nominal
    // [2, 3.5] against the retired [1, 4]; MCTrigEffPlateauWindow.h), added 2026-08-04. OPTIONAL:
    // a plateau file written before that date has no such key, and the fit is unaffected by it
    // (it is reported, never applied), so an older file must keep working rather than throw.
    hpsys = (TH2D*)fpl->Get(("h_" + ptag + "_plateau_syst").c_str());
    if (hpsys) { hpsys = (TH2D*)hpsys->Clone(("psys_" + ptag).c_str()); hpsys->SetDirectory(nullptr); }
    plat_incl     = hpinc->GetBinContent(1);
    plat_incl_err = hpinc->GetBinError(1);
    fpl->Close();
    std::cout << "  plateaus read from " << plateau_path << "\n"
              << "  inclusive plateau = " << Form("%.4f +- %.4f", plat_incl, plat_incl_err) << "\n";
    }   // !overlay_full

    // ------------------------------------------------- 2. input histograms (read BEFORE the guard)
    // They are opened here, ahead of the guard, because the pair-pT GROUPING is derived from their
    // own axis and -- in the merged mode -- the plateau map itself has to be re-measured on the
    // merged cells before anything can be guarded or reported.
    // D18 merged centrality unit: its summed histogram file must be NEWER than every member class's file
    // (merge_pbpb_dr_ctr_hists.cxx); a member refilled after the merge would otherwise be fitted stale, silently.
    if (cfg.ctr_members.size() > 1) {
        Long_t id, sz, fl, mt_m, mt_c;
        if (gSystem->GetPathInfo(hist_path.c_str(), &id, &sz, &fl, &mt_m) != 0)
            throw std::runtime_error("fit_dr_corrections: merged-unit histogram file missing: " + hist_path);
        for (int m : cfg.ctr_members) {
            const std::string mp = DrCorrHistFile(GetDrCorrSample(sample, use_tight_wp, overlay_year, m), use_tight_wp,
                                                  MCTrigEffPairPt::FileSuffix() + S.file_suffix);
            if (gSystem->GetPathInfo(mp.c_str(), &id, &sz, &fl, &mt_c) != 0)
                throw std::runtime_error("fit_dr_corrections: member histogram file missing: " + mp);
            if (mt_c > mt_m)
                throw std::runtime_error("fit_dr_corrections: " + mp + " is NEWER than the merged " + hist_path
                                         + " -- re-run merge_pbpb_dr_ctr_hists.cxx");
        }
    }
    TFile* fh = OpenRead(hist_path);
    MCTrigEffBinning::CheckStamp(fh, "fit_dr_corrections Step histograms");
    if (overlay_full) OverlayEvGeo::RequireStamp(fh, "fit_dr_corrections Step histograms");   // D26
    // Staleness: the plateau file is produced BY the histograms, so it must be at least as new.
    // (A plot_mc_trig_eff run that predates a hist refill would normalize the new curves by the
    // old plateaus -- the exact silent-wrong-result this ROOT-file hand-off exists to prevent.)
    if (!overlay_full) {   // D18 overlay FULL: no plateau file (measured below from these histograms)
        Long_t id, sz, fl, mt_h, mt_p;
        gSystem->GetPathInfo(hist_path.c_str(),    &id, &sz, &fl, &mt_h);
        gSystem->GetPathInfo(plateau_path.c_str(), &id, &sz, &fl, &mt_p);
        if (mt_p < mt_h)
            std::cout << "  ** WARNING: the plateau file is OLDER than the histogram file\n"
                      << "     " << plateau_path << "\n     is older than\n     " << hist_path
                      << "\n     -> re-run plot_mc_trig_eff() for this sample/WP before trusting "
                         "these fits.\n";
    }
    TH3D* h3n = GetObj<TH3D>(fh, S.h_prefix + "zoom_vs_pt_eta_num");
    TH3D* h3d = GetObj<TH3D>(fh, S.h_prefix + "zoom_vs_pt_eta_denom");
    TH3D* h3a = GetObj<TH3D>(fh, S.h_prefix + "zoom_vs_pt_eta_errA");
    TH3D* h3b = GetObj<TH3D>(fh, S.h_prefix + "zoom_vs_pt_eta_errB");
    TH3D* h3p = S.has_cov ? GetObj<TH3D>(fh, S.h_prefix + "zoom_vs_pt_eta_covP") : nullptr;
    TH3D* h3q = S.has_cov ? GetObj<TH3D>(fh, S.h_prefix + "zoom_vs_pt_eta_covQ") : nullptr;
    // D16 (2026-12-10): pp Step-3 point errors from the EXPECTED binomial variance over all pairs (errC/errD); THROWING
    // accessors -- a Step-3 file filled before D16 must be refilled, never silently fall back to the fired-only form.
    const bool exp_err = (step == 3) && DrReach::UseExpectedErrors(cfg.key);
    TH3D* h3c  = exp_err ? GetObj<TH3D>(fh, S.h_prefix + "zoom_vs_pt_eta_errC") : nullptr;
    TH3D* h3dq = exp_err ? GetObj<TH3D>(fh, S.h_prefix + "zoom_vs_pt_eta_errD") : nullptr;
    std::cout << "  ratio-error model: " << (exp_err ? "expected (all pairs, D16)" : "fired-only (round 7)") << "\n";

    // The plateau map and the histograms MUST describe the same cells, or a cell would be
    // normalized by another cell's plateau. Check the binning, do not assume it.
    // (D18 overlay FULL: no plateau file -> nothing to cross-check; the map is measured from these histograms below)
    const int npt_src  = overlay_full ? h3n->GetYaxis()->GetNbins() : hplat->GetNbinsX();   // as FILLED, before any grouping
    const int neta_src = overlay_full ? h3n->GetZaxis()->GetNbins() : hplat->GetNbinsY();   // as FILLED, before any grouping
    if (!overlay_full) {
    if (h3n->GetYaxis()->GetNbins() != npt_src || h3n->GetZaxis()->GetNbins() != neta_src)
        throw std::runtime_error("fit_dr_corrections: plateau map (" + std::to_string(npt_src) + "x"
            + std::to_string(neta_src) + ") does not match the histogram cells ("
            + std::to_string(h3n->GetYaxis()->GetNbins()) + "x"
            + std::to_string(h3n->GetZaxis()->GetNbins()) + ") -- stale plateau file?");
    for (int iy = 1; iy <= npt_src + 1; ++iy)
        if (std::fabs(h3n->GetYaxis()->GetBinLowEdge(iy) - hplat->GetXaxis()->GetBinLowEdge(iy))
            > 1e-6)
            throw std::runtime_error("fit_dr_corrections: pair-pT edges differ between the "
                                     "plateau file and the histograms -- stale plateau file?");
    for (int iz = 1; iz <= neta_src + 1; ++iz)
        if (std::fabs(h3n->GetZaxis()->GetBinLowEdge(iz) - hplat->GetYaxis()->GetBinLowEdge(iz))
            > 1e-6)
            throw std::runtime_error("fit_dr_corrections: pair-eta edges differ between the "
                                     "plateau file and the histograms -- stale plateau file?");
    }   // !overlay_full


    // ------------------------------------------------- 2b. the CELL GROUPING of the fit cells
    // One fit cell per group, on BOTH axes. The pair-pT axis is always the filled one. The pair-eta
    // axis is the filled one too, except in mode "nocorr", which makes the 9 pair-eta bins THREE
    // sign-independent |eta| bins (dr_correction_cell_groups.h: what it is, why, and why it is not
    // a new binning). Both are derived from the histograms' OWN axes -- no edge is typed here, in
    // the report, or in the plot stage.
    // D18: the pair-pT axis is ONE cell in the pT-integrated study mode (MakeDrPtGroups); the |eta^pair| fold's boundaries
    // follow the mode (3 cells "nocorr", barrel / endcap for the D18 modes).
    const DrAxisGroups G    = MakeDrPtGroups(h3n->GetYaxis(), plateau_mode);
    const DrAxisGroups Geta = MakeDrEtaGroups(h3n->GetZaxis(), etamerge, plateau_mode);
    if (G.merged)
        std::cout << "  pair-pT cells MERGED: " << npt_src << " filled bins -> " << DrGroupsDescribe(G, "pT_pair", " GeV") << "\n";
    if (etamerge)
        std::cout << "  pair-eta cells MERGED: " << neta_src << " filled bins -> "
                  << DrGroupsDescribe(Geta, "eta_pair", "") << "\n";
    if (overlay_full && !etamerge)
        throw std::runtime_error("fit_dr_corrections: internal inconsistency -- the D18 modes must fold pair eta");

    // In the folded mode the plateau map on disk describes the UN-grouped grid,
    // so it cannot be read cell-by-cell: a grouped cell has no entry in it. It is RE-MEASURED here
    // on the grouped cells, from the full-dR histograms in the same file, with the SAME estimator
    // and the SAME window as the producer used (dr_correction_plateau.h) -- and, exactly as in the
    // un-grouped no-plateau-correction mode, nothing is normalized by the result: it is measured so
    // the report can state it and so every mode's report stays comparable line by line.
    if (etamerge) {
        TH3D* f3n = GetObj<TH3D>(fh, S.h_prefix + "full_vs_pt_eta_num");
        TH3D* f3d = GetObj<TH3D>(fh, S.h_prefix + "full_vs_pt_eta_denom");
        TH3D* f3a = GetObj<TH3D>(fh, S.h_prefix + "full_vs_pt_eta_errA");
        TH3D* f3b = GetObj<TH3D>(fh, S.h_prefix + "full_vs_pt_eta_errB");
        // THROWING accessors, like the four above: a missing covariance term would otherwise be
        // read as "no leg-leg covariance" and the merged Step-4 plateau errors would come out
        // silently too small instead of failing.
        TH3D* f3p = S.has_cov ? GetObj<TH3D>(fh, S.h_prefix + "full_vs_pt_eta_covP") : nullptr;
        TH3D* f3q = S.has_cov ? GetObj<TH3D>(fh, S.h_prefix + "full_vs_pt_eta_covQ") : nullptr;
        TH3D* f3c  = exp_err ? GetObj<TH3D>(fh, S.h_prefix + "full_vs_pt_eta_errC") : nullptr;
        TH3D* f3dq = exp_err ? GetObj<TH3D>(fh, S.h_prefix + "full_vs_pt_eta_errD") : nullptr;

        TH2D* mplat = BookDrGroupMap(G, Geta, "plat_merged_" + ptag, "plateau");
        TH2D* mpnb  = BookDrGroupMap(G, Geta, "pnb_merged_"  + ptag, "n #DeltaR bins in the window");
        TH2D* mpsys = BookDrGroupMap(G, Geta, "psys_merged_" + ptag, "plateau-window systematic");
        for (int iy = 1; iy <= G.n; ++iy) {
            for (int iz = 1; iz <= Geta.n; ++iz) {
                TH1D* rf = DrGroupCellRatio(f3n, f3d, f3a, f3b, f3p, f3q, G, Geta, iy, iz,
                                            Form("mplat_%s_%d_%d", ptag.c_str(), iy, iz), f3c, f3dq);
                const PlateauCell pc = PlateauFromRatio(rf);
                delete rf;
                // Same convention as the producer: an unmeasurable cell is written as 0 with 0
                // error, and the consumer must read plateau <= 0 as "no plateau", never divide.
                mplat->SetBinContent(iy, iz, pc.nb > 0 ? pc.mean : 0.);
                mplat->SetBinError  (iy, iz, pc.nb > 0 ? pc.err  : 0.);
                mpnb ->SetBinContent(iy, iz, pc.nb);
                mpsys->SetBinContent(iy, iz, pc.nb > 0 ? pc.syst : -1.);
            }
        }
        if (overlay_full) {   // D18: the inclusive plateau, measured here (no plateau file), same estimator
            TH1D* rf = DrGroupCellRatio(f3n, f3d, f3a, f3b, f3p, f3q, G, Geta, 0, 0, Form("mplat_%s_incl", ptag.c_str()), f3c, f3dq);
            const PlateauCell pc = PlateauFromRatio(rf);
            delete rf;
            plat_incl = pc.nb > 0 ? pc.mean : 0.; plat_incl_err = pc.nb > 0 ? pc.err : 0.;
            std::cout << "  plateaus MEASURED from " << hist_path << " (D18, no plateau file)\n  inclusive plateau = "
                      << Form("%.4f +- %.4f", plat_incl, plat_incl_err) << "\n";
        }
        delete hplat; delete hpnb; if (hpsys) delete hpsys;
        hplat = mplat; hpnb = mpnb; hpsys = mpsys;
    }

    const int npt = hplat->GetNbinsX();   // = G.n, the number of FIT CELLS along pair pT
    if (npt != G.n)
        throw std::runtime_error("fit_dr_corrections: internal inconsistency -- the plateau map has "
                                 + std::to_string(npt) + " pair-pT cells, the grouping has "
                                 + std::to_string(G.n));
    const int neta = hplat->GetNbinsY();  // = Geta.n, the number of FIT CELLS along pair eta
    if (neta != Geta.n)
        throw std::runtime_error("fit_dr_corrections: internal inconsistency -- the plateau map has "
                                 + std::to_string(neta) + " pair-eta cells, the grouping has "
                                 + std::to_string(Geta.n));

    // ---------------------------------------------------------------- 3. the guard
    // GUARD POLICY (user, 2026-08-11). The measurement, the reporting and the per-cell lists are
    // IDENTICAL for both series. NOTHING IS FATAL since 2026-10-15: the fatal tier belonged to the
    // sign-INTEGRATED, plateau-corrected series of a FULL production (the then nominal deliverable),
    // and that configuration was removed. Each remaining sign holds only a fraction of the pairs
    // (same sign ~13% of the selected sample), so a per-sign failure is a statistics statement about
    // that subsample. The unmeasurable-cell screen and the fit_ok flag are untouched by this, so an
    // unusable cell is still never published in ANY series.
    // ... and in the no-plateau-correction modes nothing is normalized by the plateau at all, so
    // |plateau-1| cannot disqualify a cell. The measurement and the per-cell lists below are
    // produced in every mode.
    std::vector<std::string> violations, flagged, unmeasured, wsyst;
    double wsyst_max = 0.;
    for (int iy = 1; iy <= npt; ++iy) {
        for (int iz = 1; iz <= neta; ++iz) {
            const double v = hplat->GetBinContent(iy, iz);
            const double e = hplat->GetBinError(iy, iz);
            const char* cell = Form("pT_pair[%.1f,%.1f) x eta_pair[%.1f,%.1f)",
                                    hplat->GetXaxis()->GetBinLowEdge(iy),
                                    hplat->GetXaxis()->GetBinUpEdge(iy),
                                    hplat->GetYaxis()->GetBinLowEdge(iz),
                                    hplat->GetYaxis()->GetBinUpEdge(iz));
            // UNMEASURABLE SCREEN (user policy: such cells are NOT plotted, and their count IS
            // reported; no silent fallback). `v <= 0.` alone was far too weak -- it let through
            // overlay cells with a plateau of 0.0078-0.27, which are then used as DIVISORS, so
            // eps/plateau exploded to O(15) and the "fit" was parameters pinned at their bounds
            // through panels containing no visible data at all. Two additional objective screens:
            //   (a) plateau too far below 1 to be a normalization at all. The plateau is a RATIO
            //       that must tend to 1; a value below kPlateauMinUsable is not a small offset,
            //       it is an empty cell, and dividing by it manufactures a huge correction.
            //   (b) relative error >= 100%: the cell carries no information (e.g. the pp cell
            //       1.0879 +- 1.0879 built from a SINGLE dR bin, which the old guard called "ok"
            //       because it only ever tested |p-1| and never the error).
            const double e_cell = hplat->GetBinError(iy, iz);
            const bool   degenerate    = (v > 0. && v < 0.5);
            const bool   uninformative = (v > 0. && e_cell >= v);
            if (hpnb->GetBinContent(iy, iz) <= 0 || !DrCorrPlateauUsable(v, e_cell)) {
                unmeasured.push_back(std::string(cell) +
                    (degenerate    ? Form("  [plateau %.4f < 0.5: not a normalization]", v)
                   : uninformative ? Form("  [rel. error %.0f%%: no information]", 100. * e_cell / v)
                   : ""));
                continue;
            }
            if (hpsys) {
                const double s = hpsys->GetBinContent(iy, iz);
                if (s >= 0.) {
                    wsyst.push_back(Form("%s : %.4f", cell, s));
                    wsyst_max = std::max(wsyst_max, s);
                }
            }
            const double dev = std::fabs(v - 1.0);
            if (dev > kPlateauGuardTol)
                violations.push_back(Form("%s : plateau = %.4f +- %.4f  (|plateau-1| = %.4f)",
                                          cell, v, e, dev));
            else if (dev > kPlateauFlagTol)
                flagged.push_back(Form("%s : plateau = %.4f +- %.4f  (|plateau-1| = %.4f)",
                                       cell, v, e, dev));
        }
    }
    {
        const std::string gdir = sdir + DrCorrWpDir(use_tight_wp);
        gSystem->mkdir(gdir.c_str(), kTRUE);
        // The tier rule and WHO enforces it. In the no-plateau-correction modes the tiers are still
        // COMPUTED and the same cells are still listed -- so the modes' reports can be compared
        // line by line -- but nothing enforces them, and the report must say so. In "corr" (step 4)
        // the tiers are reported too; since 2026-10-15 no tier is fatal anywhere.
        std::string rule_block;
        if (nocorr) {
            rule_block =
                std::string("# the two |plateau-1| tiers (FLAGGED > ") + Form("%g", kPlateauFlagTol)
                + ", FAILING > " + Form("%g", kPlateauGuardTol) + ") are computed and listed below"
                  " exactly as in the\n"
                  "#       plateau-corrected mode, so the same cells can be compared line by line."
                  " NEITHER TIER IS ENFORCED HERE, for any series\n"
                  "#       and any production: no curve is divided by the plateau, so no value of"
                  " it can make a cell unusable. The screens that\n"
                  "#       DO apply in this mode are the fit's own: too few points, a failed fit,"
                  " or a correction that is not > 0 over [0, Rp].\n";
        } else {
            rule_block =
                std::string("# rule: a FULL production should satisfy |plateau-1| <= ")
                + Form("%g", kPlateauGuardTol)
                + " in EVERY (pair pT, pair eta) cell; cells with |plateau-1| > "
                + Form("%g", kPlateauFlagTol) + " are FLAGGED but allowed, and carry |plateau-1| as a\n"
                  "#       systematic (docs/systematic_uncertainties.md 1a).\n"
                  "# this is the " + series + " series: every flagged/failing/unmeasurable cell is"
                  " measured and listed below, but the fatal tier is NOT enforced (removed\n"
                  "#       2026-10-15 with the sign-integrated series). One sign carries only a"
                  " fraction of the pairs (same sign ~13% of the selected\n"
                  "#       sample), so a failing cell here is a statement about the statistics of"
                  " this subsample. The unmeasurable-cell screen and the\n"
                  "#       fit_ok flag still apply, so nothing unusable is published from this"
                  " series.\n";
        }
        // The grouped-axis note, built from the GROUPING's OWN edges (never a typed value).
        const std::string g_etamerge_note = etamerge
            ? std::string("# PAIR-eta CELLS (") + std::to_string(neta_src) + " filled bins -> "
              + std::to_string(Geta.n) + " fit cells, three sign-independent |eta| bins):\n"
                "#       " + DrGroupsDescribe(Geta, "eta_pair", "") + "\n"
                "#       The plateau of every cell below is RE-MEASURED on the merged grid from"
                " the full-dR histograms with the same\n"
                "#       estimator and window as the producer used.\n"
            : std::string();
        std::ofstream os(gdir + "plateau_guard_report" + sign_ftag + ".txt");
        os << "# Large-dR plateau guard, " << S.quantity << " (Step " << step << ")\n"
           << g_etamerge_note
           << "# sample=" << sample << " (" << (cfg.is_full_sample ? "FULL" : "TEST")
           << " production)  WP=" << wp_text << "  series=" << series << "\n"
           << "# source: " << plateau_src << "  (keys h_" << ptag << "_*)\n"
           << (nocorr
               ? "# PLATEAU MODE: no plateau correction. NOTHING below is applied to the fits --"
                 " each cell's raw eps is fitted with a FREE\n"
                 "#       baseline C determined from the dR < 1 data alone, so the plateau"
                 " measured here is REPORTED FOR INFORMATION\n"
                 "#       ONLY: it disqualifies no cell, and a cell whose plateau is unmeasurable"
                 " is still fitted. In this mode a cell is\n"
                 "#       skipped only for too few points or a failed/unphysical fit.\n"
               : "")   // the nominal mode's report is left BYTE-IDENTICAL to the pre-2026-08-11
                       // one -- it only moved into plateau_corrected/, and the directory says so

           << rule_block
           << "# plateau window: dR in [" << MCTrigEffPlateau::kLo << ","
           << MCTrigEffPlateau::kHi << "]  (systematic variation: dR in ["
           << MCTrigEffPlateau::kSystLo << "," << MCTrigEffPlateau::kSystHi << "])\n"
           << "# inclusive plateau = " << Form("%.4f +- %.4f", plat_incl, plat_incl_err) << "\n\n";
        os << "unmeasurable cells (no dR bin in the plateau window): " << unmeasured.size() << "\n";
        for (const auto& u : unmeasured) os << "  " << u << "\n";
        os << "\nFLAGGED cells (" << kPlateauFlagTol << " < |plateau-1| <= " << kPlateauGuardTol
           << ", allowed, carry a systematic) : " << flagged.size() << "\n";
        for (const auto& f : flagged) os << "  " << f << "\n";
        os << "\nFAILING cells (|plateau-1| > " << kPlateauGuardTol << ") : " << violations.size()
           << "\n";
        for (const auto& v : violations) os << "  " << v << "\n";
        if (hpsys) {
            os << "\nplateau-WINDOW systematic |plateau[nominal] - plateau[retired [1,4]]| per"
                  " cell (reported, NOT applied here; it is an uncertainty on the normalization,"
                  " docs/systematic_uncertainties.md 1a) -- max = "
               << Form("%.4f", wsyst_max) << "\n";
            for (const auto& w : wsyst) os << "  " << w << "\n";
        }
        os << "\nverdict: " << (nocorr
                              ? "not applicable (no plateau correction: the plateau is measured"
                                " and reported, nothing is normalized by it)"
                              : violations.empty()
                                  ? "PASS"
                                  : (cfg.is_full_sample
                                         ? "reported, not enforced (" + series + " series)"
                                         : "reported, exempt (TEST sample)"))
           << "\n";
        std::cout << "  wrote " << gdir << "plateau_guard_report" << sign_ftag << ".txt\n";
    }
    if (!flagged.empty()) {
        std::cout << "  ~~ FLAGGED: " << flagged.size() << " cell(s) with "
                  << kPlateauFlagTol << " < |plateau-1| <= " << kPlateauGuardTol
                  << " (allowed; each carries |plateau-1| as a systematic):\n";
        for (const auto& f : flagged) std::cout << "     " << f << "\n";
    }
    if (!violations.empty()) {
        std::cout << "  !! " << violations.size() << " cell(s) with |plateau-1| > "
                  << kPlateauGuardTol << ":\n";
        for (const auto& v : violations) std::cout << "     " << v << "\n";
    }
    if (!violations.empty()) {
        std::cout << "  (" << (nocorr ? std::string("no plateau correction")
                             : cfg.is_full_sample ? series + " series"
                                                  : std::string("TEST sample"))
                  << " -> guard NOT enforced; the cells above are reported only.)\n";
    } else {
        std::cout << "  plateau guard PASSED (all |plateau-1| <= " << kPlateauGuardTol
                  << (flagged.empty() ? "" : "; see the FLAGGED cells above") << ").\n";
    }

    // ---------------------------------------------------------------- 4. fit every cell
    TH2D* hchi  = BookLike(hplat, "h_" + tag + "_chi2ndf", "#chi^{2}/ndf");
    std::vector<TH2D*> hpar;
    // 4 in the nominal mode (unchanged); one more only when the formula really has a 5th
    // parameter (nocorr polyu, whose free baseline C is [4]).
    for (int ip = 0; ip < std::max(4, M.npar); ++ip)
        hpar.push_back(BookLike(hplat, "h_" + tag + "_par" + std::to_string(ip),
                                "fit parameter " + std::to_string(ip)));
    TH2D* hf0   = BookLike(hplat, "h_" + tag + "_f_at_0",  "fitted correction at #DeltaR = 0");
    // D27: x1 of the cells whose stored TF1 carries the no-rise cap below the first fitted point (0 = not capped)
    TH2D* hcap  = BookLike(hplat, "h_" + tag + "_lowdr_cap_x1", "#DeltaR of the first fitted point if capped below it (D27), else 0");
    TH2D* hstat = BookLike(hplat, "h_" + tag + "_fit_ok",  "1 = fit converged, 0 = no fit");
    TH2D* hknot = BookLike(hplat, "h_" + tag + "_knot_rel_err",
                           "mean relative stat. error of the interpolated points");
    // PLATEAU-REACH CONSTRAINT (pp24_dr_fit_plateau_reach_highpt.md §3a/§3c, user 2026-12-03): pp Step-3 expo / polyu in the
    // no-plateau-correction modes. expo is fitted in (A, R, p, C) with R = the reach radius (slope <= DrReach::kSlopeTol
    // beyond it) and R <= T(cell); polyu has R_p = T(cell). Above the region split the expo goes through the H1/H2/H3 tiers.
    const bool reach_on = DrReach::Applies(cfg.key) && step == 3 && nocorr && !enh
                          && (method == "expo" || method == "polyu_fixedRp");
    TH2D* hreachR = nullptr; TH2D* hreachT = nullptr; TH2D* hfithi = nullptr; TH2D* htier = nullptr;
    // Stage 3 (D14, OPT-IN STUDY): fit range tied to the data signal-region DeltaR window (env MCTRIGEFF_DRFIT_RANGE).
    DrReach::WindowFitRange wrange;
    if (reach_on) wrange = DrReach::LoadWindowFitRange();
    if (wrange.on) {
        const TAxis* ax = hplat->GetXaxis();
        const TAxis* qx = wrange.q->GetXaxis();
        if (qx->GetNbins() != ax->GetNbins())
            throw std::runtime_error("fit_dr_corrections: signal-region quantile pT axis != fit-cell pT axis");
        for (int i = 1; i <= ax->GetNbins() + 1; ++i)
            if (std::fabs(qx->GetBinLowEdge(i) - ax->GetBinLowEdge(i)) > 1e-3)
                throw std::runtime_error("fit_dr_corrections: signal-region quantile pT edges != fit-cell edges (pair_pt_coarse_bins)");
        std::cout << "  FIT-RANGE RULE " << wrange.token << ": x_hi per pair-pT bin =";
        for (int i = 1; i <= ax->GetNbins(); ++i) std::cout << Form(" %.3f", wrange.XHi(ax->GetBinLowEdge(i)));
        std::cout << "\n";
    }
    if (reach_on && method == "expo") {   // the reach / tier maps describe the expo reach fit only (polyu: R_p = T, see report)
        hreachR = BookLike(hplat, "h_" + tag + "_reach_R", "plateau-reach radius R (slope #leq 10^{-3} beyond)");
        hreachT = BookLike(hplat, "h_" + tag + "_reach_T", "reach threshold T (R #leq T)");
    }
    if ((reach_on && method == "expo") || wrange.on)
        hfithi  = BookLike(hplat, "h_" + tag + "_fit_hi",  "upper end of the fitted #DeltaR range");
    if (reach_on && method == "expo") {
        htier   = BookLike(hplat, "h_" + tag + "_hipt_tier",
                           "0 = region A fit, 1/2/3 = high-p_{T} tier H1/H2/H3, -1 = no tier converged");
    }
    std::vector<std::string> tier_lines;   // per high-pT cell, for the report
    // D6 point gate (user 2026-12-03): every pp Step-3 no-plateau-correction fit / knot set
    const bool point_gate = DrReach::PointGateApplies(cfg.key, step, nocorr, enh);
    int n_points_gated = 0;

    const std::string out_path = DrCorrFitFile(cfg, use_tight_wp, step, method, sign,
                                              plateau_mode);
    gSystem->mkdir(gSystem->DirName(out_path.c_str()), kTRUE);
    TFile* fout = TFile::Open(out_path.c_str(), "RECREATE");
    if (!fout || fout->IsZombie())
        throw std::runtime_error("fit_dr_corrections: cannot write " + out_path);
    fout->cd();
    if (overlay_full) TNamed(OverlayEvGeo::kStampKey, OverlayEvGeo::Get().tag.c_str()).Write();   // D26 provenance

    // one plot/report subdirectory per method (and medium/ inside it for the Medium WP)
    const std::string mdir = sdir + method + "/" + DrCorrWpDir(use_tight_wp);
    gSystem->mkdir(mdir.c_str(), kTRUE);
    // The grouped-axis note of the FIT report, built from the GROUPING's OWN edges.
    // Self-describing artefact: a fit report must state the shape restriction its numbers were
    // produced under, or a later reader cannot tell a railed parameter from a measured one.
    const std::string r_shape_note_expo = (method == "expo" && step == 3)
        ? std::string("# SHAPE RESTRICTION (user, 2026-09-07), Step-3 `expo` ONLY. Two physics"
                      " requirements, imposed as fit LIMITS on\n"
                      "#   f = C + A exp[-(dR/lambda)^p]  (C is the FREE fitted baseline in the"
                      " `nocorr` family -- the `C=` column below --\n"
                      "#   and is FIXED at 1 in the plateau-corrected mode; see the `formula:`"
                      " line above):\n"
                      "#   (1) The small-dR plateau f(0) = C + A must lie BELOW the large-dR"
                      " plateau C -- the dR correlation is an\n"
                      "#       INEFFICIENCY at small dR, never an enhancement. That is exactly"
                      " A < 0, which also makes f monotone\n"
                      "#       INCREASING in dR. Imposed as the CLOSURE A <= 0 (limit [-5, 0]).\n"
                      "#   (2) The requirement that the turning point"
                      " dR_infl = lambda*((p-1)/p)^(1/p) sit at dR > 0, and the requirement\n"
                      "#       f'(0) = 0, are FOR THIS FORM THE SAME CONDITION, p > 1 -- so there"
                      " is no weaker fallback to relax to.\n"
                      "#       (p = 1 gives the finite slope |A|/lambda at dR = 0; p < 1 gives an"
                      " INFINITE slope there and no positive\n"
                      "#       inflection at all -- the 'concave rise, turning point < 0'"
                      " failure.) Imposed as the CLOSURE p >= 1 (limit\n"
                      "#       [1, 8]), since MINUIT cannot express a strict inequality.\n"
                      "#   READING THE RAILS. Both limits are closures, so a cell parked ON one is"
                      " the BOUNDARY case -- a CONSTRAINED\n"
                      "#   value, not a measurement -- and each rail has TWO ends that mean"
                      " OPPOSITE things. Tell them apart with the p0\n"
                      "#   (= A) and p2 (= p) columns below, together with the per-cell"
                      " `AT LIMIT:` annotation, which uses the plain names:\n"
                      "#     p = 1  (NEW, this restriction; flagged when p is within"
                      " ParAtLimit's tolerance 1e-3*(hi-lo) of the rail,\n"
                      "#            so a handful of flagged cells sit just inside it): the"
                      " unconstrained fit wanted p <= 1. The delivered curve is a pure\n"
                      "#            exponential -- it does NOT satisfy requirement (2): its slope"
                      " at dR = 0 is the finite |A|/lambda (its\n"
                      "#            steepest point) and its inflection has migrated out of dR > 0"
                      " altogether (dR_infl -> 0; for p = 1\n"
                      "#            f'' is nowhere zero and the curve is concave on all of"
                      " dR > 0).\n"
                      "#     p = 8  (PRE-EXISTING upper limit, unchanged): the opposite pathology"
                      " -- the fit wants a step function; a symptom\n"
                      "#            of the same form inadequacy R26 records.\n"
                      "#     A = 0  (NEW, this restriction): the unconstrained fit wanted a"
                      " small-dR ENHANCEMENT. f is then flat at C,\n"
                      "#            i.e. the cell delivers NO correction.\n"
                      "#     A = -5 (PRE-EXISTING lower limit, unchanged): the opposite -- the fit"
                      " wanted an even deeper drop. Such a\n"
                      "#            cell can have f(0) < 0 and is then rejected by the fit_ok"
                      " `physical` screen.\n"
                      "#   NOT applied to Step 4, whose single-leg correction is physically an"
                      " ENHANCEMENT at small dR (A > 0;\n"
                      "#   mc_trigger_efficiency.md R4 / section 3.4).\n")
        : std::string();
    const std::string r_shape_note_polyu = (method == "polyu_fixedRp" && step == 3)
        ? std::string("# SHAPE RESTRICTION (user, 2026-09-08), Step-3 `polyu_fixedRp` ONLY. ONE"
                      " physics requirement, imposed as a fit LIMIT:\n"
                      "#   AT dR = 0 THE EFFICIENCY MAY NOT EXCEED THE PLATEAU. With"
                      " u = max(0, 1 - dR/Rp) and u(0) = 1, the fitted\n"
                      "#   quartic C + a2 u^2 + a3 u^3 + a4 u^4 has f(0) = C + (a2+a3+a4), so the"
                      " requirement is a2 + a3 + a4 <= 0 --\n"
                      "#   a LINEAR constraint on a COMBINATION, which MINUIT cannot express as a"
                      " limit. The fit is therefore written\n"
                      "#   with that combination AS parameter p0:\n"
                      "#       A = f(0) - C = a2 + a3 + a4 ,   f = C + u^2 [ A + a3(u-1) +"
                      " a4(u^2-1) ]\n"
                      "#   (C is the FREE fitted baseline in the `nocorr` family -- the `C=`"
                      " column below -- and is FIXED at 1 in the\n"
                      "#   plateau-corrected mode; see the `formula:` line above.) The function"
                      " FAMILY is unchanged and a3/a4 still ARE\n"
                      "#   the u^3/u^4 coefficients: only the leading coefficient is"
                      " re-expressed, so the p0 column now reads f(0)-C and\n"
                      "#   NOT a2. Recover a2 = A - a3 - a4 if you need it. Imposed as the"
                      " CLOSURE A <= 0 (limit [-50, 0]).\n"
                      "#   WHAT IS *NOT* CONSTRAINED: only the dR = 0 value. This polynomial may"
                      " still be non-monotonic and may still\n"
                      "#   rise above the plateau BETWEEN 0 and Rp -- that flexibility is the"
                      " reason this backup form exists next to\n"
                      "#   the monotone `expo`, which by A <= 0 cannot exceed C anywhere.\n"
                      "#   READING THE RAIL. The limit is a closure, so a cell parked ON it is the"
                      " BOUNDARY case -- a CONSTRAINED value,\n"
                      "#   not a measurement -- and its two ends mean OPPOSITE things (per-cell"
                      " `AT LIMIT:` annotation, plain name `A`):\n"
                      "#   ** THE FLAG IS NOT PROOF OF A RAIL HERE. ** ParAtLimit flags a"
                      " parameter within 1e-3*(hi-lo) of a limit, and\n"
                      "#   this range is [-50, 0], so the tolerance is 0.05 -- TEN TIMES the"
                      " `expo` A-tolerance (range [-5,0] -> 0.005)\n"
                      "#   and comparable to a typical fitted |A| of 0.1-0.8. Roughly HALF the"
                      " cells flagged `AT LIMIT: A` are therefore\n"
                      "#   ordinary fitted values sitting just inside the tolerance, not"
                      " constrained ones. To count the cells the restriction\n"
                      "#   ACTUALLY bound, read the p0 column and require |A| < 1e-4; do NOT"
                      " count the flags, and do NOT compare the flag\n"
                      "#   count with `expo`'s without correcting for the 10x tolerance"
                      " difference.\n"
                      "#     A = 0   (NEW, this restriction): the unconstrained fit wanted a"
                      " small-dR ENHANCEMENT. The delivered curve\n"
                      "#             touches the plateau at dR = 0 instead.\n"
                      "#     A = -50 (PRE-EXISTING lower limit, unchanged): the opposite -- the"
                      " fit wanted an even deeper drop. Such a\n"
                      "#             cell can have f(0) < 0 and is then rejected by the fit_ok"
                      " `physical` screen.\n"
                      "#   NOT applied to Step 4, whose single-leg correction is physically an"
                      " ENHANCEMENT at small dR (A > 0;\n"
                      "#   mc_trigger_efficiency.md R4 / section 3.4).\n")
        : std::string();
    const std::string r_shape_note = r_shape_note_expo + r_shape_note_polyu;
    const std::string r_etamerge_note = etamerge
        ? std::string("# PAIR-eta CELLS (") + std::to_string(neta_src) + " filled bins -> "
                      + std::to_string(Geta.n) + " fit cells, three sign-independent"
                        " |eta| bins):\n"
                        "#   " + DrGroupsDescribe(Geta, "eta_pair", "") + "\n"
                        "#   The merge is a PROJECTION of the source bins together"
                        " (num/denom/errA/errB summed before the ratio), i.e. numerically\n"
                        "#   identical to having filled a " + std::to_string(Geta.n)
                      + "-bin axis; CommonEffcyConfig::pair_eta_proj_ranges_coarse_incl_gap and"
                        " the filled\n"
                        "#   histograms are UNCHANGED, and the interior group boundaries were"
                        " LOOKED UP in the filled axis (a boundary that is not an\n"
                        "#   existing edge throws). Motivation: the filled pair-eta grid is"
                        " the cross-section's presentation binning, not a choice made\n"
                        "#   for eps_dR's statistics; the three regions triple the pairs per fit"
                        " while keeping the one physically motivated distinction\n"
                        "#   (the dR correlation barely depends on the SIGN of pair eta, but the"
                        " |eta|>2-vs-<2 split inside the endcap\n"
                        "#   is much bigger than any negative/positive asymmetry). The barrel"
                        " group is one contiguous source range; each\n"
                        "#   forward group FOLDS its negative- and positive-eta source bins"
                        " together.\n"
        : std::string();
    std::ofstream rep(mdir + "fit_report" + sign_ftag + ".txt");
    rep << "# " << S.quantity << " (Step " << step << ") "
        << (nocorr ? "RAW (no plateau correction)" : "plateau-normalized")
        << " fit, method = " << method << "\n"
        << "# sample=" << sample << "  WP=" << wp_text << "  series=" << series << "  "
        << cfg.sample_text << "\n"
        << "# formula: "
        << (M.formula.empty()
                ? (nocorr ? ((DrCorrIsOverlay(sample) && !DrCorrIsOverlayTest(sample))
                                 ? "linear interpolation of the measured points over the WHOLE fit range, flat at the LAST "
                                   "measured knot value above dR = 1 (HIJING overlay FULL, D10)"
                                 : "linear interpolation of the measured points, flat at the LAST "
                                   "measured knot value above Rp")
                          : "linear interpolation of the measured points, 1 above Rp")
                : M.formula) << "\n"
        << "# flat onset Rp = " << rp_eff << " ; fit range dR in [" << kFitLo << ","
        << kFitHi << "]\n"
        << r_etamerge_note
        << r_shape_note
        << (nocorr
            ? "# NO PLATEAU CORRECTION: nothing is divided by the plateau. The asymptote is the "
              "FREE parameter C, determined by the\n"
              "#   dR < 1 data alone -- the fit sees ONLY the zoom histogram (dR in [0,1], 20 "
              "bins); no bin of the plateau window\n"
              "#   is ever fitted, in this mode or the nominal one. The plateau column below is MEASURED AND REPORTED FOR "
              "INFORMATION ONLY -- it is NOT used, it\n"
              "#   normalizes nothing, and it disqualifies no cell: the |plateau-1| guard and the "
              "unmeasurable-plateau screen do NOT\n"
              "#   apply in this mode (a cell whose far-dR plateau cannot be measured is still "
              "perfectly fittable). A cell is skipped\n"
              "#   here only for too few points or a failed/unphysical fit, and fit_ok = (fit "
              "valid) AND (f > 0 over " + std::string(enh ? "[0, 1]" : "[0, Rp]") + ") (Rp as stated above).\n"
              "#   Source of the reported plateau: "
            : "# each cell's curve is divided by ITS OWN large-dR plateau (from ")
        << plateau_src << ", keys h_" << ptag << "_*"
        << (nocorr ? "\n" : ") before fitting\n")
        << "# measured from " << hist_path << " (" << S.h_prefix << "zoom_vs_pt_eta_*)\n\n"
        << std::left << std::setw(22) << "pT_pair" << std::setw(16) << "eta_pair"
        << std::setw(12) << "plateau" << std::setw(10) << "npts"
        << std::setw(14) << "p0" << std::setw(14) << "p1" << std::setw(14) << "p2"
        << std::setw(12) << "chi2/ndf" << std::setw(12) << "f(0)" << "\n";

    // Fit-quality bookkeeping. A PLAIN MEAN over all cells is useless for a TEST sample: the
    // 10k-event overlay has cells whose plateau is 0.04 or 16 (too few pairs in the plateau
    // window to
    // define one at all), and normalizing by such a plateau blows the curve up and drags the
    // mean to O(100). Report, in addition: the MEDIAN, the mean over cells whose plateau is
    // sane (|plateau-1| <= the guard tolerance), and the INCLUSIVE cell -- which is the only
    // statistically meaningful curve for a 10k-event sample anyway.
    std::vector<double> chi2_all, chi2_sane;
    int n_unusable = 0;   // EVERY cell persisted with fit_ok = 0, by whichever route: no
                          // measurable plateau / too few points to fit / fit failed / plateau
                          // outside the guard tolerance / correction not > 0 over [0, Rp]
    // F6 bookkeeping: which cells ended with a free parameter pinned on a fit limit.
    std::vector<std::string> atlimit_cells;
    std::map<std::string, int> atlimit_par_count;
    // D13 enhancement forms only: cells fitted as flat C (expo_enh with A = 0), and cells whose fitted
    // baseline C is SUSPECT (|C - 1| > 0.2 AND > 3 sigma) -- REPORTED, not screened: the cause is far-dR points
    // carried by 1-2 high-weight pairs (Kish N_eff ~ 1) with an unreliable conditional error (review 2026-11-14 #2);
    // a point-level N_eff rule is a USER decision (D13).
    std::vector<std::string> enh_flat_cells, enh_suspect_c;
    std::vector<std::string> lowdr_cap_cells;   // D27

    for (int iy = 1; iy <= npt; ++iy) {
        for (int iz = 1; iz <= neta; ++iz) {
            const double plateau     = hplat->GetBinContent(iy, iz);
            const double plateau_err = hplat->GetBinError(iy, iz);
            const int    pnb     = (int)hpnb->GetBinContent(iy, iz);
            const std::string nm = CellName("r", step, iy, iz);

            // ONE DECIMAL, as the canvases and the PNG file names already use. The coarse
            // pair-pT edges are logarithmic and NOT integers, so at "%.0f" several of them
            // collapsed onto neighbouring whole numbers and the human-readable report named
            // cells differently from the figures beside it -- two namings of one binning,
            // exactly the drift .claude/CLAUDE.md 'Binnings' exists to stop. The edge VALUES are
            // deliberately not repeated here: rule 1 forbids retyping them into a comment, and a
            // retyped list is precisely what goes stale when the axis moves (it did, 8 -> 9 GeV
            // on 2026-09-08). Label only; no fitted quantity depends on this string.
            const char* ptlab  = Form("[%.1f,%.1f)", hplat->GetXaxis()->GetBinLowEdge(iy),
                                      hplat->GetXaxis()->GetBinUpEdge(iy));
            const char* etalab = Form("[%.1f,%.1f)", hplat->GetYaxis()->GetBinLowEdge(iz),
                                      hplat->GetYaxis()->GetBinUpEdge(iz));
            // owned copy for the D13 bookkeeping below (Form's buffer is reused by later Form calls)
            const std::string cell_lab = std::string(ptlab) + " x " + etalab;
            // Plateau-reach threshold T and high-pT membership of THIS cell (DrReach; edges read off the fit-cell axes).
            const double cell_T = DrReach::Threshold(hplat->GetYaxis()->GetBinLowEdge(iz), hplat->GetYaxis()->GetBinUpEdge(iz));
            const bool cell_hipt = reach_on && DrReach::IsHighPtCell(hplat->GetXaxis()->GetBinLowEdge(iy));
            // upper end of this cell's fitted dR range: nominal [0, 1] (tiers [0, kHiPtFitHi]); Stage-3 study: the window rule
            const double cell_xhi = wrange.on ? wrange.XHi(hplat->GetXaxis()->GetBinLowEdge(iy))
                                              : (cell_hipt ? DrReach::kHiPtFitHi : kFitHi);

            // Do not even attempt a fit on an unmeasurable cell -- the same screen the guard
            // and the plot stage use. Fitting one wastes the fit and writes chi2/parameters
            // for a curve divided by a near-zero plateau.
            // "nocorr" DOES NOT DIVIDE, so this screen must not run there: the danger it guards
            // against (a near-zero divisor inflating the curve) does not exist, and a cell whose
            // far-dR plateau is unmeasurable is still perfectly fittable from its dR < 1 points.
            if (!nocorr && (pnb <= 0 || !DrCorrPlateauUsable(plateau, plateau_err))) {
                // n_unusable must count every cell PERSISTED with fit_ok = 0, not only the ones
                // that reach the end of the loop: it is the caption of the fit_ok map, and the
                // two early exits used to write the flag without counting it, so the report
                // under-stated its own map (same-sign expo said 25 for 32 zeroed cells).
                ++n_unusable;
                hstat->SetBinContent(iy, iz, 0.);
                rep << std::left << std::setw(22) << ptlab << std::setw(16) << etalab
                    << std::setw(12) << "--" << std::setw(10) << 0
                    << "  no plateau -> cell skipped\n";
                continue;
            }

            // measured curve: normalized to 1 at large dR (corr) or RAW (nocorr, where the
            // asymptote is the free parameter C instead of an external divisor)
            // points that carry information (a zero-denominator bin has error 0)
            TGraphErrors* g = nullptr;
            int k = 0;
            double knot_rel = 0.;
            if (enh) {
                // D13: fine 0.05 bins below the per-step threshold, COARSE above (dr_correction_coarse_dr.h:
                // summed num/denom/errA/errB(/covP/covQ) before the ratio). nocorr only -> no plateau scaling.
                g = DrCoarseCellGraph(h3n, h3d, h3a, h3b, h3p, h3q, G, Geta, iy, iz, step, kFitLo, kFitHi,
                                      CellName("g", step, iy, iz).c_str());
                k = g->GetN();
                for (int i = 0; i < k; ++i)
                    if (g->GetY()[i] > 0.) knot_rel += g->GetErrorY(i) / g->GetY()[i];
            } else {
            TH1D* r = DrGroupCellRatio(h3n, h3d, h3a, h3b, h3p, h3q, G, Geta, iy, iz, nm.c_str(), h3c, h3dq);
            if (!nocorr) r->Scale(1.0 / plateau);   // scales contents AND errors
            // D6 point gate: denominator N_eff < DrReach::kMinPointNeff -> excluded (kept in gexcl_* for the figure)
            TH1D* rneff = point_gate ? DrReach::CellDenNeff(h3d, G, Geta, iy, iz, (nm + "_neff").c_str()) : nullptr;
            auto* gx = new TGraphErrors();
            g = new TGraphErrors();
            for (int i = 1; i <= r->GetNbinsX(); ++i) {
                const double x = r->GetBinCenter(i);
                if (x < kFitLo || x > kFitHi) continue;
                const double y = r->GetBinContent(i), e = r->GetBinError(i);
                if (e <= 0.) continue;
                if (rneff && rneff->GetBinContent(i) < DrReach::kMinPointNeff) {
                    gx->SetPoint(gx->GetN(), x, y); gx->SetPointError(gx->GetN() - 1, 0., e);
                    ++n_points_gated;
                    continue;
                }
                g->SetPoint(k, x, y);
                g->SetPointError(k, 0., e);
                if (y > 0.) knot_rel += e / y;
                ++k;
            }
            delete r;
            delete rneff;
            if (point_gate) { gx->SetName(CellName("gexcl", step, iy, iz).c_str()); gx->Write(); }
            delete gx;
            }
            g->SetName(CellName("g", step, iy, iz).c_str());
            if (k > 0) knot_rel /= k;

            // High-pT expo cells: the C = 1 tiers have 3 free parameters, so 5 points suffice (ndf 2); the D6 gate leaves
            // only dR < ~0.3 populated there (the m < 10 GeV samples, rerun doc R5).
            const int min_points = (cell_hipt && method == "expo") ? 5 : M.nfree + 2;
            int k_in = k;   // points inside the fitted range (the Stage-3 window rule can cut the graph)
            if (wrange.on) { k_in = 0; for (int i = 0; i < g->GetN(); ++i) if (g->GetX()[i] <= cell_xhi + 1e-9) ++k_in; }
            if (k_in < min_points) {
                // Persisted with fit_ok = 0 -> counted (see the "no plateau" branch above).
                ++n_unusable;
                hstat->SetBinContent(iy, iz, 0.);
                rep << std::left << std::setw(22) << ptlab << std::setw(16) << etalab
                    << std::setw(12) << Form("%.4f", plateau) << std::setw(10) << k
                    << "  too few points -> no fit\n";
                delete g;
                continue;
            }

            // Starting value (and scale for the limits) of the FREE baseline C in "nocorr":
            // the mean of the measured points in the UPPER part of the FIT DOMAIN, dR in
            // [Rp, 1] -- the flattest part of the data the fit actually sees. It is a starting
            // value only; nothing outside dR < 1 is used, so the [2, 3.5] plateau still plays no
            // role. Falls back to the mean over all fitted points if no point sits above Rp.
            double C0 = 1.;
            if (nocorr) {
                double sum = 0.; int nc = 0;
                for (int i = 0; i < g->GetN(); ++i) {
                    double x, y;
                    g->GetPoint(i, x, y);
                    if (x >= S.flat_onset) { sum += y; ++nc; }
                }
                if (nc == 0)
                    for (int i = 0; i < g->GetN(); ++i) {
                        double x, y;
                        g->GetPoint(i, x, y);
                        sum += y; ++nc;
                    }
                C0 = (nc > 0 && sum > 0.) ? sum / nc : 1.;
            }
            // Generous but FINITE limits, scaled to the data: an unbounded baseline lets MINUIT
            // trade C against A without ever converging.
            const double C_lo = 0., C_hi = std::max(5.0 * C0, 2.0);

            if (M.formula.empty()) {
                // ---- interpolation: knots below Rp, then a hard 1 --------------------------
                // No free parameters and no chi2: it passes through every point, so it also
                // transmits every point's statistical fluctuation straight into the correction.
                // That transmitted noise is what `knot_rel_err` records.
                auto* gk = new TGraph();
                int kk = 0;
                bool first_knot = true;
                double last_knot = C0;    // nocorr fallback if no point sits below Rp
                // KNOT RANGE. pp / TEST samples: knots below Rp, flat beyond (the interp tier is a fallback there). HIJING
                // overlay FULL, nocorr: the interp tier is the NOMINAL Pb+Pb shape (pbpb_overlay_full_efficiencies.md D10:
                // raw f up to dR = 1, flat f(1) above) -> knots over the WHOLE fit range [kFitLo, kFitHi]; holding one
                // 0.05-wide bin from Rp = 0.3/0.5 on put a single noisy knot under every single-b pair at dR 0.3-0.8
                // (plot review 2026-11-13, issue 1).
                const double rp_knots = rp_eff;
                for (int i = 0; i < g->GetN(); ++i) {
                    double x, y;
                    g->GetPoint(i, x, y);
                    if (x >= rp_knots) continue;
                    // Pin dR = 0 to the first measured value: TGraph::Eval extrapolates
                    // LINEARLY below the first knot, which would invent a dR -> 0 trend the
                    // data does not contain (the first bin centre is 0.025).
                    if (first_knot) { gk->SetPoint(kk++, 0.0, y); first_knot = false; }
                    gk->SetPoint(kk++, x, y);
                    last_knot = y;
                }
                // Pin the flat branch out to the generous range end. corr: the value is 1 by
                // construction (that is what the plateau normalization bought). nocorr: there is
                // no external normalization to pin to, so it is pinned to the LAST MEASURED KNOT
                // -- the baseline the data itself supplies just below Rp.
                const double flat_val = nocorr ? last_knot : 1.0;
                for (double x : {S.flat_onset, 1.0, 2.0, 5.0, kTF1RangeHi})
                    if (x >= rp_knots) gk->SetPoint(kk++, x, flat_val);
                gk->SetName(CellName("gknots", step, iy, iz).c_str());
                gk->SetTitle(Form("linear-interpolation knots; #DeltaR; %s (%s)",
                                  S.quantity.c_str(),
                                  nocorr ? "no plateau correction" : "plateau-normalized"));
                gk->Write();
                // USABILITY. corr: the plateau screens (the curve is only meaningful relative
                // to a sane plateau). nocorr: no plateau is involved, so the only requirement is
                // that the interpolated correction is physical -- positive over [0, Rp].
                auto interp_physical = [&]() {
                    for (int t = 0; t <= 200; ++t)
                        if (gk->Eval(kFitLo + (rp_knots - kFitLo) * t / 200.0) <= 0.)
                            return false;
                    return true;
                };
                const bool interp_ok = nocorr
                    ? interp_physical()
                    : (DrCorrPlateauUsable(plateau, plateau_err)
                       && std::fabs(plateau - 1.0) <= kPlateauGuardTol);
                {
                    // An interpolation always "succeeds" numerically, but that says nothing about
                    // whether the CELL is usable. This branch used to write fit_ok = 1
                    // unconditionally, publishing 20 overlay cells (e.g. plateau 0.0078 +- 0.0051,
                    // a x128 inflation) that the guard listed as unmeasurable and the plot stage
                    // refused to draw. Same screen as the parametric branch.
                    if (!interp_ok) ++n_unusable;
                    hstat->SetBinContent(iy, iz, interp_ok ? 1. : 0.);
                    hchi ->SetBinContent(iy, iz, -1.);     // n/a for an interpolation
                    hknot->SetBinContent(iy, iz, knot_rel);
                    hf0  ->SetBinContent(iy, iz, gk->Eval(0.0));
                }
                rep << std::left << std::setw(22) << ptlab << std::setw(16) << etalab
                    << std::setw(12) << Form("%.4f", plateau) << std::setw(10) << k
                    << std::setw(14) << "--" << std::setw(14) << "--" << std::setw(14) << "--"
                    << std::setw(12) << "n/a"
                    << std::setw(12) << Form("%.4f", gk->Eval(0.0))
                    << (nocorr ? Form("  C(flat branch)=%.4f", flat_val) : "")
                    << "  mean rel. stat. err of knots = " << Form("%.4f", knot_rel) << "\n";
                g->Write();
                delete g;
                continue;
            }

            // ---- parametric fit ------------------------------------------------------------
            // the range is the FITTED range during the fit ("R" option): [0, 1] nominal, the cell's window x_hi in the Stage-3
            // study; it is reset to [0, kTF1RangeHi] before the TF1 is stored
            auto* f = new TF1(CellName("f", step, iy, iz).c_str(), M.formula.c_str(),
                              kFitLo, wrange.on ? cell_xhi + 1e-9 : kFitHi);
            double y0 = 0., x0 = 0.;
            g->GetPoint(0, x0, y0);
            // The amplitude is measured FROM THE BASELINE: 1 when the curve was normalized,
            // the fitted-baseline estimate C0 when it was not.
            const double A0 = y0 - (nocorr ? C0 : 1.0);
            // STEP 3 ONLY, for `expo` (2026-09-07) and `polyu_fixedRp` (2026-09-08). Step 4's
            // physics has the OPPOSITE sign (R4/section 3.4: the SINGLE-leg efficiency is
            // ENHANCED at small dR, A > 0), so restricting it would force the wrong shape on a
            // correction that is not the same object. One definition, so the two methods can
            // never drift apart on WHICH step is restricted.
            const bool restrict_shape = (step == 3);
            bool reach_done = false;      // expo fitted by the plateau-reach path (no generic refit below)
            DrReach::Fit reach_sel;
            if (method == "expo") {
                // ---- THE STEP-3 SHAPE RESTRICTION (user, 2026-09-07) ------------------------
                // f(dR) = C + A exp[-(dR/lambda)^p]   (C == 1 in the plateau-corrected mode).
                // Left free, this form can fit two shapes that are not physical for a CLOSE-BY
                // 2mu4 correction, and did so in cells the fit_ok screen still accepted: a curve
                // that DECREASES with dR, and a concave rise whose turning point sits below 0.
                // The user's two requirements map onto the parameters exactly:
                //   (1) "the small-dR plateau must lie BELOW the large-dR plateau" -- i.e. the dR
                //       correlation is an INEFFICIENCY at small dR, never an enhancement.
                //       f(0) = C + A and f(inf) = C, so this is A < 0. It also makes f monotone
                //       increasing (f' = -A (p/lambda)(dR/lambda)^(p-1) e^(-u) > 0), which
                //       removes the "decreasing with dR" failure at the same time. Like (2)
                //       below, the inequality is STRICT and the imposed limit is its CLOSURE
                //       A <= 0; a cell railed AT A = 0 is the boundary case -- f is flat at C,
                //       i.e. that cell delivers NO correction -- and is the cell whose
                //       unconstrained fit wanted a small-dR ENHANCEMENT. The PRE-EXISTING lower
                //       limit A = -5 is untouched and means the opposite (the fit wanted an even
                //       deeper drop; such a cell can have f(0) < 0 and is then rejected by the
                //       `physical` screen), so the two ends of the A rail must not be read alike.
                //   (2) "the turning point must be > 0", with "the slope at dR = 0 should be zero"
                //       tried first. FOR THIS FORM THE TWO ARE THE SAME CONDITION, so there is no
                //       weaker fallback to relax to: f'' = 0 at dR = lambda*((p-1)/p)^(1/p),
                //       which is real and positive iff p > 1; and f'(0) = 0 iff p > 1 as well
                //       (p = 1 gives the finite slope |A|/lambda, p < 1 gives an INFINITE slope
                //       at 0 and no positive inflection -- precisely the "concave rise, turning
                //       point < 0" failure). Both requirements are therefore the SINGLE condition
                //       p > 1 -- a STRICT inequality, which MINUIT cannot express. The limit below
                //       is its CLOSURE, p >= 1. Read the boundary honestly: a cell that comes out
                //       railed AT p = 1 is a pure exponential, whose slope at dR = 0 is the finite
                //       |A|/lambda (its steepest point) and whose inflection has migrated out of
                //       dR > 0 altogether (dR_infl -> 0 as p -> 1+; AT p = 1, f'' is nowhere zero
                //       and the curve is concave on all of dR > 0). It
                //       does NOT satisfy the requirement; it is the closest admissible approach to
                //       it, and it is the cell whose unconstrained fit wanted p < 1. Such cells are
                //       flagged `AT LIMIT: p` per cell and must be read as constrained, not
                //       measured. Tightening the limit to 1 + eps would only move the rail and
                //       change the delivered correction, so it is deliberately not done.
                // Imposed as PARAMETER LIMITS, not as a post-hoc fit_ok screen, because that is
                // what the user asked for and because a screened-out cell delivers NO correction
                // (it falls through to the backup method / the raw-bin placeholder) whereas a
                // constrained fit delivers the best fit that is physically admissible. A cell
                // that wanted the forbidden region rails on the limit and is flagged
                // "(at limit)" by ParAtLimit on the canvas and in the report.
                //
                // STEP 4 IS DELIBERATELY EXCLUDED. Its physics has the OPPOSITE sign: R4 / PP
                // section 3.4 measured the SINGLE-LEG efficiency to be ENHANCED at small dR
                // (eps(dR<0.12)/eps(dR>1) ~ 1.20 pp, 1.34 overlay), i.e. A > 0. Imposing A < 0
                // there would force the wrong shape on a correction that is not the same object.
                const double A_lim_hi = restrict_shape ?  0.0 : 20.0;
                const double p_lim_lo = restrict_shape ?  1.0 :  0.3;
                // The seed must live inside the limits, or MINUIT starts on/outside a boundary.
                // Unrestricted, the seed is byte-identical to what it always was.
                // Strictly inside is not enough: a seed within ParAtLimit's own tolerance of a
                // boundary (1e-3 x range = 0.005 for A) starts MINUIT effectively ON the limit,
                // the pathology this clamp exists to avoid. Keep a margin at BOTH ends.
                double A_seed = (A0 != 0. ? A0 : 0.2);
                if (restrict_shape && !(A_seed < -0.01)) A_seed = -0.2;   // also catches NaN
                if (restrict_shape && A_seed <= -4.9)    A_seed = -1.0;
                if (nocorr) {
                    f->SetParNames("A", "#lambda", "p", "C");
                    f->SetParameters(A_seed, 0.25, 1.5, C0);
                } else {
                    f->SetParNames("A", "#lambda", "p");
                    f->SetParameters(A_seed, 0.25, 1.5);
                }
                f->SetParLimits(0, -5.0, A_lim_hi);
                f->SetParLimits(1, 0.02, 3.0);
                f->SetParLimits(2, p_lim_lo, 8.0);
                if (nocorr) f->SetParLimits(3, C_lo, C_hi);
                if (reach_on) {
                    // ---- PLATEAU-REACH fit (§3a) and, above the region split, the H1/H2/H3 tiers (§3c) ----------
                    // The fit runs in (A, R, p, C) (DrReach::FitExpoReach, multi-seed, D5); the PERSISTED TF1 is this
                    // same TFormula expo in (A, lambda, p, C) with lambda = DrReach::Lambda(A, R, p), so every consumer
                    // reads it exactly as before. lambda carries no limits (it is derived); R, T, the fitted range and
                    // the tier are persisted in their own maps.
                    using namespace DrReach;
                    Fit sel; int tier = 0;
                    auto tier_txt = [](const Fit& r) {
                        if (!r.valid) return std::string("FAILED");
                        // (no nested Form: its buffer is shared)
                        const std::string ce = r.c_fixed ? std::string(" (fixed)") : std::string(Form(" +- %.3f", r.eC));
                        return std::string(Form("chi2 %.1f/%d p %.1e C %.3f", r.chi2, r.ndf, r.pval, r.C)) + ce
                             + std::string(Form(" A %.3f R %.3f", r.A, r.R))
                             + (r.r_at_hi ? " (at upper limit)" : r.r_at_lo ? " (at lower limit)" : "")
                             + std::string(Form(" p %.2f", r.p)) + (r.physical ? "" : " UNPHYSICAL")
                             + std::string(Form(" nbeyondR %d f0/ffirst %.2f", r.n_beyond_R, r.f0_over_first));
                    };
                    if (!cell_hipt) {
                        sel = FitExpoReach(g, cell_xhi + 1e-9, kRMin, cell_T, false, 1., C0, C_lo, C_hi, A_seed);
                    } else {
                        const Fit h1 = FitExpoReach(g, cell_xhi + 1e-9, kRMin, cell_T, false, 1., C0, C_lo, C_hi, A_seed);
                        const bool pinned = CPinned(h1);
                        const std::string s_xhi = Form("%.2f", cell_xhi);
                        const std::string s_T   = Form("%.2f", cell_T);
                        const std::string s_r3  = Form("%.2f,%.2f", kH3RLo, kH3RHi);
                        std::string line = cell_lab + "\n      H1 [0," + s_xhi + "] C free R<=" + s_T
                                         + ": " + tier_txt(h1) + (pinned ? "  C pinned" : "  C NOT pinned");
                        Fit h2, h3;
                        // user order: (1) [0,0.5] free C; (2) C not pinned OR the fit fails -> C = 1; (3) still difficult
                        // -> reach in [0.2,0.3] with the baseline "fitted C or 1" (free C if H1 pinned it, else 1)
                        if (pinned && TierGood(h1)) { sel = h1; tier = 1; }
                        else {
                            h2 = FitExpoReach(g, cell_xhi + 1e-9, kRMin, cell_T, true, 1., 1., C_lo, C_hi, A_seed);
                            line += "\n      H2 C=1 R<=" + s_T + ": " + tier_txt(h2);
                            if (TierGood(h2)) { sel = h2; tier = 2; }
                            else {
                                h3 = FitExpoReach(g, cell_xhi + 1e-9, kH3RLo, kH3RHi, !pinned, 1., pinned ? h1.C : 1., C_lo, C_hi, A_seed);
                                line += "\n      H3 R in [" + s_r3 + "] C "
                                        + (pinned ? "free" : "= 1") + ": " + tier_txt(h3);
                                if (ShapeSane(h3)) { sel = h3; tier = 3; }
                                else tier = -1;
                            }
                        }
                        line += "\n      -> " + (tier > 0 ? "H" + std::to_string(tier) : std::string("NO TIER (fit_ok = 0)"));
                        tier_lines.push_back(line);
                        // Every ATTEMPTED tier is persisted (TFormula expo) so the figure can show what each one gave.
                        int it = 0;
                        for (const Fit* t : std::initializer_list<const Fit*>{&h1, &h2, &h3}) {
                            ++it;
                            if (!t->valid) continue;
                            TF1 ft(Form("%s_H%d", CellName("f", step, iy, iz).c_str(), it), M.formula.c_str(), kFitLo, kTF1RangeHi);
                            ft.SetParNames("A", "#lambda", "p", "C");
                            ft.SetParameters(t->A, t->lam, t->p, t->C);
                            ft.SetChisquare(t->chi2); ft.SetNDF(t->ndf);
                            ft.Write();
                        }
                    }
                    // the stored function: parameters, errors, limits as the reach fit had them (lambda derived, free)
                    if (sel.valid) {
                        f->SetParameters(sel.A, sel.lam, sel.p, sel.C);
                        f->SetParLimits(0, -5.0, 0.0);
                        f->ReleaseParameter(1);
                        f->SetParLimits(2, 1.0, 8.0);
                        if (sel.c_fixed) f->FixParameter(3, sel.C); else f->SetParLimits(3, C_lo, C_hi);
                        f->SetParameters(sel.A, sel.lam, sel.p, sel.C);
                        f->SetParError(0, sel.eA); f->SetParError(1, sel.elam); f->SetParError(2, sel.ep);
                        f->SetParError(3, sel.c_fixed ? 0. : sel.eC);
                        f->SetChisquare(sel.chi2); f->SetNDF(sel.ndf);
                    }
                    reach_done = true; reach_sel = sel;
                    if (hreachR) {
                        hreachR->SetBinContent(iy, iz, sel.valid ? sel.R : -1.);
                        hreachR->SetBinError  (iy, iz, sel.valid ? sel.eR : 0.);
                        hreachT->SetBinContent(iy, iz, (tier == 3) ? kH3RHi : cell_T);
                        hfithi ->SetBinContent(iy, iz, cell_xhi);
                        htier  ->SetBinContent(iy, iz, tier);
                    }
                }
            } else if (method == "polyu_fixedRp") {
                // ---- THE STEP-3 SHAPE RESTRICTION FOR THE POLYNOMIAL (user, 2026-09-08) -----
                // "At dR = 0 the efficiency cannot exceed the plateau." u(0) = 1, so
                // f(0) = C + (a2 + a3 + a4) and the requirement is a2 + a3 + a4 <= 0 -- a LINEAR
                // constraint on a COMBINATION of three parameters, which MINUIT cannot express
                // as a limit. It is imposed by carrying that combination AS parameter [0]:
                //     A = f(0) - C = a2 + a3 + a4  ,  a2 = A - a3 - a4
                //     f = C + u^2 [ A + a3(u-1) + a4(u^2-1) ]   (MakeMethodCfg)
                // The function FAMILY is identical to the old quartic and a3/a4 keep their exact
                // meaning; only the leading coefficient is re-expressed, so nothing about the
                // fit's flexibility changes -- only which of its directions can be bounded.
                // Then the requirement is the single limit A <= 0.
                //
                // ONLY the dR = 0 value is constrained. The user asked for that and nothing
                // else: this polynomial may still be non-monotonic and may still rise above the
                // plateau BETWEEN 0 and Rp. That is deliberate -- flexibility for a
                // non-monotonic small-dR shape is the whole reason this backup form exists next
                // to the monotone `expo` (which, by A <= 0, cannot exceed C anywhere).
                //
                // READING THE RAIL. `A <= 0` is the CLOSURE of the strict inequality, so a cell
                // that comes out AT A = 0 is the boundary case, not a curve satisfying the
                // requirement: it is the cell whose unconstrained fit wanted a small-dR
                // ENHANCEMENT, and its delivered curve simply touches the plateau at dR = 0.
                // Such cells are flagged `AT LIMIT: A` per cell and in the report, exactly as
                // `expo`'s are, and must be read as constrained rather than measured. The
                // PRE-EXISTING lower limit A = -50 is untouched and means the opposite (the fit
                // wanted an even deeper drop; such a cell can have f(0) < 0 and is then rejected
                // by the `physical` screen below), so the two ends of the rail must not be read
                // alike.
                //
                // Imposed as a PARAMETER LIMIT, not as a post-hoc fit_ok screen, for the reason
                // recorded at `expo`: a screened-out cell delivers NO correction (it falls
                // through to the next tier of the delivered cascade), whereas a constrained fit
                // delivers the best physically admissible fit.
                const double A_lim_hi = restrict_shape ? 0.0 : 50.0;
                // The seed must live inside the limits with a margin: a seed within ParAtLimit's
                // own tolerance (1e-3 x range = 0.05 here) of a boundary starts MINUIT
                // effectively ON the limit, the pathology the flag exists to expose. Keep a
                // margin at BOTH ends. Unrestricted, the seed is byte-identical to what it was.
                double A_seed = (A0 != 0. ? A0 : 0.2);
                if (restrict_shape && !(A_seed < -0.2)) A_seed = -0.2;   // also catches NaN
                if (restrict_shape && A_seed <= -49.5)  A_seed = -1.0;
                // Plateau-reach constraint (D2): R_p = T(cell) -- the quartic reaches C with zero slope at R_p.
                const double rp_cell = reach_on ? cell_T : S.flat_onset;
                if (nocorr) {
                    f->SetParNames("A", "a_{3}", "a_{4}", "R_{p}", "C");
                    f->SetParameters(A_seed, 0.0, 0.0, rp_cell, C0);
                } else {
                    f->SetParNames("A", "a_{3}", "a_{4}", "R_{p}");
                    f->SetParameters(A_seed, 0.0, 0.0, rp_cell);
                }
                f->SetParLimits(0, -50.0, A_lim_hi);
                f->SetParLimits(1, -100.0, 100.0);
                f->SetParLimits(2, -100.0, 100.0);
                f->FixParameter(3, rp_cell);
                if (nocorr) f->SetParLimits(4, C_lo, C_hi);
            } else if (enh) {
                // ---- D13 Pb+Pb ENHANCEMENT forms: the constraint FLIPPED to A >= 0 ------------------
                // A = f(0) - C >= 0 (small-dR ENHANCEMENT, never an inefficiency). A cell railed AT
                // A = 0 is the boundary case: flat at C, no correction (high pair pT, where the
                // enhancement disappears). expo_enh: p >= 1 (f'(0) = 0 for p > 1, as the pp Step-3
                // restriction) and R_e <= R_max (excess < 1 % of A beyond R_max). Several starting
                // points (MINUIT finds the A = 0 boundary minimum from some seeds; prototype 2026-11-14),
                // the lowest-chi2 VALID one seeds the final fit below.
                const double rmax = EnhRmax(step, plateau_mode, iy, iz, ctr_bin);
                const double A_seed = std::max(0.05, std::min(A0, 4.0));
                std::vector<std::vector<double>> seeds;
                if (method == "expo_enh") {
                    f->SetParNames("A", "R_{e}", "p", "C");
                    f->SetParLimits(0, 0.0, 5.0);
                    f->SetParLimits(1, 0.05, rmax);
                    f->SetParLimits(2, 1.0, 8.0);
                    f->SetParLimits(3, C_lo, C_hi);
                    for (double re : {0.4 * rmax, 0.67 * rmax, 0.9 * rmax})
                        for (double pp : {1.5, 3.0, 6.0}) seeds.push_back({A_seed, re, pp, C0});
                } else {
                    const double rp = kEnhRp05;   // polyu_enh_rp05 (the only polynomial enhancement form, D15)
                    f->SetParNames("A", "a_{3}", "a_{4}", "R_{p}", "C");
                    f->SetParLimits(0, 0.0, 50.0);
                    f->SetParLimits(1, -100.0, 100.0);
                    f->SetParLimits(2, -100.0, 100.0);
                    f->FixParameter(3, rp);
                    f->SetParLimits(4, C_lo, C_hi);
                    for (const auto& a34 : std::vector<std::pair<double,double>>{{0., 0.}, {1., 0.}, {-1., 1.}})
                        seeds.push_back({A_seed, a34.first, a34.second, rp, C0});
                }
                double best = -1.;
                std::vector<double> bestp = seeds.front();
                for (const auto& sd : seeds) {
                    f->SetParameters(sd.data());
                    TFitResultPtr fs = g->Fit(f, "QRNS");
                    if (fs.Get() == nullptr || !fs->IsValid()) continue;
                    if (best < 0. || fs->Chi2() < best) {
                        best = fs->Chi2();
                        bestp.assign(f->GetParameters(), f->GetParameters() + f->GetNpar());
                    }
                }
                f->SetParameters(bestp.data());
                // expo_enh at A = 0 (no enhancement, e.g. high pair pT): R_e and p are UNDETERMINED there,
                // MINUIT reports an invalid fit / a meaningless C error (review 2026-11-14 #1). Fix A = 0 and
                // R_e, p at nominal values (they do not enter f when A = 0) -> a one-parameter constant fit of C.
                if (method == "expo_enh" && bestp[0] < 1e-4) {
                    f->FixParameter(0, 0.0);
                    f->FixParameter(1, 0.67 * rmax);
                    f->FixParameter(2, 3.0);
                    f->SetParameter(3, bestp[3]);
                    enh_flat_cells.push_back(cell_lab);
                }
            } else {
                if (nocorr) {
                    f->SetParNames("A", "n", "R_{p}", "C");
                    f->SetParameters(A0 != 0. ? A0 : 0.2, 2.0, S.flat_onset, C0);
                } else {
                    f->SetParNames("A", "n", "R_{p}");
                    f->SetParameters(A0 != 0. ? A0 : 0.2, 2.0, S.flat_onset);
                }
                f->SetParLimits(0, -5.0, 20.0);
                f->SetParLimits(1, 0.2, 20.0);
                if (M.float_rp) f->SetParLimits(2, 0.6 * S.flat_onset, 1.6 * S.flat_onset);
                else            f->FixParameter(2, S.flat_onset);
                if (nocorr) f->SetParLimits(3, C_lo, C_hi);
            }

            TFitResultPtr fr;
            if (!reach_done) fr = g->Fit(f, "QRNS");
            // expo_enh: the FINAL fit can also rail A at 0 (or fail there) although the chosen seed had A > 0
            // (review 2026-11-14 it.2 #1) -> same flat-C treatment as above: A = 0, R_e and p fixed, refit C only.
            if (method == "expo_enh") {
                double alo = 0., ahi = 0.;
                f->GetParLimits(0, alo, ahi);
                const bool a_fixed = !(alo < ahi);
                const bool final_ok = (fr.Get() != nullptr) && fr->IsValid();
                // LOWER limit only: an invalid fit railed at the UPPER limit is a large enhancement, not "no enhancement"
                if (!a_fixed && (f->GetParameter(0) < 1e-4 || (!final_ok && f->GetParameter(0) - alo < 1e-4))) {
                    const double rmax_c = EnhRmax(step, plateau_mode, iy, iz, ctr_bin);
                    const double c_keep = f->GetParameter(3);
                    f->FixParameter(0, 0.0);
                    f->FixParameter(1, 0.67 * rmax_c);
                    f->FixParameter(2, 3.0);
                    f->SetParameter(3, c_keep);
                    enh_flat_cells.push_back(cell_lab);
                    fr = g->Fit(f, "QRNS");
                }
            }
            const bool ok = reach_done ? (reach_sel.valid && reach_sel.ndf > 0)
                                       : ((fr.Get() != nullptr) && fr->IsValid() && fr->Ndf() > 0);
            const double chi2ndf = !ok ? -1. : reach_done ? reach_sel.chi2 / reach_sel.ndf : fr->Chi2() / fr->Ndf();
            if (hfithi && !hreachR) hfithi->SetBinContent(iy, iz, cell_xhi);   // polyu in the Stage-3 window study

            // D27 (user 2026-12-03): an enhancement fit may NOT rise below the cell's first fitted point x1 (no data there).
            // Capped cells get the stored formula min(f(dR), f(x1)) for dR < x1 -- same parameters, so chi2 / GoF / C / fit_ok
            // (all on points at dR >= x1) are unchanged and every consumer that Evals the TF1 applies the cap.
            if (enh && g->GetN() > 0) {
                const double x1 = TMath::MinElement(g->GetN(), g->GetX());
                if (TF1* fc = CapBelowFirstPoint(f, M.formula, x1)) {
                    { hcap->SetBinContent(iy, iz, x1); lowdr_cap_cells.push_back(cell_lab + Form(
                        " : x1 = %.4f, f(x1) = %.4f, uncapped f(0) = %.4f", x1, f->Eval(x1), f->Eval(0.))); }
                    delete f;
                    f = fc;
                }
            }

            // Store with a GENEROUS range: a TFormula TF1 evaluates its formula everywhere, but
            // a wide range keeps Draw()/Integral() honest too. The CONSUMER still clamps.
            f->SetRange(kFitLo, kTF1RangeHi);
            f->Write();
            g->Write();

            // USABILITY, not just "the fitter returned": a cell is usable only if the fit
            // converged AND its plateau is inside the guard tolerance AND the resulting
            // correction is physical (a trigger-probability correction can never be <= 0) over
            // the whole fitted range. Without the last two conditions the overlay persisted
            // cells with f(0) = -1.005 / -0.559 carrying fit_ok = 1, i.e. a NEGATIVE trigger
            // correction advertised as good -- the class of trap pp_trig_eff_highpt_jump.md
            // records. Consumers must require h_stepN_fit_ok == 1.
            bool physical = true;
            for (int k = 0; k <= 200; ++k) {
                const double x = kFitLo + ((enh ? kFitHi : S.flat_onset) - kFitLo) * k / 200.0;
                if (f->Eval(x) <= 0.) { physical = false; break; }
            }
            // fit_ok is the flag CONSUMERS gate on, so it must apply the SAME screen as the
            // guard and the plot stage. It previously tested only |plateau-1|, never the plateau
            // ERROR, so a cell like 1.0879 +- 1.0879 (a single dR bin, 100% relative error) was
            // published as fit_ok = 1 while the guard called it unmeasurable and the plot drew
            // "no fit" -- the artefact the analysis consumes disagreed with both.
            // In "nocorr" the two plateau conditions are DROPPED, and deliberately so: nothing
            // is normalized by the plateau there, so it cannot make a fit unusable. What remains
            // is the part that is about the fit itself -- it converged, and the correction is
            // positive over [0, Rp].
            const bool usable = ok && physical
                             && (nocorr || (DrCorrPlateauUsable(plateau, plateau_err)
                                            && std::fabs(plateau - 1.0) <= kPlateauGuardTol));
            if (!usable) ++n_unusable;
            {
                hstat->SetBinContent(iy, iz, usable ? 1. : 0.);
                hchi ->SetBinContent(iy, iz, chi2ndf);
                for (int ip = 0; ip < M.npar && ip < (int)hpar.size(); ++ip) {
                    hpar[ip]->SetBinContent(iy, iz, f->GetParameter(ip));
                    hpar[ip]->SetBinError  (iy, iz, f->GetParError(ip));
                }
                hf0  ->SetBinContent(iy, iz, f->Eval(0.0));
                hknot->SetBinContent(iy, iz, knot_rel);
            }
            if (ok) {
                {
                    chi2_all.push_back(chi2ndf);
                    // The "sane plateau" subset exists because a curve divided by a bad plateau
                    // has an inflated chi2. Nothing is divided in "nocorr", so the subset has no
                    // meaning there and is left empty (the report says so).
                    if (!nocorr && std::fabs(plateau - 1.0) <= kPlateauFlagTol)
                        chi2_sane.push_back(chi2ndf);
                }
            }

            // F6: a parameter pinned on its limit is reported as such, here and on the canvas.
            std::string atlim;
            for (int ip = 0; ip < M.npar; ++ip) {
                if (!ParAtLimit(f, ip)) continue;
                const std::string pn = ParPlainName(f->GetParName(ip));
                atlim += (atlim.empty() ? "" : ",") + pn;
                ++atlimit_par_count[pn];
            }
            if (!atlim.empty())
                atlimit_cells.push_back(std::string(ptlab) + " x " + etalab + " : " + atlim);
            if (enh && ok) {
                const int ic = M.npar - 1;   // C is the last parameter of every enhancement form
                const double cv = f->GetParameter(ic), ce = f->GetParError(ic);
                if (std::fabs(cv - 1.0) > 0.2 && (ce <= 0. || std::fabs(cv - 1.0) > 3.0 * ce))
                    enh_suspect_c.push_back(cell_lab + Form(" : C = %.3f +- %.3f", cv, ce));
            }

            rep << std::left << std::setw(22) << ptlab << std::setw(16) << etalab
                << std::setw(12) << Form("%.4f", plateau) << std::setw(10) << k;
            for (int ip = 0; ip < 3; ++ip)
                rep << std::setw(14) << (ip < M.npar ? Form("%.4f", f->GetParameter(ip)) : "--");
            rep << std::setw(12) << (ok ? Form("%.3f", chi2ndf) : "FAILED")
                << std::setw(12) << Form("%.4f", f->Eval(0.0))
                ;
            for (int ip = 3; ip < M.npar; ++ip)
                rep << (nocorr && ip == M.npar - 1
                            ? Form("  C=%.4f+-%.4f", f->GetParameter(ip), f->GetParError(ip))
                            : Form("  p%d=%.4f", ip, f->GetParameter(ip)));
            rep << (atlim.empty() ? "" : "  AT LIMIT: " + atlim) << "\n";
            delete f;
            delete g;
        }
    }

    // plateau maps travel WITH the fits, so a consumer of the fit file needs nothing else
    hplat->SetName(("h_" + tag + "_plateau").c_str());
    hplat->Write();
    hpnb ->SetName(("h_" + tag + "_plateau_nbins").c_str());
    hpnb ->Write();
    hchi->Write();
    for (TH2D* h : hpar) h->Write();
    hf0->Write(); hstat->Write(); hknot->Write();
    if (enh) hcap->Write();
    if (hreachR) { hreachR->Write(); hreachT->Write(); htier->Write(); }
    if (hfithi) hfithi->Write();
    TNamed("ratio_error_model", exp_err ? "expected: Var(N) = Rp*errC - Rp^2*errD, Rp = min(R,1), over ALL pairs of the bin (D16)"
                                        : "fired: Var(N) = errA - R*errB over the fired pairs (round 7)").Write();
    if (wrange.on) TNamed("fit_range_rule", (wrange.token + " : x_hi = clamp(q + c | q * c, 0.5, 1), q = data signal-region one-sided "
                          "2.5 sigma DeltaR quantile (h_q_os_pt of " + std::string(DrReach::SignalRegionDrQuantileFile()) + ")").c_str()).Write();
    // The plateau-mode stamp: the TOKEN itself, then what it does on each axis. Built from the
    // predicates, so a new mode cannot acquire a stamp that describes a different one.
    const std::string mode_prov = plateau_mode + " ("
        + (nocorr ? "raw eps, free baseline C -- the plateau is NOT applied"
                  : "each cell divided by its own large-dR plateau")
        + (etamerge ? "; pair-eta merged into three sign-independent |eta| bins" : "") + ")";
    // The shape restriction belongs in the ROOT file too, not only in the text report: the ROOT
    // file is what dr_correction_apply.h / DrCorrectionCrossxEvaluator.h actually consume, so a
    // consumer must be able to see, from the artefact alone, that A and p were CONSTRAINED.
    // (the method-specific part is copied into a std::string first: never nest Form() calls)
    const std::string enh_desc = !enh ? std::string()
        : method == "expo_enh"
            ? std::string(Form("p in [1,8], R_e in [0.05,R_max], R_max=%.2f (excess < 1%% of A beyond R_e)", kEnhRmax))
            : std::string(Form("R_p FIXED = %.2f (EXPLORATORY: dip allowed), R_max=n/a", kEnhRp05));
    const std::string shape_prov = enh
        ? std::string("; SHAPE (D13 Pb+Pb enhancement, Steps 3+4): A = f(0)-C >= 0 (closure: a value ON A = 0 is"
                      " the no-enhancement boundary; expo_enh then fits C only); ") + enh_desc
          + std::string(Form("; dR points: fine below %.2f, coarse edges above (dr_correction_coarse_dr.h);"
                             " per-cell R_max overrides: %d", DrCoarseFarEdges(step).front(), (int)kEnhRmaxOverride.size()))
          + std::string("; D27 (user 2026-12-03): NO RISE below the first fitted point x1 -- a cell whose fit rises on [0, x1)"
                        " stores min(f(dR), f(x1)) for dR < x1 (fit, chi2, C unchanged; x1 per cell in h_stepN_lowdr_cap_x1)")
        : (step != 3) ? std::string()
        : (method == "expo")
        ? std::string("; SHAPE RESTRICTION (Step-3 expo only): A in [-5,0] (small-dR plateau below"
                      " the large-dR one) and p in [1,8] (turning point at dR>0 / f'(0)=0);"
                      " both limits are CLOSURES -- a value ON one is a constraint, not a"
                      " measurement (the fit report lists every such cell)")
        : (method == "polyu_fixedRp")
        ? std::string("; SHAPE RESTRICTION (Step-3 polyu_fixedRp only): p0 IS A = f(0)-C ="
                      " a2+a3+a4 (NOT a2 -- the quartic is written as C+u^2[A+a3(u-1)+a4(u^2-1)]"
                      " so that the user's dR=0 requirement is a limit on one parameter),"
                      " restricted to A in [-50,0] so the efficiency at dR=0 cannot exceed the"
                      " plateau; the limit is a CLOSURE -- a value ON it is a constraint, not a"
                      " measurement (the fit report lists every such cell). Only f(0) is"
                      " constrained: the polynomial may still exceed C between 0 and Rp")
        : std::string();
    TNamed("provenance",
           Form("sample=%s (%s); WP=%s; series=%s; plateau mode=%s; pair-pT cells=%d (filled bins"
                " %d); pair-eta cells=%d (filled bins %d); step=%d (%s); method=%s; "
                "formula=%s%s; Rp=%.2f; "
                "fit range dR=[%.2f,%.2f]; stored TF1 range=[0,%.1f]; plateau source=%s (keys "
                "h_%s_*); histograms=%s (%szoom_vs_pt_eta_*); guard=%s; "
                "producer=fit_dr_corrections.cxx",
                sample.c_str(), cfg.is_full_sample ? "FULL" : "TEST", wp_text.c_str(),
                series.c_str(),
                mode_prov.c_str(),
                G.n, npt_src, Geta.n, neta_src,
                step,
                S.quantity.c_str(), method.c_str(),
                M.formula.empty() ? "linear interpolation (TGraph knots)" : M.formula.c_str(),
                shape_prov.c_str(),
                rp_eff, kFitLo, kFitHi, kTF1RangeHi, plateau_src.c_str(), ptag.c_str(),
                hist_path.c_str(), S.h_prefix.c_str(),
                violations.empty() ? "PASS" : "reported, not enforced"))
        .Write();
    if (point_gate)
        TNamed("point_gate", Form("D6 (user 2026-12-03): dR points with denominator Kish N_eff < %.1f EXCLUDED from the fit / knots "
                                  "(stored as gexcl_* per cell); %d points excluded in this file", DrReach::kMinPointNeff,
                                  n_points_gated)).Write();
    if (reach_on)
        TNamed("reach_constraint",
               Form("PLATEAU-REACH CONSTRAINT (pp24_dr_fit_plateau_reach_highpt.md): %s; T = %.2f for |eta^pair| >= %.2f cells, "
                    "%.2f otherwise; slope tolerance %.0e. HIGH-pT TIERS (expo, pair-pT low edge >= %.2f GeV): fit dR in [0,%.2f]; "
                    "H1 C free R<=T (accepted if C pinned: sigma_C<=%.2f, |C-1|<=%.2f, and p>=%.0e), H2 C=1 R<=T (p>=%.0e), "
                    "H3 R in [%.2f,%.2f] (C free if H1 pinned it, else C=1; last resort). Maps h_%s_{reach_R,reach_T,fit_hi,hipt_tier}.",
                    method == "expo" ? "expo fitted in (A, R, p, C), R = reach radius (slope <= tol beyond), R <= T; stored TF1 in (A, lambda, p, C)"
                                     : "polyu R_p = T (reaches C with zero slope at R_p)",
                    DrReach::kTForward, DrEtaAbsMergeInteriorBoundaries().back(), DrReach::kTOther, DrReach::kSlopeTol,
                    DrReach::RegionSplit(), DrReach::kHiPtFitHi, DrReach::kPinnedMaxErrC, DrReach::kPinnedMaxDevC,
                    DrReach::kTierMinP, DrReach::kTierMinP, DrReach::kH3RLo, DrReach::kH3RHi, tag.c_str())).Write();
    MCTrigEffBinning::WriteStamp(fout);
    // the mu4 eps form the Step-3/4 numerator was inverse-weighted with travels with the fit, so
    // a consumer can refuse a dR correction derived with another eps (Mu4EffLowPtStitch.h)
    Mu4Stitch::CopyForm(fh, fout);
    Mu4FineQEta::WriteExclusion(fout, Mu4FineQEta::ReadExclusion(fh));   // the forward MC exclusion (D28) travels too
    fout->Close();
    fh->Close();

    auto stats = [](std::vector<double> v) {
        if (v.empty()) return std::string("n/a");
        std::sort(v.begin(), v.end());
        double s = 0.;
        for (double x : v) s += x;
        const double med = (v.size() % 2) ? v[v.size() / 2]
                                          : 0.5 * (v[v.size() / 2 - 1] + v[v.size() / 2]);
        return std::string(Form("mean %.3f, median %.3f  (n=%zu)", s / v.size(), med, v.size()));
    };
    const std::string line_all  = stats(chi2_all);
    const std::string line_sane = stats(chi2_sane);
    rep << "\n# chi2/ndf over all converged cells:            " << line_all << "\n"
        << (nocorr
            ? Form("# cells marked UNUSABLE (h_stepN_fit_ok = 0: too few points to fit, fit"
                   " failed, or the correction is not > 0 over [0, Rp] -- the plateau screens do"
                   " NOT apply in this mode): %d  -- consumers MUST require fit_ok == 1\n",
                   n_unusable)
            : Form("# cells marked UNUSABLE (h_stepN_fit_ok = 0: no measurable plateau, too few"
                   " points to fit, fit failed, |plateau-1| > %g, or the correction is not > 0"
                   " over [0, Rp]): %d  -- consumers MUST require fit_ok == 1\n",
                   kPlateauGuardTol, n_unusable))
        << (nocorr
            ? std::string("# chi2/ndf over cells with a near-unity plateau: n/a -- no curve is"
                          " divided by the plateau in this mode, so that subset carries no"
                          " information here.\n")
            : std::string("# chi2/ndf over cells with |plateau-1| <= ")
              + Form("%g", kPlateauFlagTol) + ": " + line_sane + "\n"
              + "# (cells whose plateau is far from 1 have too few pairs inside the plateau window"
              + Form(" dR in [%g,%g] to define one;", MCTrigEffPlateau::kLo, MCTrigEffPlateau::kHi)
              + " normalizing by such a plateau inflates chi2 without saying anything about the"
                " fit function.)\n")
        // kept for backwards compatibility with the driver's summary parser
        << "# parameters pinned ON a fit limit (MINUIT parks the value on the boundary and still"
           " returns an error that spans it -- such a value is a constraint, not a measurement;"
           " marked '(at limit)' on the canvas): " << atlimit_cells.size() << " cell(s)\n";
    for (const auto& kv : atlimit_par_count)
        rep << "#   " << kv.first << ": " << kv.second << " cell(s)\n";
    for (const auto& c : atlimit_cells) rep << "#     " << c << "\n";
    if (enh) {
        rep << "# D13: cells fitted as FLAT C (expo_enh, A = 0 -> R_e, p fixed, C only): " << enh_flat_cells.size() << "\n";
        for (const auto& c : enh_flat_cells) rep << "#     " << c << "\n";
        rep << "# D13: cells with a SUSPECT baseline (|C-1| > 0.2 and > 3 sigma; reported, NOT screened -- far-dR points"
               " carried by 1-2 high-weight pairs): " << enh_suspect_c.size() << "\n";
        for (const auto& c : enh_suspect_c) rep << "#     " << c << "\n";
        rep << "# D27: cells capped below the first fitted point (f~ = min(f, f(x1)) for dR < x1; fit unchanged): "
            << lowdr_cap_cells.size() << "\n";
        for (const auto& c : lowdr_cap_cells) rep << "#     " << c << "\n";
        rep << "# D13: per-cell R_max overrides in effect: " << kEnhRmaxOverride.size() << "\n";
    }
    if (point_gate)
        rep << "# D6 POINT GATE: dR points with denominator N_eff < " << DrReach::kMinPointNeff
            << " excluded from the fit / knots: " << n_points_gated << " points (all cells)\n";
    if (reach_on) {
        rep << "# PLATEAU-REACH CONSTRAINT (pp24_dr_fit_plateau_reach_highpt.md): "
            << (method == "expo" ? "expo reach radius R <= T(cell)" : "polyu R_p = T(cell)")
            << ", T = " << DrReach::kTForward << " (|eta^pair| >= " << DrEtaAbsMergeInteriorBoundaries().back() << ") / "
            << DrReach::kTOther << " (other cells), slope tolerance " << DrReach::kSlopeTol << "\n";
        if (method == "expo") {
            rep << "# HIGH-pT TIERS (pair pT >= " << DrReach::RegionSplit() << " GeV), " << tier_lines.size() << " cells:\n";
            for (const auto& l : tier_lines) rep << "#   " << l << "\n";
        }
    }
    rep << "# mean chi2/ndf over " << chi2_all.size() << " converged cells = "
        << (chi2_all.empty() ? "n/a"
                             : Form("%.3f", std::accumulate(chi2_all.begin(), chi2_all.end(), 0.)
                                            / chi2_all.size()))
        << "\n";
    rep.close();

    std::cout << "  chi2/ndf all cells: " << line_all << "\n"
              << "  chi2/ndf sane-plateau cells: " << line_sane << "\n"
              << "  wrote " << out_path << "\n"
              << "  wrote " << mdir << "fit_report" << sign_ftag << ".txt\n";
}

// Convenience: every method for one (sample, WP, step, sign).
void fit_dr_corrections_all(const std::string& sample = "pp_full", bool use_tight_wp = true,
                            int step = 3, const std::string& sign = "os",
                            const std::string& plateau_mode = "nocorr", int overlay_year = 24, int ctr_bin = 0)
{
    for (const std::string& m : {"powerlaw_fixedRp", "powerlaw_floatRp", "expo",
                                 "polyu_fixedRp", "interp"})
        fit_dr_corrections(sample, use_tight_wp, step, m, sign, plateau_mode, overlay_year, ctr_bin);
}
