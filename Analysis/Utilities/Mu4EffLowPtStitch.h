#ifndef MU4_EFF_LOW_PT_STITCH_H
#define MU4_EFF_LOW_PT_STITCH_H

#include <cmath>
#include <stdexcept>
#include <string>

#include <TDirectory.h>
#include <TGraph.h>
#include <TNamed.h>
#include <TString.h>
#include <TSystem.h>

#include "../MuonObjectsParamsAndHelpers/ParamsSet.h"
#include "Mu4FineQEta.h"

// =================================================================================================
// The pp24 single-muon mu4 efficiency AS APPLIED: measured points below 6 GeV, fitted turn-on above
// (docs/tracking/mu4_low_pt_interp_dr_fine_pt.md Physics Procedure §2; user 2026-10-31).
//
//     eps(pT) = I(pT)                       pT < 6 GeV
//             = (1-w) I(pT) + w F(pT)       6 <= pT < 8 GeV,   w = ln(pT/6) / ln(8/6)
//             = F(pT)                       pT >= 8 GeV
//
//   F = the fitted TF1, evaluated by the CALLER with its own existing convention (clamp or not);
//   I = linear interpolation in pT between the points of THE graph that TF1 was fitted to,
//       constant beyond the first / last point (no extrapolation).
// The caller applies its cap/floor AFTER Combine(). ONE definition for data (T&P eps^nc) and MC
// (eps_MC), so the region-B SF = eps_data/eps_MC carries no convention difference.
//
// WHY: the turn-on is steepest at 4.5-6 GeV, where the fine axis (ParamsSet::pT_bins_8: 2 log
// bins 4.0 -> 4.5 for the data probes + 18 log bins 4.5 -> 8 GeV; 6 GeV = edge 11) already resolves it, and the erf+log fit misses the points there (MC up to
// 16 sigma). 8 GeV is the upper edge of that fine axis; the blend keeps eps continuous.
//
// INTERPOLATE-AT-ALL-pT BINS (user 2026-11-08, doc D14/D18): in the 0.1 q*eta bins of
// Mu4FineQEta::InterpAllPtRanges(sample) -- one list per sample -- the stitched form is eps(pT) = I(pT)
// at ALL pT (no fit), because the fit mismodels the points there. Apply() is the one entry point.
//
// SCOPE: pp24 only (user 2026-10-31). Pb+Pb keeps the pure fit (placeholders.md).
// MCTRIGEFF_MU4_FIT_ONLY=1 in the environment = F everywhere: the fit-only chain, whose Step-3
// products carry `_mu4fitonly` (MCTrigEffPairPt::FileSuffix) so they cannot overwrite the stitched ones.
// =================================================================================================
namespace Mu4Stitch {

constexpr double kInterpMaxPt = 6.0;   // pure interpolation below
constexpr double kFitMinPt    = 8.0;   // pure fit at and above

inline bool FitOnlyEnv() { return gSystem->Getenv("MCTRIGEFF_MU4_FIT_ONLY") != nullptr; }

// What a consumer that WANTS the stitch actually applies (the legacy switch overrides it).
inline bool Effective(bool requested) { return requested && !FitOnlyEnv(); }

// Provenance token written into products (TNamed "mu4_eff_form"); an absent token = fit-only.
inline std::string FormToken(bool stitched)
{
    using Mu4FineQEta::Sample;
    return stitched ? Form("interp_lt%g_blend_%g_%g_fit_allpt_mc%zu_%s_data%zu_%s", kInterpMaxPt, kInterpMaxPt, kFitMinPt,
                           Mu4FineQEta::InterpAllPtRanges(Sample::kMC).size(), Mu4FineQEta::InterpAllPtChecksum(Sample::kMC).c_str(),
                           Mu4FineQEta::InterpAllPtRanges(Sample::kData).size(), Mu4FineQEta::InterpAllPtChecksum(Sample::kData).c_str())
                    : std::string("fit_only");
}
inline const char* FormKey() { return "mu4_eff_form"; }
// The form a product was made with: its TNamed, ABSENT = fit only (every product before 2026-10-31).
inline std::string ReadForm(TDirectory* d)
{
    auto* t = d ? dynamic_cast<TNamed*>(d->Get(FormKey())) : nullptr;
    return t ? std::string(t->GetTitle()) : FormToken(false);
}
// Pass the form on from an input product to the product derived from it (Step 3 -> fit files).
inline void CopyForm(TDirectory* from, TDirectory* to)
{
    TDirectory* prev = gDirectory;
    to->cd();
    TNamed(FormKey(), ReadForm(from).c_str()).Write();
    if (prev) prev->cd();
}

// The two stitch edges must be edges of the fine single-muon axis the points live on: 8 = its top,
// 6 = an interior edge (so the pure-interpolation region ends on a measured bin boundary).
inline void CheckAxis()
{
    static const ParamsSet pms{};
    const auto& e = pms.pT_bins_8;
    if (std::fabs(e.back() - kFitMinPt) > 1e-9)
        throw std::runtime_error(Form("Mu4Stitch: kFitMinPt = %g but pT_bins_8 ends at %g", kFitMinPt, e.back()));
    bool edge6 = false;
    for (double x : e) edge6 |= std::fabs(x - kInterpMaxPt) < 1e-6;
    if (!edge6)
        throw std::runtime_error(Form("Mu4Stitch: kInterpMaxPt = %g is not an edge of pT_bins_8", kInterpMaxPt));
}

// A graph is usable for I only if its points are ordered in x and cover the stitch region with at
// least one point below kInterpMaxPt and one at or above it, below kFitMinPt.
inline void CheckGraph(const TGraph* g, const std::string& name)
{
    if (!g || g->GetN() < 2)
        throw std::runtime_error("Mu4Stitch: graph " + name + " missing or has < 2 points");
    const double* x = g->GetX();
    bool below = false, inside = false;
    for (int i = 0; i < g->GetN(); ++i) {
        if (i > 0 && !(x[i] > x[i - 1]))
            throw std::runtime_error("Mu4Stitch: graph " + name + " is not ordered in x");
        below  |= x[i] < kInterpMaxPt;
        inside |= x[i] >= kInterpMaxPt && x[i] < kFitMinPt;
    }
    // MC bins whose points below >= kInterpMaxPt are EXCLUDED as mis-simulation (Mu4FineQEta::MCExclusions, doc D28):
    // no point below kInterpMaxPt by construction; I(pT) is then held at the first kept point, like below any first point.
    // Those muons are also out of the Step-3 / closure populations (MCTrigEffPairSel::ForwardLowPtExclusionPair).
    const std::string bare = name.substr(0, name.find(' '));
    if (!below && Mu4FineQEta::NameMCExcludedPtMax(bare) >= kInterpMaxPt - 1e-9) below = true;
    if (!below || !inside)
        throw std::runtime_error("Mu4Stitch: graph " + name + " has no point below "
                                 + Form("%g", kInterpMaxPt) + " GeV or none in ["
                                 + Form("%g, %g", kInterpMaxPt, kFitMinPt) + ") GeV");
    // An interpolate-at-all-pT bin (doc D14/D18) needs measured points above kFitMinPt, or eps would
    // silently stay flat from below 8 GeV. `name` may carry a " in <file>" decoration: test the bare name.
    if (Mu4FineQEta::NameHasInterpAllPtBin(name.substr(0, name.find(' '))) && !(x[g->GetN() - 1] > kFitMinPt))
        throw std::runtime_error("Mu4Stitch: graph " + name + " is an interpolate-at-all-pT bin but has no point above "
                                 + Form("%g", kFitMinPt) + " GeV");
}

// I(pT): linear in pT between neighbouring points, constant outside the outermost points.
inline double Interp(const TGraph* g, double pt)
{
    const int n = g->GetN();
    const double* x = g->GetX();
    const double* y = g->GetY();
    if (pt <= x[0])     return y[0];
    if (pt >= x[n - 1]) return y[n - 1];
    int i = 1;
    while (x[i] < pt) ++i;                       // x[i-1] < pt <= x[i]
    return y[i - 1] + (y[i] - y[i - 1]) * (pt - x[i - 1]) / (x[i] - x[i - 1]);
}

// Weight of F: 0 below kInterpMaxPt, 1 at and above kFitMinPt, linear in ln pT between.
inline double FitWeight(double pt)
{
    if (pt < kInterpMaxPt) return 0.0;
    if (pt >= kFitMinPt)   return 1.0;
    return std::log(pt / kInterpMaxPt) / std::log(kFitMinPt / kInterpMaxPt);
}

inline double Combine(const TGraph* g, double pt, double fit_value)
{
    const double w = FitWeight(pt);
    if (w >= 1.0) return fit_value;
    return (1.0 - w) * Interp(g, pt) + w * fit_value;
}

// The stitched eps for a muon in q*eta bin `q_eta_suffix` of `sample`: I everywhere in one of that
// sample's interpolate-at-all-pT bins, else the low-pT stitch (fit at and above kFitMinPt).
// `fit_value` = F evaluated by the caller.
inline double Apply(const TGraph* g, const std::string& q_eta_suffix, Mu4FineQEta::Sample sample, double pt, double fit_value)
{
    if (Mu4FineQEta::IsInterpAllPt(q_eta_suffix, sample)) return Interp(g, pt);
    return pt < kFitMinPt ? Combine(g, pt, fit_value) : fit_value;
}

// TF1 name -> its graph's name: "f_<rest>" -> "g_<rest>" (data fitter and FitMCSinglesEffcy alike).
inline std::string GraphNameOf(const std::string& tf1_name)
{
    if (tf1_name.rfind("f_", 0) != 0)
        throw std::runtime_error("Mu4Stitch: TF1 name " + tf1_name + " does not start with f_");
    return "g_" + tf1_name.substr(2);
}

}  // namespace Mu4Stitch

#endif  // MU4_EFF_LOW_PT_STITCH_H
