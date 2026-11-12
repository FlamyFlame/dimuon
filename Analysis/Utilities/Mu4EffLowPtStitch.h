#ifndef MU4_EFF_LOW_PT_STITCH_H
#define MU4_EFF_LOW_PT_STITCH_H

#include <cmath>
#include <stdexcept>
#include <string>

#include <TDirectory.h>
#include <TKey.h>
#include <memory>
#include <TGraph.h>
#include <TNamed.h>
#include <TString.h>
#include <TSystem.h>

#include "Mu4FineQEta.h"

// =================================================================================================
// The pp24 single-muon mu4 efficiency AS APPLIED. SINCE 2026-11-12 (doc D45): eps = F everywhere -- the unit list
// Mu4FineQEta::InterpUnits is EMPTY, so Apply() always returns the fit and every token is "<form>_fit_only". The
// description below is the D36 scheme (2026-11-11, superseded); its products are recognisable, not reproducible:
//
//     eps(pT) = F(pT)                                  everywhere, EXCEPT in the interpolation units
//     eps(pT) = I(pT) over the unit's range            (Mu4FineQEta::InterpUnits: MC only; data none)
//
//   F = the fitted TF1 (default form Mu4FineQEta::DefaultFormula), evaluated by the CALLER with its own
//       convention (hold below the first point, clamp to the range);
//   I = linear interpolation in pT between the points of THE graph that TF1 was fitted to, constant beyond the
//       first / last point. Range kBelow: I below Mu4FineQEta::kInterpSplitPt = 8 GeV, F at and above (hard switch);
//       kAbove: the reverse; kFull: I at all pT.
// The caller applies its cap/floor AFTER Apply(). The namespace keeps its historical name; the OLD low-pT stitch
// (I below 6 GeV, ln-pT blend 6-8, F above, in every bin, data and MC) and the D14/D18 lists are OBSOLETE (coarse-
// q*eta-era decision; the 0.1 bins have no data statistics to support interpolation).
//
// MCTRIGEFF_MU4_FIT_ONLY=1 = F everywhere: the fit-only chain, whose Step-3 products carry `_mu4fitonly`
// (MCTrigEffPairPt::FileSuffix) so they cannot overwrite the interpolated ones.
// =================================================================================================
namespace Mu4Stitch {

using Mu4FineQEta::InterpRange;

inline bool FitOnlyEnv() { return gSystem->Getenv("MCTRIGEFF_MU4_FIT_ONLY") != nullptr; }

// What a consumer that WANTS the interpolation units actually applies (the fit-only switch overrides it).
inline bool Effective(bool requested) { return requested && !FitOnlyEnv(); }

// Provenance token written into products (TNamed "mu4_eff_form"): the fit form of the singles file + whether the
// interpolation units were applied (with the unit-list checksum, so any change of the list invalidates products).
// An EMPTY unit list (D45, 2026-11-12: no interpolation anywhere) makes every request fit_only.
inline std::string FormToken(bool interp, const std::string& fit_form)
{
    interp = interp && !Mu4FineQEta::InterpUnits().empty();
    return fit_form + (interp ? "_interp_" + Mu4FineQEta::InterpUnitsChecksum() : std::string("_fit_only"));
}
inline const char* FormKey() { return "mu4_eff_form"; }
// The form a product was made with: its TNamed; ABSENT = a product from before 2026-10-31 (matches nothing current).
inline std::string ReadForm(TDirectory* d)
{
    auto* t = d ? dynamic_cast<TNamed*>(d->Get(FormKey())) : nullptr;
    return t ? std::string(t->GetTitle()) : std::string("absent_pre_20261031");
}
// Pass the form on from an input product to the product derived from it (Step 3 -> fit files).
inline void CopyForm(TDirectory* from, TDirectory* to)
{
    TDirectory* prev = gDirectory;
    to->cd();
    TNamed(FormKey(), ReadForm(from).c_str()).Write();
    if (prev) prev->cd();
}

// The split point must be an edge of the 0.1-bin single-muon pT axis (data and MC), so no point straddles it.
inline void CheckAxis()
{
    for (bool data : {true, false}) {
        bool edge = false;
        for (double x : Mu4FineQEta::PtEdges(data)) edge |= std::fabs(x - Mu4FineQEta::kInterpSplitPt) < 1e-6;
        if (!edge) throw std::runtime_error(Form("Mu4Stitch: kInterpSplitPt = %g is not a pT edge", Mu4FineQEta::kInterpSplitPt));
    }
}

// Interpolation range of a turn-on TF1/graph NAME: MC "f_mc_pt_vs_q_eta_<muplus|muminus>_<suffix>" (or g_...);
// data names ("*_pt2nd_*") have no unit (D36). Called once per TF1 at load time.
inline InterpRange RangeOfName(const std::string& name)
{
    for (const char* pre : {"f_mc_pt_vs_q_eta_", "g_mc_pt_vs_q_eta_"}) {
        if (name.rfind(pre, 0) != 0) continue;
        const std::string rest = name.substr(std::string(pre).size());
        for (int q : {+1, -1}) {
            const std::string chg = q > 0 ? "muplus_" : "muminus_";
            if (rest.rfind(chg, 0) == 0) return Mu4FineQEta::InterpRangeOf(Mu4FineQEta::Sample::kMC, q, rest.substr(chg.size()));
        }
        throw std::runtime_error("Mu4Stitch::RangeOfName: no charge token in " + name);
    }
    if (name.find("pt2nd") != std::string::npos) return InterpRange::kNone;
    throw std::runtime_error("Mu4Stitch::RangeOfName: unknown turn-on object name " + name);
}

// Token of the eps a consumer applies from singles fit file `f` (want_interp = the caller's request): "interp" only if at
// least one interpolation unit ACTUALLY applies (stamped file, effective request, a TF1 in InterpUnits); else "fit_only".
// Evaluators build the same token from their loaded state (Token()), so a consumer can check a product against the
// singles it applies without loading an evaluator.
inline std::string FileFormToken(TDirectory* f, bool want_interp)
{
    if (!f) throw std::runtime_error("Mu4Stitch::FileFormToken: null file");
    const bool interp = Effective(want_interp) && Mu4FineQEta::IsStamped(f);
    std::string form; bool any = false;
    TIter next(f->GetListOfKeys());
    while (auto* k = (TKey*)next()) {
        if (std::string(k->GetClassName()) != "TF1") continue;
        std::unique_ptr<TF1> t((TF1*)k->ReadObj());
        const std::string fm = Mu4FineQEta::FormNameOf(t.get());
        if (form.empty()) form = fm;
        else if (fm != form) throw std::runtime_error(std::string("Mu4Stitch::FileFormToken: mixed fit forms in ") + f->GetName());
        if (interp && RangeOfName(t->GetName()) != InterpRange::kNone) any = true;
    }
    if (form.empty()) throw std::runtime_error(std::string("Mu4Stitch::FileFormToken: no TF1 in ") + f->GetName());
    return FormToken(any, form);
}

// A graph used for I must be ordered in x and hold points on the side(s) of the split it interpolates.
inline void CheckGraph(const TGraph* g, const std::string& name, InterpRange r)
{
    if (r == InterpRange::kNone) return;
    if (!g || g->GetN() < 2)
        throw std::runtime_error("Mu4Stitch: graph " + name + " missing or has < 2 points");
    const double* x = g->GetX();
    bool below = false, above = false;
    for (int i = 0; i < g->GetN(); ++i) {
        if (i > 0 && !(x[i] > x[i - 1])) throw std::runtime_error("Mu4Stitch: graph " + name + " is not ordered in x");
        (x[i] < Mu4FineQEta::kInterpSplitPt ? below : above) = true;
    }
    if ((r != InterpRange::kAbove && !below) || (r != InterpRange::kBelow && !above))
        throw std::runtime_error("Mu4Stitch: graph " + name + " has no point on the interpolated side of "
                                 + Form("%g GeV", Mu4FineQEta::kInterpSplitPt));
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

// The applied eps of a muon: `fit_value` = F evaluated by the caller; r = RangeOfName(that TF1's name).
inline double Apply(const TGraph* g, InterpRange r, double pt, double fit_value)
{
    switch (r) {
        case InterpRange::kFull:  return Interp(g, pt);
        case InterpRange::kBelow: return pt < Mu4FineQEta::kInterpSplitPt ? Interp(g, pt) : fit_value;
        case InterpRange::kAbove: return pt >= Mu4FineQEta::kInterpSplitPt ? Interp(g, pt) : fit_value;
        default:                  return fit_value;
    }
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
