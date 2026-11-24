#ifndef MU4_FINE_Q_ETA_H
#define MU4_FINE_Q_ETA_H

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <TDirectory.h>
#include <TF1.h>
#include <TGraphAsymmErrors.h>
#include <TH1D.h>
#include <TH2.h>
#include <TKey.h>
#include <TNamed.h>
#include <TString.h>

#include "../MuonObjectsParamsAndHelpers/ParamsSet.h"
#include "../RDFBasedHistFilling/CommonEffcyConfig.h"
#include "proj_range_to_suffix.cxx"

// =================================================================================================
// The pp24 single-muon mu4 efficiency binning (docs/tracking/mu4_fine_q_eta_no_dr_scale.md §3a-c):
// q*eta bins of width 0.1 and a coarser pT grouping, shared by the DATA fitter
// (SingleMuEffcyPtTurnOnFitter) and the MC fitter (FitMCSinglesEffcy), so the two cannot drift.
//
// WHY. eta^pair mixes muons from different q*eta regions and the efficiency moves fast with q*eta
// around the detector gaps; a coarse bin cannot follow it, and two close muons straddling a coarse
// edge get different efficiencies. The large-dR level of the Step-3 ratio then leaves 1.
//
// HOW CONSUMERS KNOW. A fit file made here carries a TNamed stamp; RangesOf(file) returns the fine
// list for a stamped file and the coarse list otherwise. The Pb+Pb, overlay and corrected-study
// files are unstamped and stay on the coarse path. There is no switch to get wrong.
//
// HOLES. A 0.1 bin lying wholly inside a ParamsSet::single_mu_fiducial_gap_cuts window has no
// muons and is not a bin. Nothing evaluates there: the gap cut precedes every evaluation in reco
// space, and truth space drops such legs in EvalDomain (MCTrigEffPairSelection.h).
//
// pT. The filled axis stays ParamsSet::pT_bins_8 + pT_bins_60 and the grouping takes a subset of
// its edges, so nothing is refilled. Chosen on the data statistics (doc D4): [4, 4.5) for data
// probes only, 6 log bins 4.5 -> 8 (6 GeV stays an edge, Mu4EffLowPtStitch.h needs it), 4 log bins
// 8 -> 60 (doc D13: 2 bins left the fit unconstrained above 8 GeV and hid the moving L1 edges, R4). MC (since D33 also from
// 4 GeV, one [4, 4.5) bin as data) has far more statistics and keeps the three filled bins of the 4.5-4.95 group.
//
// FIT. Option EX0 (doc D5): ROOT's graph fit otherwise uses the effective variance
// ey^2 + (f' ex)^2, and a step placed inside a point's x width then costs nothing. On MC cells
// already at plateau at 4.5 GeV that gave a false step 58 % below the first point at chi2/ndf 2.5.
// =================================================================================================
namespace Mu4FineQEta {

constexpr int kTenthsPerUnit = 10;     // bin width 1/10 in q*eta
constexpr int kPtStrideLow   = 3;      // pT_bins_8 above 4.5 GeV: 18 log bins -> 6
constexpr int kPtStrideHigh  = 5;      // pT_bins_60: 20 log bins -> 4 (user 2026-11-08, doc D13; was 2)
constexpr double kSlopeMin   = -0.3;   // log-term slope: may fall (user 2026-11-06, doc D11)
constexpr double kSlopeMax   = 0.1;    // as the coarse fits
constexpr double kAnalysisMinPt = 4.5;
// MC single-muon Step-1 threshold of the 0.1 q*eta products (user 2026-11-11, doc D33): the MC mu4 singles start at
// 4 GeV like the data probes (_mupt4 NTuple mode, reco + truth pT > 4.0); fit range [4, 60], log pivot 4.0, as data.
// Pairs (Steps 2-4, closure, crossx) keep kAnalysisMinPt. Step 1 writes it into its output (MCSingleMinPtKey), and
// FitMCSinglesEffcy refuses a Step-1 file made with another threshold.
constexpr double kMCMinPt = 4.0;
inline const char* MCSingleMinPtKey() { return "mu4_mc_single_min_pt"; }
// A study fitter compares with the NOMINAL MC fit file: every f_mc_* TF1 there must start at `want` (refit first).
inline void RequireMCFitLowEdge(TDirectory* fit_file, double want, const std::string& who)
{
    int n = 0;
    TIter next(fit_file->GetListOfKeys());
    while (auto* k = (TKey*)next()) {
        if (std::string(k->GetClassName()) != "TF1" || std::string(k->GetName()).rfind("f_mc_", 0) != 0) continue;
        std::unique_ptr<TF1> f((TF1*)k->ReadObj());
        if (std::fabs(f->GetXmin() - want) > 1e-9)
            throw std::runtime_error(who + Form(": nominal MC fit %s in %s starts at %g GeV, not %g -- refit FitMCSinglesEffcy first",
                                                f->GetName(), fit_file->GetName(), f->GetXmin(), want));
        ++n;
    }
    if (n == 0) throw std::runtime_error(who + ": no f_mc_* TF1 in " + std::string(fit_file->GetName()));
}
// Every MC turn-on fitter calls this on the Step-1 histogram file it reads: the fit's low edge / pivot must be the
// threshold the hists were filled with (TNamed absent = kAnalysisMinPt, every Step-1 file before D33).
inline void RequireMCSingleMinPt(TDirectory* step1_file, double want, const std::string& who)
{
    auto* t = step1_file ? dynamic_cast<TNamed*>(step1_file->Get(MCSingleMinPtKey())) : nullptr;
    const double filled = t ? std::stod(t->GetTitle()) : kAnalysisMinPt;
    if (std::fabs(filled - want) > 1e-9)
        throw std::runtime_error(who + Form(": the Step-1 file %s was filled from %g GeV but this fit starts at %g GeV -- refill Step 1",
                                            step1_file ? step1_file->GetName() : "(null)", filled, want));
}
inline const char* FitOption() { return "QREX0"; }

inline const char* StampKey()   { return "mu4_q_eta_binning"; }
inline const char* StampValue() { return "q_eta_width_0p1"; }

inline void WriteStamp(TDirectory* d)
{
    TDirectory* prev = gDirectory;
    d->cd();
    TNamed(StampKey(), StampValue()).Write();
    if (prev) prev->cd();
}
inline bool IsStamped(TDirectory* d)
{
    auto* t = dynamic_cast<TNamed*>(d->Get(StampKey()));
    return t && std::string(t->GetTitle()) == StampValue();
}

// Width-0.1 bins over the coarse binning's full range, minus the bins inside a gap window.
inline const QEtaBinning& Ranges()
{
    static const QEtaBinning v = [] {
        static const CommonEffcyConfig cfg{};
        const auto& c = cfg.q_eta_proj_ranges_coarse_incl_gap;
        const int lo = (int)std::lround(c.front().first * kTenthsPerUnit);
        const int hi = (int)std::lround(c.back().second * kTenthsPerUnit);
        QEtaBinning out;
        for (int i = lo; i < hi; ++i) {
            const float a = (float)((double)i / kTenthsPerUnit);
            const float b = (float)((double)(i + 1) / kTenthsPerUnit);
            bool inside_gap = false;
            for (const auto& w : ParamsSet::single_mu_fiducial_gap_cuts)
                inside_gap |= (a >= w.first - 1e-4f && b <= w.second + 1e-4f);
            if (!inside_gap) out.emplace_back(a, b);
        }
        return out;
    }();
    return v;
}

enum class Sample { kData, kMC };
inline const char* SampleName(Sample s) { return s == Sample::kData ? "data" : "MC"; }

// INTERPOLATION UNITS: NONE (user 2026-11-12, doc D45, implementing the collaborators' D40: never mix interpolation and
// fit -- the applied eps is the fit in every q*eta bin over the full pT range, data AND MC, pp AND Pb+Pb). The list
// below is EMPTY; the mechanism is dormant. Archived D36 products are recognisable by their token
// ("fermi_invpt2_interp_n7_...") but no longer reproducible: every current token is "<form>_fit_only", so any check
// against an archived product throws. HISTORY (D36, 2026-11-11, superseded): the applied eps was the
// fit everywhere EXCEPT in these (sample, charge, 0.1 q*eta bin) units, where it is the linear interpolation of
// the measured points (constant beyond the first / last point) over `range`:
//   kFull  : all pT;   kBelow : pT < kInterpSplitPt (fit above, hard switch);   kAbove : pT >= kInterpSplitPt.
// CRITERION (user): a unit qualifies with >= 3 points |F/y - 1| > 1 % AND |F - y| > 2.5 sigma (F = the DEFAULT
// fit as applied, sigma = the point's error on the side of the fit); range = kBelow if all of them lie below
// kInterpSplitPt, kAbove if all lie above, else kFull. DATA: none -- the 0.1 bins have no statistics to support
// interpolation (no data unit qualifies). (D36-era derivation tool: plotting_codes/trig_effcy/list_mu4_high_pt_interp_bins.C.) The OLD scheme (interpolation < 6 GeV, ln-pT blend 6-8, fit >= 8, data and MC,
// + the D14/D18 interpolate-at-all-pT lists) is OBSOLETE: it was set on the coarse q*eta bins.
constexpr double kInterpSplitPt = 8.0;
enum class InterpRange { kNone, kFull, kBelow, kAbove };
inline const char* InterpRangeName(InterpRange r)
{
    return r == InterpRange::kFull ? "full" : r == InterpRange::kBelow ? "below8" : r == InterpRange::kAbove ? "above8" : "none";
}
struct InterpUnit { Sample sample; int charge; std::pair<float, float> r; InterpRange range; };
inline const std::vector<InterpUnit>& InterpUnits()
{
    static const std::vector<InterpUnit> v = [] {
        // D36 had 7 MC units: mu+/mu- (0.9,1.0), (1.0,1.1) full; mu+ (1.1,1.2) full; mu- (1.1,1.2) below 8; mu- (-1.4,-1.3) full.
        const std::vector<InterpUnit> u = {};   // D45: none
        for (const auto& x : u) {
            bool found = false;
            for (const auto& b : Ranges()) found |= (std::fabs(b.first - x.r.first) < 1e-4f && std::fabs(b.second - x.r.second) < 1e-4f);
            if (!found) throw std::runtime_error("Mu4FineQEta::InterpUnits: not a 0.1 bin: " + pairToSuffix(x.r));
        }
        return u;
    }();
    return v;
}
// The interpolation range of (sample, charge, q*eta bin SUFFIX); kNone for every coarse suffix (never 0.1 wide).
inline InterpRange InterpRangeOf(Sample s, int charge, const std::string& q_eta_suffix)
{
    for (const auto& x : InterpUnits())
        if (x.sample == s && x.charge == (charge > 0 ? +1 : -1) && pairToSuffix(x.r) == q_eta_suffix) return x.range;
    return InterpRange::kNone;
}
// Membership checksum of the unit list (FNV-1a): goes into the eps form token, so any change invalidates old products.
inline std::string InterpUnitsChecksum()
{
    unsigned int h = 2166136261u;
    for (const auto& x : InterpUnits())
        for (char c : std::string(SampleName(x.sample)) + (x.charge > 0 ? "+" : "-") + pairToSuffix(x.r) + InterpRangeName(x.range) + ";") {
            h ^= (unsigned char)c; h *= 16777619u;
        }
    return Form("n%zu_%08x", InterpUnits().size(), h);
}

// DEFAULT pp mu4 TURN-ON FORM (user 2026-11-12, doc D43, superseding D34's u = p0/pT; data AND MC, Tight AND Medium):
//   eps(pT) = P / [1 + exp((x0 - pT)/w)] x [1 + b u + d u^2],   u = exp(-(pT - p0)/lambda),   p0 = the fit's low edge (= pivot)
// The plateau term decays exponentially to P (scale lambda): the barrel-endcap transition slices want it (R14: the
// shift+power twist runs to this limit). Limits P [0.3, 1.2], x0 [0, 10], w [0.2, 10] (a narrower Fermi collapses the
// DATA turn-on to a step under its single point below 4.5 GeV, R15), b, d [-1, 1], lambda [0.2, 15] (F flat by 60 GeV,
// no slope jump at the hold above 60, D42); multi-start (FitBestDefault); option EX0 (D5). Study name
// fermi_expu_wmin0p2_lmax15 (docs/mu4_trigger_eff_fit_form_comparison.md). Pb+Pb keeps Fermi x [1 + c ln] until another
// agent tests this form there. Systematic alternative: fermi_invpt2_shift_pow (D44, study macro alt_fit_study/).
inline const char* DefaultFormName() { return "fermi_expu_wmin0p2_lmax15"; }
constexpr double kDataFitMinPt = 4.0;    // data fit low edge = pivot (D8/D11; MC: MCStep1MinPt)
constexpr double kFitMaxPt     = 60.0;   // fit upper edge (data and MC)
inline std::string DefaultFormula(double p0)
{
    const std::string u = Form("TMath::Exp(-(x-%g)/[5])", p0);   // byte-identical to the study formula (alt_fit_study Kind::ExpUWL)
    return "[0]/(1.0+TMath::Exp(([1]-x)/[2]))*(1.0+[3]*" + u + "+[4]*" + u + "*" + u + ")";
}
inline TF1* MakeDefaultTF1(const std::string& name, double p0, double pt_max)
{
    auto* f = new TF1(name.c_str(), DefaultFormula(p0).c_str(), p0, pt_max);
    f->SetParNames("P", "x0", "w", "b", "d", "lambda");
    f->SetParLimits(0, 0.3, 1.2); f->SetParLimits(1, 0.0, 10.0); f->SetParLimits(2, 0.2, 10.0);
    f->SetParLimits(3, -1.0, 1.0); f->SetParLimits(4, -1.0, 1.0); f->SetParLimits(5, 0.2, 15.0);
    return f;
}
inline bool IsDefaultForm(const TF1* f) { return f && std::string(f->GetTitle()) == DefaultFormula(f->GetXmin()); }
// Name of a turn-on TF1's form (for provenance tokens): the default, the erf / Fermi x [1 + c ln] forms, or "other".
inline std::string FormNameOf(const TF1* f)
{
    if (IsDefaultForm(f)) return DefaultFormName();
    const std::string t = f->GetTitle(), piv = Form("%g", f->GetXmin());
    if (t == Form("[0]/(1.0+TMath::Exp(([1]-x)/[2]))*(1.0+[3]*(%s/x)+[4]*(%s/x)*(%s/x))", piv.c_str(), piv.c_str(), piv.c_str()))
        return "fermi_invpt2";   // the D34 default (2026-11-11), archived products only
    const std::string lg = "*(1.0+[3]*TMath::Log(1.0+(x-" + piv + ")/" + piv + "))";
    if (t == "[2]*0.5*(1.0+TMath::Erf((x-[0])/(sqrt(2.0)*[1])))" + lg) return "erf_log";
    if (t == "[0]/(1.0+TMath::Exp(([1]-x)/[2]))" + lg) return "fermi_log";
    return "other";
}
// pp24 DATA tag-and-probe fit file of the default form (SingleMuEffcyPtTurnOnFitter, mode pp_default). The directory is
// named after the form, so a form change never overwrites the previous form's fits (D34 files: ..._to_fermi_invpt2/).
inline std::string PPDataFitDir() { return std::string("/usatlas/u/yuhanguo/usatlasdata/dimuon_data/pp_2024/trg_effcy_pT_fitting_to_") + DefaultFormName() + "/"; }
inline std::string PPDataFitFile(const std::string& wp_suffix) { return PPDataFitDir() + "single_mu_effcy_pT_fit" + wp_suffix + ".root"; }


// SPLIT VIEWS (user 2026-11-08, doc D20): every 44-panel plot also exists as PNGs of consecutive chunks of
// kSplitPanels bins of the given list, drawn kSplitCols per row (8 = 2 rows x 4; the last chunk holds the
// rest). The tag names the chunk's q*eta span, e.g. "m2.4_m1.6".
constexpr int kSplitPanels = 8;
constexpr int kSplitCols   = 4;
struct SplitGroup { std::vector<int> idx; std::string tag; };
inline std::vector<SplitGroup> SplitGroups(const QEtaBinning& r)
{
    auto fmt = [](float x) { return std::string(x < -1e-4f ? "m" : "") + Form("%.1f", std::fabs(x)); };
    std::vector<SplitGroup> out;
    for (size_t i0 = 0; i0 < r.size(); i0 += kSplitPanels) {
        SplitGroup g;
        for (size_t i = i0; i < std::min(r.size(), i0 + kSplitPanels); ++i) g.idx.push_back((int)i);
        g.tag = fmt(r[g.idx.front()].first) + "_" + fmt(r[g.idx.back()].second);
        out.push_back(g);
    }
    return out;
}

inline const QEtaBinning& RangesOf(TDirectory* fit_file)
{
    static const CommonEffcyConfig cfg{};
    return IsStamped(fit_file) ? Ranges() : cfg.q_eta_proj_ranges_coarse_incl_gap;
}

// The 0.1 bins removed from the grid, as a condition on a q*eta expression (truth-space domain).
inline std::string NotInHoleExpr(const std::string& q_eta)
{
    static const CommonEffcyConfig cfg{};
    const auto& c = cfg.q_eta_proj_ranges_coarse_incl_gap;
    std::string e = "true";
    float prev = c.front().first;
    auto add = [&](float a, float b) {
        e += " && !(" + q_eta + " >= " + std::string(Form("%.10g", a)) + " && " + q_eta + " < "
           + std::string(Form("%.10g", b)) + ")";
    };
    for (const auto& r : Ranges()) {
        if (r.first > prev + 1e-4f) add(prev, r.first);
        prev = r.second;
    }
    return e;
}

// `for_data`: the data axis; the MC axis is the same plus the first group above 4.5 kept as its 3 filled bins.
// Both start with ONE [4, 4.5) bin (MC since D33, user 2026-11-11).
inline std::vector<double> PtEdges(bool for_data)
{
    static const ParamsSet pms{};
    const auto& lo = pms.pT_bins_8;
    const auto& hi = pms.pT_bins_60;
    size_t i0 = 0;
    while (i0 < lo.size() && std::fabs(lo[i0] - kAnalysisMinPt) > 1e-6) ++i0;
    if (i0 == lo.size() || (lo.size() - 1 - i0) % kPtStrideLow != 0 || (hi.size() - 1) % kPtStrideHigh != 0)
        throw std::runtime_error("Mu4FineQEta::PtEdges: the pT grouping does not divide pT_bins_8 / pT_bins_60");
    if (std::fabs(lo.front() - kMCMinPt) > 1e-6)
        throw std::runtime_error("Mu4FineQEta::PtEdges: pT_bins_8 does not start at kMCMinPt");
    std::vector<double> e;
    e.push_back(lo.front());
    if (!for_data) for (size_t i = i0; i < i0 + kPtStrideLow; ++i) e.push_back(lo[i]);
    for (size_t i = for_data ? i0 : i0 + kPtStrideLow; i < lo.size(); i += kPtStrideLow) e.push_back(lo[i]);
    for (size_t i = kPtStrideHigh; i < hi.size(); i += kPtStrideHigh) e.push_back(hi[i]);
    return e;
}

// Every 0.1 q*eta edge of Ranges() must be a bin edge of the histogram's x axis: otherwise Group() counts a straddling
// bin in BOTH neighbouring ranges (docs/tracking/pbpb_mu4_year_combined_baseline.md R1).
inline void RequireAlignedQEta(const TH2* h, const std::string& who)
{
    const TAxis* a = h->GetXaxis();
    for (const auto& r : Ranges())
        for (const double x : {(double)r.first, (double)r.second}) {
            bool ok = false;
            for (int i = 1; i <= a->GetNbins() + 1 && !ok; ++i) ok = std::fabs(a->GetBinLowEdge(i) - x) < 1e-5;
            if (!ok) throw std::runtime_error(who + ": " + h->GetName() + " has no q*eta bin edge at " + std::to_string(x));
        }
}

namespace detail {
// One q*eta range of a (q*eta, pT) histogram, summed into the pT groups. `mean_pt` (optional) gets
// the content-weighted mean of the filled bin centres per group.
inline TH1D* Group(const TH2* h, const std::pair<float,float>& r, const std::vector<double>& edges,
                   const std::string& name, std::vector<double>* mean_pt)
{
    auto* o = new TH1D(name.c_str(), "", (int)edges.size() - 1, edges.data());
    o->SetDirectory(nullptr);
    o->Sumw2();
    const int b1 = h->GetXaxis()->FindBin(r.first + 1e-4);
    const int b2 = h->GetXaxis()->FindBin(r.second - 1e-4);
    std::vector<double> sw(edges.size() - 1, 0.), swx(edges.size() - 1, 0.), se2(edges.size() - 1, 0.);
    for (int k = 1; k <= h->GetNbinsY(); ++k) {
        if (h->GetYaxis()->GetBinWidth(k) < 1e-9) continue;     // the duplicated 8 GeV edge
        const double c = h->GetYaxis()->GetBinCenter(k);
        const int ob = o->FindBin(c);
        if (ob < 1 || ob > o->GetNbinsX()) continue;
        for (int i = b1; i <= b2; ++i) {
            const double v = h->GetBinContent(i, k), e = h->GetBinError(i, k);
            sw[ob - 1] += v; swx[ob - 1] += v * c; se2[ob - 1] += e * e;
        }
    }
    for (size_t j = 0; j < sw.size(); ++j) {
        o->SetBinContent((int)j + 1, sw[j]);
        o->SetBinError((int)j + 1, std::sqrt(se2[j]));
    }
    if (mean_pt) {
        mean_pt->assign(sw.size(), -1.);
        for (size_t j = 0; j < sw.size(); ++j) if (sw[j] > 0.) (*mean_pt)[j] = swx[j] / sw[j];
    }
    return o;
}
}  // namespace detail

// Efficiency points of one q*eta bin: BayesDivide of the grouped num/den (the estimator of
// HistFillUtils::proj_divide_and_write), x moved from the bin centre to the denominator's mean pT
// (the bins are wide on a falling spectrum, doc D6); x errors still span the bin.
inline TGraphAsymmErrors* MakeGraph(const TH2* num, const TH2* den, const std::pair<float,float>& r,
                                    const std::vector<double>& edges, const std::string& name)
{
    std::vector<double> xm;
    std::unique_ptr<TH1D> hn(detail::Group(num, r, edges, name + "_num", nullptr));
    std::unique_ptr<TH1D> hd(detail::Group(den, r, edges, name + "_den", &xm));
    auto* g = new TGraphAsymmErrors();
    g->BayesDivide(hn.get(), hd.get());
    g->SetName(name.c_str());
    for (int i = 0; i < g->GetN(); ++i) {
        const double x0 = g->GetX()[i];
        const int b = hd->FindBin(x0);
        const double x = xm[b - 1], lo = hd->GetBinLowEdge(b), hi = lo + hd->GetBinWidth(b);
        g->SetPoint(i, x, g->GetY()[i]);
        g->SetPointEXlow(i, x - lo);
        g->SetPointEXhigh(i, hi - x);
    }
    return g;
}

// MC LOW-pT FORWARD EXCLUSION ("MC mis-simulation"; user 2026-11-10, doc D28). In the forward-negative 0.1
// bins the r16578 MC turn-on is saturated: going DOWN in pT from 8 GeV the efficiency falls more and more
// slowly and then rises, where a turn-on must fall ever faster (the mirror bins q*eta > 1.9 do). Those MC
// points describe no real trigger and enter NO efficiency evaluation: not the mu4 fits (any form), not the
// interpolation, not the Step-3 dR measurement, not the closure. They are plotted for illustration only.
// Per 0.1 bin, excluded = pT below lo[i0 + n], lo = ParamsSet::pT_bins_8, lo[i0] = 4.5 GeV, n filled bins:
//   [-2.4,-2.1) n = 9 (pT < 6.00):  first point, walking down, where the charge-averaged slope d eps/d ln pT
//   [-2.1,-1.9) n = 6 (pT < 5.45):  changes sign or drops, by > 2 sigma (doc D28 table);
//   [-1.9,-1.8) n = 3 (pT < 4.95):  the three lowest MC pT bins (user).
// Both charges (charge-symmetric). Defined in pT_bins_8 edges, so a 4.0 GeV MC axis excludes its 4-4.5 GeV
// points of these bins too. pp24 0.1 q*eta products only; the coarse path keeps the round-7 veto
// (pT > 7 || q*eta > -2, MCTrigEffBinningSpace.h ForwardLowPtVetoPair).
struct MCExclusion { std::pair<float, float> r; int n_filled_bins_above_4p5; };
inline const std::vector<MCExclusion>& MCExclusions()
{
    static const std::vector<MCExclusion> v = {
        {{-2.4f, -2.3f}, 9}, {{-2.3f, -2.2f}, 9}, {{-2.2f, -2.1f}, 9},
        {{-2.1f, -2.0f}, 6}, {{-2.0f, -1.9f}, 6},
        {{-1.9f, -1.8f}, 3}};
    return v;
}
inline double MCExclusionPtMax(const MCExclusion& e)
{
    static const ParamsSet pms{};
    const auto& lo = pms.pT_bins_8;
    size_t i0 = 0;
    while (i0 < lo.size() && std::fabs(lo[i0] - kAnalysisMinPt) > 1e-6) ++i0;
    if (i0 + e.n_filled_bins_above_4p5 >= lo.size())
        throw std::runtime_error("Mu4FineQEta::MCExclusionPtMax: beyond pT_bins_8");
    return lo[i0 + e.n_filled_bins_above_4p5];
}
// excluded-pT upper bound of a 0.1 bin (0 = nothing excluded); throws for a range that is not a 0.1 bin
inline double MCExcludedPtMax(const std::pair<float, float>& r)
{
    bool is_bin = false;
    for (const auto& b : Ranges()) is_bin |= (std::fabs(b.first - r.first) < 1e-4f && std::fabs(b.second - r.second) < 1e-4f);
    if (!is_bin) throw std::runtime_error("Mu4FineQEta::MCExcludedPtMax: not a 0.1 bin: " + pairToSuffix(r));
    for (const auto& e : MCExclusions())
        if (std::fabs(e.r.first - r.first) < 1e-4f && std::fabs(e.r.second - r.second) < 1e-4f) return MCExclusionPtMax(e);
    return 0.;
}
inline const char* ExcludedSuffix() { return "_excluded"; }
// Moves the excluded points of an MC graph (point bin upper edge <= the bound) into a new graph
// <name>_excluded (returned, possibly empty) and removes them from `g`. Call right after MakeGraph, MC only.
inline TGraphAsymmErrors* SplitMCExcluded(TGraphAsymmErrors* g, const std::pair<float, float>& r)
{
    const double t = MCExcludedPtMax(r);
    auto* ex = new TGraphAsymmErrors();
    ex->SetName((std::string(g->GetName()) + ExcludedSuffix()).c_str());
    for (int i = g->GetN() - 1; i >= 0; --i) {
        const double lo = g->GetX()[i] - g->GetErrorXlow(i), hi = g->GetX()[i] + g->GetErrorXhigh(i);
        // the bound must be a bin edge of the graph, or a straddling point would stay fitted while the pair
        // selection (pt < bound) drops part of its muons
        if (lo < t - 1e-6 && hi > t + 1e-6)
            throw std::runtime_error(std::string("Mu4FineQEta::SplitMCExcluded: exclusion bound is not a pT edge of ") + g->GetName());
        if (!(hi <= t + 1e-6)) continue;
        const int k = ex->GetN();
        ex->SetPoint(k, g->GetX()[i], g->GetY()[i]);
        ex->SetPointError(k, g->GetErrorXlow(i), g->GetErrorXhigh(i), g->GetErrorYlow(i), g->GetErrorYhigh(i));
        g->RemovePoint(i);
    }
    ex->Sort();
    if (g->GetN() < 4) throw std::runtime_error(std::string("Mu4FineQEta::SplitMCExcluded: < 4 points left in ") + g->GetName());
    return ex;
}
// The exclusion as a condition on one leg (true = kept), for RDF selections in the binning space.
inline std::string MCExclusionKeepExpr(const std::string& pt, const std::string& q_eta)
{
    std::string e = "true";
    for (const auto& x : MCExclusions())
        e += " && !(" + q_eta + " >= " + std::string(Form("%.10g", x.r.first)) + " && " + q_eta + " < "
           + std::string(Form("%.10g", x.r.second)) + " && " + pt + " < " + std::string(Form("%.10g", MCExclusionPtMax(x))) + ")";
    return "(" + e + ")";
}
// PROVENANCE of the forward MC exclusion a pair-level product was made with (Step 3 -> dR fits, pair eff, closure):
// TNamed ExclusionKey() = ExclusionToken(fine). "fine" carries a checksum of the bins + bounds, so a changed list
// invalidates old products; ABSENT = the round-7 veto (every product before 2026-11-10).
inline const char* ExclusionKey() { return "mu4_mc_fwd_exclusion"; }
inline std::string ExclusionToken(bool fine)
{
    if (!fine) return "round7_pt7_qeta_m2";
    unsigned int h = 2166136261u;
    for (const auto& e : MCExclusions())
        for (char c : pairToSuffix(e.r) + Form("<%.6g;", MCExclusionPtMax(e))) { h ^= (unsigned char)c; h *= 16777619u; }
    return Form("d28_n%zu_%08x", MCExclusions().size(), h);
}
inline std::string ReadExclusion(TDirectory* d)
{
    auto* t = d ? dynamic_cast<TNamed*>(d->Get(ExclusionKey())) : nullptr;
    return t ? std::string(t->GetTitle()) : ExclusionToken(false);
}
inline void WriteExclusion(TDirectory* d, const std::string& token)
{
    TDirectory* prev = gDirectory;
    d->cd();
    TNamed(ExclusionKey(), token.c_str()).Write();
    if (prev) prev->cd();
}
// MC Step-1 single-muon threshold (reco and truth; = the MC fit's low edge and pivot), doc D33/D37 (user 2026-11-11):
// 4 GeV for the pp24 FULL sample (Tight and Medium) and the HIJING overlay FULL sample (key "overlay", D39), like the
// data probes; 4.5 for the legacy pp test sample, the legacy overlay TEST samples ("overlay_test": no 4 GeV NTuple
// input exists for them), the r17663 no-overlay diagnostic and the corrected-MC study. Pairs always use kAnalysisMinPt.
inline double MCStep1MinPt(const std::string& sample, bool corrected_mc)
{
    return (!corrected_mc && (sample == "pp_full" || sample == "overlay")) ? kMCMinPt : kAnalysisMinPt;
}
// MC products fitted with the DEFAULT pp24 form (D34): the pp24 FULL sample, Tight and Medium, not the corrected study.
// SINCE 2026-11-12 also the HIJING overlay FULL sample (key "overlay"): the Pb+Pb form study ranks the pp default first on Pb+Pb
// data 23-26 AND the overlay MC (docs/tracking/pbpb_overlay_full_efficiencies.md R3), so Pb+Pb uses the same form.
inline bool UsesDefaultForm(const std::string& sample, bool corrected_mc) { return (sample == "pp_full" || sample == "overlay") && !corrected_mc; }
// Which MC single-muon products use the 0.1 q*eta binning (FitMCSinglesEffcy writes the stamp by this rule).
inline bool UsedForMC(const std::string& sample, bool use_tight_wp, bool corrected_mc)
{
    // + the HIJING overlay FULL sample (Tight; pbpb_overlay_full_efficiencies.md: 0.1 q*eta, the pp D28 forward exclusion D8)
    return (sample == "pp_full" || sample == "overlay") && use_tight_wp && !corrected_mc;
}

// Lower evaluation limit of a turn-on in a stamped file: the first measured point. Nothing constrains
// the fit below it. Data's first point is at ~4.2 GeV; MC's too since D33 (was ~4.57 GeV, doc D7); in the D28-excluded
// MC bins it is the first kept point (5.2-6.3 GeV).
inline double FitEvalMin(const TF1* f, const TGraph* g)
{
    if (!g || g->GetN() < 1) throw std::runtime_error(std::string("Mu4FineQEta: no graph for ") + f->GetName());
    return std::max(f->GetXmin(), g->GetX()[0]);
}

// erf+log turn-on fit from a grid of (plateau, mean, sigma) starts: the chi2 surface has local
// minima, and a fixed plateau start lands a flat cell at mean 0, sigma 50 with status 0 (doc D8).
// Lowest chi2 among converged fits; the graph keeps no stored function. Returns 0 if a start
// converged, else the lowest-chi2 fit's status.
inline int FitBest(TGraphAsymmErrors* g, TF1* f)
{
    f->SetParLimits(3, kSlopeMin, kSlopeMax);
    double best = std::numeric_limits<double>::max(), best_any = best;
    std::vector<double> best_par, any_par;
    int any_status = -1;
    for (double plateau : {0.6, 0.75, 0.9, 1.0})
        for (double mean : {1., 3., 4., 5.})
            for (double sigma : {0.5, 1., 2.5}) {
                f->SetParameters(mean, sigma, plateau, 0.);
                const int st = g->Fit(f, (std::string(FitOption()) + "N").c_str());
                const double chi2 = f->GetChisquare();
                if (st == 0 && chi2 < best) {
                    best = chi2; best_par.assign(f->GetParameters(), f->GetParameters() + f->GetNpar());
                }
                if (chi2 < best_any) {
                    best_any = chi2; any_status = st;
                    any_par.assign(f->GetParameters(), f->GetParameters() + f->GetNpar());
                }
            }
    const bool converged = !best_par.empty();
    const std::vector<double>& par = converged ? best_par : any_par;
    f->SetParameters(par.data());
    // A refit started on the minimum can report a non-zero status (a parameter at its limit); the
    // solution is the same either way, so restore it with its chi2.
    if (g->Fit(f, FitOption()) != 0) {
        f->SetParameters(par.data());
        f->SetChisquare(converged ? best : best_any);
    }
    g->GetListOfFunctions()->Clear();   // the TF1 is the product; a graph copy could differ from it
    return converged ? 0 : any_status;
}

// DEFAULT-form fit (MakeDefaultTF1) from a grid of starts, identical to the study fit that selected the form (D41/R15,
// alt_fit_study Kind::ExpUWL): P {0.6, 0.75, 0.9, 1.0} x x0 {4.5, 3, 4, 5} x w {0.3, 0.7} x b {0, -0.05} x lambda
// {1, 3, 8, 20}, d = 0 (a start above a limit is moved inside it by Minuit). Lowest chi2 among converged fits (else the
// lowest-chi2 fit, status returned); the graph keeps no stored function.
inline int FitBestDefault(TGraphAsymmErrors* g, TF1* f)
{
    if (!IsDefaultForm(f)) throw std::runtime_error(std::string("Mu4FineQEta::FitBestDefault: not the default form: ") + f->GetName());
    double best = std::numeric_limits<double>::max(), best_any = best;
    std::vector<double> best_par, any_par;
    int any_status = -1;
    for (double P : {0.6, 0.75, 0.9, 1.0})
        for (double x0 : {4.5, 3., 4., 5.})
            for (double w : {0.3, 0.7})
                for (double b : {0.0, -0.05})
                  for (double lam : {1., 3., 8., 20.}) {
                    f->SetParameters(P, x0, w, b, 0., lam);
                    const int st = g->Fit(f, (std::string(FitOption()) + "N").c_str());
                    const double chi2 = f->GetChisquare();
                    if (st == 0 && chi2 < best) { best = chi2; best_par.assign(f->GetParameters(), f->GetParameters() + f->GetNpar()); }
                    if (chi2 < best_any) { best_any = chi2; any_status = st; any_par.assign(f->GetParameters(), f->GetParameters() + f->GetNpar()); }
                }
    const bool converged = !best_par.empty();
    const std::vector<double>& par = converged ? best_par : any_par;
    f->SetParameters(par.data());
    if (g->Fit(f, FitOption()) != 0) { f->SetParameters(par.data()); f->SetChisquare(converged ? best : best_any); }
    g->GetListOfFunctions()->Clear();
    return converged ? 0 : any_status;
}

}  // namespace Mu4FineQEta

#endif  // MU4_FINE_Q_ETA_H
