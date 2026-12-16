// Configuration QA of the Pythia8 + HIJING-overlay Pb+Pb-2024 FULL production (DIAGNOSIS plots,
// exempt from /review-plot; not a result). Tracking doc:
// docs/tracking/hijing_overlay_pbpb24_full_sample_ntp_qa.md (Physics Procedure §1-§8, D1-D6).
//
// Purpose: expose a production MISCONFIGURATION of any DSID dimension -- pT-hat slice, isospin beam,
// HIJING impact parameter b, pinned vertex (z grid; x = -0.7, y = -0.6 mm) -- the way the "12+"
// b = 0 fm sample was found.
//
// INPUT = ntuple-processing OUTPUT only (provenance rule): config-set NTP pair files
//   set A = b0to12p (b 0-5 / 5-9 / 9-12 / > 12 fm, 20 configs; set B "12+" = obsolete b = 0 production, retired 2026-12-16);
//   trees event_tree, cfgset_counts, muon_pair_tree_sign{1,2}. Data (d0/z0 only): Pb+Pb 2024
//   nominal pair trees (IP cut already applied there -> compared inside the +-2 mm window only).
// The sign trees are split by TRUTH charge (PythiaAlgCoreT::FillMuonPairTreePythia), so both are
// chained and every selection states its sign flag explicitly (truth_same_sign / reco same_sign).
//
// Weights (§3): weight = sigma*eff_filt(e8599) * r_iso / N(beam, slice) * w_z. Combined-z plots use
// it as is (D1); per-z-config plots divide w_z out (weight / w_vtxz) so each z config is shown as
// produced. Set A = all b of b0to12p, normalized per (beam, slice, b) with 1/4 each (D25; 2026-12-16).
//
// Run:  source /usatlas/u/yuhanguo/setup.sh
//       cd Analysis/plotting_codes/overlay_full_sample_qa
//       root -l -b -q 'plot_overlay_full_qa_kinematics.C+'                        # production files
//       root -l -b -q 'plot_overlay_full_qa_kinematics.C+("a1.root,a2.root","","<outdir>")'  # dev
// Arguments: comma-separated set-A files (>= 1 must exist), set-B files (missing -> skipped with a
// message), output base (must be under the data plot area), with_data (d0/z0 data comparison).
//
// Outputs (PNG + CSV) in <outdir>/{vertex,impact_parameter,pair_pt,truth_mass,other}/.
// NOT produced: the pT-hat distribution -- `pTHat` is not filled on the fullsim NTP path (0 for every
// pair) and event_tree carries none; needs an NTP change (reported in the tracking doc).

#include <ROOT/RDataFrame.hxx>
#include <TCanvas.h>
#include <TChain.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <THStack.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TLine.h>
#include <TPad.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TROOT.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <map>
#include <memory>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "../../MuonObjectsParamsAndHelpers/ParamsSet.h"
#include "../../MuonObjectsParamsAndHelpers/FullSimSampleType.h"
#include "../../MuonObjectsParamsAndHelpers/muon_pair_enums_MC.h"

namespace ovqa {

using RNode = ROOT::RDF::RNode;
template <class T> using RPtr = ROOT::RDF::RResultPtr<T>;

const std::string kPlotArea = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/";
const std::string kOutBase  = kPlotArea + "hijing_overlay_full_sample_qa/";
const std::string kMCDir    = "/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_hijing_overlay_full_sample/";
const std::string kSetA     = kMCDir + "muon_pairs_pythia_fullsim_hijing_overlay_pbpb24_no_data_resonance_cuts_cfgset_b0to12p.root";
const std::string kSetB     = "";   // set B ("12+" = the obsolete b = 0 production) retired 2026-12-16: b > 12 fm is in set A (b0to12p)
const std::string kDataDir  = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/pbpb_2024/";
const std::vector<std::string> kDataFiles = {
    kDataDir + "muon_pairs_pbpb_2024_part1_single_mu4_mindR_0_02.root",
    kDataDir + "muon_pairs_pbpb_2024_part2_single_mu4_mindR_0_02.root"};

// Production-grid LABELS (not binnings). Slice edges = PythiaAlgCoreT.c InitParams fullsim branch
// (kinRanges {8,14,24,40,70,125,300}); beam order = PythiaAlgCoreT.c beam_names; r_iso = the
// nominal_beam_ratio 4:6:6:9 / 25 (PythiaAlgCoreT.c:464-467). Pinned x, y = the request values
// (FullSimSampleType.h grid comment: x = -0.7, y = -0.6 mm always).
const std::vector<int>         kSliceEdges = {8, 14, 24, 40, 70, 125, 300};
const std::vector<std::string> kBeams      = {"pp", "pn", "np", "nn"};
const std::vector<double>      kRIso       = {4. / 25., 6. / 25., 6. / 25., 9. / 25.};
const double kVtxXmm = -0.7, kVtxYmm = -0.6;
const int    kNoVtx  = 1000000;  // NTP sentinel 1e6 for "no reco vertex"
// truth-mass axis = minv_zoomin of RDFBasedHistFilling/var1D_pythia_truth.json (50 bins, 0-4 GeV),
// as in plotting_codes/pythia_plotting_codes/plot_truth_mass_window_motivation.cxx
const int kNbinsM = 50; const double kMmin = 0., kMmax = 4.;
// 50-80 % is shown only with at least this many unweighted MC signal-region pairs (§4: "only if
// populated with usable statistics").
const long kMinEntries5080 = 200;

const std::vector<int> kColors = {kBlack, kRed + 1, kBlue + 1, kGreen + 2, kOrange + 7, kMagenta + 1, kCyan + 2, kGray + 2};

std::string SliceLabel(int k) { return Form("#hat{p}_{T} %d-%d GeV", kSliceEdges.at(k), kSliceEdges.at(k + 1)); }
std::string ZLabel(int iz)    { return Form("z = %.1f mm", OverlayPbPb24VtxZmm().at(iz)); }
std::string BLabel(int ib)    { return OverlayPbPb24BLabels().at(ib); }

std::vector<std::string> SplitList(const std::string& s) {
    std::vector<std::string> v; std::stringstream ss(s); std::string x;
    while (std::getline(ss, x, ',')) if (!x.empty()) v.push_back(x);
    return v;
}
bool FileHas(const std::string& f, const char* key) {
    std::unique_ptr<TFile> tf(TFile::Open(f.c_str(), "READ"));
    return tf && !tf->IsZombie() && tf->Get(key);
}
std::vector<std::string> Existing(const std::vector<std::string>& in, const char* what) {
    std::vector<std::string> out;
    for (const auto& f : in) {
        if (!gSystem->AccessPathName(f.c_str()) && FileHas(f, "event_tree")) out.push_back(f);
        else printf("[ovqa] %s file absent or without event_tree -> skipped: %s\n", what, f.c_str());
    }
    return out;
}
std::unique_ptr<TChain> Chain(const std::vector<std::string>& files, const std::vector<std::string>& trees) {
    auto ch = std::make_unique<TChain>("ovqa_chain");
    for (const auto& f : files) for (const auto& t : trees) ch->Add((f + "/" + t).c_str());
    return ch;
}

// ---- centrality classes (§4): ParamsSet::ctrbins {0,5,10,20,30,50,80} with the 5 % edge merged
// away (user's QA classes 0-10/10-20/20-30/30-50/50-80) -- edges read, never retyped.
std::vector<std::pair<int,int>> CentClasses() {
    std::vector<int> e;
    for (int x : ParamsSet::ctrbins) if (x != 5) e.push_back(x);
    std::vector<std::pair<int,int>> v;
    for (size_t i = 0; i + 1 < e.size(); ++i) v.push_back({e[i], e[i + 1]});
    return v;
}
std::string CentExpr(const std::pair<int,int>& c, const std::string& col = "avg_centrality") {
    return Form("%s >= %d && %s < %d", col.c_str(), c.first, col.c_str(), c.second);
}
std::string CentLabel(const std::pair<int,int>& c) { return Form("%d-%d %%", c.first, c.second); }

// ---- selections, all from the ParamsSet single sources ----
// Truth "signal fiducial minus the mass window" (D4): both truth muons pT >= 4.5, |eta| <= 2.4,
// detector-gap cut on truth q*eta (both legs), truth pair pT > 9, |truth eta^pair| < 2.2.
std::string TruthFidNoMass() {
    return ParamsSet::SingleMuTruthPtCutExpr("m1.truth_pt", "m2.truth_pt") + " && "
         + ParamsSet::SingleMuTruthEtaCutExpr("m1.truth_eta", "m2.truth_eta") + " && "
         + ParamsSet::FiducialGapCutExpr("m1.truth_charge * m1.truth_eta") + " && "
         + ParamsSet::FiducialGapCutExpr("m2.truth_charge * m2.truth_eta") + " && "
         + ParamsSet::SignalPairPtCutExpr("truth_pair_pt") + " && "
         + ParamsSet::PairFiducialEtaCutExpr("truth_pair_eta");
}
// Truth signal fiducial: + truth mass window, opposite truth sign.
std::string TruthSignal() { return TruthFidNoMass() + " && " + ParamsSet::SignalMinvCutExpr("truth_minv") + " && !truth_same_sign"; }
// Reco signal region = RDFBasedHistFillingPbPb::FillHistogramsCrossx (signal_cuts + centrality
// acceptance [ctrbins.front, ctrbins.back)) on reco OS pairs; WP flag supplied by the caller.
std::string RecoSignalKinematics() {
    return ParamsSet::SignalMinvCutExpr("minv") + " && "
         + ParamsSet::SignalPairPtCutExpr("pair_pt") + " && "
         + ParamsSet::FiducialGapCutExpr("m1.charge * m1.eta") + " && "
         + ParamsSet::FiducialGapCutExpr("m2.charge * m2.eta") + " && "
         + ParamsSet::PairFiducialEtaCutExpr("pair_eta") + " && !same_sign"
         + " && avg_centrality >= " + std::to_string(ParamsSet::ctrbins.front())
         + " && avg_centrality < " + std::to_string(ParamsSet::ctrbins.back());
}
// N-1 (IP removed) EXACT mirror of PythiaFullSimExtras::PassMuonMediumCuts + Tight (quality & 16),
// overlay = primary-vertex IP form, turn_on_track_charge = false, reco pT threshold
// fullsim_reco_mu_pt_min = 4.5 (pair mode). Validated in-macro: TightNoIP && IP == stored pass_tight.
std::string TightNoIP(const std::string& m) {
    ParamsSet pms;
    return Form("(%s.reco_match && (%s.quality & 1) != 0 && (%s.quality & 8) != 0 && (%s.quality & 32) != 0"
                " && (%s.quality & 256) != 0 && (%s.quality & 16) != 0 && !(fabs(%s.eta) > %g)"
                " && !(%s.pt < %g) && !(%s.dP_overP > (float)%.9g))",
                m.c_str(), m.c_str(), m.c_str(), m.c_str(), m.c_str(), m.c_str(), m.c_str(),
                ParamsSet::SINGLE_MU_ETA_MAX, m.c_str(), ParamsSet::SINGLE_MU_PT_MIN, m.c_str(),
                pms.deltaP_overP_thrsh);
}
std::string Z0SinTheta(const std::string& m) { return Form("(%s.z0 * sin(2.0 * atan(exp(-%s.eta))))", m.c_str(), m.c_str()); }
std::string PassIP(const std::string& m) {
    ParamsSet pms;
    return Form("(!(fabs(%s.d0) >= (float)%.9g) && !(fabs%s >= (float)%.9g))", m.c_str(), pms.d0cut, Z0SinTheta(m).c_str(), pms.z0cut);
}

// ---- drawing helpers ----
void Style() {
    gStyle->SetOptStat(0); gStyle->SetOptTitle(0);
    gStyle->SetPadTickX(1); gStyle->SetPadTickY(1);
    gStyle->SetLegendBorderSize(0); gStyle->SetLegendFillColor(0);
    gStyle->SetPaintTextFormat(".0f");
    TH1::SetDefaultSumw2(true);
}
void Header(const std::string& l2 = "") {
    TLatex t; t.SetNDC(); t.SetTextFont(43); t.SetTextSize(14);
    t.DrawLatex(gPad->GetLeftMargin(), 0.93, "Pythia8 + HIJING overlay, Pb+Pb 2024 MC");
    if (!l2.empty()) { t.SetTextAlign(31); t.DrawLatex(1 - gPad->GetRightMargin(), 0.93, l2.c_str()); }
}
// unit-area differential shape: (1/N) dN/dx
void AreaNorm(TH1* h) { const double I = h->Integral(); if (I > 0) h->Scale(1. / I, "width"); }
void Diff(TH1* h)     { h->Scale(1., "width"); }
void StyleH(TH1* h, int i, bool marker = false) {
    const int c = kColors[i % kColors.size()];
    h->SetLineColor(c); h->SetMarkerColor(c); h->SetLineWidth(2);
    if (marker) { h->SetMarkerStyle(20); h->SetMarkerSize(0.8); }
}
double MaxOf(const std::vector<TH1*>& hs) {
    double m = 0; for (auto* h : hs) if (h) m = std::max(m, h->GetBinContent(h->GetMaximumBin()) + h->GetBinError(h->GetMaximumBin()));
    return m;
}
double MinPosOf(const std::vector<TH1*>& hs) {
    double m = 1e300;
    for (auto* h : hs) if (h) for (int i = 1; i <= h->GetNbinsX(); ++i) if (h->GetBinContent(i) > 0) m = std::min(m, h->GetBinContent(i));
    return m < 1e300 ? m : 1e-6;
}
int NCols(int n) { return n <= 3 ? n : (int)std::ceil(std::sqrt((double)n)); }
int NRows(int n) { const int c = NCols(n); return (n + c - 1) / c; }
TCanvas* Grid(const std::string& name, int n, int w = 520, int h = 440) {
    auto* c = new TCanvas(name.c_str(), "", w * NCols(n), h * NRows(n));
    c->Divide(NCols(n), NRows(n));
    return c;
}
void Save(TCanvas* c, const std::string& path) { c->SaveAs(path.c_str()); delete c; }

// Overlaid series in the current pad (y range auto; logy only where the caller justifies it).
void DrawOverlay(const std::vector<TH1*>& hs, const std::vector<std::string>& labels, const std::string& xt,
                 const std::string& yt, bool logy, bool logx = false, const std::string& head = "",
                 double lx1 = 0.55, double ly1 = 0.60) {
    gPad->SetLeftMargin(0.15); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.09);
    gPad->SetLogy(logy); gPad->SetLogx(logx);
    TH1* first = nullptr;
    for (auto* h : hs) if (h) { first = h; break; }
    if (!first) return;
    const double mx = MaxOf(hs);
    first->SetMaximum(logy ? mx * 20 : mx * 1.35);
    if (logy) first->SetMinimum(MinPosOf(hs) * 0.3); else first->SetMinimum(0);
    first->GetXaxis()->SetTitle(xt.c_str()); first->GetYaxis()->SetTitle(yt.c_str());
    first->GetXaxis()->SetTitleSize(0.05); first->GetYaxis()->SetTitleSize(0.05);
    first->GetYaxis()->SetTitleOffset(1.4);
    if (logx) first->GetXaxis()->SetMoreLogLabels();
    auto opt = [](TH1* h) { return std::string(h->GetMarkerStyle() >= 20 ? "pe" : "hist e"); };
    first->Draw(opt(first).c_str());
    for (auto* h : hs) if (h && h != first) h->Draw((opt(h) + " same").c_str());
    auto* leg = new TLegend(lx1, ly1, 0.93, 0.89);
    leg->SetTextFont(43); leg->SetTextSize(13);
    if (!head.empty()) leg->SetHeader(head.c_str());   // panel label (z config, b, centrality, ...)
    for (size_t i = 0; i < hs.size(); ++i) if (hs[i]) leg->AddEntry(hs[i], labels[i].c_str(), hs[i]->GetMarkerStyle() >= 20 ? "pe" : "l");
    leg->Draw();
    Header();
}
// Spectrum (top) + ratio of every series to `ref` (bottom). `ref` is drawn as the first series.
void DrawWithRatio(TCanvas* c, TH1* ref, const std::string& ref_label, const std::vector<TH1*>& hs,
                   const std::vector<std::string>& labels, const std::string& xt, const std::string& yt,
                   const std::string& rt, bool logy, bool logx, const std::string& head = "",
                   const std::vector<TH1*>* refs = nullptr) {   // refs[i]: reference matched to hs[i] (same cells)
    c->cd();
    auto* p1 = new TPad("p1", "", 0, 0.32, 1, 1); p1->SetBottomMargin(0.02); p1->Draw();
    auto* p2 = new TPad("p2", "", 0, 0, 1, 0.32); p2->SetTopMargin(0.03); p2->SetBottomMargin(0.32); p2->Draw();
    p1->cd();
    std::vector<TH1*> all = {ref}; all.insert(all.end(), hs.begin(), hs.end());
    std::vector<std::string> lab = {ref_label}; lab.insert(lab.end(), labels.begin(), labels.end());
    DrawOverlay(all, lab, "", yt, logy, logx, head);
    ref->GetXaxis()->SetLabelSize(0);
    p2->cd(); p2->SetLeftMargin(0.15); p2->SetLogx(logx); p2->SetGridy();
    bool first = true;
    for (size_t i = 0; i < hs.size(); ++i) {
        if (!hs[i]) continue;
        auto* r = (TH1*)hs[i]->Clone(Form("%s_ratio", hs[i]->GetName()));
        r->Divide(refs ? refs->at(i) : ref);
        r->SetMinimum(0.0); r->SetMaximum(2.0);
        r->GetXaxis()->SetTitle(xt.c_str()); r->GetYaxis()->SetTitle(rt.c_str());
        r->GetXaxis()->SetTitleSize(0.11); r->GetXaxis()->SetLabelSize(0.10);
        r->GetYaxis()->SetTitleSize(0.10); r->GetYaxis()->SetLabelSize(0.09); r->GetYaxis()->SetTitleOffset(0.6);
        r->GetYaxis()->SetNdivisions(505);
        if (logx) r->GetXaxis()->SetMoreLogLabels();
        r->Draw(first ? "hist e" : "hist e same"); first = false;
    }
    if (!first) {
        auto* l = new TLine(ref->GetXaxis()->GetXmin(), 1, ref->GetXaxis()->GetXmax(), 1);
        l->SetLineStyle(2); l->Draw();
    }
}

}  // namespace ovqa

void plot_overlay_full_qa_kinematics(const std::string& setA_files = ovqa::kSetA,
                                     const std::string& setB_files = ovqa::kSetB,
                                     std::string outdir = ovqa::kOutBase,
                                     bool with_data = true) {
    using namespace ovqa;
    // ---- output location guard (BLOCKING rule: data area only) ----
    if (outdir.empty() || outdir[0] != '/' || outdir.compare(0, kPlotArea.size(), kPlotArea) != 0)
        throw std::runtime_error("plot_overlay_full_qa_kinematics: outdir must be an absolute path under " + kPlotArea + " (got '" + outdir + "')");
    if (outdir.back() != '/') outdir += "/";
    const std::vector<std::string> subdirs = {"vertex", "impact_parameter", "pair_pt", "truth_mass", "other"};
    for (const auto& s : subdirs) gSystem->mkdir((outdir + s).c_str(), true);
    auto out = [&](const std::string& sub, const std::string& f) { return outdir + sub + "/" + f; };

    Style();
    gROOT->SetBatch(true);
    ROOT::EnableImplicitMT();

    const auto filesA = Existing(SplitList(setA_files), "set A");
    if (filesA.empty()) throw std::runtime_error("plot_overlay_full_qa_kinematics: no set-A file found");
    if (!setB_files.empty()) throw std::runtime_error("plot_overlay_full_qa_kinematics: set B (\"12+\" = obsolete b = 0 production) is retired; b > 12 fm is part of set A (b0to12p, 2026-12-16)");
    const std::vector<std::string> filesB;
    std::vector<std::string> filesAB = filesA; filesAB.insert(filesAB.end(), filesB.begin(), filesB.end());

    ParamsSet pms;
    const auto& ptb = pms.pair_pt_coarse_bins;        // canonical pair-pT axis (BLOCKING: single source)
    const int nptb = ParamsSet::N_COARSE_PAIR_PT_BINS;
    const int nZ = (int)OverlayPbPb24VtxZmm().size();
    const int nB = (int)OverlayPbPb24BTags().size();   // 4 (index 3 = b > 12 fm)
    const int nK = (int)kSliceEdges.size() - 1;
    const int nBeam = (int)kBeams.size();
    const auto cents = CentClasses();

    // ======================= event_tree =======================
    auto chEv = Chain(filesAB, {"event_tree"});
    ROOT::RDataFrame dfEv0(*chEv);
    // set membership is checked, not assumed: set A (b0to12p) holds b in {0,1,2,3} (3 = b > 12 fm, re-merged regenerated 12+)
    {
        auto chA = Chain(filesA, {"event_tree"}); ROOT::RDataFrame dA(*chA);
        const auto nbad = *dA.Filter("cfg_b < 0 || cfg_b > 3").Count();
        if (nbad) throw std::runtime_error(Form("set A event_tree has %llu events with cfg_b outside {0,1,2,3}", nbad));
        if (!filesB.empty()) {
            auto chB = Chain(filesB, {"event_tree"}); ROOT::RDataFrame dB(*chB);
            const auto nbadB = *dB.Filter("cfg_b != 3").Count();
            if (nbadB) throw std::runtime_error(Form("set B event_tree has %llu events with cfg_b != 3", nbadB));
        }
        const auto nw0 = *dfEv0.Filter("!(w_vtxz > 0)").Count();
        if (nw0) throw std::runtime_error(Form("event_tree: %llu events with w_vtxz <= 0", nw0));
    }
    auto dfEv = dfEv0.Define("w_noz", "(double)weight / (double)w_vtxz").Define("w_d", "(double)weight")
                     .Define("has_vtx", Form("n_vtx > 0 && fabs(vtx_z) < %d", kNoVtx / 2))
                     .Define("z_pin", [](int iz) { return OverlayPbPb24VtxZmm().at(iz); }, {"cfg_vtxz"})
                     .Define("dz_reco_pin", "vtx_z - z_pin").Define("dz_truth_pin", "truth_vtx_z - z_pin")
                     .Define("dz_reco_truth", "(double)vtx_z - (double)truth_vtx_z")
                     .Define("vtx_x_d", "(double)vtx_x").Define("vtx_y_d", "(double)vtx_y");
    auto evV = dfEv.Filter("has_vtx");

    // ---- vertex (a,c,d) per (z, b): reco z, truth z - pinned, x, y, reco - truth; no w_z ----
    struct ZB { RPtr<TH1D> rz, tz, x, y, res; RPtr<ULong64_t> n, nv; RPtr<double> tzmin, tzmax, mx, my, mz, sx, sy, sz, nfar; };
    std::map<std::pair<int,int>, ZB> zb;
    for (int iz = 0; iz < nZ; ++iz) for (int ib = 0; ib < nB; ++ib) {
        const double zp = OverlayPbPb24VtxZmm()[iz];
        auto d  = dfEv.Filter(Form("cfg_vtxz == %d && cfg_b == %d", iz, ib));
        auto dv = d.Filter("has_vtx");
        ZB r;
        const std::string t = Form("z%d_b%d", iz, ib);
        r.rz  = dv.Histo1D({("h_rz_" + t).c_str(), "", 100, zp - 0.25, zp + 0.25}, "vtx_z", "w_noz");
        r.tz  = d.Histo1D({("h_tz_" + t).c_str(), "", 100, -0.05, 0.05}, "dz_truth_pin", "w_noz");
        r.x   = dv.Histo1D({("h_x_" + t).c_str(), "", 100, kVtxXmm - 0.1, kVtxXmm + 0.1}, "vtx_x", "w_noz");
        r.y   = dv.Histo1D({("h_y_" + t).c_str(), "", 100, kVtxYmm - 0.1, kVtxYmm + 0.1}, "vtx_y", "w_noz");
        r.res = dv.Histo1D({("h_res_" + t).c_str(), "", 100, -0.1, 0.1}, "dz_reco_truth", "w_noz");
        r.n = d.Count(); r.nv = dv.Count();
        r.tzmin = d.Min<double>("dz_truth_pin"); r.tzmax = d.Max<double>("dz_truth_pin");
        r.mx = dv.Mean<double>("vtx_x_d"); r.my = dv.Mean<double>("vtx_y_d"); r.mz = dv.Mean<double>("dz_reco_pin");
        r.sx = dv.StdDev<double>("vtx_x_d"); r.sy = dv.StdDev<double>("vtx_y_d"); r.sz = dv.StdDev<double>("dz_reco_truth");
        r.nfar = dv.Define("far", "fabs(dz_reco_truth) > 1.0 ? 1.0 : 0.0").Sum<double>("far");
        zb[{iz, ib}] = r;
    }
    // ---- vertex (b): combined reco z over the 5 z points, set A, w_z applied ----
    std::vector<RPtr<TH1D>> hz_comb;
    for (int iz = 0; iz < nZ; ++iz)
        hz_comb.push_back(evV.Filter(Form("cfg_vtxz == %d", iz)).Histo1D({Form("h_zcomb_%d", iz), "", 180, -90., 90.}, "vtx_z", "weight"));
    std::vector<std::vector<RPtr<double>>> wsum_zb(nB, std::vector<RPtr<double>>(nZ));
    for (int ib = 0; ib < nB; ++ib) for (int iz = 0; iz < nZ; ++iz)
        wsum_zb[ib][iz] = dfEv.Filter(Form("cfg_b == %d && cfg_vtxz == %d", ib, iz)).Sum<double>("w_d");
    // ---- impact_parameter: centrality & FCal per b (w_z applied; each b its own series) ----
    std::vector<RPtr<TH1D>> hcent_b, hfcal_b;
    for (int ib = 0; ib < nB; ++ib) {
        auto d = dfEv.Filter(Form("cfg_b == %d", ib));
        hcent_b.push_back(d.Histo1D({Form("h_cent_b%d", ib), "", 101, -1.5, 99.5}, "centrality", "weight"));
        hfcal_b.push_back(d.Histo1D({Form("h_fcal_b%d", ib), "", 130, -0.1, 6.4}, "FCal_Et", "weight"));
    }
    // ---- other: per-beam fractions (set A) ----
    std::vector<RPtr<double>> wbeam; std::vector<RPtr<ULong64_t>> nbeam;
    for (int ibm = 0; ibm < nBeam; ++ibm) {
        auto d = dfEv.Filter(Form("beam == %d", ibm));
        wbeam.push_back(d.Sum<double>("w_d")); nbeam.push_back(d.Count());
    }
    // processed events per (kin, beam, z, b) for the cfgset_counts cross-check: one unweighted
    // histogram over the flattened cell index (one JIT expression instead of 480 filters)
    auto CellIdx = [&](int k, int bm, int z, int b) { return ((k * nBeam + bm) * nZ + z) * nB + b; };
    const int nCell = nK * nBeam * nZ * nB;
    auto hproc = dfEv.Define("cell", Form("((kin * %d + beam) * %d + cfg_vtxz) * %d + cfg_b", nBeam, nZ, nB))
                     .Histo1D({"h_proc", "", nCell, -0.5, nCell - 0.5}, "cell");

    // ======================= pair trees (sign1 + sign2) =======================
    auto chP = Chain(filesAB, {"muon_pair_tree_sign2", "muon_pair_tree_sign1"});
    ROOT::RDataFrame dfP0(*chP);
    RNode dfP = dfP0.Define("cfg_b", "m1.ev_cfg_b").Define("cfg_z", "m1.ev_cfg_vtxz")
                   .Define("beam", "m1.ev_beam").Define("kin", "m1.ev_kin")
                   .Define("w_noz", "weight / (double)m1.ev_w_vtxz");
    // ---- PER-SUBSET RENORMALIZATION (fix 2026-11-09, main agent) ----
    // `weight` = sigma*eps*r_iso / N(kin, beam over the whole SET) * w_z. While the production is only partly
    // farmed, the b and z subsets cover DIFFERENT (kin, beam) cells with different event shares, so a subset's
    // raw-weight spectrum is a slice-mixture artifact (seen: b 5-9 at 0.25 x b 0-5 above 50 GeV). A subset S is
    // therefore renormalized cell by cell, w_S = weight * N_set(kin, beam) / N_S(kin, beam), so every covered
    // (kin, beam) cell carries sigma*eps*r_iso, and it is compared to a reference built from the SAME cells only.
    // Counts from cfgset_counts (events chained per kin, beam, z, b).
    struct Cnt { double v[8][4][8][4] = {}; };
    auto cntA = std::make_shared<Cnt>(), cntB = std::make_shared<Cnt>();
    auto fillCnt = [&](const std::vector<std::string>& fl, Cnt& C) {
        std::vector<std::string> cf; for (const auto& f : fl) if (FileHas(f, "cfgset_counts")) cf.push_back(f);
        if (cf.size() != fl.size()) throw std::runtime_error("per-subset renormalization needs cfgset_counts in every input file");
        if (cf.empty()) return;
        auto ch = Chain(cf, {"cfgset_counts"});
        Int_t k, b, z, ib; Long64_t n;
        ch->SetBranchAddress("kin", &k); ch->SetBranchAddress("beam", &b); ch->SetBranchAddress("cfg_vtxz", &z);
        ch->SetBranchAddress("cfg_b", &ib); ch->SetBranchAddress("n_events", &n);
        for (Long64_t i = 0; i < ch->GetEntries(); ++i) { ch->GetEntry(i); C.v[k][b][z][ib] += n; }
    };
    fillCnt(filesA, *cntA); fillCnt(filesB, *cntB);
    auto Nset = [](const Cnt& C, int k, int bm) { double s = 0; for (int z = 0; z < 8; ++z) for (int b = 0; b < 4; ++b) s += C.v[k][bm][z][b]; return s; };
    auto Nb   = [](const Cnt& C, int k, int bm, int ib) { double s = 0; for (int z = 0; z < 8; ++z) s += C.v[k][bm][z][ib]; return s; };
    auto Nz   = [](const Cnt& C, int k, int bm, int iz) { double s = 0; for (int b = 0; b < 4; ++b) s += C.v[k][bm][iz][b]; return s; };
    dfP = dfP.Define("w_bnorm", [cntA, cntB, Nset, Nb](double w, int k, int bm, int ib) {
                  const Cnt& C = *cntA;
                  const double ns = Nb(C, k, bm, ib);
                  return ns > 0 ? w * Nset(C, k, bm) / ns : 0.; }, {"weight", "kin", "beam", "cfg_b"})
             .Define("w_znorm", [cntA, Nset, Nz](double w, int k, int bm, int iz) {
                  const double ns = Nz(*cntA, k, bm, iz);
                  return ns > 0 ? w * Nset(*cntA, k, bm) / ns : 0.; }, {"w_noz", "kin", "beam", "cfg_z"});
    // (kin, beam) cell membership of a b / z subset (set A counts for b 0-2 and z; set B for b = 3)
    auto inCellsB = [cntA, Nb](int ib) { return [cntA, Nb, ib](int k, int bm) { return Nb(*cntA, k, bm, ib) > 0; }; };
    auto inCellsZ = [cntA, Nz](int iz) { return [cntA, Nz, iz](int k, int bm) { return Nz(*cntA, k, bm, iz) > 0; }; };
    for (int ib = 0; ib < 4; ++ib) { int nc = 0; for (int k = 0; k < 6; ++k) for (int bm = 0; bm < 4; ++bm) nc += Nb(*cntA, k, bm, ib) > 0; printf("[ovqa] b subset %d covers %d of 24 (slice, beam) cells\n", ib, nc); }
    for (int iz = 0; iz < 5; ++iz) { int nc = 0; for (int k = 0; k < 6; ++k) for (int bm = 0; bm < 4; ++bm) nc += Nz(*cntA, k, bm, iz) > 0; printf("[ovqa] z subset %d covers %d of 24 (slice, beam) cells (set A)\n", iz, nc); }
    // N-1 mirror validation: TightNoIP && IP must reproduce the stored pass_tight for every matched leg
    for (const char* m : {"m1", "m2"}) {
        const std::string expr = Form("%s.reco_match && ((%s && %s) != %s.pass_tight)", m, TightNoIP(m).c_str(), PassIP(m).c_str(), m);
        const auto nmis = *dfP.Filter(expr).Count();
        if (nmis) throw std::runtime_error(Form("N-1 mirror of PassMuonMediumCuts disagrees with stored %s.pass_tight for %llu legs", m, nmis));
    }
    printf("[ovqa] N-1 mirror validated: (TightNoIP && IP) == stored pass_tight on every matched leg.\n");

    auto tSig  = dfP.Filter(TruthSignal(), "truth signal fiducial");
    auto tSigA = tSig;   // all b of set A (b0to12p incl. b > 12 fm since 2026-12-16)
    auto tFid  = dfP.Filter(TruthFidNoMass(), "truth fiducial, no mass window");
    const std::string recoSig = RecoSignalKinematics();
    auto rSig  = dfP.Filter("m1.reco_match && m2.reco_match && pair_pass_tight && " + recoSig, "reco Tight signal region");
    auto rN1   = dfP.Filter("m1.reco_match && m2.reco_match && " + TightNoIP("m1") + " && " + TightNoIP("m2") + " && " + recoSig, "reco Tight N-1");
    auto legs = [&](RNode d) {
        return d.Define("d0_legs", "ROOT::RVec<float>{m1.d0, m2.d0}")
                .Define("z0s_legs", "ROOT::RVec<float>{(float)" + Z0SinTheta("m1") + ", (float)" + Z0SinTheta("m2") + "}")
                .Define("w_legs", "ROOT::RVec<double>{weight, weight}");
    };

    // pair_pt/: truth signal pair pT, set A: sum, per slice, per z (no w_z), per beam; per b (A+B)
    const std::string tpt = "truth_pair_pt";
    auto H = [&](RNode d, const std::string& n, const char* col, const char* w) {
        return d.Histo1D({n.c_str(), "", nptb, ptb.data()}, col, w);
    };
    auto htpt_sum = H(tSigA, "h_tpt_sum", tpt.c_str(), "weight");
    std::vector<RPtr<TH1D>> htpt_k, htpt_z, htpt_beam, htpt_b;
    for (int k = 0; k < nK; ++k)   htpt_k.push_back(H(tSigA.Filter(Form("kin == %d", k)), Form("h_tpt_k%d", k), tpt.c_str(), "weight"));
    std::vector<RPtr<TH1D>> htpt_zref, htpt_bref;
    for (int iz = 0; iz < nZ; ++iz) {
        htpt_z.push_back(H(tSigA.Filter(Form("cfg_z == %d", iz)), Form("h_tpt_z%d", iz), tpt.c_str(), "w_znorm"));
        htpt_zref.push_back(H(tSigA.Filter(inCellsZ(iz), {"kin", "beam"}), Form("h_tpt_zref%d", iz), tpt.c_str(), "weight"));
    }
    for (int ibm = 0; ibm < nBeam; ++ibm) htpt_beam.push_back(H(tSigA.Filter(Form("beam == %d", ibm)), Form("h_tpt_beam%d", ibm), tpt.c_str(), "weight"));
    for (int ib = 0; ib < nB; ++ib) {
        htpt_b.push_back(H(tSig.Filter(Form("cfg_b == %d", ib)), Form("h_tpt_b%d", ib), tpt.c_str(), "w_bnorm"));
        // reference = set A (all b) on the same (slice, beam) cells
        htpt_bref.push_back(H(tSigA.Filter(inCellsB(ib), {"kin", "beam"}), Form("h_tpt_bref%d", ib), tpt.c_str(), "weight"));
    }
    // reco signal pair pT in centrality classes: sum + per slice
    std::vector<RPtr<TH1D>> hrpt_c; std::vector<std::vector<RPtr<TH1D>>> hrpt_ck(cents.size());
    std::vector<RPtr<ULong64_t>> nrsig_c;
    for (size_t ic = 0; ic < cents.size(); ++ic) {
        auto d = rSig.Filter(CentExpr(cents[ic]));
        hrpt_c.push_back(H(d, Form("h_rpt_c%zu", ic), "pair_pt", "weight"));
        nrsig_c.push_back(d.Count());
        for (int k = 0; k < nK; ++k) hrpt_ck[ic].push_back(H(d.Filter(Form("kin == %d", k)), Form("h_rpt_c%zu_k%d", ic, k), "pair_pt", "weight"));
    }
    // vertex (e,f): muon d0 / z0 sin(theta), MC Tight signal region and N-1, per centrality class
    std::vector<RPtr<TH1D>> hd0_mc, hz0_mc, hd0_n1, hz0_n1;
    for (size_t ic = 0; ic < cents.size(); ++ic) {
        auto d = legs(rSig.Filter(CentExpr(cents[ic])));
        hd0_mc.push_back(d.Histo1D({Form("h_d0_mc_c%zu", ic), "", 80, -2., 2.}, "d0_legs", "w_legs"));
        hz0_mc.push_back(d.Histo1D({Form("h_z0_mc_c%zu", ic), "", 80, -2., 2.}, "z0s_legs", "w_legs"));
        auto n = legs(rN1.Filter(CentExpr(cents[ic])));
        hd0_n1.push_back(n.Histo1D({Form("h_d0_n1_c%zu", ic), "", 100, -5., 5.}, "d0_legs", "w_legs"));
        hz0_n1.push_back(n.Histo1D({Form("h_z0_n1_c%zu", ic), "", 100, -10., 10.}, "z0s_legs", "w_legs"));
    }
    // truth_mass/: origin categories, OS / SS, per b (A+B), absolute dsigma/dm
    struct Cat { std::string name, label, expr; int color; };
    const std::string kF = "muon_pair_flavor_category", kO = "muon_pair_origin_category";
    auto Eq = [](const std::string& c, int v) { return c + " == " + std::to_string(v); };
    using O = muon_pair_both_from_open_HF_origin_catgr;
    const std::string not_hf = "(" + kO + " < 0 || " + kO + " >= " + std::to_string(O::nOrigins) + ")";
    // labels/colors = plot_truth_mass_window_motivation.cxx OriginCategories()
    const std::vector<Cat> cats = {
        {"fc",       "flavour creation",       Eq(kO, O::fc),                          kRed},
        {"gs_fsr",   "gluon splitting (FSR)",  Eq(kO, O::same_gs_fsr),                 kGreen + 1},
        {"phs_fsr",  "photon splitting (FSR)", Eq(kO, O::same_phs_fsr),                kTeal + 3},
        {"gs_isr0",  "gluon splitting (ISR)",  Eq(kO, O::same_gs_isr_zero_hard_scatt), kOrange + 7},
        {"fe",       "flavour excitation",     Eq(kO, O::same_gs_isr_one_hard_scatt),  kBlue},
        {"diff_gs",  "two gluon splittings",   Eq(kO, O::diff_gs_same_hard_scatt),     kGray + 1},
        {"hf_other", "other open HF",          Eq(kO, O::others),                      kViolet + 1},
        {"single_b", "single b",   not_hf + " && " + Eq(kF, pair_flavor_index::from_single_b),  kOrange},
        {"res",      "resonances", not_hf + " && " + Eq(kF, pair_flavor_index::from_resonance), kCyan + 1},
        {"rest",     "other pairs", not_hf + " && " + kF + " != " + std::to_string(pair_flavor_index::from_single_b)
                                    + " && " + kF + " != " + std::to_string(pair_flavor_index::from_resonance), kGray},
    };
    // [sign][b][cat]
    std::vector<std::vector<std::vector<RPtr<TH1D>>>> hm(2, std::vector<std::vector<RPtr<TH1D>>>(nB));
    for (int s = 0; s < 2; ++s) for (int ib = 0; ib < nB; ++ib) {
        auto d = tFid.Filter(Form("%struth_same_sign && cfg_b == %d", s == 0 ? "" : "!", ib));
        for (const auto& c : cats)
            hm[s][ib].push_back(d.Filter(c.expr).Histo1D({Form("h_m_s%d_b%d_%s", s, ib, c.name.c_str()), "", kNbinsM, kMmin, kMmax}, "truth_minv", "w_bnorm"));
    }

    // ======================= data (d0/z0 only) =======================
    std::vector<RPtr<TH1D>> hd0_data, hz0_data;
    std::unique_ptr<TChain> chD;
    std::unique_ptr<ROOT::RDataFrame> dfD;
    std::vector<std::string> dfiles;
    if (with_data) for (const auto& f : kDataFiles) { if (FileHas(f, "muon_pair_tree_sign2")) dfiles.push_back(f); else printf("[ovqa] data file missing: %s\n", f.c_str()); }
    if (!dfiles.empty()) {
        chD = Chain(dfiles, {"muon_pair_tree_sign2"});
        dfD = std::make_unique<ROOT::RDataFrame>(*chD);
        auto dsig = dfD->Filter("pair_pass_tight && " + recoSig, "data Tight signal region");
        for (size_t ic = 0; ic < cents.size(); ++ic) {
            auto d = legs(dsig.Filter(CentExpr(cents[ic])));
            hd0_data.push_back(d.Histo1D({Form("h_d0_data_c%zu", ic), "", 80, -2., 2.}, "d0_legs", "w_legs"));
            hz0_data.push_back(d.Histo1D({Form("h_z0_data_c%zu", ic), "", 80, -2., 2.}, "z0s_legs", "w_legs"));
        }
    }

    // ---- cfgset_counts (files that carry it) ----
    std::vector<std::string> cfiles;
    for (const auto& f : filesAB) { if (FileHas(f, "cfgset_counts")) cfiles.push_back(f); else printf("[ovqa] no cfgset_counts in %s (older NTP run) -> not in the count table\n", f.c_str()); }

    // ===================== DRAW =====================
    const bool haveB = !filesB.empty();
    // b intervals of set A (b0to12p since 2026-12-16: 0-5, 5-9, 9-12, > 12 fm) in every plot. (2026-11-11 .. 12-15 the "12+" = b 0
    // production was drawn only in impact_parameter/ via set B; set B is retired.)
    std::vector<int> bShown = {0, 1, 2, 3};
    std::vector<int> bShownIP = bShown; (void)haveB;
    std::vector<std::string> bLab, bLabIP; for (int ib : bShown) bLab.push_back(BLabel(ib)); for (int ib : bShownIP) bLabIP.push_back(BLabel(ib));

    // -- vertex (a) reco z per z config; (a') truth z - pinned; (c) x, y; (d) reco - truth --
    auto perZ = [&](const std::string& fname, auto getter, const std::string& xt, bool logy) {
        auto* c = Grid("c_" + fname, nZ);
        for (int iz = 0; iz < nZ; ++iz) {
            c->cd(iz + 1);
            std::vector<TH1*> hs;
            for (size_t j = 0; j < bShown.size(); ++j) { TH1* h = getter(zb[{iz, bShown[j]}]).GetPtr(); AreaNorm(h); StyleH(h, j); hs.push_back(h); }
            DrawOverlay(hs, bLab, xt, "normalized", logy, false, ZLabel(iz));
        }
        Save(c, out("vertex", fname));
    };
    perZ("vtx_z_reco_per_zcfg.png",            [](ZB& r) { return r.rz; },  "reco vertex z [mm]", false);
    perZ("vtx_z_truth_minus_pinned_per_zcfg.png", [](ZB& r) { return r.tz; }, "truth vertex z - pinned z [mm]", false);
    perZ("vtx_x_reco_per_zcfg.png",            [](ZB& r) { return r.x; },   "reco vertex x [mm]", false);
    perZ("vtx_y_reco_per_zcfg.png",            [](ZB& r) { return r.y; },   "reco vertex y [mm]", false);
    perZ("vtx_z_reco_minus_truth_per_zcfg.png", [](ZB& r) { return r.res; }, "reco - truth vertex z [mm]", false);
    {   // CSV summary: catches what a fixed plot range would hide (shifted pins, missing vertices)
        std::ofstream f(out("vertex", "vertex_summary.csv"));
        f << "z_pinned_mm,b,n_events,n_with_reco_vtx,truth_minus_pinned_min_mm,truth_minus_pinned_max_mm,"
             "reco_x_mean_mm,reco_x_rms_mm,reco_y_mean_mm,reco_y_rms_mm,reco_minus_pinned_z_mean_mm,reco_minus_truth_z_rms_mm,n_reco_truth_dz_gt_1mm\n";
        for (int iz = 0; iz < nZ; ++iz) for (int ib : bShown) {   // all b (b0to12p)
            auto& r = zb[{iz, ib}];
            if (*r.n == 0) continue;
            const bool v = *r.nv > 0;
            f << OverlayPbPb24VtxZmm()[iz] << ",\"" << OverlayPbPb24BTags()[ib] << "\"," << *r.n << "," << *r.nv << ","
              << *r.tzmin << "," << *r.tzmax << ","
              << (v ? *r.mx : NAN) << "," << (v ? *r.sx : NAN) << "," << (v ? *r.my : NAN) << "," << (v ? *r.sy : NAN) << ","
              << (v ? *r.mz : NAN) << "," << (v ? *r.sz : NAN) << "," << (v ? *r.nfar : 0) << "\n";
        }
    }
    // -- vertex (b): combined z, stacked per z config (linear y; ordered by integral ascending) + fractions --
    {
        auto* c = new TCanvas("c_zcomb", "", 1500, 560); c->Divide(2, 1);
        c->cd(1); gPad->SetLeftMargin(0.15); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.09);
        std::vector<int> ord(nZ); std::iota(ord.begin(), ord.end(), 0);
        std::sort(ord.begin(), ord.end(), [&](int a, int b) { return hz_comb[a]->Integral() < hz_comb[b]->Integral(); });
        auto* hs = new THStack("hs_zcomb", ";reco vertex z [mm];d#sigma/dz [nb/mm]");
        auto* leg = new TLegend(0.62, 0.62, 0.93, 0.89); leg->SetTextFont(43); leg->SetTextSize(13);
        for (int iz : ord) { TH1* h = hz_comb[iz].GetPtr(); Diff(h); StyleH(h, iz + 1); h->SetFillColor(kColors[(iz + 1) % kColors.size()]); hs->Add(h); }
        for (auto it = ord.rbegin(); it != ord.rend(); ++it) leg->AddEntry(hz_comb[*it].GetPtr(), ZLabel(*it).c_str(), "f");
        hs->Draw("hist"); hs->GetYaxis()->SetTitleOffset(1.4); leg->Draw(); Header("all b, w_{z} applied");
        c->cd(2); gPad->SetLeftMargin(0.15); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.09);
        // weighted fraction of each z point per b vs the target Gaussian fractions f_z
        auto* href = new TH1D("h_fz", ";z config;fraction of #Sigma w", nZ, -0.5, nZ - 0.5);
        for (int iz = 0; iz < nZ; ++iz) { href->SetBinContent(iz + 1, OverlayPbPb24VtxZFrac()[iz]); href->GetXaxis()->SetBinLabel(iz + 1, Form("%.1f mm", OverlayPbPb24VtxZmm()[iz])); }
        href->SetLineColor(kBlack); href->SetLineWidth(2); href->SetLineStyle(2); href->SetMaximum(0.6); href->SetMinimum(0);
        href->GetYaxis()->SetTitleOffset(1.4); href->Draw("hist");
        auto* leg2 = new TLegend(0.55, 0.65, 0.93, 0.89); leg2->SetTextFont(43); leg2->SetTextSize(13);
        leg2->AddEntry(href, "target f_{z}", "l");
        for (size_t j = 0; j < bShown.size(); ++j) {
            const int ib = bShown[j];
            double tot = 0; for (int iz = 0; iz < nZ; ++iz) tot += *wsum_zb[ib][iz];
            if (tot <= 0) continue;
            auto* h = new TH1D(Form("h_fz_b%d", ib), "", nZ, -0.5, nZ - 0.5);
            for (int iz = 0; iz < nZ; ++iz) h->SetBinContent(iz + 1, *wsum_zb[ib][iz] / tot);
            StyleH(h, j + 1, true); h->SetMarkerStyle(20 + j); h->Draw("p same");
            leg2->AddEntry(h, BLabel(ib).c_str(), "p");
        }
        leg2->Draw(); Header("w_{z} applied");
        Save(c, out("vertex", "vtx_z_combined_wz.png"));
    }
    // -- vertex (e): d0, z0 sin(theta), MC vs data, per centrality class (skip empty 50-80) --
    std::vector<size_t> cShown;
    for (size_t ic = 0; ic < cents.size(); ++ic) {
        const bool is5080 = cents[ic].first == 50;
        if (is5080 && (long)*nrsig_c[ic] < kMinEntries5080) { printf("[ovqa] 50-80 %% dropped: %llu MC signal-region pairs < %ld\n", *nrsig_c[ic], kMinEntries5080); continue; }
        cShown.push_back(ic);
    }
    auto ipPlot = [&](const std::string& fname, std::vector<RPtr<TH1D>>& mc, std::vector<RPtr<TH1D>>& dat, const std::string& xt, bool logy) {
        if (cShown.empty()) { printf("[ovqa] no centrality class shown -> %s skipped\n", fname.c_str()); return; }
        auto* c = Grid("c_" + fname, cShown.size());
        for (size_t j = 0; j < cShown.size(); ++j) {
            c->cd(j + 1);
            const size_t ic = cShown[j];
            std::vector<TH1*> hs; std::vector<std::string> lab;
            TH1* hm_ = mc[ic].GetPtr(); AreaNorm(hm_); StyleH(hm_, 1); hs.push_back(hm_); lab.push_back("MC, Pythia #mu (truth-matched)");
            if (!dat.empty()) { TH1* hd = dat[ic].GetPtr(); AreaNorm(hd); StyleH(hd, 0, true); hs.push_back(hd); lab.push_back("Pb+Pb 2024 data"); }
            DrawOverlay(hs, lab, xt, "normalized", logy, false, CentLabel(cents[ic]), 0.45, 0.74);
        }
        Save(c, out("vertex", fname));
    };
    if (hd0_data.empty()) printf("[ovqa] no data -> MC-only d0/z0 panels\n");
    ipPlot("muon_d0_mc_vs_data_per_cent.png", hd0_mc, hd0_data, "muon d_{0} [mm]", false);
    ipPlot("muon_z0sintheta_mc_vs_data_per_cent.png", hz0_mc, hz0_data, "muon z_{0} sin#theta [mm]", false);
    // -- vertex (f): MC N-1 wide range. LOG y: the point is the tail beyond the +-2 mm cut, which is
    //    orders of magnitude below the core -- invisible on a linear axis.
    {
        ParamsSet p;
        for (int which = 0; which < 2 && !cShown.empty(); ++which) {
            auto& hv = which == 0 ? hd0_n1 : hz0_n1;
            const std::string fname = which == 0 ? "muon_d0_nminus1_mc.png" : "muon_z0sintheta_nminus1_mc.png";
            auto* c = new TCanvas(("c_" + fname).c_str(), "", 800, 620);
            std::vector<TH1*> hs; std::vector<std::string> lab;
            for (size_t j = 0; j < cShown.size(); ++j) { TH1* h = hv[cShown[j]].GetPtr(); AreaNorm(h); StyleH(h, j); hs.push_back(h); lab.push_back(CentLabel(cents[cShown[j]])); }
            DrawOverlay(hs, lab, which == 0 ? "muon d_{0} [mm]" : "muon z_{0} sin#theta [mm]", "normalized", true, false, "Tight without IP cut");
            const double cut = which == 0 ? p.d0cut : p.z0cut;
            for (double x : {-cut, cut}) { auto* l = new TLine(x, MinPosOf(hs) * 0.3, x, MaxOf(hs) * 20); l->SetLineStyle(2); l->Draw(); }
            Save(c, out("vertex", fname));
        }
    }

    // -- impact_parameter: centrality per b, FCal per b (area-normalized shapes) --
    {
        for (int which = 0; which < 2; ++which) {
            auto& hv = which == 0 ? hcent_b : hfcal_b;
            const std::string fname = which == 0 ? "centrality_per_b.png" : "fcal_et_per_b_event_tree.png";
            auto* c = new TCanvas(("c_" + fname).c_str(), "", 800, 620);
            std::vector<TH1*> hs;
            for (size_t j = 0; j < bShownIP.size(); ++j) { TH1* h = hv[bShownIP[j]].GetPtr(); AreaNorm(h); StyleH(h, j); hs.push_back(h); }
            DrawOverlay(hs, bLabIP, which == 0 ? "centrality [%] (2023 FCal edges)" : "FCal #Sigma E_{T} [TeV]", "normalized", false);
            Save(c, out("impact_parameter", fname));
        }
    }
    // -- pair_pt: truth signal pair pT. LOG x (log-binned axis) and LOG y where absolute: the spectrum
    //    falls by orders of magnitude over 9-150 GeV (power law), so slice contributions are unreadable linearly.
    const std::string xpt = "truth p_{T}^{#mu#mu} [GeV]";
    {
        auto* c = new TCanvas("c_tpt_slices", "", 800, 680);
        TH1* hsum = (TH1*)htpt_sum->Clone("h_tpt_sum_abs"); Diff(hsum); StyleH(hsum, 0);
        std::vector<TH1*> hs = {hsum}; std::vector<std::string> lab = {"sum of slices"};
        for (int k = 0; k < nK; ++k) { TH1* h = htpt_k[k].GetPtr(); Diff(h); StyleH(h, k + 1); h->SetLineStyle(2); hs.push_back(h); lab.push_back(SliceLabel(k)); }
        DrawOverlay(hs, lab, xpt, "d#sigma/dp_{T} [nb/GeV]", true, true, "all b, w_{z} applied");
        Save(c, out("pair_pt", "truth_pair_pt_per_slice.png"));
    }
    {   // per z config (w_z divided out) vs the z-combined (w_z applied), shapes
        auto* c = new TCanvas("c_tpt_z", "", 800, 760);
        TH1* ref = (TH1*)htpt_sum->Clone("h_tpt_sum_shape"); AreaNorm(ref); StyleH(ref, 0);
        std::vector<TH1*> hs; std::vector<std::string> lab;
        std::vector<TH1*> refs;
        for (int iz = 0; iz < nZ; ++iz) {
            TH1* h = htpt_z[iz].GetPtr(); if (h->Integral() <= 0) continue;   // z point not farmed yet
            AreaNorm(h); StyleH(h, iz + 1); hs.push_back(h); lab.push_back(ZLabel(iz));
            TH1* r = htpt_zref[iz].GetPtr(); AreaNorm(r); refs.push_back(r);
        }
        DrawWithRatio(c, ref, "all z, w_{z} applied", hs, lab, xpt, "(1/#sigma) d#sigma/dp_{T} [1/GeV]", "z / all z (same cells)", true, true, "all b", &refs);
        Save(c, out("pair_pt", "truth_pair_pt_per_zcfg.png"));
    }
    {   // per isospin beam, shapes, ratio to pp
        auto* c = new TCanvas("c_tpt_beam", "", 800, 760);
        TH1* ref = htpt_beam[0].GetPtr(); AreaNorm(ref); StyleH(ref, 0);
        std::vector<TH1*> hs; std::vector<std::string> lab;
        for (int ibm = 1; ibm < nBeam; ++ibm) { TH1* h = htpt_beam[ibm].GetPtr(); AreaNorm(h); StyleH(h, ibm); hs.push_back(h); lab.push_back(kBeams[ibm]); }
        DrawWithRatio(c, ref, kBeams[0], hs, lab, xpt, "(1/#sigma) d#sigma/dp_{T} [1/GeV]", "beam / pp", true, true, "all b, w_{z} applied");
        Save(c, out("pair_pt", "truth_pair_pt_per_beam.png"));
    }
    {   // per b (A+B), shapes, ratio to b 0-5 fm -- same canvas saved in pair_pt/ and impact_parameter/
        for (const char* sub : {"pair_pt", "impact_parameter"}) {
            auto* c = new TCanvas(Form("c_tpt_b_%s", sub), "", 800, 760);
            TH1* ref = (TH1*)htpt_sum->Clone(Form("h_tpt_all_%s", sub)); AreaNorm(ref); StyleH(ref, 0);
            std::vector<TH1*> hs, refs; std::vector<std::string> lab;
            const auto& bl = std::string(sub) == "impact_parameter" ? bShownIP : bShown;
            for (size_t j = 0; j < bl.size(); ++j) {
                TH1* h = (TH1*)htpt_b[bl[j]]->Clone(Form("h_tpt_b%d_%s", bl[j], sub)); AreaNorm(h); StyleH(h, j + 1); hs.push_back(h); lab.push_back(BLabel(bl[j]));
                TH1* r = (TH1*)htpt_bref[bl[j]]->Clone(Form("h_tpt_bref%d_%s", bl[j], sub)); AreaNorm(r); refs.push_back(r);
            }
            DrawWithRatio(c, ref, "all b", hs, lab, xpt, "(1/#sigma) d#sigma/dp_{T} [1/GeV]", "b / all b (same cells)", true, true, "w_{z} applied", &refs);
            Save(c, out(sub, "truth_pair_pt_per_b.png"));
        }
    }
    {   // reco Tight signal-region pair pT per centrality class, sum + slices (log y: as above)
        auto* c = Grid("c_rpt_cent", std::max<size_t>(cShown.size(), 1), 560, 480);
        for (size_t j = 0; j < cShown.size(); ++j) {
            const size_t ic = cShown[j];
            c->cd(j + 1);
            TH1* hsum = hrpt_c[ic].GetPtr(); Diff(hsum); StyleH(hsum, 0);
            std::vector<TH1*> hs = {hsum}; std::vector<std::string> lab = {"sum of slices"};
            for (int k = 0; k < nK; ++k) { TH1* h = hrpt_ck[ic][k].GetPtr(); Diff(h); StyleH(h, k + 1); h->SetLineStyle(2); hs.push_back(h); lab.push_back(SliceLabel(k)); }
            DrawOverlay(hs, lab, "reco p_{T}^{#mu#mu} [GeV]", "d#sigma/dp_{T} [nb/GeV]", true, true, CentLabel(cents[ic]));
        }
        Save(c, out("pair_pt", "reco_pair_pt_per_cent_per_slice.png"));
    }

    // -- truth_mass: origin stacks per b, OS and SS. LINEAR y; categories ordered by integral
    //    ascending (smallest at the bottom, most abundant on top).
    for (int s = 0; s < 2; ++s) {
        const std::string fname = s == 0 ? "truth_minv_origin_per_b_SS.png" : "truth_minv_origin_per_b_OS.png";
        auto* c = Grid("c_" + fname, bShown.size(), 640, 480);
        for (size_t j = 0; j < bShown.size(); ++j) {
            const int ib = bShown[j];
            c->cd(j + 1); gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.30); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.09);
            std::vector<int> ord(cats.size()); std::iota(ord.begin(), ord.end(), 0);
            std::sort(ord.begin(), ord.end(), [&](int a, int b) { return hm[s][ib][a]->Integral() < hm[s][ib][b]->Integral(); });
            auto* hs = new THStack(Form("hs_m_%d_%d", s, ib), ";truth m_{#mu#mu} [GeV];d#sigma/dm_{#mu#mu} [nb/GeV]");
            auto* leg = new TLegend(0.71, 0.13, 0.99, 0.91); leg->SetTextFont(43); leg->SetTextSize(12);
            for (int k : ord) { TH1* h = hm[s][ib][k].GetPtr(); Diff(h); h->SetFillColor(cats[k].color); h->SetLineColor(cats[k].color); hs->Add(h); }
            for (auto it = ord.rbegin(); it != ord.rend(); ++it) leg->AddEntry(hm[s][ib][*it].GetPtr(), cats[*it].label.c_str(), "f");
            hs->Draw("hist"); hs->GetYaxis()->SetTitleOffset(1.4); hs->GetXaxis()->SetTitleSize(0.05); hs->GetYaxis()->SetTitleSize(0.05);
            leg->Draw();
            TLatex t; t.SetNDC(); t.SetTextFont(43); t.SetTextSize(14);
            t.DrawLatex(0.15, 0.93, Form("%s, %s", BLabel(ib).c_str(), s == 0 ? "same-sign #mu#mu" : "opposite-sign #mu#mu"));
        }
        Save(c, out("truth_mass", fname));
    }

    // -- other: cfgset_counts table + 2D (z, b) count map per beam; per-beam fractions --
    {
        std::ofstream f(out("other", "cfgset_counts.csv"));
        f << "slice,beam,z_pinned_mm,b,n_events_chained,n_events_processed,w_vtxz\n";
        std::vector<TH2D*> h2(nBeam);
        for (int ibm = 0; ibm < nBeam; ++ibm) {
            h2[ibm] = new TH2D(Form("h_zb_%d", ibm), ";vertex z config;HIJING b", nZ, -0.5, nZ - 0.5, (int)bShown.size(), -0.5, bShown.size() - 0.5);
            for (int iz = 0; iz < nZ; ++iz) h2[ibm]->GetXaxis()->SetBinLabel(iz + 1, Form("%.1f mm", OverlayPbPb24VtxZmm()[iz]));
            for (int ib : bShown) h2[ibm]->GetYaxis()->SetBinLabel(ib + 1, BLabel(ib).c_str());
        }
        if (!cfiles.empty()) {
            auto chC = Chain(cfiles, {"cfgset_counts"});
            Int_t k, b, z, ib; Long64_t n; Double_t w;
            chC->SetBranchAddress("kin", &k); chC->SetBranchAddress("beam", &b); chC->SetBranchAddress("cfg_vtxz", &z);
            chC->SetBranchAddress("cfg_b", &ib); chC->SetBranchAddress("n_events", &n); chC->SetBranchAddress("w_vtxz", &w);
            for (Long64_t i = 0; i < chC->GetEntries(); ++i) {
                chC->GetEntry(i);
                f << "\"" << kSliceEdges.at(k) << "-" << kSliceEdges.at(k + 1) << "\"," << kBeams.at(b) << "," << OverlayPbPb24VtxZmm().at(z)
                  << ",\"" << OverlayPbPb24BTags().at(ib) << "\"," << n << "," << hproc->GetBinContent(CellIdx(k, b, z, ib) + 1) << "," << w << "\n";
                if (ib < (int)bShown.size()) h2[b]->Fill(z, ib, (double)n);   // all b
            }
        }
        auto* c = Grid("c_zb", nBeam, 620, 460);
        for (int ibm = 0; ibm < nBeam; ++ibm) {
            c->cd(ibm + 1); gPad->SetLeftMargin(0.24); gPad->SetRightMargin(0.14); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.09);
            h2[ibm]->SetMarkerSize(1.3); h2[ibm]->Draw("colz text");
            TLatex t; t.SetNDC(); t.SetTextFont(43); t.SetTextSize(15);
            t.DrawLatex(0.24, 0.93, Form("%s, chained events (all slices)", kBeams[ibm].c_str()));
        }
        Save(c, out("other", "event_counts_z_b_per_beam.png"));
    }
    {
        double wt = 0, nt = 0;
        for (int ibm = 0; ibm < nBeam; ++ibm) { wt += *wbeam[ibm]; nt += *nbeam[ibm]; }
        auto* c = new TCanvas("c_beamfrac", "", 800, 620);
        gPad->SetLeftMargin(0.15); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.09);
        auto* hr = new TH1D("h_riso", ";isospin beam;fraction", nBeam, -0.5, nBeam - 0.5);
        auto* hw = new TH1D("h_wfrac", "", nBeam, -0.5, nBeam - 0.5);
        auto* hn = new TH1D("h_nfrac", "", nBeam, -0.5, nBeam - 0.5);
        for (int ibm = 0; ibm < nBeam; ++ibm) {
            hr->SetBinContent(ibm + 1, kRIso[ibm]); hr->GetXaxis()->SetBinLabel(ibm + 1, kBeams[ibm].c_str());
            if (wt > 0) hw->SetBinContent(ibm + 1, *wbeam[ibm] / wt);
            if (nt > 0) hn->SetBinContent(ibm + 1, *nbeam[ibm] / nt);
        }
        hr->SetLineColor(kBlack); hr->SetLineWidth(2); hr->SetLineStyle(2); hr->SetMinimum(0); hr->SetMaximum(0.6);
        hr->GetXaxis()->SetLabelSize(0.06); hr->Draw("hist");
        StyleH(hw, 1, true); hw->Draw("p same"); StyleH(hn, 2, true); hn->SetMarkerStyle(24); hn->Draw("p same");
        auto* leg = new TLegend(0.17, 0.68, 0.60, 0.89); leg->SetTextFont(43); leg->SetTextSize(14);
        leg->AddEntry(hr, "r_{iso} = 4:6:6:9 / 25", "l");
        leg->AddEntry(hw, "#Sigma weight fraction", "p");
        leg->AddEntry(hn, "processed-event fraction", "p");
        leg->Draw(); Header("all b");
        Save(c, out("other", "per_beam_fractions.png"));
    }
    printf("[ovqa] pT-hat distribution NOT produced: pTHat is not filled on the fullsim NTP path.\n");
    printf("[ovqa] done -> %s\n", outdir.c_str());
}
