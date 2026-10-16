// Diagnosis plot (docs/tracking/pbpb_zdc_time_cut2_window.md): ZDC side-A time vs side-A energy, to decide between the
// OLD (loose, |t^A|,|t^C| < 1.5 ns) and NEW (tight, PbPbZdcTimeCut(yr), 2025: t^A > -0.6 ns) cut 2.
// Population mirrors PbPbExtras::PassEventSel (NTuple stage) with the year's CURRENT cuts file -- nothing re-derived:
//   b_HLT_mu4_L1MU3V, good run/LB (PbPbBadRuns/PbPbBadLBRanges), no centrality requirement,
//   cut 1 (ZDC-FCal banana), cut 3 (preamp, per-run mu+7sigma when the file has t_preamp_per_run, both sides),
//   cut 4 (nTrk HItight fraction), cut 5 (nTrk HItight vs FCal band).  Cut 2 is the variable under study:
//   plot (1) has NO t^C cut (the diagonally off-centre clusters are the reference); plots (2),(3) carry -1.5 < t^C < 1.5 ns
//   via old/new cut 2 (both use that C window).
//   Red overlay: mean E^A per t^A slice (TProfile, error = standard deviation, option "s"), drawn with x = mean E^A, y = t^A.
//   (1) cuts 1,3,4,5              (2) (1) + OLD cut 2     (3) (2) AND NOT new cut 2   (old-new difference)
// t^A = zdc_ZdcTime[1], E^A = zdc_ZdcEnergy[1] [GeV -> TeV]  ([1] = A side).
// Output (default outdir = <data area>/plots/single_b_analysis/event_selection/pbpb_20YY/zdc_time_vs_energy_A_old_vs_new): <outdir>/zdc_time_A_vs_energy_A_{all_c1345,old_cut2,old_not_new_cut2}_pbpb_20YY.png
#include <cmath>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>
#include <utility>
#include "ROOT/RDataFrame.hxx"
#include "TCanvas.h"
#include "TChain.h"
#include "TFile.h"
#include "TGraph.h"
#include "TH2D.h"
#include "TGraphErrors.h"
#include "TProfile.h"
#include "TLatex.h"
#include "TLine.h"
#include "TParameter.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TTree.h"
#include "../../NTupleProcessingCode/PbPbEventSelConfig.h"

void plot_pbpb_zdc_time_vs_energy_A(int yr, int nparts, std::string outdir = "") {
    yr %= 2000;
    // plots live in the DATA area, never the workarea (CLAUDE.md "Output locations")
    const std::string kPlotBase = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/";
    if (outdir.empty()) outdir = kPlotBase + Form("single_b_analysis/event_selection/pbpb_20%d/zdc_time_vs_energy_A_old_vs_new", yr);
    if (outdir.rfind(kPlotBase, 0) != 0) throw std::runtime_error("outdir must be under " + kPlotBase + " (got " + outdir + ")");
    ROOT::EnableImplicitMT();
    gStyle->SetOptStat(0); gStyle->SetPalette(kBird);
    TFile* fc = TFile::Open(PbPbEvSelCutsPath(yr).c_str());
    if (!fc || fc->IsZombie()) throw std::runtime_error("cuts file not found");
    auto get_graph = [&](const char* k) { auto* g = (TGraph*)fc->Get(k); if (!g) throw std::runtime_error(std::string("missing key ") + k); return (TGraph*)g->Clone(); };
    auto get_par = [&](const char* k) { auto* p = (TParameter<double>*)fc->Get(k); if (!p) throw std::runtime_error(std::string("missing key ") + k); return (float)p->GetVal(); };
    TGraph* g1 = get_graph(PbPbEvSelKey::kZDCFCalCut);
    TGraph* g4 = get_graph(PbPbEvSelKey::kNTrkFracCutLo);
    TGraph* g5lo = get_graph(PbPbEvSelKey::kNTrkFCalCutLo);
    TGraph* g5hi = get_graph(PbPbEvSelKey::kNTrkFCalCutHi);
    const float p3A = get_par(PbPbEvSelKey::kPreampACutADC), p3C = get_par(PbPbEvSelKey::kPreampCCutADC);
    std::map<int, std::pair<float, float>> p3run;
    if (auto* t = dynamic_cast<TTree*>(fc->Get(PbPbEvSelKey::kPreampPerRunTree))) {
        Int_t rn = 0; Double_t ca = 0, cc = 0;
        t->SetBranchAddress("run_number", &rn); t->SetBranchAddress("cut_A_ADC", &ca); t->SetBranchAddress("cut_C_ADC", &cc);
        for (Long64_t i = 0; i < t->GetEntries(); ++i) { t->GetEntry(i); p3run[rn] = {(float)ca, (float)cc}; }
    }
    std::cout << "per-run preamp cuts: " << p3run.size() << " runs (scalar fallback A=" << p3A << " C=" << p3C << ")\n";
    const PbPbZdcTimeWindow wn = PbPbReadZdcTimeWindow(fc, yr);   // NEW cut 2 (checked against the header)
    const PbPbZdcTimeWindow wo{-1.5, 1.5, -1.5, 1.5};             // OLD cut 2
    std::cout << "new cut 2: tA (" << wn.a_lo << "," << wn.a_hi << ") tC (" << wn.c_lo << "," << wn.c_hi << ")\n";
    const auto bad_runs = PbPbBadRuns(yr); const auto bad_lbs = PbPbBadLBRanges(yr);

    TChain ch("HeavyIonD3PD");
    for (int p = 1; p <= nparts; ++p)
        ch.Add(PbPbRawInputPath(Form("/usatlas/u/yuhanguo/usatlasdata/dimuon_data/pbpb_20%d/data_pbpb%d_part%d.root", yr, yr, p)).c_str());
    ROOT::RDataFrame df(ch);
    auto base = df.Filter([](bool h) { return h; }, {"b_HLT_mu4_L1MU3V"})
        .Filter([bad_runs, bad_lbs](UInt_t r, UInt_t lb) { return !PbPbIsBadRunLB(bad_runs, bad_lbs, (int)r, lb); }, {"RunNumber", "lbn"})
        // cut 1
        .Filter([g1](float fP, float fN, const ROOT::RVecF& e) { return (e[0] + e[1]) / 1000.f <= (float)PbPbEvSelEvalCut(g1, (fP + fN) * 1e-6f); },
                {"FCal_Et_P", "FCal_Et_N", "zdc_ZdcEnergy"})
        // cut 3 (fail only if both sides exceed their threshold)
        .Filter([p3A, p3C, p3run](UInt_t run, const ROOT::RVecF& pre) {
            float a = 0, c = 0; for (int i = 0; i < 4; ++i) { c += pre[i]; a += pre[4 + i]; }   // [2][4] flattened: [0]=C, [1]=A
            float cA = p3A, cC = p3C; auto it = p3run.find((int)run); if (it != p3run.end()) { cA = it->second.first; cC = it->second.second; }
            return !(a >= cA && c >= cC); }, {"RunNumber", "zdc_ZdcModulePreSampleAmp"})
        // cuts 4, 5
        .Filter([g4, g5lo, g5hi](float fP, float fN, const ROOT::RVecI& q) {
            if (q.size() < 4) return false;
            const double tot = q[0], tight = q[3], fcal = (fP + fN) * 1e-6;
            if (tot > 0 && tight / tot < PbPbEvSelEvalCut(g4, tot)) return false;
            return tight >= PbPbEvSelEvalCut(g5lo, fcal) && tight <= PbPbEvSelEvalCut(g5hi, fcal); },
            {"FCal_Et_P", "FCal_Et_N", "trk_numqual"})
        .Define("tA", [](const ROOT::RVecF& t) { return t[1]; }, {"zdc_ZdcTime"})
        .Define("tC", [](const ROOT::RVecF& t) { return t[0]; }, {"zdc_ZdcTime"})
        .Define("EA", [](const ROOT::RVecF& e) { return e[1] / 1000.f; }, {"zdc_ZdcEnergy"})   // TeV
        .Define("old2", [wo](float a, float c) { return PbPbPassZdcTime(wo, a, c); }, {"tA", "tC"})
        .Define("new2", [wn](float a, float c) { return PbPbPassZdcTime(wn, a, c); }, {"tA", "tC"});
    // log-x energy axis: 0.1 TeV (~0.04 N x 2.68 TeV) to 268 TeV (100 N x 2.68 TeV); 120 log bins
    constexpr int NE = 120; std::vector<double> eb(NE + 1);
    for (int i = 0; i <= NE; ++i) eb[i] = 0.1 * std::pow(268. / 0.1, (double)i / NE);
    std::vector<double> tb(161); for (int i = 0; i <= 160; ++i) tb[i] = -4. + 0.05 * i;
    const char* ttl = ";ZDC side-A energy [TeV];ZDC side-A time t^{A} [ns]";
    auto h1 = base.Histo2D({"h1", ttl, NE, eb.data(), 160, tb.data()}, "EA", "tA");
    auto b2 = base.Filter("old2");
    auto h2 = b2.Histo2D({"h2", ttl, NE, eb.data(), 160, tb.data()}, "EA", "tA");
    auto b3 = b2.Filter("!new2");
    auto h3 = b3.Histo2D({"h3", ttl, NE, eb.data(), 160, tb.data()}, "EA", "tA");
    auto q1 = base.Profile1D({"q1", "", 160, -4., 4.}, "tA", "EA");
    auto q2 = b2.Profile1D({"q2", "", 160, -4., 4.}, "tA", "EA");
    auto q3 = b3.Profile1D({"q3", "", 160, -4., 4.}, "tA", "EA");
    auto n1 = base.Count(), n2 = b2.Count(), n3 = b3.Count();

    gSystem->mkdir(outdir.c_str(), true);
    struct P { TH2D* h; TProfile* pr; const char* tag; const char* lab; long n; };
    const P ps[3] = {{h1.GetPtr(), q1.GetPtr(), "all_c1345", "cuts 1,3,4,5 (no ZDC time cut)", (long)*n1},
                     {h2.GetPtr(), q2.GetPtr(), "old_cut2", "cuts 1,3,4,5 + old cut 2", (long)*n2},
                     {h3.GetPtr(), q3.GetPtr(), "old_not_new_cut2", "cuts 1,3,4,5, old cut 2, fail new cut 2", (long)*n3}};
    for (const auto& p : ps) {
        TCanvas c("c", "", 800, 650); c.SetLogz(); c.SetLogx(); c.SetRightMargin(0.14); c.SetLeftMargin(0.12);
        p.h->SetContour(99); p.h->SetMinimum(1); p.h->GetYaxis()->SetTitleOffset(1.1); p.h->Draw("COLZ");
        TLine l; l.SetLineStyle(2); l.SetLineWidth(1);
        l.SetLineColor(kRed); l.DrawLine(0.1, wo.a_lo, 268, wo.a_lo); l.DrawLine(0.1, wo.a_hi, 268, wo.a_hi);   // old t^A edges
        if (std::abs(wn.a_lo - wo.a_lo) > 1e-9) { l.SetLineColor(kBlue + 1); l.SetLineStyle(1); l.DrawLine(0.1, wn.a_lo, 268, wn.a_lo); }
        if (std::abs(wn.a_hi - wo.a_hi) > 1e-9) { l.SetLineColor(kBlue + 1); l.SetLineStyle(1); l.DrawLine(0.1, wn.a_hi, 268, wn.a_hi); }
        p.pr->SetErrorOption("s");   // bin error = standard deviation of E^A in the t^A slice
        TGraphErrors gp;
        for (int i = 1; i <= p.pr->GetNbinsX(); ++i)
            if (p.pr->GetBinEntries(i) >= 100) {
                const int k = gp.GetN(); gp.SetPoint(k, p.pr->GetBinContent(i), p.pr->GetBinCenter(i)); gp.SetPointError(k, p.pr->GetBinError(i), 0);
            }
        gp.SetLineColor(kRed); gp.SetMarkerColor(kRed); gp.SetLineWidth(2); gp.SetMarkerStyle(20); gp.SetMarkerSize(0.5);
        gp.Draw("PZ SAME");
        TLatex t; t.SetNDC(); t.SetTextSize(0.035);
        t.DrawLatex(0.14, 0.93, Form("Pb+Pb 20%d, HLT_mu4: %s", yr, p.lab));
        t.SetTextSize(0.03); t.DrawLatex(0.60, 0.86, Form("%ld events", p.n));
        c.SaveAs((outdir + Form("/zdc_time_A_vs_energy_A_%s_pbpb_20%d.png", p.tag, yr)).c_str());
        std::cout << p.tag << ": " << p.n << " events, entries in range " << p.h->GetEntries() << "\n";
    }
}
