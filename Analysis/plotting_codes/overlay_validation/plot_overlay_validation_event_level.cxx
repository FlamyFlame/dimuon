// HIJING-overlay TEST-sample validation: event-level quantities per pT-hat slice, AMI-weighted
// (hijing_overlay_pbpb24_test_6slices.md, Done (4)): reconstructed and generated vertex z, their
// residual, FCal Sum E_T and FCal centrality.
//
// Reads the raw skim NTUPs (HeavyIonD3PD): vtx_z / truth_vtx_z / FCal_Et / centrality are per-event
// skim quantities with no selection, truth step or weight in the ntuple processing (same
// justification as overlay_rtag_checks/plot_overlay_rtag_event_level.cxx). The per-slice weight is
// NOT recomputed here: it is read from the ntuple-processing output (the `weight` of the slice's
// muon_pair_tree_kin<k>_sign2), i.e. exactly the AMI sigma*eps_filt/N the analysis uses [nb].
//
// Usage: root -b -q 'plot_overlay_validation_event_level.cxx+(24)'

#include <ROOT/RDataFrame.hxx>
#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TTree.h>
#include <array>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
#include "../../MuonObjectsParamsAndHelpers/FullSimSampleType.h"

namespace ovl_event_level {   // named: an anonymous namespace clashes with plot_overlay_validation_kinematics in the ROOT dictionary (same dir, autoloaded pcm)
const int kNkn = 6;
const std::array<int, kNkn + 1> kPtHat = {8, 14, 24, 40, 70, 125, 300};
const std::array<int, kNkn> kKnColor = {kRed + 1, kOrange + 1, kGreen + 2, kCyan + 2, kBlue + 1, kViolet + 1};

double SliceWeight(const std::string& ntp_file, int k) {
    TFile f(ntp_file.c_str());
    auto* t = (TTree*)f.Get(Form("muon_pair_tree_kin%d_sign2", k));
    if (!t || t->GetEntries() == 0) throw std::runtime_error(Form("SliceWeight: empty kin%d tree in %s", k, ntp_file.c_str()));
    ROOT::RDataFrame d(*t);
    const double w = d.Range(1).Take<double>("weight")->at(0);
    return w;
}
}  // namespace ovl_event_level
using namespace ovl_event_level;

// allow_missing_slices: DIAGNOSTIC ONLY -- a slice without NTUP is skipped (legend "missing") instead of
// throwing; the sum is then BIASED (hijing_overlay_pbpb24_test_6slices.md D-urgent).
void plot_overlay_validation_event_level(int overlay_year = 24, bool allow_missing_slices = false) {
    gStyle->SetOptStat(0);
    const std::string dir = FullSimSampleInputDir(FullSimSampleType::hijing, true, overlay_year);
    const std::string label = FullSimSampleLabel(FullSimSampleType::hijing, overlay_year);
    const std::string ntp = dir + "muon_pairs_pythia_fullsim_" + label + "_no_data_resonance_cuts.root";
    const std::string out = FullSimPlotsDir(dir) + "validation/event_level/";
    gSystem->mkdir(out.c_str(), kTRUE);
    const std::string tag = "Pb+Pb 20" + std::to_string(overlay_year) + " conditions, all events";

    struct V { std::string expr, name, title; int nb; double lo, hi; };
    const std::vector<V> vars = {
        {"vtx_z[0]",                             "vtx_z_reco",  "z_{vtx}^{reco} [mm]",                 100, 0, 0},  // range set per year
        {"truth_vtx_z[0]",                       "vtx_z_truth", "z_{vtx}^{truth} [mm]",                100, 0, 0},
        {"(vtx_z[0] - truth_vtx_z[0]) * 1000.",  "vtx_z_resid", "z_{vtx}^{reco} - z_{vtx}^{truth} [#mum]", 100, -60, 60},
        {"FCal_Et / 1e6",                        "fcal_et",     "FCal #Sigma E_{T} [TeV]",             70, 0, 7},
        {"(double)centrality",                   "centrality",  "FCal centrality [%]",                 20, 0, 20}};
    std::vector<std::vector<TH1D*>> h(vars.size(), std::vector<TH1D*>(kNkn));
    std::ofstream tab(out + "event_counts_per_pthat_slice.txt");
    tab << "# slice  N_events  weight[nb/event]  sigma=N*w[nb]  <z_reco>[mm]  <z_truth>[mm]\n";
    std::vector<bool> missing(kNkn, false);
    double z0 = 0;   // the pinned vertex of this production (from truth), sets the z-axis window
    for (int k = 0; k < kNkn; ++k) {
        const std::string f = dir + Form("Pythia_5p36TeV_pp_hQCD_DiMu_pTH%d_%d.", kPtHat[k], kPtHat[k + 1])
                            + FullSimSampleFileTag(FullSimSampleType::hijing, overlay_year) + ".NTUP.root";
        if (allow_missing_slices && gSystem->AccessPathName(f.c_str())) {   // kTRUE = does NOT exist
            missing[k] = true; tab << k << "  missing\n"; continue;           // filled below
        }
        const double w = SliceWeight(ntp, k);
        ROOT::RDataFrame d0("HeavyIonD3PD", f);
        auto d = d0.Filter("vtx_z.size() > 0 && truth_vtx_z.size() > 0").Define("w", [w] { return w; });
        auto mz = d.Define("zr", "vtx_z[0]").Mean("zr");
        auto mt = d.Define("zt", "truth_vtx_z[0]").Mean("zt");
        auto n  = d0.Count();
        if (z0 == 0) z0 = *mt;
        tab << k << "  " << *n << "  " << w << "  " << *n * w << "  " << *mz << "  " << *mt << "\n";
        for (size_t i = 0; i < vars.size(); ++i) {
            V v = vars[i];
            if (v.lo == v.hi) { v.lo = z0 - 0.15; v.hi = z0 + 0.15; }   // pinned vertex: +-150 um window
            auto r = d.Define("x", v.expr).Histo1D(ROOT::RDF::TH1DModel(Form("h_%s_%d", v.name.c_str(), k), "", v.nb, v.lo, v.hi), "x", "w");
            h[i][k] = (TH1D*)r->Clone(); h[i][k]->SetDirectory(nullptr);
            h[i][k]->SetLineColor(kKnColor[k]); h[i][k]->SetLineWidth(2);
        }
    }
    tab.close();
    // missing slices: empty histograms on the same axis as a present slice (so Add/Draw work)
    int kref = 0; while (kref < kNkn && missing[kref]) ++kref;
    if (kref == kNkn) throw std::runtime_error("plot_overlay_validation_event_level: no slice present");
    for (int k = 0; k < kNkn; ++k) if (missing[k]) for (size_t i = 0; i < vars.size(); ++i) {
        h[i][k] = (TH1D*)h[i][kref]->Clone(Form("h_%s_%d", vars[i].name.c_str(), k));
        h[i][k]->Reset(); h[i][k]->SetDirectory(nullptr); h[i][k]->SetLineColor(kKnColor[k]); h[i][k]->SetLineWidth(2);
    }

    TCanvas c("c_ev", "", 1800, 1100); c.Divide(3, 2);
    for (size_t i = 0; i < vars.size(); ++i) {
        c.cd(i + 1); gPad->SetLogy(); gPad->SetTopMargin(0.16); gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.04); gPad->SetBottomMargin(0.13);
        TH1D* sum = (TH1D*)h[i][kref]->Clone(Form("sum_%zu", i)); sum->Reset();
        for (auto* x : h[i]) sum->Add(x);
        sum->SetLineColor(kBlack); sum->SetLineWidth(3);
        double mn = 1e30; for (auto* x : h[i]) for (int b = 1; b <= x->GetNbinsX(); ++b) if (x->GetBinContent(b) > 0) mn = std::min(mn, x->GetBinContent(b));
        sum->GetYaxis()->SetRangeUser(mn * 0.3, sum->GetBinContent(sum->GetMaximumBin()) * 300.);
        sum->GetXaxis()->SetTitle(vars[i].title.c_str()); sum->GetYaxis()->SetTitle("#sigma per bin [nb]");
        sum->GetXaxis()->SetNdivisions(505);
        sum->Draw("hist");
        for (auto* x : h[i]) x->Draw("hist same");
        sum->Draw("hist same");
        TLatex l; l.SetNDC(); l.SetTextSize(0.042); l.DrawLatex(0.19, 0.93, "#bf{#it{ATLAS}} Simulation Internal");   // above the frame (top margin 0.16)
        l.SetTextSize(0.034); l.DrawLatex(0.19, 0.875, tag.c_str());
    }
    c.cd(6);
    TLegend lg(0.1, 0.15, 0.9, 0.85); lg.SetBorderSize(0); lg.SetTextSize(0.055);
    TH1D* hs = (TH1D*)h[0][0]->Clone("leg_sum"); hs->SetLineColor(kBlack); hs->SetLineWidth(3);
    lg.AddEntry(hs, "sum of slices", "l");
    for (int k = 0; k < kNkn; ++k) lg.AddEntry(h[0][k], Form("#hat{p}_{T} %d-%d GeV%s", kPtHat[k], kPtHat[k + 1], missing[k] ? " (missing)" : ""), "l");
    lg.Draw();
    c.SaveAs((out + "event_level_per_pthat_slice.png").c_str());
}
