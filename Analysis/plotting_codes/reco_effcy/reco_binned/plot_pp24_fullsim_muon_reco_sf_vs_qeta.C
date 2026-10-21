// =================================================================================================
// plot_pp24_fullsim_muon_reco_sf_vs_qeta.C
//
// Diagnosis plot (docs/tracking/pair_eta_w_shape_reco_eff_closure.md, 2026-10-20 T2): the APPLIED per-muon
// reco scale factor SF_i of eps^{reco,SF} = sum_{R} w SF_1 SF_2 / N[T] versus q*eta.
//   SF source: skim CP::MuonEfficiencyScaleFactors, per reco muon, evaluated in (pT, signed eta) [J/psi map,
//   5 <= pT < 10 GeV] or (phi, signed eta) [Z map, pT >= 10 GeV]; no charge or pair dependence. Currently the
//   2022-period SFs (no RandomRunNumber in the skim; F11). pT < 5 GeV -> the nearest valid [5,6) GeV SF at
//   the muon eta, read from sf_lookup_<wp> of pair_reco_sf_cells_pp24_full.root (exactly as applied).
// Muons: both legs of the R pairs of fill_pp24_fullsim_pair_reco_sf_cells.C (same input tree, same strings):
//   pair_pass_<wp> && reco signal cuts incl. gap cuts; MC weight `weight`.
// Plots (x = q*eta on the T&P fine axis ParamsSet::makeEtaTrigEffcyBinning(1); series mu+ / mu-):
//   sf_vs_qeta_in_pair_pt_<wp>WP.png : pT^pair-integrated + pair_pt_coarse_bins panels (reco pair pT)
//   sf_vs_qeta_in_mu_pt_<wp>WP.png   : single_mu_pt_coarse_bins panels (muon pT)
// Usage (from Analysis/plotting_codes/reco_effcy/reco_binned/):
//   root -l -b -q 'plot_pp24_fullsim_muon_reco_sf_vs_qeta.C+(true)'
// =================================================================================================
#include <algorithm>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include <ROOT/RDataFrame.hxx>
#include <TCanvas.h>
#include <TFile.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TProfile.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>

#include "../../../MuonObjectsParamsAndHelpers/ParamsSet.h"
#include "../../../MuonObjectsParamsAndHelpers/FullSimSampleType.h"
#include "../../../RDFBasedHistFilling/RDFBasedHistFillingPythia.h"
#include "../pair_reco_eff_sample_cfg.h"

namespace {
constexpr double kSfValidPtMin = 5.0;   // == fill_pp24_fullsim_pair_reco_sf_cells.C
}

void plot_pp24_fullsim_muon_reco_sf_vs_qeta(bool tight_WP = true)
{
    gROOT->SetBatch(true);
    gStyle->SetOptStat(0);
    const std::string wp = tight_WP ? "tight" : "medium";
    static const ParamsSet pms{};
    const std::vector<double> qeta = ParamsSet::makeEtaTrigEffcyBinning(1);
    const std::vector<double> ppt = pms.pair_pt_coarse_bins, mpt = pms.single_mu_pt_coarse_bins;

    const std::string sample_dir = FullSimSampleInputDir(FullSimSampleType::pp, /*is_test_sample=*/false);
    const std::string in_file  = sample_dir + "muon_pairs_pythia_fullsim_pp24_no_data_resonance_cuts_mc_trig_full.root";
    const std::string sf_cells = FullSimRecoEffDir(sample_dir) + "pair_reco_sf_cells_pp24_full.root";
    const std::string pdir = GetPairRecoEffSample("pp_full").PlotDir(wp, "reco_binned") + "sf_diagnosis/";
    gSystem->mkdir(pdir.c_str(), true);

    std::unique_ptr<TFile> fl(TFile::Open(sf_cells.c_str(), "READ"));
    if (!fl || fl->IsZombie()) throw std::runtime_error("cannot open " + sf_cells);
    auto* lk = dynamic_cast<TProfile*>(fl->Get(("sf_lookup_" + wp).c_str()));
    if (!lk) throw std::runtime_error("no sf_lookup_" + wp + " in " + sf_cells);
    std::shared_ptr<TProfile> lookup(static_cast<TProfile*>(lk->Clone()));
    lookup->SetDirectory(nullptr);
    auto sf_applied = [lookup](float pt, float eta, float sf) {   // == sf_fix of the SF-cells filler
        if (sf != 1.f || pt >= kSfValidPtMin) return (double)sf;
        const int b = std::min(std::max(lookup->FindFixBin(eta), 1), lookup->GetNbinsX());
        if (!(lookup->GetBinEntries(b) > 0))
            throw std::runtime_error("nearest-valid SF lookup: no filled [5,6) GeV muon at eta " + std::to_string(eta));
        return lookup->GetBinContent(b);
    };

    ROOT::EnableImplicitMT();
    ROOT::RDataFrame df0("muon_pair_tree_sign2", in_file);
    // same strings as fill_pp24_fullsim_pair_reco_sf_cells.C (R leg)
    const std::string sig_reco = "(m1.reco_match && m2.reco_match) ? (" + ParamsSet::SignalMinvCutExpr("minv")
                               + " && " + ParamsSet::SignalPairPtCutExpr("pair_pt") + " && "
                               + RDFBasedHistFillingPythiaFullsim::RecoGapCutExpr() + ") : false";
    auto dR = df0.Filter("pair_pass_" + wp + " && (" + sig_reco + ")");

    // per leg: q*eta, charge, muon pT, applied SF
    struct Panel { std::string name, col; double lo, hi; };
    std::vector<Panel> panels_pair{{"pairpt_all", "pair_pt", ppt.front(), ppt.back()}};
    for (size_t i = 0; i + 1 < ppt.size(); ++i) panels_pair.push_back({Form("pairpt%zu", i), "pair_pt", ppt[i], ppt[i + 1]});
    std::vector<Panel> panels_mu;
    for (size_t i = 0; i + 1 < mpt.size(); ++i) panels_mu.push_back({Form("mupt%zu", i), "mu_pt", mpt[i], mpt[i + 1]});

    // results indexed [set][panel][sign] (sign 0 = mu+, 1 = mu-), each = sum over the two legs
    std::vector<std::vector<std::vector<std::vector<ROOT::RDF::RResultPtr<TProfile>>>>> res(2);
    for (int leg = 1; leg <= 2; ++leg) {
        const std::string m = "m" + std::to_string(leg);
        auto dl = dR.Define("mu_q", m + ".charge").Define("mu_pt", m + ".pt")
                    .Define("mu_qeta", "(double)(" + m + ".charge * " + m + ".eta)")
                    .Define("mu_sf", sf_applied, {m + ".pt", m + ".eta", m + ".eff_sf_" + wp});
        for (int set = 0; set < 2; ++set) {
            const auto& P = set == 0 ? panels_pair : panels_mu;
            res[set].resize(P.size(), std::vector<std::vector<ROOT::RDF::RResultPtr<TProfile>>>(2));
            for (size_t p = 0; p < P.size(); ++p)
                for (int s = 0; s < 2; ++s) {
                    const std::string cut = Form("%s >= %.17g && %s < %.17g && mu_q %s 0", P[p].col.c_str(), P[p].lo,
                                                 P[p].col.c_str(), P[p].hi, s == 0 ? ">" : "<");
                    const std::string nm = Form("p_%s_%s_leg%d", P[p].name.c_str(), s == 0 ? "pos" : "neg", leg);
                    res[set][p][s].push_back(dl.Filter(cut).Profile1D(
                        ROOT::RDF::TProfile1DModel(nm.c_str(), "", (int)qeta.size() - 1, qeta.data()), "mu_qeta", "mu_sf", "weight"));
                }
        }
    }

    for (int set = 0; set < 2; ++set) {
        const auto& P = set == 0 ? panels_pair : panels_mu;
        const int np = P.size();
        const int ncol = np <= 3 ? np : (int)std::ceil(std::sqrt((double)np)), nrow = (np + ncol - 1) / ncol;   // ncols >= nrows
        TCanvas cv("cv", "", 520 * ncol, 420 * nrow);
        cv.Divide(ncol, nrow);
        std::vector<TObject*> keep;
        for (int p = 0; p < np; ++p) {
            cv.cd(p + 1);
            gPad->SetLeftMargin(0.15); gPad->SetBottomMargin(0.13); gPad->SetGridy();
            TProfile* h[2];
            for (int s = 0; s < 2; ++s) {
                h[s] = static_cast<TProfile*>(res[set][p][s][0]->Clone(Form("h_%d_%d_%d", set, p, s)));
                h[s]->Add(res[set][p][s][1].GetPtr());
                keep.push_back(h[s]);
            }
            h[0]->SetLineColor(kRed + 1);  h[0]->SetMarkerColor(kRed + 1);  h[0]->SetMarkerStyle(20);
            h[1]->SetLineColor(kBlue + 1); h[1]->SetMarkerColor(kBlue + 1); h[1]->SetMarkerStyle(24);
            for (auto* x : h) x->SetMarkerSize(0.45);
            h[0]->SetMinimum(0.80); h[0]->SetMaximum(1.10);
            h[0]->GetXaxis()->SetTitle("q #eta");
            h[0]->GetYaxis()->SetTitle(Form("#LT SF_{reco} #GT (%s)", tight_WP ? "Tight" : "Medium"));
            h[0]->GetXaxis()->SetTitleSize(0.05); h[0]->GetYaxis()->SetTitleSize(0.05);
            // markers only: SF is a deterministic lookup, the bin mean is the quantity (no stat. error bar)
            h[0]->Draw("P"); h[1]->Draw("P same");
            auto* l1 = new TLine(qeta.front(), 1, qeta.back(), 1); l1->SetLineStyle(2); l1->Draw(); keep.push_back(l1);
            TLatex lt; lt.SetNDC(); lt.SetTextSize(0.05);
            const char* var = set == 0 ? "p_{T}^{pair}" : "p_{T}^{#mu}";
            lt.DrawLatex(0.19, 0.84, Form("%.4g < %s < %.4g GeV", P[p].lo, var, P[p].hi));
            if (p == 0) {
                auto* lg = new TLegend(0.19, 0.16, 0.60, 0.30); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.045);
                lg->AddEntry(h[0], "#mu^{+}", "p");
                lg->AddEntry(h[1], "#mu^{-}", "p");
                lg->Draw(); keep.push_back(lg);
                lt.SetTextSize(0.042);
                lt.DrawLatex(0.19, 0.78, "Pythia pp24 fullsim, applied SF (2022 period)");
            }
        }
        const std::string out = pdir + (set == 0 ? "sf_vs_qeta_in_pair_pt_" : "sf_vs_qeta_in_mu_pt_") + wp + "WP.png";
        cv.SaveAs(out.c_str());
        for (auto* o : keep) delete o;
    }
}
