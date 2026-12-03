// diag_dr_mass_lt10_by_pair_pt.cxx -- DIAGNOSIS plot (pp24_mc_effs_rerun_additional_samples.md, R3): reco Delta R of muon pairs
// with m_mumu < 10 GeV (the mass filter of the additional samples 803336-803342), MC-weighted (`weight`), one curve per coarse
// pair-pT bin (ParamsSet::pair_pt_coarse_bins), each normalised to unit area; SS (sign1) left, OS (sign2) right.
// Input: the pp24 FULL mc_trig pair file (combined sample). Only cut: minv < 10 GeV. Also prints, per bin, the weighted fraction
// in Delta R < 0.2, 0.2-1 and 2-3.5 (the Step-3 plateau window).
// Usage (from this directory): root -l -b -q 'diag_dr_mass_lt10_by_pair_pt.cxx+'
#include "../../../MuonObjectsParamsAndHelpers/ParamsSet.h"
#include <ROOT/RDataFrame.hxx>
#include <TCanvas.h>
#include <TH1D.h>
#include <TLegend.h>
#include <TStyle.h>
#include <TColor.h>
#include <TSystem.h>
#include <algorithm>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <vector>

void diag_dr_mass_lt10_by_pair_pt()
{
    const std::string in  = "/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_full_sample/"
                            "muon_pairs_pythia_fullsim_pp24_no_data_resonance_cuts_mc_trig_full.root";
    const std::string out = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/pp_trigger_efficiency/mc_based/dr_fit_statistics_study/";
    gSystem->mkdir(out.c_str(), true);
    ParamsSet ps;
    const std::vector<double>& ept = ps.pair_pt_coarse_bins;
    const int npt = (int)ept.size() - 1;
    if (npt != ParamsSet::N_COARSE_PAIR_PT_BINS) throw std::runtime_error("pair_pt_coarse_bins size mismatch");
    const int ndr = 80; const double drlo = 0., drhi = 4.;   // 0.05 bins (the Step-3 Delta R bin width), up to past the plateau window

    gStyle->SetOptStat(0);
    std::vector<TH1D*> keep;
    const int col[8] = {kBlack, kBlue + 1, kAzure + 7, kGreen + 2, kOrange + 7, kRed + 1, kMagenta + 1, kViolet + 2};
    FILE* txt = std::fopen((out + "dr_mass_lt10_by_pair_pt_fractions.txt").c_str(), "w");
    std::fprintf(txt, "reco pairs with minv < 10 GeV, weighted (combined pp24 FULL mc_trig sample)\n"
                      "sign  pair pT [GeV]        frac dR<0.2   frac 0.2-1   frac 2-3.5   N_eff dR<0.2   N_eff 0.2-1   N_eff 2-3.5\n");
    std::vector<std::string> labs;
    std::vector<std::vector<TH1D*>> hsign;   // [sign][pT bin], unit-normalised (fractions above use the full 0-4 range)
    for (const std::string sg : {"sign1", "sign2"}) {
        const std::string lab = sg == "sign1" ? "SS" : "OS";
        labs.push_back(lab);
        ROOT::RDataFrame d("muon_pair_tree_" + sg, in);
        auto dm = d.Filter("minv < 10", "m < 10 GeV");
        std::vector<ROOT::RDF::RResultPtr<TH1D>> hs;
        for (int i = 0; i < npt; ++i)
            hs.push_back(dm.Filter(Form("pair_pt >= %.10g && pair_pt < %.10g", ept[i], ept[i + 1]))
                           .Histo1D({Form("h_%s_%d", lab.c_str(), i), "", ndr, drlo, drhi}, "dr", "weight"));
        hsign.emplace_back();
        for (int i = 0; i < npt; ++i) {
            TH1D* h = (TH1D*)hs[i]->Clone(Form("hc_%s_%d", lab.c_str(), i)); keep.push_back(h);
            auto frac = [&](double a, double b, double& neff) {
                const int x1 = h->FindFixBin(a + 1e-9), x2 = h->FindFixBin(b - 1e-9);
                double e; const double s = h->IntegralAndError(x1, x2, e);
                neff = e > 0 ? s * s / (e * e) : 0.;
                return s / h->Integral(0, h->GetNbinsX() + 1);
            };
            double n1, n2, n3;
            const double f1 = frac(0., 0.2, n1), f2 = frac(0.2, 1.0, n2), f3 = frac(2.0, 3.5, n3);
            std::fprintf(txt, "%s   [%6.1f, %6.1f)      %9.4f    %9.4f    %9.5f    %11.0f   %11.0f   %11.1f\n",
                         lab.c_str(), ept[i], ept[i + 1], f1, f2, f3, n1, n2, n3);
            const double tot = h->Integral(0, h->GetNbinsX() + 1);
            if (tot > 0) h->Scale(1. / tot);
            h->SetLineColor(col[i]); h->SetLineWidth(2);
            h->SetTitle(";#Delta R;normalized weighted pairs");
            h->GetXaxis()->SetTitleSize(0.045); h->GetYaxis()->SetTitleSize(0.045);
            hsign.back().push_back(h);
        }
    }
    std::fclose(txt);
    // Two views, LINEAR y (user 2026-12-03): Delta R 0-2 (full kinematic reach of m < 10 GeV pairs above 9 GeV) and 0-1 (the Step-3 fit range)
    for (const double xmax : {2.0, 1.0}) {
        TCanvas c(Form("c_%g", xmax), "", 1600, 700);
        c.Divide(2, 1);
        for (int is = 0; is < 2; ++is) {
            c.cd(is + 1);
            gPad->SetLeftMargin(0.13); gPad->SetRightMargin(0.03);
            double ymax = 0.;
            for (TH1D* h : hsign[is]) for (int b = 1; b <= h->FindFixBin(xmax - 1e-9); ++b) ymax = std::max(ymax, h->GetBinContent(b));
            TLegend* leg = new TLegend(0.50, 0.50, 0.96, 0.88); leg->SetTextSize(0.035);
            leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetHeader(Form("%s pairs, m_{#mu#mu} < 10 GeV", labs[is].c_str()));
            for (int i = 0; i < npt; ++i) {
                TH1D* h = hsign[is][i];
                h->GetXaxis()->SetRangeUser(0., xmax - 1e-9);
                h->GetYaxis()->SetRangeUser(0., 1.7 * ymax);
                h->Draw(i ? "hist same" : "hist");
                leg->AddEntry(h, Form("%.1f < p_{T}^{pair} < %.1f GeV", ept[i], ept[i + 1]), "l");
            }
            leg->Draw();
        }
        c.SaveAs((out + Form("dr_mass_lt10_by_pair_pt_ss_os_dr0_%d.png", (int)xmax)).c_str());
    }
}
