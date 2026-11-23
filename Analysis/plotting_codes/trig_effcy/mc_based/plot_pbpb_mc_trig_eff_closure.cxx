// =================================================================================================
// plot_pbpb_mc_trig_eff_closure.cxx -- Pb+Pb (HIJING overlay FULL) union-trigger MC closure versus CENTRALITY, comparison of the
// fitted dR-correction FORMS (user 2026-11-16, docs/tracking/pbpb_overlay_full_efficiencies.md D15). Reads
// FillPbPbMCTrigEffClosure.cxx outputs `_union_formcmp_nocorr_2eta` (D18: barrel / endcap |eta^pair| dR cells, centrality units per pair-pT bin) of the 6 centrality classes only.
//
// Closure C = Sum_{pairs firing single mu4 (either leg)} w / p  /  Sum_{all pairs} w, integrated over 9 < pT^pair < 74.24 GeV (the
// ParamsSet::pair_pt_coarse_bins edge; the fitting-form choice excludes high pT, user) and all eta^pair, per centrality class,
// conditional (binomial-correct) error. Series = the file's form combinations (keys from `form_combos`):
//   p = eps_dR^single(dR) (eps1 + eps2) - eps1 eps2 eps_dR^cross(dR), both FITTED (Step-3 form / Step-4 form).
// Left pad: all opposite-sign pairs; right pad: the single-b signal region.
// Output (PNG): <plots>/pbpb_trigger_efficiency/mc_based/closure_vs_centrality/form_comparison_closure_vs_centrality_below_74GeV.png
// Usage: root -l -b -q 'plot_pbpb_mc_trig_eff_closure.cxx+'
// =================================================================================================
#include <TCanvas.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TNamed.h>
#include <TPad.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>
#include <cmath>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "dr_correction_sample_cfg.h"
#include "../../../MuonObjectsParamsAndHelpers/ParamsSet.h"

namespace PbPbClosurePlot {
TH2D* Get2(TFile& f, const std::string& n)
{
    auto* h = dynamic_cast<TH2D*>(f.Get(n.c_str()));
    if (!h) throw std::runtime_error("plot_pbpb_mc_trig_eff_closure: missing " + n + " in " + f.GetName());
    return h;
}
// closure of series k over pair-pT bins [1, bz] x all eta^pair, conditional error sqrt(A - R B)/D
std::pair<double, double> Closure(TFile& f, const std::string& ver, const std::string& k, int bz)
{
    const std::string pre = "h_closure_" + ver + "_";
    TH2D* d = Get2(f, pre + "den");
    const int ny = d->GetNbinsY();
    const double D = d->Integral(1, bz, 1, ny);
    const double N = Get2(f, pre + "num_" + k)->Integral(1, bz, 1, ny);
    const double A = Get2(f, pre + "A_" + k)->Integral(1, bz, 1, ny), B = Get2(f, pre + "B_" + k)->Integral(1, bz, 1, ny);
    const double R = N / D;
    return {R, std::sqrt(std::max(0.0, A - R * B)) / D};
}
std::string FormText(const std::string& m)
{
    if (m == "expo_enh")       return "exp.";
    if (m == "polyu_enh_rp05") return "poly.";
    throw std::runtime_error("plot_pbpb_mc_trig_eff_closure: unknown dR fit form '" + m + "'");
}
// axis-bin version: one line, starred for 50-80 %; the caveat is the corner footnote kCtrFootnote (D3)
std::string CtrAxisLabel(int lo, int hi) { return hi == 80 ? Form("%d-%d%%*", lo, hi) : Form("%d-%d%%", lo, hi); }
const char* kCtrFootnote = DrCorrMCCtrFootnote();
}  // namespace PbPbClosurePlot

void plot_pbpb_mc_trig_eff_closure()
{
    using namespace PbPbClosurePlot;
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0); gStyle->SetOptTitle(0);
    const std::string plot_root = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/pbpb_trigger_efficiency/mc_based/";
    static const ParamsSet pms{};
    const auto& cpt = pms.pair_pt_coarse_bins;
    const double pt_zoom = cpt.at(cpt.size() - 3);
    if (std::fabs(pt_zoom - 74.0) > 1.0) throw std::runtime_error(Form("pair_pt_coarse_bins changed: zoom edge %g is not ~74 GeV", pt_zoom));

    const int nctr = 6;
    std::vector<std::string> keys, legs;
    std::vector<std::vector<std::vector<std::pair<double, double>>>> C;   // [version][series][ctr]
    std::vector<int> clo, chi;
    for (int ib = 0; ib < nctr; ++ib) {
        const DrCorrSample cfg = GetDrCorrSample("overlay", true, 24, ib);
        clo.push_back(cfg.ctr_lo); chi.push_back(cfg.ctr_hi);
        const std::string in = DrCorrClosureFile(cfg, true, "_union_formcmp_" + std::string(DrCorrD18Mode()));
        TFile f(in.c_str(), "READ");
        if (f.IsZombie()) throw std::runtime_error("plot_pbpb_mc_trig_eff_closure: cannot open " + in);
        auto* fk = dynamic_cast<TNamed*>(f.Get("form_combos"));
        if (!fk) throw std::runtime_error("plot_pbpb_mc_trig_eff_closure: no form_combos in " + in);
        std::vector<std::string> v;
        {
            std::string all = fk->GetTitle(), k;
            for (size_t a = 0; a <= all.size(); ++a)
                if (a == all.size() || all[a] == ',') { if (!k.empty()) v.push_back(k); k.clear(); } else k += all[a];
        }
        if (ib == 0) {
            keys = v;
            for (const auto& k : keys) {
                auto* fc = dynamic_cast<TNamed*>(f.Get(("combo_" + k).c_str()));
                if (!fc) throw std::runtime_error("plot_pbpb_mc_trig_eff_closure: no combo_" + k);
                const std::string t = fc->GetTitle();
                const size_t bar = t.find('|');
                legs.push_back("#varepsilon_{#DeltaR}^{cross} " + FormText(t.substr(0, bar)) + ", #varepsilon_{#DeltaR}^{single} " + FormText(t.substr(bar + 1)));
            }
            C.assign(2, std::vector<std::vector<std::pair<double, double>>>(keys.size(), std::vector<std::pair<double, double>>(nctr)));
        } else if (v != keys) throw std::runtime_error("plot_pbpb_mc_trig_eff_closure: form combinations differ between centrality files");
        const TAxis* ax = Get2(f, "h_closure_all_os_den")->GetXaxis();
        int bz = -1;
        for (int b = 1; b <= ax->GetNbins(); ++b) if (std::fabs(ax->GetBinUpEdge(b) - pt_zoom) < 1e-6 * pt_zoom) bz = b;
        if (bz < 1) throw std::runtime_error("plot_pbpb_mc_trig_eff_closure: 74 GeV edge is not a closure-axis edge");
        for (int iv = 0; iv < 2; ++iv)
            for (size_t k = 0; k < keys.size(); ++k) C[iv][k][ib] = Closure(f, iv == 0 ? "all_os" : "signal", keys[k], bz);
    }

    const std::string sdir = plot_root + "closure_vs_centrality/";
    gSystem->mkdir(sdir.c_str(), kTRUE);
    TCanvas c("c_incl", "", 1800, 820);
    TPad top("top", "", 0, 0.80, 1, 1); top.Draw();
    TPad left("left", "", 0, 0, 0.5, 0.80); left.Draw();
    TPad right("right", "", 0.5, 0, 1, 0.80); right.Draw();
    const Color_t col[3] = {kBlue + 1, kOrange + 7, kMagenta + 1};
    const int mk[3] = {20, 22, 33};
    if (keys.size() > 3) throw std::runtime_error("plot_pbpb_mc_trig_eff_closure: at most 3 form combinations");
    std::vector<TObject*> keep;
    std::vector<TGraphErrors*> legg;
    const char* vname[2] = {"all opposite-sign pairs", "single-b signal region"};
    for (int iv = 0; iv < 2; ++iv) {
        TPad& p = iv == 0 ? left : right;
        p.cd(); p.SetLeftMargin(0.14); p.SetBottomMargin(0.12); p.SetRightMargin(0.03); p.SetTopMargin(0.08);
        double lo = 1.0, hi = 1.0;
        for (size_t k = 0; k < keys.size(); ++k)
            for (int ib = 0; ib < nctr; ++ib) { lo = std::min(lo, C[iv][k][ib].first - C[iv][k][ib].second); hi = std::max(hi, C[iv][k][ib].first + C[iv][k][ib].second); }
        const double pad = 0.15 * (hi - lo) + 0.005;
        auto* fr = new TH1D(Form("fr%d", iv), ";FCal centrality class;#Sigma_{fired} w_{MC}/p / #Sigma_{all} w_{MC}", nctr, 0, nctr);
        fr->SetDirectory(nullptr); keep.push_back(fr);
        for (int ib = 0; ib < nctr; ++ib) fr->GetXaxis()->SetBinLabel(ib + 1, CtrAxisLabel(clo[ib], chi[ib]).c_str());
        fr->GetYaxis()->SetRangeUser(lo - pad, hi + pad);
        fr->GetXaxis()->SetLabelSize(0.050); fr->GetYaxis()->SetLabelSize(0.040); fr->GetYaxis()->SetTitleSize(0.045);
        fr->GetXaxis()->SetTitleSize(0.045); fr->GetYaxis()->SetTitleOffset(1.45);
        fr->Draw("AXIS");
        auto* l = new TLine(0, 1, nctr, 1); l->SetLineStyle(2); l->SetLineColor(kGray + 2); l->Draw(); keep.push_back(l);
        for (size_t k = 0; k < keys.size(); ++k) {
            auto* g = new TGraphErrors();
            for (int ib = 0; ib < nctr; ++ib) {
                g->SetPoint(ib, ib + 0.35 + 0.15 * k, C[iv][k][ib].first);
                g->SetPointError(ib, 0, C[iv][k][ib].second);
            }
            g->SetMarkerStyle(mk[k]); g->SetMarkerColor(col[k]); g->SetLineColor(col[k]); g->SetMarkerSize(1.5);
            g->Draw("P SAME"); keep.push_back(g);
            if (iv == 0) legg.push_back(g);
        }
        TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.045);
        t.DrawLatex(0.17, 0.86, Form("%s, %.4g < p_{T}^{pair} < %.4g GeV", vname[iv], cpt.front(), pt_zoom));
        t.SetTextSize(0.035); t.DrawLatex(0.60, 0.15, kCtrFootnote);
    }
    top.cd();
    TLatex h; h.SetNDC(); h.SetTextFont(42);
    h.SetTextSize(0.11);
    h.DrawLatex(0.01, 0.80, "Pythia8 + HIJING overlay, Pb+Pb 2024 conditions, Tight muons, single mu4 (either leg)");
    h.SetTextSize(0.085);
    h.DrawLatex(0.01, 0.56, (std::string("p = #varepsilon_{#DeltaR}^{single}(#varepsilon_{1}+#varepsilon_{2}) #minus #varepsilon_{1}#varepsilon_{2}#varepsilon_{#DeltaR}^{cross},  "
                            "#varepsilon_{#DeltaR} ") + DrCorrD18CellText() + ", 1 in a cell without an accepted fit").c_str());
    h.DrawLatex(0.01, 0.36, "exp.: f = C + A exp[#minusln(100) (#DeltaR/R_{e})^{p}], R_{e} #leq 0.3;   poly.: f = C + u^{2}[A + a_{3}(u#minus1) + a_{4}(u^{2}#minus1)], u = max(0, 1 #minus #DeltaR/0.5);   A #geq 0");
    TLegend lg(0.01, 0.0, 0.99, 0.28); lg.SetNColumns((int)keys.size()); lg.SetBorderSize(0); lg.SetFillStyle(0); lg.SetTextFont(42); lg.SetTextSize(0.085);
    for (size_t k = 0; k < keys.size(); ++k) lg.AddEntry(legg[k], legs[k].c_str(), "pe");
    lg.Draw();
    const std::string png = sdir + "form_comparison_closure_vs_centrality_below_74GeV.png";
    c.SaveAs(png.c_str());
    for (int iv = 0; iv < 2; ++iv)
        for (size_t k = 0; k < keys.size(); ++k) {
            std::cout << vname[iv] << " | " << keys[k] << ":";
            for (int ib = 0; ib < nctr; ++ib) std::cout << Form(" %d-%d%% %.4f+-%.4f", clo[ib], chi[ib], C[iv][k][ib].first, C[iv][k][ib].second);
            std::cout << std::endl;
        }
    for (auto* o : keep) delete o;
}
