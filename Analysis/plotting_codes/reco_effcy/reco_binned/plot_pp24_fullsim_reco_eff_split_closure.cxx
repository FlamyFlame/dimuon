// =================================================================================================
// plot_pp24_fullsim_reco_eff_split_closure.cxx
//
// Plots of the split-sample reco-efficiency closure (fill_pp24_fullsim_reco_eff_split_closure.C;
// docs/tracking/pair_eta_w_shape_reco_eff_closure.md). Diagnosis plots (investigation).
//   split_nominal/    : MC truth vs reco corrected by 1/eps_A, MC prior (w = 1)       + ratio pad
//   split_reweighted/ : same with the data-like within-cell eta^pair prior (w = w_k)  + ratio pad
//   comparison/       : both closure ratios overlaid + reweighted/nominal
// Views: pt_in_eta (pair pT in coarse eta^pair panels), eta_in_pt, m_in_pt (coarse pair-pT panels).
// Errors = RMS over the Poisson bootstrap replicas (x bins 2..N of the filler's TH2D).
// Usage: root -l -b -q 'plot_pp24_fullsim_reco_eff_split_closure.cxx+(true)'
// =================================================================================================
#include <cmath>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include <TCanvas.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TVectorD.h>

#include "../../../MuonObjectsParamsAndHelpers/FullSimSampleType.h"

namespace {
struct Series { std::vector<double> v, e; };

// value (replica 0) and bootstrap RMS of a flat-bin range [b0, b0+n) of a (replica, bin) TH2D;
// ratio mode: num/den per replica
Series Extract(TH2D* num, TH2D* den, int b0, int n, TH2D* num2 = nullptr, TH2D* den2 = nullptr)
{
    const int NR = num->GetNbinsX();
    Series s; s.v.assign(n, 0); s.e.assign(n, 0);
    auto val = [&](int r, int b) {
        double x = num->GetBinContent(r, b);
        if (den) { const double d = den->GetBinContent(r, b); x = d > 0 ? x / d : 0; }
        if (num2) {   // double ratio (num/den)/(num2/den2)
            const double d2 = den2->GetBinContent(r, b), n2 = num2->GetBinContent(r, b);
            const double y = (d2 > 0) ? n2 / d2 : 0;
            x = y > 0 ? x / y : 0;
        }
        return x;
    };
    for (int i = 0; i < n; ++i) {
        const int b = b0 + i + 1;
        s.v[i] = val(1, b);
        double ss = 0; int k = 0;
        for (int r = 2; r <= NR; ++r) { ss += std::pow(val(r, b) - s.v[i], 2); ++k; }
        s.e[i] = k ? std::sqrt(ss / k) : 0;
    }
    return s;
}

TH1D* MakeHist(const std::string& name, const std::vector<double>& edges, const Series& s, bool per_width)
{
    auto* h = new TH1D(name.c_str(), "", edges.size() - 1, edges.data());
    for (size_t i = 0; i + 1 < edges.size(); ++i) {
        const double w = per_width ? edges[i + 1] - edges[i] : 1.;
        h->SetBinContent(i + 1, s.v[i] / w);
        h->SetBinError(i + 1, s.e[i] / w);
    }
    return h;
}

std::vector<double> Vec(TFile* f, const char* n)
{
    auto* v = (TVectorD*)f->Get(n);
    if (!v) throw std::runtime_error(std::string("missing ") + n);
    return std::vector<double>(v->GetMatrixArray(), v->GetMatrixArray() + v->GetNrows());
}

std::string Range(double lo, double hi, const char* var, const char* unit)
{
    return Form("%.4g < %s < %.4g%s", lo, var, hi, unit);
}
}  // namespace

void plot_pp24_fullsim_reco_eff_split_closure(bool tight_WP = true)
{
    gROOT->SetBatch(true);
    gStyle->SetOptStat(0);
    const std::string wp = tight_WP ? "tight" : "medium";
    const std::string sample_dir = FullSimSampleInputDir(FullSimSampleType::pp, false);
    const std::string in = FullSimRecoEffDir(sample_dir) + "closure/pair_reco_eff_split_closure_pp24_full_" + wp + "WP.root";
    std::unique_ptr<TFile> f(TFile::Open(in.c_str(), "READ"));
    if (!f || f->IsZombie()) throw std::runtime_error("cannot open " + in);
    const std::string pdir = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/pp24_reco_effcy_plots/" + wp
                           + "/signal_region/all_os/reco_binned/closure/";
    for (const char* sd : {"split_nominal", "split_reweighted", "comparison"}) gSystem->mkdir((pdir + sd).c_str(), true);

    const auto ept = Vec(f.get(), "edges_pt"), eeta = Vec(f.get(), "edges_eta"), em = Vec(f.get(), "edges_m"),
               ept150 = Vec(f.get(), "edges_pt150");
    struct V { std::string name; std::vector<double> x, panel; std::string xt, pvar, punit; bool logx, per_width; };
    const std::vector<V> views = {
        {"pt_in_eta", ept150, eeta, "p_{T}^{pair} [GeV]", "#eta^{pair}", "", true, true},
        {"eta_in_pt", eeta, ept, "#eta^{pair}", "p_{T}^{pair}", " GeV", false, true},
        {"m_in_pt", em, ept, "m_{#mu#mu} [GeV]", "p_{T}^{pair}", " GeV", false, true}};

    for (const auto& v : views) {
        auto g = [&](const char* s) {
            auto* h = (TH2D*)f->Get(("h_" + v.name + "_" + s).c_str());
            if (!h) throw std::runtime_error("missing h_" + v.name + "_" + s);
            return h; };
        TH2D *tn = g("truth_nom"), *cn = g("corr_nom"), *tr = g("truth_rw"), *cr = g("corr_rw");
        const int nx = v.x.size() - 1, np = v.panel.size() - 1;
        const int ncol = (int)std::floor(std::sqrt((double)np)), nrow = (np + ncol - 1) / ncol;

        // ---- per-variant closure plots
        for (int var = 0; var < 2; ++var) {
            TH2D *t = var ? tr : tn, *c = var ? cr : cn;
            const std::string sub = var ? "split_reweighted" : "split_nominal";
            TCanvas cv("cv", "", 420 * ncol, 400 * nrow);
            cv.Divide(ncol, nrow);
            std::vector<TObject*> keep;
            for (int p = 0; p < np; ++p) {
                cv.cd(p + 1);
                auto* top = new TPad(Form("t%d", p), "", 0, 0.32, 1, 1); top->SetBottomMargin(0.02); top->SetLeftMargin(0.16); top->SetTopMargin(0.10);
                auto* bot = new TPad(Form("b%d", p), "", 0, 0, 1, 0.32); bot->SetTopMargin(0.02); bot->SetBottomMargin(0.32); bot->SetLeftMargin(0.16);
                top->Draw(); bot->Draw(); keep.push_back(top); keep.push_back(bot);
                const Series st = Extract(t, nullptr, p * nx, nx), sc = Extract(c, nullptr, p * nx, nx), sr = Extract(c, t, p * nx, nx);
                TH1D* ht = MakeHist(Form("ht_%s_%d_%d", v.name.c_str(), var, p), v.x, st, v.per_width);
                TH1D* hc = MakeHist(Form("hc_%s_%d_%d", v.name.c_str(), var, p), v.x, sc, v.per_width);
                TH1D* hr = MakeHist(Form("hr_%s_%d_%d", v.name.c_str(), var, p), v.x, sr, false);
                keep.push_back(ht); keep.push_back(hc); keep.push_back(hr);
                top->cd(); top->SetLogx(v.logx); top->SetLogy(v.logx);
                ht->SetLineColor(kBlack); ht->SetLineWidth(2);
                hc->SetLineColor(kRed + 1); hc->SetMarkerColor(kRed + 1); hc->SetMarkerStyle(20); hc->SetMarkerSize(0.7);
                const double ymax = std::max(ht->GetBinContent(ht->GetMaximumBin()), hc->GetBinContent(hc->GetMaximumBin()));
                ht->SetMaximum(v.logx ? ymax * 30 : ymax * 1.45);
                if (v.logx) ht->SetMinimum(ymax * 1e-6); else ht->SetMinimum(0);
                ht->GetYaxis()->SetTitle(v.per_width ? "MC yield / bin width [a.u.]" : "MC yield [a.u.]");
                ht->GetYaxis()->SetTitleSize(0.055); ht->GetYaxis()->SetLabelSize(0.05); ht->GetXaxis()->SetLabelSize(0);
                ht->Draw("hist"); hc->Draw("E1 same");
                TLatex lt; lt.SetNDC(); lt.SetTextSize(0.055);
                lt.DrawLatex(0.20, 0.83, Range(v.panel[p], v.panel[p + 1], v.pvar.c_str(), v.punit.c_str()).c_str());
                if (p == 0) {
                    auto* lg = new TLegend(0.45, 0.62, 0.93, 0.82); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.05);
                    lg->AddEntry(ht, "truth (half B)", "l");
                    lg->AddEntry(hc, "reco #times 1/#varepsilon_{A}", "pe");
                    lg->Draw(); keep.push_back(lg);
                    lt.SetTextSize(0.045);
                    lt.DrawLatex(0.20, 0.06, var ? "Pythia pp24, data-like #eta^{pair} prior in cell" : "Pythia pp24, MC prior");
                }
                bot->cd(); bot->SetLogx(v.logx); bot->SetGridy();
                hr->SetMarkerStyle(20); hr->SetMarkerSize(0.7); hr->SetLineColor(kRed + 1); hr->SetMarkerColor(kRed + 1);
                hr->SetMinimum(0.8); hr->SetMaximum(1.2);
                hr->GetYaxis()->SetTitle("corrected / truth"); hr->GetYaxis()->SetNdivisions(505);
                hr->GetYaxis()->SetTitleSize(0.11); hr->GetYaxis()->SetTitleOffset(0.62); hr->GetYaxis()->SetLabelSize(0.10);
                hr->GetXaxis()->SetTitle(v.xt.c_str()); hr->GetXaxis()->SetTitleSize(0.12); hr->GetXaxis()->SetLabelSize(0.10);
                hr->Draw("E1");
                auto* l1 = new TLine(v.x.front(), 1, v.x.back(), 1); l1->SetLineStyle(2); l1->Draw(); keep.push_back(l1);
            }
            cv.SaveAs((pdir + sub + "/closure_" + v.name + "_" + wp + "WP.png").c_str());
            for (auto* o : keep) delete o;
        }

        // ---- comparison: both closure ratios + reweighted/nominal
        TCanvas cv("cv2", "", 420 * ncol, 400 * nrow);
        cv.Divide(ncol, nrow);
        std::vector<TObject*> keep;
        for (int p = 0; p < np; ++p) {
            cv.cd(p + 1); gPad->SetLogx(v.logx); gPad->SetGridy(); gPad->SetLeftMargin(0.16); gPad->SetBottomMargin(0.14);
            const Series a = Extract(cn, tn, p * nx, nx), b = Extract(cr, tr, p * nx, nx), d = Extract(cr, tr, p * nx, nx, cn, tn);
            TH1D* ha = MakeHist(Form("ha_%s_%d", v.name.c_str(), p), v.x, a, false);
            TH1D* hb = MakeHist(Form("hb_%s_%d", v.name.c_str(), p), v.x, b, false);
            TH1D* hd = MakeHist(Form("hd_%s_%d", v.name.c_str(), p), v.x, d, false);
            keep.push_back(ha); keep.push_back(hb); keep.push_back(hd);
            ha->SetLineColor(kBlue + 1); ha->SetMarkerColor(kBlue + 1); ha->SetMarkerStyle(20); ha->SetMarkerSize(0.7);
            hb->SetLineColor(kRed + 1);  hb->SetMarkerColor(kRed + 1);  hb->SetMarkerStyle(21); hb->SetMarkerSize(0.7);
            hd->SetLineColor(kBlack);    hd->SetLineWidth(2);
            ha->SetMinimum(0.8); ha->SetMaximum(1.25);
            ha->GetYaxis()->SetTitle("ratio"); ha->GetXaxis()->SetTitle(v.xt.c_str());
            ha->GetXaxis()->SetTitleSize(0.05); ha->GetYaxis()->SetTitleSize(0.05);
            ha->Draw("E1"); hb->Draw("E1 same"); hd->Draw("hist same");
            auto* l1 = new TLine(v.x.front(), 1, v.x.back(), 1); l1->SetLineStyle(2); l1->Draw(); keep.push_back(l1);
            TLatex lt; lt.SetNDC(); lt.SetTextSize(0.05);
            lt.DrawLatex(0.20, 0.85, Range(v.panel[p], v.panel[p + 1], v.pvar.c_str(), v.punit.c_str()).c_str());
            if (p == 0) {
                auto* lg = new TLegend(0.20, 0.15, 0.90, 0.33); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.042);
                lg->AddEntry(ha, "corrected / truth, MC prior", "pe");
                lg->AddEntry(hb, "corrected / truth, data-like #eta^{pair} prior", "pe");
                lg->AddEntry(hd, "data-like prior / MC prior", "l");
                lg->Draw(); keep.push_back(lg);
            }
        }
        cv.SaveAs((pdir + "comparison/closure_ratio_" + v.name + "_" + wp + "WP.png").c_str());
        for (auto* o : keep) delete o;
    }
}
