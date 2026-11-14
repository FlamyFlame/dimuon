// Explorative sanity plots of the Pb+Pb mixed-event combinatoric template built from SINGLE-MUON-ONLY events
// (template_fit_analysis_decisions.md TF10 §4c, Step 7). Diagnosis-type plots (exempt from /review-plot).
//
// Per centrality bin and WP, shape comparison (each curve normalized to unit area, per unit x):
//   mixed OS / SS with the provisional weight 1/(eps1*eps2), mixed OS with 1/eps_union and unweighted,
//   data OS / SS (trigger-only weight 1/eps_union).
// Quantities: dphi, pair pT, eta^pair, m_mumu (integrated), m_mumu in the 8 coarse pair-pT bins, m_mumu in the
// coarse eta^pair cells; each for the 0-4 GeV view and the fit window (range labels read from the histogram axes).
// Input histograms h1d_tfsc_* / h2d_tfsc_* from RDFBasedHistFillingPbPb (low_mass_template_calc pass).
//
// Usage: root -l -b -q 'plot_mixed_event_single_mu_only_sanity.C+("tight")'   (or "medium")
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TKey.h>
#include <TROOT.h>
#include <cmath>
#include <algorithm>
#include <iostream>
#include <tuple>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
const std::string kDataArea = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/";
const std::string kInDir    = kDataArea + "pbpb_2024/";

struct Curve { std::string file_key, wsuf, sgn, label; int color, lstyle, marker; bool is_data; };

TFile* OpenOrThrow(const std::string& p){
    TFile* f = TFile::Open(p.c_str(), "READ");
    if (!f || f->IsZombie()) throw std::runtime_error("cannot open " + p);
    return f;
}

TH1* GetOrThrow(TFile* f, const std::string& name){
    TH1* h = dynamic_cast<TH1*>(f->Get(name.c_str()));
    if (!h) throw std::runtime_error("missing histogram " + name + " in " + f->GetName());
    return h;
}

// unit-area density (per unit x); empty -> left as is
void NormShape(TH1* h){
    const double I = h->Integral();
    if (I > 0) h->Scale(1.0 / I, "width");
}

void Style(TH1* h, const Curve& c){
    h->SetLineColor(c.color); h->SetMarkerColor(c.color); h->SetLineStyle(c.lstyle); h->SetLineWidth(2);
    if (c.is_data){ h->SetMarkerStyle(c.marker); h->SetMarkerSize(0.8); } else h->SetMarkerSize(0);
}

void DrawSet(std::vector<TH1*>& hs, const std::vector<Curve>& cs, bool logy, const std::string& xt,
             const std::vector<std::string>& header, bool legend){
    // y range from bin contents; data points whose error exceeds their content (single entries in sparse
    // cells) do not set the scale. x range: the populated bins of any curve, one bin of margin.
    double ymax = 0, ymin = 1e30;
    int bmin = hs[0]->GetNbinsX(), bmax = 1;
    for (size_t i = 0; i < hs.size(); ++i) for (int b = 1; b <= hs[i]->GetNbinsX(); ++b){
        const double v = hs[i]->GetBinContent(b);
        if (v <= 0) continue;
        bmin = std::min(bmin, b); bmax = std::max(bmax, b);
        if (cs[i].is_data && hs[i]->GetBinError(b) >= v) continue;
        ymax = std::max(ymax, cs[i].is_data ? v + hs[i]->GetBinError(b) : v);
        ymin = std::min(ymin, v);
    }
    if (bmin <= bmax) hs[0]->GetXaxis()->SetRange(std::max(1, bmin - 1), std::min(hs[0]->GetNbinsX(), bmax + 1));
    for (size_t i = 0; i < hs.size(); ++i){
        TH1* h = hs[i];
        if (i == 0){
            h->GetXaxis()->SetTitle(xt.c_str());
            h->GetXaxis()->SetTitleOffset(1.15); h->GetXaxis()->SetMoreLogLabels(); h->GetXaxis()->SetNoExponent();
            h->GetYaxis()->SetTitle("normalized to unit area");
            if (logy){ h->SetMaximum(ymax * 300); h->SetMinimum(ymin > 0 && ymin < 1e30 ? ymin * 0.3 : 1e-6); }
            else     { h->SetMaximum(ymax * 1.45); h->SetMinimum(0); }
        }
        h->Draw(i == 0 ? (cs[i].is_data ? "E1" : "HIST") : (cs[i].is_data ? "E1 SAME" : "HIST SAME"));
    }
    TLatex lt; lt.SetNDC(); lt.SetTextSize(0.040); lt.SetTextFont(42);
    for (size_t i = 0; i < header.size(); ++i) lt.DrawLatex(0.16, 0.86 - 0.05 * i, header[i].c_str());
    if (legend){
        TLegend* lg = new TLegend(0.58, 0.60, 0.92, 0.90);
        lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.033);
        for (size_t i = 0; i < hs.size(); ++i) lg->AddEntry(hs[i], cs[i].label.c_str(), cs[i].is_data ? "PE" : "L");
        lg->Draw();
    }
}
} // namespace

void plot_mixed_event_single_mu_only_sanity(const std::string wp = "tight",
    const std::string outdir_base = kDataArea + "plots/template_fitting/mixed_event_single_mu_only_20261113/pbpb24/")
{
    if (outdir_base.rfind(kDataArea, 0) != 0) throw std::runtime_error("outdir must be under " + kDataArea);
    if (wp != "tight" && wp != "medium") throw std::runtime_error("wp must be tight or medium");
    gROOT->SetBatch(true);
    gStyle->SetOptStat(0); gStyle->SetOptTitle(0);
    gStyle->SetPadLeftMargin(0.14); gStyle->SetPadBottomMargin(0.13); gStyle->SetPadTopMargin(0.05); gStyle->SetPadRightMargin(0.04);
    TH1::AddDirectory(false);

    const std::string wps = (wp == "tight") ? "" : "_medium_wp";
    std::map<std::string, TFile*> f;
    f["data"]  = OpenOrThrow(kInDir + "histograms_real_pairs_pbpb_2024_single_mu4_no_trg_plots_nominal" + wps + "_template_fit.root");
    f["mixed"] = OpenOrThrow(kInDir + "histograms_real_pairs_pbpb_2024_single_mu4_no_trg_plots_nominal" + wps + "_template_fit_mixed_event_single_mu_only.root");

    const std::vector<Curve> curves = {
        {"mixed", "",        "op", "mixed OS, 1/(#varepsilon_{1}#varepsilon_{2})", kRed+1,   1, 0,  false},
        {"mixed", "",        "ss", "mixed SS, 1/(#varepsilon_{1}#varepsilon_{2})", kRed+1,   2, 0,  false},
        {"mixed", "_wunion", "op", "mixed OS, 1/#varepsilon_{union}",              kAzure+2, 1, 0,  false},
        {"mixed", "_wnone",  "op", "mixed OS, unweighted",                         kGreen+2, 1, 0,  false},
        {"data",  "",        "ss", "data SS",                                      kBlack,   1, 24, true},
        {"data",  "",        "op", "data OS",                                      kBlack,   1, 20, true},
    };

    // centrality bins: discovered from the data file keys (never retyped)
    std::vector<std::string> ctrs;
    { TIter nx(f["data"]->GetListOfKeys()); TKey* k;
      const std::string pre = "h1d_tfsc_minv_m0_4_op_";
      while ((k = (TKey*)nx())){ std::string n = k->GetName(); if (n.rfind(pre, 0) == 0) ctrs.push_back(n.substr(pre.size())); } }
    if (ctrs.empty()) throw std::runtime_error("no h1d_tfsc_* histograms in the data file (refill the template pass)");

    // mass-range labels from the histogram axes themselves (never retyped)
    std::vector<std::pair<std::string, std::string>> ranges;
    for (const std::string rng : {"m0_4", "mtf"}){
        TH1* h = GetOrThrow(f["data"], "h1d_tfsc_minv_" + rng + "_op_" + ctrs.at(0));
        ranges.push_back({rng, Form("%.3g < m_{#mu#mu} < %.3g GeV", h->GetXaxis()->GetXmin(), h->GetXaxis()->GetXmax())});
    }
    const std::vector<std::tuple<std::string, std::string, bool, bool>> q1d = { // name, x title, logx, logy
        {"dphi", "#Delta#phi", false, false}, {"pair_pt", "p_{T}^{pair} [GeV]", true, true},
        {"pair_eta", "#eta^{pair}", false, false}, {"minv", "m_{#mu#mu} [GeV]", false, false}};
    const std::string wpl = (wp == "tight") ? "Tight" : "Medium";

    for (const auto& ctr : ctrs){
        std::string ctr_lab = ctr.substr(3); ctr_lab.replace(ctr_lab.find('_'), 1, "-");
        const std::string od = outdir_base + wp + "/" + ctr + "/";
        gSystem->mkdir(od.c_str(), true);
        for (const auto& [rng, rlab] : ranges){
            const std::vector<std::string> hdr = {"Pb+Pb 2024, " + ctr_lab + " %, " + wpl, rlab};
            for (const auto& [q, xt, logx, logy] : q1d){
                std::vector<TH1*> hs;
                for (const auto& c : curves){
                    TH1* h = (TH1*)GetOrThrow(f[c.file_key], "h1d_tfsc_" + q + "_" + rng + "_" + c.sgn + c.wsuf + "_" + ctr)->Clone();
                    NormShape(h); Style(h, c); hs.push_back(h);
                }
                TCanvas cv("cv", "", 800, 650); cv.SetLogx(logx); cv.SetLogy(logy);
                DrawSet(hs, curves, logy, xt, hdr, true);
                cv.SaveAs((od + q + "_" + rng + ".png").c_str());
                for (auto* h : hs) delete h;
            }
            // m_mumu in coarse pair-pT bins / coarse eta^pair cells
            for (const auto& [axis, axlab, unit] : std::vector<std::tuple<std::string, std::string, std::string>>{
                     {"pair_pt_coarse", "p_{T}^{pair}", " GeV"}, {"pair_eta_coarse", "#eta^{pair}", ""}}){
                TH2* ref = (TH2*)GetOrThrow(f["data"], "h2d_tfsc_minv_vs_" + axis + "_" + rng + "_op_" + ctr);
                const int nb = ref->GetNbinsX();
                const int ncol = (int)std::ceil(std::sqrt((double)nb));
                const int nrow = (int)std::ceil((double)nb / ncol);
                TCanvas cv("cvg", "", 450 * ncol, 400 * nrow);
                cv.Divide(ncol, nrow);
                std::vector<TH1*> keep;
                for (int ib = 1; ib <= nb; ++ib){
                    cv.cd(ib);
                    std::vector<TH1*> hs;
                    for (const auto& c : curves){
                        TH2* h2 = (TH2*)GetOrThrow(f[c.file_key], "h2d_tfsc_minv_vs_" + axis + "_" + rng + "_" + c.sgn + c.wsuf + "_" + ctr);
                        TH1* h = h2->ProjectionY(Form("p_%s_%s%s_%d", c.file_key.c_str(), c.sgn.c_str(), c.wsuf.c_str(), ib), ib, ib);
                        NormShape(h); Style(h, c); hs.push_back(h); keep.push_back(h);
                    }
                    const std::string bl = Form("%.4g < %s < %.4g%s", ref->GetXaxis()->GetBinLowEdge(ib), axlab.c_str(),
                                                ref->GetXaxis()->GetBinUpEdge(ib), unit.c_str());
                    DrawSet(hs, curves, false, "m_{#mu#mu} [GeV]", {ib == 1 ? hdr[0] : std::string(""), bl}, ib == 1);
                }
                cv.SaveAs((od + "minv_in_" + axis + "_bins_" + rng + ".png").c_str());
                for (auto* h : keep) delete h;
            }
        }
    }
    for (auto& [k, fp] : f) fp->Close();
    std::cout << "[plot_mixed_event_single_mu_only_sanity] wrote " << outdir_base + wp << std::endl;
}
