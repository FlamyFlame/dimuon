// =================================================================================================
// plot_pp24_tp_tag_gap_variants.cxx  (diagnosis)
//
// pp24 data T&P single-muon mu4 efficiency vs q*eta: gap cut on the probe only (nominal) vs on tag AND probe.
// Input: fill_pp24_tp_tag_gap_variants.C output. Efficiency = num/den (unweighted counts, Clopper-Pearson),
// ratio panel = tag+probe / probe-only (the tag+probe sample is a subset -> ratio errors are conservative).
//   1) pT-integrated (4.5-100 GeV, the full ParamsSet::single_mu_pt_coarse_bins range): one PNG, one pad.
//   2) one pad per single_mu_pt_coarse_bins bin (read from the histogram axis): one PNG.
//
// Usage: root -l -b -q 'plot_pp24_tp_tag_gap_variants.cxx+'
// =================================================================================================
#include <TFile.h>
#include <TH2D.h>
#include <TH1D.h>
#include <TGraphAsymmErrors.h>
#include <TCanvas.h>
#include <TPad.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TLine.h>
#include <TStyle.h>
#include <TSystem.h>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
const char* kIn  = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/pp_2024/trig_eff_tag_gap_study/tp_tag_gap_variants_pp24_single_mu4.root";
const char* kOut = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/pp_trigger_efficiency/mu4/tag_gap_study/";

TH2D* Get(TFile& f, const std::string& n)
{
    auto* h = dynamic_cast<TH2D*>(f.Get(n.c_str()));
    if (!h) throw std::runtime_error("missing " + n);
    return h;
}

// efficiency vs q*eta for pT bins [b1, b2] (1-based) of the coarse-pT histograms
TGraphAsymmErrors* Eff(TH2D* num, TH2D* den, int b1, int b2, const std::string& tag)
{
    std::unique_ptr<TH1D> n(num->ProjectionX(("n_" + tag).c_str(), b1, b2));
    std::unique_ptr<TH1D> d(den->ProjectionX(("d_" + tag).c_str(), b1, b2));
    auto* g = new TGraphAsymmErrors();
    g->Divide(n.get(), d.get(), "cp");   // skips empty-denominator bins (the gap windows)
    return g;
}

// ratio a/b on the common q*eta points, with relative errors in quadrature (symmetrised)
TGraphAsymmErrors* Ratio(const TGraphAsymmErrors* a, const TGraphAsymmErrors* b)
{
    auto* r = new TGraphAsymmErrors();
    for (int i = 0; i < a->GetN(); ++i)
        for (int j = 0; j < b->GetN(); ++j) {
            if (std::fabs(a->GetPointX(i) - b->GetPointX(j)) > 1e-6 || b->GetPointY(j) <= 0 || a->GetPointY(i) <= 0) continue;
            const double v = a->GetPointY(i) / b->GetPointY(j);
            const double ea = 0.5 * (a->GetErrorYlow(i) + a->GetErrorYhigh(i)) / a->GetPointY(i);
            const double eb = 0.5 * (b->GetErrorYlow(j) + b->GetErrorYhigh(j)) / b->GetPointY(j);
            const int k = r->GetN();
            r->SetPoint(k, a->GetPointX(i), v);
            r->SetPointError(k, a->GetErrorXlow(i), a->GetErrorXhigh(i), v * std::hypot(ea, eb), v * std::hypot(ea, eb));
        }
    return r;
}

void Style(TGraphAsymmErrors* g, int col, int mk)
{
    g->SetMarkerColor(col); g->SetLineColor(col); g->SetMarkerStyle(mk); g->SetMarkerSize(0.6);
}

// one efficiency pad + ratio pad inside the area [x1,x2]x[y1,y2] of the current canvas
void DrawPanel(TCanvas* c, double x1, double y1, double x2, double y2, const std::string& id,
               TGraphAsymmErrors* gp, TGraphAsymmErrors* gt, const std::string& label, bool legend)
{
    c->cd();
    const double ysplit = y1 + 0.3 * (y2 - y1);
    auto* top = new TPad(("t" + id).c_str(), "", x1, ysplit, x2, y2);
    auto* bot = new TPad(("b" + id).c_str(), "", x1, y1, x2, ysplit);
    top->SetBottomMargin(0.02); top->SetLeftMargin(0.13); top->SetRightMargin(0.04); top->SetTopMargin(0.08);
    bot->SetTopMargin(0.02); bot->SetBottomMargin(0.32); bot->SetLeftMargin(0.13); bot->SetRightMargin(0.04);
    top->Draw(); bot->Draw();

    top->cd();
    auto* fr = top->DrawFrame(-2.4, 0., 2.4, 1.15);
    fr->GetYaxis()->SetTitle("#varepsilon_{mu4}");
    fr->GetXaxis()->SetLabelSize(0);
    fr->GetYaxis()->SetTitleSize(0.065); fr->GetYaxis()->SetLabelSize(0.055); fr->GetYaxis()->SetTitleOffset(0.95);
    Style(gp, kBlack, 20); Style(gt, kRed + 1, 24);
    gp->Draw("P same"); gt->Draw("P same");
    TLatex t; t.SetNDC(); t.SetTextSize(0.06);
    t.DrawLatex(0.17, 0.84, label.c_str());
    if (legend) {
        auto* leg = new TLegend(0.17, 0.05, 0.75, 0.24);
        leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.055);
        leg->AddEntry(gp, "gap cut on probe (nominal)", "p");
        leg->AddEntry(gt, "gap cut on tag and probe", "p");
        leg->Draw();
    }

    bot->cd();
    auto* fb = bot->DrawFrame(-2.4, 0.9, 2.4, 1.1);
    fb->GetXaxis()->SetTitle("q#eta");
    fb->GetYaxis()->SetTitle("tag+probe / probe");
    fb->GetXaxis()->SetTitleSize(0.14); fb->GetXaxis()->SetLabelSize(0.12); fb->GetXaxis()->SetTitleOffset(1.0);
    fb->GetYaxis()->SetTitleSize(0.10); fb->GetYaxis()->SetLabelSize(0.10); fb->GetYaxis()->SetTitleOffset(0.6);
    fb->GetYaxis()->SetNdivisions(504);
    auto* l = new TLine(-2.4, 1., 2.4, 1.); l->SetLineStyle(2); l->Draw();
    auto* r = Ratio(gt, gp); Style(r, kRed + 1, 24); r->Draw("P same");
}
}  // namespace

void plot_pp24_tp_tag_gap_variants()
{
    gStyle->SetOptStat(0);
    std::unique_ptr<TFile> f(TFile::Open(kIn, "READ"));
    if (!f || f->IsZombie()) throw std::runtime_error(std::string("cannot open ") + kIn);
    TH2D* pn = Get(*f, "h_probe_num_ptcoarse");    TH2D* pd = Get(*f, "h_probe_den_ptcoarse");
    TH2D* tn = Get(*f, "h_tagprobe_num_ptcoarse"); TH2D* td = Get(*f, "h_tagprobe_den_ptcoarse");
    gSystem->mkdir(kOut, kTRUE);
    const TAxis* ya = pd->GetYaxis();
    const int nb = ya->GetNbins();
    const char* head = "pp 2024, 2mu4 | mu4 tag";

    // 1) pT-integrated
    {
        auto* c = new TCanvas("c_int", "", 800, 700);
        DrawPanel(c, 0, 0, 1, 1, "int", Eff(pn, pd, 1, nb, "pi"), Eff(tn, td, 1, nb, "ti"),
                  Form("#splitline{%s}{%.1f < p_{T} < %.0f GeV}", head, ya->GetBinLowEdge(1), ya->GetBinUpEdge(nb)), true);
        c->SaveAs((std::string(kOut) + "tp_eff_vs_qeta_pt_integrated_tag_gap_variants.png").c_str());
    }
    // 2) per coarse pT bin: nrows >= ncols, nrows ~ sqrt(N)
    {
        const int ncol = (int)std::floor(std::sqrt((double)nb));
        const int nrow = (nb + ncol - 1) / ncol;
        auto* c = new TCanvas("c_pt", "", 700 * ncol, 620 * nrow);
        for (int b = 1; b <= nb; ++b) {
            const int col = (b - 1) % ncol, row = (b - 1) / ncol;
            const double x1 = (double)col / ncol, x2 = (double)(col + 1) / ncol;
            const double y2 = 1. - (double)row / nrow, y1 = 1. - (double)(row + 1) / nrow;
            DrawPanel(c, x1, y1, x2, y2, Form("pt%d", b), Eff(pn, pd, b, b, Form("p%d", b)), Eff(tn, td, b, b, Form("t%d", b)),
                      Form("#splitline{%s}{%.1f < p_{T} < %.0f GeV}", head, ya->GetBinLowEdge(b), ya->GetBinUpEdge(b)), b == 1);
        }
        c->SaveAs((std::string(kOut) + "tp_eff_vs_qeta_in_pt_bins_tag_gap_variants.png").c_str());
    }
}
