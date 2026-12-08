// =================================================================================================
// diag_pbpb_mu4_fullpt_form_u_vs_d.cxx -- DIAGNOSIS plot (docs/tracking/pbpb_mu4_fullpt_monotonic_fit.md R1): why the requested form
// U = Fermi x {1 + b [pT/(pT+c)]^a} fails vs the recommended family D = Fermi x [1 + b u + d u^2] (u = exp(-(pT-4)/lambda)).
// FREE per-class fits (no ordering; the comparison of forms is independent of the penalty) on the SAME points (gF_ of the files):
//   fp_U_c10_free (c <= 10), fp_U_cgt10_free (c in [10, 60], the user's suggestion), fp_D_l8_free (lambda <= 8).
// Panels: (unit, class) curves sorted by chi2(U c<=10) - chi2(D); page "worst" = the 8 largest, page "typical" = 8 around the median;
// pull pad (y - eps)/sigma per form. Plus a summary page: chi2 per point vs pT (all 528 curves) for each form, and the distribution of
// eps(60) - eps(30) per curve.
// Output: <plots>/pbpb_trigger_efficiency/mu4_fine_q_eta/procedure_comparison_fullpt_mono/diag_form_u_vs_d/<sample>_{worst,typical,summary}.png
// Usage:  root -l -b -q 'diag_pbpb_mu4_fullpt_form_u_vs_d.cxx+("data24")'
// =================================================================================================
#include <TCanvas.h>
#include <TFile.h>
#include <TF1.h>
#include <TGraphAsymmErrors.h>
#include <TH1D.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TLine.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TROOT.h>
#include <TKey.h>
#include <algorithm>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

namespace DiagUD {
const std::string kOut = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/pbpb_trigger_efficiency/mu4_fine_q_eta/procedure_comparison_fullpt_mono/diag_form_u_vs_d/";
struct FormSpec { std::string tag, tex; Color_t col; Style_t ls; };
const std::vector<FormSpec> kForms = {
    {"fp_D_l8_free", "D: F#times[1+bu+du^{2}], u=e^{-(p_{T}-4)/#lambda}, #lambda#leq8", kBlue + 1, 1},
    {"fp_U_c10_free", "U: F#times{1+b[p_{T}/(p_{T}+c)]^{a}}, c#leq10", kRed + 1, 1},
    {"fp_U_cgt10_free", "U: same, 10#leqc#leq60", kOrange + 7, 2}};
double Applied(const TF1* f, const TGraph* g, double x) { const double x0 = std::max(f->GetXmin(), g->GetX()[0]); return std::min(f->Eval(std::min(std::max(x, x0), f->GetXmax())), 1.0); }
double Chi2(const TGraphAsymmErrors* g, const TF1* f, std::vector<double>* perpt = nullptr)
{
    double c = 0;
    for (int i = 0; i < g->GetN(); ++i) {
        const double F = Applied(f, g, g->GetX()[i]), y = g->GetY()[i], e = std::max(F > y ? g->GetErrorYhigh(i) : g->GetErrorYlow(i), 1e-4);
        c += (F - y) * (F - y) / (e * e);
        if (perpt) perpt->push_back((F - y) * (F - y) / (e * e));
    }
    return c;
}
std::string Pretty(const std::string& base)   // pt2nd_vs_q_eta2nd_ctrA_B_signS_2mu4_sepr_py_<qeta>_divided -> label
{
    std::string s = base;
    const size_t c0 = s.find("_ctr") + 4, c1 = s.find("_sign");
    std::string ctr = s.substr(c0, c1 - c0); std::replace(ctr.begin(), ctr.end(), '_', '-');
    const std::string chg = s.substr(c1 + 5, 1) == "1" ? "#mu^{+}" : "#mu^{-}";
    const size_t q0 = s.find("_py_") + 4, q1 = s.find("_divided");
    std::string q = s.substr(q0, q1 - q0);
    auto rep = [](std::string t, const std::string& a, const std::string& b) { size_t p; while ((p = t.find(a)) != std::string::npos) t.replace(p, a.size(), b); return t; };
    q = rep(rep(rep(q, "minus", "-"), "_TO_", ", "), "_", ".");
    return chg + ", q#eta [" + q + "), " + ctr + "%";
}
}  // namespace DiagUD

void diag_pbpb_mu4_fullpt_form_u_vs_d(const std::string& sample = "data24")
{
    using namespace DiagUD;
    gROOT->SetBatch(kTRUE); gStyle->SetOptStat(0); gStyle->SetOptTitle(0);
    const std::string dir = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/" + (sample == "data24_25_26" ? std::string("pbpb_2024_2025_2026") : "pbpb_20" + sample.substr(4))
                          + "/trig_eff_fit_form_study_0p1_q_eta/";
    std::vector<TFile*> fs;
    for (const auto& F : kForms) {
        TFile* f = TFile::Open((dir + "single_mu_effcy_pT_fit_iso_" + F.tag + ".root").c_str(), "READ");
        if (!f || f->IsZombie()) throw std::runtime_error("cannot open " + F.tag + " in " + dir);
        fs.push_back(f);
    }
    // curves
    struct Item { std::string base; double dchi; };
    std::vector<Item> items;
    std::vector<std::vector<double>> pt_chi(kForms.size());   // per-point chi2 binned later
    std::vector<std::vector<double>> pt_x;
    std::vector<TH1D*> hd;
    std::vector<int> nflat(kForms.size(), 0);
    for (size_t k = 0; k < kForms.size(); ++k) hd.push_back(new TH1D(Form("hd%zu", k), "", 40, -0.2, 0.2));
    std::vector<TH1D*> hc, hn;
    const std::vector<double> ed = {4.0, 4.5, 5.0, 5.5, 6.2, 7.0, 8.0, 10., 13.24, 20., 30., 60.};
    for (size_t k = 0; k < kForms.size(); ++k) { hc.push_back(new TH1D(Form("hc%zu", k), "", ed.size() - 1, ed.data())); hn.push_back(new TH1D(Form("hn%zu", k), "", ed.size() - 1, ed.data())); }
    for (auto* key : *fs[0]->GetListOfKeys()) {
        const std::string nm = key->GetName();
        if (nm.rfind("f_", 0) != 0) continue;
        const std::string base = nm.substr(2);
        double c[3];
        for (size_t k = 0; k < kForms.size(); ++k) {
            auto* f = dynamic_cast<TF1*>(fs[k]->Get(("f_" + base).c_str()));
            auto* g = dynamic_cast<TGraphAsymmErrors*>(fs[k]->Get(("gF_" + base).c_str()));
            if (!f || !g) throw std::runtime_error("missing " + base + " in " + kForms[k].tag);
            std::vector<double> pp; c[k] = Chi2(g, f, &pp);
            for (int i = 0; i < g->GetN(); ++i) { hc[k]->Fill(g->GetX()[i], pp[i]); hn[k]->Fill(g->GetX()[i]); }
            const double d = Applied(f, g, 60.) - Applied(f, g, 30.);
            if (std::fabs(d) > 0.02) ++nflat[k];
            hd[k]->Fill(std::max(-0.199, std::min(0.199, d)));
        }
        items.push_back({base, c[1] - c[0]});
    }
    std::sort(items.begin(), items.end(), [](const Item& a, const Item& b) { return a.dchi > b.dchi; });
    gSystem->mkdir(kOut.c_str(), kTRUE);
    auto page = [&](const std::string& name, const std::vector<Item>& sel) {
        TCanvas cv(("c_" + name).c_str(), "", 2400, 1200);
        cv.Divide(4, 2, 0.002, 0.002);
        for (size_t ip = 0; ip < sel.size(); ++ip) {
            cv.cd(ip + 1);
            auto* pt = new TPad(Form("t%zu", ip), "", 0, 0.30, 1, 1); pt->SetBottomMargin(0.02); pt->SetLeftMargin(0.13); pt->SetLogx(); pt->Draw();
            auto* pb = new TPad(Form("b%zu", ip), "", 0, 0, 1, 0.30); pb->SetTopMargin(0.02); pb->SetBottomMargin(0.30); pb->SetLeftMargin(0.13); pb->SetLogx(); pb->Draw();
            auto* g = (TGraphAsymmErrors*)fs[0]->Get(("gF_" + sel[ip].base).c_str());
            double lo = 1, hi = 0;
            for (int i = 0; i < g->GetN(); ++i) { lo = std::min(lo, g->GetY()[i] - g->GetErrorYlow(i)); hi = std::max(hi, g->GetY()[i] + g->GetErrorYhigh(i)); }
            lo = std::max(0.0, lo - 0.05); hi = std::min(1.15, hi + 0.12);
            pt->cd();
            TH1F* fr = pt->DrawFrame(4.0, lo, 60., hi);
            fr->GetYaxis()->SetTitle("efficiency"); fr->GetYaxis()->SetTitleSize(0.06); fr->GetYaxis()->SetLabelSize(0.05); fr->GetXaxis()->SetLabelSize(0);
            auto* leg = new TLegend(0.30, 0.04, 0.97, 0.30); leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.042);
            pb->cd();
            TH1F* fb = pb->DrawFrame(4.0, -4.5, 60., 4.5);
            fb->GetYaxis()->SetTitle("(y - #varepsilon)/#sigma"); fb->GetYaxis()->SetTitleSize(0.11); fb->GetYaxis()->SetTitleOffset(0.5); fb->GetYaxis()->SetLabelSize(0.10);
            fb->GetXaxis()->SetTitle("p_{T} [GeV]"); fb->GetXaxis()->SetTitleSize(0.12); fb->GetXaxis()->SetLabelSize(0.10); fb->GetXaxis()->SetMoreLogLabels();
            auto* l0 = new TLine(4, 0, 60, 0); l0->SetLineStyle(2); l0->Draw();
            for (size_t k = 0; k < kForms.size(); ++k) {
                auto* f = (TF1*)fs[k]->Get(("f_" + sel[ip].base).c_str());
                auto* gk = (TGraphAsymmErrors*)fs[k]->Get(("gF_" + sel[ip].base).c_str());
                auto* cu = new TGraph(300);
                for (int i = 0; i < 300; ++i) { const double x = 4.0 * std::pow(15.0, i / 299.0); cu->SetPoint(i, x, Applied(f, gk, x)); }
                cu->SetLineColor(kForms[k].col); cu->SetLineStyle(kForms[k].ls); cu->SetLineWidth(2);
                auto* pu = new TGraph();
                for (int i = 0; i < gk->GetN(); ++i) {
                    const double x = gk->GetX()[i], F = Applied(f, gk, x), y = gk->GetY()[i], e = std::max(F > y ? gk->GetErrorYhigh(i) : gk->GetErrorYlow(i), 1e-4);
                    pu->SetPoint(i, x * (1 + 0.02 * (k - 1.0)), (y - F) / e);
                }
                pu->SetMarkerColor(kForms[k].col); pu->SetMarkerStyle(20 + k); pu->SetMarkerSize(0.9);
                pt->cd(); cu->Draw("L same");
                pb->cd(); pu->Draw("P same");
                leg->AddEntry(cu, Form("%s  #chi^{2} %.1f", kForms[k].tex.c_str(), Chi2(gk, f)), "L");
            }
            pt->cd();
            g->SetMarkerStyle(20); g->SetMarkerSize(0.9); g->Draw("PZ same");
            leg->AddEntry(g, Form("data, %d points", g->GetN()), "PE");
            leg->Draw();
            TLatex t; t.SetNDC(); t.SetTextSize(0.055); t.DrawLatex(0.15, 0.92, Pretty(sel[ip].base).c_str());
        }
        cv.SaveAs((kOut + sample + "_" + name + ".png").c_str());
    };
    page("worst", std::vector<Item>(items.begin(), items.begin() + 8));
    const size_t m = items.size() / 2;
    page("typical", std::vector<Item>(items.begin() + m - 4, items.begin() + m + 4));
    // summary
    TCanvas cs("cs", "", 1800, 750);
    cs.Divide(2, 1, 0.01, 0.01);
    cs.cd(1); gPad->SetLogx(); gPad->SetLeftMargin(0.13); gPad->SetBottomMargin(0.13);
    double ymax = 0;
    for (size_t k = 0; k < kForms.size(); ++k) { hc[k]->Divide(hn[k]); ymax = std::max(ymax, hc[k]->GetMaximum()); }
    for (size_t k = 0; k < kForms.size(); ++k) {
        hc[k]->SetLineColor(kForms[k].col); hc[k]->SetLineStyle(kForms[k].ls); hc[k]->SetLineWidth(3);
        hc[k]->GetYaxis()->SetRangeUser(0, 1.25 * ymax); hc[k]->GetXaxis()->SetTitle("p_{T} [GeV]"); hc[k]->GetYaxis()->SetTitle("mean #chi^{2} per point (528 curves)");
        hc[k]->GetXaxis()->SetMoreLogLabels(); hc[k]->Draw(k ? "hist same" : "hist");
    }
    TLegend l1(0.16, 0.74, 0.88, 0.90); l1.SetBorderSize(0); l1.SetFillStyle(0); l1.SetTextSize(0.03);
    for (size_t k = 0; k < kForms.size(); ++k) l1.AddEntry(hc[k], kForms[k].tex.c_str(), "L");
    l1.Draw();
    cs.cd(2); gPad->SetLeftMargin(0.13); gPad->SetBottomMargin(0.13);
    double dmax = 0; for (auto* h : hd) dmax = std::max(dmax, h->GetMaximum());
    for (size_t k = 0; k < kForms.size(); ++k) {
        hd[k]->SetLineColor(kForms[k].col); hd[k]->SetLineStyle(kForms[k].ls); hd[k]->SetLineWidth(3);
        hd[k]->GetYaxis()->SetRangeUser(0, 1.25 * dmax);
        hd[k]->GetXaxis()->SetTitle("#varepsilon(60 GeV) - #varepsilon(30 GeV) per curve"); hd[k]->GetYaxis()->SetTitle("curves");
        hd[k]->Draw(k ? "hist same" : "hist");
    }
    TLegend l2(0.16, 0.74, 0.88, 0.90); l2.SetBorderSize(0); l2.SetFillStyle(0); l2.SetTextSize(0.03);
    for (size_t k = 0; k < kForms.size(); ++k) {
        const int n = nflat[k];
        l2.AddEntry(hd[k], Form("%s: %d / %d with |#Delta| > 0.02", kForms[k].tag.c_str(), n, (int)hd[k]->GetEntries()), "L");
    }
    l2.Draw();
    cs.SaveAs((kOut + sample + "_summary.png").c_str());
}
