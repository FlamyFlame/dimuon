// =================================================================================================
// plot_pbpb_mc_trig_eff_closure.cxx -- Pb+Pb (HIJING overlay FULL) union-trigger MC closure, per centrality class
// (docs/tracking/pbpb_overlay_full_efficiencies.md R4 / D10). Reads FillPbPbMCTrigEffClosure.cxx outputs only.
//
// Closure C = Sum_{pairs firing single mu4 (either leg)} w / p  /  Sum_{all pairs} w, versus pair pT (ParamsSet::pT_bins_150, the
// crossx axis) in the 9 eta^pair panels (CommonEffcyConfig::pair_eta_proj_ranges_coarse_incl_gap, the histogram's own y axis),
// conditional (binomial-correct) errors (dr_correction_ratio.h SetConditionalRatioErrors). Two series, compared directly (user
// 2026-11-13):
//   "full"    p = eps_dR^single (eps1 + eps2) - eps1 eps2 eps_dR^cross, both dR terms the interp tier (free dR shape) -- NOMINAL
//   "cascade" p = eps1 + eps2 - eps1 eps2 eps_dR^cross, pp-shape cascade (expo restricted to an inefficiency), eps_dR^single = 1
// Outputs (PNG): <plots>/pbpb_trigger_efficiency/mc_based/pbpb24_full_ctr<lo>_<hi>/closure/union_closure_<all_os|signal>.png
//                <plots>/pbpb_trigger_efficiency/mc_based/closure_vs_centrality/union_closure_inclusive_vs_centrality.png
// Usage: root -l -b -q 'plot_pbpb_mc_trig_eff_closure.cxx+'
// =================================================================================================
#include <TArrow.h>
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
#include <cmath>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "dr_correction_sample_cfg.h"
#include "dr_correction_ratio.h"

namespace PbPbClosurePlot {
struct Series { std::string key, leg; Color_t col; int mk; };
const std::vector<Series>& SeriesList()
{
    static const std::vector<Series> v = {
        {"full", "p = #varepsilon_{#DeltaR}^{single}(#varepsilon_{1}+#varepsilon_{2}) #minus #varepsilon_{1}#varepsilon_{2}#varepsilon_{#DeltaR}^{cross}, measured #DeltaR shape", kBlack, 20},
        {"cascade", "p = #varepsilon_{1}+#varepsilon_{2} #minus #varepsilon_{1}#varepsilon_{2}#varepsilon_{#DeltaR}^{cross}, monotone #DeltaR shape", kRed + 1, 24},
    };
    return v;
}
TH2D* Get2(TFile& f, const std::string& n)
{
    auto* h = dynamic_cast<TH2D*>(f.Get(n.c_str()));
    if (!h) throw std::runtime_error("plot_pbpb_mc_trig_eff_closure: missing " + n + " in " + f.GetName());
    return h;
}
// closure ratio of one series over pair pT in eta bin iy (0 = all eta bins), conditional errors
TH1D* Ratio(TFile& f, const std::string& ver, const std::string& k, int iy, const std::string& tag)
{
    const std::string pre = "h_closure_" + ver + "_";
    TH2D *hn = Get2(f, pre + "num_" + k), *hd = Get2(f, pre + "den"), *ha = Get2(f, pre + "A_" + k), *hb = Get2(f, pre + "B_" + k);
    const int lo = iy == 0 ? 1 : iy, hi = iy == 0 ? hn->GetNbinsY() : iy;
    TH1D* n = hn->ProjectionX((tag + "_n").c_str(), lo, hi, "e");
    TH1D* d = hd->ProjectionX((tag + "_d").c_str(), lo, hi, "e");
    TH1D* a = ha->ProjectionX((tag + "_a").c_str(), lo, hi, "e");
    TH1D* b = hb->ProjectionX((tag + "_b").c_str(), lo, hi, "e");
    auto* r = (TH1D*)n->Clone(tag.c_str());
    r->SetDirectory(nullptr);
    r->Divide(d);
    SetConditionalRatioErrors(r, d, a, b);
    for (int i = 1; i <= r->GetNbinsX(); ++i) if (d->GetBinContent(i) <= 0) { r->SetBinContent(i, 0); r->SetBinError(i, 0); }
    delete n; delete d; delete a; delete b;
    return r;
}
// inclusive (all pT, all eta) closure and its conditional error
std::pair<double, double> Inclusive(TFile& f, const std::string& ver, const std::string& k)
{
    const std::string pre = "h_closure_" + ver + "_";
    const double N = Get2(f, pre + "num_" + k)->Integral(), D = Get2(f, pre + "den")->Integral();
    const double A = Get2(f, pre + "A_" + k)->Integral(), B = Get2(f, pre + "B_" + k)->Integral();
    const double R = N / D;
    return {R, std::sqrt(std::max(0.0, A - R * B)) / D};
}
// MC centrality label: the 50-80 % class is filled only by the HIJING b 9-12 fm tail (~50-65 %; D3) -> say so on the plot
std::string CtrLabel(int lo, int hi) { return hi == 80 ? Form("%d-%d%% (MC: b < 12 fm)", lo, hi) : Form("%d-%d%%", lo, hi); }
// axis-bin version: one line, starred for 50-80 %; the caveat is the corner footnote kCtrFootnote
std::string CtrAxisLabel(int lo, int hi) { return hi == 80 ? Form("%d-%d%%*", lo, hi) : Form("%d-%d%%", lo, hi); }
// the footnote of the starred class, drawn in the frame corner (an axis bin label cannot hold it without colliding with the title)
const char* kCtrFootnote = "* MC: b < 12 fm only (#approx 50-65%)";
const char* kDefs = "#varepsilon_{#DeltaR}^{cross} = P(both legs mu4) / (#varepsilon_{1}#varepsilon_{2}),  #varepsilon_{#DeltaR}^{single} = P(leg mu4 | pair) / #varepsilon_{leg}";
// points beyond [ylo, yhi]: an arrow at the frame edge in the series colour, so nothing is hidden silently
void OffScale(const TH1D* r, double ylo, double yhi, Color_t col, std::vector<TObject*>& keep)
{
    for (int i = 1; i <= r->GetNbinsX(); ++i) {
        const double v = r->GetBinContent(i);
        if (v == 0. && r->GetBinError(i) == 0.) continue;
        if (v <= yhi && v >= ylo) continue;
        const double x = r->GetXaxis()->GetBinCenter(i), y0 = v > yhi ? yhi - 0.06 * (yhi - ylo) : ylo + 0.06 * (yhi - ylo);
        auto* a = new TArrow(x, y0, x, v > yhi ? yhi : ylo, 0.012, "|>");
        a->SetLineColor(col); a->SetFillColor(col); a->Draw(); keep.push_back(a);
    }
}
}  // namespace PbPbClosurePlot

void plot_pbpb_mc_trig_eff_closure()
{
    using namespace PbPbClosurePlot;
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0); gStyle->SetOptTitle(0);
    const std::string plot_root = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/pbpb_trigger_efficiency/mc_based/";
    const int nctr = 6;
    std::vector<std::vector<std::pair<double, double>>> incl(4, std::vector<std::pair<double, double>>(nctr));   // [series x version][ctr]
    std::vector<int> clo, chi;
    for (int ib = 0; ib < nctr; ++ib) {
        const DrCorrSample cfg = GetDrCorrSample("overlay", true, 24, ib);
        clo.push_back(cfg.ctr_lo); chi.push_back(cfg.ctr_hi);
        const std::string in = DrCorrClosureFile(cfg, true, "_union_nocorr");
        TFile f(in.c_str(), "READ");
        if (f.IsZombie()) throw std::runtime_error("plot_pbpb_mc_trig_eff_closure: cannot open " + in);
        const std::string out_dir = cfg.out_base + "closure/";
        if (out_dir.find("/usatlasdata/") == std::string::npos) throw std::runtime_error("output not in the data area: " + out_dir);
        gSystem->mkdir(out_dir.c_str(), kTRUE);
        int iv = 0;
        for (const std::string ver : {"all_os", "signal"}) {
            TH2D* hd = Get2(f, "h_closure_" + ver + "_den");
            const int neta = hd->GetNbinsY();   // 9 panels; grid ncols >= nrows ~ sqrt(N)
            const int ncol = (int)std::ceil(std::sqrt((double)neta)), nrow = (neta + ncol - 1) / ncol;
            TCanvas c(Form("c_%d_%s", ib, ver.c_str()), "", 600 * ncol, 480 * nrow + 120);
            TPad top("top", "", 0, 1.0 - 120.0 / (480 * nrow + 120), 1, 1); top.Draw();
            TPad grid("grid", "", 0, 0, 1, 1.0 - 120.0 / (480 * nrow + 120)); grid.Draw();
            grid.Divide(ncol, nrow, 0.001, 0.001);
            std::vector<TObject*> keep;
            std::vector<TH1D*> legh;   // the first panel's series (legend), separate from arrows/lines in `keep`
            for (int iy = 1; iy <= neta; ++iy) {
                grid.cd(iy);
                gPad->SetLogx(); gPad->SetLeftMargin(0.15); gPad->SetBottomMargin(0.14); gPad->SetTopMargin(0.08); gPad->SetRightMargin(0.03);
                double ylo = 0.75, yhi = 1.25;
                bool first = true;
                for (const auto& S : SeriesList()) {
                    TH1D* r = Ratio(f, ver, S.key, iy, Form("r_%d_%s_%s_%d", ib, ver.c_str(), S.key.c_str(), iy));
                    keep.push_back(r);
                    if (iy == 1) legh.push_back(r);
                    r->SetMarkerStyle(S.mk); r->SetMarkerColor(S.col); r->SetLineColor(S.col); r->SetMarkerSize(1.0);
                    if (first) {
                        r->GetYaxis()->SetRangeUser(ylo, yhi);   // off-scale points: arrows at the frame edge (OffScale)
                        r->GetXaxis()->SetTitle("p_{T}^{pair} [GeV]");
                        r->GetYaxis()->SetTitle("#Sigma_{fired} w/p / #Sigma_{all} w");
                        r->GetXaxis()->SetTitleSize(0.055); r->GetYaxis()->SetTitleSize(0.055);
                        r->GetXaxis()->SetLabelSize(0.048); r->GetYaxis()->SetLabelSize(0.048);
                        r->GetXaxis()->SetMoreLogLabels();
                        r->Draw("E1");
                        first = false;
                    } else r->Draw("E1 SAME");
                    OffScale(r, 0.75, 1.25, S.col, keep);
                }
                auto* l1 = new TLine(hd->GetXaxis()->GetXmin(), 1.0, hd->GetXaxis()->GetXmax(), 1.0);
                l1->SetLineStyle(2); l1->SetLineColor(kGray + 2); l1->Draw(); keep.push_back(l1);
                TLatex t; t.SetNDC(); t.SetTextSize(0.055);
                t.DrawLatex(0.20, 0.85, Form("%.1f < #eta^{pair} < %.1f", hd->GetYaxis()->GetBinLowEdge(iy), hd->GetYaxis()->GetBinUpEdge(iy)));
            }
            top.cd();
            TLatex h; h.SetNDC(); h.SetTextSize(0.24);
            h.SetTextSize(0.21);
            h.DrawLatex(0.01, 0.72, Form("Pythia8+HIJING, Pb+Pb 2024 conditions, %s, opposite-sign Tight pairs%s, single mu4 (either leg)",
                                         CtrLabel(cfg.ctr_lo, cfg.ctr_hi).c_str(), ver == "signal" ? ", signal region" : ""));
            h.SetTextSize(0.17); h.DrawLatex(0.01, 0.42, kDefs);
            TLegend lg(0.01, 0.0, 0.99, 0.32); lg.SetNColumns(2); lg.SetBorderSize(0); lg.SetFillStyle(0); lg.SetTextSize(0.17);
            for (size_t k = 0; k < SeriesList().size(); ++k) lg.AddEntry(legh[k], SeriesList()[k].leg.c_str(), "lp");
            lg.Draw();
            c.SaveAs((out_dir + "union_closure_" + ver + ".png").c_str());
            for (size_t k = 0; k < SeriesList().size(); ++k) incl[2 * k + iv][ib] = Inclusive(f, ver, SeriesList()[k].key);
            for (auto* o : keep) delete o;
            ++iv;
        }
    }
    // inclusive closure vs centrality
    const std::string sdir = plot_root + "closure_vs_centrality/";
    gSystem->mkdir(sdir.c_str(), kTRUE);
    TCanvas c("c_incl", "", 1000, 760);
    c.SetLeftMargin(0.13); c.SetBottomMargin(0.12); c.SetTopMargin(0.16);
    TH1D fr("fr", ";FCal centrality class;#Sigma_{fired} w/p / #Sigma_{all} w", nctr, 0, nctr);
    for (int ib = 0; ib < nctr; ++ib) fr.GetXaxis()->SetBinLabel(ib + 1, CtrAxisLabel(clo[ib], chi[ib]).c_str());
    fr.GetYaxis()->SetRangeUser(0.95, 1.06); fr.GetXaxis()->SetLabelSize(0.045); fr.Draw("AXIS");
    TLine l(0, 1, nctr, 1); l.SetLineStyle(2); l.SetLineColor(kGray + 2); l.Draw();
    TLegend lg(0.13, 0.84, 0.99, 0.995); lg.SetBorderSize(0); lg.SetFillStyle(0); lg.SetTextSize(0.027); lg.SetNColumns(1);
    std::vector<TGraphErrors*> gs;
    const char* vname[2] = {"all opposite-sign pairs", "signal region"};
    for (size_t k = 0; k < SeriesList().size(); ++k)
        for (int iv = 0; iv < 2; ++iv) {
            auto* g = new TGraphErrors();
            for (int ib = 0; ib < nctr; ++ib) {
                const double x = ib + 0.35 + 0.1 * (2 * k + iv);
                g->SetPoint(ib, x, incl[2 * k + iv][ib].first); g->SetPointError(ib, 0, incl[2 * k + iv][ib].second);
            }
            g->SetMarkerStyle(iv == 0 ? SeriesList()[k].mk : (SeriesList()[k].mk == 20 ? 21 : 25));
            g->SetMarkerColor(SeriesList()[k].col); g->SetLineColor(SeriesList()[k].col); g->SetMarkerSize(1.3);
            g->Draw("P SAME"); gs.push_back(g);
            lg.AddEntry(g, Form("%s; %s", SeriesList()[k].leg.c_str(), vname[iv]), "p");
        }
    lg.Draw();
    TLatex t; t.SetNDC(); t.SetTextSize(0.032);
    t.DrawLatex(0.15, 0.78, "Pythia8+HIJING, Pb+Pb 2024 conditions, Tight pairs, single mu4 (either leg)");
    t.SetTextSize(0.022); t.DrawLatex(0.15, 0.74, kDefs);
    t.SetTextSize(0.026); t.DrawLatex(0.62, 0.16, kCtrFootnote);
    c.SaveAs((sdir + "union_closure_inclusive_vs_centrality.png").c_str());
    for (int k = 0; k < 4; ++k) {
        std::cout << (k / 2 == 0 ? "full   " : "cascade") << " " << vname[k % 2] << ":";
        for (int ib = 0; ib < nctr; ++ib) std::cout << Form(" %d-%d%% %.4f+-%.4f", clo[ib], chi[ib], incl[k][ib].first, incl[k][ib].second);
        std::cout << std::endl;
    }
}

// -------------------------------------------------------------------------------------------------
// 3 |eta^pair| vs 9 eta^pair dR-fit cells (user 2026-11-13): the NOMINAL "full" series with each cell grouping, per centrality
// (all OS + signal region) + the inclusive closure vs centrality. Inputs: ..._union_nocorr.root and ..._union_nocorr_9eta.root.
// Outputs: <plots>/.../pbpb24_full_ctr<lo>_<hi>/closure/union_closure_3eta_vs_9eta_<ver>.png,
//          <plots>/.../closure_vs_centrality/union_closure_3eta_vs_9eta_inclusive_vs_centrality.png
void plot_pbpb_mc_trig_eff_closure_eta_modes()
{
    using namespace PbPbClosurePlot;
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0); gStyle->SetOptTitle(0);
    const std::string plot_root = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/pbpb_trigger_efficiency/mc_based/";
    struct M { std::string mode, leg; Color_t col; int mk; };
    const std::vector<M> modes = {{"nocorr", "3 |#eta^{pair}| #DeltaR-fit cells", kBlack, 20}, {"nocorr_9eta", "9 #eta^{pair} #DeltaR-fit cells", kAzure + 2, 25}};
    const int nctr = 6;
    std::vector<std::vector<std::pair<double, double>>> incl(4, std::vector<std::pair<double, double>>(nctr));
    std::vector<int> clo, chi;
    for (int ib = 0; ib < nctr; ++ib) {
        const DrCorrSample cfg = GetDrCorrSample("overlay", true, 24, ib);
        clo.push_back(cfg.ctr_lo); chi.push_back(cfg.ctr_hi);
        std::vector<std::unique_ptr<TFile>> fs;
        for (const auto& m : modes) {
            const std::string in = DrCorrClosureFile(cfg, true, "_union_" + m.mode);
            fs.emplace_back(TFile::Open(in.c_str(), "READ"));
            if (!fs.back() || fs.back()->IsZombie()) throw std::runtime_error("cannot open " + in);
        }
        const std::string out_dir = cfg.out_base + "closure/";
        gSystem->mkdir(out_dir.c_str(), kTRUE);
        int iv = 0;
        for (const std::string ver : {"all_os", "signal"}) {
            TH2D* hd = Get2(*fs[0], "h_closure_" + ver + "_den");
            const int neta = hd->GetNbinsY();
            const int ncol = (int)std::ceil(std::sqrt((double)neta)), nrow = (neta + ncol - 1) / ncol;
            TCanvas c(Form("cm_%d_%s", ib, ver.c_str()), "", 600 * ncol, 480 * nrow + 120);
            TPad top("top", "", 0, 1.0 - 120.0 / (480 * nrow + 120), 1, 1); top.Draw();
            TPad grid("grid", "", 0, 0, 1, 1.0 - 120.0 / (480 * nrow + 120)); grid.Draw();
            grid.Divide(ncol, nrow, 0.001, 0.001);
            std::vector<TObject*> keep;
            std::vector<TH1D*> legh;   // the first panel's series (legend), separate from arrows/lines in `keep`
            for (int iy = 1; iy <= neta; ++iy) {
                grid.cd(iy);
                gPad->SetLogx(); gPad->SetLeftMargin(0.15); gPad->SetBottomMargin(0.14); gPad->SetTopMargin(0.08); gPad->SetRightMargin(0.03);
                for (size_t im = 0; im < modes.size(); ++im) {
                    TH1D* r = Ratio(*fs[im], ver, "full", iy, Form("rm_%d_%s_%zu_%d", ib, ver.c_str(), im, iy));
                    keep.push_back(r);
                    if (iy == 1) legh.push_back(r);
                    r->SetMarkerStyle(modes[im].mk); r->SetMarkerColor(modes[im].col); r->SetLineColor(modes[im].col);
                    if (im == 0) {
                        r->GetYaxis()->SetRangeUser(0.75, 1.25);   // off-scale points: arrows at the frame edge (OffScale)
                        r->GetXaxis()->SetTitle("p_{T}^{pair} [GeV]"); r->GetYaxis()->SetTitle("#Sigma_{fired} w/p / #Sigma_{all} w");
                        r->GetXaxis()->SetTitleSize(0.055); r->GetYaxis()->SetTitleSize(0.055);
                        r->GetXaxis()->SetLabelSize(0.048); r->GetYaxis()->SetLabelSize(0.048); r->GetXaxis()->SetMoreLogLabels();
                        r->Draw("E1");
                    } else r->Draw("E1 SAME");
                    OffScale(r, 0.75, 1.25, modes[im].col, keep);
                }
                auto* l1 = new TLine(hd->GetXaxis()->GetXmin(), 1.0, hd->GetXaxis()->GetXmax(), 1.0);
                l1->SetLineStyle(2); l1->SetLineColor(kGray + 2); l1->Draw(); keep.push_back(l1);
                TLatex t; t.SetNDC(); t.SetTextSize(0.055);
                t.DrawLatex(0.20, 0.85, Form("%.1f < #eta^{pair} < %.1f", hd->GetYaxis()->GetBinLowEdge(iy), hd->GetYaxis()->GetBinUpEdge(iy)));
            }
            top.cd();
            TLatex h; h.SetNDC(); h.SetTextSize(0.24);
            h.SetTextSize(0.21);
            h.DrawLatex(0.01, 0.72, Form("Pythia8+HIJING, Pb+Pb 2024 conditions, %s, opposite-sign Tight pairs%s, p = #varepsilon_{#DeltaR}^{single}(#varepsilon_{1}+#varepsilon_{2}) #minus #varepsilon_{1}#varepsilon_{2}#varepsilon_{#DeltaR}^{cross}",
                                         CtrLabel(cfg.ctr_lo, cfg.ctr_hi).c_str(), ver == "signal" ? ", signal region" : ""));
            h.SetTextSize(0.17); h.DrawLatex(0.01, 0.42, kDefs);
            TLegend lg(0.01, 0.0, 0.99, 0.32); lg.SetNColumns(2); lg.SetBorderSize(0); lg.SetFillStyle(0); lg.SetTextSize(0.17);
            for (size_t im = 0; im < modes.size(); ++im) lg.AddEntry(legh[im], modes[im].leg.c_str(), "lp");
            lg.Draw();
            c.SaveAs((out_dir + "union_closure_3eta_vs_9eta_" + ver + ".png").c_str());
            for (size_t im = 0; im < modes.size(); ++im) incl[2 * im + iv][ib] = Inclusive(*fs[im], ver, "full");
            for (auto* o : keep) delete o;
            ++iv;
        }
    }
    const std::string sdir = plot_root + "closure_vs_centrality/";
    gSystem->mkdir(sdir.c_str(), kTRUE);
    TCanvas c("c_incl_m", "", 1000, 760);
    c.SetLeftMargin(0.13); c.SetBottomMargin(0.12); c.SetTopMargin(0.16);
    TH1D fr("frm", ";FCal centrality class;#Sigma_{fired} w/p / #Sigma_{all} w", nctr, 0, nctr);
    for (int ib = 0; ib < nctr; ++ib) fr.GetXaxis()->SetBinLabel(ib + 1, CtrAxisLabel(clo[ib], chi[ib]).c_str());
    fr.GetYaxis()->SetRangeUser(0.95, 1.06); fr.GetXaxis()->SetLabelSize(0.045); fr.Draw("AXIS");
    TLine l(0, 1, nctr, 1); l.SetLineStyle(2); l.SetLineColor(kGray + 2); l.Draw();
    TLegend lg(0.13, 0.84, 0.99, 0.995); lg.SetBorderSize(0); lg.SetFillStyle(0); lg.SetTextSize(0.028);
    const char* vname[2] = {"all opposite-sign pairs", "signal region"};
    std::vector<TGraphErrors*> gs;
    for (size_t im = 0; im < modes.size(); ++im)
        for (int iv = 0; iv < 2; ++iv) {
            auto* g = new TGraphErrors();
            for (int ib = 0; ib < nctr; ++ib) {
                g->SetPoint(ib, ib + 0.35 + 0.1 * (2 * im + iv), incl[2 * im + iv][ib].first);
                g->SetPointError(ib, 0, incl[2 * im + iv][ib].second);
            }
            g->SetMarkerStyle(iv == 0 ? modes[im].mk : (modes[im].mk == 20 ? 21 : 26));
            g->SetMarkerColor(modes[im].col); g->SetLineColor(modes[im].col); g->SetMarkerSize(1.3);
            g->Draw("P SAME"); gs.push_back(g);
            lg.AddEntry(g, Form("%s; %s", modes[im].leg.c_str(), vname[iv]), "p");
        }
    lg.Draw();
    TLatex t; t.SetNDC(); t.SetTextSize(0.030);
    t.DrawLatex(0.15, 0.78, "Pythia8+HIJING, Pb+Pb 2024 conditions, Tight pairs, p = #varepsilon_{#DeltaR}^{single}(#varepsilon_{1}+#varepsilon_{2}) #minus #varepsilon_{1}#varepsilon_{2}#varepsilon_{#DeltaR}^{cross}");
    t.SetTextSize(0.022); t.DrawLatex(0.15, 0.74, kDefs);
    t.SetTextSize(0.026); t.DrawLatex(0.62, 0.16, kCtrFootnote);
    c.SaveAs((sdir + "union_closure_3eta_vs_9eta_inclusive_vs_centrality.png").c_str());
}
