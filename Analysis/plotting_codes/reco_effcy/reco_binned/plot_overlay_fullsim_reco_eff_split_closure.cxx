#include <TArrow.h>
// =================================================================================================
// plot_overlay_fullsim_reco_eff_split_closure.cxx
//
// Plots of the HIJING-overlay reco-efficiency closures (fill_overlay_fullsim_reco_eff_split_closure.C), ONE FCal
// centrality bin per call: the SAME figures as plot_pp24_fullsim_reco_eff_split_closure.cxx (whose body this mirrors;
// the pp plotter hardcodes the pp input / plot paths and "Pythia pp24" texts, so it is not reusable without editing).
//   split_nominal/, split_reweighted/, comparison/, procedures/{split_nominal,split_reweighted}/, strict_same_sample/
//   ptfine = true (DEFAULT, D17): under closure/, nominal ptfine3D_m_interp, extra view ptfine_in_eta;
//   ptfine = false: the coarse-pT eta/m procedure study, input *_ptcoarse.root, plots under closure/pt_coarse/
// Differences from the pp plotter: input / plot dir from GetPairRecoEffSample("overlay", 24, ctr_bin, out_dir)
//   (plots: <sample>/plots/reco_eff_pair/<wp>/ctr<lo>_<hi>/reco_binned/closure/...); the sample text is the legend
//   header "Pythia8+HIJING, Pb+Pb 2024 conditions, <lo>-<hi>%" (PairRecoEffSample::text_truth_binned) with the prior
//   on the next legend line (pp: "Pythia pp24, <prior>" at the pad bottom); panel 0's y range leaves room for it.
// Errors = RMS over the Poisson bootstrap replicas. PNG only.
// Usage (from Analysis/plotting_codes/reco_effcy/reco_binned/):
//   root -l -b -q 'plot_overlay_fullsim_reco_eff_split_closure.cxx+(0)'               // 0-5 %, Tight, split
//   root -l -b -q 'plot_overlay_fullsim_reco_eff_split_closure.cxx+(0,true,true)'     // strict same-sample
//   root -l -b -q 'plot_overlay_fullsim_reco_eff_split_closure.cxx+(0,true,false,false)'  // coarse-pT eta/m study (_ptcoarse)
//   test: (0, true, true, true, "<scratch out_dir>")   // reads <out_dir>/reco_eff/closure/, writes <out_dir>/plots/
// =================================================================================================
#include <algorithm>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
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
#include "../pair_reco_eff_sample_cfg.h"

namespace ovl_split_plot {   // == plot_pp24_fullsim_reco_eff_split_closure.cxx L49-115
struct Series { std::vector<double> v, e; };

Series Extract(TH2D* num, TH2D* den, int b0, int n, TH2D* num2 = nullptr, TH2D* den2 = nullptr)
{
    const int NR = num->GetNbinsX();
    Series s; s.v.assign(n, 0); s.e.assign(n, 0);
    auto val = [&](int r, int b) {
        double x = num->GetBinContent(r, b);
        if (den) { const double d = den->GetBinContent(r, b); x = d > 0 ? x / d : 0; }
        if (num2) {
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

std::pair<double, double> EtaRatioRange(const std::vector<Series>& rs)
{
    double lo = 0.9, hi = 1.1;
    for (const auto& s : rs)
        for (double x : s.v) {
            if (x <= 0) continue;
            if (x > hi - 0.02) hi = std::max(hi, std::ceil((x + 0.02) / 0.05) * 0.05);
            if (x < lo + 0.02) lo = std::min(lo, std::floor((x - 0.02) / 0.05) * 0.05);
        }
    return {lo, hi};
}
bool IsEtaView(const std::string& v) { return v == "eta_in_pt" || v == "etafine_in_pt"; }
// pT / m views (plot review 2026-11-23 #1): the pp fixed ratio ranges (0.8-1.2 / 0.85-1.15) strand most Pb+Pb points (half-sample
// statistics of the overlay) off-scale -> the range follows the points like EtaRatioRange, clamped to [kRatioCapLo, kRatioCapHi]
// so a single near-empty cell cannot flatten the panel; points beyond the cap keep their frame-edge arrows (OffScaleArrows).
const double kRatioCapLo = 0.5, kRatioCapHi = 1.5;
std::pair<double, double> CappedRatioRange(const std::vector<Series>& rs)
{
    const auto r = EtaRatioRange(rs);
    return {std::max(r.first, kRatioCapLo), std::min(r.second, kRatioCapHi)};
}

std::string Range(double lo, double hi, const char* var, const char* unit)
{
    return Form("%.4g < %s < %.4g%s", lo, var, hi, unit);
}
// points outside the drawn ratio range [lo, hi]: an arrow at the frame edge in the series colour (plot review 2026-11-14 #4),
// x = the point's position, so nothing leaves the pad silently. Points with value <= 0 (empty bins) are skipped.
void OffScaleArrows(const std::vector<double>& xs, const std::vector<double>& ys, double lo, double hi, Color_t col,
                    std::vector<TObject*>& keep)
{
    for (size_t i = 0; i < xs.size(); ++i) {
        const double v = ys[i];
        if (v <= 0. || (v >= lo && v <= hi)) continue;
        const double tip = v > hi ? hi : lo, tail = v > hi ? hi - 0.08 * (hi - lo) : lo + 0.08 * (hi - lo);
        auto* a = new TArrow(xs[i], tail, xs[i], tip, 0.012, "|>");
        a->SetLineColor(col); a->SetFillColor(col); a->Draw(); keep.push_back(a);
    }
}
void OffScaleArrows(const TH1D* h, Color_t col, std::vector<TObject*>& keep)
{
    std::vector<double> xs, ys;
    for (int i = 1; i <= h->GetNbinsX(); ++i) { xs.push_back(h->GetXaxis()->GetBinCenter(i)); ys.push_back(h->GetBinContent(i)); }
    OffScaleArrows(xs, ys, h->GetMinimum(), h->GetMaximum(), col, keep);
}
}  // namespace ovl_split_plot

void plot_overlay_fullsim_reco_eff_split_closure(int ctr_bin, bool use_tight = true, bool strict_same_sample = false,
                                                 bool ptfine = true, std::string out_dir = "", std::string binning = "")
{
    using namespace ovl_split_plot;
    gROOT->SetBatch(true);
    gStyle->SetOptStat(0);
    // binning "ntrk" (default): ctr_bin = N_trk^{HI Tight} class; "ctr": frozen centrality classes
    const PairRecoEffSample S = GetPairRecoEffSample(OverlayRecoEffKey(false, binning), 24, ctr_bin, out_dir);
    const std::string wp = use_tight ? "tight" : "medium";
    const std::string in = S.reco_dir + "closure/pair_reco_eff_split_closure_" + S.product_label + "_" + wp + "WP"
                         + (strict_same_sample ? "_strict_same_sample" : "") + (ptfine ? "" : "_ptcoarse") + ".root";
    std::unique_ptr<TFile> f(TFile::Open(in.c_str(), "READ"));
    if (!f || f->IsZombie()) throw std::runtime_error("cannot open " + in);
    if (f->Get("test_run")) std::cout << "[plot] NOTE: " << f->Get("test_run")->GetTitle() << "\n";
    const std::string pdir = S.PlotDir(wp, "reco_binned") + "closure/" + (ptfine ? "" : "pt_coarse/");
    std::cout << "[plot] input " << in << "\n[plot] plots -> " << pdir << "\n";
    const std::string nominal = ptfine ? "ptfine3D_m_interp" : "coarse3D_m";
    const std::string sample_text = S.text_truth_binned;   // "Pythia8+HIJING, Pb+Pb 2024 conditions, <lo>-<hi>%"
    auto prior_text = [](int var) { return std::string(var ? "#eta^{pair} reweighted to data in cell" : "MC truth spectrum"); };
    if (strict_same_sample) gSystem->mkdir((pdir + "strict_same_sample").c_str(), true);
    else
        for (const char* sd : {"split_nominal", "split_reweighted", "comparison", "procedures/split_nominal", "procedures/split_reweighted"})
            gSystem->mkdir((pdir + sd).c_str(), true);
    if (strict_same_sample && ptfine) gSystem->mkdir((pdir + "procedures/strict_same_sample").c_str(), true);

    const auto ept = Vec(f.get(), "edges_pt"), eeta = Vec(f.get(), "edges_eta"), em = Vec(f.get(), "edges_m"),
               ept150 = Vec(f.get(), "edges_pt150"), eetaF = Vec(f.get(), "edges_eta_fine"), edr = Vec(f.get(), "edges_dr");
    struct V { std::string name; std::vector<double> x, panel; std::string xt, pvar, punit; bool logx, per_width; };
    std::vector<V> views = {
        {"pt_in_eta", ept150, eeta, "p_{T}^{pair} [GeV]", "#eta^{pair}", "", true, true},
        {"eta_in_pt", eeta, ept, "#eta^{pair}", "p_{T}^{pair}", " GeV", false, true},
        {"m_in_pt", em, ept, "m_{#mu#mu} [GeV]", "p_{T}^{pair}", " GeV", false, true},
        {"etafine_in_pt", eetaF, ept, "#eta^{pair}", "p_{T}^{pair}", " GeV", false, true},
        {"dr_in_pt", edr, ept, "#DeltaR_{#mu#mu}", "p_{T}^{pair}", " GeV", false, true}};
    if (ptfine) views.push_back({"ptfine_in_eta", Vec(f.get(), "edges_pt_reco_effcy"), eeta, "p_{T}^{pair} [GeV]", "#eta^{pair}", "", true, true});

    for (const auto& v : views) {
        if (v.name == "etafine_in_pt" || v.name == "dr_in_pt") continue;   // procedures/ only
        auto g = [&](const char* s) {
            auto* h = (TH2D*)f->Get(("h_" + v.name + "_" + s).c_str());
            if (!h) throw std::runtime_error("missing h_" + v.name + "_" + s);
            return h; };
        TH2D *tn = g("truth_nom"), *cn = g(("corr_" + nominal + "_nom").c_str()), *tr = g("truth_rw"), *cr = g(("corr_" + nominal + "_rw").c_str());
        const int nx = v.x.size() - 1, np = v.panel.size() - 1;
        const int ncol = np <= 3 ? np : (int)std::ceil(std::sqrt((double)np)), nrow = (np + ncol - 1) / ncol;   // ncols >= nrows

        // ---- per-variant closure plots
        for (int var = 0; var < (strict_same_sample ? 1 : 2); ++var) {   // strict: MC prior only
            TH2D *t = var ? tr : tn, *c = var ? cr : cn;
            const std::string sub = strict_same_sample ? "strict_same_sample" : var ? "split_reweighted" : "split_nominal";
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
                // panel 0 holds the 4-line legend (sample, prior, 2 series)
                // log y: panel 0 needs ymax below the legend (NDC 0.50-0.80): 1e-6..3e6 puts ymax at 6/12.5 = 0.48 of the frame (~0.44 NDC)
                ht->SetMaximum(v.logx ? (p == 0 ? ymax * 3e6 : ymax * 30) : (p == 0 ? ymax * 2.2 : ymax * 1.45));
                if (v.logx) ht->SetMinimum(ymax * 1e-6); else ht->SetMinimum(0);
                ht->GetYaxis()->SetTitle(v.per_width ? "MC yield / bin width [a.u.]" : "MC yield [a.u.]");
                ht->GetYaxis()->SetTitleSize(0.055); ht->GetYaxis()->SetLabelSize(0.05); ht->GetXaxis()->SetLabelSize(0);
                ht->Draw("hist"); hc->Draw("E1 same");
                TLatex lt; lt.SetNDC(); lt.SetTextSize(0.055);
                lt.DrawLatex(0.20, 0.83, Range(v.panel[p], v.panel[p + 1], v.pvar.c_str(), v.punit.c_str()).c_str());
                if (p == 0) {
                    auto* lg = new TLegend(0.19, 0.50, 0.93, 0.80); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.045);
                    lg->SetHeader(sample_text.c_str());
                    lg->AddEntry((TObject*)nullptr, prior_text(var).c_str(), "");
                    lg->AddEntry(ht, strict_same_sample ? "truth (full sample)" : "truth, half B of events", "l");
                    lg->AddEntry(hc, strict_same_sample ? "reco #times 1/#varepsilon (same sample)" : "reco #times 1/#varepsilon_{A} (#varepsilon_{A}: half A)", "pe");
                    lg->Draw(); keep.push_back(lg);
                }
                bot->cd(); bot->SetLogx(v.logx); bot->SetGridy();
                hr->SetMarkerStyle(20); hr->SetMarkerSize(0.7); hr->SetLineColor(kRed + 1); hr->SetMarkerColor(kRed + 1);
                if (IsEtaView(v.name)) { const auto yr = EtaRatioRange({sr}); hr->SetMinimum(yr.first); hr->SetMaximum(yr.second); }
                else { const auto yr = CappedRatioRange({sr}); hr->SetMinimum(yr.first); hr->SetMaximum(yr.second); }
                hr->GetYaxis()->SetTitle("corrected / truth"); hr->GetYaxis()->SetNdivisions(505);
                hr->GetYaxis()->SetTitleSize(0.11); hr->GetYaxis()->SetTitleOffset(0.62); hr->GetYaxis()->SetLabelSize(0.10);
                hr->GetXaxis()->SetTitle(v.xt.c_str()); hr->GetXaxis()->SetTitleSize(0.12); hr->GetXaxis()->SetLabelSize(0.10);
                hr->Draw("E1");
                OffScaleArrows(hr, kRed + 1, keep);
                auto* l1 = new TLine(v.x.front(), 1, v.x.back(), 1); l1->SetLineStyle(2); l1->Draw(); keep.push_back(l1);
            }
            cv.SaveAs((pdir + sub + "/closure_" + v.name + "_" + wp + "WP.png").c_str());
            for (auto* o : keep) delete o;
        }
        if (strict_same_sample) continue;

        // ---- comparison: both closure ratios + reweighted/nominal
        // legend in its own band above the panels (off the data, incl. the frame-edge off-scale arrows)
        const double band = 70.;
        TCanvas cv("cv2", "", 420 * ncol, 400 * nrow + band);
        const double fb = band / (400. * nrow + band);
        auto* pleg = new TPad("pleg", "", 0., 1. - fb, 1., 1.); auto* pmain = new TPad("pmain", "", 0., 0., 1., 1. - fb);
        pleg->Draw(); pmain->Draw(); pmain->Divide(ncol, nrow);
        std::vector<TObject*> keep;
        TH1D *leg_a = nullptr, *leg_b = nullptr, *leg_d = nullptr;
        for (int p = 0; p < np; ++p) {
            pmain->cd(p + 1); gPad->SetLogx(v.logx); gPad->SetGridy(); gPad->SetLeftMargin(0.16); gPad->SetBottomMargin(0.14);
            gPad->SetTopMargin(0.12);   // the panel range label sits ABOVE the frame, clear of the frame-edge off-scale arrows
            const Series a = Extract(cn, tn, p * nx, nx), b = Extract(cr, tr, p * nx, nx), d = Extract(cr, tr, p * nx, nx, cn, tn);
            TH1D* ha = MakeHist(Form("ha_%s_%d", v.name.c_str(), p), v.x, a, false);
            TH1D* hb = MakeHist(Form("hb_%s_%d", v.name.c_str(), p), v.x, b, false);
            TH1D* hd = MakeHist(Form("hd_%s_%d", v.name.c_str(), p), v.x, d, false);
            keep.push_back(ha); keep.push_back(hb); keep.push_back(hd);
            ha->SetLineColor(kBlue + 1); ha->SetMarkerColor(kBlue + 1); ha->SetMarkerStyle(20); ha->SetMarkerSize(0.7);
            hb->SetLineColor(kRed + 1);  hb->SetMarkerColor(kRed + 1);  hb->SetMarkerStyle(21); hb->SetMarkerSize(0.7);
            hd->SetLineColor(kBlack);    hd->SetLineWidth(2);
            if (IsEtaView(v.name)) { const auto yr = EtaRatioRange({a, b, d}); ha->SetMinimum(yr.first); ha->SetMaximum(yr.second); }
            else { const auto yr = CappedRatioRange({a, b, d}); ha->SetMinimum(yr.first); ha->SetMaximum(yr.second); }
            ha->GetYaxis()->SetTitle("ratio"); ha->GetXaxis()->SetTitle(v.xt.c_str());
            ha->GetXaxis()->SetTitleSize(0.05); ha->GetYaxis()->SetTitleSize(0.05);
            ha->Draw("E1"); hb->Draw("E1 same");
            // reweighted / not-reweighted line: a step polyline per contiguous run of NON-EMPTY bins (plot review 2026-11-23
            // it.3: "hist" drew empty cells (d = 0) as a fall to the frame floor); hd itself is kept for the legend only
            for (int i = 1; i <= nx;) {
                if (hd->GetBinContent(i) <= 0) { ++i; continue; }
                auto* gd = new TGraph(); keep.push_back(gd);
                for (; i <= nx && hd->GetBinContent(i) > 0; ++i) {
                    gd->AddPoint(hd->GetXaxis()->GetBinLowEdge(i), hd->GetBinContent(i));
                    gd->AddPoint(hd->GetXaxis()->GetBinUpEdge(i), hd->GetBinContent(i));
                }
                gd->SetLineColor(kBlack); gd->SetLineWidth(2); gd->Draw("L same");
            }
            hb->SetMinimum(ha->GetMinimum()); hb->SetMaximum(ha->GetMaximum());
            OffScaleArrows(ha, kBlue + 1, keep); OffScaleArrows(hb, kRed + 1, keep);
            auto* l1 = new TLine(v.x.front(), 1, v.x.back(), 1); l1->SetLineStyle(2); l1->Draw(); keep.push_back(l1);
            TLatex lt; lt.SetNDC(); lt.SetTextSize(0.05);
            lt.DrawLatex(0.20, 0.91, Range(v.panel[p], v.panel[p + 1], v.pvar.c_str(), v.punit.c_str()).c_str());
            if (p == 0) { leg_a = ha; leg_b = hb; leg_d = hd; }
        }
        pleg->cd();
        auto* lg = new TLegend(0.01, 0.02, 0.99, 0.98); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetNColumns(2);
        lg->SetTextSize(std::min(0.30, 0.30 * 3. / ncol));
        lg->AddEntry((TObject*)nullptr, sample_text.c_str(), "");
        lg->AddEntry(leg_a, "corrected / truth, MC truth spectrum", "pe");
        lg->AddEntry(leg_d, "reweighted / not reweighted", "l");
        lg->AddEntry(leg_b, "corrected / truth, #eta^{pair} shape reweighted to data", "pe");
        lg->Draw(); keep.push_back(lg);
        cv.SaveAs((pdir + "comparison/closure_ratio_" + v.name + "_" + wp + "WP.png").c_str());
        for (auto* o : keep) delete o;
        delete pleg; delete pmain;
    }

    if (strict_same_sample && !ptfine) return;   // the legacy procedure comparison is a split-sample study
    // ---- procedures: truth + the corrected series, their ratios (same half A / half B for every procedure)
    struct Pr { std::string name, label; int color, marker; };
    const std::vector<Pr> procs = ptfine ? std::vector<Pr>{
        {"coarse3D_m",        Form("%d coarse p_{T} bins, cell-wise", (int)ept.size() - 1), kRed + 1, 20},
        {"ptfine3D_m",        Form("%d p_{T} bins (finer low p_{T}), cell-wise", (int)Vec(f.get(), "edges_pt_reco_effcy").size() - 1), kBlue + 1, 21},
        {"ptfine3D_m_interp", Form("%d p_{T} bins, interpolated in ln p_{T}", (int)Vec(f.get(), "edges_pt_reco_effcy").size() - 1), kGreen + 2, 22}}
      : std::vector<Pr>{
        {"coarse3D_m",  "#varepsilon(p_{T}, #eta^{pair} coarse, m_{#mu#mu})", kRed + 1, 20},
        {"fine3D_m",    "#varepsilon(p_{T}, #eta^{pair} fine, m_{#mu#mu})", kBlue + 1, 21},
        {"fine2D",      "#varepsilon(p_{T}, #eta^{pair} fine)", kGreen + 2, 22},
        {"coarse3D_dR", "#varepsilon(p_{T}, #eta^{pair} coarse, #DeltaR_{#mu#mu})", kMagenta + 1, 33}};
    const int npr = procs.size();
    const int kRes = 2;
    for (const auto& v : views) {
        const int nx = v.x.size() - 1, np = v.panel.size() - 1;
        const int ncol = np <= 3 ? np : (int)std::ceil(std::sqrt((double)np)), nrow = (np + ncol - 1) / ncol;   // ncols >= nrows
        auto g = [&](const std::string& s) {
            auto* h = (TH2D*)f->Get(("h_" + v.name + "_" + s).c_str());
            if (!h) throw std::runtime_error("missing h_" + v.name + "_" + s);
            return h; };
        for (int var = 0; var < (strict_same_sample ? 1 : 2); ++var) {
            const std::string prior = var ? "rw" : "nom";
            TH2D* t = g("truth_" + prior);
            // legend in its own band above the panels (plot review 2026-11-23 #2: in panel 0 it covered the data)
            const double band = kRes * 80.;
            TCanvas cv("cv3", "", kRes * 420 * ncol, kRes * 400 * nrow + band);
            const double fb = band / (kRes * 400. * nrow + band);
            auto* pleg = new TPad("pleg3", "", 0., 1. - fb, 1., 1.); auto* pmain = new TPad("pmain3", "", 0., 0., 1., 1. - fb);
            pleg->Draw(); pmain->Draw(); pmain->Divide(ncol, nrow);
            std::vector<TObject*> keep;
            auto* lg = new TLegend(0.01, 0.04, 0.99, 0.96); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetNColumns(3);
            lg->SetTextSize(0.24); keep.push_back(lg);
            lg->AddEntry((TObject*)nullptr, sample_text.c_str(), "");
            lg->AddEntry((TObject*)nullptr, prior_text(var).c_str(), "");
            for (int p = 0; p < np; ++p) {
                pmain->cd(p + 1);
                auto* top = new TPad(Form("pt%d", p), "", 0, 0.38, 1, 1); top->SetBottomMargin(0.02); top->SetLeftMargin(0.16); top->SetTopMargin(0.10);
                auto* bot = new TPad(Form("pb%d", p), "", 0, 0, 1, 0.38); bot->SetTopMargin(0.02); bot->SetBottomMargin(0.30); bot->SetLeftMargin(0.16);
                top->Draw(); bot->Draw(); keep.push_back(top); keep.push_back(bot);
                TH1D* ht = MakeHist(Form("pht_%s_%d_%d", v.name.c_str(), var, p), v.x, Extract(t, nullptr, p * nx, nx), v.per_width);
                keep.push_back(ht);
                top->cd(); top->SetLogx(v.logx); top->SetLogy(v.logx);
                ht->SetLineColor(kBlack); ht->SetLineWidth(2 * kRes);
                const double ymax = ht->GetBinContent(ht->GetMaximumBin());
                ht->SetMaximum(v.logx ? ymax * 30 : ymax * 1.6);   // legend in the band above the panels
                if (v.logx) ht->SetMinimum(ymax * 1e-6); else ht->SetMinimum(0);
                ht->GetYaxis()->SetTitle("MC yield / bin width [a.u.]");
                ht->GetYaxis()->SetTitleSize(0.055); ht->GetYaxis()->SetLabelSize(0.05); ht->GetXaxis()->SetLabelSize(0);
                ht->Draw("hist");
                bot->cd(); bot->SetLogx(v.logx); bot->SetGridy();
                auto* fr = new TH1D(Form("pfr_%s_%d_%d", v.name.c_str(), var, p), "", nx, v.x.data()); keep.push_back(fr);
                {
                    std::vector<Series> rs;
                    for (const auto& pr : procs) rs.push_back(Extract(g("corr_" + pr.name + "_" + prior), t, p * nx, nx));
                    const auto yr = IsEtaView(v.name) ? EtaRatioRange(rs) : CappedRatioRange(rs);
                    fr->SetMinimum(yr.first); fr->SetMaximum(yr.second);
                }
                fr->GetYaxis()->SetTitle("corrected / truth"); fr->GetYaxis()->SetNdivisions(505);
                fr->GetYaxis()->SetTitleSize(0.09); fr->GetYaxis()->SetTitleOffset(0.75); fr->GetYaxis()->SetLabelSize(0.085);
                fr->GetXaxis()->SetTitle(v.xt.c_str()); fr->GetXaxis()->SetTitleSize(0.10); fr->GetXaxis()->SetLabelSize(0.085);
                fr->Draw("AXIS");
                auto* l1 = new TLine(v.x.front(), 1, v.x.back(), 1); l1->SetLineStyle(2); l1->SetLineWidth(kRes); l1->Draw(); keep.push_back(l1);
                if (p == 0) lg->AddEntry(ht, strict_same_sample ? "truth (full sample)" : "truth, half B of events", "l");
                for (int k = 0; k < npr; ++k) {
                    TH2D* c = g("corr_" + procs[k].name + "_" + prior);
                    TH1D* hc = MakeHist(Form("phc_%s_%d_%d_%d", v.name.c_str(), var, p, k), v.x, Extract(c, nullptr, p * nx, nx), v.per_width);
                    keep.push_back(hc);
                    hc->SetLineColor(procs[k].color); hc->SetMarkerColor(procs[k].color);
                    hc->SetMarkerStyle(procs[k].marker); hc->SetMarkerSize(0.6 * kRes);
                    top->cd(); hc->Draw("P same");
                    const Series r = Extract(c, t, p * nx, nx);
                    auto* gr = new TGraphErrors(nx); keep.push_back(gr);
                    const double off = (k - 0.5 * (npr - 1)) * 0.18;
                    for (int i = 0; i < nx; ++i) {
                        const double lo = v.x[i], hi = v.x[i + 1];
                        const double x = v.logx ? std::exp(std::log(lo) + (std::log(hi) - std::log(lo)) * (0.5 + off))
                                                : lo + (hi - lo) * (0.5 + off);
                        gr->SetPoint(i, x, r.v[i]); gr->SetPointError(i, 0, r.e[i]);
                    }
                    gr->SetLineColor(procs[k].color); gr->SetMarkerColor(procs[k].color);
                    gr->SetMarkerStyle(procs[k].marker); gr->SetMarkerSize(0.6 * kRes); gr->SetLineWidth(kRes);
                    bot->cd(); gr->Draw("P same");
                    {
                        std::vector<double> xs(gr->GetX(), gr->GetX() + nx), ys(gr->GetY(), gr->GetY() + nx);
                        OffScaleArrows(xs, ys, fr->GetMinimum(), fr->GetMaximum(), procs[k].color, keep);
                    }
                    if (p == 0) lg->AddEntry(hc, procs[k].label.c_str(), "p");
                }
                top->cd();
                TLatex lt; lt.SetNDC(); lt.SetTextSize(0.055);
                lt.DrawLatex(0.20, 0.83, Range(v.panel[p], v.panel[p + 1], v.pvar.c_str(), v.punit.c_str()).c_str());
            }
            pleg->cd(); lg->Draw();
            const std::string psub = strict_same_sample ? "strict_same_sample" : var ? "split_reweighted" : "split_nominal";
            cv.SaveAs((pdir + "procedures/" + psub + "/closure_" + v.name + "_" + wp + "WP.png").c_str());
            for (auto* o : keep) delete o;
        }
    }
}
