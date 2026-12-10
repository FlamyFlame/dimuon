// Pb+Pb overlay FULL Delta R corrections (Step 3 cross term, Step 4 single mu4): CENTRALITY SHAPE COMPARISON of the
// fitted eps_dR as applied. Tracking doc: docs/tracking/pbpb_overlay_full_efficiencies.md (D11, D15, D16; 2026-11-16 plan).
//
// One PNG per (step, form, pair-pT bin); one subplot per |eta^pair| cell of mode nocorr (OS; all cells of the grid);
// in each subplot the 6 crossx centrality classes overlaid:
//   solid  = the eps_dR the analysis APPLIES (DrCorrectionEvaluator::Eval at the cell centre: the accepted fit, flat f(1)
//            above dR = 1); a class WITHOUT an accepted fit gets eps_dR = 1 (D15), drawn as a thin dotted line at 1;
//   dashed = the stored fit of a class the evaluator REJECTS (fit_ok 0 / GoF p < 1e-3 / baseline C), for reference only;
//   points = the measured (D16 N_eff-merged) eps_dR of the reference (10-20 %) and the two extreme classes (0-5, 50-80 %),
//            so the significance of a difference between curves can be judged.
// Ratio pad: applied eps_dR(class) / applied eps_dR(10-20 %) for all classes, + the extreme classes' points / applied reference.
// Nothing refitted. Input = the D16 fit products (DrCorrFitFile, overlay FULL, Tight). R_p and R_max are read from the fit
// files' provenance stamp (as plot_dr_correction_fits.cxx), never retyped.
// Output: plots/pbpb_trigger_efficiency/mc_based/pbpb24_full_centrality_dependence/<DrCorrFitDir(step)>/<form>/
//         dr_fit_centrality_<form>_pt<i>.png
// Usage: root -l -b -q 'plot_pbpb_dr_fit_centrality_shapes.cxx+(3, "expo_enh")'   // step 3|4, form expo_enh|polyu_enh_rp05
#include "plot_dr_correction_fits.cxx"
#include "dr_correction_apply.h"

namespace DrCtrShapes {
const std::string kOutRoot = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/pbpb_trigger_efficiency/mc_based/"
                             "pbpb24_full_centrality_dependence/";
const int kNCtr = 6, kRefCtr = 2;
const std::vector<int> kPtsCtr = {0, 2, 5};   // classes whose measured points are drawn (most central, reference, most peripheral)
const std::vector<Color_t> kCtrCol = {kRed + 1, kOrange + 7, kGreen + 2, kAzure + 1, kBlue + 2, kViolet + 1};
const std::vector<Style_t> kCtrMk  = {20, 21, 22, 23, 33, 34};
const double kDrHi = 1.0;
const int kNP = 400, kNPDash = 40;   // the rejected curve uses few points so that its dash pattern is visible

void AxisStyle(TH1* fr, bool bottom, const char* yt, const char* xt = "")
{
    TAxis *ax = fr->GetXaxis(), *ay = fr->GetYaxis();
    for (TAxis* a : {ax, ay}) { a->SetLabelFont(43); a->SetTitleFont(43); a->SetLabelSize(20); a->SetTitleSize(23); }
    ay->SetTitle(yt); ay->SetTitleOffset(bottom ? 2.0 : 2.3); ay->SetNdivisions(bottom ? 504 : 506);
    if (bottom) { ax->SetTitle(xt); ax->SetTitleOffset(1.3); } else { ax->SetLabelSize(0); ax->SetTitleSize(0); }
}
double ProvValue(TFile* f, const char* key)
{
    auto* pr = dynamic_cast<TNamed*>(f->Get("provenance"));
    if (!pr) return -1.;
    const TString t = pr->GetTitle();
    const Ssiz_t i = t.Index(key);
    return i >= 0 ? TString(t(i + strlen(key), 8)).Atof() : -1.;
}
}  // namespace DrCtrShapes

void plot_pbpb_dr_fit_centrality_shapes(int step = 3, std::string form = "expo_enh")
{
    DrCorrRequireNoMu4Variant("plot_pbpb_dr_fit_centrality_shapes");   // reads overlay chain products, writes a FIXED nominal path
    using namespace DrCtrShapes;
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0); gStyle->SetOptTitle(0);
    if (step != 3 && step != 4) throw std::runtime_error("step must be 3 or 4");
    if (form != "expo_enh" && form != "polyu_enh_rp05") throw std::runtime_error("form must be expo_enh | polyu_enh_rp05 (D15)");
    const std::string mode = "nocorr", sign = "os";

    std::vector<std::unique_ptr<DrCorrectionEvaluator>> ev;
    std::vector<TFile*> ff;
    std::vector<std::string> ctrTex;
    for (int k = 0; k < kNCtr; ++k) {
        const DrCorrSample id = GetDrCorrSample("overlay", true, 24, k);
        ctrTex.push_back(Form("%d-%d%%", id.ctr_lo, id.ctr_hi));
        ev.emplace_back(new DrCorrectionEvaluator());
        ev.back()->Load(id, true, form, sign, mode, step);
        ff.push_back(TFile::Open(DrCorrFitFile(id, true, step, form, sign, mode).c_str(), "READ"));
        if (!ff.back() || ff.back()->IsZombie()) throw std::runtime_error("cannot open the fit file of " + ctrTex.back());
    }
    const TAxis* ax = ev[0]->h_fit_ok->GetXaxis();
    const TAxis* ay = ev[0]->h_fit_ok->GetYaxis();
    for (int k = 1; k < kNCtr; ++k) {
        const TAxis *bx = ev[k]->h_fit_ok->GetXaxis(), *by = ev[k]->h_fit_ok->GetYaxis();
        if (bx->GetNbins() != ax->GetNbins() || by->GetNbins() != ay->GetNbins()) throw std::runtime_error("cell grid differs between centralities");
        for (int i = 1; i <= ax->GetNbins() + 1; ++i) if (bx->GetBinLowEdge(i) != ax->GetBinLowEdge(i)) throw std::runtime_error("pair-pT axis differs");
        for (int i = 1; i <= ay->GetNbins() + 1; ++i) if (by->GetBinLowEdge(i) != ay->GetBinLowEdge(i)) throw std::runtime_error("eta axis differs");
    }
    if (!ev[0]->eta_folded) throw std::runtime_error("mode nocorr must be |eta^pair|-folded");
    // constants of the form, from the provenance stamp; must agree across the six files
    const double rmax = ProvValue(ff[0], "R_max="), rp = ProvValue(ff[0], "Rp=");
    for (int k = 1; k < kNCtr; ++k)
        if (ProvValue(ff[k], "R_max=") != rmax || ProvValue(ff[k], "Rp=") != rp) throw std::runtime_error("provenance R_max / Rp differ between centralities");
    if (form == "expo_enh" && rmax <= 0.) throw std::runtime_error("expo_enh fit files carry no R_max in their provenance");
    if (form == "polyu_enh_rp05" && rp <= 0.) throw std::runtime_error("polyu_enh_rp05 fit files carry no Rp in their provenance");
    const auto eq = MethodFormulaTex(form, true, form == "expo_enh" ? rmax : -1.);
    const std::string eq3 = form == "polyu_enh_rp05" ? Form("R_{p} = %.2f", rp) : "";
    const std::string stepTex = step == 3 ? "Step 3: #varepsilon_{#DeltaR}^{cross} = P(both #mu mu4) / (#varepsilon_{1}#varepsilon_{2})"
                                          : "Step 4: #varepsilon_{#DeltaR}^{single}";
    const std::string dir = kOutRoot + DrCorrFitDir("overlay", step) + "/" + form + "/";
    gSystem->mkdir(dir.c_str(), true);
    int npng = 0, nrej = 0, nnofit = 0;
    const int n = ay->GetNbins();
    for (int iy = 1; iy <= ax->GetNbins(); ++iy) {
        const double pt = ax->GetBinCenter(iy);
        const int W = 760, H = 640;
        TCanvas c(Form("c_%d_%d", step, iy), "", W * n, H);
        for (int ip = 0; ip < n; ++ip) {
            const int iz = ip + 1;
            const double eta = ay->GetBinCenter(iz);
            std::vector<TGraph*> app(kNCtr, nullptr), dash(kNCtr, nullptr), rat(kNCtr, nullptr);
            std::vector<TGraphErrors*> pts(kNCtr, nullptr), rpts(kNCtr, nullptr);
            std::vector<bool> acc(kNCtr, false);
            double lo = 1e9, hi = -1e9, rlo = 1e9, rhi = -1e9;
            auto ext = [](double y, double& a, double& b) { a = std::min(a, y); b = std::max(b, y); };
            for (int k = 0; k < kNCtr; ++k) {
                acc[k] = ev[k]->cells[iy - 1][iz - 1].fit != nullptr;
                auto* g = new TGraph(kNP);   // APPLIED eps_dR (1 without an accepted fit)
                for (int i = 0; i < kNP; ++i) {
                    const double dr = kDrHi * i / (kNP - 1.), y = ev[k]->Eval(dr, pt, eta);
                    g->SetPoint(i, dr, y); ext(y, lo, hi);
                }
                g->SetLineColor(kCtrCol[k]); g->SetLineWidth(acc[k] ? 2 : 1); g->SetLineStyle(acc[k] ? 1 : 3);
                app[k] = g;
                if (!acc[k]) ++nnofit;
                if (TF1* fs = dynamic_cast<TF1*>(ff[k]->Get(Form("f_step%d_pt%d_eta%d", step, iy, iz))); fs && !acc[k]) {
                    ++nrej;
                    auto* d = new TGraph(kNPDash);
                    for (int i = 0; i < kNPDash; ++i) {
                        const double dr = kDrHi * i / (kNPDash - 1.), y = fs->Eval(std::min(std::max(dr, fs->GetXmin()), fs->GetXmax()));
                        d->SetPoint(i, dr, y); ext(y, lo, hi);
                    }
                    d->SetLineColor(kCtrCol[k]); d->SetLineWidth(2); d->SetLineStyle(7);
                    dash[k] = d;
                }
                if (std::find(kPtsCtr.begin(), kPtsCtr.end(), k) != kPtsCtr.end())
                    if (auto* gp = dynamic_cast<TGraphErrors*>(ff[k]->Get(Form("g_step%d_pt%d_eta%d", step, iy, iz)))) {
                        auto* p = new TGraphErrors();
                        for (int i = 0; i < gp->GetN(); ++i) {
                            if (gp->GetX()[i] > kDrHi) continue;
                            const int j = p->GetN();
                            p->SetPoint(j, gp->GetX()[i], gp->GetY()[i]); p->SetPointError(j, 0., gp->GetEY()[i]);
                            const double ey = std::min(gp->GetEY()[i], 0.5);   // whole error bar in range (capped: a few-pair point must not flatten the curves)
                            ext(gp->GetY()[i] - ey, lo, hi); ext(gp->GetY()[i] + ey, lo, hi);
                        }
                        p->SetMarkerStyle(kCtrMk[k]); p->SetMarkerSize(0.9); p->SetMarkerColor(kCtrCol[k]); p->SetLineColor(kCtrCol[k]);
                        pts[k] = p;
                    }
            }
            for (int k = 0; k < kNCtr; ++k) {   // ratio of APPLIED corrections (both 1 where no accepted fit)
                auto* r = new TGraph(kNP);
                for (int i = 0; i < kNP; ++i) {
                    const double y = app[k]->GetY()[i] / app[kRefCtr]->GetY()[i];
                    r->SetPoint(i, app[k]->GetX()[i], y); ext(y, rlo, rhi);
                }
                r->SetLineColor(kCtrCol[k]); r->SetLineWidth(acc[k] ? 2 : 1); r->SetLineStyle(acc[k] ? 1 : 3);
                rat[k] = r;
                if (pts[k] && k != kRefCtr) {
                    auto* q = new TGraphErrors();
                    for (int i = 0; i < pts[k]->GetN(); ++i) {
                        const double x = pts[k]->GetX()[i], ref = ev[kRefCtr]->Eval(x, pt, eta);
                        q->SetPoint(i, x, pts[k]->GetY()[i] / ref); q->SetPointError(i, 0., pts[k]->GetEY()[i] / ref);
                    }
                    q->SetMarkerStyle(kCtrMk[k]); q->SetMarkerSize(0.8); q->SetMarkerColor(kCtrCol[k]); q->SetLineColor(kCtrCol[k]);
                    rpts[k] = q;
                }
            }
            const double s = std::max(hi - lo, 0.2), rs = std::max(rhi - rlo, 0.2);
            // room for the legends: panel 1 = class legend (5 rows); last panel = one text row per equation line
            const int nEqLines = 3 + !eq.second.empty() + !eq3.empty();
            lo -= 0.08 * s; hi += (ip == 0 ? 0.80 : ip == n - 1 ? 0.15 + 0.16 * nEqLines : 0.15) * s;
            rlo -= 0.15 * rs; rhi += 0.15 * rs;
            // ratio-pad points may scatter far (few-pair far-dR points); the pad range follows the curves, points beyond it are clipped
            for (auto* q : rpts) if (q) for (int i = 0; i < q->GetN(); ++i) {
                const double y = q->GetY()[i], e = q->GetEY()[i];
                if (e < 0.5) { rlo = std::min(rlo, y - e); rhi = std::max(rhi, y + e); }
            }
            rlo = std::max(rlo, 0.); rhi = std::min(rhi, 3.);
            rlo = std::floor(rlo * 20.) / 20.; rhi = std::ceil(rhi * 20.) / 20.;   // round to 0.05: clean ratio-pad ticks

            c.cd();
            auto* top = new TPad(Form("t%d", ip), "", (double)ip / n, 0.32, (double)(ip + 1) / n, 1.0);
            auto* bot = new TPad(Form("b%d", ip), "", (double)ip / n, 0.0, (double)(ip + 1) / n, 0.32);
            top->SetMargin(0.17, 0.04, 0.02, 0.10); bot->SetMargin(0.17, 0.04, 0.42, 0.04);
            for (TPad* p : {top, bot}) { p->SetTicks(1, 1); p->Draw(); }
            top->cd();
            TH1F* f1 = top->DrawFrame(0., lo, kDrHi, hi); AxisStyle(f1, false, "#varepsilon_{#DeltaR}");
            auto* l1 = new TLine(0., 1., kDrHi, 1.); l1->SetLineStyle(3); l1->SetLineColor(kGray + 2); if (lo < 1 && hi > 1) l1->Draw();
            for (auto* g : dash) if (g) g->Draw("L same");
            for (auto* g : app) g->Draw("L same");
            for (auto* p : pts) if (p) p->Draw("PZ same");
            TLatex t; t.SetNDC(); t.SetTextFont(43); t.SetTextSize(21);
            t.DrawLatex(0.19, 0.93, Form("%.1f < p_{T}^{pair} < %.1f GeV,  %.1f #leq |#eta^{pair}| < %.1f",
                                         ax->GetBinLowEdge(iy), ax->GetBinUpEdge(iy), ay->GetBinLowEdge(iz), ay->GetBinUpEdge(iz)));
            if (ip == 0) {
                auto* lg = new TLegend(0.20, 0.55, 0.92, 0.89);
                lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(43); lg->SetTextSize(17); lg->SetNColumns(2);
                lg->AddEntry((TObject*)nullptr, "Pythia8 + HIJING overlay MC, opposite sign", "");
                lg->AddEntry((TObject*)nullptr, "", "");
                for (int k = 0; k < kNCtr; ++k) {
                    auto* d = new TGraph(); d->SetLineColor(kCtrCol[k]); d->SetLineWidth(2); d->SetMarkerStyle(kCtrMk[k]); d->SetMarkerColor(kCtrCol[k]);
                    const bool withPts = std::find(kPtsCtr.begin(), kPtsCtr.end(), k) != kPtsCtr.end();
                    lg->AddEntry(d, (ctrTex[k] + (withPts ? " MC, fit" : " fit")).c_str(), withPts ? "LP" : "L");
                }
                auto* dd = new TGraph(); dd->SetLineColor(kGray + 2); dd->SetLineStyle(7); dd->SetLineWidth(2);
                lg->AddEntry(dd, "rejected fit", "L");
                auto* dn = new TGraph(); dn->SetLineColor(kGray + 2); dn->SetLineStyle(3);
                lg->AddEntry(dn, "no fit: #varepsilon_{#DeltaR} = 1", "L");
                lg->Draw();
            }
            if (ip == n - 1) {
                TLatex e; e.SetNDC(); e.SetTextFont(43); e.SetTextSize(17);
                double y = 0.84;
                for (const std::string& s2 : {stepTex, eq.first, eq.second, eq3, std::string("#varepsilon_{#DeltaR}(#DeltaR > 1) = f(1)")})
                    if (!s2.empty()) { e.DrawLatex(0.20, y, s2.c_str()); y -= 0.06; }
            }
            bot->cd();
            TH1F* f2 = bot->DrawFrame(0., rlo, kDrHi, rhi);
            AxisStyle(f2, true, ("ratio to " + ctrTex[kRefCtr]).c_str(), "#DeltaR");
            auto* l2 = new TLine(0., 1., kDrHi, 1.); l2->SetLineStyle(3); l2->SetLineColor(kGray + 2); l2->Draw();
            for (auto* g : rat) g->Draw("L same");
            for (auto* q : rpts) if (q) q->Draw("PZ same");
        }
        const std::string path = dir + Form("dr_fit_centrality_%s_pt%d.png", form.c_str(), iy);
        if (path.rfind("/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/", 0) != 0) throw std::runtime_error("output not in the data plot area");
        c.SaveAs(path.c_str());
        ++npng;
    }
    std::cout << "step " << step << " " << form << ": " << npng << " PNGs, " << nrej << " rejected stored fits (dashed), "
              << nnofit << " (class, cell) without an accepted fit (eps_dR = 1)" << std::endl;
}
