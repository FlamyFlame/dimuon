// =============================================================================
// plot_pbpb_dr_fit_applied.cxx
//
// The APPLIED Pb+Pb mu4 eps_dR of Step 3 (cross term) and Step 4 (single leg), exactly as the Pb+Pb cross section / R_AA
// applies them (pbpb_overlay_full_efficiencies.md D30; procedure raa_real_pbpb_efficiencies_202612.md §2, §3b, §3c):
//   eps^pair = min[1, eps_dR^(4)(dR) (eps1 + eps2) - eps1 eps2 eps_dR^(3)(dR)]
// Every curve is the crossx object itself -- PbPbPairTrigEffCrossxEvaluator::EvalOS (opposite sign: own unit / mean of the two
// neighbouring units / the one accepted neighbour / 1, joint S3+S4 rejection) and ::EvalSS (same sign: the 0-80 % fit in the
// OS-corrected cells only) -- evaluated at the cell centre (geometric-mean pair pT, |eta^pair| cell centre). The figures
// therefore follow any change of the application code or of the fit files automatically; nothing is refitted or re-routed here.
// The fit files are read from the directory the crossx code reads (DrCorrFitDir: nominal, or MCTRIGEFF_DRCORR_FIT_DIR); the
// plotter compares it with the pbpb_dr_fit_dir stamp of every year's crossx output and reports a mismatch (crossx not yet
// refilled with the plotted fits) on stdout and in provenance.txt.
//
// LAYOUT: one PNG per (step, coarse pair-pT bin = ParamsSet::pair_pt_coarse_bins, |eta^pair| cell = barrel / endcap of
// the fit files' own folded axis, D31 edge 1.05); one panel per centrality class (PbPbBaseClass classes), opposite sign (red) and same sign (blue)
// overlaid: the overlay MC points of the unit the D20 rule assigns to the class (filled = that unit's fit is applied, open =
// measured but not applied) and the applied curve; per panel and sign the source, the serving fit's C and chi2/ndf, and
// the D27 low-dR cap.
// Vertical dashed line: the one-sided 2.5 sigma upper-tail DeltaR quantile q of the Pb+Pb DATA signal region (opposite sign,
// eta^pair- and centrality-integrated; P(DeltaR > q) = 6.2e-3), from plot_pbpb_dr_signal_region_quantiles.cxx (sign,
// eta^pair and centrality agree with it within ~0.01 or their statistics, D30 (1)).
//
// Usage (from Analysis/plotting_codes/trig_effcy/mc_based/):  root -l -b -q 'plot_pbpb_dr_fit_applied.cxx+'
// Output: <plots>/pbpb_trigger_efficiency/mc_based/applied_dr_correction/step{3_cross_term,4_single_leg}/
//         dr_fit_applied_pair_pt_<lo>_<hi>_{barrel,endcap}.png + provenance.txt
// =============================================================================
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include <Math/ProbFuncMathCore.h>
#include <TCanvas.h>
#include <TF1.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TNamed.h>
#include <TPad.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>

#include "../../../Utilities/PbPbPairTrigEffCrossxEvaluator.h"

namespace PbPbDrApplied {
const double kXlo = 0.0, kXhi = DrCorrectionEvaluator::kDrMax;
const char* kDataArea = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/";
const char* kQuantileFile =
    "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/pbpb_combined/dr_signal_region_quantiles_pbpb_23_24_25_26_single_mu4_tight.root";
const std::vector<int> kCrossxYears = {23, 24, 25, 26};
const Color_t kCol[2] = {kRed + 1, kAzure + 2};   // 0 = opposite sign, 1 = same sign
const int kYear = PbPbPairTrigEffCrossxEvaluator::kOverlayYear;

struct FitSrc { std::unique_ptr<TFile> f; TH2D *hchi = nullptr, *hcap = nullptr; };
std::map<std::string, FitSrc> g_files;   // key: sign|unit|step
FitSrc& Fit(const std::string& sign, int unit, int step, const std::string& form)
{
    const std::string key = sign + "|" + std::to_string(unit) + "|" + std::to_string(step);
    auto it = g_files.find(key);
    if (it != g_files.end()) return it->second;
    const DrCorrSample cfg = GetDrCorrSampleCtrUnit("overlay", true, kYear, unit);
    const std::string p = DrCorrFitFile(cfg, true, step, form, sign, DrCorrD18Mode());
    FitSrc s;
    s.f.reset(TFile::Open(p.c_str(), "READ"));
    if (!s.f || s.f->IsZombie()) throw std::runtime_error("plot_pbpb_dr_fit_applied: cannot open " + p);
    s.hchi = dynamic_cast<TH2D*>(s.f->Get(Form("h_step%d_chi2ndf", step)));
    s.hcap = dynamic_cast<TH2D*>(s.f->Get(Form("h_step%d_lowdr_cap_x1", step)));
    if (!s.hchi || !s.hcap) throw std::runtime_error("plot_pbpb_dr_fit_applied: chi2ndf / lowdr_cap_x1 map missing in " + p);
    return g_files.emplace(key, std::move(s)).first->second;
}
std::string UnitText(int u)
{
    const DrCorrCtrBin cb = GetDrCorrCtrBin(u, kYear, true);
    return Form("%d-%d%%", cb.lo, cb.hi);
}
// "C = x #pm y,  #chi^{2}/ndf = z" (+ cap) of one serving fit
std::vector<std::string> FitLines(const std::string& sign, int unit, int step, const std::string& form, int ib, int iz)
{
    FitSrc& s = Fit(sign, unit, step, form);
    std::vector<std::string> out;
    auto* f = dynamic_cast<TF1*>(s.f->Get(Form("f_step%d_pt%d_eta%d", step, ib, iz)));
    std::string l;
    if (f) { const int kc = f->GetParNumber("C"); l = Form("C = %.3f #pm %.3f,  ", f->GetParameter(kc), f->GetParError(kc)); }
    l += Form("#chi^{2}/ndf = %.2f", s.hchi->GetBinContent(ib, iz));
    out.push_back(l);
    const double x1 = s.hcap->GetBinContent(ib, iz);
    if (x1 > 0.) out.push_back(Form("capped below #DeltaR = %.3f", x1));
    return out;
}
// which of the two fits of a jointly rejected unit failed (a3 / a4 = Step-3 cross-term / Step-4 single-leg fit accepted)
std::string WhichRejected(bool a3, bool a4)
{
    if (!a3 && !a4) return "both fits";
    if (!a3) return "cross-term fit";
    if (!a4) return "single-leg fit";
    throw std::runtime_error("WhichRejected: called for a jointly accepted unit");
}
TGraphErrors* Points(const std::string& sign, int unit, int step, const std::string& form, int ib, int iz)
{
    FitSrc& s = Fit(sign, unit, step, form);
    return dynamic_cast<TGraphErrors*>(s.f->Get(Form("g_step%d_pt%d_eta%d", step, ib, iz)));
}
}  // namespace PbPbDrApplied

void plot_pbpb_dr_fit_applied()
{
    using namespace PbPbDrApplied;
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0); gStyle->SetOptTitle(0);
    const bool tight = true;   // the crossx WP (nominal); the Pb+Pb dR fits exist for Tight only

    PbPbPairTrigEffCrossxEvaluator ev;
    ev.Load(tight);
    const std::string form = ev.method;

    // ---- provenance: fit dir read here vs the one every year's crossx output was filled with --------------------------
    const DrCorrSample c0 = GetDrCorrSampleCtrUnit("overlay", tight, kYear, 0);
    const std::string dir_here = DrCorrFitDirStamp(c0);
    std::vector<std::string> prov;
    prov.push_back("fit dir read (= what a crossx run in this environment reads): " + dir_here);
    prov.push_back("procedure: " + ev.Describe());
    int n_mismatch = 0;
    for (int y : kCrossxYears) {
        const std::string fx = Form("/usatlas/u/yuhanguo/usatlasdata/dimuon_data/pbpb_20%d/histograms_real_pairs_pbpb_20%d_single_mu4_no_trg_plots_nominal.root", y, y);
        std::unique_ptr<TFile> f(TFile::Open(fx.c_str(), "READ"));
        auto* t = f && !f->IsZombie() ? dynamic_cast<TNamed*>(f->Get("pbpb_dr_fit_dir")) : nullptr;
        auto* tp = f && !f->IsZombie() ? dynamic_cast<TNamed*>(f->Get("pbpb_trig_eff_pair")) : nullptr;
        const std::string st = t ? t->GetTitle() : "(no stamp)";
        const bool same_dir = (st == dir_here), same_proc = tp && std::string(tp->GetTitle()) == ev.Describe();
        if (!same_dir || !same_proc) ++n_mismatch;
        prov.push_back(Form("20%d crossx output: fit dir %s [%s], procedure %s", y, st.c_str(), same_dir ? "SAME" : "DIFFERENT",
                            same_proc ? "SAME" : "DIFFERENT"));
    }
    if (n_mismatch)
        prov.push_back("WARNING: the crossx outputs on disk were NOT filled with the plotted fits / procedure -- the figures show what a "
                       "crossx refill applies now; the current R_AA is stale relative to them.");
    for (const auto& l : prov) std::cout << l << "\n";

    // ---- signal-region DeltaR quantile (OS, integrated) per coarse pair-pT bin -----------------------------------------
    std::unique_ptr<TFile> fq(TFile::Open(kQuantileFile, "READ"));
    if (!fq || fq->IsZombie()) throw std::runtime_error(std::string("plot_pbpb_dr_fit_applied: cannot open ") + kQuantileFile
                                                        + " (run plot_pbpb_dr_signal_region_quantiles.cxx first)");
    auto* hq = dynamic_cast<TH1D*>(fq->Get("h_q_os_pt"));
    if (!hq) throw std::runtime_error("plot_pbpb_dr_fit_applied: h_q_os_pt missing");
    const TAxis* ax = ev.pt_axis.get();
    const int npt = ax->GetNbins();
    if (hq->GetNbinsX() != npt) throw std::runtime_error("quantile pT axis != the crossx coarse pair-pT axis");
    for (int i = 1; i <= npt + 1; ++i)
        if (std::fabs(hq->GetXaxis()->GetBinLowEdge(i) - ax->GetBinLowEdge(i)) > 1e-3)
            throw std::runtime_error("quantile pT edges differ from ParamsSet::pair_pt_coarse_bins");

    // barrel / endcap |eta^pair| cells: the folded Y axis of the fit cells the evaluator serves (the fit files' own edge, D31;
    // identical over every unit / step / sign, checked in its Load)
    const TAxis* ay = ev.s3.begin()->second->h_fit_ok->GetYaxis();
    if (ay->GetNbins() != kDrCorrD20NEtaCells) throw std::runtime_error("fit cells are not barrel / endcap");
    const double eta_lo[2] = {ay->GetBinLowEdge(1), ay->GetBinLowEdge(2)}, eta_hi[2] = {ay->GetBinUpEdge(1), ay->GetBinUpEdge(2)};

    const std::string outbase = DrCorrD18PlotBase(c0, tight) + "applied_dr_correction/";
    if (outbase.rfind(kDataArea, 0) != 0) throw std::runtime_error("output not under the data area: " + outbase);
    gSystem->mkdir(outbase.c_str(), kTRUE);
    {
        std::ofstream pf(outbase + "provenance.txt");
        for (const auto& l : prov) pf << l << "\n";
    }

    const int nctr = ev.n_classes;
    const int ncol = (int)std::ceil(std::sqrt((double)nctr)), nrow = (int)std::ceil((double)nctr / ncol);
    const int nx = 400;
    const double pnorm = ROOT::Math::normal_cdf_c(2.5);
    for (int step : {3, 4}) {
        const std::string outdir = outbase + (step == 3 ? "step3_cross_term/" : "step4_single_leg/");
        gSystem->mkdir(outdir.c_str(), kTRUE);
        const std::string qtex = step == 3 ? c0.eps_dr_text : std::string("#varepsilon_{#DeltaR}^{single}");
        const std::string q3 = c0.eps_dr_text, q4 = "#varepsilon_{#DeltaR}^{single}";
        for (int ib = 1; ib <= npt; ++ib) for (int iz = 1; iz <= kDrCorrD20NEtaCells; ++iz) {
            const double ptlo = ax->GetBinLowEdge(ib), pthi = ax->GetBinUpEdge(ib), ptc = std::sqrt(ptlo * pthi);
            const double etac = 0.5 * (eta_lo[iz - 1] + eta_hi[iz - 1]);
            const double qline = hq->GetBinContent(ib);
            const double head = 0.155;
            TCanvas cv("cv", "", 560 * ncol, (int)(560 * nrow / (1.0 - head)));
            std::vector<TObject*> keep;
            cv.cd();
            {
                TLatex h; h.SetNDC(); h.SetTextFont(42); h.SetTextSize(0.0215);
                h.DrawLatex(0.01, 0.975, Form("Pythia8 + HIJING overlay, Pb+Pb #sqrt{s_{NN}} = 5.36 TeV (2024 conditions), Tight muons,  applied %s,"
                                              "  %.1f < p_{T}^{pair} < %.1f GeV,  %.3g < |#eta^{pair}| < %.3g", qtex.c_str(), ptlo, pthi,
                                              eta_lo[iz - 1], eta_hi[iz - 1]));
                h.SetTextSize(0.019);
                h.DrawLatex(0.01, 0.951, Form("#varepsilon_{trig}^{pair} = min[1, %s(#DeltaR)(#varepsilon_{1} + #varepsilon_{2}) #minus #varepsilon_{1}#varepsilon_{2}%s(#DeltaR)],"
                                              "   #varepsilon_{#DeltaR} = f(#DeltaR) for #DeltaR < %g, f(%g) above;   a centrality unit is used only if its cross-term AND single-leg fits are accepted",
                                              q4.c_str(), q3.c_str(), kXhi, kXhi));
                // definitions as in the per-unit fit plots (plot_pbpb_dr_fits_d18.cxx def_line)
                h.DrawLatex(0.01, 0.927, Form("%s #equiv P(both muons mu4-matched | #DeltaR) / (#varepsilon_{1}#varepsilon_{2}),   %s #equiv P(leg fires mu4 | leg of a pair at #DeltaR) / #varepsilon_{i},"
                                              "   #varepsilon_{i} = #varepsilon^{mu4}(p_{T}^{i}, q^{i}#eta^{i})", q3.c_str(), q4.c_str()));
                h.DrawLatex(0.01, 0.903, (DrCorrEnhFormEqText(form) + ";   #DeltaR < #DeltaR_{1} (first point): min[f(#DeltaR), f(#DeltaR_{1})]").c_str());
                auto* lg = new TLegend(0.01, 0.851, 0.99, 0.893); keep.push_back(lg);
                lg->SetNColumns(3); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(42); lg->SetTextSize(0.0175);
                for (int s = 0; s < 2; ++s) {
                    auto* m = new TGraphErrors(); m->SetMarkerStyle(s ? 21 : 20); m->SetMarkerColor(kCol[s]); m->SetLineColor(kCol[s]); keep.push_back(m);
                    auto* l = new TGraph(); l->SetLineColor(kCol[s]); l->SetLineWidth(3); keep.push_back(l);
                    lg->AddEntry(m, s ? "MC, same sign" : "MC, opposite sign", "pe");
                    lg->AddEntry(l, s ? "applied, same sign" : "applied, opposite sign", "l");
                }
                auto* om = new TGraphErrors(); om->SetMarkerStyle(24); om->SetMarkerColor(kGray + 2); om->SetLineColor(kGray + 2); keep.push_back(om);
                lg->AddEntry(om, "open: fit not applied", "p");
                auto* oq = new TLine(); oq->SetLineStyle(2); oq->SetLineWidth(2); oq->SetLineColor(kGray + 2); keep.push_back(oq);
                lg->AddEntry(oq, Form("data signal region: P(#DeltaR > %.2f) = %.1f%%", qline, 100. * pnorm), "l");
                lg->Draw();
            }
            auto* grid = new TPad("grid", "", 0., 0., 1., 1. - head); keep.push_back(grid);
            grid->Draw();
            grid->Divide(ncol, nrow, 0.002, 0.002);

            // one y range for the whole PNG (centrality dependence readable across panels)
            struct Panel { TGraph* curve[2]; TGraphErrors* pf[2]; TGraphErrors* px[2]; std::vector<std::string> lines[2]; };
            std::vector<Panel> P(nctr);
            double ylo = 1e9, yhi = -1e9;
            const DrCorrD20CellRule& rule = DrCorrD20Rule(ib, iz);
            const bool ss_cell = PbPbPairTrigEffCrossxEvaluator::OSCellCorrected(ib, iz);
            const bool ss_applied = ss_cell && ev.ss.Applied(ib, iz);
            const int ss_unit = DrCorrD18IntegratedUnit(kYear);
            // the unit the D20 rule assigns to class c was rejected: which of its two fits failed (joint S3/S4 rejection)
            auto own_rej = [&](int c) {
                const int u = DrCorrD20CtrUnit(ib, iz, c, kYear);
                const bool a3 = ev.s3.at(u)->cells.at(ib - 1).at(iz - 1).fit != nullptr;
                const bool a4 = ev.s4.at(u)->cells.at(ib - 1).at(iz - 1).fit != nullptr;
                return UnitText(u) + " rejected (" + WhichRejected(a3, a4) + ")";
            };
            for (int c = 0; c < nctr; ++c) {
                Panel& pn = P[c];
                const auto& src = ev.src.at(c)[ib - 1][iz - 1];
                for (int s = 0; s < 2; ++s) {
                    auto* cu = new TGraph(); keep.push_back(cu);
                    for (int k = 0; k <= nx; ++k) {
                        const double x = kXlo + (kXhi - kXlo) * k / nx;
                        const double v = s == 0 ? ev.EvalOS(step, c, x, ptc, etac) : ev.EvalSS(step, x, ptc, etac);
                        cu->SetPoint(k, x, v); ylo = std::min(ylo, v); yhi = std::max(yhi, v);
                    }
                    cu->SetLineColor(kCol[s]); cu->SetLineWidth(3);
                    pn.curve[s] = cu;
                    pn.pf[s] = new TGraphErrors(); pn.px[s] = new TGraphErrors(); keep.push_back(pn.pf[s]); keep.push_back(pn.px[s]);
                    // points of the unit the rule assigns (OS) / the 0-80 % SS unit
                    const int u = s == 0 ? (rule.units.empty() ? -1 : DrCorrD20CtrUnit(ib, iz, c, kYear)) : ss_unit;
                    const bool filled = s == 0 ? (src.kind == PbPbPairTrigEffCrossxEvaluator::kOwn) : ss_applied;
                    if (u >= 0)
                        if (auto* g = Points(s ? "ss" : "os", u, step, form, ib, iz))
                            for (int i = 0; i < g->GetN(); ++i) {
                                const double x = g->GetX()[i], y = g->GetY()[i], e = g->GetEY()[i];
                                if (x < kXlo || x > kXhi) continue;
                                TGraphErrors* o = filled ? pn.pf[s] : pn.px[s];
                                const int n = o->GetN(); o->SetPoint(n, x, y); o->SetPointError(n, 0., e);
                                if (e < 0.3) { ylo = std::min(ylo, y - e); yhi = std::max(yhi, y + e); }
                            }
                    pn.pf[s]->SetMarkerStyle(s ? 21 : 20); pn.px[s]->SetMarkerStyle(s ? 25 : 24);
                    for (auto* o : {pn.pf[s], pn.px[s]}) { o->SetMarkerColor(kCol[s]); o->SetLineColor(kCol[s]); o->SetMarkerSize(1.0); }

                    // annotation
                    auto& L = pn.lines[s];
                    L.push_back(s ? "same sign" : "opposite sign");
                    const std::string sg = s ? "ss" : "os";
                    if (s == 0) {
                        using E = PbPbPairTrigEffCrossxEvaluator;
                        switch (src.kind) {
                            case E::kOwn:
                                L.push_back("fit of " + UnitText(src.units[0]));
                                for (auto& l : FitLines(sg, src.units[0], step, form, ib, iz)) L.push_back(l);
                                break;
                            case E::kNeighbour:
                                L.push_back(own_rej(c)); L.push_back("#rightarrow fit of " + UnitText(src.units[0]));
                                for (auto& l : FitLines(sg, src.units[0], step, form, ib, iz)) L.push_back(l);
                                break;
                            case E::kMean:
                                L.push_back(own_rej(c));
                                L.push_back("#rightarrow mean of the " + UnitText(src.units[0]) + " and " + UnitText(src.units[1]) + " fits");
                                break;
                            default:
                                L.push_back(rule.units.empty() || !E::OSCellCorrected(ib, iz) ? std::string("no #DeltaR correction")
                                                                                             : own_rej(c));
                                L.push_back(L.back() == "no #DeltaR correction" ? "#varepsilon_{#DeltaR} = 1" : "no backup: #varepsilon_{#DeltaR} = 1");
                        }
                    } else {
                        if (ss_applied) {
                            L.push_back("fit of " + UnitText(ss_unit));
                            for (auto& l : FitLines(sg, ss_unit, step, form, ib, iz)) L.push_back(l);
                        } else {
                            const auto& a = ev.ss.accepted34.at(ib - 1).at(iz - 1);
                            L.push_back(ss_cell ? UnitText(ss_unit) + " rejected (" + WhichRejected(a.first, a.second) + ")"
                                                : std::string("no #DeltaR correction"));
                            L.push_back("#varepsilon_{#DeltaR} = 1");
                        }
                    }
                }
            }
            ylo = std::max(0.0, std::min(ylo, 0.95)); yhi = std::max(yhi, 1.05);
            const double pad = 0.06 * (yhi - ylo);
            for (int c = 0; c < nctr; ++c) {
                Panel& pn = P[c];
                const DrCorrCtrBin cb = GetDrCorrCtrBin(c, kYear);
                grid->cd(c + 1);
                auto* txt = new TPad(Form("x%d", c), "", 0, 0.73, 1, 1); keep.push_back(txt);
                auto* frm = new TPad(Form("f%d", c), "", 0, 0, 1, 0.73); keep.push_back(frm);
                frm->SetLeftMargin(0.15); frm->SetRightMargin(0.04); frm->SetTopMargin(0.04); frm->SetBottomMargin(0.17);
                txt->Draw(); frm->Draw();
                txt->cd();
                {
                    TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.15);
                    t.DrawLatex(0.15, 0.82, Form("centrality %d-%d%%", cb.lo, cb.hi));
                    t.SetTextSize(0.105);
                    for (int s = 0; s < 2; ++s) {
                        t.SetTextColor(kCol[s]);
                        const double x0 = s ? 0.575 : 0.15;
                        for (size_t k = 0; k < pn.lines[s].size(); ++k) t.DrawLatex(x0, 0.62 - 0.15 * k, pn.lines[s][k].c_str());
                    }
                }
                frm->cd();
                TH1* fr = frm->DrawFrame(kXlo, ylo - pad, kXhi, yhi + pad);
                fr->GetXaxis()->SetTitle("#DeltaR(#mu_{1}, #mu_{2})");
                fr->GetYaxis()->SetTitle(qtex.c_str());
                fr->GetXaxis()->SetTitleSize(0.065); fr->GetXaxis()->SetLabelSize(0.060); fr->GetXaxis()->SetTitleOffset(1.05);
                fr->GetYaxis()->SetTitleSize(0.065); fr->GetYaxis()->SetLabelSize(0.060); fr->GetYaxis()->SetTitleOffset(1.10);
                TLine one; one.SetLineStyle(3); one.SetLineColor(kGray + 1); one.DrawLine(kXlo, 1., kXhi, 1.);
                for (int s = 0; s < 2; ++s) {
                    if (pn.px[s]->GetN()) pn.px[s]->Draw("P SAME");
                    if (pn.pf[s]->GetN()) pn.pf[s]->Draw("P SAME");
                }
                // same sign drawn thinner on top so a coincident opposite-sign curve stays visible
                pn.curve[0]->Draw("L SAME");
                pn.curve[1]->SetLineWidth(2); pn.curve[1]->Draw("L SAME");
                TLine ql; ql.SetLineStyle(2); ql.SetLineWidth(2); ql.SetLineColor(kGray + 2);
                if (qline > 0.) ql.DrawLine(qline, ylo - pad, qline, yhi + pad);
            }
            const std::string png = outdir + Form("dr_fit_applied_pair_pt_%.2f_%.2f_%s.png", ptlo, pthi, iz == 1 ? "barrel" : "endcap");
            cv.SaveAs(png.c_str());
            std::cout << "  wrote " << png << "\n";
        }
    }
    g_files.clear();
    if (n_mismatch) std::cout << "** " << n_mismatch << " crossx output(s) filled with other fits / procedure than plotted (see provenance.txt)\n";
}
