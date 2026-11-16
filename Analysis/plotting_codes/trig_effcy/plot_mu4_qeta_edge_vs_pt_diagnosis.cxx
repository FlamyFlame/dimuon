// DIAGNOSIS plot (exempt from /review-plot): pp24 single-muon mu4 efficiency vs q*eta at the FILLED
// q*eta granularity, in 4 log pT bins over the would-be plateau 8-60 GeV, data T&P and MC.
// Question (docs/tracking/mu4_fine_q_eta_no_dr_scale.md, F2): do the low-efficiency edges move in
// q*eta with pT (stiffer muons bend less between the IP and the trigger chambers)?
// Inputs are the num/den 2D hists the fitters read (SingleMuEffcyPtTurnOnFitter, FitMCSinglesEffcy):
// same estimator (BayesDivide), no new selection.
#include <cmath>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include <TCanvas.h>
#include <TBox.h>
#include <TF1.h>
#include <TFile.h>
#include <TH2D.h>
#include <TGraphAsymmErrors.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TStyle.h>
#include <TSystem.h>

#include "../../MuonObjectsParamsAndHelpers/ParamsSet.h"
#include "../../Utilities/Mu4FineQEta.h"

namespace QEtaDiag {

const std::string kOut = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/pp_trigger_efficiency/mu4/diagnosis_q_eta_edge_vs_pt/";
const std::string kData = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/pp_2024/histograms_real_pairs_pp_2024_single_mu4_coarse_q_eta_bin_qeta_fid.root";
const std::string kMC = "/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_full_sample/mc_trig_eff/hists/mc_trig_eff_hists_pp24_full.root";
// D24 (user 2026-11-09): the full-range maps use UNIFORM 0.02 q*eta bins everywhere (nominal axis: 0.01 / 0.02 / 0.1);
// separate opt-in refills of the same selections (qeta002_study/fill_pp24_tp_qeta002.C; FillMCTrigEffHists Step 1 with MCTRIGEFF_SINGLES_QETA002=1).
const std::string kData002 = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/pp_2024/trig_eff_qeta002_study/tp_pp24_single_mu4_qeta002.root";
const std::string kMC002 = "/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_full_sample/mc_trig_eff/hists/mc_trig_eff_hists_pp24_full_singles_qeta002.root";
// The analysis high-pT grouping (Mu4FineQEta::kPtStrideHigh over ParamsSet::pT_bins_60), with its two
// highest bins merged for readability (user 2026-11-08).
const int kStride = Mu4FineQEta::kPtStrideHigh;
const Color_t kCol[4] = {kBlue + 1, kGreen + 2, kOrange + 7, kRed + 1};
const Style_t kMk[4] = {20, 21, 22, 23};

std::vector<double> PtEdges()
{
    static const ParamsSet pms{};
    const auto& h = pms.pT_bins_60;
    if ((h.size() - 1) % kStride) throw std::runtime_error("stride does not divide pT_bins_60");
    std::vector<double> e;
    for (size_t i = 0; i < h.size(); i += kStride) e.push_back(h[i]);
    if (e.size() < 4) throw std::runtime_error("PtEdges: need >= 3 bins to merge the top two");
    e.erase(e.end() - 2);                                    // merge the two highest bins
    return e;
}

// q*eta projection of a (q*eta, pT) hist over [lo, hi) in pT, on the filled q*eta axis.
TH1D* ProjQEta(const TH2* h, double lo, double hi, const std::string& name)
{
    auto* o = h->ProjectionX(name.c_str(), 1, 0);
    o->Reset(); o->SetDirectory(nullptr);
    for (int k = 1; k <= h->GetNbinsY(); ++k) {
        if (h->GetYaxis()->GetBinWidth(k) < 1e-9) continue;          // duplicated 8 GeV edge
        const double c = h->GetYaxis()->GetBinCenter(k);
        if (c < lo || c >= hi) continue;
        for (int i = 1; i <= h->GetNbinsX(); ++i) {
            o->SetBinContent(i, o->GetBinContent(i) + h->GetBinContent(i, k));
            o->SetBinError(i, std::hypot(o->GetBinError(i), h->GetBinError(i, k)));
        }
    }
    return o;
}

TGraphAsymmErrors* Eff(const TH1D* n, const TH1D* d)
{
    auto* g = new TGraphAsymmErrors();
    // only filled bins (gap windows are empty by the fiducial cut)
    std::unique_ptr<TH1D> nn((TH1D*)n->Clone()), dd((TH1D*)d->Clone());
    for (int i = 1; i <= dd->GetNbinsX(); ++i) if (dd->GetBinContent(i) <= 0) { nn->SetBinContent(i, 0); dd->SetBinContent(i, 0); }
    g->BayesDivide(nn.get(), dd.get());
    return g;
}

void Frame(double xlo, double xhi, double ylo, double yhi, const char* ytit, bool xlab)
{
    auto* f = gPad->DrawFrame(xlo, ylo, xhi, yhi);
    f->GetYaxis()->SetTitle(ytit);
    f->GetXaxis()->SetTitle(xlab ? "q#upoint#eta" : "");
    f->GetXaxis()->SetTitleSize(0.06); f->GetXaxis()->SetLabelSize(0.05);
    f->GetYaxis()->SetTitleSize(0.06); f->GetYaxis()->SetLabelSize(0.05);
    f->GetYaxis()->SetTitleOffset(1.0);
    // gap windows: no muons by the fiducial cut
    for (const auto& w : ParamsSet::single_mu_fiducial_gap_cuts) {
        if (w.second <= xlo || w.first >= xhi) continue;
        auto* b = new TBox(std::max<double>(w.first, xlo), ylo, std::min<double>(w.second, xhi), yhi);
        b->SetFillColor(kGray); b->SetFillStyle(3354); b->Draw();
    }
}

void BinEdges(double xlo, double xhi, double ylo, double yhi)
{
    for (const auto& r : Mu4FineQEta::Ranges())
        for (double x : {(double)r.first, (double)r.second})
            if (x > xlo + 1e-6 && x < xhi - 1e-6) {
                auto* l = new TLine(x, ylo, x, yhi); l->SetLineStyle(3); l->SetLineColor(kGray + 2); l->Draw();
            }
}

// One canvas: rows = efficiency series (+ probe distribution), cols = full range + the two
// barrel-endcap transitions (0.02 filled bins there).
void Draw(const std::string& tag, const std::string& head,
          const std::vector<std::pair<std::string, std::vector<TGraphAsymmErrors*>>>& rows,
          const std::vector<TH1D*>& dist)
{
    const std::vector<std::pair<double,double>> cols = {{-2.4, 2.2}, {-1.45, -0.55}, {0.55, 1.45}};
    const int nr = (int)rows.size() + 1, nc = (int)cols.size();
    TCanvas c(("c_" + tag).c_str(), "", 900 * nc, 520 * nr + 120);
    const double top = 1.0 - 120.0 / (520 * nr + 120);
    TLegend* leg = nullptr;
    for (int ir = 0; ir < nr; ++ir)
        for (int ic = 0; ic < nc; ++ic) {
            c.cd();
            const double y2 = top - ir * top / nr, y1 = y2 - top / nr;
            auto* p = new TPad(Form("p_%s_%d_%d", tag.c_str(), ir, ic), "", (double)ic / nc, y1, (double)(ic + 1) / nc, y2);
            p->SetLeftMargin(0.12); p->SetRightMargin(0.03); p->SetBottomMargin(0.15); p->SetTopMargin(0.04);
            p->Draw(); p->cd();
            const auto [xlo, xhi] = cols[ic];
            const bool is_dist = (ir == nr - 1);
            double ylo = is_dist ? 0. : 0.0, yhi = 1.1;
            if (is_dist) {
                yhi = 0.;
                for (auto* h : dist) for (int i = 1; i <= h->GetNbinsX(); ++i)
                    if (h->GetBinCenter(i) > xlo && h->GetBinCenter(i) < xhi) yhi = std::max(yhi, h->GetBinContent(i));
                yhi *= 1.15;
            }
            Frame(xlo, xhi, ylo, yhi, is_dist ? "probes, unit area / bin width" : rows[ir].first.c_str(), true);
            if (ic > 0) BinEdges(xlo, xhi, ylo, yhi);
            if (!is_dist) { auto* l = new TLine(xlo, 1, xhi, 1); l->SetLineStyle(2); l->Draw(); }
            for (int k = 0; k + 1 < (int)PtEdges().size(); ++k) {
                if (is_dist) {
                    dist[k]->SetLineColor(kCol[k]); dist[k]->SetLineWidth(2);
                    dist[k]->Draw("hist same");
                } else {
                    auto* g = rows[ir].second[k];
                    g->SetMarkerColor(kCol[k]); g->SetLineColor(kCol[k]); g->SetMarkerStyle(kMk[k]);
                    g->SetMarkerSize(ic ? 1.0 : 0.6);
                    g->Draw("PZ same");
                }
            }
            if (!leg && !is_dist) leg = new TLegend(0, 0, 1, 1);
        }
    c.cd();
    TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.30 * (1 - top)); t.DrawLatex(0.01, top + 0.35 * (1 - top), head.c_str());
    auto* lg = new TLegend(0.40, top + 0.05 * (1 - top), 0.995, 0.995);
    lg->SetNColumns(4); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(42); lg->SetTextSize(0.30 * (1 - top));
    const auto e = PtEdges();
    for (int k = 0; k + 1 < (int)PtEdges().size(); ++k) lg->AddEntry(rows[0].second[k], Form("p_{T} %.1f-%.1f GeV", e[k], e[k + 1]), "PE");
    lg->Draw();
    gSystem->mkdir(kOut.c_str(), kTRUE);
    c.SaveAs((kOut + tag + ".png").c_str());
}

TH1D* Density(const TH1D* h)
{
    auto* o = (TH1D*)h->Clone(); o->SetDirectory(nullptr);
    o->Scale(1.0 / o->Integral(), "width");
    return o;
}


// ------------------------------------------------------------------------------------------------
// Quantify the shift per FEATURE: the position x0 of (i) the rising edge on the high-|q*eta| side
// of the barrel-endcap transition dip (erf step) and (ii) the mid-barrel dip (Gaussian), per pT
// group on the plateau (pT >= 6 GeV). A structure fixed in the detector, reached by a muon that
// bends by kappa/pT in q*eta on the way, gives x0(pT) = X - kappa/pT: a line in 1/pT.
struct Feature { const char* name; double lo, hi, x0; bool edge; };

std::vector<double> PtGroupsPlateau(const ParamsSet& pms)
{
    std::vector<double> pe;
    size_t i6 = 0;
    while (std::fabs(pms.pT_bins_8[i6] - 6.0) > 1e-6) ++i6;
    for (size_t i = i6; i < pms.pT_bins_8.size(); i += 3) pe.push_back(pms.pT_bins_8[i]);
    if (std::fabs(pe.back() - 8.0) > 1e-6) throw std::runtime_error("PtGroupsPlateau: 6-8 GeV grouping");
    for (size_t i = 4; i < pms.pT_bins_60.size(); i += 4) pe.push_back(pms.pT_bins_60[i]);
    return pe;
}

void ShiftStudy(TFile* fd, TFile* fm)
{
    static const ParamsSet pms{};
    const std::vector<double> pe = PtGroupsPlateau(pms);
    const std::vector<Feature> feats = {
        {"barrel-endcap transition, rising edge", -1.05, -0.88, -0.96, true},
        {"barrel-endcap transition, rising edge",  0.95,  1.14,  1.02, true},
        {"mid-barrel dip", -0.86, -0.66, -0.76, false},
        {"mid-barrel dip",  0.62,  0.84,  0.73, false}};
    const char* chg[2] = {"muplus", "muminus"};
    const char* sgn[2] = {"sign1", "sign2"};
    const char* tex[2] = {"#mu^{+}", "#mu^{-}"};
    const Color_t col[4] = {kBlue + 1, kAzure + 7, kRed + 1, kOrange + 7};
    const Style_t mk[4] = {20, 24, 21, 25};

    TCanvas c("c_shift", "", 2000, 1600);
    c.Divide(2, 2);
    FILE* ft = fopen((kOut + "feature_position_vs_inv_pt.txt").c_str(), "w");
    for (size_t ifeat = 0; ifeat < feats.size(); ++ifeat) {
        const Feature& F = feats[ifeat];
        c.cd(ifeat + 1);
        gPad->SetLeftMargin(0.14); gPad->SetBottomMargin(0.12); gPad->SetTopMargin(0.10);
        auto* fr = gPad->DrawFrame(0.0, F.x0 - 0.07, 0.18, F.x0 + 0.07);
        fr->GetXaxis()->SetTitle("1 / #LTp_{T}#GT [GeV^{-1}]");
        fr->GetYaxis()->SetTitle(F.edge ? "edge position x_{0} (q#upoint#eta)" : "dip centre x_{0} (q#upoint#eta)");
        fr->GetYaxis()->SetTitleOffset(1.5);
        auto* lg = new TLegend(0.16, 0.13, 0.98, 0.36);
        lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(42); lg->SetTextSize(0.030);
        int iser = 0;
        for (int is = 0; is < 2; ++is)
            for (int ic = 0; ic < 2; ++ic, ++iser) {
                TH2* hn = dynamic_cast<TH2*>(is ? fd->Get(Form("h_pt2nd_vs_q_eta2nd_%s_2mu4_sepr", sgn[ic])) : fm->Get(Form("h_mc_pt_vs_q_eta_num_%s", chg[ic])));
                TH2* hd = dynamic_cast<TH2*>(is ? fd->Get(Form("h_pt2nd_vs_q_eta2nd_%s_mu4_sepr", sgn[ic])) : fm->Get(Form("h_mc_pt_vs_q_eta_denom_%s", chg[ic])));
                if (!hn || !hd) throw std::runtime_error("ShiftStudy: missing hist");
                auto* g = new TGraphErrors();
                for (int k = 0; k + 1 < (int)pe.size(); ++k) {
                    std::unique_ptr<TH1D> n(ProjQEta(hn, pe[k], pe[k + 1], "sn")), d(ProjQEta(hd, pe[k], pe[k + 1], "sd"));
                    std::unique_ptr<TGraphAsymmErrors> ge(Eff(n.get(), d.get()));
                    // symmetric errors for a chi2 fit
                    TGraphErrors gf;
                    for (int i = 0; i < ge->GetN(); ++i) {
                        const double x = ge->GetX()[i];
                        if (x < F.lo || x > F.hi) continue;
                        const int j = gf.GetN();
                        gf.SetPoint(j, x, ge->GetY()[i]);
                        gf.SetPointError(j, 0, std::max(0.5 * (ge->GetErrorYlow(i) + ge->GetErrorYhigh(i)), 1e-3));
                    }
                    if (gf.GetN() < 6) continue;
                    TF1 f("f", F.edge ? "[0] + [1]*0.5*(1 + TMath::Erf((x-[2])/(sqrt(2)*[3])))"
                                      : "[0] - [1]*exp(-0.5*((x-[2])/[3])^2)", F.lo, F.hi);
                    f.SetParameters(0.6, 0.35, F.x0, 0.015);
                    if (!F.edge) f.SetParameters(0.95, 0.2, F.x0, 0.03);
                    f.SetParLimits(1, 0.02, 1.0);
                    f.SetParLimits(2, F.lo + 0.01, F.hi - 0.01);
                    f.SetParLimits(3, 0.003, 0.08);
                    const int st = gf.Fit(&f, "QRN");
                    const double ex0 = f.GetParError(2) * std::sqrt(std::max(1.0, f.GetChisquare() / std::max(1, f.GetNDF())));
                    // mean pT of the group (denominator-weighted over the window)
                    double sw = 0, swx = 0;
                    for (int j = 1; j <= hd->GetNbinsY(); ++j) {
                        if (hd->GetYaxis()->GetBinWidth(j) < 1e-9) continue;
                        const double y = hd->GetYaxis()->GetBinCenter(j);
                        if (y < pe[k] || y >= pe[k + 1]) continue;
                        const double w = hd->Integral(hd->GetXaxis()->FindBin(F.lo), hd->GetXaxis()->FindBin(F.hi), j, j);
                        sw += w; swx += w * y;
                    }
                    fprintf(ft, "%-6s %-7s %-40s [%5.2f,%5.2f] pT %5.2f-%5.2f <pT> %5.2f  x0 %+.4f +- %.4f  width %.4f  depth %.3f  chi2/ndf %.1f/%d  status %d\n",
                            is ? "data" : "MC", chg[ic], F.name, F.lo, F.hi, pe[k], pe[k + 1], swx / sw, f.GetParameter(2), ex0,
                            f.GetParameter(3), f.GetParameter(1), f.GetChisquare(), f.GetNDF(), st);
                    if (st != 0 || ex0 > 0.03) continue;
                    const int m = g->GetN();
                    g->SetPoint(m, sw / swx, f.GetParameter(2)); g->SetPointError(m, 0, ex0);
                }
                g->SetMarkerStyle(mk[iser]); g->SetMarkerColor(col[iser]); g->SetLineColor(col[iser]); g->SetMarkerSize(1.4);
                auto* fl = new TF1(Form("fl_%zu_%d", ifeat, iser), "[0] - [1]*x", 0.0, 0.18);
                fl->SetLineColor(col[iser]); fl->SetLineStyle(is ? 2 : 1); fl->SetLineWidth(2);
                g->Fit(fl, "QR0");
                g->Draw("PZ same"); fl->Draw("same");
                lg->AddEntry(g, Form("%s %s:  x_{0} = %.3f - #kappa/p_{T},  #kappa = %.2f #pm %.2f GeV,  #chi^{2}/ndf = %.1f/%d",
                                     is ? "data" : "MC", tex[ic], fl->GetParameter(0), fl->GetParameter(1), fl->GetParError(1),
                                     fl->GetChisquare(), fl->GetNDF()), "PE");
                fprintf(ft, "FIT %s %s %s [%.2f,%.2f]: X = %.4f, kappa = %.4f +- %.4f GeV, chi2/ndf = %.1f/%d\n", is ? "data" : "MC", chg[ic],
                        F.name, F.lo, F.hi, fl->GetParameter(0), fl->GetParameter(1), fl->GetParError(1), fl->GetChisquare(), fl->GetNDF());
            }
        lg->Draw();
        TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.036);
        t.DrawLatex(0.14, 0.93, Form("%s, fit in %.2f < q#upoint#eta < %.2f, p_{T} > %.0f GeV", F.name, F.lo, F.hi, pe.front()));
    }
    fclose(ft);
    c.SaveAs((kOut + "feature_position_vs_inv_pt.png").c_str());
    std::vector<double> pmap;   // map pT axis: 4.5 -> 8 every 3rd edge, then the plateau groups
    {
        size_t i45 = 0;
        while (std::fabs(pms.pT_bins_8[i45] - 4.5) > 1e-6) ++i45;
        for (size_t i = i45; i < pms.pT_bins_8.size(); i += 3) pmap.push_back(pms.pT_bins_8[i]);
        for (size_t i = 4; i < pms.pT_bins_60.size(); i += 4) pmap.push_back(pms.pT_bins_60[i]);
    }
    const std::vector<std::pair<double,double>> win = {{-1.05, -0.45}, {0.5, 1.22}};
    const std::vector<double>& pe2 = pmap;
    // eps(mu4) map in (q*eta, pT), MC and data T&P: the slanted structures ARE the shift. Same q*eta
    // (filled) and pT (pe2) binning for both samples; data cells with fewer than kMinProbes probes are
    // left empty (0/1 noise of a handful of probes, mostly at high pT).
    const double kMinProbes = 10;
    for (int is = 0; is < 2; ++is)   // 0 = MC, 1 = data
    for (int ic = 0; ic < 2; ++ic) {
        // map = num/den summed over the filled pT bins of each pe2 group, in the q*eta bins of the given hists
        auto BuildMap = [&](TFile* fdat, TFile* fmc, const char* nm, double& zmin_out) -> TH2D* {
            TH2* hn = dynamic_cast<TH2*>(is ? fdat->Get(Form("h_pt2nd_vs_q_eta2nd_%s_2mu4_sepr", sgn[ic])) : fmc->Get(Form("h_mc_pt_vs_q_eta_num_%s", chg[ic])));
            TH2* hd = dynamic_cast<TH2*>(is ? fdat->Get(Form("h_pt2nd_vs_q_eta2nd_%s_mu4_sepr", sgn[ic]))  : fmc->Get(Form("h_mc_pt_vs_q_eta_denom_%s", chg[ic])));
            if (!hn || !hd) throw std::runtime_error("map: missing hist");
            std::vector<double> xe;
            for (int i = 1; i <= hn->GetNbinsX() + 1; ++i) xe.push_back(hn->GetXaxis()->GetBinLowEdge(i));
            auto* mm = new TH2D(Form("%s_%d_%d", nm, is, ic), "", (int)xe.size() - 1, xe.data(), (int)pe2.size() - 1, pe2.data());
            zmin_out = 1.0;
            for (int i = 1; i <= mm->GetNbinsX(); ++i)
                for (int k = 0; k + 1 < (int)pe2.size(); ++k) {
                    double sn = 0, sd = 0;
                    for (int j = 1; j <= hn->GetNbinsY(); ++j) {
                        if (hn->GetYaxis()->GetBinWidth(j) < 1e-9) continue;
                        const double y = hn->GetYaxis()->GetBinCenter(j);
                        if (y < pe2[k] || y >= pe2[k + 1]) continue;
                        sn += hn->GetBinContent(i, j); sd += hd->GetBinContent(i, j);
                    }
                    if (sd <= 0 || (is == 1 && sd < kMinProbes)) continue;
                    mm->SetBinContent(i, k + 1, sn / sd);
                    zmin_out = std::min(zmin_out, sn / sd);
                }
            return mm;
        };
        double zmin_w = 1.0, zmin = 1.0;
        std::unique_ptr<TFile> fd2(TFile::Open(kData002.c_str())), fm2(TFile::Open(kMC002.c_str()));
        if (!fd2 || fd2->IsZombie() || !fm2 || fm2->IsZombie()) throw std::runtime_error("cannot open the 0.02 q*eta inputs (D24)");
        TH2D* m = BuildMap(fd, fm, "m_win", zmin_w);     // nominal axis -> two-window maps
        TH2D* mf = BuildMap(fd2.get(), fm2.get(), "m_full", zmin);   // uniform 0.02 -> full-range map
        zmin_w = std::min(0.5, std::floor(10 * zmin_w) / 10);
        // ONE wide panel over the full q*eta axis (user 2026-11-08), uniform 0.02 bins (user 2026-11-09)
        TCanvas cm(Form("c_map_%d_%d", is, ic), "", 4800, 1000);
        // one colour range per sample, from its own lowest cell (floored to 0.1, at most 0.5)
        zmin = std::min(0.5, std::floor(10 * zmin) / 10);
        gPad->SetLogy(); gPad->SetLeftMargin(0.045); gPad->SetRightMargin(0.085); gPad->SetBottomMargin(0.12); gPad->SetTopMargin(0.09);
        mf->SetMinimum(zmin - 1e-6); mf->SetMaximum(1.0);
        mf->GetXaxis()->SetTitle("q#upoint#eta"); mf->GetYaxis()->SetTitle("p_{T} [GeV]");
        mf->GetZaxis()->SetTitle(is ? "#varepsilon_{data}(mu4)" : "#varepsilon_{MC}(mu4)");
        mf->GetXaxis()->SetNdivisions(524);
        for (TAxis* ax : {mf->GetXaxis(), mf->GetYaxis(), mf->GetZaxis()}) { ax->SetLabelSize(0.045); ax->SetTitleSize(0.05); }
        mf->GetXaxis()->SetTitleOffset(1.0); mf->GetYaxis()->SetTitleOffset(0.4); mf->GetZaxis()->SetTitleOffset(0.32);
        mf->GetYaxis()->SetMoreLogLabels(); mf->GetYaxis()->SetNoExponent();
        mf->Draw("colz");
        m->SetMinimum(zmin_w - 1e-6); m->SetMaximum(1.0);
        // 0.1 analysis q*eta bin edges, for reading the maps against the per-bin turn-ons
        for (const auto& r : Mu4FineQEta::Ranges()) {
            auto* l = new TLine(r.first, pe2.front(), r.first, pe2.back());
            l->SetLineStyle(3); l->SetLineWidth(2); l->SetLineColor(kGray + 2); l->Draw();
        }
        TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.055);
        t.DrawLatex(0.045, 0.935, is ? Form("pp 2024 data, P(2mu4 | mu4, #DeltaR > 0.8), Tight, %s", tex[ic])
                                     : Form("Pythia8 pp (2024 cond.), Tight, reco-binned, %s", tex[ic]));
        cm.SaveAs(Form("%seff_map_q_eta_vs_pt_%s_%s_full_q_eta.png", kOut.c_str(), is ? "data_pp24" : "mc_pp24_full", chg[ic]));

        // the same map zoomed into the two barrel-endcap transition windows (user 2026-11-08: kept next
        // to the full-range view); same bins and colour range as the long panel
        TCanvas c2(Form("c_map2_%d_%d", is, ic), "", 2000, 800);
        c2.Divide(2, 1);
        for (int iw = 0; iw < 2; ++iw) {
            c2.cd(iw + 1);
            gPad->SetLogy(); gPad->SetRightMargin(0.17); gPad->SetLeftMargin(0.11); gPad->SetBottomMargin(0.12);
            auto* mw = (TH2D*)m->Clone(Form("mw_%d_%d_%d", is, ic, iw));
            mw->GetListOfFunctions()->Clear();   // drop the long canvas's palette geometry; rebuilt for this pad
            mw->GetXaxis()->SetRangeUser(win[iw].first, win[iw].second);
            mw->GetXaxis()->SetNdivisions(510);
            for (TAxis* ax : {mw->GetXaxis(), mw->GetYaxis(), mw->GetZaxis()}) { ax->SetLabelSize(0.04); ax->SetTitleSize(0.045); }
            mw->GetXaxis()->SetTitleOffset(1.1); mw->GetYaxis()->SetTitleOffset(1.1); mw->GetZaxis()->SetTitleOffset(1.2);
            mw->Draw("colz");
            for (const auto& r : Mu4FineQEta::Ranges())
                if (r.first > win[iw].first && r.first < win[iw].second) {
                    auto* l = new TLine(r.first, pe2.front(), r.first, pe2.back());
                    l->SetLineStyle(3); l->SetLineWidth(2); l->SetLineColor(kGray + 2); l->Draw();
                }
            TLatex tw; tw.SetNDC(); tw.SetTextFont(42); tw.SetTextSize(0.04);
            tw.DrawLatex(0.11, 0.93, is ? Form("pp 2024 data, P(2mu4 | mu4, #DeltaR > 0.8), Tight, %s", tex[ic])
                                        : Form("Pythia8 pp (2024 cond.), Tight, reco-binned, %s", tex[ic]));
        }
        c2.SaveAs(Form("%seff_map_q_eta_vs_pt_%s_%s.png", kOut.c_str(), is ? "data_pp24" : "mc_pp24_full", chg[ic]));
    }
}

}  // namespace QEtaDiag

void plot_mu4_qeta_edge_vs_pt_diagnosis()
{
    using namespace QEtaDiag;
    if (kOut.rfind("/usatlas/u/yuhanguo/usatlasdata/", 0) != 0) throw std::runtime_error("output not in data area");
    gStyle->SetOptStat(0);
    const auto e = PtEdges();
    std::unique_ptr<TFile> fd(TFile::Open(kData.c_str())), fm(TFile::Open(kMC.c_str()));
    if (!fd || !fm) throw std::runtime_error("cannot open inputs");
    const char* chg[2] = {"muplus", "muminus"};
    const char* sgn[2] = {"sign1", "sign2"};
    const char* tex[2] = {"#mu^{+}", "#mu^{-}"};
    for (int ic = 0; ic < 2; ++ic) {
        auto get = [](TFile* f, const std::string& n) {
            auto* h = dynamic_cast<TH2*>(f->Get(n.c_str()));
            if (!h) throw std::runtime_error("missing " + n);
            return h;
        };
        // DATA: tag-and-probe, num = 2mu4 fired with the probe, den = mu4 tag (fitter convention)
        TH2* dn = get(fd.get(), std::string("h_pt2nd_vs_q_eta2nd_") + sgn[ic] + "_2mu4_sepr");
        TH2* dd = get(fd.get(), std::string("h_pt2nd_vs_q_eta2nd_") + sgn[ic] + "_mu4_sepr");
        TH2* mn = get(fm.get(), std::string("h_mc_pt_vs_q_eta_num_") + chg[ic]);
        TH2* ml = get(fm.get(), std::string("h_mc_pt_vs_q_eta_numl1_") + chg[ic]);
        TH2* md = get(fm.get(), std::string("h_mc_pt_vs_q_eta_denom_") + chg[ic]);
        std::vector<TGraphAsymmErrors*> gd, gm, gl;
        std::vector<TH1D*> hdd, hmd;
        for (int k = 0; k + 1 < (int)PtEdges().size(); ++k) {
            auto s = [&](const char* w) { return Form("%s_%s_%d", w, chg[ic], k); };
            std::unique_ptr<TH1D> a(ProjQEta(dn, e[k], e[k + 1], s("dn"))), b(ProjQEta(dd, e[k], e[k + 1], s("dd")));
            std::unique_ptr<TH1D> x(ProjQEta(mn, e[k], e[k + 1], s("mn"))), y(ProjQEta(ml, e[k], e[k + 1], s("ml"))),
                                  z(ProjQEta(md, e[k], e[k + 1], s("md")));
            gd.push_back(Eff(a.get(), b.get())); gm.push_back(Eff(x.get(), z.get())); gl.push_back(Eff(y.get(), z.get()));
            hdd.push_back(Density(b.get())); hmd.push_back(Density(z.get()));
            printf("%s pT %.1f-%.1f: data probes %.0f, MC den sumw %.4g (entries %.0f)\n", chg[ic], e[k], e[k + 1],
                   b->Integral(), z->Integral(), z->GetEntries());
        }
        Draw(std::string("data_pp24_") + chg[ic],
             std::string("pp 2024 data, P(2mu4 | mu4, #DeltaR > 0.8), Tight, ") + tex[ic],
             {{"#varepsilon(mu4)", gd}}, hdd);
        Draw(std::string("mc_pp24_full_") + chg[ic],
             std::string("Pythia8 pp (2024 cond.), Tight, reco-binned, ") + tex[ic],
             {{"#varepsilon(mu4)", gm}, {"#varepsilon(L1 MU3V)", gl}}, hmd);
    }
    ShiftStudy(fd.get(), fm.get());
}
