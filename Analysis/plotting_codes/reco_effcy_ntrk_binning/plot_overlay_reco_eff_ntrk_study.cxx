// =================================================================================================
// plot_overlay_reco_eff_ntrk_study.cxx -- steps 1-3 of docs/tracking/pbpb_reco_eff_ntrk_binning.md (DIAGNOSIS plots, DD2).
// Input: fill_overlay_reco_eff_ntrk_study.C output (N_trk 10-track bins x 3D cell, w and w^2; D18 weight tag).
//   step 1  ntrk_distribution_tight_reco_pairs.png : N_trk^{HI Tight} of Pythia-truth-matched Tight reco pairs in the reco signal
//           fiducial (R leg): weighted normalized distribution + Kish N_eff per 50-track bin
//   step 2  truth_binned/eff_vs_ntrk_in_pair_pt_bins.png, truth_binned/eff_vs_ntrk_in_pair_eta_bins.png  (eps = N[T&R]/N[T], truth)
//           reco_binned/eff_vs_ntrk_in_pair_pt_bins.png,  reco_binned/eff_vs_ntrk_in_pair_eta_bins.png   (eps = N[R]/N[T], D11)
//           x axis = exploratory N_trk bins (equal unweighted T population, `nexpl` bins, 10-track granularity) -- NOT a proposal
//   step 3  Census(edges): per N_trk bin, Kish N_eff of every reco-binned 3D (pT_fine, eta^pair, m) cell (T truth cell and R reco
//           cell) and inclusive eps; also for the current occupancy-centrality classes (edges from OverlayEvGeo occ map).
// Vertical dashed lines on the step-1/2 plots = N_trk edges of the current occupancy-centrality classes 5/10/20/30/50/80 %.
// Red = the ADOPTED 10 N_trk classes (PbPbRecoEffNtrkBins.h): step 1 overlays the class-averaged density (red histogram) and draws
// the class edges in the N_eff pad; the step-2 "_ntrk_edges" alternatives draw the class edges (red) instead of the occupancy edges.
// =================================================================================================
#include <algorithm>
#include <cmath>
#include <fstream>
#include <functional>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <TCanvas.h>
#include <TFile.h>
#include <TGraphAsymmErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLine.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TVectorD.h>

#include "../../MuonObjectsParamsAndHelpers/PbPbRecoEffNtrkBins.h"

namespace NS {
const char* kIn = "/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_hijing_overlay_full_sample/reco_eff/ntrk_binning_study/reco_eff_ntrk_study_hists.root";
const char* kOut = "/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_hijing_overlay_full_sample/plots/reco_eff_pair_ntrk_binning_study/";
const char* kSample = "Pythia8+HIJING, Pb+Pb 2024 conditions, Tight";

struct In {
    TH2D *Tm, *Rm, *Td, *TRd; TH1D *nR, *nRu;
    std::vector<double> ptf, ptc, eta, mv, dr, occ;
    std::string tag;
};
std::vector<double> Vec(TFile& f, const char* n)
{
    auto* v = dynamic_cast<TVectorD*>(f.Get(n));
    if (!v) throw std::runtime_error(std::string("missing ") + n);
    return std::vector<double>(v->GetMatrixArray(), v->GetMatrixArray() + v->GetNrows());
}
In Load(TFile& f)
{
    In in;
    auto g2 = [&](const char* n) { auto* h = dynamic_cast<TH2D*>(f.Get(n)); if (!h) throw std::runtime_error(std::string("missing ") + n); return h; };
    in.Tm = g2("h2_T_minv"); in.Rm = g2("h2_R_minv"); in.Td = g2("h2_T_dr"); in.TRd = g2("h2_TR_dr");
    in.nR = dynamic_cast<TH1D*>(f.Get("h_ntrk_R")); in.nRu = dynamic_cast<TH1D*>(f.Get("h_ntrk_R_unw"));
    if (!in.nR || !in.nRu) throw std::runtime_error("missing h_ntrk_R");
    in.ptf = Vec(f, "pt_fine_edges"); in.ptc = Vec(f, "pt_coarse_edges"); in.eta = Vec(f, "eta_edges"); in.mv = Vec(f, "minv_edges");
    in.dr = Vec(f, "dr_edges"); in.occ = Vec(f, "occ_ntrk_edges");
    auto* t = dynamic_cast<TNamed*>(f.Get("overlay_event_geometry_weight"));
    in.tag = t ? t->GetTitle() : "";
    if (in.tag != "frozen20261125_sumkde_full") throw std::runtime_error("unexpected weight tag " + in.tag);
    return in;
}
// N_trk edge (lower, inclusive) of occupancy centrality c % : OccupancyCentrality(n) < c  <=>  n >= occ[c-1]
double OccEdge(const In& in, int c) { return in.occ.at(c - 1); }

struct SW { double w = 0, w2 = 0; double Neff() const { return w2 > 0 ? w * w / w2 : 0; } };
// sum over x bins [x_lo, x_hi) in N_trk and cells with sel(cell) true
std::vector<SW> CellSums(const TH2D* h, double x_lo, double x_hi)
{
    std::vector<SW> v(h->GetNbinsY());
    const int bx0 = h->GetXaxis()->FindFixBin(x_lo + 1e-6), bx1 = std::min(h->GetXaxis()->FindFixBin(x_hi - 1e-6), h->GetNbinsX());
    for (int by = 1; by <= h->GetNbinsY(); ++by)
        for (int bx = bx0; bx <= bx1; ++bx) { v[by - 1].w += h->GetBinContent(bx, by); v[by - 1].w2 += std::pow(h->GetBinError(bx, by), 2); }
    return v;
}
SW Sum(const std::vector<SW>& v, const std::function<bool(int)>& sel)
{
    SW s;
    for (size_t c = 0; c < v.size(); ++c) if (sel((int)c)) { s.w += v[c].w; s.w2 += v[c].w2; }
    return s;
}
SW Sum(const TH2D* h, double x_lo, double x_hi, const std::function<bool(int)>& sel) { return Sum(CellSums(h, x_lo, x_hi), sel); }
// eps = P/D with P-population sigma approx (binomial-like; exact for P subset of D, approximate for the reco-binned D11 ratio)
void Eff(const SW& P, const SW& D, double& e, double& de)
{
    e = D.w > 0 ? P.w / D.w : 0;
    const double v = P.w2 * (1 - e) * (1 - e) + std::max(D.w2 - P.w2, 0.0) * e * e;
    de = D.w > 0 ? std::sqrt(std::max(v, 0.0)) / D.w : 0;
}
// x edges: equal unweighted population of the T (truth, minv cells) leg, 10-track granularity
std::vector<double> ExploratoryEdges(const In& in, int nb)
{
    TH1D* px = in.Tm->ProjectionX("px_tmp");   // weighted; need unweighted -> use effective counts per x bin
    std::vector<double> c(px->GetNbinsX() + 1, 0.0);
    for (int bx = 1; bx <= px->GetNbinsX(); ++bx) {
        SW s = Sum(in.Tm, px->GetXaxis()->GetBinLowEdge(bx), px->GetXaxis()->GetBinUpEdge(bx), [](int) { return true; });
        c[bx] = c[bx - 1] + s.Neff();
    }
    std::vector<double> e{0.0};
    for (int k = 1; k < nb; ++k) {
        const double target = c.back() * k / nb;
        int bx = 1; while (bx < (int)c.size() - 1 && c[bx] < target) ++bx;
        const double edge = px->GetXaxis()->GetBinUpEdge(bx);
        if (edge > e.back()) e.push_back(edge);
    }
    int last = px->GetNbinsX(); while (last > 1 && c[last - 1] == c.back()) --last;
    e.push_back(px->GetXaxis()->GetBinUpEdge(last));
    delete px;
    return e;
}
void Header(double x, double y, const std::string& s, double size = 0.045, int align = 11)
{
    TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(size); t.SetTextAlign(align); t.DrawLatex(x, y, s.c_str());
}
void OccLines(const In& in, double ylo, double yhi, bool labels = true)
{
    for (int c : {5, 10, 20, 30, 50, 80}) {
        const double x = OccEdge(in, c);
        TLine l(x, ylo, x, yhi); l.SetLineStyle(2); l.SetLineColor(kGray + 1); l.DrawClone();
        if (!labels) continue;
        TLatex t; t.SetTextFont(42); t.SetTextSize(0.035); t.SetTextColor(kGray + 2); t.SetTextAlign(21);
        t.DrawLatex(x, yhi, Form("%d%%", c));
    }
}

// interior edges of the adopted N_trk classes (0 and the open upper edge are not drawn)
void NtrkLines(double ylo, double yhi)
{
    for (int k = 1; k < PbPbRecoEffNtrk::NBins(); ++k) {
        const double x = PbPbRecoEffNtrk::Lo(k);
        TLine l(x, ylo, x, yhi); l.SetLineColor(kRed + 1); l.SetLineWidth(2); l.DrawClone();
    }
}

// ---------- step 1 ----------
void PlotNtrkDistribution(const In& in, const std::string& out)
{
    TCanvas c("c1", "", 900, 900);
    TPad p1("p1", "", 0, 0.38, 1, 1), p2("p2", "", 0, 0, 1, 0.38);
    p1.SetBottomMargin(0.02); p1.SetTopMargin(0.12); p2.SetTopMargin(0.03); p2.SetBottomMargin(0.25);
    for (TPad* p : {&p1, &p2}) { p->SetLeftMargin(0.13); p->SetRightMargin(0.04); p->Draw(); }
    const int rb = 50;
    TH1D* h = (TH1D*)in.nR->Clone("h_dist"); h->Rebin(rb);
    h->Scale(1.0 / h->Integral(), "width");
    double xmax = 0; for (int b = h->GetNbinsX(); b >= 1; --b) if (h->GetBinContent(b) > 0) { xmax = h->GetXaxis()->GetBinUpEdge(b); break; }
    p1.cd();
    h->GetXaxis()->SetRangeUser(0, xmax); h->GetXaxis()->SetLabelSize(0);
    h->SetYTitle("1/N dN/dN_{trk}^{HI Tight}"); h->GetYaxis()->SetTitleSize(0.05); h->GetYaxis()->SetLabelSize(0.045);
    h->SetMarkerStyle(20); h->SetMarkerSize(0.8); h->SetLineColor(kBlack);
    h->SetMaximum(1.25 * h->GetBinContent(h->GetMaximumBin())); h->SetMinimum(0); h->Draw("E");
    OccLines(in, 0, 1.12 * h->GetBinContent(h->GetMaximumBin()));
    // same distribution averaged over the adopted N_trk classes (last, open class closed at the MC support xmax)
    std::vector<double> ce;
    for (int k = 0; k < PbPbRecoEffNtrk::NBins(); ++k) ce.push_back(PbPbRecoEffNtrk::Lo(k));
    if (xmax <= ce.back()) throw std::runtime_error("MC N_trk support ends below the last N_trk class edge");
    ce.push_back(xmax);
    TH1D* hc = new TH1D("h_dist_ntrk_classes", "", (int)ce.size() - 1, ce.data());
    for (int b = 1; b <= in.nR->GetNbinsX(); ++b) {
        const double x = in.nR->GetXaxis()->GetBinCenter(b);
        if (x >= xmax) continue;
        const int k = hc->FindFixBin(x);
        hc->SetBinContent(k, hc->GetBinContent(k) + in.nR->GetBinContent(b));
        hc->SetBinError(k, std::hypot(hc->GetBinError(k), in.nR->GetBinError(b)));
    }
    hc->Scale(1.0 / hc->Integral(), "width");
    hc->SetLineColor(kRed + 1); hc->SetLineWidth(2); hc->Draw("HIST same");
    h->Draw("E same");
    Header(0.13, 0.93, std::string(kSample) + ", truth-matched reco pairs in the signal fiducial", 0.035);
    Header(0.96, 0.81, "event-geometry weighted (N_{trk} weight: data FCal 0-80%)", 0.035, 31);
    Header(0.96, 0.76, "dashed: occupancy-centrality edges", 0.035, 31);
    {   TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.035); t.SetTextAlign(31); t.SetTextColor(kRed + 1);
        t.DrawLatex(0.96, 0.71, "red: averaged over the 10 N_{trk}^{HI Tight} classes"); }
    // Kish N_eff per 50-track bin from the (N_trk x cell) R map (w, w^2)
    p2.cd();
    TH1D* hn = new TH1D("h_neff", "", (int)std::ceil(xmax / rb), 0, std::ceil(xmax / rb) * rb);
    for (int b = 1; b <= hn->GetNbinsX(); ++b)
        hn->SetBinContent(b, Sum(in.Rm, hn->GetXaxis()->GetBinLowEdge(b), hn->GetXaxis()->GetBinUpEdge(b), [](int c) { return c >= 0; }).Neff());
    hn->SetXTitle("N_{trk}^{HI Tight}"); hn->SetYTitle("Kish N_{eff} / 50 trk");
    for (TAxis* a : {hn->GetXaxis(), hn->GetYaxis()}) { a->SetTitleSize(0.085); a->SetLabelSize(0.075); }
    hn->GetYaxis()->SetTitleOffset(0.7); hn->GetXaxis()->SetTitleOffset(1.2); hn->GetYaxis()->SetNdivisions(505);
    hn->SetFillColor(kAzure - 9); hn->SetLineColor(kAzure + 2); hn->SetMinimum(0); hn->SetMaximum(1.2 * hn->GetMaximum()); hn->Draw("HIST");
    NtrkLines(0, hn->GetMaximum());
    c.SaveAs(out.c_str());
}

// ---------- step 2 ----------
// mode "truth": cells (ipt_coarse, ieta, idr) of h2_T_dr / h2_TR_dr ; mode "reco": (ipt_fine, ieta, im) of h2_T_minv / h2_R_minv
// ntrk_lines = true: draw the adopted N_trk class edges (red) instead of the occupancy-centrality edges (gray dashed)
// coarse_pt = true (reco mode, pT panels): panels = canonical pair_pt_coarse_bins (pt_coarse_edges); the fine reco-binned pT cells
//   (pair_pt_reco_effcy_bins, nested 2:1 / 1:1 inside the coarse bins) are summed per coarse bin (same histogram, projected)
void PlotEffPanels(const In& in, const std::string& mode, const std::string& axis, const std::vector<double>& xe, const std::string& out,
                   bool ntrk_lines = false, bool coarse_pt = false)
{
    const bool truth = mode == "truth";
    const std::vector<double>& pt = (truth || coarse_pt) ? in.ptc : in.ptf;
    // cell pT index (fine for reco mode) -> panel pT index
    std::vector<int> pt_map((truth ? in.ptc : in.ptf).size() - 1);
    for (size_t i = 0; i < pt_map.size(); ++i) pt_map[i] = (int)i;
    if (!truth && coarse_pt) {
        for (size_t i = 0; i < pt_map.size(); ++i) {
            const double lo = in.ptf[i], hi = in.ptf[i + 1];
            int j = -1;
            for (size_t c = 0; c + 1 < in.ptc.size(); ++c)
                if (lo >= in.ptc[c] * (1 - 1e-9) && hi <= in.ptc[c + 1] * (1 + 1e-9)) j = (int)c;
            if (j < 0) throw std::runtime_error(Form("fine pT bin [%g,%g) not nested in a coarse bin", lo, hi));
            pt_map[i] = j;
        }
    }
    const int neta = in.eta.size() - 1, nz = truth ? (int)in.dr.size() - 1 : (int)in.mv.size() - 1, npt = pt.size() - 1;
    if (coarse_pt && (truth || axis != "pt")) throw std::runtime_error("coarse_pt is for reco-binned pT panels only");
    const TH2D* D = truth ? in.Td : in.Tm;
    const TH2D* P = truth ? in.TRd : in.Rm;
    const bool by_pt = axis == "pt";
    const int npan = by_pt ? npt : neta;
    const int ncol = (int)std::ceil(std::sqrt((double)npan)), nrow = (int)std::ceil((double)npan / ncol);
    TCanvas c("c2", "", 420 * ncol, 360 * nrow + 60);
    TPad top("top", "", 0, 1 - 60.0 / (360 * nrow + 60), 1, 1); top.Draw();
    TPad body("body", "", 0, 0, 1, 1 - 60.0 / (360 * nrow + 60)); body.Draw();
    top.cd();
    Header(0.01, 0.55, std::string(kSample) + ", " + (truth ? "truth-binned #varepsilon = N[T#wedgeR]/N[T] (truth p_{T}, #eta^{pair}, #DeltaR)"
                                                           : "reco-binned #varepsilon = N[R]/N[T] (reco vs truth p_{T}, #eta^{pair}, m)"), 0.28);
    if (ntrk_lines) {
        std::string s = "event-geometry weighted (N_{trk} weight: data FCal 0-80%); red lines: N_{trk}^{HI Tight} class edges";
        for (int k = 1; k < PbPbRecoEffNtrk::NBins(); ++k) s += Form(" %d", PbPbRecoEffNtrk::Lo(k));
        Header(0.01, 0.12, s, 0.28);
    } else {
        std::string occ = "event-geometry weighted (N_{trk} weight: data FCal 0-80%); dashed lines: occupancy-centrality edges";
        for (int c : {80, 50, 30, 20, 10, 5}) occ += Form(" %d%% (%.0f)", c, OccEdge(in, c));
        Header(0.01, 0.12, occ, 0.28);
    }
    body.cd(); body.Divide(ncol, nrow, 0.002, 0.002);
    std::vector<TGraphAsymmErrors*> keep;
    for (int ip = 0; ip < npan; ++ip) {
        body.cd(ip + 1); gPad->SetLeftMargin(0.15); gPad->SetBottomMargin(0.14); gPad->SetTopMargin(0.10); gPad->SetRightMargin(0.03);
        auto sel = [&](int cell) {
            if (cell < 0) return false;
            const int ipt = cell / (neta * nz), ieta = (cell / nz) % neta;
            return by_pt ? pt_map.at(ipt) == ip : ieta == ip;
        };
        auto* g = new TGraphAsymmErrors(); keep.push_back(g);
        double ymin = 1, ymax = 0;
        for (size_t k = 0; k + 1 < xe.size(); ++k) {
            const SW d = Sum(D, xe[k], xe[k + 1], sel), p = Sum(P, xe[k], xe[k + 1], sel);
            if (d.Neff() < 10) continue;
            double e, de; Eff(p, d, e, de);
            // x = weighted mean N_trk of the denominator population in the bin
            double sx = 0, s = 0;
            for (int bx = D->GetXaxis()->FindFixBin(xe[k] + 1e-6); bx <= D->GetXaxis()->FindFixBin(xe[k + 1] - 1e-6); ++bx) {
                const double w = Sum(D, D->GetXaxis()->GetBinLowEdge(bx), D->GetXaxis()->GetBinUpEdge(bx), sel).w;
                sx += w * D->GetXaxis()->GetBinCenter(bx); s += w;
            }
            const double xm = s > 0 ? sx / s : 0.5 * (xe[k] + xe[k + 1]);
            const int n = g->GetN(); g->SetPoint(n, xm, e); g->SetPointError(n, xm - xe[k], xe[k + 1] - xm, de, de);
            ymin = std::min(ymin, e - de); ymax = std::max(ymax, e + de);
        }
        const double pad = 0.15 * std::max(ymax - ymin, 0.05);
        TH1F* fr = gPad->DrawFrame(0, std::max(0.0, ymin - pad), xe.back(), std::min(1.2, ymax + 2 * pad));
        fr->SetXTitle("N_{trk}^{HI Tight}"); fr->SetYTitle("#varepsilon_{reco}^{pair}");
        for (TAxis* a : {fr->GetXaxis(), fr->GetYaxis()}) { a->SetTitleSize(0.055); a->SetLabelSize(0.05); }
        fr->GetYaxis()->SetTitleOffset(1.3); fr->GetXaxis()->SetNdivisions(505);
        if (ntrk_lines) NtrkLines(fr->GetMinimum(), fr->GetMaximum());
        else OccLines(in, fr->GetMinimum(), fr->GetMaximum(), false);
        g->SetMarkerStyle(20); g->SetMarkerSize(0.7); g->Draw("P same");
        const std::vector<double>& ax = by_pt ? pt : in.eta;
        Header(0.18, 0.915, by_pt ? Form("%.4g < p_{T}^{pair} < %.4g GeV", ax[ip], ax[ip + 1])
                                 : Form("%.4g < #eta^{pair} < %.4g", ax[ip], ax[ip + 1]), 0.055);
    }
    c.SaveAs(out.c_str());
    for (auto* g : keep) delete g;
}

// ---------- step 3 census ----------
void Census(const In& in, const std::vector<double>& xe, const std::string& name, std::ostream& os)
{
    const int neta = in.eta.size() - 1, nm = in.mv.size() - 1, npt = in.ptf.size() - 1, ncell = npt * neta * nm;
    const int nptc = in.ptc.size() - 1, ndr = in.dr.size() - 1, ncd = nptc * neta * ndr;
    os << "=== " << name << " : edges";
    for (double e : xe) os << " " << e;
    os << "\n  bin            Neff(T)  eps_incl    deps   | reco cells (" << ncell << "): min Neff(T) / min Neff(R) / #T<100 / #R<100 / #R<30"
       << " | truth (pT_c,eta,dR) cells (" << ncd << "): #T<100 #T<30 | min Neff(T) per pT_fine bin\n";
    for (size_t k = 0; k + 1 < xe.size(); ++k) {
        const SW dT = Sum(in.Tm, xe[k], xe[k + 1], [](int c) { return c >= 0; }), dR = Sum(in.Rm, xe[k], xe[k + 1], [](int c) { return c >= 0; });
        double e, de; Eff(dR, dT, e, de);
        double minT = 1e30, minR = 1e30; int nT100 = 0, nR100 = 0, nR30 = 0;
        std::vector<double> nts; double wlow = 0, wall = 0;   // T weight in reco cells with Neff(T) < 100 (fraction of the yield)
        std::vector<double> minTpt(npt, 1e30);
        const std::vector<SW> vT = CellSums(in.Tm, xe[k], xe[k + 1]), vR = CellSums(in.Rm, xe[k], xe[k + 1]), vD = CellSums(in.Td, xe[k], xe[k + 1]);
        for (int c = 0; c < ncell; ++c) {
            const double nt = vT[c].Neff();
            const double nr = vR[c].Neff();
            minT = std::min(minT, nt); minR = std::min(minR, nr);
            nT100 += nt < 100; nR100 += nr < 100; nR30 += nr < 30;
            nts.push_back(nt); wall += vT[c].w; if (nt < 100) wlow += vT[c].w;
            const int ipt = c / (neta * nm); minTpt[ipt] = std::min(minTpt[ipt], nt);
        }
        int nd100 = 0, nd30 = 0;
        for (int c = 0; c < ncd; ++c) { const double nt = vD[c].Neff(); nd100 += nt < 100; nd30 += nt < 30; }
        std::sort(nts.begin(), nts.end());
        os << Form("  [%6.0f,%6.0f) %9.0f  %.4f  %.4f   | %7.1f / %7.1f / %3d / %3d / %3d | med %6.0f  wfrac(T<100) %.3f | %3d %3d |",
                   xe[k], xe[k + 1], dT.Neff(), e, de, minT, minR, nT100, nR100, nR30, nts[nts.size() / 2], wall > 0 ? wlow / wall : 0, nd100, nd30);
        for (double v : minTpt) os << Form(" %.0f", v);
        os << "\n";
    }
}
} // namespace NS

// edges_csv: candidate N_trk edges "e0,e1,...,eN" for the census ("" = only the occupancy classes + exploratory bins)
// plot_edges_csv (optional): additionally draw the step-2 panels on these N_trk edges into <out>/<plot_subdir>/{truth,reco}_binned/
void plot_overlay_reco_eff_ntrk_study(int nexpl = 20, std::string edges_csv = "", bool plots = true, std::string plot_subdir = "")
{
    using namespace NS;
    gROOT->SetBatch(true); gStyle->SetOptStat(0); gStyle->SetOptTitle(0);
    TFile f(kIn, "READ");
    const In in = Load(f);
    const std::string od = kOut;
    for (const char* s : {"", "truth_binned", "reco_binned"}) gSystem->mkdir((od + s).c_str(), true);
    const std::vector<double> xe = ExploratoryEdges(in, nexpl);
    if (plots) {
        PlotNtrkDistribution(in, od + "ntrk_distribution_tight_reco_pairs.png");
        for (const char* m : {"truth", "reco"})
            for (const char* a : {"pt", "eta"}) {
                PlotEffPanels(in, m, a, xe, od + m + "_binned/eff_vs_ntrk_in_pair_" + a + "_bins.png");
                PlotEffPanels(in, m, a, xe, od + m + "_binned/eff_vs_ntrk_in_pair_" + a + "_bins_ntrk_edges.png", true);
            }
        // reco-binned pT panels on the canonical 8 coarse pair-pT bins (the truth-binned pT panels already are)
        PlotEffPanels(in, "reco", "pt", xe, od + "reco_binned/eff_vs_ntrk_in_pair_pt_coarse_bins.png", false, true);
        PlotEffPanels(in, "reco", "pt", xe, od + "reco_binned/eff_vs_ntrk_in_pair_pt_coarse_bins_ntrk_edges.png", true, true);
    }
    std::ofstream os(od + "census.txt", std::ios::app);
    std::ostringstream ss;
    const double xmax = 4000;
    std::vector<double> occ{0};
    for (int c : {80, 50, 30, 20, 10, 5}) occ.push_back(OccEdge(in, c));
    occ.push_back(xmax);
    Census(in, occ, "current occupancy-centrality classes (80-100, 50-80, 30-50, 20-30, 10-20, 5-10, 0-5 %)", ss);
    Census(in, xe, Form("exploratory %d bins", nexpl), ss);
    if (!edges_csv.empty()) {
        std::vector<double> ce; std::stringstream cs(edges_csv); std::string t;
        while (std::getline(cs, t, ',')) ce.push_back(std::stod(t));
        Census(in, ce, "candidate", ss);
        if (!plot_subdir.empty()) {
            const std::string pd = od + plot_subdir + "/";
            for (const char* m : {"truth", "reco"}) {
                gSystem->mkdir((pd + m + "_binned").c_str(), true);
                for (const char* a : {"pt", "eta"}) PlotEffPanels(in, m, a, ce, pd + m + "_binned/eff_vs_ntrk_in_pair_" + a + "_bins.png");
            }
            PlotEffPanels(in, "reco", "pt", ce, pd + "reco_binned/eff_vs_ntrk_in_pair_pt_coarse_bins.png", false, true);
        }
    }
    std::cout << ss.str();
    os << ss.str();
}
