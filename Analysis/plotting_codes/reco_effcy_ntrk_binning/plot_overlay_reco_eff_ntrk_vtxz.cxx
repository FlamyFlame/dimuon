// =================================================================================================
// plot_overlay_reco_eff_ntrk_vtxz.cxx -- VERTEX-Z SPLIT of the N_trk^{HI Tight}-binned Pb+Pb pair reco efficiency (DIAGNOSIS plots;
// docs/tracking/pbpb_reco_eff_ntrk_binning.md, 2026-12-08 vertex-z split study).
// Input: fill_overlay_reco_eff_ntrk_study.C(out, split_vtxz = true): (N_trk 10-track bins x 3D cell) maps, all z and per generated
//        vertex-z point (_vz<i>, i = index into OverlayPbPb24VtxZmm()), weights tag frozen20261125_sumkde_full.
// Per N_trk class k of PbPbRecoEffNtrk::Edges() (the production binning) and per binning mode:
//   truth-binned  eps = N[T & R]/N[T] in truth (pT coarse, eta^pair, dR) cells, dR-integrated
//   reco-binned   eps = N[R]/N[T]     in reco (pT fine, eta^pair, m) cells (D11), m-integrated
// two PNGs, the five vertex-z points overlaid: eps vs pair pT in eta^pair subplots, eps vs eta^pair in pair-pT subplots.
// summary.txt: inclusive eps per z, and per class/mode the chi2 of the five z values around their weighted mean over all points.
// =================================================================================================
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include <TCanvas.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1F.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TMath.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TVectorD.h>

#include "../../MuonObjectsParamsAndHelpers/PbPbRecoEffNtrkBins.h"

namespace VZ {
const char* kIn  = "/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_hijing_overlay_full_sample/reco_eff/ntrk_binning_study/reco_eff_ntrk_vtxz_study_hists.root";
const char* kOut = "/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_hijing_overlay_full_sample/plots/reco_eff_pair_vtxz_split/";
const char* kSample = "Pythia8+HIJING, Pb+Pb 2024 conditions, Tight";
const int kCol[5] = {kBlue + 1, kAzure + 6, kBlack, kOrange + 1, kRed + 1};
const int kMk[5]  = {20, 21, 22, 23, 33};

std::vector<double> Vec(TFile& f, const char* n)
{
    auto* v = dynamic_cast<TVectorD*>(f.Get(n));
    if (!v) throw std::runtime_error(std::string("missing ") + n);
    return std::vector<double>(v->GetMatrixArray(), v->GetMatrixArray() + v->GetNrows());
}
TH2D* H(TFile& f, const std::string& n)
{
    auto* h = dynamic_cast<TH2D*>(f.Get(n.c_str()));
    if (!h) throw std::runtime_error("missing " + n);
    return h;
}
struct SW { double w = 0, w2 = 0; double Neff() const { return w2 > 0 ? w * w / w2 : 0; } };
// cell sums over N_trk in [lo, hi)
std::vector<SW> CellSums(const TH2D* h, double lo, double hi)
{
    std::vector<SW> v(h->GetNbinsY());
    const int b0 = h->GetXaxis()->FindFixBin(lo + 1e-6), b1 = std::min(h->GetXaxis()->FindFixBin(hi - 1e-6), h->GetNbinsX());
    for (int by = 1; by <= h->GetNbinsY(); ++by)
        for (int bx = b0; bx <= b1; ++bx) { v[by - 1].w += h->GetBinContent(bx, by); v[by - 1].w2 += std::pow(h->GetBinError(bx, by), 2); }
    return v;
}
// eps = P/D, binomial-like weighted error (exact for P subset of D; approximate for the reco-binned D11 ratio) -- as the N_trk study plotter
void Eff(const SW& P, const SW& D, double& e, double& de)
{
    e = D.w > 0 ? P.w / D.w : 0;
    const double v = P.w2 * (1 - e) * (1 - e) + std::max(D.w2 - P.w2, 0.0) * e * e;
    de = D.w > 0 ? std::sqrt(std::max(v, 0.0)) / D.w : 0;
}
struct Pt { double e, de; bool ok; };
// eps in a 2D (pT, eta) grid, third cell axis integrated; [ipt][ieta]
std::vector<std::vector<Pt>> Grid(const std::vector<SW>& P, const std::vector<SW>& D, int npt, int neta, int nz3)
{
    std::vector<std::vector<Pt>> g(npt, std::vector<Pt>(neta));
    for (int ip = 0; ip < npt; ++ip)
        for (int ie = 0; ie < neta; ++ie) {
            SW p, d;
            for (int i3 = 0; i3 < nz3; ++i3) {
                const int c = (ip * neta + ie) * nz3 + i3;
                p.w += P[c].w; p.w2 += P[c].w2; d.w += D[c].w; d.w2 += D[c].w2;
            }
            Pt& x = g[ip][ie];
            x.ok = d.Neff() >= 10;
            Eff(p, d, x.e, x.de);
        }
    return g;
}
void Text(double x, double y, const std::string& s, double size, int align = 11)
{
    TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(size); t.SetTextAlign(align); t.DrawLatex(x, y, s.c_str());
}

// by_eta_panels: panels = eta^pair bins, x = pair pT ; else panels = pair-pT bins, x = eta^pair
void Plot(const std::vector<std::vector<std::vector<Pt>>>& G, const std::vector<double>& vz, const std::vector<double>& pt,
          const std::vector<double>& eta, bool by_eta_panels, const std::string& title1, const std::string& title2, const std::string& out)
{
    const int npt = pt.size() - 1, neta = eta.size() - 1, nzv = vz.size();
    const int npan = by_eta_panels ? neta : npt;
    const int ncol = (int)std::ceil(std::sqrt((double)npan)), nrow = (int)std::ceil((double)npan / ncol);
    const int W = std::max(1100, 420 * ncol), Hb = 340 * nrow, Ht = 110;
    TCanvas c("c", "", W, Hb + Ht);
    TPad top("top", "", 0, (double)Hb / (Hb + Ht), 1, 1); top.Draw();
    TPad body("body", "", 0, 0, 1, (double)Hb / (Hb + Ht)); body.Draw();
    top.cd();
    Text(0.01, 0.70, title1, 0.20);
    Text(0.01, 0.40, title2, 0.20);
    Text(0.01, 0.10, "event-geometry weighted (vertex z: Pb+Pb 2024 data; N_{trk}^{HI Tight}: data FCal 0-80%)", 0.20);
    std::vector<TGraphErrors*> keep;
    TLegend leg(0.62, 0.05, 0.995, 0.95); leg.SetNColumns(3); leg.SetBorderSize(0); leg.SetFillStyle(0); leg.SetTextSize(0.19);
    body.cd(); body.Divide(ncol, nrow, 0.002, 0.002);
    for (int ip = 0; ip < npan; ++ip) {
        body.cd(ip + 1);
        gPad->SetLeftMargin(0.15); gPad->SetBottomMargin(0.15); gPad->SetTopMargin(0.10); gPad->SetRightMargin(0.03);
        if (by_eta_panels) gPad->SetLogx();
        const std::vector<double>& xa = by_eta_panels ? pt : eta;
        const int nx = xa.size() - 1;
        double ymin = 1, ymax = 0;
        std::vector<TGraphErrors*> gs;
        for (int iz = 0; iz < nzv; ++iz) {
            auto* g = new TGraphErrors(); keep.push_back(g); gs.push_back(g);
            for (int ix = 0; ix < nx; ++ix) {
                const Pt& p = by_eta_panels ? G[iz][ix][ip] : G[iz][ip][ix];
                if (!p.ok) continue;
                // small horizontal offset per z inside the bin (log-centre for pT), markers only -- bin edges are the panel's axis
                const double x = by_eta_panels ? std::sqrt(xa[ix] * xa[ix + 1]) * std::pow(xa[ix + 1] / xa[ix], 0.08 * (iz - 2))
                                               : 0.5 * (xa[ix] + xa[ix + 1]) + 0.08 * (iz - 2) * (xa[ix + 1] - xa[ix]);
                const int n = g->GetN(); g->SetPoint(n, x, p.e); g->SetPointError(n, 0, p.de);
                if (p.de < 0.15) { ymin = std::min(ymin, p.e - p.de); ymax = std::max(ymax, p.e + p.de); }
            }
            g->SetMarkerStyle(kMk[iz]); g->SetMarkerSize(0.8); g->SetMarkerColor(kCol[iz]); g->SetLineColor(kCol[iz]);
            if (ip == 0) leg.AddEntry(g, Form("z_{vtx} = %+.1f mm", vz[iz]), "pe");
        }
        if (ymax < ymin) { ymin = 0; ymax = 1; }
        const double pad = 0.12 * std::max(ymax - ymin, 0.05);
        TH1F* fr = gPad->DrawFrame(xa.front(), std::max(0.0, ymin - pad), xa.back(), std::min(1.05, ymax + 2 * pad));
        fr->SetXTitle(by_eta_panels ? "p_{T}^{pair} [GeV]" : "#eta^{pair}");
        fr->SetYTitle("#varepsilon_{reco}^{pair}");
        for (TAxis* a : {fr->GetXaxis(), fr->GetYaxis()}) { a->SetTitleSize(0.055); a->SetLabelSize(0.05); }
        fr->GetYaxis()->SetTitleOffset(1.3); fr->GetXaxis()->SetTitleOffset(1.15);
        if (by_eta_panels) fr->GetXaxis()->SetMoreLogLabels();
        for (auto* g : gs) if (g->GetN()) g->Draw("P same");
        const std::vector<double>& pa = by_eta_panels ? eta : pt;
        Text(0.18, 0.915, by_eta_panels ? Form("%.4g < #eta^{pair} < %.4g", pa[ip], pa[ip + 1])
                                        : Form("%.4g < p_{T}^{pair} < %.4g GeV", pa[ip], pa[ip + 1]), 0.055);
    }
    top.cd(); leg.Draw();
    c.SaveAs(out.c_str());
    for (auto* g : keep) delete g;
}
}  // namespace VZ

void plot_overlay_reco_eff_ntrk_vtxz()
{
    using namespace VZ;
    gROOT->SetBatch(true); gStyle->SetOptStat(0); gStyle->SetOptTitle(0);
    TFile f(kIn, "READ");
    auto* tag = dynamic_cast<TNamed*>(f.Get("overlay_event_geometry_weight"));
    if (!tag || std::string(tag->GetTitle()) != PbPbRecoEffNtrk::kWeightsTag) throw std::runtime_error("unexpected / missing weights tag");
    const std::vector<double> ptf = Vec(f, "pt_fine_edges"), ptc = Vec(f, "pt_coarse_edges"), eta = Vec(f, "eta_edges"),
                              mv = Vec(f, "minv_edges"), dr = Vec(f, "dr_edges"), vz = Vec(f, "vtxz_mm");
    const int nzv = vz.size(), neta = eta.size() - 1;
    gSystem->mkdir(kOut, true);
    std::ofstream os(std::string(kOut) + "summary.txt");
    os << "Vertex-z split of the N_trk-binned pair reco efficiency (Tight, weights " << tag->GetTitle() << ")\n"
       << "chi2: per (pT, eta^pair) point with Neff(T) >= 10 in all five z, chi2 of the 5 z values around their 1/sigma^2 mean, summed\n";
    for (const char* mode : {"reco", "truth"}) {
        const bool truth = std::string(mode) == "truth";
        const std::vector<double>& pt = truth ? ptc : ptf;
        const int npt = pt.size() - 1, n3 = truth ? (int)dr.size() - 1 : (int)mv.size() - 1;
        const std::string nD = truth ? "h2_T_dr" : "h2_T_minv", nP = truth ? "h2_TR_dr" : "h2_R_minv";
        std::vector<TH2D*> Dz, Pz;
        for (int i = 0; i < nzv; ++i) { Dz.push_back(H(f, nD + "_vz" + std::to_string(i))); Pz.push_back(H(f, nP + "_vz" + std::to_string(i))); }
        TH2D *Da = H(f, nD), *Pa = H(f, nP);
        os << "\n=== " << mode << "-binned (" << (truth ? "truth pT coarse x eta^pair, dR-integrated" : "reco pT fine x eta^pair, m-integrated") << ")\n"
           << "  N_trk class          eps(all z)        eps per z (" ;
        for (double z : vz) os << Form(" %+.1f", z);
        os << " mm)                                     chi2/ndf  p     max|eps_z/eps_all-1| (points with sigma_rel<5%)\n";
        for (int k = 0; k < PbPbRecoEffNtrk::NBins(); ++k) {
            const double lo = PbPbRecoEffNtrk::Lo(k), hi = std::min<double>(PbPbRecoEffNtrk::Hi(k), Da->GetXaxis()->GetXmax());
            std::vector<std::vector<std::vector<Pt>>> G;
            std::vector<SW> incP(nzv), incD(nzv);
            for (int i = 0; i < nzv; ++i) {
                const auto P = CellSums(Pz[i], lo, hi), D = CellSums(Dz[i], lo, hi);
                G.push_back(Grid(P, D, npt, neta, n3));
                for (size_t c = 0; c < P.size(); ++c) { incP[i].w += P[c].w; incP[i].w2 += P[c].w2; incD[i].w += D[c].w; incD[i].w2 += D[c].w2; }
            }
            const auto Pall = CellSums(Pa, lo, hi), Dall = CellSums(Da, lo, hi);
            const auto Gall = Grid(Pall, Dall, npt, neta, n3);
            SW ap, ad; for (size_t c = 0; c < Pall.size(); ++c) { ap.w += Pall[c].w; ap.w2 += Pall[c].w2; ad.w += Dall[c].w; ad.w2 += Dall[c].w2; }
            double ea, dea; Eff(ap, ad, ea, dea);
            os << Form("  %-22s %.4f+-%.4f  ", PbPbRecoEffNtrk::Text(k).c_str(), ea, dea);
            for (int i = 0; i < nzv; ++i) { double e, de; Eff(incP[i], incD[i], e, de); os << Form(" %.4f+-%.4f", e, de); }
            double chi2 = 0, maxdev = 0; int ndf = 0;
            for (int ip = 0; ip < npt; ++ip)
                for (int ie = 0; ie < neta; ++ie) {
                    bool all = true; double sw = 0, swe = 0;
                    for (int i = 0; i < nzv; ++i) { const Pt& p = G[i][ip][ie]; if (!p.ok || p.de <= 0) { all = false; break; } sw += 1 / (p.de * p.de); swe += p.e / (p.de * p.de); }
                    if (!all) continue;
                    const double m = swe / sw;
                    for (int i = 0; i < nzv; ++i) {
                        const Pt& p = G[i][ip][ie];
                        chi2 += std::pow((p.e - m) / p.de, 2);
                        if (Gall[ip][ie].ok && Gall[ip][ie].e > 0 && p.de / p.e < 0.05) maxdev = std::max(maxdev, std::fabs(p.e / Gall[ip][ie].e - 1));
                    }
                    ndf += nzv - 1;
                }
            os << Form("   %6.1f/%-4d %.3f   %.3f\n", chi2, ndf, ndf ? TMath::Prob(chi2, ndf) : 0., maxdev);

            const std::string dir = std::string(kOut) + "ntrk" + std::to_string(PbPbRecoEffNtrk::Lo(k)) + "_" + PbPbRecoEffNtrk::HiStr(k) + "/" + mode + "_binned/";
            gSystem->mkdir(dir.c_str(), true);
            const std::string t1 = std::string(kSample) + ", " + PbPbRecoEffNtrk::Text(k);
            const std::string t2 = truth ? "truth-binned #varepsilon = N[T#wedgeR]/N[T] (truth p_{T}^{pair}, #eta^{pair}; #DeltaR-integrated)"
                                         : "reco-binned #varepsilon = N[R]/N[T] (reco vs truth p_{T}^{pair}, #eta^{pair}; m-integrated)";
            Plot(G, vz, pt, eta, true, t1, t2, dir + "eff_vs_pair_pt_in_pair_eta_bins.png");
            Plot(G, vz, pt, eta, false, t1, t2, dir + "eff_vs_pair_eta_in_pair_pt_bins.png");
        }
    }
    os.close();
    std::cout << std::ifstream(std::string(kOut) + "summary.txt").rdbuf();
}
