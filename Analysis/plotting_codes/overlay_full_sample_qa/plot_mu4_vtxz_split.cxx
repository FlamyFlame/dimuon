// =================================================================================================
// plot_mu4_vtxz_split.cxx  -- DIAGNOSIS (exempt from /review-plot)
//
// Vertex-z dependence of the Pythia8+HIJING overlay FULL-sample MC HLT_mu4 single-muon efficiency (Pb+Pb 2024 conditions).
// Input: the nominal Step-1 filler run with the opt-in env MCTRIGEFF_VTXZ_SPLIT=1 (FillMCTrigEffHists.cxx, overlay, Tight, one run
// per occupancy-centrality class, OVERLAY_EVGEO_WEIGHT = OverlayEvGeo::kTrigTag), which books the nominal
//   h_mc_pt_vs_q_eta_{denom,num}_<chg>          (all generated z; identical selection / weight / centrality to the nominal Step 1)
// and the same maps per generated vertex-z config  ..._vtxz<i>  (i = ev_cfg_vtxz = index into OverlayPbPb24VtxZmm()).
// Estimator = the MC fitter's raw estimator Mu4FineQEta::MakeGraph(num, den, q*eta range, PtEdges(false)) (no fit). The nominal
// is per charge; here mu+ and mu- are summed in q*eta (charge-combined) before dividing.
// Panels = CommonEffcyConfig::q_eta_proj_ranges_coarse_incl_gap. Lower pad: eps_z / eps_(all z).
// Output (one PNG per class): /usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_hijing_overlay_full_sample/plots/mu4_vtxz_split/
//   mu4_raw_eff_vtxz_split_ctr<lo>_<hi>.png + summary.txt (inclusive eps per z for pT > kPtPlateau, per-z coherent offset, checks).
//
// Usage (from Analysis/plotting_codes/overlay_full_sample_qa/):
//   OVERLAY_EVGEO_WEIGHT=<OverlayEvGeo::kTrigTag> root -l -b -q 'plot_mu4_vtxz_split.cxx+'
// =================================================================================================
#include <algorithm>
#include <cmath>
#include <fstream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include <TCanvas.h>
#include <TFile.h>
#include <TGraphAsymmErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TNamed.h>
#include <TPad.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>

#include "../../Utilities/Mu4FineQEta.h"
#include "../../Utilities/proj_range_to_suffix.cxx"
#include "../../RDFBasedHistFilling/CommonEffcyConfig.h"
#include "../../MuonObjectsParamsAndHelpers/FullSimSampleType.h"
#include "../../MuonObjectsParamsAndHelpers/OverlayEventGeometryRDF.h"
#include "../trig_effcy/mc_based/dr_correction_sample_cfg.h"

namespace {

const std::string kOut = "/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_hijing_overlay_full_sample/plots/mu4_vtxz_split/";
constexpr double kPtPlateau = 6.0;   // inclusive eps: muon pT above this (a pT_bins_8 edge; checked)
const int kCol[5] = {kBlue + 1, kAzure + 7, kBlack, kOrange + 7, kRed + 1};
const int kMk[5]  = {20, 21, 33, 22, 23};

std::unique_ptr<TFile> Open(const std::string& p)
{
    std::unique_ptr<TFile> f(TFile::Open(p.c_str(), "READ"));
    if (!f || f->IsZombie()) throw std::runtime_error("cannot open " + p);
    return f;
}
TH2D* Get2(TFile* f, const std::string& n)
{
    auto* h = dynamic_cast<TH2D*>(f->Get(n.c_str()));
    if (!h) throw std::runtime_error(std::string(f->GetName()) + ": missing " + n);
    return h;
}
// mu+ + mu- (charge-combined in q*eta), owned clone
std::unique_ptr<TH2D> SumChg(TFile* f, const std::string& nd, const std::string& zsuf)
{
    std::unique_ptr<TH2D> h((TH2D*)Get2(f, "h_mc_pt_vs_q_eta_" + nd + "_muplus" + zsuf)->Clone());
    h->SetDirectory(nullptr);
    h->Add(Get2(f, "h_mc_pt_vs_q_eta_" + nd + "_muminus" + zsuf));
    return h;
}
void RequireEdges(const TH2* h, const QEtaBinning& r)
{
    const TAxis* a = h->GetXaxis();
    for (const auto& p : r)
        for (const double x : {(double)p.first, (double)p.second}) {
            bool ok = false;
            for (int i = 1; i <= a->GetNbins() + 1 && !ok; ++i) ok = std::fabs(a->GetBinLowEdge(i) - x) < 1e-5;
            if (!ok) throw std::runtime_error(std::string(h->GetName()) + ": no q*eta edge at " + std::to_string(x));
        }
}
// inclusive eps over all q*eta, pT > kPtPlateau; weighted binomial error (num = subset of den)
struct Incl { double e, err; };
Incl Inclusive(const TH2* hn, const TH2* hd)
{
    const TAxis* ay = hd->GetYaxis();
    int k0 = -1;
    for (int k = 1; k <= ay->GetNbins() + 1; ++k) if (std::fabs(ay->GetBinLowEdge(k) - kPtPlateau) < 1e-6) { k0 = k; break; }
    if (k0 < 0) throw std::runtime_error("kPtPlateau is not a pT bin edge");
    double N = 0, N2 = 0, D = 0, D2 = 0;
    for (int i = 1; i <= hd->GetNbinsX(); ++i)
        for (int k = k0; k <= ay->GetNbins(); ++k) {
            N += hn->GetBinContent(i, k); N2 += std::pow(hn->GetBinError(i, k), 2);
            D += hd->GetBinContent(i, k); D2 += std::pow(hd->GetBinError(i, k), 2);
        }
    const double e = N / D;
    const double var = (N2 * (1 - e) * (1 - e) + std::max(0.0, D2 - N2) * e * e) / (D * D);
    return {e, std::sqrt(var)};
}
double MaxRelDiff(const TH2* a, const TH2* b)
{
    double m = 0;
    for (int i = 0; i <= a->GetNbinsX() + 1; ++i)
        for (int k = 0; k <= a->GetNbinsY() + 1; ++k) {
            const double x = a->GetBinContent(i, k), y = b->GetBinContent(i, k);
            if (x != 0 || y != 0) m = std::max(m, std::fabs(x - y) / std::max(std::fabs(x), std::fabs(y)));
        }
    return m;
}

}  // namespace

void plot_mu4_vtxz_split()
{
    DrCorrRequireNoMu4Variant("plot_mu4_vtxz_split");   // reads overlay chain products, writes a FIXED nominal path
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0);
    TH1::AddDirectory(false);
    if (gSystem->Getenv("OVERLAY_EVGEO_STUDY")) throw std::runtime_error("unset OVERLAY_EVGEO_STUDY");
    if (OverlayEvGeo::Get().tag != OverlayEvGeo::kTrigTag)
        throw std::runtime_error("needs OVERLAY_EVGEO_WEIGHT=" + std::string(OverlayEvGeo::kTrigTag) + " (D29), got '" + OverlayEvGeo::Get().tag + "'");
    gSystem->mkdir(kOut.c_str(), kTRUE);
    std::ofstream tab(kOut + "summary.txt");
    const auto& zmm = OverlayPbPb24VtxZmm();
    const int nz = zmm.size();
    static const CommonEffcyConfig ccfg{};
    const QEtaBinning& qr = ccfg.q_eta_proj_ranges_coarse_incl_gap;
    const std::vector<double> pte = Mu4FineQEta::PtEdges(false);
    tab << "mu4 single-muon MC efficiency vs generated vertex z -- Pythia8+HIJING overlay FULL (Pb+Pb 2024 cond.), Tight, truth-seeded,\n"
           "weight = NTP weight x OverlayEvGeo factor (tag " << OverlayEvGeo::Get().tag << "), occupancy centrality; mu+ and mu- summed.\n"
        << "Inclusive eps = sum num / sum den over all q*eta and muon pT > " << kPtPlateau << " GeV. Error: weighted binomial.\n"
           "r_z - 1 = eps_z/eps_all - 1, error sqrt(s_z^2 - s_all^2)/eps_all (z is a subset of all). Offset = 1/sigma^2-weighted mean over classes.\n"
           "chi2: sum over z of (eps_z - <eps>)^2/s_z^2, <eps> = 1/s^2 mean of the 5 z (ndf 4 per class).\n\n";
    tab << Form("%-12s", "class");
    for (int z = 0; z < nz; ++z) tab << Form(" | z=%+6.1f mm         ", zmm[z]);
    tab << " | all z              | chi2/4\n";
    std::vector<double> sw(nz, 0), swr(nz, 0);
    double chi2tot = 0; int ndftot = 0;
    double chk_sum = 0, chk_nom = 0, chk_graph = 0; int ngraph = 0;
    for (int k = 0; k < 6; ++k) {
        const DrCorrSample ds = GetDrCorrSample("overlay", true, 24, k);
        const std::string fnom = DrCorrHistFile(ds, true, "");
        std::string fsp = DrCorrHistFile(ds, true, "_vtxz_split");
        fsp.replace(fsp.find("/hists/"), 7, "/vtxz_split_study/");
        auto F = Open(fsp), FN = Open(fnom), FF = Open(DrCorrSinglesFitFile(ds, true));
        OverlayEvGeo::RequireStamp(FN.get(), "plot_mu4_vtxz_split (nominal)");
        auto* st = dynamic_cast<TNamed*>(F->Get(OverlayEvGeo::kStampKey));
        if (!st || OverlayEvGeo::Get().tag != st->GetTitle() || !F->Get("overlay_vtxz_split"))
            throw std::runtime_error(fsp + ": weight stamp / overlay_vtxz_split stamp missing or wrong");
        // ---- checks: sum_z == all z; all z == nominal Step-1 file; per-charge 0.1 q*eta graphs == nominal fit-file graphs ----
        for (const std::string nd : {"denom", "num"})
            for (const std::string chg : {"muplus", "muminus"}) {
                const std::string n = "h_mc_pt_vs_q_eta_" + nd + "_" + chg;
                std::unique_ptr<TH2D> s((TH2D*)Get2(F.get(), n + "_vtxz0")->Clone()); s->SetDirectory(nullptr);
                for (int z = 1; z < nz; ++z) s->Add(Get2(F.get(), n + Form("_vtxz%d", z)));
                chk_sum = std::max(chk_sum, MaxRelDiff(s.get(), Get2(F.get(), n)));
                chk_nom = std::max(chk_nom, MaxRelDiff(Get2(F.get(), n), Get2(FN.get(), n)));
            }
        for (const std::string chg : {"muplus", "muminus"})
            for (const auto& r : Mu4FineQEta::Ranges()) {
                const std::string gn = "g_mc_pt_vs_q_eta_" + chg + "_" + pairToSuffix(r);
                std::unique_ptr<TGraphAsymmErrors> g(Mu4FineQEta::MakeGraph(Get2(F.get(), "h_mc_pt_vs_q_eta_num_" + chg),
                                                     Get2(F.get(), "h_mc_pt_vs_q_eta_denom_" + chg), r, pte, "gchk"));
                for (const std::string suf : {"", Mu4FineQEta::ExcludedSuffix()}) {
                    auto* gn0 = dynamic_cast<TGraphAsymmErrors*>(FF->Get((gn + suf).c_str()));
                    if (!gn0) { if (suf.empty()) throw std::runtime_error("missing " + gn + " in fit file"); continue; }
                    for (int i = 0; i < gn0->GetN(); ++i)
                        for (int j = 0; j < g->GetN(); ++j)
                            if (std::fabs(g->GetX()[j] - gn0->GetX()[i]) < 1e-9 * std::max(1.0, g->GetX()[j])) {
                                chk_graph = std::max(chk_graph, std::fabs(g->GetY()[j] - gn0->GetY()[i])); ++ngraph;
                            }
                }
            }
        // ---- charge-combined maps ----
        std::vector<std::unique_ptr<TH2D>> hn, hd;
        for (int z = 0; z <= nz; ++z) {   // z == nz: all z
            const std::string zs = z < nz ? Form("_vtxz%d", z) : "";
            hn.push_back(SumChg(F.get(), "num", zs)); hd.push_back(SumChg(F.get(), "denom", zs));
        }
        RequireEdges(hd[nz].get(), qr);
        // ---- summary row ----
        std::vector<Incl> I;
        for (int z = 0; z <= nz; ++z) I.push_back(Inclusive(hn[z].get(), hd[z].get()));
        double sw5 = 0, swe5 = 0;
        for (int z = 0; z < nz; ++z) { sw5 += 1 / (I[z].err * I[z].err); swe5 += I[z].e / (I[z].err * I[z].err); }
        double chi2 = 0;
        for (int z = 0; z < nz; ++z) chi2 += std::pow((I[z].e - swe5 / sw5) / I[z].err, 2);
        chi2tot += chi2; ndftot += nz - 1;
        tab << Form("ctr%2d-%-2d %%  ", ds.ctr_lo, ds.ctr_hi);
        for (int z = 0; z < nz; ++z) {
            const double r = I[z].e / I[nz].e - 1;
            const double sr = std::sqrt(std::max(0.0, I[z].err * I[z].err - I[nz].err * I[nz].err)) / I[nz].e;
            if (sr > 0) { sw[z] += 1 / (sr * sr); swr[z] += r / (sr * sr); }
            tab << Form(" | %.4f(%2.0f) %+5.2f%%", I[z].e, 1e4 * I[z].err, 100 * r);
        }
        tab << Form(" | %.4f(%2.0f)         | %5.1f\n", I[nz].e, 1e4 * I[nz].err, chi2);

        // ---- figure ----
        const int n = qr.size();
        const int ncol = (int)std::ceil(std::sqrt((double)n)), nrow = (n + ncol - 1) / ncol;
        const double hpx = 110, H = 420 * nrow + hpx, W = 420.0 * ncol;
        TCanvas c("c", "", (int)W, (int)H);
        TPad body("body", "", 0, 0, 1, 1 - hpx / H); body.Draw();
        c.cd();
        const double px = 1.0 / std::min(W, H);
        TLegend lh(0.0, 1 - 56 / H, 1.0, 1 - 4 / H); lh.SetBorderSize(0); lh.SetFillStyle(0); lh.SetTextFont(42); lh.SetTextSize(18 * px); lh.SetMargin(0.02);
        lh.AddEntry((TObject*)nullptr, "Pythia8+HIJING Pb+Pb 2024, HLT_mu4 efficiency (unfitted), Tight, #mu^{+} and #mu^{-} combined in q#eta", "");
        lh.AddEntry((TObject*)nullptr, Form("occupancy centrality %d-%d %%", ds.ctr_lo, ds.ctr_hi), "");
        lh.Draw();
        TLegend lg(0.0, 1 - 106 / H, 1.0, 1 - 58 / H); lg.SetBorderSize(0); lg.SetFillStyle(0); lg.SetTextFont(42); lg.SetTextSize(18 * px);
        lg.SetNColumns(nz); lg.SetMargin(0.15);
        std::vector<std::unique_ptr<TObject>> keep;
        for (int z = 0; z < nz; ++z) {
            auto* g = new TGraphAsymmErrors(); g->SetMarkerStyle(kMk[z]); g->SetMarkerColor(kCol[z]); g->SetLineColor(kCol[z]);
            keep.emplace_back(g);
            lg.AddEntry(g, Form("z_{vtx} = %s%.1f mm", zmm[z] < 0 ? "#minus" : "+", std::fabs(zmm[z])), "p");
        }
        lg.Draw();
        body.cd(); body.Divide(ncol, nrow, 0.002, 0.002);
        for (int ip = 0; ip < n; ++ip) {
            body.cd(ip + 1);
            auto* pu = new TPad(Form("pu%d", ip), "", 0, 0.36, 1, 1); keep.emplace_back(pu);
            auto* pd = new TPad(Form("pd%d", ip), "", 0, 0, 1, 0.36); keep.emplace_back(pd);
            pu->SetBottomMargin(0.02); pu->SetLeftMargin(0.15); pu->SetRightMargin(0.04); pu->SetTopMargin(0.10);
            pd->SetTopMargin(0.02); pd->SetBottomMargin(0.32); pd->SetLeftMargin(0.15); pd->SetRightMargin(0.04);
            pu->SetLogx(); pd->SetLogx();
            pu->Draw(); pd->Draw();
            std::unique_ptr<TGraphAsymmErrors> gall(Mu4FineQEta::MakeGraph(hn[nz].get(), hd[nz].get(), qr[ip], pte, Form("gall%d", ip)));
            pu->cd();
            auto* fr = new TH1D(Form("fr%d", ip), "", 1, pte.front(), pte.back()); keep.emplace_back(fr);
            fr->SetMinimum(0); fr->SetMaximum(1.15); fr->GetYaxis()->SetTitle("#varepsilon");
            fr->GetXaxis()->SetLabelSize(0); fr->GetYaxis()->SetTitleSize(0.07); fr->GetYaxis()->SetLabelSize(0.06);
            fr->GetYaxis()->SetTitleOffset(1.0); fr->Draw("AXIS");
            pd->cd();
            auto* fd = new TH1D(Form("fd%d", ip), "", 1, pte.front(), pte.back()); keep.emplace_back(fd);
            fd->SetMinimum(0.8); fd->SetMaximum(1.2);
            fd->GetXaxis()->SetTitle("p_{T} [GeV]"); fd->GetYaxis()->SetTitle("#varepsilon_{z} / #varepsilon_{all z}");
            fd->GetXaxis()->SetTitleSize(0.12); fd->GetXaxis()->SetLabelSize(0.10); fd->GetXaxis()->SetTitleOffset(1.1);
            fd->GetYaxis()->SetTitleSize(0.10); fd->GetYaxis()->SetLabelSize(0.09); fd->GetYaxis()->SetTitleOffset(0.7);
            fd->GetYaxis()->SetNdivisions(504); fd->GetXaxis()->SetMoreLogLabels(); fd->Draw("AXIS");
            auto* l1 = new TLine(pte.front(), 1, pte.back(), 1); keep.emplace_back(l1); l1->SetLineStyle(2); l1->Draw();
            for (int z = 0; z < nz; ++z) {
                std::unique_ptr<TGraphAsymmErrors> g(Mu4FineQEta::MakeGraph(hn[z].get(), hd[z].get(), qr[ip], pte, Form("g%d_%d", z, ip)));
                auto* gu = new TGraphAsymmErrors(); keep.emplace_back(gu);
                auto* gr = new TGraphAsymmErrors(); keep.emplace_back(gr);
                for (int j = 0; j < g->GetN(); ++j) {
                    // small log-x offset per z (x errors still span the bin)
                    const double x = g->GetX()[j], xs = x * std::exp(0.025 * (z - 2));
                    const int m = gu->GetN();
                    gu->SetPoint(m, xs, g->GetY()[j]);
                    gu->SetPointError(m, g->GetEXlow()[j] + xs - x, g->GetEXhigh()[j] - xs + x, g->GetEYlow()[j], g->GetEYhigh()[j]);
                    for (int i = 0; i < gall->GetN(); ++i)
                        // same pT bin (low edge; x itself is the per-series mean pT)
                        if (std::fabs((gall->GetX()[i] - gall->GetEXlow()[i]) - (x - g->GetEXlow()[j])) < 1e-6 * x
                            && gall->GetY()[i] > 0 && g->GetY()[j] > 0) {
                            const int q = gr->GetN();
                            const double rr = g->GetY()[j] / gall->GetY()[i];
                            gr->SetPoint(q, xs, rr);
                            gr->SetPointError(q, 0, 0, rr * g->GetEYlow()[j] / g->GetY()[j], rr * g->GetEYhigh()[j] / g->GetY()[j]);
                        }
                }
                for (auto* gg : {gu, gr}) { gg->SetMarkerStyle(kMk[z]); gg->SetMarkerColor(kCol[z]); gg->SetLineColor(kCol[z]); gg->SetMarkerSize(0.7); }
                pu->cd(); if (gu->GetN()) gu->Draw("P same");
                pd->cd(); if (gr->GetN()) gr->Draw("P same");
            }
            pd->cd(); fd->Draw("AXIS same");
            pu->cd();
            TLatex pl; pl.SetNDC(); pl.SetTextSize(0.065); pl.SetTextFont(42);
            pl.DrawLatex(0.18, 0.93, Form("%s%.1f < q#eta < %s%.1f", qr[ip].first < 0 ? "#minus" : "", std::fabs(qr[ip].first),
                                          qr[ip].second < 0 ? "#minus" : "", std::fabs(qr[ip].second)));
        }
        const std::string path = kOut + "mu4_raw_eff_vtxz_split" + ds.ctr_file_suffix + ".png";
        c.SaveAs(path.c_str());
    }
    tab << Form("\nper-z coherent offset <eps_z/eps_all - 1> over the 6 classes (stat-weighted):\n");
    for (int z = 0; z < nz; ++z)
        tab << Form("  z = %+6.1f mm : %+.2f +- %.2f %%\n", zmm[z], 100 * swr[z] / sw[z], 100 / std::sqrt(sw[z]));
    tab << Form("chi2 of the 5 z around their mean, all classes: %.1f / %d\n", chi2tot, ndftot);
    tab << Form("\nCHECKS: max rel |sum_z - all z| (num/den, both charges, all bins) = %.2e\n", chk_sum);
    tab << Form("        max rel |all z (split file) - nominal Step-1 file| = %.2e\n", chk_nom);
    tab << Form("        max |eps(split all z, per charge, 0.1 q*eta) - nominal fit-file graph| = %.2e over %d points\n", chk_graph, ngraph);
    tab.close();
    std::cout << "wrote " << kOut << std::endl;
}
