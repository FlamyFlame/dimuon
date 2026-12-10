// =================================================================================================
// plot_jettrig_mu4_compare.cxx -- pp24 mu4 single-muon efficiency: JET-TRIGGERED sample vs the NOMINAL sample
// (docs/tracking/pp24_jettrig_mu4_dr_data_check.md Physics Procedure §3c).
//
// Per charge and 0.1 q*eta bin (Mu4FineQEta::Ranges, split views of 8 bins = 4 x 2 panels, D20/D38 layout):
//   nominal  : raw points (Mu4FineQEta::MakeGraph on the nominal num/den = the fitter's own construction) + the nominal fit
//              Mu4FineQEta::PPDataFitFile as applied (min(f, 1), clamped to the fitted range), P(2mu4 | mu4, dR > 0.8)
//   jet, method 1 : P[mu4 | offline Tight muon], prescale-weighted (FillPPJetTrigEffHists.cxx (A)), conditional-binomial
//                   errors (dr_correction_ratio.h formula)
//   jet, method 2 : P(2mu4 | mu4, dR > 0.8) on the jet pairs (RDFBasedHistFillingPP jettrig_sample), graph built by
//                   Mu4FineQEta::MakeGraph exactly as the nominal fitter builds its graphs
// Legend per panel: chi2 / N = sum_pT (eps_i - f_nom(pT_i))^2 / sigma_i^2 against the NOMINAL fit (user 2026-12-09, D6),
// sigma_i = the point's error on the side facing the curve, N = points entering.
// Usage (from this directory): root -l -b -q 'plot_jettrig_mu4_compare.cxx+'   [('...cxx+(false)') = Medium]
// Output: JetTrigCfg::PlotDir(use_tight_wp) + "mu4/"   (PNG only)
// =================================================================================================
#include <algorithm>
#include <cmath>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include <TCanvas.h>
#include <TF1.h>
#include <TFile.h>
#include <TGraph.h>
#include <TGraphAsymmErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>

#include "../../../Utilities/Mu4FineQEta.h"
#include "../../../Utilities/PPJetTrigConfig.h"
#include "../mc_based/dr_correction_ratio.h"

namespace JetMu4 {

const std::vector<std::string> kSign  = {"sign1", "sign2"};       // sign1 = mu+, sign2 = mu- (data convention)
const std::vector<std::string> kCharge = {"muplus", "muminus"};
const std::vector<std::string> kChargeTex = {"#mu^{+}", "#mu^{-}"};
const double kXlo = 3.7, kXhi = 60.0, kCurveLo = 3.8;

TFile* Open(const std::string& p)
{
    TFile* f = TFile::Open(p.c_str(), "READ");
    if (!f || f->IsZombie()) throw std::runtime_error("plot_jettrig_mu4_compare: cannot open " + p);
    return f;
}
template <class T> T* Need(TFile* f, const std::string& n)
{
    auto* o = dynamic_cast<T*>(f->Get(n.c_str()));
    if (!o) throw std::runtime_error("plot_jettrig_mu4_compare: missing " + n + " in " + f->GetName());
    return o;
}
void SameAxes(const TH2* a, const TH2* b)
{
    for (const auto& ax : {std::make_pair(a->GetXaxis(), b->GetXaxis()), std::make_pair(a->GetYaxis(), b->GetYaxis())}) {
        if (ax.first->GetNbins() != ax.second->GetNbins())
            throw std::runtime_error(std::string("axis bin count differs: ") + a->GetName() + " vs " + b->GetName());
        for (int i = 1; i <= ax.first->GetNbins() + 1; ++i)
            if (std::fabs(ax.first->GetBinLowEdge(i) - ax.second->GetBinLowEdge(i)) > 1e-5)
                throw std::runtime_error(std::string("axis edges differ: ") + a->GetName() + " vs " + b->GetName());
    }
}

// the applied nominal eps: TF1 clamped to [first fitted point, xmax], capped at 1, floored at 0.02 (SingleMuEffEvaluator)
struct Applied {
    TF1* f = nullptr; double xmin = 0, xmax = 0;
    double operator()(double pt) const { return std::max(0.02, std::min(1.0, f->Eval(std::min(std::max(pt, xmin), xmax)))); }
};

// METHOD 1 graph: prescale-weighted ratio, grouped exactly as Mu4FineQEta::MakeGraph (x = denominator mean pT)
TGraphAsymmErrors* Method1Graph(TFile* f, const std::string& sg, const std::pair<float, float>& r, const std::string& nm)
{
    const auto edges = Mu4FineQEta::PtEdges(true);
    std::vector<double> xm;
    auto* hd = Mu4FineQEta::detail::Group(Need<TH2D>(f, "h_m1_pt_vs_q_eta_den_" + sg), r, edges, nm + "_d", &xm);
    auto* hn = Mu4FineQEta::detail::Group(Need<TH2D>(f, "h_m1_pt_vs_q_eta_num_" + sg), r, edges, nm + "_n", nullptr);
    auto* ha = Mu4FineQEta::detail::Group(Need<TH2D>(f, "h_m1_pt_vs_q_eta_errA_" + sg), r, edges, nm + "_a", nullptr);
    auto* hb = Mu4FineQEta::detail::Group(Need<TH2D>(f, "h_m1_pt_vs_q_eta_errB_" + sg), r, edges, nm + "_b", nullptr);
    auto* hr = static_cast<TH1D*>(hn->Clone((nm + "_r").c_str()));
    hr->Divide(hd);
    SetConditionalRatioErrors(hr, hd, ha, hb);
    auto* g = new TGraphAsymmErrors();
    g->SetName(nm.c_str());
    for (int b = 1; b <= hr->GetNbinsX(); ++b) {
        if (hd->GetBinContent(b) <= 0.) continue;
        const int i = g->GetN();
        const double x = xm[b - 1], lo = hr->GetBinLowEdge(b), hi = lo + hr->GetBinWidth(b);
        g->SetPoint(i, x, hr->GetBinContent(b));
        g->SetPointError(i, x - lo, hi - x, hr->GetBinError(b), hr->GetBinError(b));
    }
    for (auto* h : {hd, hn, ha, hb, hr}) delete h;
    return g;
}

struct Chi2 { double chi2 = 0; int n = 0; };
Chi2 Chi2VsFit(const TGraphAsymmErrors* g, const Applied& a)
{
    Chi2 c;
    if (!g) return c;
    for (int i = 0; i < g->GetN(); ++i) {
        const double x = g->GetX()[i], y = g->GetY()[i], f = a(x);
        const double s = (y > f) ? g->GetEYlow()[i] : g->GetEYhigh()[i];
        if (s <= 0.) continue;
        c.chi2 += (y - f) * (y - f) / (s * s);
        ++c.n;
    }
    return c;
}

}  // namespace JetMu4

// every q*eta range edge must be an x-axis edge (else Group() sums a straddling bin into two ranges)
void RequireAligned(const TH2* h, const QEtaBinning& R)
{
    const TAxis* a = h->GetXaxis();
    for (const auto& r : R)
        for (const double x : {(double)r.first, (double)r.second}) {
            bool ok = false;
            for (int i = 1; i <= a->GetNbins() + 1 && !ok; ++i) ok = std::fabs(a->GetBinLowEdge(i) - x) < 1e-5;
            if (!ok) throw std::runtime_error(std::string("q*eta range edge not on the axis of ") + h->GetName());
        }
}

// use_tight_wp: Tight = NOMINAL (default); Medium = the WP-systematic variant (docs/muon_wp_registry.md). The q*eta
// ranges are those of the nominal fit file of that WP (Mu4FineQEta::RangesOf: 0.1 bins for the stamped Tight file,
// the coarse list for Medium). The nominal points are rebuilt from the nominal num/den hists with Mu4FineQEta::MakeGraph
// -- for Tight exactly the graphs SingleMuEffcyPtTurnOnFitter fitted. For Medium (coarse) the fitter fitted the RDF's own
// finer-pT graphs; here the same num/den are REGROUPED on Mu4FineQEta::PtEdges(true), like the two jet point sets, so all
// three chi2 use one grouping (the header says "regrouped").
void plot_jettrig_mu4_compare(bool use_tight_wp = true)
{
    using namespace JetMu4;
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0); gStyle->SetOptTitle(0);

    const std::string wps = JetTrigCfg::WpSuffix(use_tight_wp);
    std::unique_ptr<TFile> ffit(Open(Mu4FineQEta::PPDataFitFile(wps)));
    const bool fine = Mu4FineQEta::IsStamped(ffit.get());
    if (use_tight_wp && !fine) throw std::runtime_error("nominal Tight fit file is not on the 0.1 q*eta binning");
    const QEtaBinning& R = Mu4FineQEta::RangesOf(ffit.get());
    std::unique_ptr<TFile> fm1(Open(JetTrigCfg::EffHistFile(use_tight_wp)));
    std::unique_ptr<TFile> fm2(Open(JetTrigCfg::TagProbeHistFile(use_tight_wp)));
    std::unique_ptr<TFile> fnom(Open(JetTrigCfg::NominalTagProbeHistFile(use_tight_wp)));

    // the three (q*eta, pT) axes must be identical (else Group() sums different cells)
    for (const auto& sg : kSign) {
        const auto* ref = Need<TH2D>(fnom.get(), "h_pt2nd_vs_q_eta2nd_" + sg + "_2mu4_sepr");
        SameAxes(ref, Need<TH2D>(fm2.get(), "h_pt2nd_vs_q_eta2nd_" + sg + "_2mu4_sepr"));
        SameAxes(ref, Need<TH2D>(fm1.get(), "h_m1_pt_vs_q_eta_den_" + sg));
        RequireAligned(ref, R);
    }

    const std::string outdir = JetTrigCfg::PlotDir(use_tight_wp) + "mu4/";
    if (outdir.rfind(JetTrigCfg::DataArea(), 0) != 0) throw std::runtime_error("output not under the data area: " + outdir);
    gSystem->mkdir(outdir.c_str(), kTRUE);

    const auto edges = Mu4FineQEta::PtEdges(true);
    const Color_t cNom = kBlack, cM1 = kAzure + 2, cM2 = kRed + 1;
    for (size_t ic = 0; ic < kSign.size(); ++ic) {
        const std::string& sg = kSign[ic];
        auto* hn2 = Need<TH2D>(fm2.get(), "h_pt2nd_vs_q_eta2nd_" + sg + "_2mu4_sepr");
        auto* hd2 = Need<TH2D>(fm2.get(), "h_pt2nd_vs_q_eta2nd_" + sg + "_mu4_sepr");
        auto* hn0 = Need<TH2D>(fnom.get(), "h_pt2nd_vs_q_eta2nd_" + sg + "_2mu4_sepr");
        auto* hd0 = Need<TH2D>(fnom.get(), "h_pt2nd_vs_q_eta2nd_" + sg + "_mu4_sepr");
        for (const auto& grp : Mu4FineQEta::SplitGroups(R)) {
            const int ncol = Mu4FineQEta::kSplitCols, nrow = (int)std::ceil((double)grp.idx.size() / ncol);
            const double head = 0.06;   // header strip: sample, selection, the three procedures
            TCanvas cv("cv", "", 700 * ncol, (int)(600 * nrow / (1.0 - head)));
            std::vector<TObject*> keep;
            cv.cd();
            {
                TLatex h; h.SetNDC(); h.SetTextFont(42); h.SetTextSize(nrow == 1 ? 0.024 : 0.017);
                h.DrawLatex(0.005, 1.0 - 0.40 * head, (std::string("pp 2024 data, ") + (use_tight_wp ? "Tight" : "Medium") + " muons.  nominal = P(2mu4 | mu4, #DeltaR > 0.8) in the nominal sample"
                                       + (use_tight_wp ? "" : " (regrouped p_{T})") + ";  "
                                                       "jet m1 = P(mu4 | offline #mu), prescale-weighted;  jet m2 = P(2mu4 | mu4, #DeltaR > 0.8) in the jet-triggered sample").c_str());
                h.DrawLatex(0.005, 1.0 - 0.85 * head, "#chi^{2}/N = #Sigma_{p_{T}} (#varepsilon_{i} #minus f_{nom}(p_{T,i}))^{2} / #sigma_{i}^{2}, "
                                                       "f_{nom} = the nominal fit as applied, min(max(f, 0.02), 1)");
            }
            auto* grid = new TPad("grid", "", 0., 0., 1., 1. - head); keep.push_back(grid);
            grid->Draw();
            grid->Divide(ncol, nrow, 0.002, 0.002);
            int ip = 0;
            for (int k : grp.idx) {
                grid->cd(++ip);
                gPad->SetLogx(); gPad->SetGrid();
                gPad->SetLeftMargin(0.13); gPad->SetRightMargin(0.03); gPad->SetTopMargin(0.05); gPad->SetBottomMargin(0.13);
                const std::string qs = pairToSuffix(R[k]);
                const std::string rest = "pt2nd_vs_q_eta2nd_" + sg + "_2mu4_sepr_py_" + qs + "_divided";
                auto* fnomf = Need<TF1>(ffit.get(), "f_" + rest);
                auto* gnom = Mu4FineQEta::MakeGraph(hn0, hd0, R[k], edges, "g_nom_" + sg + "_" + qs);
                keep.push_back(gnom);
                // the lower evaluation limit exactly as SingleMuEffEvaluator: first fitted point (stamped file) or xmin
                const double xmin = fine ? Mu4FineQEta::FitEvalMin(fnomf, Need<TGraphAsymmErrors>(ffit.get(), "g_" + rest))
                                         : fnomf->GetXmin();
                const Applied app{fnomf, xmin, fnomf->GetXmax()};
                auto* g1 = Method1Graph(fm1.get(), sg, R[k], "g_m1_" + sg + "_" + qs);
                auto* g2 = Mu4FineQEta::MakeGraph(hn2, hd2, R[k], edges, "g_m2_" + sg + "_" + qs);
                keep.push_back(g1); keep.push_back(g2);
                const Chi2 c0 = Chi2VsFit(gnom, app), c1 = Chi2VsFit(g1, app), c2 = Chi2VsFit(g2, app);

                TH1* fr = gPad->DrawFrame(kXlo, 0.0, kXhi, 1.75);   // headroom for the legend above the plateau
                fr->GetXaxis()->SetTitle("p_{T} [GeV]"); fr->GetYaxis()->SetTitle("#varepsilon_{mu4}");
                fr->GetXaxis()->SetMoreLogLabels(); fr->GetXaxis()->SetNoExponent();
                for (auto* a : {fr->GetXaxis(), fr->GetYaxis()}) { a->SetTitleSize(0.05); a->SetLabelSize(0.045); }
                TLine one; one.SetLineStyle(3); one.SetLineColor(kGray + 1); one.DrawLine(kXlo, 1., kXhi, 1.);
                auto* curve = new TGraph(); keep.push_back(curve);
                for (int j = 0; j <= 300; ++j) {
                    const double x = kCurveLo * std::pow(kXhi / kCurveLo, j / 300.0);
                    curve->SetPoint(j, x, app(x));
                }
                curve->SetLineColor(cNom); curve->SetLineWidth(2); curve->Draw("L SAME");
                gnom->SetMarkerStyle(20); gnom->SetMarkerColor(cNom); gnom->SetLineColor(cNom); gnom->SetMarkerSize(1.0);
                g1->SetMarkerStyle(25); g1->SetMarkerColor(cM1); g1->SetLineColor(cM1); g1->SetMarkerSize(1.2);
                g2->SetMarkerStyle(26); g2->SetMarkerColor(cM2); g2->SetLineColor(cM2); g2->SetMarkerSize(1.2);
                gnom->Draw("P SAME"); if (g1->GetN()) g1->Draw("P SAME"); if (g2->GetN()) g2->Draw("P SAME");

                TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.050);
                t.DrawLatex(0.16, 0.89, Form("%s, %.1f #leq q#eta < %.1f", kChargeTex[ic].c_str(), R[k].first, R[k].second));
                auto* lg = new TLegend(0.15, 0.64, 0.97, 0.87); keep.push_back(lg);
                lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(42); lg->SetTextSize(0.042);
                auto ctext = [](const Chi2& c) { return c.n ? std::string(Form("#chi^{2}/N = %.1f/%d", c.chi2, c.n)) : std::string("no points"); };
                lg->AddEntry(gnom, ("nominal: " + ctext(c0)).c_str(), "pe");
                lg->AddEntry(curve, "nominal fit", "l");
                lg->AddEntry(g1, ("jet m1: " + ctext(c1)).c_str(), "pe");
                lg->AddEntry(g2, ("jet m2: " + ctext(c2)).c_str(), "pe");
                lg->Draw();
                std::cout << kCharge[ic] << " " << qs << "  chi2/N vs nominal fit: nominal " << c0.chi2 << "/" << c0.n
                          << ", jet m1 " << c1.chi2 << "/" << c1.n << ", jet m2 " << c2.chi2 << "/" << c2.n << std::endl;
            }
            const std::string png = outdir + "mu4_jettrig_vs_nominal_" + kCharge[ic] + "_" + grp.tag + ".png";
            std::cout << "WROTE " << png << std::endl;
            cv.SaveAs(png.c_str());
            for (auto* o : keep) delete o;
        }
    }
}
