// =================================================================================================
// plot_evgeo_vtxz_eff_impact.cxx
//
// Efficiency impact of the NEW vertex-z weight (hat-function / linear-interpolation fractions, raked; D7/D7b/D7c) of the
// Pythia8+HIJING overlay FULL sample -- docs/tracking/hijing_overlay_pbpb24_full_sample_ntp_qa.md D17 (user 2026-12-02).
// Two variants, both with the APPROVED N_trk^{HI Tight} weight (D14) and the occupancy-matched MC centrality (D13):
//   "ntrk"      = NTP weight (production f_z w_vtxz) x w(N_trk)                 -> "without new w_z"
//   "ntrk_vtxz" = NTP weight x w_z(new)/w_vtxz(NTP) x w(N_trk)                    -> "with new w_z"
// Inputs (env OVERLAY_EVGEO_STUDY runs of the nominal fillers, products _evgeo_<variant>):
//   mu4 : FillMCTrigEffHists Step 1 per class -> mc_trig_eff_hists_hijing_overlay_pbpb24_full_ctr<lo>_<hi>_evgeo_<v>.root
//         raw eps per 0.1 q*eta bin = Mu4FineQEta::MakeGraph(num, den, bin, PtEdges(false)) (the MC fitter's estimator), per charge.
//   reco: fill_overlay_fullsim_pair_bin_migration.C per class -> pair_bin_migration_hijing_overlay_pbpb24_full_ctr<lo>_<hi>_evgeo_<v>.root
//         RECO-binned eps_S = N[R_S]/N[T_S] (reco_binned_cells.h, the product's formula), Tight, m-integrated:
//         pair pT in each eta^pair cell, eta^pair in each pair-pT bin (the product's own axes, PairRecoEffSample::pt_edges / EtaEdges).
// Ratio pad: with / without new w_z; grey band = relative statistical uncertainty of the "with" value (the two variants share
// every event, so the ratio's own spread is far below this band).
// Output: /usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/hijing_overlay_full_sample_qa/event_geometry/vtxz_weight_eff_impact/
//   mu4_raw/ctr<lo>_<hi>/mu4_raw_eff_<charge>_qeta_<group>.png, reco_eff_reco_binned/ctr<lo>_<hi>/{pair_pt_in_pair_eta_bins,
//   pair_eta_in_pair_pt_bins}_tightWP.png, summary.txt.
//
// Usage (from Analysis/plotting_codes/overlay_full_sample_qa/):  root -l -b -q 'plot_evgeo_vtxz_eff_impact.cxx+'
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
#include "../reco_effcy/pair_reco_eff_sample_cfg.h"
#include "../reco_effcy/reco_binned/reco_binned_cells.h"
#include "../../Utilities/PairRecoEffRecoBinnedEvaluator.h"

namespace {

const std::string kOut = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/hijing_overlay_full_sample_qa/event_geometry/vtxz_weight_eff_impact/";
const std::vector<std::string> kVar = {"ntrk", "ntrk_vtxz"};   // [0] without, [1] with the new w_z
// production f_z = Gaussian N(-4.8, 47.4 mm) fractions at the 5 generated z points (D1); new = hat-function fractions of the data (D7)
const char* kLeg[2] = {"z_{vtx} weight: Gaussian fractions (#mu = -4.8 mm, #sigma = 47.4 mm) at the generated z_{vtx}",
                       "z_{vtx} weight: Pb+Pb 2024 data z_{vtx}, linear interpolation between the generated z_{vtx}"};
const int kCol[2] = {kBlack, kRed + 1};
const int kMk[2]  = {24, 20};

struct Pt { double x, exl, exh, y, eyl, eyh; };
struct Series { std::vector<Pt> p; };
struct Panel { std::string label; Series s[2]; };
struct Fig { std::string path, xtitle, header, header2; bool logx = false; double xlo = 0, xhi = 1; std::vector<Panel> panels; };

void SetVariant(const std::string& v) { gSystem->Setenv("OVERLAY_EVGEO_STUDY", v.c_str()); }

// relative stat. band of the "with" series and ratio points with / without (matched by bin low edge)
struct RatioPt { double x, exl, exh, r, band; };
std::vector<RatioPt> Ratio(const Panel& P)
{
    std::vector<RatioPt> out;
    for (const auto& b : P.s[1].p)
        for (const auto& a : P.s[0].p)
            if (std::fabs((a.x - a.exl) - (b.x - b.exl)) < 1e-6 && a.y > 0 && b.y > 0)
                out.push_back({b.x, b.exl, b.exh, b.y / a.y, 0.5 * (b.eyl + b.eyh) / b.y});
    return out;
}

void Draw(const Fig& F, std::ofstream& tab)
{
    const int n = F.panels.size();
    const int ncol = (int)std::ceil(std::sqrt((double)n)), nrow = (n + ncol - 1) / ncol;
    // header strip drawn on the CANVAS itself (font 42, size scaled to ~19 px): two header lines + two legend rows
    const double hpx = 130, H = 420 * nrow + hpx, W = std::max(420.0 * ncol, 1100.0);   // >= 1100 px: on the 840 px 2x2 canvas the long header lines detached their sub/superscripts
    TCanvas c("c", "", (int)W, (int)H);
    TPad body("body", "", 0, 0, 1, 1 - hpx / H); body.Draw();
    c.cd();
    const double px = 1.0 / std::min(W, H);   // font 42: size is a fraction of min(canvas w, h) -> ~19 px text (font 43 misplaces scripts)
    // header lines = symbol-less rows of the legend (a free TLatex on this canvas detached sub/superscripts in batch PNGs)
    TLegend lg(0.0, 1 - 126 / H, 1.0, 1 - 4 / H); lg.SetBorderSize(0); lg.SetFillStyle(0); lg.SetTextFont(42); lg.SetTextSize(18 * px); lg.SetMargin(0.03);
    lg.AddEntry((TObject*)nullptr, F.header.c_str(), "");
    lg.AddEntry((TObject*)nullptr, F.header2.c_str(), "");
    std::vector<std::unique_ptr<TObject>> keep;
    for (int s = 0; s < 2; ++s) {
        auto* g = new TGraphAsymmErrors(); g->SetMarkerStyle(kMk[s]); g->SetMarkerColor(kCol[s]); g->SetLineColor(kCol[s]);
        keep.emplace_back(g); lg.AddEntry(g, kLeg[s], "p");
    }
    lg.Draw();
    body.cd(); body.Divide(ncol, nrow, 0.002, 0.002);
    double maxdev = 0, fsw = 0, fswd = 0; int fn = 0, fout = 0;
    for (int ip = 0; ip < n; ++ip) {
        const Panel& P = F.panels[ip];
        body.cd(ip + 1);
        auto* pu = new TPad(Form("pu%d", ip), "", 0, 0.36, 1, 1); keep.emplace_back(pu);
        auto* pd = new TPad(Form("pd%d", ip), "", 0, 0, 1, 0.36); keep.emplace_back(pd);
        pu->SetBottomMargin(0.02); pu->SetLeftMargin(0.15); pu->SetRightMargin(0.04); pu->SetTopMargin(0.10);
        pd->SetTopMargin(0.02); pd->SetBottomMargin(0.32); pd->SetLeftMargin(0.15); pd->SetRightMargin(0.04);
        pu->SetLogx(F.logx); pd->SetLogx(F.logx);
        pu->Draw(); pd->Draw();
        pu->cd();
        auto* fr = new TH1D(Form("fr%d", ip), "", 1, F.xlo, F.xhi); keep.emplace_back(fr);
        fr->SetMinimum(0); fr->SetMaximum(1.15); fr->GetYaxis()->SetTitle("#varepsilon");
        fr->GetXaxis()->SetLabelSize(0); fr->GetYaxis()->SetTitleSize(0.07); fr->GetYaxis()->SetLabelSize(0.06);
        fr->GetYaxis()->SetTitleOffset(1.0); fr->Draw("AXIS");
        for (int s = 0; s < 2; ++s) {
            auto* g = new TGraphAsymmErrors(); keep.emplace_back(g);
            for (const auto& q : P.s[s].p) {
                // small x offset of the two series (12 % of the half-width; error bars still span the bin)
                const double dx = (s == 0 ? -0.12 : 0.12) * std::min(q.exl, q.exh);
                const int k = g->GetN(); g->SetPoint(k, q.x + dx, q.y); g->SetPointError(k, q.exl + dx, q.exh - dx, q.eyl, q.eyh);
            }
            g->SetMarkerStyle(kMk[s]); g->SetMarkerColor(kCol[s]); g->SetLineColor(kCol[s]); g->SetMarkerSize(0.8);
            if (g->GetN()) g->Draw("P same");
        }
        TLatex pl; pl.SetNDC(); pl.SetTextSize(0.065); pl.SetTextFont(42); pl.DrawLatex(0.18, 0.93, P.label.c_str());
        pd->cd();
        const auto R = Ratio(P);
        // frame: >= 0.95-1.05, widened to the points and the band, capped at 0.7-1.3 (points beyond: triangles at the edge)
        double lo = 0.95, hi = 1.05;
        for (const auto& r : R) {
            lo = std::min({lo, r.r - 0.01, 1 - r.band}); hi = std::max({hi, r.r + 0.01, 1 + r.band});
            maxdev = std::max(maxdev, std::fabs(r.r - 1));
        }
        lo = std::max(lo, 0.7); hi = std::min(hi, 1.3);
        auto* fd = new TH1D(Form("fd%d", ip), "", 1, F.xlo, F.xhi); keep.emplace_back(fd);
        fd->SetMinimum(lo); fd->SetMaximum(hi);
        fd->GetXaxis()->SetTitle(F.xtitle.c_str()); fd->GetYaxis()->SetTitle("data z_{vtx} / Gaussian");
        fd->GetXaxis()->SetTitleSize(0.12); fd->GetXaxis()->SetLabelSize(0.10); fd->GetXaxis()->SetTitleOffset(1.1);
        fd->GetYaxis()->SetTitleSize(0.10); fd->GetYaxis()->SetLabelSize(0.09); fd->GetYaxis()->SetTitleOffset(0.7);
        fd->GetYaxis()->SetNdivisions(504); fd->GetXaxis()->SetMoreLogLabels(F.logx); fd->Draw("AXIS");
        auto* band = new TGraphAsymmErrors(); keep.emplace_back(band);
        auto* gr = new TGraphAsymmErrors(); keep.emplace_back(gr);
        auto* gup = new TGraphAsymmErrors(); keep.emplace_back(gup);   // beyond the frame: triangle at the edge
        auto* gdn = new TGraphAsymmErrors(); keep.emplace_back(gdn);
        for (const auto& r : R) {
            const int k = band->GetN();
            band->SetPoint(k, r.x, 1.0); band->SetPointError(k, r.exl, r.exh, r.band, r.band);
            if (r.r > hi)      gup->SetPoint(gup->GetN(), r.x, hi - 0.06 * (hi - lo));
            else if (r.r < lo) gdn->SetPoint(gdn->GetN(), r.x, lo + 0.06 * (hi - lo));
            else { const int m = gr->GetN(); gr->SetPoint(m, r.x, r.r); gr->SetPointError(m, r.exl, r.exh, 0, 0); }
        }
        band->SetFillColor(kGray); band->SetLineColor(kGray);
        if (band->GetN()) band->Draw("2 same");
        auto* l1 = new TLine(F.xlo, 1, F.xhi, 1); keep.emplace_back(l1); l1->SetLineStyle(2); l1->Draw();
        gr->SetMarkerStyle(20); gr->SetMarkerSize(0.7); gr->SetMarkerColor(kRed + 1); gr->SetLineColor(kRed + 1);
        if (gr->GetN()) gr->Draw("P same");
        gup->SetMarkerStyle(22); gdn->SetMarkerStyle(23);
        for (auto* ge : {gup, gdn}) { ge->SetMarkerColor(kRed + 1); ge->SetMarkerSize(1.0); if (ge->GetN()) ge->Draw("P same"); }
        fd->Draw("AXIS same");
        // table: per panel max |ratio - 1| and the number of points beyond the band
        double md = 0, sw = 0, swd = 0; int nout = 0;
        for (const auto& r : R) {
            md = std::max(md, std::fabs(r.r - 1)); if (std::fabs(r.r - 1) > r.band) ++nout;
            if (r.band > 0) { sw += 1 / (r.band * r.band); swd += (r.r - 1) / (r.band * r.band); }
        }
        tab << Form("  %-40s points %2zu  max|r-1| %.4f  beyond stat band %2d  <r-1>_w %+.4f\n", P.label.c_str(), R.size(), md, nout,
                    sw > 0 ? swd / sw : 0.);
        fsw += sw; fswd += swd; fn += R.size(); fout += nout;
    }
    gSystem->mkdir(gSystem->DirName(F.path.c_str()), kTRUE);
    c.SaveAs(F.path.c_str());
    tab << Form("  => figure: points %d, beyond stat band %d (%.0f %%), max|r-1| %.4f, <r-1>_w %+.4f : %s\n", fn, fout,
                fn ? 100.0 * fout / fn : 0., maxdev, fsw > 0 ? fswd / fsw : 0., F.path.c_str());
}

std::unique_ptr<TFile> Open(const std::string& p)
{
    std::unique_ptr<TFile> f(TFile::Open(p.c_str(), "READ"));
    if (!f || f->IsZombie()) throw std::runtime_error("cannot open " + p);
    return f;
}
void RequireStudy(TFile* f, const std::string& v)
{
    auto* t = dynamic_cast<TNamed*>(f->Get("overlay_evgeo_study"));
    if (!t || std::string(t->GetTitle()).rfind(v + ",", 0) != 0)
        throw std::runtime_error(std::string(f->GetName()) + ": overlay_evgeo_study stamp missing / not '" + v + "'");
}

}  // namespace

void plot_evgeo_vtxz_eff_impact()
{
    DrCorrRequireNoMu4Variant("plot_evgeo_vtxz_eff_impact");   // reads overlay chain products, writes a FIXED nominal path
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0);
    TH1::AddDirectory(false);
    gSystem->mkdir(kOut.c_str(), kTRUE);
    std::ofstream tab(kOut + "summary.txt");
    tab << "Vertex-z weight efficiency impact (D17): ratio = eps(N_trk w x NEW w_z) / eps(N_trk w x production w_z), occupancy centrality,\n"
           "Pythia8+HIJING overlay FULL (Pb+Pb 2024 conditions), Tight. 'beyond stat band' = |r-1| > relative stat. error of the new-w_z eps\n"
           "(both variants use the same events: the band is a scale, not the error of r). <r-1>_w = mean of r-1 weighted by 1/band^2.\n";
    const int nctr = 6;
    const auto& qr = Mu4FineQEta::Ranges();
    const auto groups = Mu4FineQEta::SplitGroups(qr);
    const std::vector<double> pte = Mu4FineQEta::PtEdges(false);
    for (int k = 0; k < nctr; ++k) {
        // ---------------- mu4 raw eps, 0.1 q*eta bins ----------------
        std::unique_ptr<TFile> fm[2];
        std::string ctrtag;
        int lo = 0, hi = 0;
        for (int s = 0; s < 2; ++s) {
            SetVariant(kVar[s]);
            const DrCorrSample ds = GetDrCorrSample("overlay", true, 24, k);
            ctrtag = ds.ctr_tag; lo = ds.ctr_lo; hi = ds.ctr_hi;
            fm[s] = Open(DrCorrHistFile(ds, true, OverlayEvGeo::StudySuffix(kVar[s])));
            RequireStudy(fm[s].get(), kVar[s]);
        }
        const std::string ctxt = Form("occupancy centrality %d-%d %%", lo, hi);
        for (const std::string chg : {"muplus", "muminus"}) {
            const TH2* hn[2]; const TH2* hd[2];
            for (int s = 0; s < 2; ++s) {
                hn[s] = dynamic_cast<TH2*>(fm[s]->Get(("h_mc_pt_vs_q_eta_num_" + chg).c_str()));
                hd[s] = dynamic_cast<TH2*>(fm[s]->Get(("h_mc_pt_vs_q_eta_denom_" + chg).c_str()));
                if (!hn[s] || !hd[s]) throw std::runtime_error("missing Step-1 hist " + chg + " in " + fm[s]->GetName());
                Mu4FineQEta::RequireAlignedQEta(hd[s], "plot_evgeo_vtxz_eff_impact");
            }
            tab << "\n[mu4 raw eps] " << ctxt << ", " << chg << "\n";
            for (const auto& G : groups) {
                Fig F;
                F.path = kOut + "mu4_raw/" + ctrtag.substr(1) + "/mu4_raw_eff_" + chg + "_qeta_" + G.tag + ".png";
                F.xtitle = "p_{T} [GeV]"; F.logx = true; F.xlo = pte.front(); F.xhi = pte.back();
                F.header = std::string("Pythia8+HIJING Pb+Pb 2024, HLT_mu4 efficiency (unfitted), Tight, ")
                         + (chg == "muplus" ? "#mu^{+}" : "#mu^{-}");
                F.header2 = ctxt + ", MC weight #times w(N_{trk}^{HI Tight})";
                for (int i : G.idx) {
                    Panel P; P.label = Form("%.1f < q#eta < %.1f", qr[i].first, qr[i].second);
                    for (int s = 0; s < 2; ++s) {
                        std::unique_ptr<TGraphAsymmErrors> g(Mu4FineQEta::MakeGraph(hn[s], hd[s], qr[i], pte, Form("g%d_%d", s, i)));
                        for (int j = 0; j < g->GetN(); ++j)
                            P.s[s].p.push_back({g->GetX()[j], g->GetEXlow()[j], g->GetEXhigh()[j], g->GetY()[j], g->GetEYlow()[j], g->GetEYhigh()[j]});
                    }
                    F.panels.push_back(P);
                }
                Draw(F, tab);
            }
        }
        // ---------------- pair reco eff, reco-binned, Tight ----------------
        std::unique_ptr<TFile> fr[2];
        MigrationCells C[2];
        PairRecoEffSample S[2];
        using EV = PairRecoEffRecoBinnedEvaluator;
        const std::vector<double> eeta = EV::EtaEdges(), em = EV::MinvEdges();
        for (int s = 0; s < 2; ++s) {
            SetVariant(kVar[s]);
            S[s] = GetPairRecoEffSample("overlay", 24, k);
            ApplyOverlayEvgeoStudy(S[s]);
            fr[s] = Open(S[s].MigrationFile());
            RequireStudy(fr[s].get(), kVar[s]);
            auto* tb = dynamic_cast<TNamed*>(fr[s]->Get("pair_pt_binning"));
            if (!tb || S[s].pt_binning_name != tb->GetTitle()) throw std::runtime_error("pair_pt_binning mismatch in " + S[s].MigrationFile());
            C[s] = LoadMigrationCells(fr[s].get(), "tight", (int)S[s].pt_edges.size() - 1, (int)eeta.size() - 1, (int)em.size() - 1);
        }
        const std::vector<double>& ept = S[0].pt_edges;
        const int npt = ept.size() - 1, neta = eeta.size() - 1, nm = em.size() - 1;
        const std::string hdr = "Pythia8+HIJING Pb+Pb 2024, pair reconstruction efficiency in reconstructed p_{T}^{pair}, #eta^{pair}, Tight";
        const std::string hdr2 = ctxt + Form(", %g < m_{#mu#mu} < %g GeV", em.front(), em.back()) + ", MC weight #times w(N_{trk}^{HI Tight})";
        auto pt_of = [&](int s, const std::vector<int>& cs, double xc, double exl, double exh) {
            const CellRatio r = RatioOverCells(C[s], cs);
            return r.measured ? std::vector<Pt>{{xc, exl, exh, r.eps, r.err, r.err}} : std::vector<Pt>{};
        };
        tab << "\n[pair reco eff, reco-binned] " << ctxt << "\n";
        {
            Fig F; F.path = kOut + "reco_eff_reco_binned/" + ctrtag.substr(1) + "/pair_pt_in_pair_eta_bins_tightWP.png";
            F.xtitle = "p_{T}^{pair} [GeV]"; F.logx = true; F.xlo = ept.front(); F.xhi = ept.back(); F.header = hdr; F.header2 = hdr2;
            for (int j = 0; j < neta; ++j) {
                Panel P; P.label = Form("%.1f < #eta^{pair} < %.1f", eeta[j], eeta[j + 1]);
                for (int i = 0; i < npt; ++i) {
                    const double xc = std::sqrt(ept[i] * ept[i + 1]);
                    for (int s = 0; s < 2; ++s)
                        for (const auto& q : pt_of(s, CellsIn(C[s], i, i, j, j, 0, nm - 1), xc, xc - ept[i], ept[i + 1] - xc)) P.s[s].p.push_back(q);
                }
                F.panels.push_back(P);
            }
            Draw(F, tab);
        }
        {
            Fig F; F.path = kOut + "reco_eff_reco_binned/" + ctrtag.substr(1) + "/pair_eta_in_pair_pt_bins_tightWP.png";
            F.xtitle = "#eta^{pair}"; F.xlo = eeta.front(); F.xhi = eeta.back(); F.header = hdr; F.header2 = hdr2;
            for (int i = 0; i < npt; ++i) {
                Panel P; P.label = Form("%.4g < p_{T}^{pair} < %.4g GeV", ept[i], ept[i + 1]);
                for (int j = 0; j < neta; ++j) {
                    const double xc = 0.5 * (eeta[j] + eeta[j + 1]);
                    for (int s = 0; s < 2; ++s)
                        for (const auto& q : pt_of(s, CellsIn(C[s], i, i, j, j, 0, nm - 1), xc, xc - eeta[j], eeta[j + 1] - xc)) P.s[s].p.push_back(q);
                }
                F.panels.push_back(P);
            }
            Draw(F, tab);
        }
        {   // inclusive (all cells) per class
            std::vector<int> all; for (int c = 0; c < npt * neta * nm; ++c) all.push_back(c);
            const CellRatio a = RatioOverCells(C[0], all), b = RatioOverCells(C[1], all);
            tab << Form("  inclusive eps: production w_z %.5f +- %.5f, new w_z %.5f +- %.5f, ratio %.5f\n", a.eps, a.err, b.eps, b.err, b.eps / a.eps);
        }
    }
    gSystem->Unsetenv("OVERLAY_EVGEO_STUDY");
    tab.close();
    std::cout << "[done] " << kOut << "summary.txt\n";
}
