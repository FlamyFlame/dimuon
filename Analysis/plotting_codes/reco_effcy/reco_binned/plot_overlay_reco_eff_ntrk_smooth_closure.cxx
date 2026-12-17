// =================================================================================================
// plot_overlay_reco_eff_ntrk_smooth_closure.cxx
//
// Pb+Pb (HIJING overlay FULL) pair reco efficiency, m_mumu integrated: closure of the N_trk^{HI Tight}-SMOOTHED 2+1D procedure vs the
// PLAIN 2+1D (docs/tracking/pbpb_reco_eff_ntrk_binning.md §8, §9, DD8, DD9). Input: fill_overlay_reco_eff_ntrk_smooth_closure.C
// (split + strict). Closure = sum_R w/eps / sum_T w over the selected (N_trk class, coarse pT, eta^pair) cells; error = RMS of the 50
// Poisson bootstrap replicas around replica 0. Binnings are read from the input (pair_pt_coarse_bins, pair_pt_reco_effcy_bins,
// pair_eta_proj_ranges_coarse_incl_gap, PbPbRecoEffNtrkBins.h) and checked against their single sources.
// Outputs, <sample>/plots/reco_eff_pair/<wp>/ntrk_smooth_closure/:
//   <mode>/closure_vs_ntrk_in_pt_bins.png        closure vs N_trk class, coarse pair-pT subplots (eta^pair integrated) + all
//   <mode>/closure_vs_ntrk_in_eta_bins.png       closure vs N_trk class, eta^pair subplots (pT integrated) + all
//   <mode>/pt<lo>_<hi>/closure_vs_ntrk_in_eta_bins.png, closure_vs_eta_in_ntrk_bins.png   per coarse pT bin
//   smoothing_fit/eps_vs_ntrk_fit_in_pt_bins.png   eta-integrated eps vs N_trk (100-track points), smooth-hinge fit, class values (full sample)
//   smoothing_fit/eps_vs_ntrk_class_raw_vs_smoothed_pt01_08.png, _pt09_15.png   raw 100-track fit points vs smooth-hinge fit +- bootstrap band, 2 x 4
//   eta_shape_factor/shape_vs_pair_eta<class tag>.png   eta^pair shape factor r(eta | pT fine, class) per N_trk class, fine-pT subplots
//   summary_<wp>WP.txt   integrated closures, fit, relative bootstrap spread of eps (plain vs smooth)
//   (mode = split_nominal | strict_same_sample)
// Usage (from Analysis/plotting_codes/reco_effcy/reco_binned/):
//   root -l -b -q 'plot_overlay_reco_eff_ntrk_smooth_closure.cxx+()'
//   test: ("<scratch dir with closure/>", "<scratch plot dir>")
// =================================================================================================
#include <algorithm>
#include <cmath>
#include <fstream>
#include <functional>
#include <iostream>
#include <memory>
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
#include <TLine.h>
#include <TMarker.h>
#include <TF1.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TVectorD.h>

#include "../../../MuonObjectsParamsAndHelpers/ParamsSet.h"
#include "../../../MuonObjectsParamsAndHelpers/PbPbRecoEffNtrkBins.h"
#include "../../../Utilities/PairRecoEffRecoBinnedEvaluator.h"
#include "../pair_reco_eff_sample_cfg.h"

namespace ntrk_smooth_plot {
struct Val { double v = 0, e = 0; };
struct In {
    TH2D *T = nullptr, *P = nullptr, *S = nullptr;
    int nk = 0, nC = 0, ne = 0;
    // closure over the cells passing sel(k, p, e)
    Val Clos(TH2D* corr, const std::function<bool(int, int, int)>& sel) const
    {
        const int NR = T->GetNbinsX();
        auto val = [&](int r) {
            double c = 0, t = 0;
            for (int k = 0; k < nk; ++k) for (int p = 0; p < nC; ++p) for (int e = 0; e < ne; ++e) {
                if (!sel(k, p, e)) continue;
                const int b = (k * nC + p) * ne + e + 1;
                c += corr->GetBinContent(r, b); t += T->GetBinContent(r, b);
            }
            return t > 0 ? c / t : -1.;
        };
        Val o; o.v = val(1);
        double ss = 0; int n = 0;
        for (int r = 2; r <= NR; ++r) { const double x = val(r); if (x > 0) { ss += std::pow(x - o.v, 2); ++n; } }
        o.e = n ? std::sqrt(ss / n) : 0;
        return o;
    }
};
std::vector<double> Vec(TFile* f, const char* n)
{
    auto* v = (TVectorD*)f->Get(n);
    if (!v) throw std::runtime_error(std::string("missing ") + n + " in " + f->GetName());
    return std::vector<double>(v->GetMatrixArray(), v->GetMatrixArray() + v->GetNrows());
}
void Same(const std::vector<double>& a, const std::vector<double>& b, const char* what)
{
    if (a.size() != b.size()) throw std::runtime_error(std::string(what) + ": axis size differs from its single source");
    for (size_t i = 0; i < a.size(); ++i) if (std::fabs(a[i] - b[i]) > 1e-4) throw std::runtime_error(std::string(what) + ": edge differs from its single source");
}
std::string ClassTxt(int k) { return PbPbRecoEffNtrk::Text(k); }
// grid of panels (ncols = ceil(sqrt N)) under a header pad; draw(i) draws panel i into the current pad
void Grid(const std::string& png, int N, const std::vector<std::string>& head, const std::function<void(int)>& draw, int ncols = -1)
{
    const int nc = ncols > 0 ? ncols : (int)std::ceil(std::sqrt((double)N)), nr = (N + nc - 1) / nc;
    const int H = 430 * nr + 40 * (int)head.size() + 10;
    const double hh = (40. * head.size() + 10.) / H;
    TCanvas c("c", "", 520 * nc, H);
    TPad top("top", "", 0, 1 - hh, 1, 1), body("body", "", 0, 0, 1, 1 - hh);
    top.Draw(); body.Draw();
    top.cd();
    TLatex t; t.SetNDC(); t.SetTextFont(43); t.SetTextSize(22);   // pixel size: independent of the header-pad height
    for (size_t i = 0; i < head.size(); ++i) {   // a line "@<style>,<color> text" is a legend entry: drawn with that marker
        const double y = 1 - (i + 0.65) / head.size();   // leaves room for the last line's subscripts
        int style = 0, color = 0, n = 0;
        if (std::sscanf(head[i].c_str(), "@%d,%d %n", &style, &color, &n) == 2) {
            auto* m = new TMarker(0.015, y + 0.25 / head.size(), style);
            m->SetNDC(); m->SetMarkerColor(color); m->SetMarkerSize(1.4); m->Draw();
            t.DrawLatex(0.025, y, head[i].c_str() + n);
        } else t.DrawLatex(0.01, y, head[i].c_str());
    }
    body.cd(); body.Divide(nc, nr, 0.001, 0.001);
    for (int i = 0; i < N; ++i) {
        body.cd(i + 1);
        gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.03); gPad->SetTopMargin(0.10); gPad->SetBottomMargin(0.13);
        draw(i);
    }
    c.SaveAs(png.c_str());
}
// one closure panel: two graphs (plain, smooth) over x points
void Panel(const std::vector<double>& x, const std::vector<double>& ex, const std::vector<Val>& p, const std::vector<Val>& s,
           double xlo, double xhi, const char* xt, const std::string& title, double dx)
{
    double lo = 1, hi = 1;
    for (size_t i = 0; i < x.size(); ++i)
        for (const Val& v : {p[i], s[i]}) if (v.v > 0) { lo = std::min(lo, v.v - v.e); hi = std::max(hi, v.v + v.e); }
    // no clamp: every point +- error inside the frame (low-statistics cells may need a tall frame)
    const double sp = std::max(hi - lo, 0.04);
    TH1F* fr = gPad->DrawFrame(xlo, lo - 0.08 * sp, xhi, hi + 0.25 * sp);
    fr->SetXTitle(xt); fr->SetYTitle("#Sigma_{reco} w/#varepsilon / #Sigma_{truth} w");
    for (TAxis* a : {fr->GetXaxis(), fr->GetYaxis()}) { a->SetTitleSize(0.05); a->SetLabelSize(0.045); }
    fr->GetYaxis()->SetTitleOffset(1.45); fr->GetXaxis()->SetNdivisions(505);
    TLine l; l.SetLineStyle(2); l.SetLineColor(kGray + 1); l.DrawLine(xlo, 1, xhi, 1);
    for (int g = 0; g < 2; ++g) {
        auto* gr = new TGraphErrors();
        const auto& v = g == 0 ? p : s;
        for (size_t i = 0; i < x.size(); ++i) {
            if (v[i].v <= 0) continue;
            const int n = gr->GetN();
            gr->SetPoint(n, x[i] + (g == 0 ? -dx : dx), v[i].v); gr->SetPointError(n, ex[i], v[i].e);
        }
        gr->SetMarkerStyle(g == 0 ? 24 : 21); gr->SetMarkerColor(g == 0 ? kBlack : kRed + 1); gr->SetLineColor(g == 0 ? kBlack : kRed + 1);
        gr->SetLineWidth(2); gr->SetMarkerSize(1.0); gr->Draw("P same");
    }
    TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.052); t.DrawLatex(0.17, 0.92, title.c_str());
}
}  // namespace ntrk_smooth_plot

void plot_overlay_reco_eff_ntrk_smooth_closure(std::string in_dir = "", std::string plot_dir = "", bool use_tight = true)
{
    using namespace ntrk_smooth_plot;
    gROOT->SetBatch(true); gStyle->SetOptStat(0); gStyle->SetOptTitle(0); gStyle->SetEndErrorSize(0);
    const std::string wp = use_tight ? "tight" : "medium";
    std::string label = "hijing_overlay_pbpb24_full";
    if (in_dir.empty() || plot_dir.empty()) {
        if (!in_dir.empty() || !plot_dir.empty()) throw std::runtime_error("give both in_dir and plot_dir (test) or neither");
        const PairRecoEffSample S0 = GetPairRecoEffSample(OverlayRecoEffKey(false, "ntrk"), 24, 0);
        in_dir = S0.reco_dir;
        plot_dir = S0.plots_root + "reco_eff_pair/" + wp + "/ntrk_smooth_closure/";
        const std::string t0 = PbPbRecoEffNtrk::Tag(0);
        label = S0.product_label.substr(0, S0.product_label.size() - t0.size());
        if (plot_dir.rfind("/usatlas/u/yuhanguo/usatlasdata/", 0) != 0) throw std::runtime_error("plot dir not in the data area: " + plot_dir);
    } else if (plot_dir.rfind("/usatlas/u/yuhanguo/workarea/", 0) == 0 || plot_dir.rfind("/gpfs/mnt/atlasgpfs01/usatlas/workarea/", 0) == 0) throw std::runtime_error("plot dir in the workarea: " + plot_dir);
    const std::string head0 = std::string("Pythia8+HIJING, Pb+Pb 2024 conditions, ") + (use_tight ? "Tight" : "Medium")
                            + ", opposite-sign pairs, reco-binned #varepsilon_{reco}^{pair}, m_{#mu#mu} integrated, no trigger, no scale factors";
    // "@<marker style>,<color> " = the marker of the graph in Panel() (plain: 24, black; smoothed: 21, kRed + 1)
    const std::string legP = Form("@24,%d #varepsilon(p_{T}, #eta^{pair}) per N_{trk}^{HI Tight} class, interpolated in ln p_{T}", (int)kBlack);
    const std::string legS = Form("@21,%d N_{trk}^{HI Tight}-smoothed: smooth-hinge fit in N_{trk}^{HI Tight} per p_{T} #times #eta^{pair} shape per class, interpolated in ln p_{T}", (int)kRed + 1);
    static const ParamsSet pms{};
    std::ofstream txt;
    gSystem->mkdir(plot_dir.c_str(), true);
    txt.open(plot_dir + "summary_" + wp + "WP.txt");
    if (!txt) throw std::runtime_error("cannot write " + plot_dir + "summary_" + wp + "WP.txt");
    txt << "N_trk-smoothed 2+1D vs plain 2+1D reco efficiency (docs/tracking/pbpb_reco_eff_ntrk_binning.md §8-§9), " << wp << "\n"
        << "closure = sum_R w/eps / sum_T w; +- = bootstrap rms (50 replicas)\n";

    for (int mode = 0; mode < 2; ++mode) {
        const std::string mname = mode == 0 ? "split_nominal" : "strict_same_sample";
        const std::string f_in = in_dir + "closure/pair_reco_eff_ntrk_smooth_closure_" + label + "_" + wp + "WP" + (mode ? "_strict_same_sample" : "") + ".root";
        std::unique_ptr<TFile> f(TFile::Open(f_in.c_str(), "READ"));
        if (!f || f->IsZombie()) throw std::runtime_error("cannot open " + f_in);
        In I;
        I.T = (TH2D*)f->Get("h_truth"); I.P = (TH2D*)f->Get("h_corr_plain2D"); I.S = (TH2D*)f->Get("h_corr_smooth2D");
        if (!I.T || !I.P || !I.S) throw std::runtime_error("missing closure histograms in " + f_in);
        const std::vector<double> eC = Vec(f.get(), "edges_pt_coarse"), eF = Vec(f.get(), "edges_pt_fine"), eE = Vec(f.get(), "edges_eta"),
                                  kLo = Vec(f.get(), "ntrk_class_lo"), kMean = Vec(f.get(), "ntrk_class_mean"), eN = Vec(f.get(), "edges_ntrk_fit");
        Same(eC, pms.pair_pt_coarse_bins, "coarse pT"); Same(eF, pms.pair_pt_reco_effcy_bins, "fine pT");
        Same(eE, PairRecoEffRecoBinnedEvaluator::EtaEdges(), "eta^pair");
        I.nk = PbPbRecoEffNtrk::NBins(); I.nC = eC.size() - 1; I.ne = eE.size() - 1;
        for (int k = 0; k < I.nk; ++k) if ((int)kLo[k] != PbPbRecoEffNtrk::Lo(k)) throw std::runtime_error("N_trk classes differ from PbPbRecoEffNtrkBins.h");
        if (I.T->GetNbinsY() != I.nk * I.nC * I.ne) throw std::runtime_error("closure cell count mismatch");
        auto* tag = (TNamed*)f->Get(OverlayEvGeo::kStampKey);
        const std::string mtxt = (mode == 0 ? "split sample: #varepsilon from one half, closure on the other half"
                                            : "strict: #varepsilon and closure on the same full sample")
                               + std::string(", event-geometry reweighted")
                               + (f->Get("test_run") ? ", TEST RUN" : "");
        const std::vector<std::string> head = {head0, mtxt, legP, legS};
        const std::string od = plot_dir + mname + "/";
        gSystem->mkdir(od.c_str(), true);
        const int nk = I.nk, nC = I.nC, ne = I.ne;
        std::vector<double> xk(kMean), exk(nk, 0.), xe(ne), exe(ne);
        for (int e = 0; e < ne; ++e) { xe[e] = 0.5 * (eE[e] + eE[e + 1]); exe[e] = 0.5 * (eE[e + 1] - eE[e]); }
        const char* xN = "#LT N_{trk}^{HI Tight} #GT of the class";
        auto ptT = [&](int p) { return Form("%.4g < p_{T}^{pair} < %.4g GeV", eC[p], eC[p + 1]); };
        auto etT = [&](int e) { return Form("%.3g < #eta^{pair} < %.3g", eE[e], eE[e + 1]); };
        auto vsK = [&](const std::function<bool(int, int, int)>& sel, std::vector<Val>& p, std::vector<Val>& s) {
            p.assign(nk, {}); s.assign(nk, {});
            for (int k = 0; k < nk; ++k) {
                auto sk = [&](int kk, int pp, int ee) { return kk == k && sel(kk, pp, ee); };
                p[k] = I.Clos(I.P, sk); s[k] = I.Clos(I.S, sk);
            }
        };
        // (1) closure vs N_trk in coarse pT subplots + all
        Grid(od + "closure_vs_ntrk_in_pt_bins.png", nC + 1, head, [&](int i) {
            std::vector<Val> p, s;
            vsK([&](int, int pp, int) { return i == nC || pp == i; }, p, s);
            Panel(xk, exk, p, s, 0, 3600, xN, i == nC ? Form("%.4g < p_{T}^{pair} < %.4g GeV (all)", eC.front(), eC.back()) : ptT(i), 15);
        });
        // (2) closure vs N_trk in eta subplots + all
        Grid(od + "closure_vs_ntrk_in_eta_bins.png", ne + 1, head, [&](int i) {
            std::vector<Val> p, s;
            vsK([&](int, int, int ee) { return i == ne || ee == i; }, p, s);
            Panel(xk, exk, p, s, 0, 3600, xN, i == ne ? Form("%.3g < #eta^{pair} < %.3g (all)", eE.front(), eE.back()) : etT(i), 15);
        });
        // (3) per coarse pT bin
        for (int pb = 0; pb < nC; ++pb) {
            std::string pdn = Form("pt%.4g_%.4g", eC[pb], eC[pb + 1]);
            std::replace(pdn.begin(), pdn.end(), '.', 'p');   // pt9_12p79
            const std::string pd = od + pdn + "/";
            gSystem->mkdir(pd.c_str(), true);
            std::vector<std::string> hp = head;
            hp[0] += std::string(", ") + ptT(pb);
            Grid(pd + "closure_vs_ntrk_in_eta_bins.png", ne + 1, hp, [&](int i) {
                std::vector<Val> p, s;
                vsK([&](int, int pp, int ee) { return pp == pb && (i == ne || ee == i); }, p, s);
                Panel(xk, exk, p, s, 0, 3600, xN, i == ne ? Form("%.3g < #eta^{pair} < %.3g (all)", eE.front(), eE.back()) : etT(i), 15);
            });
            Grid(pd + "closure_vs_eta_in_ntrk_bins.png", nk + 1, hp, [&](int i) {
                std::vector<Val> p(ne), s(ne);
                for (int e = 0; e < ne; ++e) {
                    auto se = [&](int kk, int pp, int ee) { return pp == pb && ee == e && (i == nk || kk == i); };
                    p[e] = I.Clos(I.P, se); s[e] = I.Clos(I.S, se);
                }
                Panel(xe, exe, p, s, eE.front(), eE.back(), "#eta^{pair}", i == nk ? "all N_{trk}^{HI Tight} classes" : ClassTxt(i), 0.03);
            });
        }
        // summary: integrated per class and per coarse pT
        txt << "\n[" << mname << "] input " << f_in << "\n  event-geometry weights " << (tag ? tag->GetTitle() : "?")
            << (f->Get("test_run") ? " (TEST RUN)" : "") << "\n  per N_trk class (all pT, all eta): plain2D | smooth2D\n";
        for (int k = 0; k < nk; ++k) {
            const Val a = I.Clos(I.P, [&](int kk, int, int) { return kk == k; }), b = I.Clos(I.S, [&](int kk, int, int) { return kk == k; });
            txt << Form("    %-24s %.4f +- %.4f | %.4f +- %.4f\n", ClassTxt(k).c_str(), a.v, a.e, b.v, b.e);
        }
        txt << "  per coarse pT (all classes, all eta): plain2D | smooth2D\n";
        for (int p = 0; p < nC; ++p) {
            const Val a = I.Clos(I.P, [&](int, int pp, int) { return pp == p; }), b = I.Clos(I.S, [&](int, int pp, int) { return pp == p; });
            txt << Form("    %6.4g-%-6.4g GeV        %.4f +- %.4f | %.4f +- %.4f\n", eC[p], eC[p + 1], a.v, a.e, b.v, b.e);
        }
        {
            const Val a = I.Clos(I.P, [](int, int, int) { return true; }), b = I.Clos(I.S, [](int, int, int) { return true; });
            txt << Form("  all                         %.4f +- %.4f | %.4f +- %.4f\n", a.v, a.e, b.v, b.e);
        }
        // eps statistical spread (node values at the class <N>): relative bootstrap rms per (k, i, e) cell
        auto* EP = (TH2D*)f->Get("h_eps_plain2D"); auto* ES = (TH2D*)f->Get("h_eps_smooth2D"); auto* EK = (TH2D*)f->Get("h_eps_class_eta_integrated");
        if (!EP || !ES || !EK) throw std::runtime_error("missing eps histograms in " + f_in);
        const int nF = eF.size() - 1;
        auto relrms = [](TH2D* h, int b) {
            const double v0 = h->GetBinContent(1, b);
            double ss = 0; int n = 0;
            for (int r = 2; r <= h->GetNbinsX(); ++r) { ss += std::pow(h->GetBinContent(r, b) - v0, 2); ++n; }
            return v0 > 0 ? std::sqrt(ss / n) / v0 : 0.;
        };
        auto median = [](std::vector<double> v) { std::sort(v.begin(), v.end()); return v.empty() ? 0. : v[v.size() / 2]; };
        auto* FIT = (TH2D*)f->Get("h_fit");
        // smooth hinge (DD12): eps_s(i, N) = a_i - b_i s ln(1 + exp((N - N0)/s)); h_fit bins: 1 = N0, 2.. = a_i, 2+nF.. = b_i, 2+2nF = s
        if (!FIT || FIT->GetNbinsY() != 2 + 2 * nF) throw std::runtime_error("h_fit missing or not the smooth-hinge layout in " + f_in);
        auto fitv = [&](int r, int i, double N) {
            const double N0 = FIT->GetBinContent(r, 1), sw = FIT->GetBinContent(r, 2 + 2 * nF), z = (N - N0) / sw;
            const double g = z > 0 ? (N - N0) + sw * std::log1p(std::exp(-z)) : sw * std::log1p(std::exp(z));
            return FIT->GetBinContent(r, 2 + i) - FIT->GetBinContent(r, 2 + nF + i) * g;
        };
        {   // replicas whose (N0, s) sit at an edge of the fit grid (bootstrap spread truncated there)
            auto* G = (TVectorD*)f->Get("fit_grid");
            if (!G || G->GetNrows() != 4) throw std::runtime_error("fit_grid missing in " + f_in);
            int e0 = 0, e1 = 0, s0 = 0, s1 = 0;
            for (int r = 1; r <= FIT->GetNbinsX(); ++r) {
                const double n0 = FIT->GetBinContent(r, 1), sw = FIT->GetBinContent(r, 2 + 2 * nF);
                e0 += n0 <= (*G)[0]; e1 += n0 >= (*G)[1]; s0 += sw <= (*G)[2]; s1 += sw >= (*G)[3];
            }
            txt << Form("  fit (N0, s) replica 0: (%.0f, %.0f); replicas at grid edges of %d: N0 = %.0f: %d, N0 = %.0f: %d, s = %.0f: %d, s = %.0f: %d\n",
                        FIT->GetBinContent(1, 1), FIT->GetBinContent(1, 2 + 2 * nF), FIT->GetNbinsX(), (*G)[0], e0, (*G)[1], e1, (*G)[2], s0, (*G)[3], s1);
        }
        txt << "  eps relative bootstrap rms (" << (mode == 0 ? "half sample" : "full sample")
            << "), median over cells | eta-integrated per (class, pT fine): plain2D cell | smooth2D cell | plain eta-integrated | smooth eta-integrated (= fit)\n";
        for (int k = 0; k < nk; ++k) {
            std::vector<double> a, b, c, d;
            for (int i = 0; i < nF; ++i) {
                for (int e = 0; e < ne; ++e) { const int bb = (k * nF + i) * ne + e + 1; a.push_back(relrms(EP, bb)); b.push_back(relrms(ES, bb)); }
                c.push_back(relrms(EK, k * nF + i + 1));
                // smoothed eta-integrated level at the class <N>
                std::vector<double> sv;
                for (int r = 1; r <= FIT->GetNbinsX(); ++r)
                    sv.push_back(fitv(r, i, kMean[k]));
                double ss = 0;
                for (size_t r = 1; r < sv.size(); ++r) ss += std::pow(sv[r] - sv[0], 2);
                d.push_back(sv[0] > 0 ? std::sqrt(ss / (sv.size() - 1)) / sv[0] : 0.);
            }
            txt << Form("    %-24s %.3f | %.3f | %.3f | %.3f\n", ClassTxt(k).c_str(), median(a), median(b), median(c), median(d));
        }
        // (4) smoothing fit plot (strict file = full sample)
        if (mode == 1) {
            auto* FE = (TH2D*)f->Get("h_fitpts_eps"); auto* FX = (TH2D*)f->Get("h_fitpts_x");
            auto* CH = (TH1D*)f->Get("h_fit_chi2"); auto* ND = (TH1D*)f->Get("h_fit_ndf");
            if (!FE || !FX || !CH || !ND) throw std::runtime_error("missing fit histograms in " + f_in);
            const double N0 = FIT->GetBinContent(1, 1), SW = FIT->GetBinContent(1, 2 + 2 * nF);
            const std::string fd = plot_dir + "smoothing_fit/";
            gSystem->mkdir(fd.c_str(), true);
            const std::vector<std::string> hf = {head0 + ", full sample, event-geometry reweighted" + (f->Get("test_run") ? ", TEST RUN" : ""),
                "fit: #varepsilon(N) = a #minus b s ln(1 + e^{(N #minus N_{0})/s});  N = N_{trk}^{HI Tight}, N_{0} and s shared by all p_{T} bins: "
                    + std::string(Form("N_{0} = %.0f, s = %.0f", N0, SW)),
                "#bullet black: #eta^{pair}-integrated #varepsilon in 100-track N bins (fit points);  red: fit;  blue open squares: #eta^{pair}-integrated #varepsilon of the N_{trk}^{HI Tight} classes"};
            txt << "\n[fit, full sample] eps = a - b s ln(1 + exp((N - N0)/s)): N0 = " << N0 << ", s = " << SW << "\n";
            Grid(fd + "eps_vs_ntrk_fit_in_pt_bins.png", nF, hf, [&](int i) {
                auto* g = new TGraphErrors();
                double lo = 1, hi = 0;
                for (int n = 1; n <= FE->GetNbinsY(); ++n) {
                    if (FE->GetBinContent(i + 1, n) <= 0 || FE->GetBinError(i + 1, n) <= 0) continue;   // not a fit point
                    const int m = g->GetN();
                    g->SetPoint(m, FX->GetBinContent(i + 1, n), FE->GetBinContent(i + 1, n)); g->SetPointError(m, 0, FE->GetBinError(i + 1, n));
                }
                auto* gk = new TGraphErrors();
                for (int k = 0; k < nk; ++k) { gk->SetPoint(k, kMean[k], EK->GetBinContent(1, k * nF + i + 1)); }
                const double a = FIT->GetBinContent(1, 2 + i), b = FIT->GetBinContent(1, 2 + nF + i);
                // y range: every fit point +- error, the class values and the fit; top headroom keeps the parameter text clear of the data
                for (int m = 0; m < g->GetN(); ++m) { lo = std::min(lo, g->GetY()[m] - g->GetEY()[m]); hi = std::max(hi, g->GetY()[m] + g->GetEY()[m]); }
                for (int k = 0; k < nk; ++k) { lo = std::min(lo, gk->GetY()[k]); hi = std::max(hi, gk->GetY()[k]); }
                lo = std::min(lo, fitv(1, i, 3500.)); hi = std::max(hi, a);
                const double sp = std::max(hi - lo, 0.05);
                TH1F* fr = gPad->DrawFrame(0, lo - 0.05 * sp, 4000, hi + 0.42 * sp);
                fr->SetXTitle("N_{trk}^{HI Tight}"); fr->SetYTitle("#varepsilon_{reco}^{pair}");
                for (TAxis* ax : {fr->GetXaxis(), fr->GetYaxis()}) { ax->SetTitleSize(0.05); ax->SetLabelSize(0.045); }
                fr->GetYaxis()->SetTitleOffset(1.45); fr->GetXaxis()->SetNdivisions(505);
                g->SetMarkerStyle(20); g->SetMarkerSize(0.7); g->SetLineWidth(2); g->SetBit(TGraph::kClipFrame); g->Draw("P same");
                double xmax = 0;   // fit drawn over the fit points' range only (MC support)
                for (int m = 0; m < g->GetN(); ++m) xmax = std::max(xmax, g->GetX()[m]);
                auto* tf = new TF1(Form("smooth_hinge%d", i), "[0] - [1] * [3] * TMath::Log(1 + TMath::Exp((x - [2]) / [3]))", 0, xmax);
                tf->SetParameters(a, b, N0, SW); tf->SetLineColor(kRed + 1); tf->SetLineWidth(2); tf->SetNpx(400); tf->Draw("same");
                gk->SetMarkerStyle(25); gk->SetMarkerColor(kBlue + 1); gk->SetMarkerSize(1.2); gk->Draw("P same");
                TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.052);
                t.DrawLatex(0.17, 0.92, Form("%.4g < p_{T}^{pair} < %.4g GeV", eF[i], eF[i + 1]));
                t.SetTextSize(0.045);
                t.DrawLatex(0.19, 0.83, Form("a = %.4f,  b = %.2f #times 10^{-5} per track", a, b * 1e5));
                t.DrawLatex(0.19, 0.77, Form("#chi^{2}/ndf = %.1f/%.0f", CH->GetBinContent(i + 1), ND->GetBinContent(i + 1)));
            });
            // presentation of the smoothing: raw eta-integrated eps in the 100-track fit points vs the smooth-hinge fit (+- bootstrap band),
            // 8 fine pT bins per PNG in 2 rows x 4 columns (user 2026-12-16)
            const std::vector<std::string> hc = {head0 + ", full sample, event-geometry reweighted" + (f->Get("test_run") ? ", TEST RUN" : ""),
                "fit: #varepsilon(N) = a #minus b s ln(1 + e^{(N #minus N_{0})/s});  N = N_{trk}^{HI Tight};  N_{0} and s shared by all p_{T} bins: "
                    + std::string(Form("N_{0} = %.0f, s = %.0f", N0, SW)),
                "#bullet black: #eta^{pair}-integrated #varepsilon in 100-track N bins (raw fit points);  red: fit, band = bootstrap rms"};
            const int nrep = FIT->GetNbinsX();
            for (int first = 0; first < nF; first += 8) {
                const int last = std::min(first + 8, nF);
                Grid(fd + Form("eps_vs_ntrk_class_raw_vs_smoothed_pt%02d_%02d.png", first + 1, last), last - first, hc, [&](int ip) {
                    const int i = first + ip;
                    auto* g = new TGraphErrors();
                    double lo = 1, hi = 0, xlast = 0;
                    for (int n = 1; n <= FE->GetNbinsY(); ++n) {
                        const double v = FE->GetBinContent(i + 1, n), ev = FE->GetBinError(i + 1, n);
                        if (v <= 0 || ev <= 0) continue;   // not a fit point
                        const int m = g->GetN();
                        g->SetPoint(m, FX->GetBinContent(i + 1, n), v); g->SetPointError(m, 0, ev);
                        lo = std::min(lo, v - ev); hi = std::max(hi, v + ev); xlast = std::max(xlast, FX->GetBinContent(i + 1, n));
                    }
                    auto fitc = [&](int r, double N) { return fitv(r, i, N); };
                    auto* band = new TGraphErrors(); auto* line = new TGraph();
                    const double xmax = xlast;   // curve over the fit points' range only (MC support)
                    for (int m = 0; m <= 100; ++m) {
                        const double N = xmax * m / 100.;
                        double ss = 0;
                        for (int r = 2; r <= nrep; ++r) ss += std::pow(fitc(r, N) - fitc(1, N), 2);
                        band->SetPoint(m, N, fitc(1, N)); band->SetPointError(m, 0, std::sqrt(ss / (nrep - 1)));
                        line->SetPoint(m, N, fitc(1, N));
                        lo = std::min(lo, fitc(1, N)); hi = std::max(hi, fitc(1, N));
                    }
                    const double sp = std::max(hi - lo, 0.05);
                    TH1F* fr = gPad->DrawFrame(0, lo - 0.10 * sp, 3600, hi + 0.40 * sp);
                    fr->SetXTitle("N_{trk}^{HI Tight}"); fr->SetYTitle("#varepsilon_{reco}^{pair}");
                    for (TAxis* ax : {fr->GetXaxis(), fr->GetYaxis()}) { ax->SetTitleSize(0.05); ax->SetLabelSize(0.045); }
                    fr->GetYaxis()->SetTitleOffset(1.45); fr->GetXaxis()->SetNdivisions(505);
                    band->SetFillColorAlpha(kRed + 1, 0.25); band->SetLineColor(kRed + 1); band->Draw("3 same");
                    line->SetLineColor(kRed + 1); line->SetLineWidth(2); line->Draw("L same");
                    g->SetMarkerStyle(20); g->SetMarkerSize(0.7); g->SetLineWidth(2); g->Draw("P same");
                    TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.052);
                    t.DrawLatex(0.17, 0.92, Form("%.4g < p_{T}^{pair} < %.4g GeV", eF[i], eF[i + 1]));
                    t.SetTextSize(0.045);
                    t.DrawLatex(0.19, 0.83, Form("a = %.4f,  b = %.2f #times 10^{-5} per track", FIT->GetBinContent(1, 2 + i), FIT->GetBinContent(1, 2 + nF + i) * 1e5));
                    t.DrawLatex(0.19, 0.77, Form("#chi^{2}/ndf = %.1f/%.0f", CH->GetBinContent(i + 1), ND->GetBinContent(i + 1)));
                }, 4);
            }
            // eta^pair shape factor of the smoothed procedure: eps(i, eta, N, k) = eps_s(i, N) * r(eta | i, k), so r = h_eps_smooth2D
            // (stored at N = class <N>) / fit at the same N: the applied value, including r = 1 for an empty cell
            const std::string rd = plot_dir + "eta_shape_factor/";
            gSystem->mkdir(rd.c_str(), true);
            for (int k = 0; k < nk; ++k) {
                const std::vector<std::string> hr = {head0 + ", full sample, event-geometry reweighted" + (f->Get("test_run") ? ", TEST RUN" : ""),
                    ClassTxt(k) + ": #eta^{pair} shape factor r = #varepsilon(p_{T}, #eta^{pair}) / #varepsilon(p_{T}, #eta^{pair}-integrated), not smoothed",
                    "#bullet black: r, error = bootstrap rms;  dashed: r = 1"};
                Grid(rd + "shape_vs_pair_eta" + PbPbRecoEffNtrk::Tag(k) + ".png", nF, hr, [&](int i) {
                    auto* g = new TGraphErrors();
                    double lo = 1, hi = 1;
                    for (int e = 0; e < ne; ++e) {
                        const int b = (k * nF + i) * ne + e + 1;
                        auto rv = [&](int r) { return ES->GetBinContent(r, b) / fitv(r, i, kMean[k]); };
                        const double v0 = rv(1);
                        double ss = 0;
                        for (int r = 2; r <= ES->GetNbinsX(); ++r) ss += std::pow(rv(r) - v0, 2);
                        const double ev = std::sqrt(ss / (ES->GetNbinsX() - 1));
                        g->SetPoint(e, xe[e], v0); g->SetPointError(e, exe[e], ev);
                        lo = std::min(lo, v0 - ev); hi = std::max(hi, v0 + ev);
                    }
                    const double sp = std::max(hi - lo, 0.2);
                    TH1F* fr = gPad->DrawFrame(eE.front(), lo - 0.08 * sp, eE.back(), hi + 0.15 * sp);
                    fr->SetXTitle("#eta^{pair}"); fr->SetYTitle("r(#eta^{pair})");
                    for (TAxis* ax : {fr->GetXaxis(), fr->GetYaxis()}) { ax->SetTitleSize(0.05); ax->SetLabelSize(0.045); }
                    fr->GetYaxis()->SetTitleOffset(1.45); fr->GetXaxis()->SetNdivisions(505);
                    TLine l; l.SetLineStyle(2); l.SetLineColor(kGray + 1); l.DrawLine(eE.front(), 1, eE.back(), 1);
                    g->SetMarkerStyle(20); g->SetMarkerSize(0.9); g->SetLineWidth(2); g->Draw("P same");
                    TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.052);
                    t.DrawLatex(0.17, 0.92, Form("%.4g < p_{T}^{pair} < %.4g GeV", eF[i], eF[i + 1]));
                });
            }
            for (int i = 0; i < nF; ++i)
                txt << Form("  pT %6.4g-%-6.4g: a = %.4f, b = %.3e /track, chi2/ndf = %.1f/%.0f\n", eF[i], eF[i + 1], FIT->GetBinContent(1, 2 + i),
                            FIT->GetBinContent(1, 2 + nF + i), CH->GetBinContent(i + 1), ND->GetBinContent(i + 1));
            double ss = 0, ssw = 0;   // rms about replica 0, as every other bootstrap rms here
            const int nr = FIT->GetNbinsX() - 1;
            for (int r = 2; r <= FIT->GetNbinsX(); ++r) {
                ss += std::pow(FIT->GetBinContent(r, 1) - N0, 2); ssw += std::pow(FIT->GetBinContent(r, 2 + 2 * nF) - SW, 2);
            }
            txt << Form("  N0 bootstrap rms about replica 0: %.0f;  s bootstrap rms about replica 0: %.0f\n", std::sqrt(ss / nr), std::sqrt(ssw / nr));
            double c2 = 0, nd = 0;
            for (int i = 0; i < nF; ++i) { c2 += CH->GetBinContent(i + 1); nd += ND->GetBinContent(i + 1); }
            txt << Form("  global chi2/ndf = %.1f/%.0f (ndf = sum of the per-pT-bin ndf - 2 for the shared N0, s)\n", c2, nd - 2);
        }
    }
    txt.close();
    std::cout << "[done] " << plot_dir << "\n";
}
