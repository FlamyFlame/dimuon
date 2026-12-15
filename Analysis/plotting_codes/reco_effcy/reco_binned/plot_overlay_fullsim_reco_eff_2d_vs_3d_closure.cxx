// =================================================================================================
// plot_overlay_fullsim_reco_eff_2d_vs_3d_closure.cxx
//
// Pb+Pb (HIJING-overlay FULL) pair reco efficiency per N_trk^{HI Tight} class: the m_mumu-INTEGRATED 2+1D procedure
// (ptfine2D_interp: eps(pT fine, eta^pair) per N_trk class, ln-pT interpolation) vs the nominal 3+1D procedure
// (ptfine3D_m_interp: eps(pT fine, eta^pair, m_mumu) per N_trk class, ln-pT interpolation), docs/tracking/pbpb_reco_eff_ntrk_binning.md
// (2026-12-15). Input: the "_with2D" closure files of fill_overlay_fullsim_reco_eff_split_closure.C (with_minv_integrated = true),
// strict same-sample and split, MC-truth prior ("nom"), all 10 classes of PbPbRecoEffNtrkBins.h.
// Errors = RMS over the 50 Poisson bootstrap replicas (as plot_overlay_fullsim_reco_eff_split_closure.cxx, whose helpers are reused).
// Outputs (PNG + summary txt), <sample>/plots/reco_eff_pair/<wp>/ntrk_2d_vs_3d_closure/:
//   <mode>/closure_<view>_ntrk<lo>_<hi>_<wp>WP.png  closure ratio (reco x 1/eps / truth) of both procedures, views pt_in_eta,
//                                                    eta_in_pt, m_in_pt, ptfine_in_eta (mode = split_nominal | strict_same_sample)
//   <mode>/closure_vs_ntrk_class_<wp>WP.png          integrated closure, inclusive and per m_mumu bin, vs N_trk class
//   eps/eps_vs_pt_in_eta_ntrk<lo>_<hi>_<wp>WP.png    eps of both procedures (full sample) vs fine pT: 3+1D per m bin, 2+1D
//   summary_<wp>WP.txt
// Usage (from Analysis/plotting_codes/reco_effcy/reco_binned/):
//   root -l -b -q 'plot_overlay_fullsim_reco_eff_2d_vs_3d_closure.cxx+'
// =================================================================================================
#include "plot_overlay_fullsim_reco_eff_split_closure.cxx"
#include <fstream>
#include "../../../MuonObjectsParamsAndHelpers/PbPbRecoEffNtrkBins.h"

namespace ovl_2d3d {
using namespace ovl_split_plot;
const char* kP3 = "ptfine3D_m_interp";
const char* kP2 = "ptfine2D_interp";
struct Integ { double v = 0, e = 0; };
// integrated closure sum_{bins in sel} corr / sum truth, per replica; error = rms of replicas 1..N around replica 0
Integ Integrated(TH2D* corr, TH2D* truth, const std::vector<int>& bins)
{
    const int NR = corr->GetNbinsX();
    auto val = [&](int r) {
        double c = 0, t = 0;
        for (int b : bins) { c += corr->GetBinContent(r, b + 1); t += truth->GetBinContent(r, b + 1); }
        return t > 0 ? c / t : 0.;
    };
    Integ o; o.v = val(1);
    double ss = 0; int k = 0;
    for (int r = 2; r <= NR; ++r) { ss += std::pow(val(r) - o.v, 2); ++k; }
    o.e = k ? std::sqrt(ss / k) : 0;
    return o;
}
TH2D* Get(TFile* f, const std::string& n)
{
    auto* h = (TH2D*)f->Get(n.c_str());
    if (!h) throw std::runtime_error("missing " + n + " in " + f->GetName());
    return h;
}
}  // namespace ovl_2d3d

void plot_overlay_fullsim_reco_eff_2d_vs_3d_closure(bool use_tight = true)
{
    using namespace ovl_2d3d;
    gROOT->SetBatch(true);
    gStyle->SetOptStat(0);
    const std::string wp = use_tight ? "tight" : "medium";
    const int nk = PbPbRecoEffNtrk::NBins();
    const PairRecoEffSample S0 = GetPairRecoEffSample(OverlayRecoEffKey(false, "ntrk"), 24, 0);
    const std::string pdir = S0.plots_root + "reco_eff_pair/" + wp + "/ntrk_2d_vs_3d_closure/";
    if (pdir.rfind("/usatlas/u/yuhanguo/usatlasdata/", 0) != 0) throw std::runtime_error("plot dir not in the data area: " + pdir);
    for (const char* sd : {"split_nominal", "strict_same_sample", "eps"}) gSystem->mkdir((pdir + sd).c_str(), true);
    std::ofstream txt(pdir + "summary_" + wp + "WP.txt");
    if (!txt) throw std::runtime_error("cannot open " + pdir + "summary_" + wp + "WP.txt");
    txt << "Pb+Pb overlay FULL, " << wp << " WP, MC-truth prior. Closure = sum(reco x 1/eps) / sum(truth); error = bootstrap rms.\n"
        << "3+1D = " << kP3 << " (pT fine x eta^pair x m, ln-pT interp); 2+1D = " << kP2 << " (pT fine x eta^pair, m integrated, ln-pT interp)\n";

    const char* cls_title = "N_{trk}^{HI Tight} class";
    std::vector<std::string> cls_lab;
    for (int k = 0; k < nk; ++k) {
        const PairRecoEffSample S = GetPairRecoEffSample(OverlayRecoEffKey(false, "ntrk"), 24, k);
        cls_lab.push_back(S.class_hi_str == "inf" ? Form("#geq%d", S.class_lo) : Form("%d-%d", S.class_lo, S.class_hi - 1));
    }

    for (int strict = 0; strict < 2; ++strict) {
        const std::string mode = strict ? "strict_same_sample" : "split_nominal";
        const std::string mode_txt = strict ? "strict same-sample" : "split sample (#varepsilon: half A, closure: half B)";
        txt << "\n== " << mode << " ==\n";
        // summary arrays: [panel 0 = inclusive, 1..nm = m bins][proc][class]
        std::vector<std::vector<std::vector<Integ>>> summ;
        std::vector<double> em;
        for (int k = 0; k < nk; ++k) {
            const PairRecoEffSample S = GetPairRecoEffSample(OverlayRecoEffKey(false, "ntrk"), 24, k);
            const std::string in = S.reco_dir + "closure/pair_reco_eff_split_closure_" + S.product_label + "_" + wp + "WP"
                                 + (strict ? "_strict_same_sample" : "") + "_with2D.root";
            std::unique_ptr<TFile> f(TFile::Open(in.c_str(), "READ"));
            if (!f || f->IsZombie()) throw std::runtime_error("cannot open " + in);
            if (f->Get("test_run")) throw std::runtime_error("test-run file " + in);
            {
                auto* pr = (TNamed*)f->Get("procedures");
                const std::string pl = pr ? pr->GetTitle() : "";
                if (pl.find(kP3) == std::string::npos || pl.find(kP2) == std::string::npos)
                    throw std::runtime_error(in + ": procedures '" + pl + "' lack " + kP3 + " / " + kP2);
            }
            const auto ept = Vec(f.get(), "edges_pt"), eeta = Vec(f.get(), "edges_eta"), ept150 = Vec(f.get(), "edges_pt150"),
                       eptF = Vec(f.get(), "edges_pt_reco_effcy");
            em = Vec(f.get(), "edges_m");
            const int nm = em.size() - 1, npt = ept.size() - 1, neta = eeta.size() - 1, nptF = eptF.size() - 1;
            if (summ.empty()) summ.assign(nm + 1, std::vector<std::vector<Integ>>(2, std::vector<Integ>(nk)));
            const std::string ctext = S.text_truth_binned;   // "Pythia8+HIJING, Pb+Pb 2024 conditions, <class>"
            const std::string tag = Form("ntrk%d_%s", S.class_lo, S.class_hi_str.c_str());

            // ---- integrated closure from the m_in_pt view (bins p*nm + m)
            {
                TH2D *t = Get(f.get(), "h_m_in_pt_truth_nom");
                for (int ip = 0; ip < 2; ++ip) {
                    TH2D* c = Get(f.get(), std::string("h_m_in_pt_corr_") + (ip ? kP2 : kP3) + "_nom");
                    for (int j = 0; j <= nm; ++j) {
                        std::vector<int> bins;
                        for (int p = 0; p < npt; ++p) for (int m = 0; m < nm; ++m) if (j == 0 || m == j - 1) bins.push_back(p * nm + m);
                        summ[j][ip][k] = Integrated(c, t, bins);
                    }
                }
                txt << Form("%-14s", tag.c_str());
                for (int j = 0; j <= nm; ++j)
                    txt << Form("  %s: 3+1D %.3f+-%.3f 2+1D %.3f+-%.3f", j ? Form("m%d", j - 1) : "incl", summ[j][0][k].v, summ[j][0][k].e,
                                summ[j][1][k].v, summ[j][1][k].e);
                txt << "\n";
            }

            // ---- per-class closure views
            struct V { std::string name; std::vector<double> x, panel; std::string xt, pvar, punit; bool logx; };
            const std::vector<V> views = {
                {"pt_in_eta", ept150, eeta, "p_{T}^{pair} [GeV]", "#eta^{pair}", "", true},
                {"ptfine_in_eta", eptF, eeta, "p_{T}^{pair} [GeV]", "#eta^{pair}", "", true},
                {"eta_in_pt", eeta, ept, "#eta^{pair}", "p_{T}^{pair}", " GeV", false},
                {"m_in_pt", em, ept, "m_{#mu#mu} [GeV]", "p_{T}^{pair}", " GeV", false}};
            for (const auto& v : views) {
                const int nx = v.x.size() - 1, np = v.panel.size() - 1;
                const int ncol = np <= 3 ? np : (int)std::ceil(std::sqrt((double)np)), nrow = (np + ncol - 1) / ncol;
                TH2D* t = Get(f.get(), "h_" + v.name + "_truth_nom");
                TH2D* c3 = Get(f.get(), "h_" + v.name + "_corr_" + kP3 + "_nom");
                TH2D* c2 = Get(f.get(), "h_" + v.name + "_corr_" + kP2 + "_nom");
                const double band = 70.;
                TCanvas cv("cv", "", 420 * ncol, 360 * nrow + band);
                const double fb = band / (360. * nrow + band);
                auto* pleg = new TPad("pleg", "", 0., 1. - fb, 1., 1.); auto* pmain = new TPad("pmain", "", 0., 0., 1., 1. - fb);
                pleg->Draw(); pmain->Draw(); pmain->Divide(ncol, nrow);
                std::vector<TObject*> keep;
                TH1D *l3 = nullptr, *l2 = nullptr;
                for (int p = 0; p < np; ++p) {
                    pmain->cd(p + 1); gPad->SetLogx(v.logx); gPad->SetGridy(); gPad->SetLeftMargin(0.16); gPad->SetBottomMargin(0.14);
                    gPad->SetTopMargin(0.12);
                    const Series s3 = Extract(c3, t, p * nx, nx), s2 = Extract(c2, t, p * nx, nx);
                    TH1D* fr = new TH1D(Form("fr_%s_%d", v.name.c_str(), p), "", nx, v.x.data()); keep.push_back(fr);
                    const auto yr = IsEtaView(v.name) ? EtaRatioRange({s3, s2}) : CappedRatioRange({s3, s2});
                    fr->SetMinimum(yr.first); fr->SetMaximum(yr.second);
                    fr->GetYaxis()->SetTitle("corrected / truth"); fr->GetXaxis()->SetTitle(v.xt.c_str());
                    fr->GetXaxis()->SetTitleSize(0.05); fr->GetYaxis()->SetTitleSize(0.05); fr->Draw("AXIS");
                    for (int ip = 0; ip < 2; ++ip) {
                        const Series& s = ip ? s2 : s3;
                        const Color_t col = ip ? kBlue + 1 : kGreen + 2;
                        auto* g = new TGraphErrors(); keep.push_back(g);
                        for (int i = 0; i < nx; ++i) {
                            if (s.v[i] <= 0) continue;
                            const double off = ip ? 0.6 : 0.4, lo = v.x[i], hi = v.x[i + 1];
                            const double x = v.logx ? std::exp(std::log(lo) + (std::log(hi) - std::log(lo)) * off) : lo + (hi - lo) * off;
                            g->AddPoint(x, s.v[i]); g->SetPointError(g->GetN() - 1, 0, s.e[i]);
                        }
                        g->SetMarkerStyle(ip ? 21 : 22); g->SetMarkerSize(0.9); g->SetMarkerColor(col); g->SetLineColor(col); g->SetLineWidth(2);   // width 1: the batch PNG renderer draws some vertical bars black
                        g->Draw("P same");
                        std::vector<double> xs(g->GetX(), g->GetX() + g->GetN()), ys(g->GetY(), g->GetY() + g->GetN());
                        OffScaleArrows(xs, ys, fr->GetMinimum(), fr->GetMaximum(), col, keep);
                        if (p == 0) {
                            auto* hl = new TH1D(Form("hl_%s_%d", v.name.c_str(), ip), "", 1, 0, 1); keep.push_back(hl);
                            hl->SetMarkerStyle(ip ? 21 : 22); hl->SetMarkerColor(col); hl->SetLineColor(col); hl->SetLineWidth(2);
                            (ip ? l2 : l3) = hl;
                        }
                    }
                    auto* l1 = new TLine(v.x.front(), 1, v.x.back(), 1); l1->SetLineStyle(2); l1->Draw(); keep.push_back(l1);
                    TLatex lt; lt.SetNDC(); lt.SetTextSize(0.05);
                    lt.DrawLatex(0.20, 0.91, Range(v.panel[p], v.panel[p + 1], v.pvar.c_str(), v.punit.c_str()).c_str());
                }
                pleg->cd();
                auto* lg = new TLegend(0.01, 0.02, 0.99, 0.98); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetNColumns(2);
                lg->SetTextSize(std::min(0.28, 0.28 * 3. / ncol)); keep.push_back(lg);
                lg->AddEntry((TObject*)nullptr, ctext.c_str(), "");
                lg->AddEntry(l3, "#varepsilon(p_{T}, #eta^{pair}, m_{#mu#mu}), interpolated in ln p_{T}", "pe");
                lg->AddEntry((TObject*)nullptr, mode_txt.c_str(), "");
                lg->AddEntry(l2, "#varepsilon(p_{T}, #eta^{pair}), m_{#mu#mu} integrated, interpolated in ln p_{T}", "pe");
                lg->Draw();
                cv.SaveAs((pdir + mode + "/closure_" + v.name + "_" + tag + "_" + wp + "WP.png").c_str());
                for (auto* o : keep) delete o;
                delete pleg; delete pmain;
            }

            // ---- eps of both procedures (strict file = full sample), vs fine pT in eta^pair panels
            if (strict) {
                TH2D *T3 = Get(f.get(), std::string("hA_T_") + kP3), *R3 = Get(f.get(), std::string("hA_R_") + kP3);
                TH2D *T2 = Get(f.get(), std::string("hA_T_") + kP2), *R2 = Get(f.get(), std::string("hA_R_") + kP2);
                if (T3->GetNbinsY() != nptF * neta * nm || T2->GetNbinsY() != nptF * neta)
                    throw std::runtime_error("eps cell count mismatch in " + in);
                const int np = neta, ncol = (int)std::ceil(std::sqrt((double)np)), nrow = (np + ncol - 1) / ncol;
                const double band = 70.;
                TCanvas cv("cve", "", 420 * ncol, 360 * nrow + band);
                const double fb = band / (360. * nrow + band);
                auto* pleg = new TPad("plege", "", 0., 1. - fb, 1., 1.); auto* pmain = new TPad("pmaine", "", 0., 0., 1., 1. - fb);
                pleg->Draw(); pmain->Draw(); pmain->Divide(ncol, nrow);
                std::vector<TObject*> keep;
                auto* lg = new TLegend(0.01, 0.02, 0.99, 0.98); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetNColumns(3);
                lg->SetTextSize(0.24); keep.push_back(lg);
                lg->AddEntry((TObject*)nullptr, ctext.c_str(), "");
                const Color_t mcol[] = {kRed + 1, kOrange + 7, kMagenta + 1, kCyan + 2, kGray + 2, kViolet};
                for (int e = 0; e < neta; ++e) {
                    pmain->cd(e + 1); gPad->SetLogx(); gPad->SetGridy(); gPad->SetLeftMargin(0.16); gPad->SetBottomMargin(0.14);
                    gPad->SetTopMargin(0.12);
                    TH1D* fr = new TH1D(Form("fre_%d", e), "", nptF, eptF.data()); keep.push_back(fr);
                    fr->SetMinimum(0); fr->SetMaximum(1.2);   // eps^reco_j is a yield ratio (not capped): cells above get arrows
                    fr->GetYaxis()->SetTitle("#varepsilon^{reco}"); fr->GetXaxis()->SetTitle("reco p_{T}^{pair} [GeV]");
                    fr->GetXaxis()->SetTitleSize(0.05); fr->GetYaxis()->SetTitleSize(0.05); fr->Draw("AXIS");
                    for (int s = 0; s <= nm; ++s) {   // s < nm: 3+1D in m bin s; s == nm: 2+1D
                        const bool is2 = (s == nm);
                        std::vector<int> bins;
                        for (int p = 0; p < nptF; ++p) bins.push_back(is2 ? p * neta + e : (p * neta + e) * nm + s);
                        auto* g = new TGraphErrors(); keep.push_back(g);
                        for (int p = 0; p < nptF; ++p) {
                            const Integ r = Integrated(is2 ? R2 : R3, is2 ? T2 : T3, {bins[p]});
                            if (r.v <= 0) continue;
                            const double off = is2 ? 0.5 : 0.2 + 0.6 * (s + 0.5) / nm;   // 3+1D m bins spread across the bin, 2+1D at the centre
                            const double x = std::exp(std::log(eptF[p]) + (std::log(eptF[p + 1]) - std::log(eptF[p])) * off);
                            g->AddPoint(x, r.v); g->SetPointError(g->GetN() - 1, 0, r.e);
                        }
                        const Color_t col = is2 ? kBlack : mcol[s % 6];
                        g->SetMarkerStyle(is2 ? 20 : 24); g->SetMarkerSize(is2 ? 0.9 : 0.7); g->SetMarkerColor(col); g->SetLineColor(col); g->SetLineWidth(2);   // width 1: the batch PNG renderer draws some vertical bars black
                        g->Draw("P same");
                        {
                            std::vector<double> xs(g->GetX(), g->GetX() + g->GetN()), ys(g->GetY(), g->GetY() + g->GetN());
                            OffScaleArrows(xs, ys, fr->GetMinimum(), fr->GetMaximum(), col, keep);
                        }
                        if (e == 0)
                            lg->AddEntry(g, is2 ? "m_{#mu#mu} integrated (2+1D)" : Form("%.4g < m_{#mu#mu} < %.4g GeV (3+1D)", em[s], em[s + 1]), "pe");
                    }
                    TLatex lt; lt.SetNDC(); lt.SetTextSize(0.05);
                    lt.DrawLatex(0.20, 0.91, Range(eeta[e], eeta[e + 1], "#eta^{pair}", "").c_str());
                }
                pleg->cd(); lg->Draw();
                cv.SaveAs((pdir + "eps/eps_vs_pt_in_eta_" + tag + "_" + wp + "WP.png").c_str());
                for (auto* o : keep) delete o;
                delete pleg; delete pmain;
            }
        }

        // ---- summary vs N_trk class: inclusive + per m bin
        const int nm = em.size() - 1, np = nm + 1;
        const int ncol = (int)std::ceil(std::sqrt((double)np)), nrow = (np + ncol - 1) / ncol;
        const double band = 70.;
        TCanvas cv("cvs", "", 460 * ncol, 380 * nrow + band);
        const double fb = band / (380. * nrow + band);
        auto* pleg = new TPad("plegs", "", 0., 1. - fb, 1., 1.); auto* pmain = new TPad("pmains", "", 0., 0., 1., 1. - fb);
        pleg->Draw(); pmain->Draw(); pmain->Divide(ncol, nrow);
        std::vector<TObject*> keep;
        std::vector<TGraphErrors*> lgr(2, nullptr);
        for (int j = 0; j < np; ++j) {
            pmain->cd(j + 1); gPad->SetGridy(); gPad->SetLeftMargin(0.16); gPad->SetBottomMargin(0.20); gPad->SetTopMargin(0.12);
            TH1D* fr = new TH1D(Form("frs_%d", j), "", nk, 0, nk); keep.push_back(fr);
            std::vector<Series> rs(2);
            for (int ip = 0; ip < 2; ++ip) for (int k = 0; k < nk; ++k) rs[ip].v.push_back(summ[j][ip][k].v);
            const auto yr = CappedRatioRange(rs);
            fr->SetMinimum(yr.first); fr->SetMaximum(yr.second);
            for (int k = 0; k < nk; ++k) fr->GetXaxis()->SetBinLabel(k + 1, cls_lab[k].c_str());
            fr->GetXaxis()->SetLabelSize(0.055); fr->GetXaxis()->SetTitle(cls_title); fr->GetXaxis()->SetTitleSize(0.05);
            fr->GetXaxis()->SetTitleOffset(1.6);
            fr->GetYaxis()->SetTitle("corrected / truth"); fr->GetYaxis()->SetTitleSize(0.05); fr->Draw("AXIS");
            for (int ip = 0; ip < 2; ++ip) {
                const Color_t col = ip ? kBlue + 1 : kGreen + 2;
                auto* g = new TGraphErrors(); keep.push_back(g);
                for (int k = 0; k < nk; ++k) { g->AddPoint(k + (ip ? 0.62 : 0.38), summ[j][ip][k].v); g->SetPointError(k, 0, summ[j][ip][k].e); }
                g->SetMarkerStyle(ip ? 21 : 22); g->SetMarkerSize(1.0); g->SetMarkerColor(col); g->SetLineColor(col); g->SetLineWidth(2); g->Draw("P same");   // width 1: the batch PNG renderer draws some vertical bars black
                std::vector<double> xs(g->GetX(), g->GetX() + nk), ys(g->GetY(), g->GetY() + nk);
                OffScaleArrows(xs, ys, fr->GetMinimum(), fr->GetMaximum(), col, keep);
                lgr[ip] = g;
            }
            auto* l1 = new TLine(0, 1, nk, 1); l1->SetLineStyle(2); l1->Draw(); keep.push_back(l1);
            TLatex lt; lt.SetNDC(); lt.SetTextSize(0.05);
            lt.DrawLatex(0.20, 0.91, j == 0 ? Form("%.4g < m_{#mu#mu} < %.4g GeV (all)", em.front(), em.back())
                                            : Form("%.4g < m_{#mu#mu} < %.4g GeV", em[j - 1], em[j]));
        }
        pleg->cd();
        auto* lg = new TLegend(0.01, 0.02, 0.99, 0.98); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetNColumns(2);
        lg->SetTextSize(0.24); keep.push_back(lg);
        lg->AddEntry((TObject*)nullptr, "Pythia8+HIJING, Pb+Pb 2024 conditions", "");
        lg->AddEntry(lgr[0], "#varepsilon(p_{T}, #eta^{pair}, m_{#mu#mu}), interpolated in ln p_{T}", "pe");
        lg->AddEntry((TObject*)nullptr, mode_txt.c_str(), "");
        lg->AddEntry(lgr[1], "#varepsilon(p_{T}, #eta^{pair}), m_{#mu#mu} integrated, interpolated in ln p_{T}", "pe");
        lg->Draw();
        cv.SaveAs((pdir + mode + "/closure_vs_ntrk_class_" + wp + "WP.png").c_str());
        for (auto* o : keep) delete o;
        delete pleg; delete pmain;
    }
    txt.close();
    if (!txt) throw std::runtime_error("write failed: " + pdir + "summary_" + wp + "WP.txt");
    std::cout << "[done] " << pdir << "\n";
}
