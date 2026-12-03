// =================================================================================================
// summarize_pbpb_mu4_iso_mc_closure.cxx -- §3f of docs/tracking/pbpb_mu4_ctr_isotonic_fit.md: summary of the MC method closure toys
// (closure_pbpb_mu4_iso_mc.cxx). Per (truth, statistics, method), with d = eps_applied - min(T, 1) per (toy, unit, class), m = toy-mean d
// and s^2 = unbiased toy variance of d per (unit, class), N = toys:
//   E|d|(x) = mean |d|;   R(x) = RMS of d (total error, plotted);   <d>(x) = mean d (signed)
//   B(x)    = sqrt( mean over (unit, class) of [m^2 - s^2/N] )  = noise-subtracted systematic bias (plotted; same norm as R: R^2 ~ B^2 + noise^2)
//   Braw(x) = sqrt( mean over (unit, class) of m^2 )  (includes the toy-noise floor s^2/N)
//   f60 / f20 = fraction of (unit, class) with |m| > 0.03 at 60 / 20 GeV;  per class: mean |d| over the blend-window end - 60 GeV (mabs_hi).
// Inputs:  pbpb_2024_2025_2026/trig_eff_fit_form_study_0p1_q_eta/mc_closure/closure_<truth>_<stats>_seed*.root
// Outputs: plots/pbpb_trigger_efficiency/mu4_fine_q_eta/procedure_comparison_isotonic/mc_closure/
//            mc_closure_summary.txt, closure_total_error_vs_pt.png, closure_bias_vs_pt.png, closure_high_pt_per_centrality.png
// Usage:   root -l -b -q 'summarize_pbpb_mu4_iso_mc_closure.cxx+'
// =================================================================================================
#include <fstream>
#include <map>
#include <TChain.h>
#include <TChainElement.h>
#include <TSystemDirectory.h>
#include "fit_pbpb_mu4_highpt_stitch_smooth.cxx"   // PbPbSmooth::BlendWindow (labels), Split, GetDrCorrCtrBin

namespace PbPbClosSum {
const std::string kIn = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/pbpb_2024_2025_2026/trig_eff_fit_form_study_0p1_q_eta/mc_closure/";
const std::string kOut = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/pbpb_trigger_efficiency/mu4_fine_q_eta/procedure_comparison_isotonic/mc_closure/";
const std::vector<double> kXs = {5., 7., 10., 15., 20., 30., 45., 60.};   // = closure_pbpb_mu4_iso_mc.cxx kXs (checked against the file)
const std::vector<std::string> kTruth = {"T1", "T2"};
const std::vector<std::string> kTruthTex = {"T1", "T2"};
const std::vector<std::string> kStats = {"mc", "data24", "data24_25_26"};
const std::vector<std::string> kStatsTex = {"MC statistics", "2024 data statistics", "2024+25+26 data statistics"};
const std::vector<std::string> kMeth = {"O", "B", "split_inv_d03", "split_sb_d03", "full_d03"};
std::string CoarseTex()   // coarse classes of procedure B from the class edges (fit_pbpb_mu4_highpt_stitch.cxx: hi <= 10 | rest)
{
    const int nc = 6; int lo1 = 0, hi1 = 0, hi2 = 0;
    for (int c = 0; c < nc; ++c) { auto b = GetDrCorrCtrBin(c, 24); if (b.hi <= 10) hi1 = b.hi; else hi2 = b.hi; if (c == 0) lo1 = b.lo; }
    return Form("H_{%d-%d%%, %d-%d%%}", lo1, hi1, hi1, hi2);
}
const std::vector<std::string> kMethTex = {"O: per-class fit", "B: [1-t]L_{c} + t s_{c} " + CoarseTex(), "split H_{c} = A_{c}[1+#beta_{c}u], #delta = 3%",
                                           "split H_{c} = A_{c}[1+#beta u], #delta = 3%", "full range #varepsilon_{c}, #delta = 3%"};
const std::vector<Color_t> kCol = {kBlack, kGray + 1, kBlue + 1, kGreen + 2, kRed + 1};
const std::vector<Style_t> kMk = {20, 24, 21, 22, 34};
const int kNC = 6, kNX = 8, kNM = 5;
const double kBiasThr = 0.03;
struct Agg {
    double sabs[kNX] = {}, s[kNX] = {}, s2[kNX] = {}; long n = 0, nfail = 0;
    std::map<long, std::array<double, 2 * kNX + 1>> unit;   // key (charge, iq, ctr) -> sums over toys of d[k], d[k]^2; last = toys
    double cls_mhi[kNC] = {}; long cls_n[kNC] = {};
    int ntoys = 0;
};
}  // namespace PbPbClosSum

void summarize_pbpb_mu4_iso_mc_closure()
{
    using namespace PbPbClosSum;
    using namespace Split;
    gROOT->SetBatch(kTRUE); gStyle->SetOptStat(0); gStyle->SetOptTitle(0);
    gSystem->mkdir(kOut.c_str(), kTRUE);
    RequireDataArea(kOut);
    std::vector<std::string> ctrTex;
    for (int ib = 0; ib < kNC; ++ib) { auto b = GetDrCorrCtrBin(ib, 24); ctrTex.push_back(Form("%d-%d%%", b.lo, b.hi)); }
    // [truth][stats][method]
    std::vector<std::vector<std::vector<Agg>>> A(2, std::vector<std::vector<Agg>>(3, std::vector<Agg>(kNM)));
    for (int it = 0; it < 2; ++it)
        for (int is = 0; is < 3; ++is) {
            TChain ch("clos");
            const int nf = ch.Add((kIn + "closure_" + kTruth[it] + "_" + kStats[is] + "_seed*.root").c_str());
            if (nf == 0) throw std::runtime_error("no closure files for " + kTruth[it] + " " + kStats[is]);
            for (int ifl = 0; ifl < ch.GetListOfFiles()->GetEntries(); ++ifl) {   // x points of every file; blend window where stamped
                std::unique_ptr<TFile> f(TFile::Open(((TChainElement*)ch.GetListOfFiles()->At(ifl))->GetTitle()));
                auto* xp = dynamic_cast<TNamed*>(f->Get("x_points"));
                if (!xp || std::string(xp->GetTitle()) != "5 7 10 15 20 30 45 60") throw std::runtime_error("x points differ");
                if (auto* bwn = dynamic_cast<TNamed*>(f->Get("blend_window"))) {   // files before 2026-12-03 03:45 carry no stamp
                    double pa = 0, pb = 0; const auto bw = PbPbSmooth::BlendWindow();
                    if (sscanf(bwn->GetTitle(), "%lf %lf", &pa, &pb) != 2 || std::fabs(pa - bw.first) > 1e-6 || std::fabs(pb - bw.second) > 1e-6)
                        throw std::runtime_error("toy blend window differs from PbPbSmooth::BlendWindow()");
                }
            }
            int toy, meth, chg, iq, ctr, ok; float d[kNX], mhi;
            ch.SetBranchAddress("toy", &toy); ch.SetBranchAddress("method", &meth); ch.SetBranchAddress("charge", &chg); ch.SetBranchAddress("iq", &iq);
            ch.SetBranchAddress("ctr", &ctr); ch.SetBranchAddress("ok", &ok); ch.SetBranchAddress("d", d); ch.SetBranchAddress("mabs_hi", &mhi);
            std::map<std::pair<int, int>, int> toyset;   // (file, toy) pairs
            for (Long64_t e = 0; e < ch.GetEntries(); ++e) {
                ch.GetEntry(e);
                if (meth < 0 || meth >= kNM) throw std::runtime_error("bad method index");
                toyset[{ch.GetTreeNumber(), toy}] = 1;
                Agg& a = A[it][is][meth];
                if (!ok) { ++a.nfail; continue; }
                ++a.n;
                for (int k = 0; k < kNX; ++k) { a.sabs[k] += std::fabs(d[k]); a.s[k] += d[k]; a.s2[k] += d[k] * d[k]; }
                const long key = (long)chg * 100000 + iq * 100 + ctr;
                auto& u = a.unit[key];
                for (int k = 0; k < kNX; ++k) { u[k] += d[k]; u[kNX + k] += d[k] * d[k]; }
                u[2 * kNX] += 1;
                a.cls_mhi[ctr] += mhi; ++a.cls_n[ctr];
            }
            for (int m = 0; m < kNM; ++m) A[it][is][m].ntoys = (int)toyset.size();
        }
    // ---- derived quantities
    // total error (RMS) and systematic bias (RMS) on the SAME norm: <d^2> = bias^2 + noise^2 per (unit, class).
    // bias_raw^2 = mean over (unit, class) of m^2 (m = toy-mean d) contains the noise floor s^2/N; the corrected bias subtracts it per unit
    // (s^2 = unbiased toy variance): bias_corr^2 = mean (m^2 - s^2/N), an unbiased estimate of the mean squared systematic bias.
    auto rmsTot = [&](const Agg& a, int k) { return a.n ? std::sqrt(a.s2[k] / a.n) : 0.; };
    auto biasRaw = [&](const Agg& a, int k) {
        double s2 = 0; long n = 0;
        for (const auto& u : a.unit) { const double b = u.second[k] / u.second[2 * kNX]; s2 += b * b; ++n; }
        return n ? std::sqrt(s2 / n) : 0.;
    };
    auto bias = [&](const Agg& a, int k) {
        double s2 = 0; long n = 0;
        for (const auto& u : a.unit) {
            const double N = u.second[2 * kNX];
            if (N < 2) continue;
            const double m = u.second[k] / N, var = (u.second[kNX + k] / N - m * m) * N / (N - 1);
            s2 += m * m - var / N; ++n;
        }
        return n ? std::sqrt(std::max(0.0, s2 / n)) : 0.;
    };
    auto fbias = [&](const Agg& a, int k) {
        long nb = 0, n = 0;
        for (const auto& u : a.unit) { nb += std::fabs(u.second[k] / u.second[2 * kNX]) > kBiasThr; ++n; }
        return n ? nb / double(n) : 0.;
    };
    const std::string tp = kOut + "mc_closure_summary.txt";
    FILE* out = fopen(tp.c_str(), "w");
    if (!out) throw std::runtime_error("cannot write " + tp);
    fprintf(out, "# MC method closure (docs/tracking/pbpb_mu4_ctr_isotonic_fit.md §3f). d = eps_applied - min(T,1) per (toy, unit, class)\n");
    fprintf(out, "# E|d|(x) = mean |d|; R(x) = RMS of d (total); B(x) = noise-corrected RMS systematic bias = sqrt(mean over (unit,class) of [m^2 - s^2/N]),\n");
    fprintf(out, "#   m = toy-mean d, s^2 = toy variance, N = toys; Braw = RMS of m (incl. noise floor); <d> = mean d; f60 = fraction of (unit,class) with |m(60)| > %.2f\n", kBiasThr);
    fprintf(out, "# x = 5 7 10 15 20 30 45 60 GeV\n");
    for (int it = 0; it < 2; ++it)
        for (int is = 0; is < 3; ++is) {
            fprintf(out, "## truth %s, statistics %s, toys %d\n", kTruth[it].c_str(), kStats[is].c_str(), A[it][is][0].ntoys);
            for (int m = 0; m < kNM; ++m) {
                const Agg& a = A[it][is][m];
                fprintf(out, "%-14s n=%ld fail=%ld  E|d|:", kMeth[m].c_str(), a.n, a.nfail);
                for (int k = 0; k < kNX; ++k) fprintf(out, " %.4f", a.n ? a.sabs[k] / a.n : 0.);
                fprintf(out, "  | R:");
                for (int k = 0; k < kNX; ++k) fprintf(out, " %.4f", rmsTot(a, k));
                fprintf(out, "  | B:");
                for (int k = 0; k < kNX; ++k) fprintf(out, " %.4f", bias(a, k));
                fprintf(out, "  | Braw:");
                for (int k = 0; k < kNX; ++k) fprintf(out, " %.4f", biasRaw(a, k));
                fprintf(out, "  | <d>:");
                for (int k = 0; k < kNX; ++k) fprintf(out, " %+.4f", a.n ? a.s[k] / a.n : 0.);
                fprintf(out, "  | f60 %.3f f20 %.3f | E|d| 13-60 per class:", fbias(a, 7), fbias(a, 4));
                for (int c = 0; c < kNC; ++c) fprintf(out, " %.4f", a.cls_n[c] ? a.cls_mhi[c] / a.cls_n[c] : 0.);
                fprintf(out, "\n");
            }
        }
    fclose(out);
    std::cout << std::ifstream(tp).rdbuf() << std::endl;

    // ---- plots: 3 x 2 grid (columns = statistics, rows = truth) + legend below
    auto grid = [&](const std::string& name, const std::string& ytitle, std::function<double(const Agg&, int)> val, bool vsCtr) {
        const int ncol = 3, nrow = 2;
        TCanvas c(("c_" + name).c_str(), "", 560 * ncol, 450 * nrow + 260);
        TPad* main = new TPad("main", "", 0, 260.0 / (450 * nrow + 260), 1, 1); main->Draw();
        TPad* lp = new TPad("leg", "", 0, 0, 1, 260.0 / (450 * nrow + 260)); lp->Draw();
        main->Divide(ncol, nrow);
        std::vector<TGraph*> legG(kNM, nullptr);
        for (int it = 0; it < 2; ++it)
            for (int is = 0; is < 3; ++is) {
                main->cd(it * ncol + is + 1);
                gPad->SetMargin(0.19, 0.03, 0.13, 0.12); gPad->SetTicks(1, 1);
                double ymax = 0;
                std::vector<TGraph*> gs;
                for (int m = 0; m < kNM; ++m) {
                    auto* g = new TGraph();
                    const int np = vsCtr ? kNC : kNX;
                    for (int k = 0; k < np; ++k) {
                        const double v = val(A[it][is][m], k);
                        g->SetPoint(k, vsCtr ? k + 0.5 + 0.12 * (m - 2) : kXs[k], v); ymax = std::max(ymax, v);
                    }
                    g->SetMarkerStyle(kMk[m]); g->SetMarkerColor(kCol[m]); g->SetLineColor(kCol[m]); g->SetMarkerSize(1.2); g->SetLineWidth(2);
                    gs.push_back(g); legG[m] = g;
                }
                TH1F* fr;
                if (vsCtr) {
                    fr = new TH1F(Form("fr_%s_%d_%d", name.c_str(), it, is), "", kNC, 0, kNC);
                    for (int k = 0; k < kNC; ++k) fr->GetXaxis()->SetBinLabel(k + 1, ctrTex[k].c_str());
                    fr->GetXaxis()->SetTitle("centrality");
                } else {
                    gPad->SetLogx();
                    fr = new TH1F(Form("fr_%s_%d_%d", name.c_str(), it, is), "", 100, 4.5, 66);
                    fr->GetXaxis()->SetTitle("p_{T} [GeV]"); fr->GetXaxis()->SetMoreLogLabels();
                }
                fr->SetMinimum(0); fr->SetMaximum(ymax * 1.25 + 1e-6);
                fr->GetYaxis()->SetTitle(ytitle.c_str());
                for (TAxis* ax : {fr->GetXaxis(), fr->GetYaxis()}) { ax->SetLabelFont(43); ax->SetTitleFont(43); ax->SetLabelSize(17); ax->SetTitleSize(18); }
                fr->GetYaxis()->SetTitleOffset(2.4); fr->GetXaxis()->SetTitleOffset(1.3);
                fr->Draw("AXIS");
                for (auto* g : gs) g->Draw(vsCtr ? "P same" : "LP same");
                TLatex t; t.SetNDC(); t.SetTextFont(43); t.SetTextSize(17);
                t.DrawLatex(0.19, 0.93, ("truth " + kTruthTex[it] + ",  " + kStatsTex[is]).c_str());
            }
        lp->cd();
        auto* leg = new TLegend(0.02, 0.50, 0.98, 0.98); leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextFont(43); leg->SetTextSize(18); leg->SetNColumns(3);
        for (int m = 0; m < kNM; ++m) leg->AddEntry(legG[m], kMethTex[m].c_str(), vsCtr ? "P" : "LP");
        leg->Draw();
        const auto bw = PbPbSmooth::BlendWindow();
        TLatex ft; ft.SetNDC(); ft.SetTextFont(43); ft.SetTextSize(17);
        ft.DrawLatex(0.03, 0.38, Form("L_{c}: per-class low-p_{T} fit,  t: blend %.3g-%.4g GeV,  H: high-p_{T} form (A_{c}, s_{c}: levels, #beta: slope),  u = %g GeV/p_{T},  #delta: ordering tolerance",
                                      bw.first, bw.second, PbPbStitch::kPs));
        ft.DrawLatex(0.03, 0.22, "truth T1: MC per-class fits;  truth T2: T1 with the ordered shared-#beta high-p_{T} form (the split H_{c} = A_{c}[1+#beta u] form)");
        ft.DrawLatex(0.03, 0.06, Form("each point: over %d toys, 2 charges, %zu q#upoint#eta bins (0.1 wide), %d centrality classes (centrality plot: per class);  bias: toy-mean error, toy noise subtracted",
                                      A[0][0][0].ntoys, Mu4FineQEta::Ranges().size(), kNC));
        const std::string path = kOut + name + ".png";
        RequireDataArea(path);
        c.SaveAs(path.c_str());
    };
    grid("closure_total_error_vs_pt", "RMS of #varepsilon_{fit} - #varepsilon_{true}", rmsTot, false);
    grid("closure_bias_vs_pt", "bias: RMS of #LT#varepsilon_{fit} - #varepsilon_{true}#GT_{toys} (noise-subtr.)", bias, false);
    grid("closure_high_pt_per_centrality", Form("mean |#varepsilon_{fit} - #varepsilon_{true}|, %.4g-60 GeV", PbPbSmooth::BlendWindow().second),
         [](const Agg& a, int c) { return a.cls_n[c] ? a.cls_mhi[c] / a.cls_n[c] : 0.; }, true);
}
