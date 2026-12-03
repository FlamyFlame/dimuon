// =================================================================================================
// compare_pbpb_mu4_iso_methods.cxx -- §3d of docs/tracking/pbpb_mu4_ctr_isotonic_fit.md: the relaxed-isotonic joint centrality fits
// (fit_pbpb_mu4_ctr_isotonic.cxx) vs the current nominals O (per-class default-form fits) and B (stitch procedure B, smooth10_hi_invpt1),
// all APPLIED (Split::AppliedFit: from the first point of the file's g_ graph, TF1 range, capped at 1), scored on the SAME raw points:
//   D points = per fine class T&P points in Mu4FineQEta::PtEdges(data) (the grouping of O), aligned hists (years summed for 24+25+26)
//   H points = the same in the A/B H grouping (every 3rd pT_bins_60 edge from 9.79 GeV)
// chi2 = sum (eps - y)^2 / sigma^2, sigma = the point's error on the side of the curve (floor 1e-4).
// Metrics per sample (and per class where stated):
//   chi2_H / N_H per class; chi2_D for x < 8 GeV (low-pT preservation) and all x; outliers = (unit, class) with P(chi2_H; N_H) < 0.01;
//   per-unit dchi2_H (method - O) summed over the 6 classes; largest inversion per unit = max_{i<j, 10<=pT<=60} (e_i - e_j), i more
//   central; 6-class spread (max - min) at 30 / 60 GeV; low-pT change = max over pT in [first point, 8 GeV] of |e - e_O| per (unit, class);
//   chi2_D / N for x >= 10 GeV; cap20 / cap60 = class curves whose applied value is 1 (min(eps, 1) active) at 20 / 60 GeV.
// Outputs: plots/pbpb_trigger_efficiency/mu4_fine_q_eta/procedure_comparison_isotonic/
//            iso_comparison.txt, summary_metrics.png, chi2_high_pt_per_centrality.png
// Usage:   root -l -b -q 'compare_pbpb_mu4_iso_methods.cxx+'
// =================================================================================================
#include <fstream>
#include "fit_pbpb_mu4_ctr_isotonic.cxx"

namespace PbPbIsoCmp {
using namespace Split;
const std::string kDA = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/";
const std::string kOut = kDA + "plots/pbpb_trigger_efficiency/mu4_fine_q_eta/procedure_comparison_isotonic/";
const int kNC = 6;
const double kLowMax = 8.0, kInvLo = 10.0, kInvHi = 60.0, kHiD = 10.0;
// inversions are also reported above the blend window (13.24 GeV = PbPbSmooth::BlendWindow().second): there the split methods' applied curve
// is H_c (the ordered model, doc D5); inside [10, 13.24) it inherits the per-class L_c, unordered as in O
const double kInvBlendHi = PbPbSmooth::BlendWindow().second;
// an inversion counts as "> 3 %" above 0.03 + kInvTol: the constrained fits hold delta to ~1e-3 on the penalty grid (finite tau)
const double kInvTol = 1e-3;
// a class curve counts as CAPPED at x when the applied value is 1 (min(eps, 1) active)
const double kCapTol = 1e-9;
const std::vector<double> kCapPts = {20.0, 60.0};
const std::vector<std::string> kSamples = {"data23", "data24", "data25", "data26", "data24_25_26"};
struct Proc { std::string tag, file, tex; Color_t col; Style_t mk; bool drawn; };
const std::vector<Proc>& Procs()
{
    static const std::vector<Proc> v = {
        {"O", std::string("single_mu_effcy_pT_fit_") + Mu4FineQEta::DefaultFormName() + ".root", "O: per-class fit", kBlack, 20, true},
        {"B", "single_mu_effcy_pT_fit_smooth10_hi_invpt1.root", "B: [1-t]L_{c} + t s_{c} H_{0-10%, 10-80%}", kGray + 1, 24, true},
        {"split_inv_free", "single_mu_effcy_pT_fit_iso_split_inv_free.root", "split H_{c} = A_{c}[1+#beta_{c}u], free", kAzure + 1, 25, false},
        {"split_inv_d03", "single_mu_effcy_pT_fit_iso_split_inv_d03.root", "split H_{c} = A_{c}[1+#beta_{c}u], #delta = 3%", kBlue + 1, 21, true},
        {"split_inv_d05", "single_mu_effcy_pT_fit_iso_split_inv_d05.root", "split H_{c} = A_{c}[1+#beta_{c}u], #delta = 5%", kCyan + 2, 26, false},
        {"split_inv_d00", "single_mu_effcy_pT_fit_iso_split_inv_d00.root", "split H_{c} = A_{c}[1+#beta_{c}u], strict", kViolet + 1, 23, true},
        {"split_sb_d03", "single_mu_effcy_pT_fit_iso_split_sb_d03.root", "split H_{c} = A_{c}[1+#beta u], #delta = 3%", kGreen + 2, 22, true},
        {"split_const_d03", "single_mu_effcy_pT_fit_iso_split_const_d03.root", "split H_{c} = A_{c}, #delta = 3%", kOrange + 7, 33, true},
        {"full_free", "single_mu_effcy_pT_fit_iso_full_free.root", "full range, free", kPink + 1, 32, false},
        {"full_d03", "single_mu_effcy_pT_fit_iso_full_d03.root", "full range #varepsilon_{c}, #delta = 3%", kRed + 1, 34, true},
        {"full_d00", "single_mu_effcy_pT_fit_iso_full_d00.root", "full range #varepsilon_{c}, strict", kMagenta + 2, 28, false}};
    return v;
}
std::string Dir(const std::string& s)
{
    return kDA + (s == "data24_25_26" ? std::string("pbpb_2024_2025_2026") : "pbpb_20" + s.substr(4)) + "/trig_eff_fit_form_study_0p1_q_eta/";
}
std::vector<int> Years(const std::string& s) { if (s == "data24_25_26") return {24, 25, 26}; return {std::stoi(s.substr(4))}; }
std::string SampleTex(const std::string& s) { return s == "data24_25_26" ? "2024+25+26" : "20" + s.substr(4); }
double Q(std::vector<double> v, double q) { if (v.empty()) return 0; std::sort(v.begin(), v.end()); return v[std::min(v.size() - 1, (size_t)(q * v.size()))]; }
double Chi2(const TGraphAsymmErrors* g, const TF1* f, const TGraph* gf, double xlo = -1, double xhi = 1e9, int* n = nullptr)
{
    double c = 0;
    for (int i = 0; i < g->GetN(); ++i) {
        const double x = g->GetX()[i], y = g->GetY()[i];
        if (x < xlo || x >= xhi) continue;
        const double F = AppliedFit(f, gf, x), e = std::max(F > y ? g->GetErrorYhigh(i) : g->GetErrorYlow(i), 1e-4);
        c += (F - y) * (F - y) / (e * e);
        if (n) ++*n;
    }
    return c;
}
struct Acc {   // per sample x proc
    double c2H[kNC] = {}, c2Dlo = 0, c2D = 0, c2Dhi = 0; int nH[kNC] = {}, nDlo = 0, nD = 0, nDhi = 0, nout = 0, nout_ctr[kNC] = {};
    int ncap[2] = {};   // class curves capped at 1 at kCapPts
    std::vector<double> inv, invHi, sp30, sp60, dlow, dchiU;
};
}  // namespace PbPbIsoCmp

void compare_pbpb_mu4_iso_methods()
{
    using namespace PbPbIsoCmp;
    gROOT->SetBatch(kTRUE); gStyle->SetOptStat(0); gStyle->SetOptTitle(0);
    gSystem->mkdir(kOut.c_str(), kTRUE);
    RequireDataArea(kOut);
    const auto& P = Procs();
    const int NP = (int)P.size(), NS = (int)kSamples.size();
    const auto& qr = Mu4FineQEta::Ranges();
    const auto dE = Mu4FineQEta::PtEdges(true);
    const auto hE = PbPbStitch::HighPtEdges();
    const std::vector<std::string> sg = {"sign1", "sign2"};
    std::vector<DrCorrCtrBin> cb;
    std::vector<std::string> ctrTex;
    for (int ib = 0; ib < kNC; ++ib) { cb.push_back(GetDrCorrCtrBin(ib, 24)); ctrTex.push_back(Form("%d-%d%%", cb[ib].lo, cb[ib].hi)); }
    std::vector<std::vector<Acc>> A(NS, std::vector<Acc>(NP));

    for (int is = 0; is < NS; ++is) {
        const std::string& S = kSamples[is];
        std::vector<TFile*> fp;
        for (const auto& p : P) {
            TFile* f = Open(Dir(S) + p.file);
            auto* n = dynamic_cast<TNamed*>(f->Get("sample"));
            if (!n || std::string(n->GetTitle()) != S) throw std::runtime_error("sample mismatch in " + p.file);
            fp.push_back(f);
        }
        std::vector<TFile*> fin;
        for (int y : Years(S)) fin.push_back(Open(kDA + Form("pbpb_20%d/histograms_real_pairs_pbpb_20%d_single_mu4_coarse_q_eta_bin_qeta_fid_unrebinned_q_eta.root", y, y)));
        for (int ic = 0; ic < 2; ++ic) {
            std::vector<TH2*> hn(kNC), hd(kNC);
            for (int ib = 0; ib < kNC; ++ib)
                for (int t = 0; t < 2; ++t) {
                    TH2* h = nullptr;
                    for (TFile* f : fin) {
                        TH2* x = Get<TH2>(f, "h_pt2nd_vs_q_eta2nd" + cb[ib].tag + "_" + sg[ic] + (t ? "_mu4_sepr" : "_2mu4_sepr"));
                        if (!h) { h = (TH2*)x->Clone(Form("c_%d_%d_%d_%d", is, ic, ib, t)); h->SetDirectory(nullptr); }
                        else if (!h->Add(x)) throw std::runtime_error(std::string("cannot add ") + x->GetName());
                    }
                    Mu4FineQEta::RequireAlignedQEta(h, "compare_pbpb_mu4_iso_methods");
                    (t ? hd : hn)[ib] = h;
                }
            for (const auto& r : qr) {
                std::unique_ptr<TGraphAsymmErrors> gD[kNC], gH[kNC];
                std::string fb[kNC];
                for (int ib = 0; ib < kNC; ++ib) {
                    fb[ib] = "pt2nd_vs_q_eta2nd" + cb[ib].tag + "_" + sg[ic] + "_2mu4_sepr_py_" + pairToSuffix(r) + "_divided";
                    gD[ib].reset(Mu4FineQEta::MakeGraph(hn[ib], hd[ib], r, dE, "cD_" + fb[ib]));
                    gH[ib].reset(Mu4FineQEta::MakeGraph(hn[ib], hd[ib], r, hE, "cH_" + fb[ib]));
                }
                double c2HO = 0;
                // O's applied curves below 8 GeV (reference of the low-pT change), read once per unit
                std::vector<std::vector<std::pair<double, double>>> lowO(kNC);
                for (int ib = 0; ib < kNC; ++ib) {
                    TF1* fO = Get<TF1>(fp[0], "f_" + fb[ib]); TGraph* gO = Get<TGraphAsymmErrors>(fp[0], "g_" + fb[ib]);
                    for (double x = Mu4FineQEta::FitEvalMin(fO, gO); x <= kLowMax; x *= 1.01) lowO[ib].push_back({x, AppliedFit(fO, gO, x)});
                }
                for (int p = 0; p < NP; ++p) {
                    TF1* f[kNC]; TGraph* gf[kNC];
                    for (int ib = 0; ib < kNC; ++ib) { f[ib] = Get<TF1>(fp[p], "f_" + fb[ib]); gf[ib] = Get<TGraphAsymmErrors>(fp[p], "g_" + fb[ib]); }
                    Acc& a = A[is][p];
                    double c2Hu = 0;
                    for (int ib = 0; ib < kNC; ++ib) {
                        int nH = 0;
                        const double cH = Chi2(gH[ib].get(), f[ib], gf[ib], -1, 1e9, &nH);
                        a.c2H[ib] += cH; a.nH[ib] += nH; c2Hu += cH;
                        if (nH > 0 && TMath::Prob(cH, nH) < 0.01) { ++a.nout; ++a.nout_ctr[ib]; }
                        a.c2Dlo += Chi2(gD[ib].get(), f[ib], gf[ib], -1, kLowMax, &a.nDlo);
                        a.c2D += Chi2(gD[ib].get(), f[ib], gf[ib], -1, 1e9, &a.nD);
                        a.c2Dhi += Chi2(gD[ib].get(), f[ib], gf[ib], kHiD, 1e9, &a.nDhi);
                        for (size_t k = 0; k < kCapPts.size(); ++k) a.ncap[k] += AppliedFit(f[ib], gf[ib], kCapPts[k]) >= 1.0 - kCapTol;
                        // low-pT change vs O
                        double dl = 0;
                        for (const auto& xo : lowO[ib]) dl = std::max(dl, std::fabs(AppliedFit(f[ib], gf[ib], xo.first) - xo.second));
                        a.dlow.push_back(dl);
                    }
                    if (p == 0) c2HO = c2Hu;
                    a.dchiU.push_back(c2Hu - c2HO);
                    double inv = -1, invHi = -1;
                    for (double x = kInvLo; x <= kInvHi * 1.0001; x *= 1.02)
                        for (int i = 0; i < kNC; ++i) for (int j = i + 1; j < kNC; ++j) {
                            const double d = AppliedFit(f[i], gf[i], x) - AppliedFit(f[j], gf[j], x);
                            inv = std::max(inv, d);
                            if (x >= kInvBlendHi) invHi = std::max(invHi, d);
                        }
                    a.inv.push_back(inv); a.invHi.push_back(invHi);
                    double lo30 = 9, hi30 = -9, lo60 = 9, hi60 = -9;
                    for (int ib = 0; ib < kNC; ++ib) {
                        const double v30 = AppliedFit(f[ib], gf[ib], 30.), v60 = AppliedFit(f[ib], gf[ib], 60.);
                        lo30 = std::min(lo30, v30); hi30 = std::max(hi30, v30); lo60 = std::min(lo60, v60); hi60 = std::max(hi60, v60);
                    }
                    a.sp30.push_back(hi30 - lo30); a.sp60.push_back(hi60 - lo60);
                }
            }
        }
        for (TFile* f : fp) f->Close();
        for (TFile* f : fin) f->Close();
    }

    // ---- table
    const std::string tp = kOut + "iso_comparison.txt";
    FILE* out = fopen(tp.c_str(), "w");
    if (!out) throw std::runtime_error("cannot write " + tp);
    fprintf(out, "# docs/tracking/pbpb_mu4_ctr_isotonic_fit.md §3d. All curves APPLIED. H = H-grouping points >= 9.79 GeV; D = PtEdges(data) points.\n");
    fprintf(out, "# chi2H/N = summed over the 6 classes; out = (unit, class) with P(chi2_H; N_H) < 0.01 (of 528); dchiU = per-unit chi2_H(proc) - chi2_H(O), 6 classes summed\n");
    fprintf(out, "# inv = per-unit max_{i<j, 10-60 GeV} (e_i - e_j), i more central; f>3%% / f>5%% = fraction of the 88 units with inv > 0.03 / 0.05 (+ %g tolerance)\n", kInvTol);
    fprintf(out, "# invHi = the same for %.4g-60 GeV only (above the split blend window); f>3%% (hi) = fraction of units with invHi > 0.03 (+ tolerance)\n", kInvBlendHi);
    fprintf(out, "# low = max |e - e_O| below 8 GeV per (unit, class); cap20 / cap60 = class curves (of 528) whose applied value is 1 (capped) at 20 / 60 GeV\n");
    fprintf(out, "# sample proc  chi2H/N  out | chi2D(<8)/N chi2D(>=10)/N chi2D/N | dchiU med/90%% | inv med/90%%/max f>3%% f>5%% | spread30 med/90%% spread60 med/90%% | low med/90%%/max | cap20 cap60 | invHi med/90%%/max f>3%%(hi)\n");
    for (int is = 0; is < NS; ++is) {
        for (int p = 0; p < NP; ++p) {
            const Acc& a = A[is][p];
            double c = 0; int n = 0;
            for (int ib = 0; ib < kNC; ++ib) { c += a.c2H[ib]; n += a.nH[ib]; }
            int f3 = 0, f5 = 0;
            for (double v : a.inv) { f3 += v > 0.03 + kInvTol; f5 += v > 0.05 + kInvTol; }
            int f3h = 0;
            for (double v : a.invHi) f3h += v > 0.03 + kInvTol;
            fprintf(out, "%-12s %-16s %6.3f %3d | %6.3f %6.3f %6.3f | %+7.2f %+7.2f | %.3f %.3f %.3f %.2f %.2f | %.3f %.3f %.3f %.3f | %.4f %.4f %.4f | %3d %3d | %.3f %.3f %.3f %.2f\n", kSamples[is].c_str(),
                    P[p].tag.c_str(), c / n, a.nout, a.c2Dlo / a.nDlo, a.c2Dhi / a.nDhi, a.c2D / a.nD, Q(a.dchiU, .5), Q(a.dchiU, .9), Q(a.inv, .5), Q(a.inv, .9), Q(a.inv, 1.),
                    f3 / double(a.inv.size()), f5 / double(a.inv.size()), Q(a.sp30, .5), Q(a.sp30, .9), Q(a.sp60, .5), Q(a.sp60, .9), Q(a.dlow, .5), Q(a.dlow, .9), Q(a.dlow, 1.), a.ncap[0], a.ncap[1], Q(a.invHi, .5), Q(a.invHi, .9), Q(a.invHi, 1.), f3h / double(a.invHi.size()));
        }
        fprintf(out, "# %s per class chi2H/N_H (outliers):", kSamples[is].c_str());
        for (int ib = 0; ib < kNC; ++ib) fprintf(out, " %s", ctrTex[ib].c_str());
        fprintf(out, "\n");
        for (int p = 0; p < NP; ++p) {
            fprintf(out, "%-12s %-16s", kSamples[is].c_str(), P[p].tag.c_str());
            for (int ib = 0; ib < kNC; ++ib) fprintf(out, "  %.3f (%2d)", A[is][p].c2H[ib] / A[is][p].nH[ib], A[is][p].nout_ctr[ib]);
            fprintf(out, "\n");
        }
    }
    fclose(out);
    std::cout << std::ifstream(tp).rdbuf() << std::endl;

    // ---- plots (drawn procedures only)
    std::vector<int> dr;
    for (int p = 0; p < NP; ++p) if (P[p].drawn) dr.push_back(p);
    auto styleFrame = [](TH1* fr) {
        for (TAxis* ax : {fr->GetXaxis(), fr->GetYaxis()}) { ax->SetLabelFont(43); ax->SetTitleFont(43); ax->SetLabelSize(18); ax->SetTitleSize(19); }
        fr->GetXaxis()->SetLabelSize(20); fr->GetYaxis()->SetTitleOffset(1.7); fr->GetXaxis()->SetTitleOffset(1.3);
    };
    auto legendPad = [&](TVirtualPad* pad) {
        pad->cd();
        auto* leg = new TLegend(0.03, 0.05, 0.98, 0.97); leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextFont(43); leg->SetTextSize(18);
        for (int p : dr) {
            auto* g = new TGraph(1); g->SetMarkerStyle(P[p].mk); g->SetMarkerColor(P[p].col); g->SetMarkerSize(1.6);
            leg->AddEntry(g, P[p].tex.c_str(), "P");
        }
        leg->AddEntry((TObject*)nullptr, "split: [1-t] L_{c} + t H_{c},  t: blend 8-13.24 GeV,  u = 10 GeV/p_{T}", "");
        leg->AddEntry((TObject*)nullptr, "ordering: H_{j} (full: #varepsilon_{j}) #geq H_{i} - #delta,  j more peripheral", "");
        leg->Draw();
    };
    // (a) summary metrics vs sample
    {
        struct Metric { std::string ytitle; std::function<double(const Acc&)> v; };
        const std::vector<Metric> M = {
            {"#chi^{2} / N,  p_{T} #geq 9.79 GeV points", [](const Acc& a) { double c = 0; int n = 0; for (int i = 0; i < kNC; ++i) { c += a.c2H[i]; n += a.nH[i]; } return c / n; }},
            {"N(unit, class) with P(#chi^{2}) < 0.01, of 528", [](const Acc& a) { return (double)a.nout; }},
            {"#chi^{2} / N,  p_{T} < 8 GeV points", [](const Acc& a) { return a.c2Dlo / a.nDlo; }},
            {"units with inversion > 3%, 10-60 GeV (fraction)", [](const Acc& a) { int f = 0; for (double v : a.inv) f += v > 0.03 + kInvTol; return f / double(a.inv.size()); }},
            {"units with inversion > 3%, 13.24-60 GeV (fraction)", [](const Acc& a) { int f = 0; for (double v : a.invHi) f += v > 0.03 + kInvTol; return f / double(a.invHi.size()); }},
            {"median 6-class spread at 60 GeV", [](const Acc& a) { return Q(a.sp60, .5); }},
            {"class curves capped at 1 at 60 GeV", [](const Acc& a) { return (double)a.ncap[1]; }}};
        const int npan = (int)M.size() + 1, ncol = (int)std::ceil(std::sqrt((double)npan)), nrow = (int)std::ceil(npan / (double)ncol);
        TCanvas c("c_sum", "", 620 * ncol, 480 * nrow);
        c.Divide(ncol, nrow);
        for (size_t k = 0; k < M.size(); ++k) {
            c.cd(k + 1);
            gPad->SetMargin(0.17, 0.03, 0.13, 0.05); gPad->SetTicks(1, 1);
            double ymax = 0;
            for (int is = 0; is < NS; ++is) for (int p : dr) ymax = std::max(ymax, M[k].v(A[is][p]));
            auto* fr = new TH1F(Form("frs_%zu", k), "", NS, 0, NS);
            for (int is = 0; is < NS; ++is) fr->GetXaxis()->SetBinLabel(is + 1, SampleTex(kSamples[is]).c_str());
            fr->SetMinimum(0); fr->SetMaximum(ymax * 1.15 + 1e-9);
            fr->GetYaxis()->SetTitle(M[k].ytitle.c_str()); fr->GetXaxis()->SetTitle("Pb+Pb data");
            styleFrame(fr); fr->GetXaxis()->LabelsOption("h"); fr->GetXaxis()->SetLabelSize(16); fr->Draw("AXIS");
            for (size_t q = 0; q < dr.size(); ++q) {
                auto* g = new TGraph();
                for (int is = 0; is < NS; ++is) g->SetPoint(is, is + 0.5 + 0.7 * ((q + 0.5) / dr.size() - 0.5), M[k].v(A[is][dr[q]]));
                g->SetMarkerStyle(P[dr[q]].mk); g->SetMarkerColor(P[dr[q]].col); g->SetMarkerSize(1.4);
                g->Draw("P same");
            }
        }
        legendPad(c.cd(npan));
        const std::string path = kOut + "summary_metrics.png";
        RequireDataArea(path);
        c.SaveAs(path.c_str());
    }
    // (b) chi2_H / N_H per centrality class, one panel per sample
    {
        const int npan = NS + 1, ncol = (int)std::ceil(std::sqrt((double)npan)), nrow = (int)std::ceil(npan / (double)ncol);
        TCanvas c("c_ctr", "", 620 * ncol, 480 * nrow);
        c.Divide(ncol, nrow);
        for (int is = 0; is < NS; ++is) {
            c.cd(is + 1);
            gPad->SetMargin(0.15, 0.03, 0.13, 0.08); gPad->SetTicks(1, 1);
            double ymax = 1;
            for (int p : dr) for (int ib = 0; ib < kNC; ++ib) ymax = std::max(ymax, A[is][p].c2H[ib] / A[is][p].nH[ib]);
            auto* fr = new TH1F(Form("frc_%d", is), "", kNC, 0, kNC);
            for (int ib = 0; ib < kNC; ++ib) fr->GetXaxis()->SetBinLabel(ib + 1, ctrTex[ib].c_str());
            fr->SetMinimum(0); fr->SetMaximum(ymax * 1.25);
            fr->GetYaxis()->SetTitle("#chi^{2} / N,  p_{T} #geq 9.79 GeV points"); fr->GetXaxis()->SetTitle("centrality");
            styleFrame(fr); fr->Draw("AXIS");
            auto* l1 = new TLine(0, 1, kNC, 1); l1->SetLineStyle(2); l1->SetLineColor(kGray + 2); l1->Draw();
            for (size_t q = 0; q < dr.size(); ++q) {
                auto* g = new TGraph();
                for (int ib = 0; ib < kNC; ++ib) g->SetPoint(ib, ib + 0.5 + 0.7 * ((q + 0.5) / dr.size() - 0.5), A[is][dr[q]].c2H[ib] / A[is][dr[q]].nH[ib]);
                g->SetMarkerStyle(P[dr[q]].mk); g->SetMarkerColor(P[dr[q]].col); g->SetMarkerSize(1.4);
                g->Draw("P same");
            }
            TLatex t; t.SetNDC(); t.SetTextFont(43); t.SetTextSize(20);
            t.DrawLatex(0.18, 0.86, ("Pb+Pb " + SampleTex(kSamples[is]) + " data, mu4").c_str());
        }
        legendPad(c.cd(npan));
        const std::string path = kOut + "chi2_high_pt_per_centrality.png";
        RequireDataArea(path);
        c.SaveAs(path.c_str());
    }
}
