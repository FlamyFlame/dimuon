// =================================================================================================
// compare_pbpb_mu4_ctr_procedures.cxx -- D7 of docs/tracking/pbpb_mu4_highpt_coarse_ctr_stitch.md: three Pb+Pb data mu4 efficiency
// procedures per fine centrality class c, scored against the SAME raw points:
//   O  original per-class default-form fit L_c                     (single_mu_effcy_pT_fit_<default form>.root)
//   A  anchor stitch at 10 GeV to the coarse-class H_C             (single_mu_effcy_pT_fit_stitch10_hi_invpt1.root)
//   B  C^1 blend (8-13.24 GeV) into s_c H_C (s_c per class)        (single_mu_effcy_pT_fit_smooth10_hi_invpt1.root)
// Raw points = per fine class T&P num/den in Mu4FineQEta::PtEdges(data) x 0.1 q*eta (the grouping of O's fits), from the
// `_qeta_fid_unrebinned_q_eta` hists (q*eta axis aligned, R1), summed over years for data24_25_26. Each procedure applied as the
// analysis applies it (Split::AppliedFit: from the first measured point, capped at 1).
// Per sample x class, summed over charge, 0.1 q*eta and pT points:  chi2 = sum (eps - y)^2 / sigma^2, sigma = the point's error on the
// side of the curve (floor 1e-4); for all points and for points with x >= 10 GeV; N = number of points.
// Plus the 6-class spread (max - min of eps over classes) at 30 / 60 GeV, median / 90 % / max over (charge, q*eta).
// NOTE the raw chi2 counts no fitted parameters (O: 6 per unit fitted to these events; B: one s_c per unit) -> read it with D8:
// D8 NESTED HIGH-pT TESTS per sample x class on the s_c points (H grouping >= 9.79 GeV, aligned hists), curves capped at 1 as applied,
// sigma on the side of the curve: A = k_c H_C (ndf N), B = s_c H_C (ndf N - 1/unit), F = free H form per fine class (ndf N - 2/unit).
// dchi2(A-B) ~ chi2(n_units) if A's anchored level is right; dchi2(B-F) ~ chi2(n_units) if the high-pT SHAPE is centrality-
// independent within the coarse class. Calibration c = chi2/ndf of the coarse H fits of that sample (BayesDivide error scale).
// Outputs: plots/pbpb_trigger_efficiency/mu4_fine_q_eta/procedure_comparison/chi2_per_centrality.txt (raw table + nested tests)
//          .../high_pt_nested_chi2_ndf_per_centrality.png  (A / B / F chi2/ndf per class, one panel per sample, calibration line)
//          .../spread_6class_60gev.png                     (O / A / B median and 90 % of the 6-class spread at 60 GeV per sample)
// Usage:   root -l -b -q 'compare_pbpb_mu4_ctr_procedures.cxx+'
// =================================================================================================
#include <fstream>
#include <Math/Factory.h>
#include <Math/Functor.h>
#include <Math/Minimizer.h>
#include "fit_pbpb_mu4_highpt_stitch.cxx"   // Split (drawing, AppliedFit), PbPbStitch (MakeH / FitH / HForms)

namespace PbPbCmp {
using namespace Split;
const std::string kDA = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/";
const std::string kOut = kDA + "plots/pbpb_trigger_efficiency/mu4_fine_q_eta/procedure_comparison/";
const double kHiPt = 10.0;   // "high pT" region = points with mean pT >= the stitch point p_s
const int kNCtr = 6, kNProc = 3;
const std::vector<std::string> kSamples = {"data23", "data24", "data25", "data26", "data24_25_26"};
const std::vector<std::string> kProcTag = {"O", "A", "B"};
const std::vector<std::string> kProcTex = {"original per-class fit", "anchor stitch at 10 GeV", "smoothed: blend + per-class s_{c}"};
const std::vector<Color_t> kProcCol = {kBlack, kBlue + 1, kRed + 1};
const std::vector<Style_t> kProcMk = {20, 21, 22};
std::vector<int> Years(const std::string& s) { if (s == "data24_25_26") return {24, 25, 26}; return {std::stoi(s.substr(4))}; }
std::string Dir(const std::string& s)
{
    return kDA + (s == "data24_25_26" ? std::string("pbpb_2024_2025_2026") : "pbpb_20" + s.substr(4)) + "/trig_eff_fit_form_study_0p1_q_eta/";
}
TFile* OpenFit(const std::string& s, const std::string& file)
{
    TFile* f = Open(Dir(s) + file);
    auto* n = dynamic_cast<TNamed*>(f->Get("sample"));
    if (!n || std::string(n->GetTitle()) != s) throw std::runtime_error("compare_pbpb_mu4_ctr_procedures: sample mismatch in " + file);
    return f;
}
struct Acc { double c2 = 0, c2hi = 0; int n = 0, nhi = 0; };
struct Nest { double cA = 0, cB = 0, cF = 0; int n = 0, units = 0; };
struct Homog { double d = 0; int dof = 0, units = 0; };
struct HomUnit { size_t is; int kC, ic; std::pair<float, float> r; double d; std::vector<double> bfree; double bJ; };   // per COARSE class: dchi2(common shape - per-class shape)
// chi2 of a curve AS APPLIED (capped at 1): sigma = the point's error on the side of the curve, floor 1e-4. Capping matters: a y = 1
// point has zero upper error, so an uncapped curve above 1 would be divided by the floor (the fits themselves skip zero-error points).
template <class Fn> double Chi2(const TGraphAsymmErrors* g, Fn f)
{
    double c = 0;
    for (int i = 0; i < g->GetN(); ++i) {
        const double x = g->GetX()[i], y = g->GetY()[i], F = std::min(f(x), 1.0);
        const double e = std::max(F > y ? g->GetErrorYhigh(i) : g->GetErrorYlow(i), 1e-4);
        c += (F - y) * (F - y) / (e * e);
    }
    return c;
}
// H = P [1 + b (10 GeV / pT)] (hi_invpt1) with per-class levels P_c and either one common b (joint) or per-class b (free);
// minimised on the SAME capped side-of-curve chi2 (Minuit2, several starts, best kept). Returns the minimum chi2.
double MinChi2(const std::vector<const TGraphAsymmErrors*>& gs, const std::vector<std::vector<double>>& starts, bool commonB,
               std::vector<double>* best_par = nullptr)
{
    const int n = (int)gs.size(), np = commonB ? n + 1 : 2 * n;
    auto fcn = [&](const double* p) {
        double c = 0;
        for (int k = 0; k < n; ++k) {
            const double P = p[k], b = commonB ? p[n] : p[n + k];
            c += Chi2(gs[k], [&](double x) { return P * (1.0 + b * (10.0 / x)); });
        }
        return c;
    };
    ROOT::Math::Functor F(fcn, np);
    double best = 1e300;
    for (const auto& st : starts) {
        if (fcn(st.data()) < best) { best = fcn(st.data()); if (best_par) best_par->assign(st.begin(), st.end()); }   // the start itself (nesting)
        std::unique_ptr<ROOT::Math::Minimizer> m(ROOT::Math::Factory::CreateMinimizer("Minuit2", "Migrad"));
        m->SetPrintLevel(-1); m->SetMaxFunctionCalls(20000); m->SetTolerance(1e-3);
        m->SetFunction(F);
        for (int i = 0; i < np; ++i) {
            const bool isP = i < n;
            m->SetLimitedVariable(i, Form("p%d", i), st[i], 0.01, isP ? 0.3 : -1.0, isP ? 1.2 : 1.0);
        }
        m->Minimize();
        if (fcn(m->X()) < best) { best = fcn(m->X()); if (best_par) best_par->assign(m->X(), m->X() + np); }
    }
    return best;
}
double Q(std::vector<double> v, double q) { if (v.empty()) return 0; std::sort(v.begin(), v.end()); return v[std::min(v.size() - 1, (size_t)(q * v.size()))]; }
}  // namespace PbPbCmp

void compare_pbpb_mu4_ctr_procedures()
{
    using namespace PbPbCmp;
    gROOT->SetBatch(kTRUE); gStyle->SetOptStat(0); gStyle->SetOptTitle(0);
    gSystem->mkdir(kOut.c_str(), kTRUE);
    RequireDataArea(kOut);
    FILE* out = fopen((kOut + "chi2_per_centrality.txt").c_str(), "w");
    if (!out) throw std::runtime_error("cannot write the table");
    fprintf(out, "# D7 (docs/tracking/pbpb_mu4_highpt_coarse_ctr_stitch.md): chi2 = sum over charge x 0.1 q*eta x pT points of (eps_applied - y)^2/sigma^2\n");
    fprintf(out, "# O = original per-class fit, A = anchor stitch at 10 GeV, B = blend 8-13.24 GeV into s_c H_C. hi = points with mean pT >= %g GeV.\n", kHiPt);
    fprintf(out, "# sample ctr  N_all  chi2_all(O A B)  N_hi  chi2_hi(O A B)\n");
    const auto& qr = Mu4FineQEta::Ranges();
    const auto edges = Mu4FineQEta::PtEdges(true);
    const std::vector<std::string> sg = {"sign1", "sign2"};
    std::vector<DrCorrCtrBin> cb;
    std::vector<std::string> ctrTex;
    for (int ib = 0; ib < kNCtr; ++ib) { cb.push_back(GetDrCorrCtrBin(ib, 24)); ctrTex.push_back(Form("%d-%d%%", cb[ib].lo, cb[ib].hi)); }
    // [sample][proc][ctr]
    std::vector<std::vector<std::vector<Acc>>> R(kSamples.size(), std::vector<std::vector<Acc>>(kNProc, std::vector<Acc>(kNCtr)));
    std::vector<std::string> spreadLines;
    std::vector<std::vector<Nest>> NR(kSamples.size(), std::vector<Nest>(kNCtr));
    std::vector<std::vector<Homog>> HG(kSamples.size(), std::vector<Homog>(2));
    std::vector<HomUnit> HU;   // per-unit homogeneity dchi2, for the driver listing
    double sFitMin = -1;   // lower edge of the s_c points, from the smooth files (must agree across samples)
    std::vector<double> calib(kSamples.size(), 0.);
    std::vector<std::vector<double>> sp60med(kSamples.size(), std::vector<double>(kNProc)), sp60q90 = sp60med;
    for (size_t is = 0; is < kSamples.size(); ++is) {
        const std::string& S = kSamples[is];
        TFile* fp[kNProc] = {OpenFit(S, "single_mu_effcy_pT_fit_" + std::string(Mu4FineQEta::DefaultFormName()) + ".root"),
                             OpenFit(S, "single_mu_effcy_pT_fit_stitch10_hi_invpt1.root"), OpenFit(S, "single_mu_effcy_pT_fit_smooth10_hi_invpt1.root")};
        std::vector<TFile*> fin;
        for (int y : Years(S)) fin.push_back(Open(kDA + Form("pbpb_20%d/histograms_real_pairs_pbpb_20%d_single_mu4_coarse_q_eta_bin_qeta_fid_unrebinned_q_eta.root", y, y)));
        std::vector<double> sp30[kNProc], sp60[kNProc];
        for (int ic = 0; ic < 2; ++ic) {
            std::vector<TH2*> hn(kNCtr), hd(kNCtr);
            for (int ib = 0; ib < kNCtr; ++ib)
                for (int t = 0; t < 2; ++t) {
                    TH2* h = nullptr;
                    for (TFile* f : fin) {
                        TH2* x = Get<TH2>(f, "h_pt2nd_vs_q_eta2nd" + cb[ib].tag + "_" + sg[ic] + (t ? "_mu4_sepr" : "_2mu4_sepr"));
                        if (!h) { h = (TH2*)x->Clone(Form("c_%zu_%d_%d_%d", is, ic, ib, t)); h->SetDirectory(nullptr); }
                        else if (!h->Add(x)) throw std::runtime_error(std::string("cannot add ") + x->GetName());
                    }
                    Mu4FineQEta::RequireAlignedQEta(h, "compare_pbpb_mu4_ctr_procedures");
                    (t ? hd : hn)[ib] = h;
                }
            for (const auto& r : qr) {
                double e30[kNProc][2], e60[kNProc][2];
                for (int p = 0; p < kNProc; ++p) { e30[p][0] = e60[p][0] = 1e9; e30[p][1] = e60[p][1] = -1e9; }
                for (int ib = 0; ib < kNCtr; ++ib) {
                    const std::string fb = "pt2nd_vs_q_eta2nd" + cb[ib].tag + "_" + sg[ic] + "_2mu4_sepr_py_" + pairToSuffix(r) + "_divided";
                    std::unique_ptr<TGraphAsymmErrors> g(Mu4FineQEta::MakeGraph(hn[ib], hd[ib], r, edges, "ge_" + fb));
                    for (int p = 0; p < kNProc; ++p) {
                        TF1* f = Get<TF1>(fp[p], "f_" + fb);
                        // applied from the first point of the class's own fitted graph (as the analysis), identical for O/A/B
                        TGraphAsymmErrors* gfit = Get<TGraphAsymmErrors>(fp[p], "g_" + fb);
                        Acc& a = R[is][p][ib];
                        for (int i = 0; i < g->GetN(); ++i) {
                            const double x = g->GetX()[i], y = g->GetY()[i], F = AppliedFit(f, gfit, x);
                            const double e = std::max(F > y ? g->GetErrorYhigh(i) : g->GetErrorYlow(i), 1e-4), c = (F - y) * (F - y) / (e * e);
                            a.c2 += c; ++a.n;
                            if (x >= kHiPt) { a.c2hi += c; ++a.nhi; }
                        }
                        const double v30 = AppliedFit(f, gfit, 30.), v60 = AppliedFit(f, gfit, 60.);
                        e30[p][0] = std::min(e30[p][0], v30); e30[p][1] = std::max(e30[p][1], v30);
                        e60[p][0] = std::min(e60[p][0], v60); e60[p][1] = std::max(e60[p][1], v60);
                    }
                }
                for (int p = 0; p < kNProc; ++p) { sp30[p].push_back(e30[p][1] - e30[p][0]); sp60[p].push_back(e60[p][1] - e60[p][0]); }
            }
        }
        for (int ib = 0; ib < kNCtr; ++ib) {
            const auto& O = R[is][0][ib]; const auto& A = R[is][1][ib]; const auto& B = R[is][2][ib];
            if (O.n != A.n || O.n != B.n) throw std::runtime_error("point counts differ between procedures");
            fprintf(out, "%-12s %-6s %5d  %8.1f %8.1f %8.1f  %4d  %8.1f %8.1f %8.1f\n", S.c_str(), ctrTex[ib].c_str(), O.n, O.c2, A.c2, B.c2, O.nhi, O.c2hi, A.c2hi, B.c2hi);
        }
        for (int p = 0; p < kNProc; ++p) { sp60med[is][p] = Q(sp60[p], .5); sp60q90[is][p] = Q(sp60[p], .9); }
        // ---- D8 nested high-pT tests
        {
            TFile* fB = fp[2];
            const double sm = std::stod(Get<TNamed>(fB, "s_fit_min_pt")->GetTitle());
            if (sFitMin > 0 && std::fabs(sm - sFitMin) > 1e-9) throw std::runtime_error("s_fit_min_pt differs between samples");
            sFitMin = sm;
            const PbPbStitch::HForm& hf = PbPbStitch::HForms().at(0);
            if (hf.tag != "hi_invpt1") throw std::runtime_error("nested test expects hi_invpt1 first");
            double cc = 0; int cn = 0;
            const std::vector<std::string> ctags = {"_ctr0_10", "_ctr10_80"};
            for (int ic = 0; ic < 2; ++ic)
                for (const auto& r : qr)
                    for (int kC = 0; kC < 2; ++kC) {
                        const std::string hb = "pt2nd_vs_q_eta2nd" + ctags[kC] + "_" + sg[ic] + "_2mu4_sepr_py_" + pairToSuffix(r) + "_divided";
                        TGraphAsymmErrors* gH = Get<TGraphAsymmErrors>(fp[1], "gH_" + hb);
                        TF1* H = Get<TF1>(fB, "fH_" + hb);
                        cc += Chi2(gH, [&](double x) { return H->Eval(x); }); cn += gH->GetN() - hf.npar;   // calibration: the coarse fits
                        const double PC = H->GetParameter(0), bC = H->GetParameter(1);
                        std::vector<const TGraphAsymmErrors*> gs;
                        std::vector<double> sc, cBv;
                        std::vector<int> ibs;
                        for (int ib = 0; ib < kNCtr; ++ib) {
                            if ((cb[ib].hi <= 10) != (kC == 0)) continue;
                            const std::string fb = "pt2nd_vs_q_eta2nd" + cb[ib].tag + "_" + sg[ic] + "_2mu4_sepr_py_" + pairToSuffix(r) + "_divided";
                            TGraphAsymmErrors* g = Get<TGraphAsymmErrors>(fB, "gS_" + fb);
                            TF1* fA = Get<TF1>(fp[1], "f_" + fb);
                            const double kc = fA->GetParameter(fA->GetNpar() - 1), s = Get<TF1>(fB, "fS_" + fb)->GetParameter(0);
                            Nest& nr = NR[is][ib];
                            const double cA = Chi2(g, [&](double x) { return kc * H->Eval(x); });
                            const double cB = Chi2(g, [&](double x) { return s * H->Eval(x); });
                            nr.cA += cA; nr.cB += cB; nr.n += g->GetN(); ++nr.units;
                            gs.push_back(g); sc.push_back(s); cBv.push_back(cB); ibs.push_back(ib);
                        }
                        // joint: per-class level, ONE shape b (started from B: P_c = s_c P_C, b = b_C) -> nests B
                        std::vector<double> stJ;
                        for (double s : sc) stJ.push_back(s * PC);
                        stJ.push_back(bC);
                        std::vector<double> pJ;
                        const double cJ = MinChi2(gs, {stJ}, true, &pJ);
                        // free: per-class level AND shape, started from B and from the joint solution's levels -> nests the joint
                        double cFsum = 0;
                        std::vector<double> bfree;
                        for (size_t k = 0; k < gs.size(); ++k) {
                            std::vector<double> pF;
                            const double cFfit = MinChi2({gs[k]}, {{sc[k] * PC, bC}, {pJ[k], pJ.back()}, {sc[k] * PC, 0.0}}, false, &pF);
                            const double cF = std::min(cBv[k], cFfit);
                            bfree.push_back(cFfit <= cBv[k] ? pF[1] : bC);
                            NR[is][ibs[k]].cF += cF; cFsum += cF;
                        }
                        HU.push_back({is, kC, ic, r, std::max(0.0, cJ - cFsum), bfree, pJ.back()});
                        Homog& h = HG[is][kC];
                        h.d += std::max(0.0, cJ - cFsum); h.dof += (int)gs.size() - 1; ++h.units;
                    }
            calib[is] = cn > 0 ? cc / cn : 0.;
        }
        for (int p = 0; p < kNProc; ++p)
            spreadLines.push_back(Form("%-12s %s  spread30 %.3f/%.3f/%.3f  spread60 %.3f/%.3f/%.3f", S.c_str(), kProcTag[p].c_str(), Q(sp30[p], .5), Q(sp30[p], .9),
                                       Q(sp30[p], 1.), Q(sp60[p], .5), Q(sp60[p], .9), Q(sp60[p], 1.)));
    }
    fprintf(out, "# 6-class spread (max - min of applied eps over the 6 classes), median/90%%/max over charge x q*eta\n");
    for (const auto& l : spreadLines) fprintf(out, "%s\n", l.c_str());
    fprintf(out, "# D8 nested high-pT tests (points >= 9.79 GeV in the H grouping; curves capped at 1 as applied; sigma on the side of the curve)\n");
    fprintf(out, "#   per fine class: A = k_c H_C (ndf N), B = s_c H_C (ndf N - units), F = per-class P_c, b_c (ndf N - 2 units); r = coarse-fit chi2/ndf (error-scale reference)\n");
    fprintf(out, "#   dchi2(A-B) ~ chi2(units) if A's anchored level is right (approx.: k_c and H_C use overlapping data)\n");
    fprintf(out, "#   z = (dchi2 - dof)/sqrt(2 dof); z_r = (dchi2/r - dof)/sqrt(2 dof)\n");
    fprintf(out, "# sample ctr  N units  chi2/ndf A B F  | dchi2(A-B) dof z z_r\n");
    auto z = [](double d, int dof) { return dof > 0 ? (d - dof) / std::sqrt(2.0 * dof) : 0.; };
    for (size_t is = 0; is < kSamples.size(); ++is) {
        fprintf(out, "# %s error-scale reference r = %.3f\n", kSamples[is].c_str(), calib[is]);
        for (int ib = 0; ib < kNCtr; ++ib) {
            const Nest& r = NR[is][ib];
            const double dAB = r.cA - r.cB;
            fprintf(out, "%-12s %-6s %4d %3d  %.3f %.3f %.3f  | %7.1f %3d %+5.1f %+5.1f\n", kSamples[is].c_str(), ctrTex[ib].c_str(), r.n, r.units,
                    r.cA / r.n, r.cB / (r.n - r.units), r.cF / (r.n - 2 * r.units), dAB, r.units, z(dAB, r.units), z(dAB / calib[is], r.units));
        }
    }
    fprintf(out, "# D8 HOMOGENEITY of the high-pT SHAPE within a coarse class (per coarse unit = charge x 0.1 q*eta): joint fit with per-class\n");
    fprintf(out, "#   level P_c and ONE common b  vs  per-class (P_c, b_c); dchi2 ~ chi2(dof), dof = sum over units of (n_classes - 1)\n");
    fprintf(out, "# sample coarse units dchi2 dof z z_r\n");
    for (size_t is = 0; is < kSamples.size(); ++is)
        for (int kC = 0; kC < 2; ++kC) {
            const Homog& h = HG[is][kC];
            fprintf(out, "%-12s %-7s %3d %7.1f %4d %+5.1f %+5.1f\n", kSamples[is].c_str(), kC ? "10-80%" : "0-10%", h.units, h.d, h.dof, z(h.d, h.dof),
                    z(h.d / calib[is], h.dof));
        }
    // coherence of the 0-10 % shape difference: a physical centrality effect would give a consistent sign of b(0-5 %) - b(5-10 %)
    // (high-pT slope term of H: P [1 + b 10 GeV/pT]); statistical scatter gives ~50 % positive and a median near 0
    fprintf(out, "# D8 0-10%% shape-difference COHERENCE: db = b_free(0-5%%) - b_free(5-10%%) over the 88 units: n(db > 0) / n, median db,\n");
    fprintf(out, "#   dchi2-weighted mean db (units with larger homogeneity dchi2 weigh more)\n");
    for (size_t is = 0; is < kSamples.size(); ++is) {
        std::vector<double> db; double wsum = 0, wdb = 0; int npos = 0;
        for (const auto& u : HU) {
            if (u.is != is || u.kC != 0 || u.bfree.size() != 2) continue;
            const double d = u.bfree[0] - u.bfree[1];
            db.push_back(d); npos += d > 0; wsum += u.d; wdb += u.d * d;
        }
        fprintf(out, "%-12s 0-10%%  n(db>0) %2d / %2zu   median db %+.3f   weighted mean db %+.3f\n", kSamples[is].c_str(), npos, db.size(), Q(db, 0.5),
                wsum > 0 ? wdb / wsum : 0.);
    }
    // drivers: the 10 units with the largest homogeneity dchi2 per sample x coarse class (dof per unit = n_classes - 1)
    fprintf(out, "# D8 homogeneity DRIVERS: top 10 units per sample x coarse class; dchi2 (dof/unit = n_classes - 1), common b, per-class free b\n");
    for (size_t is = 0; is < kSamples.size(); ++is)
        for (int kC = 0; kC < 2; ++kC) {
            std::vector<const HomUnit*> v;
            for (const auto& u : HU) if (u.is == is && u.kC == kC) v.push_back(&u);
            std::sort(v.begin(), v.end(), [](const HomUnit* a, const HomUnit* b) { return a->d > b->d; });
            for (size_t k = 0; k < std::min<size_t>(10, v.size()); ++k) {
                fprintf(out, "%-12s %-7s %s q*eta [%5.2f,%5.2f)  dchi2 %6.1f  b_common %+.3f  b_class", kSamples[is].c_str(), kC ? "10-80%" : "0-10%",
                        v[k]->ic ? "mu-" : "mu+", v[k]->r.first, v[k]->r.second, v[k]->d, v[k]->bJ);
                for (double b : v[k]->bfree) fprintf(out, " %+.3f", b);
                fprintf(out, "\n");
            }
        }
    fclose(out);
    std::cout << std::ifstream(kOut + "chi2_per_centrality.txt").rdbuf() << std::endl;

    auto styleFrame = [](TH1* fr) {
        for (TAxis* ax : {fr->GetXaxis(), fr->GetYaxis()}) { ax->SetLabelFont(43); ax->SetTitleFont(43); ax->SetLabelSize(18); ax->SetTitleSize(19); }
        fr->GetXaxis()->SetLabelSize(20); fr->GetYaxis()->SetTitleOffset(1.6); fr->GetXaxis()->SetTitleOffset(1.3);
    };
    // (a) D8: chi2/ndf of A / B / F per class, one panel per sample; legend + definitions in the empty 6th pad
    {
        const std::vector<std::string> tex = {"A: k_{c} H_{C} (anchor at 10 GeV), ndf = N", "B: s_{c} H_{C} (per-class level), ndf = N - 1/unit",
                                              "F: per-class level and shape, ndf = N - 2/unit"};
        const std::vector<Color_t> col = {kBlue + 1, kRed + 1, kGreen + 2};
        const std::vector<Style_t> mk = {21, 22, 23};
        const int n = (int)kSamples.size(), ncol = (int)std::ceil(std::sqrt((double)n)), nrow = (int)std::ceil((double)n / ncol);
        TCanvas c("c_nest", "", 600 * ncol, 500 * nrow);
        c.Divide(ncol, nrow);
        std::vector<TGraph*> legG;
        TLine* legL = nullptr;
        for (int is = 0; is < n; ++is) {
            c.cd(is + 1);
            gPad->SetMargin(0.15, 0.04, 0.13, 0.08); gPad->SetTicks(1, 1);
            double ymax = calib[is];
            std::vector<TGraph*> gs;
            for (int p = 0; p < 3; ++p) {
                auto* g = new TGraph();
                for (int ib = 0; ib < kNCtr; ++ib) {
                    const Nest& r = NR[is][ib];
                    const double v = p == 0 ? r.cA / r.n : p == 1 ? r.cB / (r.n - r.units) : r.cF / (r.n - 2 * r.units);
                    g->SetPoint(ib, ib + 0.5 + 0.15 * (p - 1), v); ymax = std::max(ymax, v);
                }
                g->SetMarkerStyle(mk[p]); g->SetMarkerColor(col[p]); g->SetMarkerSize(1.5);
                gs.push_back(g);
            }
            auto* fr = new TH1F(Form("frn_%d", is), "", kNCtr, 0, kNCtr);
            for (int ib = 0; ib < kNCtr; ++ib) fr->GetXaxis()->SetBinLabel(ib + 1, ctrTex[ib].c_str());
            fr->SetMinimum(0); fr->SetMaximum(ymax * 1.5);
            fr->GetYaxis()->SetTitle(Form("#chi^{2} / ndf,  p_{T} #geq %.3g GeV", sFitMin));
            fr->GetXaxis()->SetTitle("centrality");
            styleFrame(fr);
            fr->Draw("AXIS");
            auto* l1 = new TLine(0, calib[is], kNCtr, calib[is]); l1->SetLineStyle(2); l1->SetLineColor(kGray + 2); l1->Draw();
            for (auto* g : gs) g->Draw("P same");
            TLatex t; t.SetNDC(); t.SetTextFont(43); t.SetTextSize(20);
            t.DrawLatex(0.18, 0.86, ("Pb+Pb " + std::string(kSamples[is] == "data24_25_26" ? "2024+25+26" : "20" + kSamples[is].substr(4)) + " data, mu4").c_str());
            t.SetTextSize(16);
            auto zc = [&](int kC) { const Homog& h = HG[is][kC]; return (h.d / calib[is] - h.dof) / std::sqrt(2.0 * h.dof); };
            t.DrawLatex(0.18, 0.79, Form("common-shape test z_{r}:  0-10%% %+.1f,  10-80%% %+.1f", zc(0), zc(1)));
            if (is == 0) { legG = gs; legL = l1; }
        }
        c.cd(n + 1);
        auto* leg = new TLegend(0.03, 0.40, 0.98, 0.95); leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextFont(43); leg->SetTextSize(18);
        for (int p = 0; p < 3; ++p) leg->AddEntry(legG[p], tex[p].c_str(), "P");
        leg->AddEntry(legL, "coarse-class fits H_{C}: #chi^{2}/ndf (error-scale reference)", "L");
        leg->Draw();
        TLatex t; t.SetNDC(); t.SetTextFont(43); t.SetTextSize(17);
        t.DrawLatex(0.05, 0.33, "#chi^{2} = #Sigma_{#pm, q#upoint#eta, p_{T}} (#varepsilon - y)^{2} / #sigma_{y}^{2},  N = number of points");
        t.DrawLatex(0.05, 0.25, "H_{C} = P [1 + b (10 GeV / p_{T})],  C = 0-10%, 10-80%;  c = centrality class");
        t.DrawLatex(0.05, 0.17, "k_{c} = L_{c}(10 GeV) / H_{C}(10 GeV),  unit = (charge, 0.1 q#upoint#eta)");
        t.DrawLatex(0.05, 0.09, "common-shape test: per-class P_{c} with one b vs per-class (P_{c}, b_{c}) in C,");
        t.DrawLatex(0.05, 0.03, "z_{r} = (#Delta#chi^{2}/r - dof) / #sqrt{2 dof},  r = dashed line,  dof = #Sigma_{units} (n_{classes} - 1)");
        const std::string path = kOut + "high_pt_nested_chi2_ndf_per_centrality.png";
        RequireDataArea(path);
        c.SaveAs(path.c_str());
    }
    // (b) 6-class spread at 60 GeV: median (filled) and 90 % quantile (open) per sample, O / A / B
    {
        TCanvas c("c_spread", "", 800, 550);
        gPad->SetMargin(0.12, 0.03, 0.12, 0.05); gPad->SetTicks(1, 1);
        const int n = (int)kSamples.size();
        double ymax = 0;
        for (int is = 0; is < n; ++is) for (int p = 0; p < kNProc; ++p) ymax = std::max(ymax, sp60q90[is][p]);
        auto* fr = new TH1F("fr_sp", "", n, 0, n);
        for (int is = 0; is < n; ++is) fr->GetXaxis()->SetBinLabel(is + 1, kSamples[is] == "data24_25_26" ? "2024+25+26" : ("20" + kSamples[is].substr(4)).c_str());
        fr->SetMinimum(0); fr->SetMaximum(ymax * 1.6);
        fr->GetYaxis()->SetTitle("max - min of #varepsilon over the 6 classes at 60 GeV");
        fr->GetXaxis()->SetTitle("Pb+Pb data");
        styleFrame(fr);
        fr->Draw("AXIS");
        auto* leg = new TLegend(0.15, 0.70, 0.95, 0.93); leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextFont(43); leg->SetTextSize(16); leg->SetNColumns(2);
        const std::vector<std::string> ptex = {"O: per-class fit", "A: anchor stitch", "B: blend + per-class s_{c}"};
        for (int p = 0; p < kNProc; ++p)
            for (int q = 0; q < 2; ++q) {
                auto* g = new TGraph();
                for (int is = 0; is < n; ++is) g->SetPoint(is, is + 0.5 + 0.18 * (p - 1), q ? sp60q90[is][p] : sp60med[is][p]);
                g->SetMarkerStyle(q ? OpenOf(kProcMk[p]) : kProcMk[p]); g->SetMarkerColor(kProcCol[p]); g->SetMarkerSize(1.5);
                g->Draw("P same");
                leg->AddEntry(g, (ptex[p] + (q ? ", 90% quantile" : ", median")).c_str(), "P");
            }
        leg->Draw();
        const std::string path = kOut + "spread_6class_60gev.png";
        RequireDataArea(path);
        c.SaveAs(path.c_str());
    }
}
