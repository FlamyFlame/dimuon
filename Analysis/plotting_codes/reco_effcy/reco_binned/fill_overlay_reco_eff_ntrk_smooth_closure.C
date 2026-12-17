// =================================================================================================
// fill_overlay_reco_eff_ntrk_smooth_closure.C
//
// Pb+Pb (HIJING overlay FULL) pair reco efficiency, m_mumu-INTEGRATED (2+1D, the MAIN procedure since USER 2026-12-16, DD7):
// closure of the N_trk^{HI Tight}-SMOOTHED 2+1D procedure vs the PLAIN 2+1D, all 10 N_trk classes in ONE run (the smoothing spans
// N_trk). docs/tracking/pbpb_reco_eff_ntrk_binning.md Physics Procedure §8, §9; DD8, DD9.
//
// Population / cuts / weight / split / bootstrap = fill_overlay_fullsim_reco_eff_split_closure.C (header (2)-(4); verbatim blocks):
//   tree muon_pair_tree_sign2, weight = NTP weight x OverlayEvGeo::Factor (OverlayEvGeo::ApplyPair), T = inT (truth signal region,
//   truth cell in the axes), R = pair_pass_<wp> && pass_signal_reco (D11: truth anywhere), half = ev_hash & 1, kNRep Poisson(1)
//   replicas per EVENT seeded by ev_hash >> 1 (identical replicas). Event class k = PbPbRecoEffNtrk::Find(ntrk_HItight).
// Cells: fine pT i = pair_pt_reco_effcy_bins (15), eta^pair e = pair_eta_proj_ranges_coarse_incl_gap (9), m integrated.
// eps on half A (split) or the full sample (strict), per replica:
//   PLAIN 2+1D ("plain2D") == ptfine2D_interp of the per-class filler: eps_k(i,e) = R/T; fallback inclusive eps_k; ln-pT
//     interpolation between N[R]-weighted ln-pT nodes (replica 0); floor kMinEff.
//   SMOOTHED 2+1D ("smooth2D", §9): (a) eta-integrated eps(i, N) in 100-track N_trk bins (all classes, T Kish N_eff >= kMinNeffFit),
//     joint SMOOTH-HINGE (softplus, DD12) fit eps_s(i, N) = a_i - b_i s ln(1 + exp((N - N0)/s)), N0 and s SHARED (scan (N0, s) on a
//     5 x 25-track grid (s 25-2000), (a_i, b_i) weighted linear LS, minimum total chi^2; point errors from replica 0); (b) r(e | i, k) = eps_k(i, e) / eps_k(i) (eps_k(i) = sum_e R / sum_e T of
//     class k); r := 1 if the (k, i, e) cell is empty; (c) node value eps_s(i, N_pair) * r(e | i, k); SAME nodes / interpolation
//     as plain; floor kMinEff, cap 1.
// Closure (on half B / full): truth = sum_T w (truth coords), corr_<proc> = sum_R w / eps_<proc> (reco coords), cells
//   (class k, coarse pT pair_pt_coarse_bins, eta^pair) -> every requested view is a projection. Nom prior only (no rw).
// Also written: eps node values per (k, i, e) at the class <N> (for the statistical-uncertainty comparison), fit parameters per replica,
// fine-N points (replica 0) for the fit plots.
// Output: <reco_dir>closure/pair_reco_eff_ntrk_smooth_closure_<label>_<wp>WP[_strict_same_sample].root
// Usage (from Analysis/plotting_codes/reco_effcy/reco_binned/):
//   root -l -b -q 'fill_overlay_reco_eff_ntrk_smooth_closure.C+()'               // split, Tight
//   root -l -b -q 'fill_overlay_reco_eff_ntrk_smooth_closure.C+(true,true)'      // strict same-sample
//   test: (true, false, "<scratch out_dir>/", "<ntup>")  -- ntup_override needs out_dir; skips the weights-tag guard (stamped)
// =================================================================================================
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

#include <ROOT/RDataFrame.hxx>
#include <TAxis.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TNamed.h>
#include <TROOT.h>
#include <TSystem.h>
#include <TVectorD.h>

#include "../../../MuonObjectsParamsAndHelpers/ParamsSet.h"
#include "../../../MuonObjectsParamsAndHelpers/FullSimSampleType.h"
#include "../../../MuonObjectsParamsAndHelpers/PbPbRecoEffNtrkBins.h"
#include "../../../RDFBasedHistFilling/RDFBasedHistFillingPythia.h"
#include "../../../Utilities/PairRecoEffRecoBinnedEvaluator.h"
#include "../pair_reco_eff_sample_cfg.h"

namespace ntrk_smooth {
using EV = PairRecoEffRecoBinnedEvaluator;
const int kNRep = 51;              // == the per-class filler
const double kNtrkFitStep = 100.;  // fit-point width in N_trk (DD8)
const double kNtrkFitMax = 4000.;  // last fit bin collects everything above (MC support <= 3500)
const double kMinNeffFit = 20.;    // fit point needs Kish N_eff(T) >= this
const double kN0Lo = 100., kN0Hi = 2500., kN0Step = 5.;      // shared break N0 grid (DD8)
const double kSLo = 25., kSHi = 2000., kSStep = 25.;          // shared transition width s grid (DD12); s -> 0 = hard hinge

uint64_t Mix(uint64_t x)   // == the per-class filler (splitmix64 finaliser)
{
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}
int Idx(const std::vector<double>& e, double v)
{
    if (!(v >= e.front()) || !(v < e.back())) return -1;
    return int(std::upper_bound(e.begin(), e.end(), v) - e.begin()) - 1;
}
struct Pair {
    float tpt, teta, rpt, reta;
    int ntrk;
    double w;
    uint64_t h;
    bool inT, inR;
};
// softplus g(N) = s ln(1 + exp((N - N0)/s)): -> 0 for N << N0, -> N - N0 for N >> N0 (overflow-safe form)
double SoftPlus(double N, double N0, double s)
{
    const double z = (N - N0) / s;
    return z > 0 ? (N - N0) + s * std::log1p(std::exp(-z)) : s * std::log1p(std::exp(z));
}
struct SoftHinge {   // eps_s(i, N) = a_i - b_i SoftPlus(N; N0, s)
    double N0 = 0, s = 0;
    std::vector<double> a, b, chi2;
    std::vector<int> ndf;
    double Eval(int i, double N) const { return a[i] - b[i] * SoftPlus(N, N0, s); }
};
// joint fit: y[i][n] +- s[i][n] at x[i][n] (s <= 0: point unused)
SoftHinge FitSoftHinge(const std::vector<std::vector<double>>& x, const std::vector<std::vector<double>>& y,
               const std::vector<std::vector<double>>& s)
{
    const int ni = x.size();
    SoftHinge best;
    double best_chi2 = 1e300;
    for (double sw = kSLo; sw <= kSHi + 1e-9; sw += kSStep)
    for (double N0 = kN0Lo; N0 <= kN0Hi + 1e-9; N0 += kN0Step) {
        SoftHinge h;
        h.N0 = N0; h.s = sw; h.a.assign(ni, 0); h.b.assign(ni, 0); h.chi2.assign(ni, 0); h.ndf.assign(ni, 0);
        double tot = 0;
        bool ok = true;
        for (int i = 0; i < ni; ++i) {
            double S = 0, Su = 0, Suu = 0, Sy = 0, Suy = 0;   // model y = a + c u, u = -SoftPlus(x; N0, s), c = b
            int np = 0;
            for (size_t n = 0; n < x[i].size(); ++n) {
                if (s[i][n] <= 0) continue;
                const double u = -SoftPlus(x[i][n], N0, sw), wt = 1. / (s[i][n] * s[i][n]);
                S += wt; Su += wt * u; Suu += wt * u * u; Sy += wt * y[i][n]; Suy += wt * u * y[i][n]; ++np;
            }
            const double det = S * Suu - Su * Su;
            if (np < 3 || det <= 0) { ok = false; break; }
            h.a[i] = (Suu * Sy - Su * Suy) / det;
            h.b[i] = (S * Suy - Su * Sy) / det;
            for (size_t n = 0; n < x[i].size(); ++n) {
                if (s[i][n] <= 0) continue;
                const double r = (y[i][n] - h.Eval(i, x[i][n])) / s[i][n];
                h.chi2[i] += r * r;
            }
            h.ndf[i] = np - 2;
            tot += h.chi2[i];
        }
        if (ok && tot < best_chi2) { best_chi2 = tot; best = h; }
    }
    if (best.a.empty()) throw std::runtime_error("smooth-hinge fit: no (N0, s) with >= 3 points in every pT bin");
    return best;
}
}  // namespace ntrk_smooth

void fill_overlay_reco_eff_ntrk_smooth_closure(bool use_tight = true, bool strict_same_sample = false, std::string out_dir = "",
                                               std::string ntup_override = "")
{
    using namespace ntrk_smooth;
    const bool test = !ntup_override.empty();
    if (test && out_dir.empty()) throw std::runtime_error("ntup_override needs a scratch out_dir");
    if (out_dir.rfind("/usatlas/u/yuhanguo/workarea/", 0) == 0 || out_dir.rfind("/gpfs/mnt/atlasgpfs01/usatlas/workarea/", 0) == 0) throw std::runtime_error("out_dir in the workarea: " + out_dir);
    std::string in_file, cdir, label = "hijing_overlay_pbpb24_full";
    if (!test) {
        PairRecoEffSample S = GetPairRecoEffSample(OverlayRecoEffKey(false, "ntrk"), 24, 0, out_dir);   // weights-tag guard inside
        if (!S.evgeo_weighted) throw std::runtime_error("expected the event-geometry weighted FULL overlay sample");
        if (S.pt_edges != EV::PtEdgesRecoEffcy()) throw std::runtime_error("overlay product pT axis is not pair_pt_reco_effcy_bins");
        in_file = S.ntup_path;
        cdir = S.reco_dir + "closure/";
        const std::string t0 = PbPbRecoEffNtrk::Tag(0);
        if (S.product_label.size() < t0.size() || S.product_label.compare(S.product_label.size() - t0.size(), t0.size(), t0) != 0)
            throw std::runtime_error("product label " + S.product_label + " does not end with " + t0);
        label = S.product_label.substr(0, S.product_label.size() - t0.size());
    } else {
        in_file = ntup_override;
        cdir = out_dir + "closure/";
    }
    const std::string wp = use_tight ? "tight" : "medium";
    const std::string out_file = cdir + "pair_reco_eff_ntrk_smooth_closure_" + label + "_" + wp + "WP"
                               + (strict_same_sample ? "_strict_same_sample" : "") + ".root";
    gSystem->mkdir(cdir.c_str(), true);
    std::cout << "[io] input " << in_file << "\n[io] weights tag " << OverlayEvGeo::Get().tag << "\n[io] output " << out_file << "\n";

    const std::vector<double> eptF = EV::PtEdgesRecoEffcy(), eptC = EV::PtEdges(), eeta = EV::EtaEdges();
    const int nF = eptF.size() - 1, nC = eptC.size() - 1, ne = eeta.size() - 1, nk = PbPbRecoEffNtrk::NBins();
    std::vector<double> eN;
    for (double v = 0; v <= kNtrkFitMax + 1e-9; v += kNtrkFitStep) eN.push_back(v);
    const int nN = eN.size() - 1;
    for (int i = 0; i < nC; ++i)   // views on the coarse axis need fine bins nested in coarse ones
        if (std::none_of(eptF.begin(), eptF.end(), [&](double x) { return std::fabs(x - eptC[i]) < 1e-6; }))
            throw std::runtime_error("coarse pT edge not on the fine axis");

    // ---------------- read the pairs (RDF; cut expressions verbatim from the per-class filler)
    ROOT::EnableImplicitMT();
    ROOT::RDataFrame df_all("muon_pair_tree_sign2", in_file);
    ROOT::RDF::RNode df0 = OverlayEvGeo::ApplyPair(df_all, in_file);
    const std::string sig_truth = ParamsSet::SignalMinvCutExpr("truth_minv") + " && "
                                + ParamsSet::SignalPairPtCutExpr("truth_pair_pt");
    const std::string sig_reco  = "(m1.reco_match && m2.reco_match) ? (" + ParamsSet::SignalMinvCutExpr("minv")
                                + " && " + ParamsSet::SignalPairPtCutExpr("pair_pt") + " && "
                                + RDFBasedHistFillingPythiaFullsim::RecoGapCutExpr() + ") : false";
    const std::vector<double> em = EV::MinvEdges();
    auto df = df0.Filter("ntrk_HItight >= 0")
        .Define("pass_signal_truth", sig_truth)
        .Define("pass_signal_reco", sig_reco)
        .Define("inT", [eptF, eeta, em](bool s, float pt, float eta, float m) {
                    return s && Idx(eptF, pt) >= 0 && Idx(eeta, eta) >= 0 && Idx(em, m) >= 0; },
                {"pass_signal_truth", "truth_pair_pt", "truth_pair_eta", "truth_minv"})
        .Define("inR", "pair_pass_" + wp + " && pass_signal_reco")
        .Define("ev_hash", [](int kin, int beam, int n) {
            return Mix(Mix(Mix(uint64_t(uint32_t(kin))) ^ uint64_t(uint32_t(beam))) ^ uint64_t(uint32_t(n))); },
            {"m1.ev_kin", "m1.ev_beam", "m1.ev_num"})
        .Filter("inT || inR");
    // NOTE inT: the per-class filler requires the truth cell on the COARSE pT axis (t_pt >= 0); coarse and fine axes share their
    // outer edges (checked above), so the populations are identical.
    if (eptF.front() != eptC.front() || eptF.back() != eptC.back()) throw std::runtime_error("fine / coarse pT axes differ in range");
    auto c_tpt = df.Take<float>("truth_pair_pt"), c_teta = df.Take<float>("truth_pair_eta");
    auto c_rpt = df.Take<float>("pair_pt"), c_reta = df.Take<float>("pair_eta");
    auto c_n = df.Take<int>("ntrk_HItight");
    auto c_w = df.Take<double>("weight");
    auto c_h = df.Take<uint64_t>("ev_hash");
    auto c_T = df.Take<bool>("inT"), c_R = df.Take<bool>("inR");
    std::cout << "[read] running ...\n";
    const size_t np = c_w->size();
    std::vector<Pair> P(np);
    for (size_t j = 0; j < np; ++j)
        P[j] = {(*c_tpt)[j], (*c_teta)[j], (*c_rpt)[j], (*c_reta)[j], (*c_n)[j], (*c_w)[j], (*c_h)[j], (bool)(*c_T)[j], (bool)(*c_R)[j]};
    std::vector<uint8_t> pois(np * kNRep, 1);
    size_t nA = 0;
    for (size_t j = 0; j < np; ++j) {
        std::mt19937_64 rng(P[j].h >> 1);
        std::poisson_distribution<int> Po(1.0);
        for (int r = 1; r < kNRep; ++r) pois[j * kNRep + r] = (uint8_t)std::min(Po(rng), 255);
        nA += (P[j].h & 1ULL) == 0;
    }
    std::cout << "[read] pairs (inT || inR) " << np << ", half 0: " << nA << "\n";
    if (!strict_same_sample && (nA < 0.45 * np || nA > 0.55 * np)) throw std::runtime_error("event split is not ~50/50");
    auto inA = [&](size_t j) { return strict_same_sample || (P[j].h & 1ULL) == 0; };
    auto inB = [&](size_t j) { return strict_same_sample || (P[j].h & 1ULL) == 1; };

    // ---------------- pass A: cells per replica
    const int ncell = nk * nF * ne;   // (k, i, e)
    auto cid = [&](int k, int i, int e) { return (k * nF + i) * ne + e; };
    std::vector<std::vector<double>> T2(kNRep, std::vector<double>(ncell, 0.)), R2(T2);
    std::vector<double> Rln(ncell, 0.), R0(ncell, 0.);
    std::vector<std::vector<double>> TN(kNRep, std::vector<double>(nF * nN, 0.)), RN(TN);   // eta-integrated fit points
    std::vector<double> TNw2(nF * nN, 0.), RNw2(nF * nN, 0.), RTNw2(nF * nN, 0.), TNx(nF * nN, 0.);   // RTNw2: pairs in T AND R of the SAME fit point
    std::vector<double> clsN(nk, 0.), clsW(nk, 0.);   // T-weighted <N> per class (replica 0, half A)
    for (size_t j = 0; j < np; ++j) {
        if (!inA(j)) continue;
        const Pair& p = P[j];
        const int k = PbPbRecoEffNtrk::Find(p.ntrk), n = std::min(int(p.ntrk / kNtrkFitStep), nN - 1);
        if (p.inT) {
            const int i = Idx(eptF, p.tpt), e = Idx(eeta, p.teta);
            if (i >= 0 && e >= 0) {
                for (int r = 0; r < kNRep; ++r) { T2[r][cid(k, i, e)] += p.w * pois[j * kNRep + r]; TN[r][i * nN + n] += p.w * pois[j * kNRep + r]; }
                TNw2[i * nN + n] += p.w * p.w; TNx[i * nN + n] += p.w * p.ntrk;
                clsN[k] += p.w * p.ntrk; clsW[k] += p.w;
            }
        }
        if (p.inR) {
            const int i = Idx(eptF, p.rpt), e = Idx(eeta, p.reta);
            if (i >= 0 && e >= 0) {
                for (int r = 0; r < kNRep; ++r) { R2[r][cid(k, i, e)] += p.w * pois[j * kNRep + r]; RN[r][i * nN + n] += p.w * pois[j * kNRep + r]; }
                RNw2[i * nN + n] += p.w * p.w;
                if (p.inT && Idx(eptF, p.tpt) == i && Idx(eeta, p.teta) >= 0) RTNw2[i * nN + n] += p.w * p.w;
                Rln[cid(k, i, e)] += p.w * std::log(double(p.rpt)); R0[cid(k, i, e)] += p.w;
            }
        }
    }
    for (int k = 0; k < nk; ++k) {
        if (clsW[k] <= 0) throw std::runtime_error("empty N_trk class " + PbPbRecoEffNtrk::Tag(k));
        clsN[k] /= clsW[k];
    }
    // nodes (replica 0) == the per-class filler's g_node3 of a 2D procedure; fallback = ln of the bin centre (geometric)
    std::vector<double> node(ncell);
    for (int k = 0; k < nk; ++k) for (int i = 0; i < nF; ++i) for (int e = 0; e < ne; ++e) {
        const int c = cid(k, i, e);
        node[c] = R0[c] > 0 ? Rln[c] / R0[c] : 0.5 * (std::log(eptF[i]) + std::log(eptF[i + 1]));
    }

    // per replica: plain cells, class inclusive, eta-integrated class eps, smooth-hinge fit
    std::vector<std::vector<double>> epsP(kNRep, std::vector<double>(ncell, 0.)), rEta(epsP), epsI(kNRep, std::vector<double>(nk, 0.));
    std::vector<std::vector<double>> epsKI(kNRep, std::vector<double>(nk * nF, 0.));
    std::vector<SoftHinge> fit(kNRep);
    // fit-point x (T-weighted <N>) and errors from replica 0 (approximate reco-binned ratio error, == the ntrk plotters)
    std::vector<std::vector<double>> fx(nF, std::vector<double>(nN, 0.)), fs(fx);
    for (int i = 0; i < nF; ++i) for (int n = 0; n < nN; ++n) {
        const int c = i * nN + n;
        const double t = TN[0][c], x = RN[0][c];
        if (t <= 0 || x <= 0) { fs[i][n] = -1; continue; }
        const double neff = t * t / TNw2[c], e = x / t;
        fx[i][n] = TNx[c] / t;
        // D11 numerator: R = (R and T, same point) + (R not in T of this point, migration-in); variance of R/T with T fixed-sum terms:
        // sum_{R&T} w^2 (1-e)^2 + sum_{T\R} w^2 e^2 + sum_{R\T} w^2   (reviewer it.1)
        fs[i][n] = neff >= kMinNeffFit ? std::sqrt(RTNw2[c] * (1 - e) * (1 - e) + (TNw2[c] - RTNw2[c]) * e * e + (RNw2[c] - RTNw2[c])) / t : -1;
    }
    for (int r = 0; r < kNRep; ++r) {
        for (int k = 0; k < nk; ++k) {
            double sT = 0, sR = 0;
            for (int i = 0; i < nF; ++i) {
                double tI = 0, xI = 0;
                for (int e = 0; e < ne; ++e) {
                    const int c = cid(k, i, e);
                    const double t = T2[r][c], x = R2[r][c];
                    epsP[r][c] = (t > 0 && x > 0) ? x / t : 0.;
                    tI += t; xI += x;
                }
                epsKI[r][k * nF + i] = (tI > 0 && xI > 0) ? xI / tI : 0.;
                for (int e = 0; e < ne; ++e) {
                    const int c = cid(k, i, e);
                    rEta[r][c] = (epsP[r][c] > 0 && epsKI[r][k * nF + i] > 0) ? epsP[r][c] / epsKI[r][k * nF + i] : 1.;
                }
                sT += tI; sR += xI;
            }
            epsI[r][k] = sT > 0 ? sR / sT : 0.;
        }
        std::vector<std::vector<double>> fy(nF, std::vector<double>(nN, 0.)), fsr(fs);
        for (int i = 0; i < nF; ++i) for (int n = 0; n < nN; ++n) {
            const double t = TN[r][i * nN + n], x = RN[r][i * nN + n];
            if (t > 0 && x > 0) fy[i][n] = x / t; else fsr[i][n] = -1;
        }
        fit[r] = FitSoftHinge(fx, fy, fsr);
    }
    std::cout << "[fit] replica 0: N0 = " << fit[0].N0 << ", s = " << fit[0].s << "\n";
    for (int i = 0; i < nF; ++i)
        std::cout << Form("  pT %.4g-%.4g: a = %.4f, b = %.3e /track, chi2/ndf = %.1f/%d\n", eptF[i], eptF[i + 1], fit[0].a[i], fit[0].b[i], fit[0].chi2[i], fit[0].ndf[i]);

    // ---------------- evaluators
    auto valP = [&](int r, int k, int i, int e) { const double v = epsP[r][cid(k, i, e)]; return v > 0 ? v : epsI[r][k]; };
    auto valS = [&](int r, int k, int i, int e, double N) { return fit[r].Eval(i, N) * rEta[r][cid(k, i, e)]; };
    // == the per-class filler's node_of: the cell node only where that replica's cell eps exists, else the bin centre
    auto nodeF = [&](int r, int k, int i, int e) {
        return epsP[r][cid(k, i, e)] > 0 ? node[cid(k, i, e)] : 0.5 * (std::log(eptF[i]) + std::log(eptF[i + 1])); };
    auto clampE = [](double v) { return std::min(1.0, std::max(v, EV::kMinEff)); };
    auto floorE = [](double v) { return std::max(v, EV::kMinEff); };   // plain: == Eval (floor only, as the per-class filler)
    auto epsPlain = [&](int r, int k, int i, int e, double pt) {
        return floorE(EV::InterpLnPt(std::log(pt), i, nF, [&](int q) { return valP(r, k, q, e); }, [&](int q) { return nodeF(r, k, q, e); }));
    };
    auto epsSmooth = [&](int r, int k, int i, int e, double pt, double N) {
        return clampE(EV::InterpLnPt(std::log(pt), i, nF, [&](int q) { return valS(r, k, q, e, N); }, [&](int q) { return nodeF(r, k, q, e); }));
    };

    // ---------------- pass B: closure cells (k, coarse pT, eta)
    const int nV = nk * nC * ne;
    auto vid = [&](int k, int p, int e) { return (k * nC + p) * ne + e; };
    TH2D hT("h_truth", ";replica;cell (k, pT coarse, #eta^{pair})", kNRep, 0, kNRep, nV, 0, nV);
    TH2D hP("h_corr_plain2D", "", kNRep, 0, kNRep, nV, 0, nV), hS("h_corr_smooth2D", "", kNRep, 0, kNRep, nV, 0, nV);
    std::vector<double> bt(nV * kNRep, 0.), bp(bt), bs(bt), bt2(nV, 0.), bp2(nV, 0.), bs2(nV, 0.);
    long long n_unc = 0;
    for (size_t j = 0; j < np; ++j) {
        if (!inB(j)) continue;
        const Pair& p = P[j];
        const int k = PbPbRecoEffNtrk::Find(p.ntrk);
        if (p.inT) {
            const int q = Idx(eptC, p.tpt), e = Idx(eeta, p.teta);
            if (q >= 0 && e >= 0) {
                for (int r = 0; r < kNRep; ++r) bt[vid(k, q, e) * kNRep + r] += p.w * pois[j * kNRep + r];
                bt2[vid(k, q, e)] += p.w * p.w;
            }
        }
        if (p.inR) {
            const int i = Idx(eptF, p.rpt), q = Idx(eptC, p.rpt), e = Idx(eeta, p.reta);
            if (i < 0 || e < 0) { ++n_unc; continue; }
            for (int r = 0; r < kNRep; ++r) {
                const double wr = p.w * pois[j * kNRep + r];
                if (wr == 0) continue;
                bp[vid(k, q, e) * kNRep + r] += wr / epsPlain(r, k, i, e, p.rpt);
                bs[vid(k, q, e) * kNRep + r] += wr / epsSmooth(r, k, i, e, p.rpt, p.ntrk);
            }
            const double e0p = epsPlain(0, k, i, e, p.rpt), e0s = epsSmooth(0, k, i, e, p.rpt, p.ntrk);
            bp2[vid(k, q, e)] += std::pow(p.w / e0p, 2); bs2[vid(k, q, e)] += std::pow(p.w / e0s, 2);
        }
    }
    for (int c = 0; c < nV; ++c)
        for (int r = 0; r < kNRep; ++r) {
            hT.SetBinContent(r + 1, c + 1, bt[c * kNRep + r]); hP.SetBinContent(r + 1, c + 1, bp[c * kNRep + r]);
            hS.SetBinContent(r + 1, c + 1, bs[c * kNRep + r]);
            if (r == 0) { hT.SetBinError(1, c + 1, std::sqrt(bt2[c])); hP.SetBinError(1, c + 1, std::sqrt(bp2[c])); hS.SetBinError(1, c + 1, std::sqrt(bs2[c])); }
        }
    std::cout << "[closure] R pairs outside the reco cells (not correctable): " << n_unc << "\n";
    double sT = 0, sP = 0, sS = 0;
    for (int c = 0; c < nV; ++c) { sT += bt[c * kNRep]; sP += bp[c * kNRep]; sS += bs[c * kNRep]; }
    std::cout << Form("[closure] integrated (replica 0): plain2D %.4f, smooth2D %.4f\n", sP / sT, sS / sT);

    // ---------------- eps at the class <N> (node level, no interpolation) per replica -> statistical uncertainty comparison
    TH2D hEP("h_eps_plain2D", ";replica;cell (k, pT fine, #eta^{pair})", kNRep, 0, kNRep, ncell, 0, ncell), hES("h_eps_smooth2D", "", kNRep, 0, kNRep, ncell, 0, ncell);
    TH2D hEK("h_eps_class_eta_integrated", ";replica;(k, pT fine)", kNRep, 0, kNRep, nk * nF, 0, nk * nF);
    TH2D hFit("h_fit", ";replica;0 = N0, 1..nF = a_i, nF+1..2nF = b_i, 2nF+1 = s", kNRep, 0, kNRep, 2 + 2 * nF, 0, 2 + 2 * nF);
    for (int r = 0; r < kNRep; ++r) {
        for (int k = 0; k < nk; ++k) for (int i = 0; i < nF; ++i) {
            hEK.SetBinContent(r + 1, k * nF + i + 1, epsKI[r][k * nF + i]);
            for (int e = 0; e < ne; ++e) {
                hEP.SetBinContent(r + 1, cid(k, i, e) + 1, valP(r, k, i, e));
                hES.SetBinContent(r + 1, cid(k, i, e) + 1, valS(r, k, i, e, clsN[k]));
            }
        }
        hFit.SetBinContent(r + 1, 1, fit[r].N0);
        hFit.SetBinContent(r + 1, 2 + 2 * nF, fit[r].s);
        for (int i = 0; i < nF; ++i) { hFit.SetBinContent(r + 1, 2 + i, fit[r].a[i]); hFit.SetBinContent(r + 1, 2 + nF + i, fit[r].b[i]); }
    }
    TH2D hFT("h_fitpts_T", ";pT fine;N_trk", nF, 0, nF, nN, eN.data()), hFR("h_fitpts_R", "", nF, 0, nF, nN, eN.data()), hFX("h_fitpts_x", "", nF, 0, nF, nN, eN.data());
    TH2D hFE("h_fitpts_eps", "fit points (replica 0): eps +- error; 0 +- 0 = not used in the fit", nF, 0, nF, nN, eN.data());
    TH1D hChi("h_fit_chi2", ";pT fine;chi2 (replica 0)", nF, 0, nF), hNdf("h_fit_ndf", "", nF, 0, nF);
    for (int i = 0; i < nF; ++i) {
        hChi.SetBinContent(i + 1, fit[0].chi2[i]); hNdf.SetBinContent(i + 1, fit[0].ndf[i]);
        for (int n = 0; n < nN; ++n) {
            const int c = i * nN + n;
            hFT.SetBinContent(i + 1, n + 1, TN[0][c]); hFT.SetBinError(i + 1, n + 1, std::sqrt(TNw2[c]));
            hFR.SetBinContent(i + 1, n + 1, RN[0][c]); hFR.SetBinError(i + 1, n + 1, std::sqrt(RNw2[c]));
            hFX.SetBinContent(i + 1, n + 1, fx[i][n]);
            if (fs[i][n] > 0) { hFE.SetBinContent(i + 1, n + 1, RN[0][c] / TN[0][c]); hFE.SetBinError(i + 1, n + 1, fs[i][n]); }   // unused: 0 +- 0
        }
    }

    TFile fout(out_file.c_str(), "RECREATE");
    for (TH1* h : std::vector<TH1*>{&hT, &hP, &hS, &hEP, &hES, &hEK, &hFit, &hFT, &hFR, &hFX, &hFE, &hChi, &hNdf}) h->Write();
    TVectorD vF(eptF.size(), eptF.data()), vC(eptC.size(), eptC.data()), vE(eeta.size(), eeta.data()), vN(eN.size(), eN.data()), vK(nk + 1), vM(nk, clsN.data());
    for (int k = 0; k <= nk; ++k) vK[k] = k < nk ? PbPbRecoEffNtrk::Lo(k) : -1;   // last = open
    vF.Write("edges_pt_fine"); vC.Write("edges_pt_coarse"); vE.Write("edges_eta"); vN.Write("edges_ntrk_fit"); vK.Write("ntrk_class_lo");
    vM.Write("ntrk_class_mean");
    TVectorD vG(4);   // fit grid limits (N0 lo, N0 hi, s lo, s hi): replicas at an edge are counted in the summary
    vG[0] = kN0Lo; vG[1] = kN0Hi; vG[2] = kSLo; vG[3] = kSHi;
    vG.Write("fit_grid");
    TNamed("input", in_file.c_str()).Write();
    TNamed(OverlayEvGeo::kStampKey, OverlayEvGeo::Get().tag.c_str()).Write();
    if (test) TNamed("test_run", ("TEST RUN (no weights-tag guard), ntup_override " + ntup_override + " -- not a result").c_str()).Write();
    TNamed("working_point", wp.c_str()).Write();
    TNamed("mode", strict_same_sample ? "strict_same_sample: eps and closure on the SAME full sample" : "split: eps from half 0, closure on half 1").Write();
    TNamed("definition", "docs/tracking/pbpb_reco_eff_ntrk_binning.md §8-§9. plain2D = eps_k(pT fine, eta) m-integrated, ln-pT interp, "
           "inclusive fallback, floor kMinEff (== ptfine2D_interp). smooth2D = softplus hinge a_i - b_i s ln(1 + exp((N_pair - N0)/s)) (shared N0, s) x r(eta | pT fine, class), "
           "same nodes/interp, r = 1 for an empty cell, floor kMinEff, cap 1. Closure cells (k, coarse pT, eta): truth = sum_T w (truth coords), "
           "corr = sum_R w/eps (reco coords); x = replica (0 nominal, 1..50 Poisson(1) per event). h_eps_*: node values at the class <N> "
           "(T-weighted, half A). No trigger, no SF, nom prior.").Write();
    fout.Close();
    std::cout << "[done] " << out_file << "\n";
}
