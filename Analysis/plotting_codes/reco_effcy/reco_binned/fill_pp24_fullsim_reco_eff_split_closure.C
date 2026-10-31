// =================================================================================================
// fill_pp24_fullsim_reco_eff_split_closure.C
//
// SPLIT-SAMPLE closure of the bin-by-bin reco efficiency (docs/tracking/pair_eta_w_shape_reco_eff_closure.md,
// Sub-step 2). A same-sample closure of eps_j = N[R_j]/N[T_j] is an algebraic identity in every cell-aligned
// bin, so it cannot test the coarse eta^pair averaging. Here:
//   half A (event hash even) -> eps_A on the canonical coarse 3D cells (D7 numerator), evaluated exactly like
//            PairRecoEffRecoBinnedEvaluator::Eval (3D -> m-integrated 2D -> inclusive fallback, floor kMinEff);
//   half B (odd)             -> closure sample:
//            truth     = sum_{T in B} w * weight                 (TRUTH pT, eta^pair, m)
//            corrected = sum_{R in B} w * weight / eps_A(reco)   (RECO  pT, eta^pair, m)
//   variant "nom": w = 1 (MC prior)            -> statistics-only closure (noise floor)
//   variant "rw" : w = w_k(truth coarse-pT group, truth fine eta^pair)  -> data-like prior inside each cell:
//            w_k ∝ D_k / R_{B,k}  (D_k = pp24 data, crossx selection, trigger-weighted, RECO fine eta^pair;
//            R_{B,k} = half-B reco numerator, same fine bin) so that the reweighted MC reco shape = data;
//            w = 1 where N_eff(R_{B,k}) < kMinNeff or D_k <= 0; normalised per coarse (pT group, eta) cell so
//            sum w T = sum T there (only the WITHIN-cell shape changes). pT groups as the §3d systematic of
//            pair_reco_eff_bin_by_bin_reco_binned.md (canonical pT bins >= kMergeFromPtBin merged).
// PROCEDURES (Sub-step 3, user 2026-10-19), all built from the SAME half A and applied to the SAME half B:
//   coarse3D_m  = the nominal canonical cells (coarse pT x coarse eta^pair x m);
//   fine3D_m    = coarse pT x FINE eta^pair x m;
//   fine2D      = coarse pT x FINE eta^pair (m-integrated);
//   coarse3D_dR = coarse pT x coarse eta^pair x dR (CommonEffcyConfig::dr_bins_edges_for_reco_effcy; truth_dr / dr).
//   FINE eta^pair = every canonical coarse cell split into equal sub-bins of width <= kFineEtaMaxWidth (derived from
//   pair_eta_proj_ranges_coarse_incl_gap, never typed; every coarse edge is a fine edge).
//   Each: eps = N[R_cell]/N[T_cell], fallback 3D -> (pT, eta of that procedure) 2D -> inclusive, floor kMinEff.
// PAIR-pT STUDY mode (ptfine = true; docs/tracking/pair_reco_eff_fine_low_pt_interp.md §3e, user 2026-10-30): the
//   procedures instead are (all coarse eta^pair x m, the SAME halves / priors / bootstrap / views):
//   coarse3D_m         = coarse pT (pair_pt_coarse_bins), cell-wise         -- the previous nominal (reference);
//   ptfine3D_m         = ParamsSet::pair_pt_reco_effcy_bins (finer low pT), cell-wise;
//   ptfine3D_m_interp  = finer low pT + linear interpolation in ln pT between the per-cell nodes (N[R]-weighted mean
//                        ln reco pT of half A, replica 0 for every replica) with the Eval fallback per node
//                        (PairRecoEffRecoBinnedEvaluator::InterpLnPt) = the NEW NOMINAL.
//   + view "ptfine_in_eta" (pair pT on pair_pt_reco_effcy_bins in coarse eta^pair panels). Views / reweighting keep the
//   coarse pT index. Output suffix _ptfine.
// NO trigger requirement, NO muon SFs (MC-only reco efficiency).
// Errors: kNRep Poisson(1) bootstrap replicas seeded per EVENT (eps_A rebuilt per replica); replica 0 = nominal.
//
// Input / selection: VERBATIM fill_pp24_fullsim_pair_eta_smoothness_closure.C (= migration filler): ntuple-
// processing output muon_pairs_pythia_fullsim_pp24_no_data_resonance_cuts_full.root, tree muon_pair_tree_sign2
// (all truth OS pairs), weight `weight`; T = inT, R = pair_pass_<wp> && pass_signal_reco && inT (D7).
// Event split: hash of (m1.ev_num, weight) -- ev_num is the event index within its input file and the
// per-slice `weight` separates the pT-hat slices; identical for all pairs of one event. (The pair-level
// pTHat/QHard/mHat leaves are 0 in this fullsim ntuple, so they cannot be used.)
//
// Views (all canonical axes): "pt_in_eta"  pair pT (ParamsSet::pT_bins_150) in coarse eta^pair panels;
//                             "eta_in_pt"  coarse eta^pair in coarse pair-pT panels;
//                             "m_in_pt"    m (SignalMinvRecoEffcyBins) in coarse pair-pT panels;
//                             "etafine_in_pt" FINE eta^pair in coarse pair-pT panels;
//                             "dr_in_pt"   dR (dr_bins_edges_for_reco_effcy) in coarse pair-pT panels.
// Output TH2D (replica, flat bin): h_<view>_truth_<prior>, h_<view>_corr_<procedure>_<prior>, prior = nom | rw.
//
// STRICT same-sample mode (strict_same_sample = true; user 2026-10-20, sanity check): NO split -- "half A" and
// "half B" are both the FULL sample, so eps and the closure sample are identical. In every view whose bins are
// unions of eps cells (eta_in_pt, m_in_pt for coarse3D_m) corrected/truth = 1 by construction, up to the Eval
// fallback (cells with R > 0 but T = 0, or T > 0 but R = 0) and the kMinEff floor; the bootstrap RMS is ~0 except in
// low-statistics cells where a replica's 3D cell falls back (each replica rebuilds its own eps). Output file suffix _strict_same_sample. Only the MC prior (nom) is meaningful there.
//
// Usage (from Analysis/plotting_codes/reco_effcy/reco_binned/):
//   root -l -b -q 'fill_pp24_fullsim_reco_eff_split_closure.C+(true)'
//   root -l -b -q 'fill_pp24_fullsim_reco_eff_split_closure.C+(true,true)'   // strict same-sample
//   root -l -b -q 'fill_pp24_fullsim_reco_eff_split_closure.C+(true,false,true)'   // pair-pT study, split
//   root -l -b -q 'fill_pp24_fullsim_reco_eff_split_closure.C+(true,true,true)'    // pair-pT study, strict
// =================================================================================================
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <memory>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

#include <ROOT/RDataFrame.hxx>
#include <ROOT/RVec.hxx>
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
#include "../../../RDFBasedHistFilling/RDFBasedHistFillingPythia.h"
#include "pair_eta_smoothness_common.h"

namespace {
const int kNRep = 51;            // replica 0 = nominal, 1..50 = Poisson(1) bootstrap
const int kMergeFromPtBin = 4;   // == syst_pp24_pair_eta_within_cell_shape.cxx
const double kMinNeff = 20.;     // reweighting guard on the half-B fine reco numerator
const double kFineEtaMaxWidth = 0.25;   // FINE eta^pair sub-bin width cap (user: 0.2-0.25)

struct BinIdx {   // == the migration filler's BinIdx
    TAxis ax;
    explicit BinIdx(const std::vector<double>& e) : ax((int)e.size() - 1, e.data()) {}
    int operator()(double v) const
    {
        const int b = ax.FindFixBin(v);
        return (b >= 1 && b <= ax.GetNbins()) ? b - 1 : -1;
    }
};

uint64_t Mix(uint64_t x)   // splitmix64 finaliser
{
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}
template <typename F> uint64_t Bits(F v) { double d = v; uint64_t u; std::memcpy(&u, &d, 8); return u; }

std::vector<double> SplitCells(const std::vector<double>& c, double wmax)   // each cell -> ceil(width/wmax) equal bins
{
    std::vector<double> e{c.front()};
    for (size_t i = 0; i + 1 < c.size(); ++i) {
        const int n = (int)std::ceil((c[i + 1] - c[i]) / wmax - 1e-9);
        for (int k = 1; k <= n; ++k) e.push_back(c[i] + (c[i + 1] - c[i]) * k / n);
    }
    return e;
}

struct Proc {   // one eps^reco procedure: pT axis x eta axis x third axis (empty third = 2D)
    std::string name;
    std::vector<double> eta, third;
    std::string t3col, r3col;   // truth / reco column of the third axis
    std::vector<double> pt;     // pair-pT axis of the eps cells
    bool interp = false;        // linear interpolation in ln pT between cell nodes
    int n3() const { return third.empty() ? 1 : (int)third.size() - 1; }
    int neta() const { return (int)eta.size() - 1; }
    int npt() const { return (int)pt.size() - 1; }
};

// eps_A tables per procedure and replica (filled between the two event loops; read-only in pass 2)
int g_npt = 0;
std::vector<Proc> g_proc;
std::vector<std::vector<std::vector<double>>> g_eps3, g_eps2;   // [proc][rep][cell], [proc][rep][pt*neta+eta]
std::vector<std::vector<double>> g_epsI;                       // [proc][rep]
std::vector<std::vector<double>> g_node3, g_node2;             // [proc][cell], [proc][pt*neta+eta]: mean ln reco pT, replica 0
std::vector<std::vector<double>> g_w;              // [pt group][fine eta bin], reweighting
std::vector<int> g_group;                          // coarse pT bin -> group
}  // namespace

void fill_pp24_fullsim_reco_eff_split_closure(bool tight_WP = true, bool strict_same_sample = false, bool ptfine = false)
{
    using EV = PairRecoEffRecoBinnedEvaluator;
    const std::string wp = tight_WP ? "tight" : "medium";
    if (!tight_WP)   // D_k exists for Tight only (Medium data smoothness blocked upstream, reco-binned doc B1)
        throw std::runtime_error("split closure: the data-like reweighting input exists for the Tight WP only");
    const std::vector<double> ept = EV::PtEdges(), eeta = EV::EtaEdges(), em = EV::MinvEdges();
    const int npt = ept.size() - 1, neta = eeta.size() - 1, nm = em.size() - 1;
    g_npt = npt;
    static const ParamsSet pms{};
    const std::vector<double> ept150 = pms.pT_bins_150;
    const int npt150 = ept150.size() - 1;
    const std::vector<double> fine = PairEtaFineSmoothnessBins();
    const int nfine = fine.size() - 1;
    const std::vector<double> eetaF = SplitCells(eeta, kFineEtaMaxWidth);
    static const CommonEffcyConfig ccfg{};
    const std::vector<double> edr(ccfg.dr_bins_edges_for_reco_effcy.begin(), ccfg.dr_bins_edges_for_reco_effcy.end());
    const std::vector<double> eptF = EV::PtEdgesRecoEffcy();
    if (ptfine)
        g_proc = {{"coarse3D_m", eeta, em, "truth_minv", "minv", ept, false},
                  {"ptfine3D_m", eeta, em, "truth_minv", "minv", eptF, false},
                  {"ptfine3D_m_interp", eeta, em, "truth_minv", "minv", eptF, true}};
    else
        g_proc = {{"coarse3D_m", eeta, em, "truth_minv", "minv", ept, false},
                  {"fine3D_m", eetaF, em, "truth_minv", "minv", ept, false},
                  {"fine2D", eetaF, {}, "", "", ept, false},
                  {"coarse3D_dR", eeta, edr, "truth_dr", "dr", ept, false}};
    const int nproc = g_proc.size();
    std::cout << "[setup] fine eta^pair edges:";
    for (double x : eetaF) std::cout << " " << x;
    std::cout << " (" << eetaF.size() - 1 << " bins); dR edges:";
    for (double x : edr) std::cout << " " << x;
    std::cout << "; coarse pT bins " << npt << "\n";

    // pT groups (canonical bins >= kMergeFromPtBin merged)
    g_group.assign(npt, 0);
    for (int k = 0; k < npt; ++k) g_group[k] = std::min(k, kMergeFromPtBin);
    const int ngroup = kMergeFromPtBin + 1;

    const std::string sample_dir = FullSimSampleInputDir(FullSimSampleType::pp, /*is_test_sample=*/false);
    const std::string in_file  = sample_dir + "muon_pairs_pythia_fullsim_pp24_no_data_resonance_cuts_full.root";
    const std::string out_dir  = FullSimRecoEffDir(sample_dir) + "closure/";
    const std::string out_file = out_dir + "pair_reco_eff_split_closure_pp24_full_" + wp + "WP"
                               + (strict_same_sample ? "_strict_same_sample" : "") + (ptfine ? "_ptfine" : "") + ".root";
    gSystem->mkdir(out_dir.c_str(), true);

    ROOT::EnableImplicitMT();
    TH1::SetDefaultSumw2(true);
    ROOT::RDataFrame df0("muon_pair_tree_sign2", in_file);
    const BinIdx bpt(ept), beta(eeta), bm(em), bpt150(ept150), bfine(fine), bptF(eptF);
    // ---- verbatim from fill_pp24_fullsim_pair_bin_migration.C ----
    const std::string sig_truth = ParamsSet::SignalMinvCutExpr("truth_minv") + " && "
                                + ParamsSet::SignalPairPtCutExpr("truth_pair_pt");
    const std::string sig_reco  = "(m1.reco_match && m2.reco_match) ? (" + ParamsSet::SignalMinvCutExpr("minv")
                                + " && " + ParamsSet::SignalPairPtCutExpr("pair_pt") + " && "
                                + RDFBasedHistFillingPythiaFullsim::RecoGapCutExpr() + ") : false";
    ROOT::RDF::RNode df = df0
        .Define("pass_signal_truth", sig_truth)
        .Define("pass_signal_reco",  sig_reco)
        .Define("t_pt",   [bpt](float v)  { return bpt(v);  }, {"truth_pair_pt"})
        .Define("t_eta",  [beta](float v) { return beta(v); }, {"truth_pair_eta"})
        .Define("t_m",    [bm](float v)   { return bm(v);   }, {"truth_minv"})
        .Define("r_pt",   [bpt](float v)  { return bpt(v);  }, {"pair_pt"})
        .Define("r_eta",  [beta](float v) { return beta(v); }, {"pair_eta"})
        .Define("r_m",    [bm](float v)   { return bm(v);   }, {"minv"})
        .Define("inT", "pass_signal_truth && t_pt >= 0 && t_eta >= 0 && t_m >= 0")
    // ---- end verbatim ----
        .Define("inR", "pair_pass_" + wp + " && pass_signal_reco && inT")   // D7 numerator
        .Define("ev_num", "m1.ev_num")
        .Define("ev_hash", [](int n, double w) { return Mix(uint64_t(uint32_t(n)) ^ Mix(Bits(w))); }, {"ev_num", "weight"})
        .Define("half", [](uint64_t h) { return int(h & 1ULL); }, {"ev_hash"})
        .Define("pois", [](uint64_t h) {   // per-EVENT replica multipliers (same for every pair of the event)
            ROOT::RVec<double> p(kNRep, 1.0);
            std::mt19937_64 rng(h >> 1);
            std::poisson_distribution<int> P(1.0);
            for (int r = 1; r < kNRep; ++r) p[r] = P(rng);
            return p; }, {"ev_hash"})
        .Define("rep_x", [] { ROOT::RVec<double> x(kNRep); for (int r = 0; r < kNRep; ++r) x[r] = r + 0.5; return x; })
        .Define("wrep", [](const ROOT::RVec<double>& p, double w) { return p * w; }, {"pois", "weight"})
        .Define("r_fine", [bfine](float v) { return bfine(v); }, {"pair_eta"})
        .Define("t_fine", [bfine](float v) { return bfine(v); }, {"truth_pair_eta"})
        .Define("t_ptF", [bptF](float v) { return bptF(v); }, {"truth_pair_pt"})
        .Define("r_ptF", [bptF](float v) { return bptF(v); }, {"pair_pt"})
        .Define("w_lnpt", "weight * std::log(double(pair_pt))");
    {   // view-only indices, independent of the procedure set (== t_eF / t_dR of the legacy procedures)
        const BinIdx beF(eetaF), bdr(edr);
        df = df.Define("t_eF", [beF](float v) { return beF(v); }, {"truth_pair_eta"})
               .Define("r_eF", [beF](float v) { return beF(v); }, {"pair_eta"})
               .Define("t_dR", [bdr](float v) { return bdr(v); }, {"truth_dr"})
               .Define("r_dR", [bdr](float v) { return bdr(v); }, {"dr"});
    }
    // per-procedure cell indices: t_cell_<P> / r_cell_<P> (flat + 0.5, -1 outside), t_e_<P>/r_e_<P>, t_3_<P>/r_3_<P>
    ROOT::RDF::RNode dfp = df;
    for (const auto& P : g_proc) {
        const BinIdx be(P.eta), bp(P.pt);
        const int ne = P.neta(), n3 = P.n3();
        dfp = dfp.Define("t_e_" + P.name, [be](float v) { return be(v); }, {"truth_pair_eta"})
                 .Define("r_e_" + P.name, [be](float v) { return be(v); }, {"pair_eta"})
                 .Define("t_p_" + P.name, [bp](float v) { return bp(v); }, {"truth_pair_pt"})
                 .Define("r_p_" + P.name, [bp](float v) { return bp(v); }, {"pair_pt"});
        if (P.third.empty()) {
            dfp = dfp.Define("t_3_" + P.name, [] { return 0; }).Define("r_3_" + P.name, [] { return 0; });
        } else {
            const BinIdx b3(P.third);
            dfp = dfp.Define("t_3_" + P.name, [b3](float v) { return b3(v); }, {P.t3col})
                     .Define("r_3_" + P.name, [b3](float v) { return b3(v); }, {P.r3col});
        }
        auto cell = [ne, n3](int p, int e, int k) {
            return (p >= 0 && e >= 0 && k >= 0) ? double((p * ne + e) * n3 + k) + 0.5 : -1.0; };
        dfp = dfp.Define("t_cell_" + P.name, cell, {"t_p_" + P.name, "t_e_" + P.name, "t_3_" + P.name})
                 .Define("r_cell_" + P.name, cell, {"r_p_" + P.name, "r_e_" + P.name, "r_3_" + P.name})
                 .Define("t_cell_v_" + P.name, [](double c) { return ROOT::RVec<double>(kNRep, c); }, {"t_cell_" + P.name})
                 .Define("r_cell_v_" + P.name, [](double c) { return ROOT::RVec<double>(kNRep, c); }, {"r_cell_" + P.name});
    }

    // ================= pass 1: eps_A cells (per replica), half-B fine reco/truth for the reweighting
    auto dA = strict_same_sample ? dfp.Filter("true") : dfp.Filter("half == 0");
    auto dB = strict_same_sample ? dfp.Filter("true") : dfp.Filter("half == 1");
    std::vector<ROOT::RDF::RResultPtr<TH2D>> hA_T, hA_R;
    std::vector<ROOT::RDF::RResultPtr<TH1D>> hA_Rln;   // replica-0 sum w ln(reco pT) per cell (interpolation nodes)
    std::vector<ROOT::RDF::RResultPtr<ULong64_t>> nT_out, nR_out;   // inT / inR pairs outside the procedure's cells
    for (const auto& P : g_proc) {
        const int nc = P.npt() * P.neta() * P.n3();
        auto m = [&](const std::string& n) { return ROOT::RDF::TH2DModel(n.c_str(), "", kNRep, 0, kNRep, nc, 0, nc); };
        hA_Rln.push_back(dA.Filter("inR && r_cell_" + P.name + " > 0")
                           .Histo1D(ROOT::RDF::TH1DModel(("hA_Rln_" + P.name).c_str(), "", nc, 0, nc), "r_cell_" + P.name, "w_lnpt"));
        hA_T.push_back(dA.Filter("inT && t_cell_" + P.name + " > 0").Histo2D(m("hA_T_" + P.name), "rep_x", "t_cell_v_" + P.name, "wrep"));
        hA_R.push_back(dA.Filter("inR && r_cell_" + P.name + " > 0").Histo2D(m("hA_R_" + P.name), "rep_x", "r_cell_v_" + P.name, "wrep"));
        nT_out.push_back(dfp.Filter("inT && t_cell_" + P.name + " < 0").Count());
        nR_out.push_back(dfp.Filter("inR && r_cell_" + P.name + " < 0").Count());
    }
    auto fineModel = [&](const char* n) {
        return ROOT::RDF::TH2DModel(n, "", npt, 0, npt, nfine, fine.data()); };
    auto hB_Rfine = dB.Filter("inR && r_pt >= 0").Define("r_pt_d", "r_pt + 0.5")
                      .Histo2D(fineModel("hB_Rfine"), "r_pt_d", "pair_eta", "weight");
    auto hB_Tfine = dB.Filter("inT").Define("t_pt_d", "t_pt + 0.5")
                      .Histo2D(fineModel("hB_Tfine"), "t_pt_d", "truth_pair_eta", "weight");
    auto nA = dA.Count(), nB = dB.Count();
    std::cout << "[pass 1] running ...\n";
    std::cout << "[pass 1] pairs half A " << *nA << ", half B " << *nB << "\n";
    if (strict_same_sample ? (*nA != *nB) : (*nA < 0.45 * (*nA + *nB) || *nB < 0.45 * (*nA + *nB)))
        throw std::runtime_error(strict_same_sample ? "strict mode: eps and closure samples differ in size"
                                                    : "event split is not ~50/50: the event hash does not vary");

    // ---- eps_A per procedure and replica, mirroring PairRecoEffRecoBinnedEvaluator::Eval (3D -> 2D -> inclusive)
    g_eps3.assign(nproc, {}); g_eps2.assign(nproc, {}); g_epsI.assign(nproc, std::vector<double>(kNRep, 0.));
    g_node3.assign(nproc, {}); g_node2.assign(nproc, {});
    for (int ip = 0; ip < nproc; ++ip) {
        const Proc& P = g_proc[ip];
        const int npt = P.npt(), ne = P.neta(), n3 = P.n3(), nc = npt * ne * n3;
        {   // interpolation nodes from replica 0 (sum w ln pT / sum w over the half-A numerator R)
            g_node3[ip].assign(nc, 0.); g_node2[ip].assign(npt * ne, 0.);
            std::vector<double> l2(npt * ne, 0.), w2(npt * ne, 0.);
            for (int c = 0; c < nc; ++c) {
                const double l = hA_Rln[ip]->GetBinContent(c + 1), w = hA_R[ip]->GetBinContent(1, c + 1);
                if (w > 0) g_node3[ip][c] = l / w;
                l2[c / n3] += l; w2[c / n3] += w;
            }
            for (int i = 0; i < npt * ne; ++i) if (w2[i] > 0) g_node2[ip][i] = l2[i] / w2[i];
        }
        g_eps3[ip].assign(kNRep, std::vector<double>(nc, 0.));
        g_eps2[ip].assign(kNRep, std::vector<double>(npt * ne, 0.));
        for (int r = 0; r < kNRep; ++r) {
            double sT = 0, sR = 0;
            std::vector<double> t2(npt * ne, 0.), r2(npt * ne, 0.);
            for (int c = 0; c < nc; ++c) {
                const double t = hA_T[ip]->GetBinContent(r + 1, c + 1), x = hA_R[ip]->GetBinContent(r + 1, c + 1);
                g_eps3[ip][r][c] = (t > 0 && x > 0) ? x / t : 0.;
                t2[c / n3] += t; r2[c / n3] += x; sT += t; sR += x;
            }
            for (int i = 0; i < npt * ne; ++i) g_eps2[ip][r][i] = (t2[i] > 0 && r2[i] > 0) ? r2[i] / t2[i] : 0.;
            g_epsI[ip][r] = sT > 0 ? sR / sT : 0.;
        }
        int n_empty3 = 0, n_empty2 = 0;
        for (int c = 0; c < nc; ++c) if (g_eps3[ip][0][c] <= 0) ++n_empty3;
        for (int i = 0; i < npt * ne; ++i) if (g_eps2[ip][0][i] <= 0) ++n_empty2;
        std::cout << "[eps_A " << P.name << "] inclusive " << g_epsI[ip][0] << ", empty cells " << n_empty3 << "/" << nc
                  << " (2D " << n_empty2 << "/" << npt * ne << "); inT outside cells " << *nT_out[ip]
                  << ", inR outside cells " << *nR_out[ip] << "\n";
    }

    // ---- reweighting w_k(group, fine eta)
    std::unique_ptr<TFile> fd(TFile::Open(SmoothnessDataFile(true).c_str(), "READ"));
    if (!fd || fd->IsZombie()) throw std::runtime_error("cannot open " + SmoothnessDataFile(true));
    std::vector<std::vector<double>> D(ngroup, std::vector<double>(nfine, 0.)), Rw(D), Rw2(D), Tt(D);
    for (int k = 0; k < npt; ++k) {
        auto* h = (TH1D*)fd->Get(Form("h_pair_eta_fine_trig_pt%d", k));
        if (!h) throw std::runtime_error(Form("missing h_pair_eta_fine_trig_pt%d", k));
        if (h->GetNbinsX() != nfine || std::fabs(h->GetXaxis()->GetXmin() - fine.front()) > 1e-6
            || std::fabs(h->GetXaxis()->GetXmax() - fine.back()) > 1e-6)
            throw std::runtime_error("data fine eta axis differs from PairEtaFineSmoothnessBins()");
        for (int f = 0; f < nfine; ++f) {
            const int g = g_group[k];
            D[g][f]  += h->GetBinContent(f + 1);
            Rw[g][f] += hB_Rfine->GetBinContent(k + 1, f + 1);
            Rw2[g][f] += std::pow(hB_Rfine->GetBinError(k + 1, f + 1), 2);
            Tt[g][f] += hB_Tfine->GetBinContent(k + 1, f + 1);
        }
    }
    g_w.assign(ngroup, std::vector<double>(nfine, 1.));
    int n_guard = 0;
    for (int g = 0; g < ngroup; ++g)
        for (int e = 0; e < neta; ++e) {
            double sv = 0, st = 0;
            std::vector<int> valid(nfine, 0);
            for (int f = 0; f < nfine; ++f) {
                const double c = 0.5 * (fine[f] + fine[f + 1]);
                if (c < eeta[e] || c >= eeta[e + 1]) continue;
                const double neff = Rw2[g][f] > 0 ? Rw[g][f] * Rw[g][f] / Rw2[g][f] : 0.;
                if (neff >= kMinNeff && D[g][f] > 0) { valid[f] = 1; g_w[g][f] = D[g][f] / Rw[g][f]; sv += g_w[g][f] * Tt[g][f]; st += Tt[g][f]; }
                else ++n_guard;
            }
            for (int f = 0; f < nfine; ++f) if (valid[f]) g_w[g][f] *= (sv > 0 ? st / sv : 1.);
        }
    std::cout << "[reweight] fine bins at w = 1 (guard): " << n_guard << "/" << ngroup * nfine << "\n";

    // ================= pass 2: closure on half B
    auto eps_raw = [](int ip, int r, int p, int e, int k) {   // == Eval chain: 3D -> 2D -> inclusive (no floor)
        const int ne = g_proc[ip].neta(), n3 = g_proc[ip].n3();
        double v = g_eps3[ip][r][(p * ne + e) * n3 + k];
        if (v <= 0) v = g_eps2[ip][r][p * ne + e];
        if (v <= 0) v = g_epsI[ip][r];
        return v;
    };
    auto node_of = [](int ip, int r, int p, int e, int k) {   // == Eval: the node of the level eps_raw uses
        const Proc& P = g_proc[ip];
        const int ne = P.neta(), n3 = P.n3();
        if (g_eps3[ip][r][(p * ne + e) * n3 + k] > 0) return g_node3[ip][(p * ne + e) * n3 + k];
        if (g_eps2[ip][r][p * ne + e] > 0) return g_node2[ip][p * ne + e];
        return 0.5 * (std::log(P.pt[p]) + std::log(P.pt[p + 1]));
    };
    auto eps_of = [eps_raw, node_of](int ip, int r, int p, int e, int k, double pt) {   // == Eval; floor kMinEff
        double v = eps_raw(ip, r, p, e, k);
        if (g_proc[ip].interp)
            v = PairRecoEffRecoBinnedEvaluator::InterpLnPt(std::log(pt), p, g_proc[ip].npt(),
                    [&](int i) { return eps_raw(ip, r, i, e, k); }, [&](int i) { return node_of(ip, r, i, e, k); });
        return v < PairRecoEffRecoBinnedEvaluator::kMinEff ? PairRecoEffRecoBinnedEvaluator::kMinEff : v;
    };
    ROOT::RDF::RNode dB2 = dB
        .Define("w_rw", [](int tp, int tf) { return (tp >= 0 && tf >= 0) ? g_w[g_group[tp]][tf] : 1.0; }, {"t_pt", "t_fine"})
        .Define("wtruth_rw", "wrep * w_rw")
        .Define("t_pt150", [bpt150](float v) { return bpt150(v); }, {"truth_pair_pt"})
        .Define("r_pt150", [bpt150](float v) { return bpt150(v); }, {"pair_pt"});
    for (int ip = 0; ip < nproc; ++ip) {
        const std::string n = g_proc[ip].name;
        dB2 = dB2.Define("wcorr_" + n, [eps_of, ip](const ROOT::RVec<double>& wr, int p, int e, int k, float pt) {
                     ROOT::RVec<double> o(kNRep, 0.);
                     if (p < 0 || e < 0 || k < 0) return o;   // reco outside this procedure's cells: not correctable
                     for (int r = 0; r < kNRep; ++r) o[r] = wr[r] / eps_of(ip, r, p, e, k, pt);
                     return o; }, {"wrep", "r_p_" + n, "r_e_" + n, "r_3_" + n, "pair_pt"})
                 .Define("wcorr_" + n + "_rw", "wcorr_" + n + " * w_rw");
    }

    struct View { std::string name; int nbin; std::string tdef, rdef; };
    const int nptF = eptF.size() - 1;
    std::vector<View> views = {
        {"pt_in_eta", neta * npt150, Form("(t_eta >= 0 && t_pt150 >= 0) ? t_eta * %d + t_pt150 + 0.5 : -1.", npt150),
                                     Form("(r_eta >= 0 && r_pt150 >= 0) ? r_eta * %d + r_pt150 + 0.5 : -1.", npt150)},
        {"eta_in_pt", npt * neta,    Form("(t_pt >= 0 && t_eta >= 0) ? t_pt * %d + t_eta + 0.5 : -1.", neta),
                                     Form("(r_pt >= 0 && r_eta >= 0) ? r_pt * %d + r_eta + 0.5 : -1.", neta)},
        {"m_in_pt",   npt * nm,      Form("(t_pt >= 0 && t_m >= 0) ? t_pt * %d + t_m + 0.5 : -1.", nm),
                                     Form("(r_pt >= 0 && r_m >= 0) ? r_pt * %d + r_m + 0.5 : -1.", nm)},
        {"etafine_in_pt", npt * ((int)eetaF.size() - 1),
                                     Form("(t_pt >= 0 && t_eF >= 0) ? t_pt * %d + t_eF + 0.5 : -1.", (int)eetaF.size() - 1),
                                     Form("(r_pt >= 0 && r_eF >= 0) ? r_pt * %d + r_eF + 0.5 : -1.", (int)eetaF.size() - 1)},
        {"dr_in_pt",  npt * ((int)edr.size() - 1),
                                     Form("(t_pt >= 0 && t_dR >= 0) ? t_pt * %d + t_dR + 0.5 : -1.", (int)edr.size() - 1),
                                     Form("(r_pt >= 0 && r_dR >= 0) ? r_pt * %d + r_dR + 0.5 : -1.", (int)edr.size() - 1)}};
    if (ptfine) {   // + pair pT on the reco-eff axis
        views.push_back({"ptfine_in_eta", neta * nptF, Form("(t_eta >= 0 && t_ptF >= 0) ? t_eta * %d + t_ptF + 0.5 : -1.", nptF),
                                                       Form("(r_eta >= 0 && r_ptF >= 0) ? r_eta * %d + r_ptF + 0.5 : -1.", nptF)});
    }
    std::vector<ROOT::RDF::RResultPtr<TH2D>> out;
    for (const auto& v : views) {
        auto dv = dB2.Define("tb_" + v.name, v.tdef).Define("rb_" + v.name, v.rdef)
                     .Define("tbv_" + v.name, [](double b) { return ROOT::RVec<double>(kNRep, b); }, {"tb_" + v.name})
                     .Define("rbv_" + v.name, [](double b) { return ROOT::RVec<double>(kNRep, b); }, {"rb_" + v.name});
        auto dT = dv.Filter("inT && tb_" + v.name + " > 0");
        auto dR = dv.Filter("inR && rb_" + v.name + " > 0");
        auto m = [&](const std::string& n) { return ROOT::RDF::TH2DModel(n.c_str(), "", kNRep, 0, kNRep, v.nbin, 0, v.nbin); };
        out.push_back(dT.Histo2D(m("h_" + v.name + "_truth_nom"), "rep_x", "tbv_" + v.name, "wrep"));
        out.push_back(dT.Histo2D(m("h_" + v.name + "_truth_rw"),  "rep_x", "tbv_" + v.name, "wtruth_rw"));
        for (const auto& P : g_proc) {
            out.push_back(dR.Histo2D(m("h_" + v.name + "_corr_" + P.name + "_nom"), "rep_x", "rbv_" + v.name, "wcorr_" + P.name));
            out.push_back(dR.Histo2D(m("h_" + v.name + "_corr_" + P.name + "_rw"),  "rep_x", "rbv_" + v.name, "wcorr_" + P.name + "_rw"));
        }
    }
    std::cout << "[pass 2] running ...\n";

    TFile fout(out_file.c_str(), "RECREATE");
    for (auto& h : out) h->Write();
    for (int ip = 0; ip < nproc; ++ip) { hA_T[ip]->Write(); hA_R[ip]->Write(); }
    hB_Rfine->Write(); hB_Tfine->Write();
    TH2D hw("h_reweight", ";p_{T} group;#eta^{pair} fine", ngroup, 0, ngroup, nfine, fine.data());
    for (int g = 0; g < ngroup; ++g) for (int f = 0; f < nfine; ++f) hw.SetBinContent(g + 1, f + 1, g_w[g][f]);
    hw.Write();
    TVectorD vpt(ept.size(), ept.data()), veta(eeta.size(), eeta.data()), vm(em.size(), em.data()), vpt150(ept150.size(), ept150.data());
    TVectorD vetaF(eetaF.size(), eetaF.data()), vdr(edr.size(), edr.data()), vptF(eptF.size(), eptF.data());
    vptF.Write("edges_pt_reco_effcy");
    {
        std::string pl;
        for (const auto& P : g_proc) pl += (pl.empty() ? "" : ",") + P.name;
        TNamed("procedures", pl.c_str()).Write();
    }
    vpt.Write("edges_pt"); veta.Write("edges_eta"); vm.Write("edges_m"); vpt150.Write("edges_pt150");
    vetaF.Write("edges_eta_fine"); vdr.Write("edges_dr");
    TNamed("input", in_file.c_str()).Write();
    TNamed("data_reweight_input", SmoothnessDataFile(true).c_str()).Write();
    TNamed("working_point", wp.c_str()).Write();
    TNamed("mode", strict_same_sample ? "strict_same_sample: eps and closure on the SAME full sample (no split)"
                                      : "split: eps from half 0, closure on half 1").Write();
    TNamed("definition", strict_same_sample ? "STRICT same-sample closure: eps = N[R]/N[T] per procedure from the FULL sample, closure on "
                         "the SAME full sample (no split; only the nom prior meaningful); T = inT, R = pair_pass_<wp> && pass_signal_reco && inT (D7); "
                         "3D->2D->inclusive fallback, floor kMinEff; corr = sum_R weight/eps; x = replica (0 nominal, 1..50 Poisson bootstrap)"
                         : "Split closure: half = ev_hash(m1.ev_num,weight)&1; eps_A = N[R]/N[T] per procedure (coarse3D_m = canonical "
                         "cells; fine3D_m, fine2D = fine eta^pair <= 0.25; coarse3D_dR = dR third axis) from half 0 (3D->2D->inclusive fallback, floor kMinEff); truth = sum_{T in half 1} w*weight (truth coords), "
                         "corr = sum_{R in half 1} w*weight/eps_A (reco coords); T = inT, R = pair_pass_<wp> && pass_signal_reco && inT "
                         "(D7); nom: w=1; rw: w = D_k/R_{B,k} (fine truth eta^pair, pT groups, cell-normalised); x = replica "
                         "(0 nominal, 1..50 Poisson bootstrap per event). No trigger, no SF.").Write();
    fout.Close();
    std::cout << "[done] " << out_file << "\n";
}
