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
//                             "m_in_pt"    m (SignalMinvRecoEffcyBins) in coarse pair-pT panels.
// Output TH2D (replica, flat bin) per view x {truth, corr} x {nom, rw}: h_<view>_<series>_<variant>.
//
// Usage (from Analysis/plotting_codes/reco_effcy/reco_binned/):
//   root -l -b -q 'fill_pp24_fullsim_reco_eff_split_closure.C+(true)'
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

// eps_A tables per replica (filled between the two event loops; read-only in pass 2)
int g_npt = 0, g_neta = 0, g_nm = 0;
std::vector<std::vector<double>> g_eps3, g_eps2;   // [rep][cell], [rep][pt*neta+eta]
std::vector<double> g_epsI;                        // [rep]
std::vector<std::vector<double>> g_w;              // [pt group][fine eta bin], reweighting
std::vector<int> g_group;                          // coarse pT bin -> group
}  // namespace

void fill_pp24_fullsim_reco_eff_split_closure(bool tight_WP = true)
{
    using EV = PairRecoEffRecoBinnedEvaluator;
    const std::string wp = tight_WP ? "tight" : "medium";
    if (!tight_WP)   // D_k exists for Tight only (Medium data smoothness blocked upstream, reco-binned doc B1)
        throw std::runtime_error("split closure: the data-like reweighting input exists for the Tight WP only");
    const std::vector<double> ept = EV::PtEdges(), eeta = EV::EtaEdges(), em = EV::MinvEdges();
    const int npt = ept.size() - 1, neta = eeta.size() - 1, nm = em.size() - 1, ncell = npt * neta * nm;
    g_npt = npt; g_neta = neta; g_nm = nm;
    static const ParamsSet pms{};
    const std::vector<double> ept150 = pms.pT_bins_150;
    const int npt150 = ept150.size() - 1;
    const std::vector<double> fine = PairEtaFineSmoothnessBins();
    const int nfine = fine.size() - 1;

    // pT groups (canonical bins >= kMergeFromPtBin merged)
    g_group.assign(npt, 0);
    for (int k = 0; k < npt; ++k) g_group[k] = std::min(k, kMergeFromPtBin);
    const int ngroup = kMergeFromPtBin + 1;

    const std::string sample_dir = FullSimSampleInputDir(FullSimSampleType::pp, /*is_test_sample=*/false);
    const std::string in_file  = sample_dir + "muon_pairs_pythia_fullsim_pp24_no_data_resonance_cuts_full.root";
    const std::string out_dir  = FullSimRecoEffDir(sample_dir) + "closure/";
    const std::string out_file = out_dir + "pair_reco_eff_split_closure_pp24_full_" + wp + "WP.root";
    gSystem->mkdir(out_dir.c_str(), true);

    ROOT::EnableImplicitMT();
    TH1::SetDefaultSumw2(true);
    ROOT::RDataFrame df0("muon_pair_tree_sign2", in_file);
    const BinIdx bpt(ept), beta(eeta), bm(em), bpt150(ept150), bfine(fine);
    // ---- verbatim from fill_pp24_fullsim_pair_bin_migration.C ----
    const std::string sig_truth = ParamsSet::SignalMinvCutExpr("truth_minv") + " && "
                                + ParamsSet::SignalPairPtCutExpr("truth_pair_pt");
    const std::string sig_reco  = "(m1.reco_match && m2.reco_match) ? (" + ParamsSet::SignalMinvCutExpr("minv")
                                + " && " + ParamsSet::SignalPairPtCutExpr("pair_pt") + " && "
                                + RDFBasedHistFillingPythiaFullsim::RecoGapCutExpr() + ") : false";
    auto df = df0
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
        .Define("t_cell", [nm, neta](int p, int e, int m) { return double((p * neta + e) * nm + m) + 0.5; },
                {"t_pt", "t_eta", "t_m"})
        .Define("r_cell", [nm, neta](int p, int e, int m) {
            return (p >= 0 && e >= 0 && m >= 0) ? double((p * neta + e) * nm + m) + 0.5 : -1.0; }, {"r_pt", "r_eta", "r_m"})
        .Define("wrep", [](const ROOT::RVec<double>& p, double w) { return p * w; }, {"pois", "weight"})
        .Define("t_cell_v", [](double c) { return ROOT::RVec<double>(kNRep, c); }, {"t_cell"})
        .Define("r_cell_v", [](double c) { return ROOT::RVec<double>(kNRep, c); }, {"r_cell"})
        .Define("r_fine", [bfine](float v) { return bfine(v); }, {"pair_eta"})
        .Define("t_fine", [bfine](float v) { return bfine(v); }, {"truth_pair_eta"});

    // ================= pass 1: eps_A cells (per replica), half-B fine reco/truth for the reweighting
    auto dA = df.Filter("half == 0");
    auto dB = df.Filter("half == 1");
    auto cellModel = [&](const char* n) { return ROOT::RDF::TH2DModel(n, "", kNRep, 0, kNRep, ncell, 0, ncell); };
    auto hA_T = dA.Filter("inT").Histo2D(cellModel("hA_T"), "rep_x", "t_cell_v", "wrep");
    auto hA_R = dA.Filter("inR && r_cell > 0").Histo2D(cellModel("hA_R"), "rep_x", "r_cell_v", "wrep");
    auto fineModel = [&](const char* n) {
        return ROOT::RDF::TH2DModel(n, "", npt, 0, npt, nfine, fine.data()); };
    auto hB_Rfine = dB.Filter("inR && r_pt >= 0").Define("r_pt_d", "r_pt + 0.5")
                      .Histo2D(fineModel("hB_Rfine"), "r_pt_d", "pair_eta", "weight");
    auto hB_Tfine = dB.Filter("inT").Define("t_pt_d", "t_pt + 0.5")
                      .Histo2D(fineModel("hB_Tfine"), "t_pt_d", "truth_pair_eta", "weight");
    auto nA = dA.Count(), nB = dB.Count();
    std::cout << "[pass 1] running ...\n";
    std::cout << "[pass 1] pairs half A " << *nA << ", half B " << *nB << "\n";
    if (*nA < 0.45 * (*nA + *nB) || *nB < 0.45 * (*nA + *nB))
        throw std::runtime_error("event split is not ~50/50: the event hash does not vary");

    // ---- eps_A per replica, mirroring PairRecoEffRecoBinnedEvaluator::Eval (3D -> 2D -> inclusive)
    g_eps3.assign(kNRep, std::vector<double>(ncell, 0.));
    g_eps2.assign(kNRep, std::vector<double>(npt * neta, 0.));
    g_epsI.assign(kNRep, 0.);
    for (int r = 0; r < kNRep; ++r) {
        double sT = 0, sR = 0;
        std::vector<double> t2(npt * neta, 0.), r2(npt * neta, 0.);
        for (int c = 0; c < ncell; ++c) {
            const double t = hA_T->GetBinContent(r + 1, c + 1), x = hA_R->GetBinContent(r + 1, c + 1);
            g_eps3[r][c] = (t > 0 && x > 0) ? x / t : 0.;
            t2[c / nm] += t; r2[c / nm] += x; sT += t; sR += x;
        }
        for (int i = 0; i < npt * neta; ++i) g_eps2[r][i] = (t2[i] > 0 && r2[i] > 0) ? r2[i] / t2[i] : 0.;
        g_epsI[r] = sT > 0 ? sR / sT : 0.;
    }
    int n_empty3 = 0;
    for (int c = 0; c < ncell; ++c) if (g_eps3[0][c] <= 0) ++n_empty3;
    std::cout << "[eps_A] inclusive " << g_epsI[0] << ", empty 3D cells (fallback) " << n_empty3 << "/" << ncell << "\n";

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
    auto eps_of = [](int r, int p, int e, int m) {   // == Eval: 3D -> 2D -> inclusive; floor kMinEff
        double v = g_eps3[r][(p * g_neta + e) * g_nm + m];
        if (v <= 0) v = g_eps2[r][p * g_neta + e];
        if (v <= 0) v = g_epsI[r];
        return v < PairRecoEffRecoBinnedEvaluator::kMinEff ? PairRecoEffRecoBinnedEvaluator::kMinEff : v;
    };
    auto dB2 = dB
        .Define("w_rw", [](int tp, int tf) { return (tp >= 0 && tf >= 0) ? g_w[g_group[tp]][tf] : 1.0; }, {"t_pt", "t_fine"})
        .Define("wcorr", [eps_of](const ROOT::RVec<double>& wr, int p, int e, int m) {
            ROOT::RVec<double> o(kNRep, 0.);
            if (p < 0 || e < 0 || m < 0) return o;
            for (int r = 0; r < kNRep; ++r) o[r] = wr[r] / eps_of(r, p, e, m);
            return o; }, {"wrep", "r_pt", "r_eta", "r_m"})
        .Define("wtruth_rw", "wrep * w_rw").Define("wcorr_rw", "wcorr * w_rw")
        .Define("t_pt150", [bpt150](float v) { return bpt150(v); }, {"truth_pair_pt"})
        .Define("r_pt150", [bpt150](float v) { return bpt150(v); }, {"pair_pt"});

    struct View { std::string name; int nbin; std::string tdef, rdef; };
    const std::vector<View> views = {
        {"pt_in_eta", neta * npt150, Form("(t_eta >= 0 && t_pt150 >= 0) ? t_eta * %d + t_pt150 + 0.5 : -1.", npt150),
                                     Form("(r_eta >= 0 && r_pt150 >= 0) ? r_eta * %d + r_pt150 + 0.5 : -1.", npt150)},
        {"eta_in_pt", npt * neta,    Form("(t_pt >= 0 && t_eta >= 0) ? t_pt * %d + t_eta + 0.5 : -1.", neta),
                                     Form("(r_pt >= 0 && r_eta >= 0) ? r_pt * %d + r_eta + 0.5 : -1.", neta)},
        {"m_in_pt",   npt * nm,      Form("(t_pt >= 0 && t_m >= 0) ? t_pt * %d + t_m + 0.5 : -1.", nm),
                                     Form("(r_pt >= 0 && r_m >= 0) ? r_pt * %d + r_m + 0.5 : -1.", nm)}};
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
        out.push_back(dR.Histo2D(m("h_" + v.name + "_corr_nom"),  "rep_x", "rbv_" + v.name, "wcorr"));
        out.push_back(dR.Histo2D(m("h_" + v.name + "_corr_rw"),   "rep_x", "rbv_" + v.name, "wcorr_rw"));
    }
    std::cout << "[pass 2] running ...\n";

    TFile fout(out_file.c_str(), "RECREATE");
    for (auto& h : out) h->Write();
    hA_T->Write(); hA_R->Write(); hB_Rfine->Write(); hB_Tfine->Write();
    TH2D hw("h_reweight", ";p_{T} group;#eta^{pair} fine", ngroup, 0, ngroup, nfine, fine.data());
    for (int g = 0; g < ngroup; ++g) for (int f = 0; f < nfine; ++f) hw.SetBinContent(g + 1, f + 1, g_w[g][f]);
    hw.Write();
    TVectorD vpt(ept.size(), ept.data()), veta(eeta.size(), eeta.data()), vm(em.size(), em.data()), vpt150(ept150.size(), ept150.data());
    vpt.Write("edges_pt"); veta.Write("edges_eta"); vm.Write("edges_m"); vpt150.Write("edges_pt150");
    TNamed("input", in_file.c_str()).Write();
    TNamed("data_reweight_input", SmoothnessDataFile(true).c_str()).Write();
    TNamed("working_point", wp.c_str()).Write();
    TNamed("definition", "Split closure: half = ev_hash(m1.ev_num,weight)&1; eps_A = N[R]/N[T] on canonical coarse 3D cells from "
                         "half 0 (3D->2D->inclusive fallback, floor kMinEff); truth = sum_{T in half 1} w*weight (truth coords), "
                         "corr = sum_{R in half 1} w*weight/eps_A (reco coords); T = inT, R = pair_pass_<wp> && pass_signal_reco && inT "
                         "(D7); nom: w=1; rw: w = D_k/R_{B,k} (fine truth eta^pair, pT groups, cell-normalised); x = replica "
                         "(0 nominal, 1..50 Poisson bootstrap per event). No trigger, no SF.").Write();
    fout.Close();
    std::cout << "[done] " << out_file << "\n";
}
