// =================================================================================================
// fill_overlay_fullsim_reco_eff_split_closure.C
//
// HIJING-overlay port of fill_pp24_fullsim_reco_eff_split_closure.C: the SPLIT-SAMPLE and STRICT same-sample
// closures of the bin-by-bin reco efficiency on the Pythia8 + HIJING overlay FULL production (Pb+Pb 2024
// conditions, config set b0to12p), ONE EVENT CLASS per run: binning "" / "ntrk" (DEFAULT, docs/tracking/pbpb_reco_eff_ntrk_binning.md)
// = N_trk^{HI Tight} class ctr_bin of PbPbRecoEffNtrkBins.h (key overlay_ntrk); "ctr" = the frozen occupancy-centrality class ctr_bin
// of PbPbBaseClass's "default" binning (key overlay); sample = GetPairRecoEffSample(OverlayRecoEffKey(false, binning), 24, ctr_bin).
//
// PROCEDURE = the pp macro's header, unchanged (halves by event hash; eps_A = N[R]/N[T] on the procedure's cells
// with the D11 numerator (truth anywhere incl. out-of-T migration-in; reverts D7), evaluated like PairRecoEffRecoBinnedEvaluator::Eval: 3D -> 2D -> inclusive, floor kMinEff;
// priors nom / rw; procedures (default ptfine mode, D17) coarse3D_m, ptfine3D_m, ptfine3D_m_interp, or in the opt-in
// coarse-pT study coarse3D_m, fine3D_m, fine2D, coarse3D_dR; views pt_in_eta, eta_in_pt, m_in_pt, etafine_in_pt, dr_in_pt (+ ptfine_in_eta); kNRep Poisson(1)
// bootstrap replicas per EVENT; strict mode = no split; NO trigger, NO muon SFs).
//
// WHY A COPY: the pp core is one function with the pp input/output paths (pp L186-190), the pp data target
// (SmoothnessDataFile, pp L329-337), a Tight-only guard (pp L151) and "Pythia pp24" texts hardcoded, so it cannot be
// #included and parameterized without editing it. This file mirrors pp L91-145 (helpers) and L153-468 (core) line by
// line; the ONLY differences are:
//   (1) sample/paths: GetPairRecoEffSample(OverlayRecoEffKey(false, binning), 24, ctr_bin, out_dir) -- input S.ntup_path, output
//       S.reco_dir + "closure/pair_reco_eff_split_closure_<S.product_label>_<wp>WP[_strict_same_sample][_ptcoarse].root";
//   (2) population: tree muon_pair_tree_sign2 (all truth OS pairs), event class S.ClassFilter (S.class_col in [S.class_lo, S.class_hi))
//       applied FIRST, exactly as the overlay migration filler (fill_pp24_fullsim_pair_bin_migration.C L117-122);
//       then the SAME truth/reco signal builders (verbatim block). Weight `weight` (AMI x isospin x vertex-z x b-interval,
//       set by the NTuple processing; PythiaAlgCoreT.c ProcessDataHook, config-set branch).
//   (3) EVENT KEY: hash of (m1.ev_kin, m1.ev_beam, m1.ev_num) instead of pp's (m1.ev_num, weight). Check (2026-11-12):
//       in the fullsim branch of PythiaAlgCoreT.c ProcessDataHook, ev_num = jev = the entry index in the (pT-hat slice,
//       beam) TChain that chains ALL files and ALL (z, b) configs of that slice+beam -- NOT a per-file index -- and the
//       per-kin jobs each process complete chains before the hadd, so (kin, beam, ev_num) is unique per event by
//       construction. The per-pair weight is constant within an event (fullsim_weight_factor, set per event), so the
//       pp key is also per-event constant; on the on-disk QA file: 1047194 OS pairs, 1019301 events, 0 events with
//       varying weight / centrality / config, 0 (ev_num, weight) collisions. The integer key is preferred because it
//       does not rely on float weights of different (kin, beam, config) never coinciding.
//   (4) rw target D_k = Pb+Pb DATA (user decision D6, 2026-11-12): fill_pbpb_data_pair_eta_smoothness.C, crossx
//       selection, years PbPbRwYears() SUMMED, the SAME event class, weight * w_trig (the CURRENT Pb+Pb crossx
//       per-pair trigger weight); histograms h_pair_eta_fine_trig<S.ctr_tag>_pt<k> (_ctr<lo>_<hi> | _ntrk<lo>_<hi>) of PbPbRwCombinedFile(wp).
//       !! The rw target must be REVISITED once the Pb+Pb trigger efficiencies are finalized (user): it is filled with
//       the trigger weight as it stands today. !!
//       Both WPs are allowed (the Pb+Pb D_k exists per WP; pp has Tight only). In STRICT mode only the nom prior is
//       meaningful, so a missing D_k file there gives rw := nom (w = 1, recorded in TNamed "data_reweight_input");
//       in split mode it THROWS.
//   (5) PROCEDURE SET (D17, user 2026-11-23: the overlay reco eff is on the pp fine low-pT axis): ptfine = true is the
//       DEFAULT -- procedures coarse3D_m, ptfine3D_m, ptfine3D_m_interp (NOMINAL = the applied pp procedure), unsuffixed
//       output; ptfine = false = the coarse-pT eta/m-axis procedure study (coarse3D_m, fine3D_m, fine2D, coarse3D_dR),
//       opt-in, output suffix "_ptcoarse". Views, D_k panels and pT groups are on the coarse
//       PairRecoEffRecoBinnedEvaluator::PtEdges() in both modes (as pp: fill_pp24_fullsim_reco_eff_split_closure.C).
//   (6) test knobs (default off): ntup_override (another NTuple-processing file, recorded), rw_data_dir (directory of a
//       test D_k file, never in usatlasdata) and max_entries > 0
//       (first N tree entries, single-threaded Range) -- for functional tests only.
//   (7) with_minv_integrated (opt-in, default false; ptfine mode only; docs/tracking/pbpb_reco_eff_ntrk_binning.md, 2026-12-15):
//       adds the 2+1D procedure ptfine2D_interp = eps(pT fine, eta^pair) with m_mumu INTEGRATED (N[R]/N[T] summed over the m
//       cells, = the evaluator's m-integrated 2D level), ln-pT interpolation between its own N[R]-weighted ln pT nodes,
//       fallback 2D -> inclusive, floor kMinEff -- the nominal ptfine3D_m_interp with the m axis removed. Output suffix
//       "_with2D" (the production closure files without it stay untouched); the other procedures are unchanged.
//   (8) ctr_bin_last (opt-in STUDY, default -1 = off; binning "ntrk" only; docs/tracking/pbpb_reco_eff_ntrk_binning.md 2026-12-15 (b)):
//       MERGED N_trk class = PbPbRecoEffNtrk classes ctr_bin..ctr_bin_last, ntrk_HItight in [Lo(ctr_bin), Hi(ctr_bin_last)); the
//       canonical edges are NOT changed. Tag / product label "_ntrk<lo>_<hi>" of the merged range (no production class carries
//       it). D_k = the SUM of the member classes' data histograms (additive yields). Every closure view is ALSO filled per member
//       class (histogram suffix "_member_ntrk<lo>_<hi>", the merged eps applied to that member's pairs) -> N_trk bias of merging.
//
// Usage (from Analysis/plotting_codes/reco_effcy/reco_binned/; needs the D_k file for split mode):
//   root -l -b -q 'fill_overlay_fullsim_reco_eff_split_closure.C+(0)'                 // 0-5 %, Tight, split (fine pT, nominal)
//   root -l -b -q 'fill_overlay_fullsim_reco_eff_split_closure.C+(0,true,true)'       // strict same-sample
//   root -l -b -q 'fill_overlay_fullsim_reco_eff_split_closure.C+(0,true,false,false)' // coarse-pT eta/m study, split
//   test: (0, true, false, true, "<scratch out_dir>", "", 200000, "<scratch D_k dir>")  // overrides never in usatlasdata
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
#include "../pair_reco_eff_sample_cfg.h"
#include "pair_eta_smoothness_common.h"
#include "pbpb_pair_eta_smoothness_common.h"

namespace ovl_split {   // == pp L91-145 (own namespace: never collides with the pp macro in one session)
const int kNRep = 51;            // replica 0 = nominal, 1..50 = Poisson(1) bootstrap
const int kMergeFromPtBin = 4;   // == syst_pp24_pair_eta_within_cell_shape.cxx
const double kMinNeff = 20.;     // reweighting guard on the half-B fine reco numerator
// DATA-side guard (user 2026-11-12, pbpb_overlay_full_efficiencies.md): a fine eta^pair bin is reweighted only if the Pb+Pb
// data target has >= kMinDataCounts RAW pairs in it (Poisson error <~ 30 %); otherwise w = 1. A reasonable guess for a
// DIAGNOSTIC closure only -- a refined count requirement + smoothing of the data target is a future task (pp and Pb+Pb).
const double kMinDataCounts = 10.;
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

int g_npt = 0;
std::vector<Proc> g_proc;
std::vector<std::vector<std::vector<double>>> g_eps3, g_eps2;   // [proc][rep][cell], [proc][rep][pt*neta+eta]
std::vector<std::vector<double>> g_epsI;                       // [proc][rep]
std::vector<std::vector<double>> g_node3, g_node2;             // [proc][cell], [proc][pt*neta+eta]: mean ln reco pT, replica 0
std::vector<std::vector<double>> g_w;              // [pt group][fine eta bin], reweighting
std::vector<int> g_group;                          // coarse pT bin -> group
}  // namespace ovl_split

void fill_overlay_fullsim_reco_eff_split_closure(int ctr_bin, bool use_tight = true, bool strict_same_sample = false,
                                                 bool ptfine = true, std::string out_dir = "",
                                                 std::string ntup_override = "", long long max_entries = -1,
                                                 std::string rw_data_dir = "", std::string binning = "",
                                                 bool with_minv_integrated = false, int ctr_bin_last = -1)
{
    using namespace ovl_split;
    using EV = PairRecoEffRecoBinnedEvaluator;
    // binning "ntrk" (default, docs/tracking/pbpb_reco_eff_ntrk_binning.md): ctr_bin = N_trk^{HI Tight} class; "ctr" = frozen centrality
    PairRecoEffSample S = GetPairRecoEffSample(OverlayRecoEffKey(false, binning), 24, ctr_bin, out_dir);
    std::vector<int> members{ctr_bin};   // N_trk classes in the event class (header (8)); one unless merged
    if (ctr_bin_last >= 0) {   // header (8): merged N_trk class study
        if (S.class_kind != "ntrk") throw std::runtime_error("ctr_bin_last needs binning ntrk");
        if (ctr_bin_last <= ctr_bin || ctr_bin_last >= PbPbRecoEffNtrk::NBins())
            throw std::runtime_error(Form("ctr_bin_last %d must be in (%d, %d)", ctr_bin_last, ctr_bin, PbPbRecoEffNtrk::NBins()));
        for (int j = ctr_bin + 1; j <= ctr_bin_last; ++j) members.push_back(j);
        const std::string old_tag = S.ctr_tag, old_prov = S.class_prov;
        S.class_hi = PbPbRecoEffNtrk::Hi(ctr_bin_last);
        S.class_hi_str = PbPbRecoEffNtrk::HiStr(ctr_bin_last);
        S.ctr_tag = "_ntrk" + std::to_string(S.class_lo) + "_" + S.class_hi_str;
        if (S.product_label.size() < old_tag.size() || S.product_label.compare(S.product_label.size() - old_tag.size(), old_tag.size(), old_tag) != 0)
            throw std::runtime_error("product label " + S.product_label + " does not end with " + old_tag);
        S.product_label = S.product_label.substr(0, S.product_label.size() - old_tag.size()) + S.ctr_tag;
        S.class_prov = "N_trk^HI-Tight [" + std::to_string(S.class_lo) + ", " + S.class_hi_str + ") (MERGED study class = classes "
                     + std::to_string(ctr_bin) + ".." + std::to_string(ctr_bin_last) + ")";
        const size_t ip = S.text_table.find(old_prov);
        if (ip == std::string::npos) throw std::runtime_error("class provenance not in the sample text");
        S.text_table.replace(ip, old_prov.size(), S.class_prov);
    }
    const std::string wp = use_tight ? "tight" : "medium";
    const std::vector<double> ept = EV::PtEdges(), eeta = EV::EtaEdges(), em = EV::MinvEdges();   // views / D_k / groups (coarse)
    if (S.pt_edges != EV::PtEdgesRecoEffcy())
        throw std::runtime_error("overlay split closure: the FULL overlay product axis (" + S.pt_binning_name + ") is not the "
                                 "pp fine pair_pt_reco_effcy_bins of D17 (PAIR_RECO_EFF_OVERLAY_PTCOARSE set?)");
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
    if (with_minv_integrated) {   // header (7)
        if (!ptfine) throw std::runtime_error("with_minv_integrated needs the ptfine procedure set");
        g_proc.push_back({"ptfine2D_interp", eeta, std::vector<double>{}, "", "", eptF, true});
    }
    const int nproc = g_proc.size();
    std::cout << "[setup] " << S.text_table << "; fine eta^pair edges:";
    for (double x : eetaF) std::cout << " " << x;
    std::cout << " (" << eetaF.size() - 1 << " bins); dR edges:";
    for (double x : edr) std::cout << " " << x;
    std::cout << "; coarse pT bins " << npt << "\n";

    g_group.assign(npt, 0);
    for (int k = 0; k < npt; ++k) g_group[k] = std::min(k, kMergeFromPtBin);
    const int ngroup = kMergeFromPtBin + 1;

    const std::string in_file  = ntup_override.empty() ? S.ntup_path : ntup_override;
    const std::string cdir     = S.reco_dir + "closure/";
    const std::string out_file = cdir + "pair_reco_eff_split_closure_" + S.product_label + "_" + wp + "WP"
                               + (strict_same_sample ? "_strict_same_sample" : "") + (ptfine ? "" : "_ptcoarse")
                               + (with_minv_integrated ? "_with2D" : "") + ".root";
    const std::string d_file   = PbPbRwCombinedFile(use_tight, rw_data_dir);   // rw_data_dir: test override
    std::cout << "[io] input " << in_file << "\n[io] data rw target " << d_file << "\n[io] output " << out_file << "\n";
    gSystem->mkdir(cdir.c_str(), true);

    if (max_entries > 0) ROOT::DisableImplicitMT();   // Range is single-threaded only
    else ROOT::EnableImplicitMT();
    TH1::SetDefaultSumw2(true);
    ROOT::RDataFrame df_all("muon_pair_tree_sign2", in_file);
    ROOT::RDF::RNode df_rng = df_all;
    if (max_entries > 0) df_rng = df_all.Range(max_entries);
    // FULL overlay (D26): event-geometry weights + OCCUPANCY-matched centrality (weight, avg_centrality redefined) -- as the
    // bin-migration filler, so eps and the closure populations are the weighted ones.
    if (S.evgeo_weighted) df_rng = OverlayEvGeo::ApplyPair(df_rng, in_file);
    // ---- event class (centrality or N_trk^{HI Tight}): == fill_pp24_fullsim_pair_bin_migration.C (overlay branch) ----
    const int lo = S.class_lo, hi = S.class_hi;
    ROOT::RDF::RNode df0 = S.ClassFilter(df_rng);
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
        .Define("inR", "pair_pass_" + wp + " && pass_signal_reco")   // D11 numerator (2026-11-23, reverts D7): truth anywhere
        // event key (header (3)): (pT-hat slice, beam, entry index in that slice+beam chain)
        .Define("ev_hash", [](int kin, int beam, int n) {
            return Mix(Mix(Mix(uint64_t(uint32_t(kin))) ^ uint64_t(uint32_t(beam))) ^ uint64_t(uint32_t(n))); },
            {"m1.ev_kin", "m1.ev_beam", "m1.ev_num"})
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
    {   // view-only indices, independent of the procedure set
        const BinIdx beF(eetaF), bdr(edr);
        df = df.Define("t_eF", [beF](float v) { return beF(v); }, {"truth_pair_eta"})
               .Define("r_eF", [beF](float v) { return beF(v); }, {"pair_eta"})
               .Define("t_dR", [bdr](float v) { return bdr(v); }, {"truth_dr"})
               .Define("r_dR", [bdr](float v) { return bdr(v); }, {"dr"});
    }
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
    std::vector<ROOT::RDF::RResultPtr<TH1D>> hA_Rln;
    std::vector<ROOT::RDF::RResultPtr<ULong64_t>> nT_out, nR_out;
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
    auto nA = dA.Count(), nB = dB.Count(), nCtr = df0.Count(), nAll = df_rng.Count();
    std::cout << "[pass 1] running ...\n";
    std::cout << "[pass 1] pairs in the tree (range) " << *nAll << ", in event class " << S.class_col << " [" << lo << ", " << hi << ") " << *nCtr
              << "; half A " << *nA << ", half B " << *nB << "\n";
    if (*nCtr == 0) throw std::runtime_error("no pair in the event class " + S.ClassProvenance());
    if (strict_same_sample ? (*nA != *nB) : (*nA < 0.45 * (*nA + *nB) || *nB < 0.45 * (*nA + *nB)))
        throw std::runtime_error(strict_same_sample ? "strict mode: eps and closure samples differ in size"
                                                    : "event split is not ~50/50: the event hash does not vary");

    // ---- eps_A per procedure and replica, mirroring PairRecoEffRecoBinnedEvaluator::Eval (3D -> 2D -> inclusive)
    g_eps3.assign(nproc, {}); g_eps2.assign(nproc, {}); g_epsI.assign(nproc, std::vector<double>(kNRep, 0.));
    g_node3.assign(nproc, {}); g_node2.assign(nproc, {});
    for (int ip = 0; ip < nproc; ++ip) {
        const Proc& P = g_proc[ip];
        const int npt = P.npt(), ne = P.neta(), n3 = P.n3(), nc = npt * ne * n3;
        {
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

    // ---- reweighting w_k(group, fine eta): D_k = Pb+Pb data, SAME event class (header (4))
    g_w.assign(ngroup, std::vector<double>(nfine, 1.));
    std::string d_used = d_file;
    std::unique_ptr<TFile> fd(gSystem->AccessPathName(d_file.c_str()) ? nullptr : TFile::Open(d_file.c_str(), "READ"));
    if (!fd || fd->IsZombie()) {
        if (!strict_same_sample) throw std::runtime_error("cannot open the Pb+Pb data rw target " + d_file
                                                          + " (run fill_pbpb_data_pair_eta_smoothness.C first)");
        d_used = "NONE (missing " + d_file + "): strict mode, rw prior == nom prior (w = 1)";
        std::cout << "[reweight] " << d_used << "\n";
    } else {
        std::vector<std::vector<double>> D(ngroup, std::vector<double>(nfine, 0.)), Dn(D), Rw(D), Rw2(D), Tt(D);
        for (int k = 0; k < npt; ++k) {
            for (int j : members) {   // header (8): merged class -> sum of the member classes' data histograms
                const std::string mtag = members.size() > 1 ? PbPbRecoEffNtrk::Tag(j) : S.ctr_tag;
                const std::string hn = "h_pair_eta_fine_trig" + mtag + Form("_pt%d", k);
                auto* h = (TH1D*)fd->Get(hn.c_str());
                if (!h) throw std::runtime_error("missing " + hn + " in " + d_file);
                if (h->GetNbinsX() != nfine || std::fabs(h->GetXaxis()->GetXmin() - fine.front()) > 1e-6
                    || std::fabs(h->GetXaxis()->GetXmax() - fine.back()) > 1e-6)
                    throw std::runtime_error("data fine eta axis differs from PairEtaFineSmoothnessBins()");
                const std::string hcn = "h_pair_eta_fine_counts" + mtag + Form("_pt%d", k);
                auto* hc = (TH1D*)fd->Get(hcn.c_str());
                if (!hc || hc->GetNbinsX() != nfine) throw std::runtime_error("missing / wrong-axis " + hcn + " in " + d_file);
                for (int f = 0; f < nfine; ++f) {
                    D[g_group[k]][f]  += h->GetBinContent(f + 1);
                    Dn[g_group[k]][f] += hc->GetBinContent(f + 1);
                }
            }
            for (int f = 0; f < nfine; ++f) {
                const int g = g_group[k];
                Rw[g][f] += hB_Rfine->GetBinContent(k + 1, f + 1);
                Rw2[g][f] += std::pow(hB_Rfine->GetBinError(k + 1, f + 1), 2);
                Tt[g][f] += hB_Tfine->GetBinContent(k + 1, f + 1);
            }
        }
        int n_guard = 0;
        for (int g = 0; g < ngroup; ++g)
            for (int e = 0; e < neta; ++e) {
                double sv = 0, st = 0;
                std::vector<int> valid(nfine, 0);
                for (int f = 0; f < nfine; ++f) {
                    const double c = 0.5 * (fine[f] + fine[f + 1]);
                    if (c < eeta[e] || c >= eeta[e + 1]) continue;
                    const double neff = Rw2[g][f] > 0 ? Rw[g][f] * Rw[g][f] / Rw2[g][f] : 0.;
                    if (neff >= kMinNeff && D[g][f] > 0 && Dn[g][f] >= kMinDataCounts) { valid[f] = 1; g_w[g][f] = D[g][f] / Rw[g][f]; sv += g_w[g][f] * Tt[g][f]; st += Tt[g][f]; }
                    else ++n_guard;
                }
                for (int f = 0; f < nfine; ++f) if (valid[f]) g_w[g][f] *= (sv > 0 ? st / sv : 1.);
            }
        std::cout << "[reweight] fine bins at w = 1 (guard): " << n_guard << "/" << ngroup * nfine << "\n";
    }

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
    if (ptfine) {
        views.push_back({"ptfine_in_eta", neta * nptF, Form("(t_eta >= 0 && t_ptF >= 0) ? t_eta * %d + t_ptF + 0.5 : -1.", nptF),
                                                       Form("(r_eta >= 0 && r_ptF >= 0) ? r_eta * %d + r_ptF + 0.5 : -1.", nptF)});
    }
    std::vector<ROOT::RDF::RResultPtr<TH2D>> out;
    for (const auto& v : views) {
        auto dv = dB2.Define("tb_" + v.name, v.tdef).Define("rb_" + v.name, v.rdef)
                     .Define("tbv_" + v.name, [](double b) { return ROOT::RVec<double>(kNRep, b); }, {"tb_" + v.name})
                     .Define("rbv_" + v.name, [](double b) { return ROOT::RVec<double>(kNRep, b); }, {"rb_" + v.name});
        auto m = [&](const std::string& n) { return ROOT::RDF::TH2DModel(n.c_str(), "", kNRep, 0, kNRep, v.nbin, 0, v.nbin); };
        // sub = "" : the whole event class; header (8) merged class: also each member N_trk class ("_member_ntrk<lo>_<hi>")
        std::vector<std::pair<std::string, ROOT::RDF::RNode>> subs{{"", dv}};
        if (members.size() > 1)
            for (int j : members) {
                const int mlo = PbPbRecoEffNtrk::Lo(j), mhi = PbPbRecoEffNtrk::Hi(j);
                subs.push_back({"_member" + PbPbRecoEffNtrk::Tag(j),
                                dv.Filter([mlo, mhi](int x) { return x >= mlo && x < mhi; }, {S.class_col})});
            }
        for (auto& sd : subs) {
            const std::string& sub = sd.first;
            auto dT = sd.second.Filter("inT && tb_" + v.name + " > 0");
            auto dR = sd.second.Filter("inR && rb_" + v.name + " > 0");
            out.push_back(dT.Histo2D(m("h_" + v.name + "_truth_nom" + sub), "rep_x", "tbv_" + v.name, "wrep"));
            out.push_back(dT.Histo2D(m("h_" + v.name + "_truth_rw" + sub),  "rep_x", "tbv_" + v.name, "wtruth_rw"));
            for (const auto& P : g_proc) {
                out.push_back(dR.Histo2D(m("h_" + v.name + "_corr_" + P.name + "_nom" + sub), "rep_x", "rbv_" + v.name, "wcorr_" + P.name));
                out.push_back(dR.Histo2D(m("h_" + v.name + "_corr_" + P.name + "_rw" + sub),  "rep_x", "rbv_" + v.name, "wcorr_" + P.name + "_rw"));
            }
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
    if (!ntup_override.empty() || max_entries > 0 || !rw_data_dir.empty())
        TNamed("test_run", Form("TEST RUN: ntup_override='%s', max_entries=%lld, rw_data_dir='%s' -- not a result", ntup_override.c_str(), max_entries, rw_data_dir.c_str())).Write();
    TNamed("data_reweight_input", d_used.c_str()).Write();
    TNamed("working_point", wp.c_str()).Write();
    TNamed("sample", S.text_table.c_str()).Write();
    TNamed("pair_pt_binning", S.pt_binning_name.c_str()).Write();
    TNamed(S.class_key.c_str(), (S.ClassProvenance() + ": " + S.ClassRangeText() + " on every pair (T, R, eps, closure)").c_str()).Write();
    if (members.size() > 1) {   // header (8)
        std::string ml;
        for (int j : members) ml += (ml.empty() ? "" : ",") + PbPbRecoEffNtrk::Tag(j).substr(1);
        TNamed("merged_member_classes", ("MERGED N_trk study class; members " + ml + "; D_k = sum of the members' data histograms; "
                                         "histograms *_member_<tag> = the merged eps applied to that member's pairs").c_str()).Write();
    }
    if (S.evgeo_weighted) TNamed(OverlayEvGeo::kStampKey, OverlayEvGeo::Get().tag.c_str()).Write();   // D26 provenance
    TNamed("mode", strict_same_sample ? "strict_same_sample: eps and closure on the SAME full sample (no split)"
                                      : "split: eps from half 0, closure on half 1").Write();
    TNamed("definition", strict_same_sample ? "STRICT same-sample closure (HIJING overlay, one event class): eps = N[R]/N[T] per procedure "
                         "from the FULL sample, closure on the SAME full sample (no split; only the nom prior meaningful); T = inT, "
                         "R = pair_pass_<wp> && pass_signal_reco (D11, truth anywhere); 3D->2D->inclusive fallback, floor kMinEff; corr = sum_R weight/eps; "
                         "x = replica (0 nominal, 1..50 Poisson bootstrap)"
                         : "Split closure (HIJING overlay, one event class): half = ev_hash(m1.ev_kin,m1.ev_beam,m1.ev_num)&1; "
                         "eps_A = N[R]/N[T] per procedure (coarse3D_m = canonical cells; fine3D_m, fine2D = fine eta^pair <= 0.25; "
                         "coarse3D_dR = dR third axis) from half 0 (3D->2D->inclusive fallback, floor kMinEff); truth = sum_{T in half 1} w*weight "
                         "(truth coords), corr = sum_{R in half 1} w*weight/eps_A (reco coords); T = inT, R = pair_pass_<wp> && pass_signal_reco "
                         "(D11); nom: w=1; rw (legacy, not the pp procedure): w = D_k/R_{B,k} (D_k = Pb+Pb data 23-26 summed, same event class, crossx selection, weight*w_trig; "
                         "fine truth eta^pair, pT groups, cell-normalised; w = 1 where N_eff(R_B) < 20 or data raw counts < 10); x = replica (0 nominal, 1..50 Poisson bootstrap per event). "
                         "No trigger, no SF.").Write();
    fout.Close();
    std::cout << "[done] " << out_file << "\n";
}
