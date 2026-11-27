#include "PythiaFullSimExtras.h"
#include "../Utilities/tchain_helpers.h"
#include "../Utilities/AllVertexIPSelection.h"

template <class PairT, class MuonT, class Derived>
void PythiaFullSimExtras<PairT, MuonT, Derived>::InitInputExtra(){
    // Bind reco branches on every chain in evChains_kn_beam
    auto bind_reco = [&](TChain* ch) {
        if (!ch) return;
        enable_and_bind(ch, "muon_pt"           , &muon_pt);
        enable_and_bind(ch, "muon_eta"          , &muon_eta);
        enable_and_bind(ch, "muon_phi"          , &muon_phi);
        enable_and_bind(ch, "muon_quality"      , &muon_quality);
        enable_and_bind(ch, "muon_deltaP_overP" , &muon_deltaP_overP);
        enable_and_bind(ch, "muon_d0"           , &muon_d0);
        enable_and_bind(ch, "muon_z0"           , &muon_z0);
        enable_and_bind(ch, "muon_trk_pt"       , &muon_trk_pt);
        enable_and_bind(ch, "muon_trk_eta"      , &muon_trk_eta);
        enable_and_bind(ch, "muon_trk_phi"      , &muon_trk_phi);
        enable_and_bind(ch, "muon_truth_prob"   , &muon_truth_prob);
        enable_and_bind(ch, "muon_truth_barcode", &muon_truth_barcode);
        enable_and_bind(ch, "truth_muon_pt"     , &truth_muon_pt);
        enable_and_bind(ch, "truth_muon_eta"    , &truth_muon_eta);
        enable_and_bind(ch, "truth_muon_phi"    , &truth_muon_phi);
        enable_and_bind(ch, "truth_muon_ch"     , &truth_muon_ch);
        if (self().store_reco_seeded_pairs) {
            enable_and_bind(ch, "muon_truth_id"       , &muon_truth_id);
            enable_and_bind(ch, "muon_truth_IsPrimary", &muon_truth_IsPrimary);
            enable_and_bind(ch, "muon_truth_index"    , &muon_truth_index);
        }

        // ALL-VERTEX impact-parameter selection (pp-conditions fullsim only). enable_and_bind
        // enables the branch BEFORE setting its address, which is the order that matters on a
        // SetMakeClass(1) chain -- binding a still-DISABLED STL-collection branch after the
        // first tree is loaded leaves the pointer null. See Utilities/AllVertexIPSelection.h
        // (BRANCH BINDING) for the measured truth table.
        if (UseAllVertexIP()) {
            if (!ch->GetBranch("vtx_z") ||
                !ch->GetBranch("vtx_ntrk"))
                throw std::runtime_error("PythiaFullSimExtras: pp-conditions fullsim NTUP has no "
                                         "vtx_z/vtx_ntrk branches, so the all-vertex "
                                         "impact-parameter selection that MIRRORS the pp data "
                                         "selection cannot be applied. Re-skim with m_store_Vtx.");
            enable_and_bind(ch, "vtx_z"   , &vtx_z);
            enable_and_bind(ch, "vtx_ntrk", &vtx_ntrk);
            has_vtx_ntrk = true;
        }
    };

    for (int ikin = 0; ikin < self().nKinRanges; ikin++)
        for (int ibeam = 0; ibeam < self().nBeamTypes; ibeam++)
            bind_reco(self().evChains_kn_beam[ikin][ibeam]);

    if (self().store_mc_trigger) {
        // Trigger propagation mode: bind the trigger branches on every chain.
        // A file without them is an old trigger-off skim (e.g. a slice whose _July2026
        // grid job has not landed yet): DROP it entirely. Default-filling passmu4=false
        // for its muons would enter the denominators with an impossible numerator and
        // bias every efficiency built downstream.
        bool l1_presence_seen = false;  // round-5 #3: first bound chain fixes has_l1_match
        auto bind_trigger = [&](TChain* ch) -> bool {
            if (!ch) return true; // nothing to do
            // Trigger-branch presence must be checked PER FILE: the full-sample farm gives
            // MULTI-FILE chains (one TChain per pT-hat slice globs the 12-25 unmerged grid
            // parts), while the test sample gives one hadded file per chain. All parts of a
            // full-sample slice come from the SAME trigger-enabled grid task, so they are
            // uniform -- but verify it rather than assume:
            //   all files have the branch -> bind (return true)
            //   no file has it            -> old trigger-off skim -> DROP (return false)
            //   MIXED                     -> real hazard: stale trigger values would cross a
            //                                file boundary (the exact bias this mode forbids) -> throw.
            TObjArray* files = ch->GetListOfFiles();
            int n_with = 0, n_without = 0;
            int n_l1_with = 0, n_l1_without = 0;   // round-5 #3: per-muon L1_MU3V match branch
            for (int i = 0; i < files->GetEntries(); ++i) {
                const char* fn = files->At(i)->GetTitle();
                TFile* f = TFile::Open(fn, "READ");
                if (!f || f->IsZombie())
                    throw std::runtime_error("store_mc_trigger: cannot open chain file "
                                             + std::string(fn));
                TTree* t = dynamic_cast<TTree*>(f->Get(ch->GetName()));
                (t && t->GetBranch("muon_b_HLT_mu4_L1MU3V") ? n_with : n_without)++;
                (t && t->GetBranch("muon_match_L1MU3V")     ? n_l1_with : n_l1_without)++;
                delete f;
            }
            if (n_with > 0 && n_without > 0)
                throw std::runtime_error("store_mc_trigger: MIXED trigger-on/off files in one chain ("
                    + std::to_string(n_with) + " on, " + std::to_string(n_without)
                    + " off) -- stale trigger values would cross the file boundary");
            if (n_with == 0) return false;  // uniformly trigger-off -> caller drops the chain
            // round-5 #3: the per-muon L1_MU3V RoI match exists only in RE-SKIMMED NTUPs. Same
            // uniformity rule as the chain branch: all-present -> bind; all-absent -> the L1/HLT
            // Step-2 split is unavailable (pre-reskim); MIXED -> throw (stale L1 across a boundary).
            if (n_l1_with > 0 && n_l1_without > 0)
                throw std::runtime_error("store_mc_trigger: MIXED muon_match_L1MU3V present/absent in "
                    "one chain (" + std::to_string(n_l1_with) + "/" + std::to_string(n_l1_without) + ")");
            const bool this_chain_l1 = (n_l1_with > 0);
            if (!l1_presence_seen) { has_l1_match = this_chain_l1; l1_presence_seen = true; }
            else if (has_l1_match != this_chain_l1)
                throw std::runtime_error("store_mc_trigger: muon_match_L1MU3V present in some chains "
                    "but not others -- re-skim all slices together");
            if (this_chain_l1) enable_and_bind(ch, "muon_match_L1MU3V", &muon_match_L1MU3V);
            enable_and_bind(ch, "muon_b_HLT_mu4_L1MU3V"        , &muon_b_HLT_mu4);
            enable_and_bind(ch, "dimuon_b_HLT_2mu4_L12MU3V_0_02", &dimuon_b_2mu4_mindR);
            enable_and_bind(ch, "muon_pair_muon1_index"         , &muon_pair_muon1_index);
            enable_and_bind(ch, "muon_pair_muon2_index"         , &muon_pair_muon2_index);
            enable_and_bind(ch, "b_HLT_mu4_L1MU3V"              , &b_HLT_mu4);
            enable_and_bind(ch, "b_HLT_2mu4_L12MU3V"            , &b_HLT_2mu4);
            // reco/ID SFs ship with the same trigger-enabled skim; missing = config error
            if (!ch->GetBranch("muon_eff_SF_medium") || !ch->GetBranch("muon_eff_SF_tight"))
                throw std::runtime_error("store_mc_trigger: trigger branches present but "
                                         "muon_eff_SF_{medium,tight} missing - unexpected skim content");
            enable_and_bind(ch, "muon_eff_SF_medium", &muon_eff_SF_medium);
            enable_and_bind(ch, "muon_eff_SF_tight" , &muon_eff_SF_tight);
            // round-7 single-vertex sanity check: reconstructed primary vertices. Optional --
            // absent only in a skim older than the vertex dump; then n_vtx stays -1 and the
            // requirement is simply unavailable (never silently 0, which would look like
            // "no pile-up" and pass a `n_vtx == 1`-style cut vacuously).
            // MUST stay per-chain and unconditional: has_vtx_ntrk is a CLASS member, not
            // per-chain state, so gating the bind on it would bind only the first chain of
            // evChains_kn_beam and leave every later chain with no address -- n_vtx would then
            // be read from whatever the first chain last held. Re-binding the same address on
            // a chain that bind_reco already bound is harmless (enable_and_bind enables first).
            if (ch->GetBranch("vtx_ntrk")) {
                enable_and_bind(ch, "vtx_ntrk", &vtx_ntrk);
                has_vtx_ntrk = true;
            }
            return true;
        };

        for (int ikin = 0; ikin < self().nKinRanges; ikin++) {
            for (int ibeam = 0; ibeam < self().nBeamTypes; ibeam++) {
                TChain*& ch = self().evChains_kn_beam[ikin][ibeam];
                if (!ch) continue;
                if (!bind_trigger(ch)) {
                    const char* fname = ch->GetListOfFiles()->GetEntries() > 0
                        ? ch->GetListOfFiles()->At(0)->GetTitle() : "(unknown file)";
                    std::cerr << "==============================================================\n"
                              << "store_mc_trigger: NO trigger branches in\n  "
                              << fname << "\n"
                              << "  (old trigger-off skim) -> SKIPPING this file entirely.\n"
                              << "  Re-run when its _July2026 re-skim lands.\n"
                              << "==============================================================" << std::endl;
                    self().nentries_kn_sum[ikin] -= self().nentries_kn_beam[ikin][ibeam];
                    self().nentries_kn_beam[ikin][ibeam] = 0;
                    delete ch;
                    ch = nullptr;
                }
            }
        }
        // round-5 #3: warn loudly if the per-muon L1 match is absent (pre-reskim NTUP). The
        // run still produces the full-chain Step-1/2/3 outputs; only the L1/HLT Step-2 split
        // (mc_trigger_efficiency.md change #3) is invalid until the re-skim lands.
        if (!has_l1_match)
            std::cerr << "==============================================================\n"
                      << "store_mc_trigger: muon_match_L1MU3V ABSENT (pre-reskim NTUP).\n"
                      << "  pass_l1 defaults to false -> the L1 / (HLT|L1) Step-2 split is\n"
                      << "  INVALID for this run. Re-skim with the L1 branch for change #3.\n"
                      << "==============================================================" << std::endl;
    }
}

template <class PairT, class MuonT, class Derived>
bool PythiaFullSimExtras<PairT, MuonT, Derived>::PassGeneratorPairFilter(bool same_sign, double pair_pt_min) const {
    std::vector<std::pair<TLorentzVector, int>> mu;   // filter muons: pT >= 3.7 GeV, |eta| <= 2.5
    for (size_t i = 0; i < truth_muon_pt->size(); ++i) {
        const double pt = fabs(truth_muon_pt->at(i));   // MeV
        if (pt < 3700. || fabs(truth_muon_eta->at(i)) > 2.5) continue;
        TLorentzVector p;
        p.SetPtEtaPhiM(pt / 1000., truth_muon_eta->at(i), truth_muon_phi->at(i), 0.1056584);
        mu.emplace_back(p, truth_muon_ch->at(i));
    }
    for (size_t i = 0; i < mu.size(); ++i)
        for (size_t j = i + 1; j < mu.size(); ++j) {
            if (same_sign && mu[i].second != mu[j].second) continue;
            const TLorentzVector p = mu[i].first + mu[j].first;
            if (p.M() > 0. && p.M() < 10. && p.Pt() > pair_pt_min) return true;
        }
    return false;
}

template <class PairT, class MuonT, class Derived>
void PythiaFullSimExtras<PairT, MuonT, Derived>::FinalizeExtra(){
    auto pct = [](long long a, long long b){ return b > 0 ? 100.0 * a / b : 0.0; };

    if (UseAllVertexIP() && n_allvtx_pairs_pass > 0) {
        // POPULATION (state it, do not assume it matches the data number): truth-fiducial pairs
        // with BOTH muons reco-matched and passing the TIGHT WP and the same-vertex IP cut. It
        // carries NO trigger requirement and NO resonance veto, so it is the MC analogue of the
        // data fraction, not the same measurement -- the data number
        // (pp24_secondary_vertex_stats.cxx) is trigger-matched and resonance-vetoed.
        // The two fractions below are themselves distinct: "from a secondary vertex" is the
        // pair's own best-matching vertex; "added" is what the all-vertex rule gains over the
        // primary-vertex-only cut.
        std::cout << "All-vertex IP report (pp-conditions fullsim; truth-fiducial, both muons "
                     "reco-matched + Tight WP; no trigger, no resonance veto): "
                  << n_allvtx_pairs_pass << " pairs\n"
                  << "  from a SECONDARY vertex (best vertex != 0): " << n_allvtx_pairs_secondary
                  << " (" << pct(n_allvtx_pairs_secondary, n_allvtx_pairs_pass) << "%)\n"
                  << "  ADDED by the all-vertex rule (fail primary): " << n_allvtx_pairs_added
                  << " (" << pct(n_allvtx_pairs_added, n_allvtx_pairs_pass) << "%)" << std::endl;
    }

    if (self().store_reco_seeded_pairs) {
        const long long ntot = n_rs_muons[0] + n_rs_muons[1] + n_rs_muons[2] + n_rs_muons[3];
        std::cout << "Reco-seeded provenance report (Medium-selected reco muons, unweighted): " << ntot << "\n"
                  << "  real_pythia " << n_rs_muons[RecoMuonProv::real_pythia] << " (" << pct(n_rs_muons[RecoMuonProv::real_pythia], ntot) << "%)\n"
                  << "  real_hijing " << n_rs_muons[RecoMuonProv::real_hijing] << " (" << pct(n_rs_muons[RecoMuonProv::real_hijing], ntot) << "%)\n"
                  << "  hadronic    " << n_rs_muons[RecoMuonProv::hadronic]    << " (" << pct(n_rs_muons[RecoMuonProv::hadronic], ntot) << "%)\n"
                  << "  fake        " << n_rs_muons[RecoMuonProv::fake]        << " (" << pct(n_rs_muons[RecoMuonProv::fake], ntot) << "%)\n"
                  << "  cross-check vs the nominal barcode matching (all reco muons):\n"
                  << "    claimed by a Pythia truth muon but NOT real_pythia: " << n_rs_pythia_claimed_not_realpythia << "\n"
                  << "    real_pythia but NOT claimed:                        " << n_rs_realpythia_not_claimed << "\n"
                  << "    real_pythia, claimed by a DIFFERENT truth muon:     " << n_rs_realpythia_claimed_other << "\n"
                  << "  real but muon_truth_index < 0:                         " << n_rs_real_no_index << "\n"
                  << "  real, index lookup failed, recovered by the barcode match (pp only, -> real_pythia): " << n_rs_pp_barcode_fallback << "\n"
                  << "  generator split (Medium-selected hadronic): Pythia " << n_rs_hadronic_gen[TruthMatchGen::pythia]
                  << ", HIJING " << n_rs_hadronic_gen[TruthMatchGen::hijing] << "\n"
                  << "  matched but index outside the truth container (all reco muons; gen = none in overlay, pythia in pp): " << n_rs_matched_no_index << "\n"
                  << "  real muons whose real_pythia/real_hijing class disagrees with the generator split: "
                  << n_rs_real_gen_mismatch << std::endl;
        if (!self().getIsFullsimOverlay() && (n_rs_muons[RecoMuonProv::real_hijing] > 0 || n_rs_hadronic_gen[TruthMatchGen::hijing] > 0))
            throw std::runtime_error("ProcessEventRecoSeeded: HIJING-classified muons in a pp-conditions sample");
    }

    if (!self().store_mc_trigger || n_sf_recomatched == 0) return;

    std::cout << "SF fill report (store_mc_trigger): " << n_sf_recomatched << " reco-matched muons\n"
              << "  SF_medium unfilled (<=0, set to 1): " << n_sf_med_unfilled
              << " (" << pct(n_sf_med_unfilled, n_sf_recomatched) << "% of reco-matched); "
              << "among pass_medium muons: " << n_sf_med_unfilled_wp << "/" << n_sf_med_wp
              << " (" << pct(n_sf_med_unfilled_wp, n_sf_med_wp) << "%)\n"
              << "  SF_tight  unfilled (<=0, set to 1): " << n_sf_tgt_unfilled
              << " (" << pct(n_sf_tgt_unfilled, n_sf_recomatched) << "% of reco-matched); "
              << "among pass_tight muons: " << n_sf_tgt_unfilled_wp << "/" << n_sf_tgt_wp
              << " (" << pct(n_sf_tgt_unfilled_wp, n_sf_tgt_wp) << "%)" << std::endl;
}

template <class PairT, class MuonT, class Derived>
bool PythiaFullSimExtras<PairT, MuonT, Derived>::LookupPairPass2mu4(int reco_ind_a, int reco_ind_b){
    if (reco_ind_a < 0 || reco_ind_b < 0) return false; // a leg without a reco muon has no trigger info
    const int i = std::min(reco_ind_a, reco_ind_b); // skim pair block is filled with i < j
    const int j = std::max(reco_ind_a, reco_ind_b);
    for (size_t k = 0; k < muon_pair_muon1_index->size(); k++){
        if (muon_pair_muon1_index->at(k) == i && muon_pair_muon2_index->at(k) == j)
            return dimuon_b_2mu4_mindR->at(k);
    }
    throw std::runtime_error(Form(
        "LookupPairPass2mu4: reco pair (%d,%d) not found in the skim dimuon block (%zu pairs)"
        " -- raw-NTUP pair block inconsistent with muon block", i, j, muon_pair_muon1_index->size()));
}

template <class PairT, class MuonT, class Derived>
bool PythiaFullSimExtras<PairT, MuonT, Derived>::PassMuonMediumCuts(const muon_t& muon){
    if ((muon.quality&1  )==0) return false; // combined muon
    if ((muon.quality&8  )==0) return false; // Medium muon
    if ((muon.quality&32 )==0) return false; // IDCuts
    if ((muon.quality&256)==0) return false; // MuonCuts

    if (fabs(muon.eta) > 2.4) return false;
    // Reco threshold 4.0 -> 4.5 GeV (user decision 2026-09-08,
    // mu_pt45_gap125_pairpt9_adoption.md §3(a)); mirrors DimuonDataAlgCoreT::PassCuts_DataCore.
    // fullsim_reco_mu_pt_min = 4.5 in every mode except the single-muon mu4 trigger-efficiency tree
    // (4.0, mu4_fine_q_eta_no_dr_scale.md D15; guarded in PythiaAlgCoreT::InitParams).
    if (muon.pt < self().fullsim_reco_mu_pt_min) return false;

    // ONE-SIDED cut by definition (user, 2026-07-16): dP/P < thrsh; the negative tail
    // (41% of reco muons negative, 2.6% below -0.12) is KEPT. Matches the corrected data
    // cut (DimuonDataAlgCoreT::PassCuts_DataCore). The 2026-07-14 D5 change that copied
    // data's historical fabs() into MC is REVERTED -- the fabs was the bug, on both sides.
    if (muon.dP_overP > self().pmsRef().deltaP_overP_thrsh) return false;

    if (!self().disable_ip_cut) {
        if (UseAllVertexIP()) {
            // ANY-vertex form: a SINGLE muon has no partner to share a vertex with, so the
            // per-muon flag asks only that it point at SOME eligible vertex. The stricter
            // SAME-vertex requirement is applied on top, at pair level, via PairAllVertexIndex
            // -- and since the pair form implies this one, pair_pass_{medium,tight} are exact.
            if (!AllVertexIP::PassAnyVertex(muon.d0, muon.z0, muon.eta, vtx_z, vtx_ntrk,
                                            self().pmsRef().d0cut, self().pmsRef().z0cut))
                return false;
        } else {
            double z0sinTheta = fabs(muon.z0 * sin(2.0*atan(exp(-muon.eta))));
            if (fabs(muon.d0) >= self().pmsRef().d0cut || z0sinTheta >= self().pmsRef().z0cut) return false;
        }
    }

    if (turn_on_track_charge){
        if (muon.trk_charge != muon.charge) return false;
    }
    return true;
}

template <class PairT, class MuonT, class Derived>
int PythiaFullSimExtras<PairT, MuonT, Derived>::PairAllVertexIndex(const muon_t& m1, const muon_t& m2,
                                                                   bool* pass_primary_out){
    // Pure lookup, NO counters: it is called before the WP flags are known, and counting here
    // would define the statistic over a population nobody can state.
    return AllVertexIP::BestCommonVertex(m1.d0, m1.z0, m1.eta,
                                         m2.d0, m2.z0, m2.eta,
                                         vtx_z, vtx_ntrk,
                                         self().pmsRef().d0cut, self().pmsRef().z0cut,
                                         pass_primary_out);
}


template <class PairT, class MuonT, class Derived>
void PythiaFullSimExtras<PairT, MuonT, Derived>::CheckBranchPtrsExtra(){
    if (self().debug_mode) std::cout << "Calling PythiaFullSimExtras::CheckBranchPtrsExtra" << std::endl;

    auto require = [&](auto* p, const char* name){
        if (!p) throw std::runtime_error(std::string("Null branch pointer: ") + name);
    };

    require(muon_pt,            "muon_pt");
    require(muon_eta,           "muon_eta");
    require(muon_phi,           "muon_phi");
    require(muon_quality,       "muon_quality");
    require(muon_deltaP_overP,  "muon_deltaP_overP");
    require(muon_d0,            "muon_d0");
    require(muon_z0,            "muon_z0");
    require(muon_trk_pt,        "muon_trk_pt");
    require(muon_trk_eta,       "muon_trk_eta");
    require(muon_trk_phi,       "muon_trk_phi");
    require(muon_truth_prob,    "muon_truth_prob");
    require(muon_truth_barcode, "muon_truth_barcode");
    require(truth_muon_pt,      "truth_muon_pt");
    require(truth_muon_eta,     "truth_muon_eta");
    require(truth_muon_phi,     "truth_muon_phi");
    require(truth_muon_ch,      "truth_muon_ch");
    require(self().truth_muon_barcode, "truth_muon_barcode (core)");

    if (self().store_reco_seeded_pairs){
        require(muon_truth_id,        "muon_truth_id (store_reco_seeded_pairs)");
        require(muon_truth_IsPrimary, "muon_truth_IsPrimary (store_reco_seeded_pairs)");
        require(muon_truth_index,     "muon_truth_index (store_reco_seeded_pairs)");
    }

    if (self().store_mc_trigger){
        require(muon_b_HLT_mu4,       "muon_b_HLT_mu4_L1MU3V (store_mc_trigger)");
        require(dimuon_b_2mu4_mindR,   "dimuon_b_HLT_2mu4_L12MU3V_0_02 (store_mc_trigger)");
        require(muon_pair_muon1_index, "muon_pair_muon1_index (store_mc_trigger)");
        require(muon_pair_muon2_index, "muon_pair_muon2_index (store_mc_trigger)");
        // muon_match_L1MU3V (round-5 #3) is OPTIONAL -- present only in re-skimmed NTUPs;
        // has_l1_match records its presence (a loud warning fires in InitInputExtra if absent).
    }
}

// ---------------------------------------------------------------------------
// FillRecoQuantities -- the ONE definition of a reco muon's offline quantities and WP
// flags, used wherever a truth muon is matched to a reco muon (nominal + store_mc_trigger).
// ---------------------------------------------------------------------------
template <class PairT, class MuonT, class Derived>
void PythiaFullSimExtras<PairT, MuonT, Derived>::FillRecoQuantities(muon_t& m, int reco_ind){
    m.reco_match = true;
    m.pt      = fabs(muon_pt->at(reco_ind)) / 1000.0f;
    m.eta     = muon_eta->at(reco_ind);
    m.phi     = muon_phi->at(reco_ind);
    m.charge  = (muon_pt->at(reco_ind) > 0) ? 1 : -1;

    m.dP_overP = muon_deltaP_overP->at(reco_ind);
    m.z0       = muon_z0->at(reco_ind);
    m.d0       = muon_d0->at(reco_ind);
    m.quality  = muon_quality->at(reco_ind);

    m.trk_pt  = fabs(muon_trk_pt->at(reco_ind)) / 1000.0f;
    m.trk_eta = muon_trk_eta->at(reco_ind);
    m.trk_phi = muon_trk_phi->at(reco_ind);

    if (turn_on_track_charge)
        m.trk_charge = (muon_trk_pt->at(reco_ind) > 0) ? 1 : -1;
    else
        m.trk_charge = 0;

    // Generic muon cuts -- an EXACT mirror of DimuonDataAlgCoreT::PassCuts_DataCore
    // (quality bits, |eta|<2.4, pT>4.5, |dP/P|<0.12, d0/z0). Tight = Medium && bit16; the
    // quality bits are cumulative (getQuality(): Tight=0 < Medium=1), so a Tight muon
    // sets BOTH bit8 and bit16 and this equals data's Tight (&1,&16,&32,&256). (D5)
    m.pass_medium = PassMuonMediumCuts(m);
    m.pass_tight  = (m.pass_medium && (m.quality & 16));

    m.reco_ind = reco_ind;
    if (self().store_mc_trigger){
        // per-muon mu4 match, indexed by the raw-NTUP reco index (data-mirror,
        // DimuonDataAlgCoreT: m.passmu4 = muon_b_HLT_mu4->at(m.ind)).
        // NO mu6/mu8 OR-ing: support triggers are disabled everywhere (data D7).
        m.passmu4 = muon_b_HLT_mu4->at(reco_ind);

        // per-muon L1_MU3V RoI match (round-5 #3); present only in re-skimmed NTUPs.
        // pass_l1 is the L1 leg of the Step-2 L1/HLT split: eff(L1)=P[pass_l1|offline],
        // eff(HLT|L1)=P[passmu4|pass_l1]. Prescale-free. Absent -> false (warned in Init).
        m.pass_l1 = has_l1_match ? muon_match_L1MU3V->at(reco_ind) : false;

        // round-7: number of reconstructed TRACK-BEARING primary vertices in this event.
        // The skim dumps PrimaryVertices unfiltered, so exactly one dummy beamspot vertex
        // (ntrk = 0) is always present and must NOT be counted -- hence the ntrk >= 2 gate.
        // Event-level quantity, stored per muon so the RDF stage can cut on it directly.
        // Branch absent -> stays -1 (never 0, which would fake a pile-up-free event).
        if (has_vtx_ntrk) {
            int nv = 0;
            for (int ntrk : *vtx_ntrk) if (ntrk >= 2) ++nv;
            m.n_vtx = nv;
        }

        // reco/ID SFs: the skim fills them only for WP-passing muons (<=0 otherwise).
        // Unfilled -> 1 (neutral weight), counted for the fill-fraction report.
        ++n_sf_recomatched;
        const float sf_m = muon_eff_SF_medium->at(reco_ind);
        const float sf_t = muon_eff_SF_tight ->at(reco_ind);
        if (m.pass_medium) ++n_sf_med_wp;
        if (m.pass_tight)  ++n_sf_tgt_wp;
        if (sf_m > 0.f) m.eff_sf_medium = sf_m;
        else { m.eff_sf_medium = 1.f; ++n_sf_med_unfilled; if (m.pass_medium) ++n_sf_med_unfilled_wp; }
        if (sf_t > 0.f) m.eff_sf_tight = sf_t;
        else { m.eff_sf_tight = 1.f; ++n_sf_tgt_unfilled; if (m.pass_tight) ++n_sf_tgt_unfilled_wp; }
    }
}

template <class PairT, class MuonT, class Derived>
void PythiaFullSimExtras<PairT, MuonT, Derived>::ProcessEventFullsim(int ev_num){

    if (self().store_reco_seeded_pairs) { ProcessEventRecoSeeded(ev_num); return; }

    // TRUTH-SEEDED, Pythia-ONLY, for BOTH nominal and store_mc_trigger (round-5 change #1;
    // reverts the 2026-07-14 reco-seeded ProcessEventFullsimMCTrig). store_mc_trigger differs
    // only by: the per-pair event-level + 2mu4 trigger fields, the per-muon passmu4/pass_l1
    // (set in FillRecoQuantities), and the RECO-loose single-muon gate (no truth-pT gate on
    // the turn-on). The muon SAMPLE is identical to nominal -> in the overlay only Pythia-truth
    // muons enter, HIJING muons are excluded (they carry a different event weight; HIJING is a
    // template-fit background only). For pp there is no HIJING, so this is the same sample the
    // reco-seeded version selected (set-equality, mc_trigger_efficiency.md T5).

    // ---- Build list of "real" reco muon truth barcodes (prob > threshold) ----
    std::vector<int> real_muon_truth_barcode_list;
    std::vector<int> real_muon_orig_index;
    std::vector<int> fake_muon_ind_list;

    if (muon_truth_barcode->size() != muon_truth_prob->size())
        throw std::runtime_error("muon_truth_barcode & muon_truth_prob size mismatch!");

    for (int ind = 0; ind < (int)muon_truth_barcode->size(); ind++){
        if (muon_truth_prob->at(ind) > truth_match_prob_thrsh){
            real_muon_truth_barcode_list.push_back(muon_truth_barcode->at(ind));
            real_muon_orig_index.push_back(ind);
        } else
            fake_muon_ind_list.push_back(ind);
    }

    if (muon_truth_barcode->size() != muon_pt->size())
        throw std::runtime_error("muon_truth_barcode & muon_pt size mismatch!");

    // Event weight: precomputed per beam/kn as ami_weight * isospin_ratio / N_beam
    float event_weight = static_cast<float>(self().fullsim_weight_factor);

    // ---- Build truth muon list with optional reco matching ----
    std::vector<muon_t> truth_muon_list;

    int n_pythia_truth_muons = self().GetNPythiaTruthMuons(truth_muon_pt->size());
    int n_reco = (int)muon_pt->size();

    std::vector<bool> reco_claimed(n_reco, false);

    auto fill_reco_quantities = [&](muon_t& m, int reco_ind){ FillRecoQuantities(m, reco_ind); };

    // ---- Truth-to-reco matching: barcode only, exclusive (one reco muon per truth) ----
    // ATLAS-standard MC matching for reconstruction efficiency (Run 2 dimuon note
    // ATL-COM-PHYS-2021-1094): a truth muon is "reconstructed" iff a reco muon carries
    // its truth barcode with truthMatchProbability > 0.5. That is the SOLE criterion.
    //
    // No geometric ΔR fallback. A ΔR<0.05-to-nearest-reco fallback (removed 2026-07-10)
    // is ALWAYS wrong here: it recovers genuine physical losses (over-estimating the
    // efficiency), it has no data analog, and — because the correction is applied to
    // data — it would inflate the corrected yield precisely for collinear (ΔR<0.05)
    // pairs. Geometric matching is a distinct alternative method (sensitive to real
    // ΔR<0.05 pairs), never a fallback bolted onto barcode matching.
    //
    // The `reco_claimed` exclusivity guard keeps a reco muon from being assigned to two
    // truth muons (possible only if two truth muons or two prob>0.5 reco muons share a
    // barcode — rare); it makes the assignment order-independent.
    std::vector<int> truth_to_reco(n_pythia_truth_muons, -1);

    for (int truth_ind = 0; truth_ind < n_pythia_truth_muons; truth_ind++){
        int truth_bar = self().truth_muon_barcode->at(truth_ind);
        for (int list_pos = 0; list_pos < (int)real_muon_truth_barcode_list.size(); list_pos++){
            if (real_muon_truth_barcode_list[list_pos] != truth_bar) continue;
            int reco_ind = real_muon_orig_index[list_pos];
            if (reco_claimed[reco_ind]) continue; // already taken by another truth muon
            truth_to_reco[truth_ind] = reco_ind;
            reco_claimed[reco_ind]   = true;
            break;
        }
    }

    for (int truth_ind = 0; truth_ind < n_pythia_truth_muons; truth_ind++){
        muon_t cur_muon;
        cur_muon.ind      = truth_ind;
        cur_muon.ev_num   = ev_num;
        cur_muon.ev_weight = event_weight;

        cur_muon.truth_pt     = fabs(truth_muon_pt->at(truth_ind)) / 1000.0f;
        cur_muon.truth_eta    = truth_muon_eta->at(truth_ind);
        cur_muon.truth_phi    = truth_muon_phi->at(truth_ind);
        cur_muon.truth_charge = truth_muon_ch->at(truth_ind);
        cur_muon.truth_bar    = self().truth_muon_barcode->at(truth_ind);

        if (truth_to_reco[truth_ind] >= 0){
            fill_reco_quantities(cur_muon, truth_to_reco[truth_ind]);
        } else {
            cur_muon.reco_match  = false;
            cur_muon.pass_medium = false;
            cur_muon.pass_tight  = false;
        }

        if constexpr (requires { self().FillMuonOverlay(cur_muon); }) {
            self().FillMuonOverlay(cur_muon);
        }

        if (self().output_single_muon_tree){
            // Nominal: truth-fiducial gate (the reco-EFFICIENCY denominator must be a truth muon).
            // store_mc_trigger: RECO-based gate -- the Step-1 trigger-efficiency denominator is
            // "offline reconstructed muon"; a truth-pT gate would sculpt the reco-pT turn-on near
            // threshold. Loose here (pT>3, |eta|<2.6) -- deliberately kept at 3 GeV so it stays
            // BELOW the 4.5 GeV fiducial with margin; the exact fiducial (pT>4.5, |eta|<2.4) + WP
            // is applied downstream in RDF on reco quantities (§3.1). Still Pythia-truth-SEEDED,
            // so HIJING muons never enter (change #1).
            // The nominal (truth) branch moves 4.0 -> 4.5 GeV with every other muon-pT threshold
            // (user decision 2026-09-08, mu_pt45_gap125_pairpt9_adoption.md §3(a)).
            const bool keep = self().store_mc_trigger
                ? (cur_muon.reco_match && cur_muon.pt > 3.0 && fabs(cur_muon.eta) < 2.6)
                : (cur_muon.truth_pt > 4.5 && fabs(cur_muon.truth_eta) < 2.4);
            if (keep){
                self().muon_raw_ptr = &cur_muon;
                self().FillSingleMuonTree();
            }
        }

        truth_muon_list.push_back(std::move(cur_muon));
    }

    if (self().output_single_muon_tree) return;

    // ---- Build truth pairs ----
    self().muon_pair_list_cur_event_pre_resonance_cut.clear();
    self().resonance_tagged_muon_index_list_reco.clear();
    self().resonance_tagged_muon_index_list_truth.clear();

    for (int i = 0; i < (int)truth_muon_list.size() - 1; i++){
        for (int j = i + 1; j < (int)truth_muon_list.size(); j++){
            if (self().mpairRef()) self().mpairRef()->Clear();
            else self().mpairRef() = std::make_shared<pair_t>();

            self().mpairRef()->weight  = event_weight;
            self().mpairRef()->crossx  = event_weight;

            if (self().store_mc_trigger){
                self().mpairRef()->ev_pass_mu4  = b_HLT_mu4;  // event-level decisions (diagnostics)
                self().mpairRef()->ev_pass_2mu4 = b_HLT_2mu4;
            }

            self().mpairRef()->m1 = truth_muon_list.at(i);
            self().mpairRef()->m2 = truth_muon_list.at(j);

            self().h_cutAcceptanceRef()[self().mpairRef()->m1.truth_charge != self().mpairRef()->m2.truth_charge]
                ->Fill(double(nocut) + 0.5, event_weight);

            if (!self().PassCuts()) continue; // truth fiducial cuts

            self().mpairRef()->Update(); // compute reco+truth kinematics

            if constexpr (requires { self().FillPairOverlay(); }) {
                self().FillPairOverlay();
            }

            if (self().mpairRef()->m1.reco_match && self().mpairRef()->m2.reco_match){
                ResonanceTaggingReco();
                ResonanceTaggingTruth();
                // Same-vertex requirement (pp-conditions fullsim only): both muons must pass
                // the impact-parameter cuts w.r.t. the SAME vertex, exactly as the pp data
                // does. A no-op for every other sample type.
                bool ip_pass_primary = false;
                const int ip_vtx = UseAllVertexIP()
                    ? PairAllVertexIndex(self().mpairRef()->m1, self().mpairRef()->m2, &ip_pass_primary)
                    : -1;
                // disable_ip_cut is a debug switch that must disable the IP requirement at BOTH
                // levels; without the second clause it would only skip the per-muon test.
                const bool ip_pair_ok = !UseAllVertexIP() || self().disable_ip_cut || ip_vtx >= 0;
                self().mpairRef()->pair_pass_medium = (self().mpairRef()->m1.pass_medium && self().mpairRef()->m2.pass_medium && ip_pair_ok);
                self().mpairRef()->pair_pass_tight  = (self().mpairRef()->m1.pass_tight  && self().mpairRef()->m2.pass_tight  && ip_pair_ok);

                // Statistics counted ONLY over pairs that also pass the Tight WP, so the
                // reported fraction refers to a stated, physically meaningful population rather
                // than to "every truth-fiducial reco-matched pair" (which is not comparable to
                // the data number). See FinalizeExtra for the exact population.
                if (UseAllVertexIP() && ip_vtx >= 0 && self().mpairRef()->pair_pass_tight) {
                    ++n_allvtx_pairs_pass;
                    if (ip_vtx != 0)       ++n_allvtx_pairs_secondary;
                    if (!ip_pass_primary)  ++n_allvtx_pairs_added;
                }
                if (self().store_mc_trigger)
                    self().mpairRef()->pass2mu4 =
                        LookupPairPass2mu4(self().mpairRef()->m1.reco_ind, self().mpairRef()->m2.reco_ind);
            } else {
                self().mpairRef()->pair_pass_medium = false;
                self().mpairRef()->pair_pass_tight  = false;
            }

            self().muon_pair_list_cur_event_pre_resonance_cut.push_back(std::move(self().mpairRef()));
        }
    }

    // ---- Second loop: apply resonance veto and fill output ----
    for (int pair_ind = 0; pair_ind < (int)self().muon_pair_list_cur_event_pre_resonance_cut.size(); pair_ind++){
        self().mpairRef() = std::move(self().muon_pair_list_cur_event_pre_resonance_cut.at(pair_ind));
        if (!self().mpairRef()){
            std::cerr << "mpairRef() at second muon-pair loop NOT found!" << std::endl;
            continue;
        }

        if (self().mpairRef()->m1.reco_match && self().mpairRef()->m2.reco_match){
            self().mpairRef()->pair_pass_resonance_reco  = true;
            self().mpairRef()->pair_pass_resonance_truth = true;

            auto it1 = std::find(resonance_tagged_muon_index_list_reco.begin(),
                                 resonance_tagged_muon_index_list_reco.end(),
                                 self().mpairRef()->m1.ind);
            self().mpairRef()->pair_pass_resonance_reco &= (it1 == resonance_tagged_muon_index_list_reco.end());

            auto it2 = std::find(resonance_tagged_muon_index_list_reco.begin(),
                                 resonance_tagged_muon_index_list_reco.end(),
                                 self().mpairRef()->m2.ind);
            self().mpairRef()->pair_pass_resonance_reco &= (it2 == resonance_tagged_muon_index_list_reco.end());

            it1 = std::find(resonance_tagged_muon_index_list_truth.begin(),
                            resonance_tagged_muon_index_list_truth.end(),
                            self().mpairRef()->m1.ind);
            self().mpairRef()->pair_pass_resonance_truth &= (it1 == resonance_tagged_muon_index_list_truth.end());

            it2 = std::find(resonance_tagged_muon_index_list_truth.begin(),
                            resonance_tagged_muon_index_list_truth.end(),
                            self().mpairRef()->m2.ind);
            self().mpairRef()->pair_pass_resonance_truth &= (it2 == resonance_tagged_muon_index_list_truth.end());

            self().mpairRef()->pair_pass_medium_and_resonance =
                self().mpairRef()->pair_pass_resonance_reco && self().mpairRef()->pair_pass_medium;
            self().mpairRef()->pair_pass_tight_and_resonance =
                self().mpairRef()->pair_pass_resonance_reco && self().mpairRef()->pair_pass_tight;
        } else {
            self().mpairRef()->pair_pass_resonance_reco  = false;
            self().mpairRef()->pair_pass_resonance_truth = false;
            self().mpairRef()->pair_pass_medium                = false;
            self().mpairRef()->pair_pass_tight                 = false;
            self().mpairRef()->pair_pass_medium_and_resonance  = false;
            self().mpairRef()->pair_pass_tight_and_resonance   = false;
        }

        if (self().getPerformTruth()) self().PerformTruthPairAnalysisHook();

        self().FillMuonPairTree();
    }
}

// ---------------------------------------------------------------------------
// ProcessEventRecoSeeded -- store_reco_seeded_pairs (HIJING overlay or pp-conditions fullsim; see
// PythiaAlgCoreT.h). pp: no HIJING block, so every matched muon is Pythia (real_hijing must not occur).
// User decision 2026-10-15 (D1): background-provenance stack. Every pair of RECONSTRUCTED muons
// passing the nominal Medium selection (FillRecoQuantities -- the ONE definition, unchanged)
// enters, OS and SS, each muon classified per the repo's real/hadronic/fake criterion
// (prob / |id| / IsPrimary ONLY -- HIJING muons ARE real) and split real_pythia / real_hijing by
// whether the matched truth particle is one of the NOMINAL Pythia truth muons (the first
// GetNPythiaTruthMuons() entries of truth_muon_*, i.e. the Pythia generator block). That split
// uses the truth-container INDEX (muon_truth_index vs PythiaTruthMuonContainerIndex), so it is immune to the
// overlay's Pythia/HIJING barcode duplication; the nominal barcode matching is re-run only as a
// counted cross-check -- EXCEPT in pp (no HIJING, unique barcodes), where a real muon whose index
// lookup fails (missing NTUP index link) is classified by that barcode match (n_rs_pp_barcode_fallback),
// and every matched muon has gen = pythia. Everything else is nominal: per-event AMI weight, pair_pass_{medium,tight},
// resonance tagging as FLAGS only (no veto, exactly like ProcessEventFullsim), truth ancestry
// (flavor/origin/from_same_b) via PerformTruthPairAnalysisHook for real_pythia--real_pythia pairs.
// Differences forced by reco seeding: no truth-fiducial pair cut (the selection is the reco one),
// m1 = leading RECO muon (no truth-pT Sort -- most muons have no Pythia truth), trees split by
// RECO sign, and non-real_pythia muons carry default truth fields (pairs: sentinel -10).
// ---------------------------------------------------------------------------
template <class PairT, class MuonT, class Derived>
void PythiaFullSimExtras<PairT, MuonT, Derived>::ProcessEventRecoSeeded(int ev_num){
  if constexpr (!requires(muon_t& m){ m.reco_prov; m.truth_match_prob; m.truth_match_id; }) {
    throw std::runtime_error("ProcessEventRecoSeeded: muon type has no provenance fields (MuonRecoProvExtra)");
  } else {
    const size_t n_reco = muon_pt->size();
    if (muon_truth_prob->size() != n_reco || muon_truth_barcode->size() != n_reco ||
        muon_truth_id->size() != n_reco || muon_truth_IsPrimary->size() != n_reco ||
        muon_truth_index->size() != n_reco)
        throw std::runtime_error("ProcessEventRecoSeeded: reco-muon / muon_truth_* size mismatch");
    const float event_weight = static_cast<float>(self().fullsim_weight_factor);

    // ---- the NOMINAL Pythia truth-muon set, keyed by truth-container index ----
    const int n_pythia_truth_muons = self().GetNPythiaTruthMuons(truth_muon_pt->size());
    const std::unordered_map<int, int> pythia_truth_of_index = // container index -> truth_muon_* index
        self().PythiaTruthMuonContainerIndex(n_pythia_truth_muons);
    // generator split of the matched particle (Muon.h TruthMatchGen): container index < hijing_start => Pythia
    const int hijing_start = self().GetHijingBlockStartIndex();
    const int n_truth_container = self().TruthContainerSize();

    // ---- nominal barcode matching (identical to ProcessEventFullsim), cross-check (overlay); pp fallback when the index lookup fails ----
    std::vector<int> reco_to_truth_bc(n_reco, -1);
    {
        std::vector<bool> claimed(n_reco, false);
        for (int t = 0; t < n_pythia_truth_muons; t++) {
            const int bar = self().truth_muon_barcode->at(t);
            for (size_t r = 0; r < n_reco; r++) {
                if (muon_truth_prob->at(r) <= truth_match_prob_thrsh) continue;
                if (muon_truth_barcode->at(r) != bar || claimed[r]) continue;
                reco_to_truth_bc[r] = t; claimed[r] = true; break;
            }
        }
    }

    // ---- selected reco muons with provenance ----
    std::vector<muon_t> sel;
    for (size_t r = 0; r < n_reco; r++) {
        const float prob = muon_truth_prob->at(r);
        const int   id   = muon_truth_id->at(r);
        const bool  prim = muon_truth_IsPrimary->at(r);
        int prov = RecoMuonProv::unset;
        int jtruth = -1;
        if (prob <= truth_match_prob_thrsh)        prov = RecoMuonProv::fake;
        else if (std::abs(id) != 13 || !prim)      prov = RecoMuonProv::hadronic;
        else {
            auto it = pythia_truth_of_index.find(muon_truth_index->at(r));
            if (it != pythia_truth_of_index.end()) { prov = RecoMuonProv::real_pythia; jtruth = it->second; }
            else {
                if (muon_truth_index->at(r) < 0) ++n_rs_real_no_index; // counted, reported
                // pp: no HIJING block and no barcode duplication, so the nominal barcode match is unambiguous;
                // it recovers real muons whose NTUP index link is missing (pp24 FULL: 25 of 12.5M)
                if (!self().getIsFullsimOverlay() && reco_to_truth_bc[r] >= 0) {
                    prov = RecoMuonProv::real_pythia; jtruth = reco_to_truth_bc[r]; ++n_rs_pp_barcode_fallback;
                }
                else prov = RecoMuonProv::real_hijing;
            }
        }

        int gen = TruthMatchGen::none;
        if (prob > truth_match_prob_thrsh) {
            const int ix = muon_truth_index->at(r);
            if (ix >= 0 && ix < n_truth_container) gen = (ix < hijing_start) ? TruthMatchGen::pythia : TruthMatchGen::hijing;
            else {
                ++n_rs_matched_no_index;
                if (!self().getIsFullsimOverlay()) gen = TruthMatchGen::pythia; // pp: every truth particle is Pythia
            }
        }
        // consistency: a real muon is real_pythia iff its matched particle sits in the Pythia block
        if ((prov == RecoMuonProv::real_pythia) != (gen == TruthMatchGen::pythia)
            && (prov == RecoMuonProv::real_pythia || prov == RecoMuonProv::real_hijing)) ++n_rs_real_gen_mismatch;

        // cross-check against the nominal barcode matching (all reco muons, before selection)
        if (reco_to_truth_bc[r] >= 0 && prov != RecoMuonProv::real_pythia) ++n_rs_pythia_claimed_not_realpythia;
        if (prov == RecoMuonProv::real_pythia) {
            if (reco_to_truth_bc[r] < 0)            ++n_rs_realpythia_not_claimed;
            else if (reco_to_truth_bc[r] != jtruth) ++n_rs_realpythia_claimed_other;
        }

        muon_t m;
        m.ind       = static_cast<int>(r);   // RECO index (resonance tagging is per reco muon)
        m.ev_num    = ev_num;
        m.ev_weight = event_weight;
        FillRecoQuantities(m, static_cast<int>(r));
        if (!m.pass_medium) continue;        // nominal selection (Tight subset flagged below)

        m.reco_prov        = prov;
        m.truth_match_prob = prob;
        m.truth_match_id   = id;
        m.truth_match_gen  = gen;
        if (prov == RecoMuonProv::hadronic && gen != TruthMatchGen::none) ++n_rs_hadronic_gen[gen];
        if (prov == RecoMuonProv::real_pythia) {
            // truth fields exactly as the nominal truth-seeded muon
            m.truth_pt     = fabs(truth_muon_pt->at(jtruth)) / 1000.0f;
            m.truth_eta    = truth_muon_eta->at(jtruth);
            m.truth_phi    = truth_muon_phi->at(jtruth);
            m.truth_charge = truth_muon_ch->at(jtruth);
            m.truth_bar    = self().truth_muon_barcode->at(jtruth);
        }
        if constexpr (requires { self().FillMuonOverlay(m); }) self().FillMuonOverlay(m);
        ++n_rs_muons[prov];
        sel.push_back(std::move(m));
    }

    // ---- pairs ----
    self().muon_pair_list_cur_event_pre_resonance_cut.clear();
    resonance_tagged_muon_index_list_reco.clear();
    resonance_tagged_muon_index_list_truth.clear();

    auto both_pythia = [](const pair_t& p){
        return p.m1.reco_prov == RecoMuonProv::real_pythia && p.m2.reco_prov == RecoMuonProv::real_pythia;
    };

    for (int i = 0; i < (int)sel.size() - 1; i++) {
        for (int j = i + 1; j < (int)sel.size(); j++) {
            if (self().mpairRef()) self().mpairRef()->Clear();
            else self().mpairRef() = std::make_shared<pair_t>();
            auto& pair = *self().mpairRef();

            pair.weight = event_weight;
            pair.crossx = event_weight;
            pair.m1 = sel.at(i);
            pair.m2 = sel.at(j);
            if (pair.m2.pt > pair.m1.pt) std::swap(pair.m1, pair.m2); // m1 = leading RECO muon
            pair.PairValueCalc(); // reco (+ truth) kinematics, avg_centrality; no truth-pT Sort

            if constexpr (requires { self().FillPairOverlay(); }) self().FillPairOverlay();

            ResonanceTaggingReco();
            if (both_pythia(pair)) ResonanceTaggingTruth();

            // same-vertex IP requirement: identical to the nominal path (no-op for the overlay)
            bool ip_pass_primary = false;
            const int ip_vtx = UseAllVertexIP() ? PairAllVertexIndex(pair.m1, pair.m2, &ip_pass_primary) : -1;
            const bool ip_pair_ok = !UseAllVertexIP() || self().disable_ip_cut || ip_vtx >= 0;
            pair.pair_pass_medium = (pair.m1.pass_medium && pair.m2.pass_medium && ip_pair_ok);
            pair.pair_pass_tight  = (pair.m1.pass_tight  && pair.m2.pass_tight  && ip_pair_ok);

            self().muon_pair_list_cur_event_pre_resonance_cut.push_back(std::move(self().mpairRef()));
        }
    }

    // ---- resonance FLAGS (no veto), truth ancestry, fill ----
    auto tagged = [](const std::vector<int>& v, int ind){ return std::find(v.begin(), v.end(), ind) != v.end(); };
    for (auto& pp : self().muon_pair_list_cur_event_pre_resonance_cut) {
        self().mpairRef() = std::move(pp);
        if (!self().mpairRef()) continue;
        auto& pair = *self().mpairRef();

        const bool pythia_pair = both_pythia(pair);
        pair.pair_pass_resonance_reco  = !tagged(resonance_tagged_muon_index_list_reco, pair.m1.ind)
                                      && !tagged(resonance_tagged_muon_index_list_reco, pair.m2.ind);
        pair.pair_pass_resonance_truth = pythia_pair
                                      && !tagged(resonance_tagged_muon_index_list_truth, pair.m1.ind)
                                      && !tagged(resonance_tagged_muon_index_list_truth, pair.m2.ind);
        pair.pair_pass_medium_and_resonance = pair.pair_pass_resonance_reco && pair.pair_pass_medium;
        pair.pair_pass_tight_and_resonance  = pair.pair_pass_resonance_reco && pair.pair_pass_tight;

        if (pythia_pair && self().getPerformTruth()) {
            self().PerformTruthPairAnalysisHook(); // nominal flavor/origin/from_same_b tracing
        } else {
            // sentinel: no Pythia truth pair -> no flavor/origin information
            pair.m1_parent_group = -10;            pair.m2_parent_group = -10;
            pair.m1_hard_scatt_category = -10;     pair.m2_hard_scatt_category = -10;
            pair.muon_pair_flavor_category = -10;  pair.muon_pair_origin_category = -10;
            pair.from_same_b = false;              pair.from_same_ancestors = false;
            pair.from_same_resonance = false;      pair.resonance_contaminated = false;
            pair.pair_origin_analysis_skipped = true;
            pair.Qsplit = -10.;                    pair.mHard_relevant = -10.;
        }

        self().FillMuonPairTreeRecoSignPythia(self().current_ikin);
    }
  }
}
