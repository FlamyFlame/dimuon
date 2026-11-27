#pragma once

#include "../Utilities/tchain_helpers.h"
#include "TTree.h"
#include <type_traits>

template <class Derived>
class PythiaFullSimOverlayExtras {
    template <class, class, class, class...> friend class PythiaAlgCoreT;
    template <class, class, class> friend class PythiaFullSimExtras;

protected:
    Derived& self() { return static_cast<Derived&>(*this); }
    const Derived& self() const { return static_cast<const Derived&>(*this); }

    Float_t overlay_FCal_Et{};
    Float_t overlay_FCal_Et_P{}, overlay_FCal_Et_N{};
    Int_t   overlay_centrality{};
    std::vector<int>* overlay_trk_numqual{nullptr};
    // event vertex (config-set mode only): reco vertex [0] = primary, truth vertex [0] = the pinned
    // simulation vertex (truth_vtx_x/y are not read: ~200 kB/event each, x/y are fixed by the request)
    std::vector<float>* overlay_vtx_x{nullptr};
    std::vector<float>* overlay_vtx_y{nullptr};
    std::vector<float>* overlay_vtx_z{nullptr};
    std::vector<float>* overlay_truth_vtx_z{nullptr};
    // event_tree (config-set mode): one row per processed event, for the vertex / event-level QA
    TTree* overlay_event_tree{nullptr};
    struct { Int_t cfg_vtxz, cfg_b, beam, kin, centrality, n_vtx; Float_t weight, w_vtxz, w_b, vtx_x, vtx_y, vtx_z, truth_vtx_z, FCal_Et; } ev_row{};

    bool CfgSetMode() { return !self().overlay_config_set.empty(); }
    // Pb+Pb 2024 FULL production: FCal Sigma E_T -> centrality with the 2023 FCal edges (user 2026-11-09;
    // placeholder until a 2024 calibration exists, docs/placeholder.md). 1 % classes, -1 beyond 85 %.
    int Centrality2023(float fcal_tev) {
        using pair_t = std::decay_t<decltype(*self().mpairRef())>;
        return pair_t::GetCentralityPbPb2023(fcal_tev);
    }

    void InitParamsExtra(){
        self().setIsFullsimOverlay(true);
        self().pythia_only_barcode_cache = true;
    }

    void InitInputExtra() {
        for (int ikin = 0; ikin < self().nKinRanges; ikin++)
            for (int ibeam = 0; ibeam < self().nBeamTypes; ibeam++) {
                auto* ch = self().evChains_kn_beam[ikin][ibeam];
                if (!ch) continue;
                enable_and_bind(ch, "FCal_Et",    &overlay_FCal_Et);
                enable_and_bind(ch, "FCal_Et_P",  &overlay_FCal_Et_P);
                enable_and_bind(ch, "FCal_Et_N",  &overlay_FCal_Et_N);
                enable_and_bind(ch, "centrality",  &overlay_centrality);
                enable_and_bind(ch, "trk_numqual", &overlay_trk_numqual);
                if (CfgSetMode()) {
                    // vtx_* are otherwise bound only by the all-vertex IP selection, which is pp-conditions only
                    enable_and_bind(ch, "vtx_x",       &overlay_vtx_x);
                    enable_and_bind(ch, "vtx_y",       &overlay_vtx_y);
                    enable_and_bind(ch, "vtx_z",       &overlay_vtx_z);
                    enable_and_bind(ch, "truth_vtx_z", &overlay_truth_vtx_z);
                }
            }
    }

    void InitOutputTreesExtra() {
        if (!CfgSetMode()) return;
        overlay_event_tree = new TTree("event_tree", "one row per processed overlay event (config-set mode)");
        overlay_event_tree->Branch("cfg_vtxz",    &ev_row.cfg_vtxz,    "cfg_vtxz/I");
        overlay_event_tree->Branch("cfg_b",       &ev_row.cfg_b,       "cfg_b/I");
        overlay_event_tree->Branch("beam",        &ev_row.beam,        "beam/I");
        overlay_event_tree->Branch("kin",         &ev_row.kin,         "kin/I");
        overlay_event_tree->Branch("centrality",  &ev_row.centrality,  "centrality/I");
        overlay_event_tree->Branch("n_vtx",       &ev_row.n_vtx,       "n_vtx/I");
        overlay_event_tree->Branch("weight",      &ev_row.weight,      "weight/F");
        overlay_event_tree->Branch("w_vtxz",      &ev_row.w_vtxz,      "w_vtxz/F");
        overlay_event_tree->Branch("w_b",         &ev_row.w_b,         "w_b/F");
        overlay_event_tree->Branch("vtx_x",       &ev_row.vtx_x,       "vtx_x/F");
        overlay_event_tree->Branch("vtx_y",       &ev_row.vtx_y,       "vtx_y/F");
        overlay_event_tree->Branch("vtx_z",       &ev_row.vtx_z,       "vtx_z/F");
        overlay_event_tree->Branch("truth_vtx_z", &ev_row.truth_vtx_z, "truth_vtx_z/F");
        overlay_event_tree->Branch("FCal_Et",     &ev_row.FCal_Et,     "FCal_Et/F");
        // what this run read: one row per chained (kin, beam, config); filled here (InitInput ran before)
        TTree* tc = new TTree("cfgset_counts", "events kept (duplicated Pythia events excluded) per (kin, beam, config) and their w_z");
        Int_t k, b, z, ib; Long64_t n; Double_t w, wb;
        tc->Branch("kin", &k, "kin/I"); tc->Branch("beam", &b, "beam/I");
        tc->Branch("cfg_vtxz", &z, "cfg_vtxz/I"); tc->Branch("cfg_b", &ib, "cfg_b/I");
        tc->Branch("n_events", &n, "n_events/L"); tc->Branch("w_vtxz", &w, "w_vtxz/D"); tc->Branch("w_b", &wb, "w_b/D");
        for (const auto& c : self().fullsim_cfgset_counts) { k = c.kin; b = c.beam; z = c.cfg_vtxz; ib = c.cfg_b; n = c.n_events; w = c.w_vtxz; wb = c.w_b; tc->Fill(); }
        tc->ResetBranchAddresses();
        TTree* td = new TTree("dropped_pythia_duplicates", "second copies of Pythia events, skipped by the event loop (config-set mode)");
        int dk, db, dz, dib, dt; Long64_t de, dn;
        td->Branch("kin", &dk, "kin/I"); td->Branch("beam", &db, "beam/I"); td->Branch("cfg_vtxz", &dz, "cfg_vtxz/I"); td->Branch("cfg_b", &dib, "cfg_b/I");
        td->Branch("tid", &dt, "tid/I"); td->Branch("chain_entry", &de, "chain_entry/L"); td->Branch("event_number", &dn, "event_number/L");
        for (const auto& d : self().fullsim_dropped_duplicates) { dk = d.kin; db = d.beam; dz = d.cfg_vtxz; dib = d.cfg_b; dt = d.tid; de = d.entry; dn = d.event_number; td->Fill(); }
        td->ResetBranchAddresses();
    }

    // Called once per event, AFTER the truth-seeded muon processing of PythiaFullSimExtras (declared
    // first in the Extras list) -- order irrelevant here: this only reads event branches.
    void ProcessEventFullsim(int /*ev_num*/) {
        if (!CfgSetMode() || !overlay_event_tree) return;
        ev_row.cfg_vtxz   = self().cur_cfg_vtxz;
        ev_row.cfg_b      = self().cur_cfg_b;
        ev_row.beam       = self().cur_beam;
        ev_row.kin        = self().cur_kin;
        ev_row.FCal_Et    = overlay_FCal_Et * 1e-6f;
        ev_row.centrality = Centrality2023(ev_row.FCal_Et);
        ev_row.weight     = static_cast<float>(self().fullsim_weight_factor);
        ev_row.w_vtxz     = static_cast<float>(self().cur_w_vtxz);
        ev_row.w_b        = static_cast<float>(self().cur_w_b);
        const bool hv = overlay_vtx_z && !overlay_vtx_z->empty();
        ev_row.n_vtx      = overlay_vtx_z ? (int)overlay_vtx_z->size() : 0;
        ev_row.vtx_x      = hv ? overlay_vtx_x->at(0) : 1e6f;
        ev_row.vtx_y      = hv ? overlay_vtx_y->at(0) : 1e6f;
        ev_row.vtx_z      = hv ? overlay_vtx_z->at(0) : 1e6f;
        ev_row.truth_vtx_z = (overlay_truth_vtx_z && !overlay_truth_vtx_z->empty()) ? overlay_truth_vtx_z->at(0) : 1e6f;
        overlay_event_tree->Fill();
    }

    template <class MuonT>
    void FillMuonOverlay(MuonT& muon) {
        if constexpr (requires { muon.ev_centrality; muon.ev_FCal_Et; }) {
            muon.ev_FCal_Et    = overlay_FCal_Et * 1e-6f;
            // config-set (FULL production) mode: 2023 FCal edges; test samples keep the NTUP value
            muon.ev_centrality = CfgSetMode() ? Centrality2023(muon.ev_FCal_Et) : overlay_centrality;
        }
        if constexpr (requires { muon.ev_ntrk_HItight; })   // event N_trk^{HI Tight}, as the pair's ntrk_HItight
            muon.ev_ntrk_HItight = (overlay_trk_numqual && overlay_trk_numqual->size() >= 8) ? (*overlay_trk_numqual)[3] : -1;
        if constexpr (requires { muon.ev_cfg_vtxz; muon.ev_w_vtxz; }) {
            muon.ev_beam = self().cur_beam;
            muon.ev_kin  = self().cur_kin;
            if (CfgSetMode()) {
                muon.ev_cfg_vtxz = self().cur_cfg_vtxz;
                muon.ev_cfg_b    = self().cur_cfg_b;
                muon.ev_w_vtxz   = static_cast<float>(self().cur_w_vtxz);
                muon.ev_w_b      = static_cast<float>(self().cur_w_b);
                const bool hv = overlay_vtx_z && !overlay_vtx_z->empty();
                muon.ev_vtx_x = hv ? overlay_vtx_x->at(0) : 1e6f;
                muon.ev_vtx_y = hv ? overlay_vtx_y->at(0) : 1e6f;
                muon.ev_vtx_z = hv ? overlay_vtx_z->at(0) : 1e6f;
                muon.ev_truth_vtx_z = (overlay_truth_vtx_z && !overlay_truth_vtx_z->empty()) ? overlay_truth_vtx_z->at(0) : 1e6f;
            }
        }
    }

    void FillPairOverlay() {
        auto& pair = *self().mpairRef();
        if constexpr (requires { pair.FCal_Et; pair.avg_centrality; }) {
            pair.FCal_Et   = overlay_FCal_Et   * 1e-6f;
            pair.FCal_Et_A = overlay_FCal_Et_P * 1e-6f;
            pair.FCal_Et_C = overlay_FCal_Et_N * 1e-6f;
            pair.year = 24;
            if (overlay_trk_numqual && overlay_trk_numqual->size() >= 8) {
                pair.ntrk_HIloose         = (*overlay_trk_numqual)[2];
                pair.ntrk_HItight         = (*overlay_trk_numqual)[3];
                pair.ntrk_HIloose_noPtCut = (*overlay_trk_numqual)[6];
                pair.ntrk_HItight_noPtCut = (*overlay_trk_numqual)[7];
            }
        }
    }
};
