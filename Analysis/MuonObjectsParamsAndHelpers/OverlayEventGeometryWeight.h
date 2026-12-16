// Event-geometry MC weight of the Pythia8 + HIJING overlay FULL production (Pb+Pb 2024 conditions): the factor that
// multiplies the NTP event weight (`weight` / `ev_weight`) so the MC matches Pb+Pb 2024 data in
//   (1) primary-vertex z   : w_z(new) / w_vtxz(NTP) per (slice, beam, z config, b config)      [D7, D7b]
//   (2) N_trk^{HI Tight}   : w(N_trk) in OCCUPANCY-matched centrality 0-50 % (N_trk >= occ threshold), 1 outside   [D8, D9, D13]
//                            or, for a weights file of domain "full" (D18, 2026-12-07: MC all events vs data FCal 0-80 %), w(N_trk) on
//                            EVERY event (threshold 0) -- read from the file's TNamed ntrk_weight_domain (absent = c050)
// and (3) the MC CENTRALITY itself: OCCUPANCY-MATCHED (D13) -- OccupancyCentrality(N_trk) from the data quantile map
//     N_trk -> FCal percentile. Every overlay-MC centrality binning (single-muon and pair) must use it INSTEAD of the MC FCal
//     (HIJING's FCal-vs-N_trk relation differs from data). Data keep their FCal centrality.
// Weights are DERIVED by plotting_codes/overlay_full_sample_qa/derive_event_geometry_weights.cxx (standalone, event level,
// D11) into kOverlayEvGeoWeightDir/event_geometry_weights_<tag>.root. Tracking doc:
// docs/tracking/hijing_overlay_pbpb24_full_sample_ntp_qa.md (D7-D13).
//
// *** The vertex-z part is DYNAMIC: it is tied to the per-z event counts of ONE farm record. CheckNtpFile() throws unless the
// *** NTP file being weighted was produced from the SAME farm record as the weights; every NTP rerun on a new record needs a
// *** re-derivation (derive_event_geometry_weights.cxx) and a new tag here.
//
// Usage (every downstream consumer of the overlay FULL NTP, single-muon AND pair level, RDF and standalone):
//   OverlayEvGeo::CheckNtpFile(ntp_path);                       // once per input file (throws on record mismatch)
//   w_total = weight * OverlayEvGeo::Factor(kin, beam, cfg_vtxz, cfg_b, ev_w_vtxz, ntrk_HItight);
//   centrality (percent, 0..99) = OverlayEvGeo::OccupancyCentrality(ntrk_HItight);
// Event-level inputs: single muons -> ev_kin, ev_beam, ev_cfg_vtxz, ev_cfg_b, ev_w_vtxz, ev_ntrk_HItight (MuonPbPbExtra, files
// written from 2026-11-26); pairs -> m1.ev_kin ... m1.ev_w_vtxz, ntrk_HItight (pair level).
// Tags in use (USER 2026-12-16, hijing_overlay_full_rerun_20261215.md): kTrigTag == kDefaultTag == the full-range tag of the 2026-12-15
// record for every chain (was D29: trigger full, reco c050); run_pbpb_overlay_mc_efficiencies.sh exports OVERLAY_EVGEO_WEIGHT per stage.
// Switch: env OVERLAY_EVGEO_WEIGHT = unset (use the default tag) | <tag> | "off" (factor 1; only for the weight-derivation
//         before/after views -- the FULL efficiency consumers (OverlayEventGeometryRDF.h, D26) throw on it).
// Thread-safe after the first call (static local init; read-only tables; no TGraph in the event loop).
#pragma once
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "TFile.h"
#include "TGraph.h"
#include "TNamed.h"
#include "TParameter.h"
#include "TTree.h"
#include "TVectorD.h"

namespace OverlayEvGeo {

inline const char* kWeightDir = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/hijing_overlay_event_geometry_weights/";
inline const char* kTrigTag = "frozen20261215_sumkde_full";   // TRIGGER chain: full-range N_trk weight (ntp_qa D18; 4 b incl. > 12 fm), NTP of merging-record_frozen_20261215.txt (b0to12p)
inline const char* kDefaultTag = "frozen20261215_sumkde_full";   // = kTrigTag: ONE full-range tag for every chain (USER 2026-12-16, hijing_overlay_full_rerun_20261215.md); was frozen20261125_sumkde (c050) for the reco chain

struct Tables {
    bool off = false;
    std::string tag, farm_record, config_set, domain;   // domain: c050 | full (N_trk weight domain of the file)
    std::map<int, std::pair<double, double>> wz;   // key -> (w_vtxz NTP, w_vtxz new)
    std::vector<double> wn;                        // w(N_trk) on the integer grid
    int nmin = 0, nmax = -1;                       // validity range (MC support in occupancy 0-50 %)
    int nthr = 0;                                  // weight applied for N_trk >= nthr: occupancy 0-50 % (c050) or 0 (full)
    std::vector<double> occN;                      // [c] = N_trk lower edge of percentile c+1 (descending)
};

// key of (pT-hat slice, beam, vertex-z config, b config) -- b config index 0..3 (b0to12p: 0-5, 5-9, 9-12, > 12 fm; base-4
// encoding, 2026-12-16); any other index throws. Which b exist is fixed by the weights file's config set (CheckNtpFile).
inline int Key(int kin, int beam, int z, int b)
{
    if (kin < 0 || kin >= 6 || beam < 0 || beam >= 4 || z < 0 || z >= 5 || b < 0 || b >= 4)
        throw std::runtime_error("OverlayEvGeo::Key: index outside the overlay config space (kin/beam/z/b)");
    return ((kin * 4 + beam) * 5 + z) * 4 + b;
}

inline const Tables& Get()
{
    static const Tables t = [] {
        Tables r;
        const char* env = std::getenv("OVERLAY_EVGEO_WEIGHT");
        const std::string sw = env ? env : "";
        if (sw == "off") { r.off = true; return r; }
        r.tag = sw.empty() ? kDefaultTag : sw;
        const std::string path = std::string(kWeightDir) + "event_geometry_weights_" + r.tag + ".root";
        std::unique_ptr<TFile> f(TFile::Open(path.c_str(), "READ"));
        if (!f || f->IsZombie()) throw std::runtime_error("OverlayEvGeo: cannot open " + path);
        auto* fr = dynamic_cast<TNamed*>(f->Get("farm_record"));
        auto* cs = dynamic_cast<TNamed*>(f->Get("config_set"));
        auto* tg = dynamic_cast<TTree*>(f->Get("w_vtxz_groups"));
        auto* dn = dynamic_cast<TNamed*>(f->Get("ntrk_weight_domain"));   // absent in files before D18 = c050
        r.domain = dn ? dn->GetTitle() : "c050";
        if (r.domain != "c050" && r.domain != "full") throw std::runtime_error("OverlayEvGeo: unknown ntrk_weight_domain '" + r.domain + "' in " + path);
        auto* gw = dynamic_cast<TGraph*>(f->Get(("w_ntrk_hitight_" + r.domain).c_str()));
        auto* p50 = dynamic_cast<TParameter<int>*>(f->Get("occ_ntrk_c050_threshold"));
        auto* vo = dynamic_cast<TVectorD*>(f->Get("occ_ntrk_edges"));
        auto* pmin = dynamic_cast<TParameter<int>*>(f->Get("w_ntrk_valid_min"));
        auto* pmax = dynamic_cast<TParameter<int>*>(f->Get("w_ntrk_valid_max"));
        if (!fr || !cs || !tg || !gw || !p50 || !vo || !pmin || !pmax) throw std::runtime_error("OverlayEvGeo: incomplete weights file " + path);
        r.farm_record = fr->GetTitle(); r.config_set = cs->GetTitle(); r.nthr = r.domain == "full" ? 0 : p50->GetVal(); r.occN.assign(vo->GetMatrixArray(), vo->GetMatrixArray() + vo->GetNrows()); r.nmin = pmin->GetVal(); r.nmax = pmax->GetVal();
        Int_t k, bm, z, b; Double_t w0, w1;
        tg->SetBranchAddress("kin", &k); tg->SetBranchAddress("beam", &bm); tg->SetBranchAddress("cfg_vtxz", &z);
        tg->SetBranchAddress("cfg_b", &b); tg->SetBranchAddress("w_vtxz_ntp", &w0); tg->SetBranchAddress("w_vtxz_new", &w1);
        for (Long64_t i = 0; i < tg->GetEntries(); ++i) { tg->GetEntry(i); r.wz[Key(k, bm, z, b)] = {w0, w1}; }
        r.wn.resize(gw->GetN());
        for (int i = 0; i < gw->GetN(); ++i) {
            if (std::fabs(gw->GetX()[i] - i) > 1e-9) throw std::runtime_error("OverlayEvGeo: N_trk weight grid is not 0,1,2,...");
            r.wn[i] = gw->GetY()[i];
        }
        if (r.nmin < 0 || r.nmax >= (int)r.wn.size() || r.nmin > r.nmax) throw std::runtime_error("OverlayEvGeo: bad validity range");
        return r;
    }();
    return t;
}

// The NTP file must come from the farm record the weights were derived on (vertex-z part is dynamic).
inline void CheckNtpFile(const std::string& ntp_path)
{
    const Tables& t = Get();
    if (t.off) return;
    // config set from the file name token "_cfgset_<set>" (followed by '_' or '.'): the N_trk weight is built on the b mixture of
    // ONE set and the w_z table on its groups; the farm-record stamp alone does not distinguish sets made from the same record
    const std::string tok = "_cfgset_" + t.config_set;
    const size_t pos = ntp_path.find(tok);
    const char nx = (pos == std::string::npos || pos + tok.size() >= ntp_path.size()) ? '\0' : ntp_path[pos + tok.size()];
    if (pos == std::string::npos || (nx != '_' && nx != '.'))
        throw std::runtime_error("OverlayEvGeo: NTP " + ntp_path + " is not config set " + t.config_set + " (weights " + t.tag + ")");
    std::unique_ptr<TFile> f(TFile::Open(ntp_path.c_str(), "READ"));
    if (!f || f->IsZombie()) throw std::runtime_error("OverlayEvGeo::CheckNtpFile: cannot open " + ntp_path);
    auto* mt = dynamic_cast<TTree*>(f->Get("meta_tree_out"));
    const TObject* st = mt ? mt->GetUserInfo()->FindObject("overlay_farm_record") : nullptr;
    const std::string rec = st ? st->GetTitle() : "(no stamp)";
    if (rec != t.farm_record)
        throw std::runtime_error("OverlayEvGeo: NTP " + ntp_path + " farm record " + rec + " != weights (" + t.tag + ") record " + t.farm_record +
                                 " -- re-derive the weights (derive_event_geometry_weights.cxx) for this NTP");
}

// MC centrality (percent class 0..N-1; = N beyond the last edge), OCCUPANCY-matched: first c with N_trk >= occN[c] (D13).
inline int OccupancyCentrality(int ntrk)
{
    const Tables& t = Get();
    if (t.off) throw std::runtime_error("OverlayEvGeo::OccupancyCentrality: weights switched off (no occupancy map)");
    if (ntrk < 0) throw std::runtime_error("OverlayEvGeo: N_trk^{HI Tight} not filled (-1): NTP file written before 2026-11-26?");
    for (size_t c = 0; c < t.occN.size(); ++c) if (ntrk >= t.occN[c]) return (int)c;
    return (int)t.occN.size();
}

// N_trk part alone (c050: occupancy 0-50 %, i.e. N_trk >= nthr, 1 outside; full: every event). Outside the validity range the weight is CLAMPED to the edge
// value (the KDE-tail ratio is meaningless there); NTrkOutsideRange() lets a consumer count such objects.
inline bool NTrkOutsideRange(int ntrk) { const Tables& t = Get(); return !t.off && ntrk >= t.nthr && (ntrk < t.nmin || ntrk > t.nmax); }
inline double NTrkFactor(int ntrk)
{
    const Tables& t = Get();
    if (t.off) return 1.;
    if (ntrk < 0) throw std::runtime_error("OverlayEvGeo: N_trk^{HI Tight} not filled (-1): NTP file written before 2026-11-26?");
    if (ntrk < t.nthr) return 1.;
    return t.wn[std::clamp(ntrk, t.nmin, t.nmax)];
}

// vertex-z part alone: w_z(new) / w_vtxz(NTP); checks that the object's stored w_vtxz is the one the weights were built on.
inline double VtxZFactor(int kin, int beam, int cfg_vtxz, int cfg_b, float ev_w_vtxz)
{
    const Tables& t = Get();
    if (t.off) return 1.;
    auto it = t.wz.find(Key(kin, beam, cfg_vtxz, cfg_b));
    if (it == t.wz.end()) throw std::runtime_error("OverlayEvGeo: config group not in the weights (other NTP / config set?)");
    if (std::fabs(it->second.first - ev_w_vtxz) > 1e-5 * it->second.first)
        throw std::runtime_error("OverlayEvGeo: object w_vtxz != the NTP w_vtxz the weights were derived on");
    return it->second.second / it->second.first;
}

// Full factor multiplying the NTP weight.
inline double Factor(int kin, int beam, int cfg_vtxz, int cfg_b, float ev_w_vtxz, int ntrk_HItight)
{
    return VtxZFactor(kin, beam, cfg_vtxz, cfg_b, ev_w_vtxz) * NTrkFactor(ntrk_HItight);
}

// ---- VERTEX-Z WEIGHT EFFICIENCY-IMPACT STUDY (D17 of hijing_overlay_pbpb24_full_sample_ntp_qa.md, user 2026-12-02) ----
// Opt-in env OVERLAY_EVGEO_STUDY (overlay FULL only; unset = nominal chain, untouched):
//   "ntrk"      : factor = NTrkFactor            (NTP weight keeps the production f_z w_vtxz)
//   "ntrk_vtxz" : factor = VtxZFactor * NTrkFactor (= Factor: new hat-function w_z)
// Both variants use the OCCUPANCY-matched MC centrality (D13), so they differ ONLY by the vertex-z weight. Products carry
// StudySuffix() = "_evgeo_<variant>". Consumers: FillMCTrigEffHists (Step 1) and the overlay pair bin-migration filler.
inline std::string StudyVariant()
{
    const char* e = std::getenv("OVERLAY_EVGEO_STUDY");
    const std::string v = e ? e : "";
    if (!v.empty() && v != "ntrk" && v != "ntrk_vtxz")
        throw std::runtime_error("OVERLAY_EVGEO_STUDY must be unset, 'ntrk' or 'ntrk_vtxz', got '" + v + "'");
    if (!v.empty() && Get().off)
        throw std::runtime_error("OVERLAY_EVGEO_STUDY set while OVERLAY_EVGEO_WEIGHT=off (no weights / occupancy map)");
    return v;
}
inline std::string StudySuffix(const std::string& v) { return v.empty() ? "" : "_evgeo_" + v; }
inline double StudyFactor(const std::string& v, int kin, int beam, int cfg_vtxz, int cfg_b, float ev_w_vtxz, int ntrk_HItight)
{
    if (v == "ntrk")      return NTrkFactor(ntrk_HItight);
    if (v == "ntrk_vtxz") return Factor(kin, beam, cfg_vtxz, cfg_b, ev_w_vtxz, ntrk_HItight);
    throw std::runtime_error("OverlayEvGeo::StudyFactor: no study variant '" + v + "'");
}

}  // namespace OverlayEvGeo
