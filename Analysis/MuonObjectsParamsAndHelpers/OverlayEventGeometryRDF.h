// OverlayEventGeometryRDF.h -- apply the APPROVED event-geometry MC weights of the Pythia8+HIJING overlay FULL production to an
// RDataFrame node of its ntuple-processing output (docs/tracking/pbpb_overlay_full_efficiencies.md D26, user 2026-12-02;
// weights: OverlayEventGeometryWeight.h, docs/tracking/hijing_overlay_pbpb24_full_sample_ntp_qa.md D7/D7b/D7c/D13/D14).
//
// The weight and the MC centrality are REDEFINED in place, under their NTP names, so every existing selection / fill downstream of
// the node (centrality cuts, Histo*(..., "weight"), Sum("weight"), inverse weights w/eps, ...) uses them without further change:
//   pair trees   (muon_pair_tree_sign1/2): weight         := weight    x Factor(m1 event fields, ntrk_HItight)
//                                          avg_centrality := OccupancyCentrality(ntrk_HItight)
//   single-muon trees (muon_tree):         ev_weight      := ev_weight x Factor(ev_* event fields, ev_ntrk_HItight)
//                                          ev_centrality  := OccupancyCentrality(ev_ntrk_HItight)
// Factor = w_z(new)/w_z(production) x w(N_trk^{HI Tight}). Call it on the ROOT node of a FULL-overlay NTP file only (it runs
// CheckNtpFile, which throws for any other file); the TEST samples are never weighted.
// D17 efficiency-impact study: the variant is an EXPLICIT argument (default "" = nominal Factor); only the consumers that write
// `_evgeo_<variant>`-suffixed products pass it (FillMCTrigEffHists Step 1, FillPairBinMigration) -- the env OVERLAY_EVGEO_STUDY is
// never read here, so an exported variable cannot bend a nominal-named product. "ntrk" = N_trk factor only, "ntrk_vtxz" = Factor.
// Derive EVERY node of a consumer from the returned node (a second, non-derived reader of the same split single-muon branch in
// the same event loop fails in TTreeReader). OVERLAY_EVGEO_WEIGHT=off makes ApplyPair/ApplySingle/RequireStamp throw up front: an
// unweighted FULL baseline is not supported any more (D26). RequireStamp also rejects a D17 study-variant file.
#pragma once
#include <string>

#include <ROOT/RDataFrame.hxx>

#include "OverlayEventGeometryWeight.h"

namespace OverlayEvGeo {

inline double AppliedFactor(const std::string& study, int kin, int beam, int z, int b, float wz, int ntrk)
{
    return study.empty() ? Factor(kin, beam, z, b, wz, ntrk) : StudyFactor(study, kin, beam, z, b, wz, ntrk);
}

// Centrality label of the FULL-overlay MC products (provenance TNamed / canvas text).
inline const char* kCentralityKind = "Occupancy centrality";
// Provenance stamp written into every D26-weighted product (value = weights tag) and checked by its consumers.
inline const char* kStampKey = "overlay_event_geometry_weight";
inline void RequireStamp(TDirectory* f, const std::string& who)
{
    if (Get().off) throw std::runtime_error(who + ": OVERLAY_EVGEO_WEIGHT=off -- no unweighted FULL baseline (D26)");
    if (f && f->Get("overlay_evgeo_study"))
        throw std::runtime_error(who + ": " + f->GetName() + " is a D17 study variant (overlay_evgeo_study), not the nominal product");
    auto* t = f ? dynamic_cast<TNamed*>(f->Get(kStampKey)) : nullptr;
    if (!t || std::string(t->GetTitle()).empty() || std::string(t->GetTitle()) != Get().tag)
        throw std::runtime_error(who + ": " + (f ? f->GetName() : "(null)") + " has no / another " + kStampKey + " stamp (want '"
                                 + Get().tag + "', got '" + (t ? t->GetTitle() : "none") + "') -- pre-D26 (unweighted) product, refill it");
}

// D26: an unweighted FULL baseline is not supported -- fail before any event loop, never inside it.
inline void RequireOn()
{
    if (Get().off) throw std::runtime_error("OverlayEvGeo: OVERLAY_EVGEO_WEIGHT=off -- the FULL-overlay efficiencies need the D26 weights");
}

inline ROOT::RDF::RNode ApplyPair(ROOT::RDF::RNode df, const std::string& ntp_path, const std::string& st = "")
{
    RequireOn();
    CheckNtpFile(ntp_path);
    return df
        .Redefine("weight", [st](double w, int kin, int beam, int z, int b, float wz, int n) {
                      return w * AppliedFactor(st, kin, beam, z, b, wz, n); },
                  {"weight", "m1.ev_kin", "m1.ev_beam", "m1.ev_cfg_vtxz", "m1.ev_cfg_b", "m1.ev_w_vtxz", "ntrk_HItight"})
        .Redefine("avg_centrality", [](int n) { return OccupancyCentrality(n); }, {"ntrk_HItight"});
}

inline ROOT::RDF::RNode ApplySingle(ROOT::RDF::RNode df, const std::string& ntp_path, const std::string& st = "")
{
    RequireOn();
    CheckNtpFile(ntp_path);
    return df
        .Redefine("ev_weight", [st](float w, int kin, int beam, int z, int b, float wz, int n) {
                      return (float)(w * AppliedFactor(st, kin, beam, z, b, wz, n)); },
                  {"ev_weight", "ev_kin", "ev_beam", "ev_cfg_vtxz", "ev_cfg_b", "ev_w_vtxz", "ev_ntrk_HItight"})
        .Redefine("ev_centrality", [](int n) { return OccupancyCentrality(n); }, {"ev_ntrk_HItight"});
}

}  // namespace OverlayEvGeo
