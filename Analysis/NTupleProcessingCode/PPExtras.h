#pragma once

#include <vector>
#include "Riostream.h"
#include "TChain.h"
#include "../MuonObjectsParamsAndHelpers/muon_pair_enums_data.h"
#include "PPEventSelConfig.h"

template <class PairT, class MuonT, class Derived, class... Extras>
class DimuonDataAlgCoreT;

template <class Derived>
class PPExtras {
  template <class, class, class, class...> friend class DimuonDataAlgCoreT;

protected:
  Derived& self() { return static_cast<Derived&>(*this); }
  const Derived& self() const { return static_cast<const Derived&>(*this); }

    void InitParamsExtra();
  void PerformTChainFill();

  // ---- ALL-VERTEX impact-parameter selection (pp only) --------------------------------
  // The skim's PrimaryVertices dump, in container order. vtx_z[0] is the primary vertex --
  // the same one the skim used to reference every muon's stored z0.
  std::vector<float>* vtx_z    {nullptr};
  std::vector<int>*   vtx_ntrk {nullptr};

  // Bad-LB exclusion (PPEventSelConfig.h): run 488456 LB 84-220 (new pp-ref GRL), applied before any cut
  std::vector<PPBadLBRange> evsel_bad_lbs_;
  bool PassEventSelExtra();

  void InitInputBranchesDimuonAnalysisExtra();
  bool PassD0Z0Extra();

  // ---- pp24 JET-TRIGGERED sample (jettrig_sample; docs/tracking/pp24_jettrig_mu4_dr_data_check.md D1) ----------
  // Number of input parts data_pp24jet_part1..N (skim doc D5). PLACEHOLDER P1: check against the files on disk.
  static constexpr int kJetTrigFileBatchMax = 4;
  // Event-level values written beside every pair / single muon (jet mode only). The per-pair / per-muon trigger
  // MATCH flags stay the nominal ones; these are (a) the mu4 prescale weight of the direct mu4 efficiency (method 1:
  // the HLT_mu4_L1MU3V decision is prescaled, ~x12 in pp24) and (b) tripwires (a match without the event decision).
  Bool_t  ev_pass_HLT_mu4_  {false};
  Bool_t  ev_pass_HLT_2mu4_ {false};
  Float_t ev_mu4_prescale_  {-1.f};   // -1 = the input has no prescale branch (pair modes only; single-muon mode throws)
  Float_t in_mu4_prescale_  {-1.f};   // input buffer of f_HLT_mu4_L1MU3V_prescale
  bool    have_mu4_prescale_{false};
  void InitOutputTreesExtra();

public:
  ~PPExtras(){}
};
