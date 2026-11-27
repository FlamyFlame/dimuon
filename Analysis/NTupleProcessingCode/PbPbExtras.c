#include "PbPbExtras.h"
#include "Riostream.h"
#include "TLorentzVector.h"
#include "time.h"
#include "TFile.h"
#include "TParameter.h"

template <class Derived>
void PbPbExtras<Derived>::PerformTChainFill(){

  self().fChainRef() = new TChain("HeavyIonD3PD","HeavyIonD3PD");
  self().fChainRef()->SetMakeClass(1);

  std::string file_path;
  if (!self().isRun3){
    std::string data_trigeffcy_dir = "user.soumya.TrigRates.physics_HP.PbPb20" + std::to_string(self().run_year) + ".15April2022._MYSTREAM/";
    file_path = self().data_dir + data_trigeffcy_dir + "data_pbpb" + std::to_string(self().run_year) + "_trigeffcy_part" + std::to_string(self().file_batch) + ".root";
  } else{
    file_path = self().data_dir + "data_pbpb" + std::to_string(self().run_year) + "_part" + std::to_string(self().file_batch) + ".root";
  }

  // add file to TChain if file path exists
  if (!gSystem->AccessPathName(file_path.c_str())) {
      self().fChainRef()->Add(file_path.c_str());
  } else {
      std::cerr << "File does not exist: " << file_path << std::endl;
      throw std::exception();
  }
}

template <class Derived>
void PbPbExtras<Derived>::InitInputExtra(){
  
  // Enable branches BEFORE SetBranchAddress: with SetMakeClass(1) + prior SetBranchStatus("*",0),
  // calling SetBranchAddress on a disabled branch returns code 3 and doesn't connect the buffer.
  self().fChainRef()->SetBranchStatus("FCal_Et"   , 1);
  self().fChainRef()->SetBranchStatus("FCal_Et_P" , 1);
  self().fChainRef()->SetBranchStatus("FCal_Et_N" , 1);
  self().fChainRef()->SetBranchStatus("centrality", 1);
  self().fChainRef()->SetBranchAddress("FCal_Et"   , &FCal_Et);
  self().fChainRef()->SetBranchAddress("FCal_Et_P" , &FCal_Et_P);  // side A
  self().fChainRef()->SetBranchAddress("FCal_Et_N" , &FCal_Et_N);  // side C
  self().fChainRef()->SetBranchAddress("centrality", &centrality);

  if (self().isRun3) {
    self().fChainRef()->SetBranchStatus("zdc_ZdcEnergy",              1);
    self().fChainRef()->SetBranchStatus("zdc_ZdcTime",                1);
    self().fChainRef()->SetBranchStatus("zdc_ZdcModulePreSampleAmp",  1);
    self().fChainRef()->SetBranchStatus("trk_numqual",                1);
    self().fChainRef()->SetBranchAddress("zdc_ZdcEnergy",             zdc_ZdcEnergy);
    self().fChainRef()->SetBranchAddress("zdc_ZdcTime",               zdc_ZdcTime);
    self().fChainRef()->SetBranchAddress("zdc_ZdcModulePreSampleAmp", zdc_ZdcModulePreSampleAmp);
    self().fChainRef()->SetBranchAddress("trk_numqual",               &trk_numqual);
    InitEventSel();
  }
}

template <class Derived>
void PbPbExtras<Derived>::InitOutputSettingsExtra(){
  if (turn_on_ctr_binned_tree_writing){
    if (self().output_single_muon_tree){
      // in addition, write centrality-binned trees: need for scrambling
      for (int jctr = 0; jctr < ParamsSet::nCtrIntvls; jctr++){
        muonOutTreeBinned[jctr] = new TTree(Form("muon_tree_ctr%d",jctr+1),Form("all muons, centrality bin %d",jctr+1));
        muonOutTreeBinned[jctr]->Branch("MuonObj",&self().muon_raw_ptr);
      }
    }
    else{
      for (unsigned int ksign = 0; ksign < ParamsSet::nSigns; ksign++){
        for (unsigned int jctr = 0; jctr < ParamsSet::nCtrIntvls; jctr++){
          muonPairOutTreeBinned[jctr][ksign] = new TTree(Form("muon_pair_tree_ctr%u_sign%u",jctr+1,ksign+1),Form("all muon pairs, ctr%u, sign%u",jctr+1,ksign+1));
          muonPairOutTreeBinned[jctr][ksign]->Branch("MuonPairObj",&self().mpair_raw_ptr);
        }        
      }      
    }
  }
}


template <class Derived>
void PbPbExtras<Derived>::FillMuonPairExtra(int pair_ind){
  if (self().debug_mode) std::cout << "DEBUG: Calling PbPbExtras::FillMuonPairPbPb" << std::endl;

  if (!self().mpairRef()) {
    throw std::runtime_error("PbPbExtras::FillMuonPairExtra: mpair is nullptr");
  }

  self().mpairRef()->m1.ev_centrality = centrality;
  self().mpairRef()->m2.ev_centrality = centrality;
  self().mpairRef()->FCal_Et   = FCal_Et   * 1e-6f;  // MeV → TeV (raw)
  self().mpairRef()->FCal_Et_A = FCal_Et_P * 1e-6f;
  self().mpairRef()->FCal_Et_C = FCal_Et_N * 1e-6f;
  self().mpairRef()->m1.ev_FCal_Et = FCal_Et * 1e-6f;
  self().mpairRef()->m2.ev_FCal_Et = FCal_Et * 1e-6f;

  if (self().isRun3){
    self().mpairRef()->year = self().run_year;

    self().mpairRef()->ZDC_E_tot = zdc_ZdcEnergy[0] + zdc_ZdcEnergy[1];  // [0]=C, [1]=A (project convention; a sum here, so the order is irrelevant)
    self().mpairRef()->ZDC_t_A   = zdc_ZdcTime[1];   // [1] = A-side
    self().mpairRef()->ZDC_t_C   = zdc_ZdcTime[0];   // [0] = C-side
    float preamp_A = 0.f, preamp_C = 0.f;
    for (int i = 0; i < 4; ++i) preamp_A += zdc_ZdcModulePreSampleAmp[1][i];  // [1]=A
    for (int i = 0; i < 4; ++i) preamp_C += zdc_ZdcModulePreSampleAmp[0][i];  // [0]=C
    self().mpairRef()->ZDC_preamp_A = preamp_A;
    self().mpairRef()->ZDC_preamp_C = preamp_C;

    if (trk_numqual && trk_numqual->size() >= 8) {
      self().mpairRef()->ntrk_HIloose         = (*trk_numqual)[2];
      self().mpairRef()->ntrk_HItight         = (*trk_numqual)[3];
      self().mpairRef()->ntrk_HIloose_noPtCut = (*trk_numqual)[6];
      self().mpairRef()->ntrk_HItight_noPtCut = (*trk_numqual)[7];
      self().mpairRef()->m1.ev_ntrk_HItight   = (*trk_numqual)[3];   // event-level copy on each muon (MuonPbPbExtra)
      self().mpairRef()->m2.ev_ntrk_HItight   = (*trk_numqual)[3];
    }
  } else {
    self().mpairRef()->year = self().run_year;
    self().mpairRef()->UpdateCentrality();
  }
}

template <class Derived>
template <class MuonT>
void PbPbExtras<Derived>::FillSingleMuonExtra(MuonT& mu){
  // Event-level fields of the single muon (single_muon_only_events mode, Run 3 only). The centrality is
  // computed by the SAME code path as the pair's avg_centrality (MuonPairPbPb::PairValueCalcHook: skim
  // `centrality` branch, overridden by the 2023 FCal table for 2025/26), so the mixing centrality is on
  // exactly the convention of the analysis pairs.
  MuonPairPbPb tmp;
  tmp.year    = self().run_year;
  tmp.FCal_Et = FCal_Et * 1e-6f;  // MeV -> TeV, as in FillMuonPairExtra
  tmp.m1.ev_centrality = centrality;
  tmp.m2.ev_centrality = centrality;
  tmp.PairValueCalcHook();
  mu.ev_centrality = tmp.avg_centrality;
  mu.ev_FCal_Et    = FCal_Et * 1e-6f;
  mu.ev_ntrk_HItight = (trk_numqual && trk_numqual->size() >= 8) ? (*trk_numqual)[3] : -1;   // event N_trk^{HI Tight}
}

template <class Derived>
void PbPbExtras<Derived>::FillSingleMuonTreeExtra(){
  if (turn_on_ctr_binned_tree_writing){
    for (int jctr = 0; jctr < self().pms.nCtrIntvls; jctr++){
      if (self().muon_raw_ptr->ev_centrality >= self().pms.CtrStep * jctr && self().muon_raw_ptr->ev_centrality < self().pms.CtrStep *(jctr+1)){
        muonOutTreeBinned[jctr]->Fill();
      }
    }    
  }
}

template <class Derived>
void PbPbExtras<Derived>::FillMuonPairTreeExtra(){
  if (turn_on_ctr_binned_tree_writing){
    int nsign = (self().mpairRef()->same_sign)? 0:1;
    for (unsigned int jctr = 0; jctr < self().pms.nCtrIntvls; jctr++){
      if (self().mpairRef()->avg_centrality >= self().pms.CtrStep * jctr && self().mpairRef()->avg_centrality < self().pms.CtrStep *(jctr+1)){
        muonPairOutTreeBinned[jctr][nsign]->Fill();
      }
    }      
  }
}


template <class Derived>
void PbPbExtras<Derived>::InitEventSel() {
  const std::string path = PbPbEvSelCutsPath(self().run_year);
  TFile* f = TFile::Open(path.c_str(), "READ");
  if (!f || f->IsZombie())
    throw std::runtime_error("PbPbExtras::InitEventSel: cuts file not found: " + path);

  auto get_graph = [&](const char* key) -> TGraph* {
    TGraph* g = (TGraph*)f->Get(key);
    if (!g) throw std::runtime_error(std::string("PbPbExtras::InitEventSel: key not found: ") + key);
    return (TGraph*)g->Clone();
  };
  auto get_param = [&](const char* key) -> double {
    TParameter<double>* p = (TParameter<double>*)f->Get(key);
    if (!p) throw std::runtime_error(std::string("PbPbExtras::InitEventSel: key not found: ") + key);
    return p->GetVal();
  };

  g_evsel_cut1_    = get_graph(PbPbEvSelKey::kZDCFCalCut);
  evsel_cut2_      = PbPbReadZdcTimeWindow(f, self().run_year);   // throws if missing or != PbPbZdcTimeCut(yr)
  evsel_cut3_A_    = (float)get_param(PbPbEvSelKey::kPreampACutADC);
  evsel_cut3_C_    = (float)get_param(PbPbEvSelKey::kPreampCCutADC);
  g_evsel_cut4_    = get_graph(PbPbEvSelKey::kNTrkFracCutLo);
  g_evsel_cut5_lo_ = get_graph(PbPbEvSelKey::kNTrkFCalCutLo);
  g_evsel_cut5_hi_ = get_graph(PbPbEvSelKey::kNTrkFCalCutHi);

  // Per-run ZDC preamp cuts (mu+7sigma, keyed by run number), used when the year's cuts
  // file provides them.  This is PRESENCE-DRIVEN, not year-gated: only the PbPb25 file
  // carries `t_preamp_per_run` today (verified: the 2023 and 2024 cuts files have no
  // such key), so 2023/2024 keep the scalar cut exactly as before, while a new year
  // (2026) picks the per-run cuts up automatically if and only if its cuts file was
  // derived with them.  A year gate here would silently give a new year the scalar cut.
  {
    TTree* t = dynamic_cast<TTree*>(f->Get(PbPbEvSelKey::kPreampPerRunTree));
    if (t) {
      Int_t    run_num = 0;
      Double_t cut_a = 0., cut_c = 0.;
      t->SetBranchAddress("run_number", &run_num);
      t->SetBranchAddress("cut_A_ADC",  &cut_a);
      t->SetBranchAddress("cut_C_ADC",  &cut_c);
      for (Long64_t i = 0; i < t->GetEntries(); ++i) {
        t->GetEntry(i);
        evsel_cut3_per_run_[run_num] = {(float)cut_a, (float)cut_c};
      }
      std::cout << "PbPbExtras::InitEventSel: loaded per-run preamp cuts for "
                << evsel_cut3_per_run_.size() << " runs (scalar fallback A="
                << evsel_cut3_A_ << " C=" << evsel_cut3_C_ << " ADC)." << std::endl;
    } else {
      std::cout << "PbPbExtras::InitEventSel: no per-run preamp TTree in "
                << path << "; using the scalar cut A=" << evsel_cut3_A_
                << " C=" << evsel_cut3_C_ << " ADC." << std::endl;
    }
  }

  f->Close();

  evsel_bad_runs_ = PbPbBadRuns(self().run_year % 2000);
  evsel_bad_lbs_  = PbPbBadLBRanges(self().run_year % 2000);
  if (!evsel_bad_runs_.empty() || !evsel_bad_lbs_.empty())
    std::cout << "PbPbExtras::InitEventSel: excluding " << evsel_bad_runs_.size()
              << " bad run(s) and " << evsel_bad_lbs_.size()
              << " bad-LB range(s) for PbPb 20" << (self().run_year % 2000) << std::endl;

  std::cout << "PbPbExtras::InitEventSel: loaded cuts from " << path << std::endl;

}

template <class Derived>
bool PbPbExtras<Derived>::PassEventSel() const {
  // Exclude bad runs / bad LBs (data quality; PbPbEventSelConfig.h) -- before any cut
  if (PbPbIsBadRunLB(evsel_bad_runs_, evsel_bad_lbs_,
                     static_cast<int>(self().RunNumber), self().lbn))
    return false;

  const float fcal_AC = (FCal_Et_P + FCal_Et_N) * 1e-6f;              // MeV → TeV
  const float zdc_tot = (zdc_ZdcEnergy[0] + zdc_ZdcEnergy[1]) / 1000.f; // GeV → TeV (matches cut derivation)

  // Cut 1: ZDC-FCal banana
  if (zdc_tot > (float)PbPbEvSelEvalCut(g_evsel_cut1_, fcal_AC)) return false;

  // Cut 2: ZDC time box
  if (!PbPbPassZdcTime(evsel_cut2_, zdc_ZdcTime[1], zdc_ZdcTime[0])) return false;  // [1]=A, [0]=C

  // Cut 3: ZDC preamp amplitude (per-run mu+7sigma where the year's cuts file provides
  // them -- currently PbPb25; hard scalar cut otherwise)
  float preamp_A = 0.f, preamp_C = 0.f;
  for (int i = 0; i < 4; ++i) preamp_A += zdc_ZdcModulePreSampleAmp[1][i];  // [1]=A
  for (int i = 0; i < 4; ++i) preamp_C += zdc_ZdcModulePreSampleAmp[0][i];  // [0]=C
  float cut3_A = evsel_cut3_A_, cut3_C = evsel_cut3_C_;
  if (!evsel_cut3_per_run_.empty()) {
    auto it = evsel_cut3_per_run_.find(static_cast<int>(self().RunNumber));
    if (it != evsel_cut3_per_run_.end()) {
      cut3_A = it->second.first;
      cut3_C = it->second.second;
    }
  }
  if (preamp_A >= cut3_A && preamp_C >= cut3_C) return false;  // fail only if both sides exceed threshold

  // Cut 4: nTrk HItight fraction
  if (!trk_numqual || (int)trk_numqual->size() < 4) return false;
  const int ntrk_total = (*trk_numqual)[0];  // total nTrk
  const int ntrk_tight = (*trk_numqual)[3];  // HItight + pT
  if (ntrk_total > 0) {
    const double frac = (double)ntrk_tight / ntrk_total;
    if (frac < PbPbEvSelEvalCut(g_evsel_cut4_, ntrk_total)) return false;
  }

  // Cut 5: nTrk HItight vs FCal ET band
  if ((double)ntrk_tight < PbPbEvSelEvalCut(g_evsel_cut5_lo_, fcal_AC)) return false;
  if ((double)ntrk_tight > PbPbEvSelEvalCut(g_evsel_cut5_hi_, fcal_AC)) return false;

  return true;
}

template <class Derived>
void PbPbExtras<Derived>::InitParamsExtra(){
  self().isPbPb = true;
  self().cutLabels.assign(cutLabelsPbPb.begin(), cutLabelsPbPb.end()); // cuts (filters) on muon pairs, read from muon_pair_enums_data.h
  self().numCuts = static_cast<int>(CutsPbPb::nCuts_PbPb_data);

  int run_year_short = self().run_year % 2000;
  bool is_run3_local = (run_year_short > 20);

  // Part counts = merged data_pbpb<yr>_part<N>.root files on disk (Sep-2026 recovery skims
  // added 2023 part5 and 2025 part7; 2023 part6 = Oct-2026 re-skim of the events the May merge
  // step lost in runs 463315/462759; 2026 = 7 parts, every GRL run at 100 %).  A too-low
  // value SILENTLY processes a subset of the year, and the Condor model (one job per
  // file_batch in 1..queue) assumes contiguity.  Keep this equal to the .sub queue counts,
  // QUEUE_COUNTS in the Pb+Pb pipelines, ScrambGen::NParts and the plotting part lists --
  // Analysis/pipelines/preflight_pbpb_year.sh <yr> cross-checks all of them against
  //     ls ~/usatlasdata/dimuon_data/pbpb_20<yr> | grep -E '^data_pbpb<yr>_part[0-9]+\.root$'
  // (strict pattern: a plain glob also matches the *.bak_<date>.root re-merge files).
  // grid_monitor rewrites these entries automatically -- keep the exact "{yy, N}" spacing.
  std::map<int, int> run_year_to_file_batch_max_map = {
    {23, 6}, {24, 2}, {25, 7}, {26, 7}, {15, 7}, {18, 7}
  };
  // check for run year
  if (is_run3_local){
    if (run_year_short != 23 && run_year_short != 24 && run_year_short != 25 && run_year_short != 26){
      std::cerr<<"Error:: If isRun3 is true, run_year must be set to (20)23, (20)24, (20)25, or (20)26"<<std::endl;
      throw std::exception();
    }
  }else{
    if (run_year_short != 15 && run_year_short != 18){
      std::cerr<<"Error:: If isRun3 be false, run_year must be set to (20)15 or (20)18"<<std::endl;
      throw std::exception();      
    }
  }

  // check for file batch
  if (self().file_batch <= 0 || self().file_batch > run_year_to_file_batch_max_map[run_year_short]){
    std::cerr<<"Error:: file_batch "<<self().file_batch<<" is invalid for run year 20"<<run_year_short
             <<"! Must be in range 1-"<<run_year_to_file_batch_max_map[run_year_short]<<std::endl;
    throw std::exception();
  }
}
