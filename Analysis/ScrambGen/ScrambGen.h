#ifndef ScrambGen_h
#define ScrambGen_h
// Mixed-event combinatoric pair generator (PbPb), modern object model.
// Reads single-muon trees (one TTree `muon_tree`, one branch `MuonObj` of type MuonPbPb,
// one entry = one muon), bins muons by ev_centrality into ParamsSet::nCtrIntvls 5%-wide
// intervals, and forms UNCORRELATED pairs by mixing two muons from DIFFERENT events within
// the SAME interval. Writes muon_pair_tree_sign1 (SS) / muon_pair_tree_sign2 (OS) with a
// `MuonPairObj` (MuonPairPbPb) branch, so the existing RDF reads it as df_ss / df_op and the
// RDF signal_cuts build the mixed-event minv template T_mix.
// NO resonance / photoproduction / dR / minv cuts here (those live in the RDF signal_cuts).
// See docs/tracking/low_mass_dimuon_template_fit.md (Design Decision "ScrambGen rewrite").
#include "../MuonObjectsParamsAndHelpers/MuonPairPbPb.h"   // MuonPbPb, MuonPairPbPb, MuonPairBase/Reco
#include "../MuonObjectsParamsAndHelpers/ParamsSet.h"       // ParamsSet::nCtrIntvls, CtrStep
#include <TChain.h>
#include <TFile.h>
#include <TTree.h>
#include <TRandom3.h>
#include <vector>
#include <string>
#include <iostream>
#include <stdexcept>
#include <algorithm>
#include <TSystem.h>

class ScrambGen {
public:
   int  oversample = 5;          // N_pairs(interval) = oversample * N_muons(interval); shape-only (N_C floats in fit)
   UInt_t rng_seed = 20260623;   // fixed seed -> reproducible scrambled sample
   ScrambGen() {}
   ~ScrambGen() {}
   void Run(int run_year);       // 23 / 24 / 25 / 26

   // ---- single-muon-only-event mixing (template_fit_analysis_decisions.md TF10 §4c, Step 7) ----
   // Input = the single_muon_only_events NTP trees (one muon per event, WP-specific). Every muon with
   // ev_centrality >= 0 gets `partners_per_muon` partners drawn uniformly from the OTHER muons with
   // |c_j - c_i| <= ctr_window_max (integer percentile; 4 <=> |Delta ctr| < 5 %). One muon per event, so
   // "different muon" == "different event". A pair is STORED only if pair pT > ParamsSet::signal_pair_pt_min
   // and minv < precut_minv_max (looser than every histogram filled downstream; disk only).
   void RunSingleMuOnly(int run_year, bool tight);
   int    partners_per_muon = 20;
   int    ctr_window_max    = 4;
   double precut_minv_max   = 4.0; // GeV

private:
   TRandom3 rng;

   static std::string DataDir(int yr){
      return "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/pbpb_20" + std::to_string(yr) + "/";
   }
   // Number of single-muon-tree part files per year.  Explicit per year and throwing
   // on an unknown one: the old "everything else -> 6" fallback silently gave any new
   // year 2025's part count, and TChain::Add only warns on a missing file, so T_mix
   // would have been built from a subset (or from nothing) with no error.
   // Keep equal to file_batch_max{yr} in PbPbExtras.c, `queue N` in the run_pbpb_<yr>*.sub
   // files and QUEUE_COUNTS in the Pb+Pb pipelines; preflight_pbpb_year.sh <yr> cross-checks.
   static int NParts(int yr){
      switch (yr % 2000) {
         case 23: return 6;
         case 24: return 2;
         case 25: return 7;
         case 26: return 7;
         default:
            throw std::runtime_error("ScrambGen::NParts: no part count for Pb+Pb run year 20" +
                                     std::to_string(yr % 2000));
      }
   }
   static std::string SingleMuOnlyTag(bool tight){
      return std::string("_single_mu4_mindR_0_02") + (tight ? "_tight" : "") + "_single_mu_only_evts";
   }
   static std::string OutputPathSingleMuOnly(int yr, bool tight){
      return DataDir(yr) + "muon_pairs_pbpb_20" + std::to_string(yr) + "_single_mu4_single_mu_only_evts" +
             (tight ? "_tight" : "") + "_scrambled.root";
   }
   static std::string OutputPath(int yr){
      return DataDir(yr) + "muon_pairs_pbpb_20" + std::to_string(yr) + "_single_mu4_scrambled.root";
   }

   // Load all muons from the per-part single-muon trees into per-interval vectors.
   void LoadMuons(int yr, std::vector<std::vector<MuonPbPb>>& by_ctr){
      by_ctr.assign(ParamsSet::nCtrIntvls, {});
      TChain ch("muon_tree");
      for (int p = 1; p <= NParts(yr); ++p){
         ch.Add((DataDir(yr) + "single_muon_trees_pbpb_20" + std::to_string(yr) +
                 "_part" + std::to_string(p) + "_single_mu4_mindR_0_02.root").c_str());
      }
      MuonPbPb* m = nullptr;
      ch.SetBranchAddress("MuonObj", &m);
      const Long64_t nentries = ch.GetEntries();
      // TChain::Add only WARNS on a missing file, so a year whose single-muon trees are
      // not on disk yet (or only partially downloaded) would otherwise sail through and
      // produce a scrambled file built from nothing -- which then passes the existence
      // check in RDFBasedHistFillingPbPb and feeds an EMPTY mixed-event template T_mix
      // into the template fit.  Fail loudly instead.
      if (nentries == 0)
         throw std::runtime_error("ScrambGen::LoadMuons: no entries for Pb+Pb 20" +
                                  std::to_string(yr % 2000) + " -- expected " +
                                  std::to_string(NParts(yr)) + " single-muon tree part(s) in " +
                                  DataDir(yr) + ". Run the NTuple processing first.");
      for (Long64_t i = 0; i < nentries; ++i){
         ch.GetEntry(i);
         if (!m) continue;
         const int c = m->ev_centrality;
         if (c < 0) continue;                                   // exclude >85% / invalid
         const int idx = c / (int)ParamsSet::CtrStep;           // 5%-wide interval index
         if (idx < 0 || idx >= (int)ParamsSet::nCtrIntvls) continue;
         by_ctr[idx].push_back(*m);                             // copy the muon object
      }
   }

   // Mix muons within each interval and write the SS/OS scrambled pair trees.
   void GeneratePairs(int yr, std::vector<std::vector<MuonPbPb>>& by_ctr){
      // Refuse to create the output at all if there is nothing to mix: an empty
      // muon_pairs_*_scrambled.root is worse than none, because downstream code checks
      // only that the file EXISTS.
      size_t n_in = 0;
      for (const auto& v : by_ctr) n_in += v.size();
      if (n_in == 0)
         throw std::runtime_error("ScrambGen::GeneratePairs: no input muons for Pb+Pb 20" +
                                  std::to_string(yr % 2000) + " -- refusing to write " +
                                  OutputPath(yr));
      TFile* out = new TFile(OutputPath(yr).c_str(), "recreate");
      if (!out || out->IsZombie()){ std::cerr << "[ScrambGen] cannot open output " << OutputPath(yr) << std::endl; return; }
      MuonPairPbPb* pair = new MuonPairPbPb();
      TTree* t_ss = new TTree("muon_pair_tree_sign1", "scrambled same-sign (SS) pairs");
      TTree* t_op = new TTree("muon_pair_tree_sign2", "scrambled opposite-sign (OS) pairs");
      t_ss->Branch("MuonPairObj", &pair);
      t_op->Branch("MuonPairObj", &pair);

      long n_ss = 0, n_op = 0;
      for (int c = 0; c < (int)ParamsSet::nCtrIntvls; ++c){
         std::vector<MuonPbPb>& mu = by_ctr[c];
         const int nm = (int)mu.size();
         if (nm < 2) continue;
         const long target = (long)oversample * nm;
         for (long k = 0; k < target; ++k){
            const int i = (int)rng.Integer(nm);
            int j = i, tries = 0;
            do { j = (int)rng.Integer(nm); } while (mu[j].ev_num == mu[i].ev_num && ++tries < 50);
            if (mu[j].ev_num == mu[i].ev_num) continue;          // could not find a different-event partner
            *pair = MuonPairPbPb();                              // reset
            pair->m1 = mu[i];
            pair->m2 = mu[j];
            pair->year   = yr;
            pair->weight = 1.0;
            pair->Update();   // minv, pair_pt/eta, dr, same_sign
            // Set the mixed-pair centrality label EXPLICITLY from the two binned muons. Both are in the
            // SAME 5% interval so the average is the correct label. This is REQUIRED: for year==25
            // Update()->PairValueCalcHook calls UpdateCentrality() which recomputes centrality from the
            // PAIR-level FCal_Et — which a mixed pair (two different events) does not have (stays -1e6 ->
            // GetCentrality returns -1), so without this override ALL yr25 pairs get avg_centrality=-1 and
            // are dropped by the RDF centrality filter. (yr23/24 take the ev_centrality-average path, so this
            // is a no-op there — same value.)
            pair->avg_centrality = (mu[i].ev_centrality + mu[j].ev_centrality) / 2;
            if (pair->same_sign){ t_ss->Fill(); ++n_ss; }
            else                { t_op->Fill(); ++n_op; }
         }
      }
      out->cd();
      t_ss->Write();
      t_op->Write();
      std::cout << "[ScrambGen yr" << yr << "] SS=" << n_ss << "  OS=" << n_op
                << "  -> " << OutputPath(yr) << std::endl;
      out->Close();
      delete pair;
   }
};

inline void ScrambGen::RunSingleMuOnly(int run_year, bool tight){
   const int yr = run_year % 2000;
   rng.SetSeed(rng_seed);
   if (partners_per_muon < 1 || ctr_window_max < 0)
      throw std::runtime_error("ScrambGen::RunSingleMuOnly: invalid partners_per_muon / ctr_window_max");

   // ---- load all muons (ev_centrality >= 0), sorted by centrality ----
   TChain ch("muon_tree");
   for (int p = 1; p <= NParts(yr); ++p){
      const std::string f = DataDir(yr) + "single_muon_trees_pbpb_20" + std::to_string(yr) + "_part" +
                            std::to_string(p) + SingleMuOnlyTag(tight) + ".root";
      if (gSystem->AccessPathName(f.c_str()))
         throw std::runtime_error("ScrambGen::RunSingleMuOnly: missing input part " + f);
      ch.Add(f.c_str());
   }
   MuonPbPb* m = nullptr;
   ch.SetBranchAddress("MuonObj", &m);
   const Long64_t nentries = ch.GetEntries();
   if (nentries == 0) throw std::runtime_error("ScrambGen::RunSingleMuOnly: no input muons");
   const int NC = 85;                                     // ev_centrality in [0, 84]; -1 = beyond 85 %
   std::vector<std::vector<MuonPbPb>> by_c(NC);
   long n_excl = 0;
   for (Long64_t i = 0; i < nentries; ++i){
      if (ch.GetEntry(i) <= 0 || !m) throw std::runtime_error("ScrambGen::RunSingleMuOnly: GetEntry failed");
      const int c = m->ev_centrality;
      if (c < 0) { ++n_excl; continue; }
      if (c >= NC) throw std::runtime_error("ScrambGen::RunSingleMuOnly: ev_centrality out of range: " + std::to_string(c));
      by_c[c].push_back(*m);
   }
   std::vector<MuonPbPb> mu;  mu.reserve(nentries - n_excl);
   std::vector<long> off(NC + 1, 0);                      // muons with centrality c: [off[c], off[c+1])
   for (int c = 0; c < NC; ++c){ off[c] = (long)mu.size(); for (auto& x : by_c[c]) mu.push_back(x); by_c[c].clear(); by_c[c].shrink_to_fit(); }
   off[NC] = (long)mu.size();
   std::cout << "[ScrambGen single-mu-only yr" << yr << (tight ? " Tight" : " Medium") << "] loaded " << mu.size()
             << " muons (" << n_excl << " with ev_centrality < 0 excluded)" << std::endl;

   // ---- output ----
   const std::string out_path = OutputPathSingleMuOnly(yr, tight);
   TFile* out = new TFile(out_path.c_str(), "recreate");
   if (!out || out->IsZombie()) throw std::runtime_error("ScrambGen::RunSingleMuOnly: cannot open output " + out_path);
   MuonPairPbPb* pair = new MuonPairPbPb();
   TTree* t_ss = new TTree("muon_pair_tree_sign1", "mixed-event same-sign (SS) pairs, single-muon-only events");
   TTree* t_op = new TTree("muon_pair_tree_sign2", "mixed-event opposite-sign (OS) pairs, single-muon-only events");
   t_ss->Branch("MuonPairObj", &pair);
   t_op->Branch("MuonPairObj", &pair);

   long n_gen = 0, n_ss = 0, n_op = 0;
   for (long i = 0; i < (long)mu.size(); ++i){
      const int ci = mu[i].ev_centrality;
      const long lo = off[std::max(0, ci - ctr_window_max)];
      const long hi = off[std::min(NC, ci + ctr_window_max + 1)];
      const long n_cand = hi - lo - 1;                    // all muons in the window except muon i itself
      if (n_cand < 1) continue;
      for (int k = 0; k < partners_per_muon; ++k){
         long j = lo + (long)rng.Integer((UInt_t)n_cand);
         if (j >= i) ++j;                                 // skip muon i (i is inside [lo, hi))
         ++n_gen;
         *pair = MuonPairPbPb();
         pair->m1 = mu[i];
         pair->m2 = mu[j];
         pair->year   = yr;
         pair->weight = 1.0;
         pair->Update();
         // explicit centrality label: a mixed pair has no pair-level FCal (see GeneratePairs)
         pair->avg_centrality = (pair->m1.ev_centrality + pair->m2.ev_centrality) / 2;
         // Tight tag exactly as the data NTP (DimuonDataAlgCoreT: m1.quality & m2.quality & 16)
         pair->pair_pass_tight = (pair->m1.quality & pair->m2.quality & 16);
         if (!(pair->pair_pt > ParamsSet::signal_pair_pt_min && pair->minv < precut_minv_max)) continue;
         if (pair->same_sign){ t_ss->Fill(); ++n_ss; }
         else                { t_op->Fill(); ++n_op; }
      }
   }
   out->cd();
   t_ss->Write();
   t_op->Write();
   out->Close();
   delete pair;
   std::cout << "[ScrambGen single-mu-only yr" << yr << (tight ? " Tight" : " Medium") << "] generated " << n_gen
             << " pairs; stored (pair pT > " << ParamsSet::signal_pair_pt_min << ", m < " << precut_minv_max
             << ") SS=" << n_ss << " OS=" << n_op << " -> " << out_path << std::endl;
}

inline void ScrambGen::Run(int run_year){
   rng.SetSeed(rng_seed);
   std::vector<std::vector<MuonPbPb>> by_ctr;
   LoadMuons(run_year, by_ctr);
   long tot = 0;
   for (auto& v : by_ctr) tot += (long)v.size();
   std::cout << "[ScrambGen yr" << run_year << "] loaded " << tot << " muons into "
             << ParamsSet::nCtrIntvls << " centrality intervals (5% each)" << std::endl;
   GeneratePairs(run_year, by_ctr);
}

#endif
