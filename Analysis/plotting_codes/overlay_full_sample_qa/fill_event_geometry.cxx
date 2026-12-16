// EVENT-level FCal Sum E_T and N_trk^{HI Tight}: Pb+Pb 2024 data vs the Pythia8 + HIJING overlay FULL production
// (DIAGNOSIS: is the MC event-geometry shape like data, i.e. is a reweighting needed?). Fill stage; drawn by
// plot_event_geometry.cxx. Tracking doc: docs/tracking/hijing_overlay_pbpb24_full_sample_ntp_qa.md (2026-11-16).
//
// STANDALONE from the raw NTUPs (user 2026-11-16: event-level quantities, one entry per EVENT, not per pair).
// Selection (user 2026-11-16), identical for data and MC unless stated:
//   - event-level HLT_mu4_L1MU3V (the data skim is triggered; no per-muon match)
//   - >= 2 reconstructed muons in the raw muon collection (muon_pt size; no WP, no truth match)
//   - MC ONLY: the second copies of duplicated Pythia events that the NTP dropped (its dropped_pythia_duplicates tree) are
//     skipped; reused HIJING events are NOT deduplicated (user rules 2026-11-24)
//   - DATA ONLY: bad run / LB exclusion + event-selection cuts 1-5, EXACT mirror of PbPbExtras::PassEventSel
//     (NTupleProcessingCode/PbPbExtras.c; same cuts file and helpers of PbPbEventSelConfig.h; same as
//     plotting_codes/event_selection/fill_pbpb_evsel_run_lb_diag.cxx). MC: no event selection (ZDC not simulated).
// Quantities: FCal = (FCal_Et_P + FCal_Et_N) * 1e-6 TeV; N_trk^{HI Tight} = trk_numqual[3] (HI_TIGHT, pT > 400 MeV);
// vertex z = vtx_z[0] [mm] (primary vertex), drawn by plot_vtxz_data_vs_overlay.cxx.
// Weight-derivation inputs (2026-11-25, D7-D9 of the tracking doc; used by derive_event_geometry_weights.cxx):
//   h_ntrk_fine (1-track bins) and h_ntrk_fine_c050 (same, centrality 0-50 %: FCal >= FCal_ET_Bins_PbPb2024[49]);
//   h_ntrk_fine_c080 (same, centrality 0-80 %: FCal >= FCal_ET_Bins_PbPb2024[79]; D18 2026-12-07, data side of the full-range weight);
//   MC ONLY: per-event tree `ev` of the filled events (group key, HIJING-event fingerprint hj, N_trk, FCal, z, NTP weight w,
//   NTP w_vtxz of the group) -- hj = hash of the first 60 truth pT after the truth-barcode reset to 1 (start of the HIJING
//   block; same fingerprint as the 2026-11-24 reuse study) -> lets the derivation count DISTINCT HIJING events and bootstrap them.
// MC weight = the production NTP event weight (sigma*eff_filt * r_iso * w_b / N(beam,slice,b) * w_z), which is
// CONSTANT per (slice, beam, z, b) group: read from the NTP event_tree, checked constant per group, attached by
// the group tag of each input file (list from build_event_geometry_mc_inputs.py = exactly the NTP's datasets).
//
// Usage (setup.sh first):
//   root -l -b -q 'fill_event_geometry.cxx+("data", "<part>", "<out.root>", first, last)'   // part = 1 | 2
//   root -l -b -q 'fill_event_geometry.cxx+("mc", "<list.txt>", "<out.root>", first, last)' // list line range
#include <cmath>
#include <functional>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

#include "TChain.h"
#include "TFile.h"
#include "TGraph.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TLeaf.h"
#include "TNamed.h"
#include "TParameter.h"
#include "TSystem.h"
#include "TTree.h"

#include "../../NTupleProcessingCode/PbPbEventSelConfig.h"
#include "../../MuonObjectsParamsAndHelpers/MuonPairPbPb.h"

namespace evgeo {
// Histogram axes (diagnosis; no analysis binning exists for these event variables). FCal 0.02 TeV bins;
// N_trk 20-track bins; ranges cover the full Pb+Pb 2024 data (cut-5 band reaches ~3500 at 5.5 TeV).
const int kNF = 300; const double kF0 = -0.2, kF1 = 5.8;
const int kNT = 200; const double kT0 = 0., kT1 = 4000.;
const int kNZ = 5000; const double kZ0 = -250., kZ1 = 250.;   // 0.1 mm: lets the plot stage rebin to any cell edges; |z| < 250 mm = skim cut
const std::string kNTP = "/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_hijing_overlay_full_sample/"
                         "muon_pairs_pythia_fullsim_hijing_overlay_pbpb24_no_data_resonance_cuts_cfgset_b0to12p.root";
int Key(int k, int bm, int z, int b) { return ((k * 4 + bm) * 5 + z) * 4 + b; }   // base-4 b (set b0to12p: 0-5, 5-9, 9-12, > 12 fm; 2026-12-16)
// the canonical FCal table is a protected static of PairPbPbExtras; read it through a derived accessor (no retyped values)
struct FCalEdges2024 : PairPbPbExtras<MuonPairPbPb> { static const std::vector<float>& Get() { return FCal_ET_Bins_PbPb2024; } };
const int kNTF = 4000;   // 1-track bins for the N_trk weight derivation

struct Out {
    TFile f; TH1D *hf, *ht, *hz, *hcnt, *htf, *htf50, *htf80; TH2D* h2; TTree* ev = nullptr;
    Int_t e_key = 0, e_ntrk = 0; ULong64_t e_hj = 0; Float_t e_fcal = 0.f, e_vz = 0.f; Double_t e_w = 0., e_wz = 0.;
    explicit Out(const std::string& p, bool with_tree) : f(p.c_str(), "RECREATE") {
        hf = new TH1D("h_fcal", ";FCal #Sigma E_{T} [TeV];events", kNF, kF0, kF1);
        ht = new TH1D("h_ntrk", ";N_{trk}^{HI Tight};events", kNT, kT0, kT1);
        hz = new TH1D("h_vtxz", ";z_{vtx} [mm];events", kNZ, kZ0, kZ1);
        h2 = new TH2D("h_ntrk_vs_fcal", ";FCal #Sigma E_{T} [TeV];N_{trk}^{HI Tight}", kNF, kF0, kF1, kNT, kT0, kT1);
        hcnt = new TH1D("h_cnt", "1 read, 2 HLT_mu4, 3 >=2 muons, 4 + event selection (data)", 4, 0.5, 4.5);
        htf = new TH1D("h_ntrk_fine", ";N_{trk}^{HI Tight};events", kNTF, kT0, kT1);
        htf50 = new TH1D("h_ntrk_fine_c050", "0-50 % (FCal >= FCal_ET_Bins_PbPb2024[49]);N_{trk}^{HI Tight};events", kNTF, kT0, kT1);
        htf80 = new TH1D("h_ntrk_fine_c080", "0-80 % (FCal >= FCal_ET_Bins_PbPb2024[79]);N_{trk}^{HI Tight};events", kNTF, kT0, kT1);
        for (TH1* h : std::vector<TH1*>{hf, ht, hz, h2, hcnt, htf, htf50, htf80}) h->Sumw2();
        if (with_tree) {
            ev = new TTree("ev", "filled MC events: group key, HIJING fingerprint, N_trk, FCal [TeV], z [mm], NTP weight, NTP w_vtxz");
            ev->Branch("key", &e_key); ev->Branch("hj", &e_hj); ev->Branch("ntrk", &e_ntrk); ev->Branch("fcal", &e_fcal);
            ev->Branch("vz", &e_vz); ev->Branch("w", &e_w); ev->Branch("w_vtxz", &e_wz);
        }
    }
};
}  // namespace evgeo

void fill_event_geometry(std::string mode, std::string input, std::string out_file, long first = 0, long last = -1)
{
    using namespace evgeo;
    const bool is_data = (mode == "data");
    if (!is_data && mode != "mc") throw std::runtime_error("mode must be data | mc");
    if (out_file.rfind("/usatlas/u/yuhanguo/usatlasdata/", 0) != 0 && out_file.rfind("/tmp/claude-", 0) != 0)   // /tmp/claude-: scratch tests only
        throw std::runtime_error("output must be under the data area: " + out_file);
    std::string ntp_record;

    // ---------------- MC: group weights from the NTP event_tree + the input list ----------------
    std::map<int, double> wgrp, wzgrp;
    std::vector<std::pair<std::string, int>> mc_files;
    std::map<int, std::set<Long64_t>> dropped;   // merge tid -> eventNumbers of dropped Pythia duplicates
    if (!is_data) {
        TFile fn(kNTP.c_str(), "READ");
        if (auto* mt = dynamic_cast<TTree*>(fn.Get("meta_tree_out")))
            if (const TObject* r = mt->GetUserInfo()->FindObject("overlay_farm_record")) ntp_record = r->GetTitle();
        TTree* et = dynamic_cast<TTree*>(fn.Get("event_tree"));
        if (!et) throw std::runtime_error("no event_tree in " + kNTP);
        Int_t k, bm, z, b; Float_t w, wz;
        et->SetBranchStatus("*", 0);
        for (const char* br : {"kin", "beam", "cfg_vtxz", "cfg_b", "weight", "w_vtxz"}) et->SetBranchStatus(br, 1);
        et->SetBranchAddress("w_vtxz", &wz);
        et->SetBranchAddress("kin", &k); et->SetBranchAddress("beam", &bm); et->SetBranchAddress("cfg_vtxz", &z);
        et->SetBranchAddress("cfg_b", &b); et->SetBranchAddress("weight", &w);
        for (Long64_t i = 0; i < et->GetEntries(); ++i) {
            et->GetEntry(i);
            const int key = Key(k, bm, z, b);
            auto it = wgrp.find(key);
            if (it == wgrp.end()) { wgrp[key] = w; wzgrp[key] = wz; }
            else if (it->second != (double)w || wzgrp[key] != (double)wz) throw std::runtime_error("event weight not constant within a config group");
        }
        if (TTree* td = dynamic_cast<TTree*>(fn.Get("dropped_pythia_duplicates"))) {
            Int_t tid; Long64_t en;
            td->SetBranchAddress("tid", &tid); td->SetBranchAddress("event_number", &en);
            for (Long64_t i = 0; i < td->GetEntries(); ++i) { td->GetEntry(i); dropped[tid].insert(en); }
        } else std::cout << "NTP has no dropped_pythia_duplicates tree (pre-2026-11-24): nothing dropped" << std::endl;
        std::ifstream in(input);
        if (!in.good()) throw std::runtime_error("cannot open list " + input);
        std::string line; long il = 0;
        while (std::getline(in, line)) {
            if (line.empty()) continue;
            const long cur = il++;
            if (cur < first || (last >= 0 && cur > last)) continue;
            std::istringstream ss(line); std::string p; int a, c, d, e;
            if (!(ss >> p >> a >> c >> d >> e)) throw std::runtime_error("bad list line: " + line);
            const int key = Key(a, c, d, e);
            if (!wgrp.count(key)) throw std::runtime_error("input group not in the NTP event_tree: " + line);
            mc_files.push_back({p, key});
        }
        std::cout << "MC: " << wgrp.size() << " weight groups, " << mc_files.size() << " files (list lines " << first << "-" << last << ")" << std::endl;
    }

    // ---------------- DATA: event-selection cuts (as PbPbExtras::InitEventSel) ----------------
    const int run_year = 2024;
    TGraph *g1 = nullptr, *g4 = nullptr, *g5lo = nullptr, *g5hi = nullptr;
    PbPbZdcTimeWindow cut2{};
    float cut3_A0 = 0.f, cut3_C0 = 0.f;
    std::map<int, std::pair<float, float>> cut3_run;
    std::unordered_set<int> bad_runs;
    std::vector<PbPbBadLBRange> bad_lbs;
    TFile* fc = nullptr;
    if (is_data) {
        const std::string cuts_path = PbPbEvSelCutsPath(run_year);
        fc = TFile::Open(cuts_path.c_str(), "READ");
        if (!fc || fc->IsZombie()) throw std::runtime_error("cannot open " + cuts_path);
        auto gg = [&](const char* key) { auto* g = dynamic_cast<TGraph*>(fc->Get(key)); if (!g) throw std::runtime_error(std::string("cuts file lacks ") + key); return g; };
        auto gp = [&](const char* key) { auto* p = dynamic_cast<TParameter<double>*>(fc->Get(key)); if (!p) throw std::runtime_error(std::string("cuts file lacks ") + key); return p->GetVal(); };
        g1 = gg(PbPbEvSelKey::kZDCFCalCut); g4 = gg(PbPbEvSelKey::kNTrkFracCutLo);
        g5lo = gg(PbPbEvSelKey::kNTrkFCalCutLo); g5hi = gg(PbPbEvSelKey::kNTrkFCalCutHi);
        cut2 = PbPbReadZdcTimeWindow(fc, run_year);
        cut3_A0 = (float)gp(PbPbEvSelKey::kPreampACutADC); cut3_C0 = (float)gp(PbPbEvSelKey::kPreampCCutADC);
        if (TTree* t = dynamic_cast<TTree*>(fc->Get(PbPbEvSelKey::kPreampPerRunTree))) {
            Int_t r = 0; Double_t a = 0., c = 0.;
            t->SetBranchAddress("run_number", &r); t->SetBranchAddress("cut_A_ADC", &a); t->SetBranchAddress("cut_C_ADC", &c);
            for (Long64_t i = 0; i < t->GetEntries(); ++i) { t->GetEntry(i); cut3_run[r] = {(float)a, (float)c}; }
        }
        bad_runs = PbPbBadRuns(run_year);
        bad_lbs  = PbPbBadLBRanges(run_year);
        std::cout << "data cuts " << cuts_path << ": per-run preamp cuts " << cut3_run.size() << ", bad runs " << bad_runs.size()
                  << ", bad LB ranges " << bad_lbs.size() << std::endl;
    }

    // ---------------- chain ----------------
    TChain ch("HeavyIonD3PD");
    std::vector<int> file_key;
    if (is_data) {
        const std::string base = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/pbpb_2024/";
        std::string path = base + "data_pbpb24_part" + input + ".root";
        char buf[4096]; const ssize_t len = readlink(path.c_str(), buf, sizeof(buf) - 1);
        if (len > 0) { buf[len] = '\0'; std::string tg(buf); if (tg.rfind("/pnfs/", 0) == 0) path = "root://dcgftp.usatlas.bnl.gov:1096/" + tg; }
        if (ch.Add(path.c_str()) != 1) throw std::runtime_error("cannot add " + path);
    } else {
        // entries read once per file WITH RETRIES (transient BNL xrootd "[3012] Internal timeout", 2026-12-16) and handed to the chain
        // (4 xrootd attempts, then the /pnfs NFS path of the same file, as PythiaAlgCoreT OpenRootFileWithRetry)
        for (const auto& [p0, key] : mc_files) {
            Long64_t n = -1; std::string p = p0;
            const size_t pn = p0.find("//pnfs/");
            for (int a = 0; a < 6 && n < 0; ++a) {
                if (a >= 4 && pn != std::string::npos) p = p0.substr(pn + 1);
                std::unique_ptr<TFile> f(TFile::Open(p.c_str(), "READ"));
                TTree* t = (f && !f->IsZombie()) ? dynamic_cast<TTree*>(f->Get("HeavyIonD3PD")) : nullptr;
                if (t) n = t->GetEntries(); else { std::cout << "open retry " << a + 1 << ": " << p << std::endl; gSystem->Sleep(15000 * (a % 4 + 1)); }
            }
            if (n <= 0) throw std::runtime_error("cannot open (after retries) or 0 entries: " + p0);
            if (p != p0) std::cout << "xrootd door refused, reading over NFS: " << p << std::endl;
            if (ch.Add(p.c_str(), n) != 1) throw std::runtime_error("cannot add " + p);
            file_key.push_back(key);
        }
    }
    ch.SetBranchStatus("*", 0);
    UInt_t run = 0, lbn = 0; Bool_t b_HLT = false;
    Float_t FCal_Et_P = 0.f, FCal_Et_N = 0.f, zdc_E[2] = {}, zdc_t[2] = {}, preamp[2][4] = {};
    std::vector<int>* trk_numqual = nullptr; std::vector<float>* muon_pt = nullptr; std::vector<float>* vtx_z = nullptr;
    std::vector<float>* truth_pt = nullptr; std::vector<int>* truth_barcode = nullptr;
    std::vector<const char*> brs = {"b_HLT_mu4_L1MU3V", "FCal_Et_P", "FCal_Et_N", "trk_numqual", "muon_pt", "vtx_z"};
    if (!is_data) for (const char* b : {"eventNumber", "truth_pt", "truth_barcode"}) brs.push_back(b);
    if (is_data) for (const char* b : {"RunNumber", "lbn", "zdc_ZdcEnergy", "zdc_ZdcTime", "zdc_ZdcModulePreSampleAmp"}) brs.push_back(b);
    for (const char* b : brs) ch.SetBranchStatus(b, 1);
    ch.SetBranchAddress("b_HLT_mu4_L1MU3V", &b_HLT);
    ch.SetBranchAddress("FCal_Et_P", &FCal_Et_P); ch.SetBranchAddress("FCal_Et_N", &FCal_Et_N);
    ch.SetBranchAddress("trk_numqual", &trk_numqual); ch.SetBranchAddress("muon_pt", &muon_pt);
    ch.SetBranchAddress("vtx_z", &vtx_z);
    if (!is_data) { ch.SetBranchAddress("truth_pt", &truth_pt); ch.SetBranchAddress("truth_barcode", &truth_barcode); }
    const float e50 = FCalEdges2024::Get().at(49);   // lower FCal edge of the 50 % class -> 0-50 % = FCal >= e50
    const float e80 = FCalEdges2024::Get().at(79);   // lower FCal edge of the 80 % class -> 0-80 % = FCal >= e80
    if (is_data) {
        ch.SetBranchAddress("RunNumber", &run); ch.SetBranchAddress("lbn", &lbn);
        ch.SetBranchAddress("zdc_ZdcEnergy", zdc_E); ch.SetBranchAddress("zdc_ZdcTime", zdc_t);
        ch.SetBranchAddress("zdc_ZdcModulePreSampleAmp", preamp);
    }

    // an unreadable input (e.g. expired grid proxy on an LGD file) gives a 0-entry chain: fatal, never an empty output (2026-12-07)
    if (ch.GetEntries() <= 0) throw std::runtime_error("input chain has 0 entries (unreadable input? grid proxy?)");
    for (int t = 0; t < ch.GetNtrees(); ++t)   // one unreadable file in a multi-file (MC) chain would otherwise be dropped silently
        if (ch.GetTreeOffset()[t + 1] - ch.GetTreeOffset()[t] <= 0) throw std::runtime_error(Form("input file %d of the chain has 0 entries (unreadable?)", t));
    Out o(out_file, !is_data);
    Long64_t i0 = 0, i1 = ch.GetEntries();
    if (is_data) { i0 = first; if (last >= 0) i1 = std::min<Long64_t>(i1, last + 1); }
    std::cout << "entries " << ch.GetEntries() << ", reading [" << i0 << ", " << i1 << ")" << std::endl;
    long n_notrk = 0;
    for (Long64_t i = i0; i < i1; ++i) {
        Long64_t le = ch.LoadTree(i);
        for (int a = 1; a < 6 && le < 0; ++a) { std::cout << "LoadTree retry " << a << " at " << i << std::endl; gSystem->Sleep(15000 * a); le = ch.LoadTree(i); }
        if (le < 0) throw std::runtime_error("LoadTree failed");
        if (ch.GetEntry(i) <= 0) throw std::runtime_error(Form("GetEntry failed at %lld", i));
        double w = 1.;
        if (!is_data) {
            w = wgrp.at(file_key.at(ch.GetTreeNumber()));
            const std::string& p = mc_files.at(ch.GetTreeNumber()).first;
            auto it = dropped.find(std::stoi(p.substr(p.rfind(".tid") + 4)));
            if (it != dropped.end() && it->second.count((Long64_t)ch.GetLeaf("eventNumber")->GetValue())) continue;
        }
        o.hcnt->Fill(1, w);
        if (!b_HLT) continue;
        o.hcnt->Fill(2, w);
        if (!muon_pt || muon_pt->size() < 2) continue;
        o.hcnt->Fill(3, w);
        const float fcal = (FCal_Et_P + FCal_Et_N) * 1e-6f;
        const bool has_trk = trk_numqual && (int)trk_numqual->size() >= 4;
        if (is_data) {
            // ---- PbPbExtras::PassEventSel, line by line ----
            if (PbPbIsBadRunLB(bad_runs, bad_lbs, (int)run, lbn)) continue;
            const float zdc_tot = (zdc_E[0] + zdc_E[1]) / 1000.f;
            if (zdc_tot > (float)PbPbEvSelEvalCut(g1, fcal)) continue;                       // cut 1
            if (!PbPbPassZdcTime(cut2, zdc_t[1], zdc_t[0])) continue;                         // cut 2 ([1]=A, [0]=C)
            float pA = 0.f, pC = 0.f;
            for (int k = 0; k < 4; ++k) { pA += preamp[1][k]; pC += preamp[0][k]; }
            float c3A = cut3_A0, c3C = cut3_C0;
            if (!cut3_run.empty()) if (auto it = cut3_run.find((int)run); it != cut3_run.end()) { c3A = it->second.first; c3C = it->second.second; }
            if (pA >= c3A && pC >= c3C) continue;                                              // cut 3
            if (!has_trk) continue;                                                            // cut 4 guard
            const int ntot = (*trk_numqual)[0], ntt = (*trk_numqual)[3];
            if (ntot > 0 && (double)ntt / ntot < PbPbEvSelEvalCut(g4, ntot)) continue;         // cut 4
            if ((double)ntt < PbPbEvSelEvalCut(g5lo, fcal)) continue;                          // cut 5
            if ((double)ntt > PbPbEvSelEvalCut(g5hi, fcal)) continue;
            o.hcnt->Fill(4, w);
        } else if (!has_trk) { ++n_notrk; continue; }
        const int ntrk = (*trk_numqual)[3];
        if (!vtx_z || vtx_z->empty()) throw std::runtime_error(Form("no vertex in selected event %lld", i));
        o.hz->Fill(vtx_z->at(0), w);
        o.hf->Fill(fcal, w); o.ht->Fill(ntrk, w); o.h2->Fill(fcal, ntrk, w);
        o.htf->Fill(ntrk, w);
        if (fcal >= e50) o.htf50->Fill(ntrk, w);
        if (fcal >= e80) o.htf80->Fill(ntrk, w);
        if (!is_data) {
            // HIJING block = first truth entry whose barcode resets to 1 after the Pythia block
            const int n = (int)truth_barcode->size();
            int d = -1;
            for (int j = 1; j < n; ++j) if ((*truth_barcode)[j] == 1 && (*truth_barcode)[j - 1] >= 1) { d = j; break; }
            if (d < 0 || (int)truth_pt->size() != n) throw std::runtime_error(Form("no HIJING truth block in MC event %lld", i));
            size_t h = 0;
            for (int j = d; j < std::min(n, d + 60); ++j) h = h * 1000003ULL ^ std::hash<float>()((*truth_pt)[j]);
            const int key = file_key.at(ch.GetTreeNumber());
            o.e_key = key; o.e_hj = (ULong64_t)h; o.e_ntrk = ntrk; o.e_fcal = fcal; o.e_vz = vtx_z->at(0); o.e_w = w; o.e_wz = wzgrp.at(key);
            o.ev->Fill();
        }
        if ((i - i0) % 5000000 == 0 && i > i0) std::cout << "  " << i - i0 << " / " << i1 - i0 << std::endl;
    }
    if (n_notrk) throw std::runtime_error(Form("%ld MC events without trk_numqual", n_notrk));
    if (!is_data) { o.f.cd(); TNamed("ntp_farm_record", ntp_record.empty() ? "merging-record.txt (live, no stamp)" : ntp_record.c_str()).Write(); }
    std::cout << "counts (raw-weighted): read " << o.hcnt->GetBinContent(1) << " HLT " << o.hcnt->GetBinContent(2)
              << " >=2mu " << o.hcnt->GetBinContent(3) << " filled " << o.hf->GetEntries() << std::endl;
    o.f.Write();
    std::cout << "written " << out_file << std::endl;
}
