// EVENT-level MC weights of the Pythia8 + HIJING overlay FULL production that match the Pb+Pb 2024 data in
// (1) primary-vertex z and (2) N_trk^{HI Tight} (domain c050 = occupancy 0-50 %, or full = MC all / data FCal 0-80 %, D18).
// Tracking doc: docs/tracking/hijing_overlay_pbpb24_full_sample_ntp_qa.md, Design Decisions D7-D13 (2026-11-25/27).
// Inputs: fill_event_geometry.cxx outputs (event-level selection there: HLT_mu4, >= 2 raw reco muons, data event selection)
// and the production NTP cfgset_counts (per-config event counts). Standalone by user decision (D11); NOT the NTP.
//
// (1) VERTEX z (D7). The MC vertex sits at 5 exact points (100 % of the weight within 0.2 mm), so a weight can only set
//     the 5 fractions. Target F_i = int p_data(z) phi_i(z) dz, phi_i = piecewise-linear "hat" on the 5 points (flat beyond
//     the outer points) = the quadrature rule exact for any z-dependence linear between the points.
//     *** DYNAMIC: N_{g,i} are the per-z event counts of the CURRENT farm (NTP cfgset_counts). They change whenever newly
//     *** skimmed / uploaded datasets are added -> w_z MUST be re-derived (rerun this macro on the new NTP) at every NTP
//     *** rerun on a new farm record. F only changes if the data selection changes.
//     D7b (USER 2026-11-26): F is measured on SELECTED data while w_z acts on PRODUCED events: the constraint is on the
//     SELECTED MC z fractions (eps = MC selection efficiency of the fill selection per (slice, beam, z, b)).
//     D7c (USER 2026-11-26): w_z(beam, z) per (slice, b) by RAKING (iterative proportional fitting) of the beam x z table:
//     every beam keeps its total produced weight (isospin, sigma, w_b unchanged) and the selected z fractions equal F;
//     (beam, z) cells missing in an incomplete production are compensated by the other beams at that z.
//     Event weight with the new w_z: w * w_z(new) / w_vtxz(NTP). Sum_i w_z N_{g,i} = N_g -> group normalization unchanged.
// (2) N_trk^{HI Tight} (D8, D9, D13). D13 (USER 2026-11-26): OCCUPANCY-MATCHED MC CENTRALITY. HIJING's FCal-vs-N_trk relation
//     differs from data (MC has 6-15 % fewer HI-Tight tracks at fixed FCal), so MC centrality is NOT taken from its FCal but from
//     its N_trk^{HI Tight} through the DATA quantile map: N_c such that the data fraction with N_trk >= N_c equals the data fraction
//     with FCal >= FCal_ET_Bins_PbPb2024[c] (same selected data sample), for every percentile edge c. MC class = first c with
//     N_trk >= N_c. Data keep their FCal centrality.
//     Domain = occupancy centrality 0-50 % (N_trk >= N_49, for data AND MC, so both conditional densities live on the same N_trk
//     range); w = 1 outside (the 50-80 % bin is not corrected; TO DO -> 0-80 % with the b > 12 fm set).
//     w(N) = p_data(N) / p_MC(N), conditional densities in that domain, MC weighted with the NEW w_z. The MC occupancy-class
//     populations then equal the data FCal-class populations up to the finite distinct-HIJING statistics (raw MC N_trk is lumpy
//     at the ~500-events-per-class level, the weight is smooth): <= 1.5 % relative on the frozen 11-25 record.
//     D14 (USER 2026-12-02): p_MC = weighted Gaussian KDE of the SUMMED raw MC histogram (b components 0-5 / 5-9 / 9-12 fm added
//     BEFORE smoothing, so the transition regions between b components are smoothed as one distribution), with the local
//     (balloon) kernel h(N) = sum_b s_b(N) h_b; h_b = 0.9 min(sigma_b, IQR_b / 1.34) n_b^{-1/5}, n_b = number of DISTINCT HIJING
//     events of component b (fingerprint hj per vertex-z config; only ~500 per (z, b) exist), NOT overlaid events; s_b(N) = share
//     of component b from per-b pilot KDEs with fixed h_b. The data are smoothed with the IDENTICAL h(N) so the smoothing bias
//     cancels to first order. (D8, until 2026-12-02: p_MC = sum of the per-b fixed-h_b KDEs.)
//     A reused HIJING event enters once per overlaid event (user rule 2026-11-24).
//     Normalization: a constant c makes sum w_ntrk * w over the MC 0-50 % events equal sum w (0-50 % MC yield unchanged).
//     Uncertainty: Poisson bootstrap over distinct HIJING events (nominal bandwidths); systematic: bandwidths x0.5, x2.
//     Stored as TGraph on the integer N_trk grid; evaluate with TGraph::Eval (linear, continuous), never nearest-bin.
//     D18 (USER 2026-12-07): domain "full" -- the 0-50 % truncation can bias the matching (b 9-12 fm already populates the peripheral
//     N_trk range), so the weight is derived over the FULL range: MC with NO centrality cut (every selected MC event, all b), data in
//     FCal centrality 0-80 % (h_ntrk_fine_c080; the 80-100 % region holds the UPC background, not simulated). Same D14 KDE (h_b now
//     from the full per-b distributions), same D7c w_z; c over ALL MC events; the weight applies to every MC event (no w = 1 region).
//     Object names carry the domain (w_ntrk_hitight_<domain>, ...); TNamed ntrk_weight_domain. Derive-only (not yet in the helper).
//
// Usage (setup.sh first): root -l -b -q 'derive_event_geometry_weights.cxx+("frozen20261125", 100)'   (-> tag frozen20261125_sumkde)
//                         root -l -b -q 'derive_event_geometry_weights.cxx+("frozen20261125", 100, "", "", "full")'   (-> frozen20261125_sumkde_full)
#include <algorithm>
#include <cstdio>
#include <cmath>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_map>
#include <vector>

#include "TFile.h"
#include "TGraph.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TLeaf.h"
#include "TNamed.h"
#include "TParameter.h"
#include "TRandom3.h"
#include "TROOT.h"
#include "TSystem.h"
#include "TTree.h"
#include "TVectorD.h"

#include "../../MuonObjectsParamsAndHelpers/FullSimSampleType.h"
#include "../../MuonObjectsParamsAndHelpers/MuonPairPbPb.h"
#include "../../MuonObjectsParamsAndHelpers/ParamsSet.h"

namespace evw {
const std::string kHistBase = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/hijing_overlay_full_sample_qa/event_geometry/hists/";
const std::string kOutDir = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/hijing_overlay_event_geometry_weights/";
const std::string kNTP = "/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_hijing_overlay_full_sample/"
                         "muon_pairs_pythia_fullsim_hijing_overlay_pbpb24_no_data_resonance_cuts_cfgset_b0to12p.root";
const int kNB = 4;          // b components of set b0to12p (0-5, 5-9, 9-12, > 12 fm; 2026-12-16, was 3 for b0to12)
const int kNG = 4000;       // N_trk grid 0 .. 3999 (= the 1-track histogram bins of fill_event_geometry.cxx)
struct FCalEdges2024 : PairPbPbExtras<MuonPairPbPb> { static const std::vector<float>& Get() { return FCal_ET_Bins_PbPb2024; } };

// weighted Gaussian KDE of an integer-valued histogram h (index = N_trk) with a per-grid-point bandwidth bw[x]
std::vector<double> Kde(const std::vector<double>& h, const std::vector<double>& bw)
{
    std::vector<double> out(kNG, 0.);
    for (int x = 0; x < kNG; ++x) {
        const double s = bw[x];
        if (!(s > 0.)) continue;
        const int lo = std::max(0, (int)std::floor(x - 5. * s)), hi = std::min(kNG - 1, (int)std::ceil(x + 5. * s));
        double a = 0.;
        for (int n = lo; n <= hi; ++n) if (h[n] != 0.) { const double u = (x - n) / s; a += h[n] * std::exp(-0.5 * u * u); }
        out[x] = a / (std::sqrt(2. * M_PI) * s);
    }
    return out;
}

double Sum(const std::vector<double>& v) { double s = 0.; for (double x : v) s += x; return s; }

// weighted quantile of an integer-valued histogram
double Quantile(const std::vector<double>& h, double q)
{
    const double t = q * Sum(h); double c = 0.;
    for (int n = 0; n < kNG; ++n) { c += h[n]; if (c >= t) return n; }
    return kNG - 1;
}

struct KdeResult { std::vector<double> w, pmc, pdata; };

// w(N) on the grid; mc_b = per-b weighted N_trk histograms (0-50 %), data = data histogram (0-50 %), h_b = bandwidths
// D14 (USER 2026-12-02): the MC density is the KDE of the SUMMED raw MC histogram (sum over b first, then smooth), with the local
// kernel h(N) = sum_b s_b(N) h_b; s_b(N) = share of component b from per-b PILOT KDEs (fixed h_b; used only for s_b and for display,
// internal only). The data are smoothed with the identical h(N). D14 is the procedure for APPLICATION (USER 2026-12-02); the D8
// smooth-then-sum variant was removed from the code (weights tag frozen20261125 kept as a reference file).
// nlo = domain threshold (occupancy 0-50 %; 0 for the full domain): both densities are conditional on N >= nlo and are set to 0 below it (there the
// balloon kernel is dominated by the widest pilot tail and would leak the domain-edge peak downwards; w is never evaluated there)
KdeResult Weight(const std::vector<std::vector<double>>& mc_b, const std::vector<double>& data, const std::vector<double>& h_b, int nlo)
{
    KdeResult r; std::vector<std::vector<double>> pb(kNB);
    std::vector<double> pilot(kNG, 0.), hsum(kNG, 0.);
    for (int b = 0; b < kNB; ++b) {
        pb[b] = Kde(mc_b[b], std::vector<double>(kNG, h_b[b]));
        for (int x = 0; x < kNG; ++x) { pilot[x] += pb[b][x]; hsum[x] += mc_b[b][x]; }
    }
    std::vector<double> bw(kNG, 0.);
    for (int x = 0; x < kNG; ++x) {
        if (pilot[x] <= 0.) { bw[x] = h_b[0]; continue; }   // outside the MC support the weight is never evaluated
        for (int b = 0; b < kNB; ++b) bw[x] += pb[b][x] / pilot[x] * h_b[b];
    }
    r.pmc = Kde(hsum, bw);
    r.pdata = Kde(data, bw);
    for (int x = 0; x < kNG; ++x) if (x < nlo || pilot[x] <= 0.) { r.pmc[x] = 0.; r.pdata[x] = 0.; }
    const double nm = Sum(r.pmc), nd = Sum(r.pdata);
    r.w.assign(kNG, 0.);
    for (int x = 0; x < kNG; ++x) r.w[x] = r.pmc[x] > 0. ? (r.pdata[x] / nd) / (r.pmc[x] / nm) : 0.;
    return r;
}
}  // namespace evw

// hist_dir: sub-directory of kHistBase (or an absolute path, for tests); out_file: default kOutDir/event_geometry_weights_<hist_dir>.root
// out_tag: weights-file tag; default = hist_dir + "_sumkde" (method-suffixed, D14) so a D14 run can never overwrite the D8 reference
// outputs of tag <hist_dir> (event_geometry_weights_frozen20261125.root = per-b KDE sum, kept for the before/after comparison)
// domain: "c050" (D9/D13: occupancy 0-50 % for data AND MC, w = 1 outside) | "full" (D18: MC all events, data FCal 0-80 %)
void derive_event_geometry_weights(std::string hist_dir = "frozen20261125", int n_boot = 100, std::string out_file = "", std::string out_tag = "",
                                   std::string domain = "c050")
{
    using namespace evw;
    if (domain != "c050" && domain != "full") throw std::runtime_error("domain must be c050 | full");
    const bool full = domain == "full";
    const std::string D = domain;   // object-name token
    const std::string dlab = full ? "MC all, data FCal 0-80 %" : "occupancy 0-50 %";
    if (out_tag.empty() && hist_dir.rfind("/", 0) != 0) out_tag = hist_dir + "_sumkde" + (full ? "_full" : "");
    const std::string hdir = hist_dir.rfind("/", 0) == 0 ? hist_dir + "/" : kHistBase + hist_dir + "/";
    const std::string out = out_file.empty() ? kOutDir + "event_geometry_weights_" + (!out_tag.empty() ? out_tag : hist_dir.rfind("/", 0) == 0 ? std::string("test") : hist_dir) + ".root" : out_file;
    if (out.rfind("/usatlas/u/yuhanguo/usatlasdata/", 0) != 0 && out.rfind("/tmp/claude-", 0) != 0)   // /tmp/claude-: session scratch tests only
        throw std::runtime_error("output must be under the data area: " + out);
    gSystem->mkdir(kOutDir.c_str(), true);
    const std::vector<double>& zpt = OverlayPbPb24VtxZmm();
    const int nz = (int)zpt.size();
    const float e50 = FCalEdges2024::Get().at(49);
    const float e80 = FCalEdges2024::Get().at(79);

    // ---------------- data ----------------
    TFile fd((hdir + "data_pbpb24.root").c_str(), "READ");
    auto* hz = dynamic_cast<TH1D*>(fd.Get("h_vtxz"));
    auto* hn = dynamic_cast<TH1D*>(fd.Get("h_ntrk_fine_c050"));
    if (!hz || !hn) throw std::runtime_error("data hists missing (need h_vtxz, h_ntrk_fine_c050)");
    if (hn->GetNbinsX() != kNG || hn->GetXaxis()->GetXmin() != 0. || hn->GetXaxis()->GetXmax() != kNG)
        throw std::runtime_error("h_ntrk_fine_c050 is not the 1-track 0-4000 axis");
    if (hn->GetBinContent(kNG + 1) > 0.) throw std::runtime_error("data N_trk overflow");
    auto* hall = dynamic_cast<TH1D*>(fd.Get("h_ntrk_fine"));
    auto* hfc = dynamic_cast<TH1D*>(fd.Get("h_fcal"));
    if (!hall || !hfc || hall->GetNbinsX() != kNG) throw std::runtime_error("data hists missing (need h_ntrk_fine, h_fcal)");
    auto* hn80 = dynamic_cast<TH1D*>(fd.Get("h_ntrk_fine_c080"));
    if (full && (!hn80 || hn80->GetNbinsX() != kNG || hn80->GetXaxis()->GetXmin() != 0. || hn80->GetXaxis()->GetXmax() != kNG))
        throw std::runtime_error("full domain needs data h_ntrk_fine_c080 on the 1-track 0-4000 axis (refill with fill_event_geometry.cxx >= 2026-12-07)");
    if (full && hn80->GetBinContent(kNG + 1) > 0.) throw std::runtime_error("data N_trk overflow (c080)");

    // D13: occupancy-matched centrality map from the data (FCal percentile edge -> N_trk edge, quantile matching)
    const std::vector<float>& fedges = FCalEdges2024::Get();
    std::vector<double> occN(fedges.size());
    {
        const double totF = hfc->Integral(0, hfc->GetNbinsX() + 1), totN = hall->Integral(0, hall->GetNbinsX() + 1);
        if (std::fabs(totF - totN) > 1e-9 * totF) throw std::runtime_error("data h_fcal and h_ntrk_fine have different event counts");
        auto FracFCalAbove = [&](double E) {   // fraction with FCal >= E, linear within the 0.02 TeV bin
            const int b = hfc->FindBin(E);
            const double part = hfc->GetBinContent(b) * (hfc->GetXaxis()->GetBinUpEdge(b) - E) / hfc->GetBinWidth(b);
            return (part + hfc->Integral(b + 1, hfc->GetNbinsX() + 1)) / totF;
        };
        std::vector<double> S(kNG + 2, 0.);   // S[n] = fraction with N_trk >= n (bin n+1 holds N_trk = n)
        for (int n = kNG; n >= 0; --n) S[n] = S[n + 1] + hall->GetBinContent(n + 1) / totN;
        for (size_t c = 0; c < fedges.size(); ++c) {
            const double fr = FracFCalAbove(fedges[c]);
            int n = 0; while (n < kNG && S[n + 1] >= fr) ++n;        // S[n] >= fr > S[n+1]
            const double hb = hall->GetBinContent(n + 1) / totN;
            occN[c] = hb > 0. ? n + 1. - (fr - S[n + 1]) / hb : n;  // uniform within the 1-track bin
        }
        for (size_t c = 1; c < occN.size(); ++c) if (occN[c] > occN[c - 1]) throw std::runtime_error("occupancy edges not monotonic");
    }
    const double n50 = occN.at(49);
    const int nthr_c050 = (int)std::ceil(n50);   // occupancy 0-50 %: N_trk >= nthr_c050
    const int nthr = full ? 0 : nthr_c050;        // weight domain on the MC: full = every MC event
    printf("occupancy-matched edges N_trk (data quantile map): 5%% %.1f 10%% %.1f 20%% %.1f 30%% %.1f 50%% %.1f 80%% %.1f\n",
           occN.at(4), occN.at(9), occN.at(19), occN.at(29), occN.at(49), occN.at(std::min<size_t>(79, occN.size() - 1)));

    // (1) hat fractions F_i from the measured data z distribution
    std::vector<double> F(nz, 0.);
    const double ztot = hz->Integral(1, hz->GetNbinsX());
    for (int i = 1; i <= hz->GetNbinsX(); ++i) {
        const double c = hz->GetBinCenter(i), p = hz->GetBinContent(i) / ztot;
        if (c <= zpt.front()) { F.front() += p; continue; }
        if (c >= zpt.back()) { F.back() += p; continue; }
        int j = 0; while (c > zpt[j + 1]) ++j;
        const double t = (c - zpt[j]) / (zpt[j + 1] - zpt[j]);
        F[j] += p * (1. - t); F[j + 1] += p * t;
    }
    printf("vertex-z hat fractions F:"); for (double f : F) printf(" %.4f", f); printf("\n");

    // ---------------- NTP per-config counts -> dynamic w_z(new) ----------------
    TFile fn(kNTP.c_str(), "READ");
    auto* tc = dynamic_cast<TTree*>(fn.Get("cfgset_counts"));
    if (!tc) throw std::runtime_error("no cfgset_counts in " + kNTP);
    auto* ui = dynamic_cast<TTree*>(fn.Get("meta_tree_out"));
    const TObject* rec = ui ? ui->GetUserInfo()->FindObject("overlay_farm_record") : nullptr;
    const std::string record = rec ? rec->GetTitle() : "merging-record.txt (live, no stamp)";
    Int_t ck, cbm, cz, cb; Long64_t cn = 0; double cwz = 0.;
    tc->SetBranchAddress("kin", &ck); tc->SetBranchAddress("beam", &cbm); tc->SetBranchAddress("cfg_vtxz", &cz);
    tc->SetBranchAddress("cfg_b", &cb);
    // n_events / w_vtxz: read through the leaves (no dependence on the stored integer / float type)
    std::map<std::tuple<int, int, int>, std::vector<long long>> Nz;      // (kin, beam, b) -> N per z
    std::map<int, double> wz_ntp;                                         // key -> NTP w_vtxz
    auto Key = [](int k, int bm, int z, int b) { return ((k * 4 + bm) * 5 + z) * kNB + b; };   // = fill_event_geometry.cxx Key (base 4)
    for (Long64_t i = 0; i < tc->GetEntries(); ++i) {
        tc->GetEntry(i);
        cn = (Long64_t)tc->GetLeaf("n_events")->GetValue(); cwz = tc->GetLeaf("w_vtxz")->GetValue();
        if (cb < 0 || cb >= kNB) throw std::runtime_error("cfgset_counts b index outside set b0to12p");
        auto& v = Nz[{ck, cbm, cb}]; if (v.empty()) v.assign(nz, 0);
        v.at(cz) += cn;
        wz_ntp[Key(ck, cbm, cz, cb)] = cwz;
    }
    // ---------------- MC events ----------------
    TFile fm((hdir + "mc_overlay_full.root").c_str(), "READ");
    auto* ev = dynamic_cast<TTree*>(fm.Get("ev"));
    if (!ev) throw std::runtime_error("no MC event tree `ev`");
    // the MC events must come from the SAME NTP whose cfgset_counts give N_{g,i} (fill stamps the NTP's farm record)
    if (auto* st = dynamic_cast<TNamed*>(fm.Get("ntp_farm_record"))) {
        if (record != st->GetTitle()) throw std::runtime_error(std::string("MC fill farm record ") + st->GetTitle() + " != NTP " + record);
    } else printf("WARNING: MC fill has no ntp_farm_record stamp (filled before 2026-11-26); relying on the per-group w_vtxz check\n");
    Int_t key, ntrk; ULong64_t hj; Float_t fcal, vz; Double_t w, wz;
    ev->SetBranchAddress("key", &key); ev->SetBranchAddress("hj", &hj); ev->SetBranchAddress("ntrk", &ntrk);
    ev->SetBranchAddress("fcal", &fcal); ev->SetBranchAddress("vz", &vz); ev->SetBranchAddress("w", &w); ev->SetBranchAddress("w_vtxz", &wz);
    struct E { int key, ib, iz, ntrk; int hid; float fcal, vz; double w0, wzf; };
    std::map<int, long long> n_sel;                       // selected (filled) MC events per (kin, beam, z, b)
    std::vector<E> evs; evs.reserve(ev->GetEntries());
    std::unordered_map<unsigned long long, int> hid_of;   // (z, b, hj) -> distinct HIJING index
    std::vector<int> hid_b;                               // component of each distinct HIJING event
    for (Long64_t i = 0; i < ev->GetEntries(); ++i) {
        ev->GetEntry(i);
        const int ib = key % kNB, iz = (key / kNB) % 5;
        auto it = wz_ntp.find(key);
        if (it == wz_ntp.end() || std::fabs(it->second - wz) > 1e-6 * it->second) throw std::runtime_error("event w_vtxz != NTP cfgset_counts");
        const unsigned long long hk = hj * (5ULL * kNB) + (unsigned long long)(iz * kNB + ib);
        auto [hit, ins] = hid_of.emplace(hk, (int)hid_b.size());
        if (ins) hid_b.push_back(ib);
        if (ntrk < 0 || ntrk >= kNG) throw std::runtime_error("MC N_trk outside the grid");
        evs.push_back({key, ib, iz, ntrk, hit->second, fcal, vz, w, 1. / wz});   // wzf completed below: w_z(new) / w_vtxz(NTP)
        ++n_sel[key];
    }
    printf("MC events %zu, distinct HIJING events %zu\n", evs.size(), hid_b.size());
    std::map<int, double> wz_new;
    gROOT->cd();   // in-memory tree (the current directory would be the read-only NTP file)
    TTree tg("w_vtxz_groups", "per (kin, beam, cfg_vtxz, cfg_b): NTP events, selected events, MC selection eff, NTP w_vtxz, new w_vtxz -- DYNAMIC, re-derive on every new farm record");
    Int_t gk, gbm, gz, gb; Long64_t gn, gns; Double_t gw0, gw1, geff;
    tg.Branch("kin", &gk); tg.Branch("beam", &gbm); tg.Branch("cfg_vtxz", &gz); tg.Branch("cfg_b", &gb);
    tg.Branch("n_events", &gn); tg.Branch("n_selected", &gns); tg.Branch("eff_sel", &geff); tg.Branch("w_vtxz_ntp", &gw0); tg.Branch("w_vtxz_new", &gw1);
    // base event weight per (kin, beam, z, b) WITHOUT the vertex-z factor: NTP weight / w_vtxz(NTP) = sigma*eps r_iso w_b / N
    std::map<int, double> base;
    for (const E& e : evs) { const double bw = e.w0 * e.wzf; auto it = base.find(e.key);
        if (it == base.end()) base[e.key] = bw; else if (std::fabs(it->second - bw) > 1e-9 * bw) throw std::runtime_error("base weight not constant in a group"); }
    // D7  : target F_i = hat fractions of the selected data.
    // D7b : F applies to SELECTED events (eps = selected / produced MC events of the fill selection per (kin, beam, z, b)).
    // D7c (USER 2026-11-26): RAKING per (slice, b) over the (beam x z) table, so missing (beam, z) cells of an incomplete
    //       production are filled by the other beams at that z. Iterative proportional fitting of the weight mass
    //       X(beam, z) = base(beam) w_z(beam, z) N(beam, z) [produced], start w_z = 1, alternating
    //         rows   : sum_z X(beam, z)               = base(beam) N(beam)   -> each beam (isospin, sigma, w_b) keeps its total
    //         columns: sum_beam X(beam, z) eps(beam, z) = F_z * (current selected total)   -> selected z fractions = F
    //       F renormalized over the z present in the (slice, b) union. Isospin composition AT a given z shifts where a cell is missing.
    //       Converged to max relative deviation < 1e-10 (throws otherwise).
    int n_incomplete = 0, n_ipf_tables = 0, max_iter_used = 0;
    std::map<std::pair<int, int>, std::vector<int>> beams_of;                // (kin, b) -> beams
    for (const auto& [g, v] : Nz) beams_of[{std::get<0>(g), std::get<2>(g)}].push_back(std::get<1>(g));
    for (const auto& [kb, beams] : beams_of) {
        const int kin = kb.first, ib = kb.second, nb = (int)beams.size();
        std::vector<std::vector<double>> N(nb, std::vector<double>(nz, 0.)), eps = N, X = N;
        std::vector<double> rowT(nb, 0.), bas(nb, 0.);
        std::vector<bool> zpres(nz, false);
        for (int r = 0; r < nb; ++r) {
            const auto& v = Nz.at({kin, beams[r], ib});
            int npres = 0;
            for (int i = 0; i < nz; ++i) {
                if (v[i] <= 0) continue;
                const int key = Key(kin, beams[r], i, ib);
                const long long ns = n_sel.count(key) ? n_sel.at(key) : 0;
                if (ns <= 0) throw std::runtime_error(Form("group key %d: produced events but none selected", key));
                bas[r] = base.at(key); N[r][i] = (double)v[i]; eps[r][i] = (double)ns / (double)v[i];
                X[r][i] = bas[r] * N[r][i]; rowT[r] += X[r][i]; zpres[i] = true; ++npres;
            }
            if (npres < nz) ++n_incomplete;
        }
        double Fs = 0.; for (int i = 0; i < nz; ++i) if (zpres[i]) Fs += F[i];
        bool conv = false; int it = 0;
        for (; it < 10000 && !conv; ++it) {
            double S = 0.; for (int r = 0; r < nb; ++r) for (int i = 0; i < nz; ++i) S += X[r][i] * eps[r][i];
            for (int i = 0; i < nz; ++i) {
                if (!zpres[i]) continue;
                double c = 0.; for (int r = 0; r < nb; ++r) c += X[r][i] * eps[r][i];
                const double f = (F[i] / Fs) * S / c; for (int r = 0; r < nb; ++r) X[r][i] *= f;
            }
            for (int r = 0; r < nb; ++r) { double s = 0.; for (int i = 0; i < nz; ++i) s += X[r][i]; for (int i = 0; i < nz; ++i) X[r][i] *= rowT[r] / s; }
            // convergence: rows exact after the row step; check the column (selected-fraction) constraint
            double S2 = 0., dev = 0.; for (int r = 0; r < nb; ++r) for (int i = 0; i < nz; ++i) S2 += X[r][i] * eps[r][i];
            for (int i = 0; i < nz; ++i) { if (!zpres[i]) continue; double c = 0.; for (int r = 0; r < nb; ++r) c += X[r][i] * eps[r][i];
                dev = std::max(dev, std::fabs(c / S2 / (F[i] / Fs) - 1.)); }
            conv = dev < 1e-10;
        }
        if (!conv) throw std::runtime_error(Form("raking did not converge for kin %d b %d", kin, ib));
        max_iter_used = std::max(max_iter_used, it); ++n_ipf_tables;
        for (int r = 0; r < nb; ++r)
            for (int i = 0; i < nz; ++i) {
                if (N[r][i] <= 0.) continue;
                const int key = Key(kin, beams[r], i, ib);
                wz_new[key] = X[r][i] / (bas[r] * N[r][i]);
                gk = kin; gbm = beams[r]; gz = i; gb = ib; gn = (Long64_t)N[r][i]; gns = n_sel.at(key); geff = eps[r][i];
                gw0 = wz_ntp.at(key); gw1 = wz_new[key];
                tg.Fill();
            }
    }
    if (n_sel.size() != wz_new.size()) throw std::runtime_error("selected MC events in a group absent from cfgset_counts");
    for (E& e : evs) e.wzf *= wz_new.at(e.key);
    printf("w_z: %d (slice, b) tables raked over (beam x z) (max %d iterations); (slice, beam, b) groups with a missing z point: %d\n",
           n_ipf_tables, max_iter_used, n_incomplete);


    // per-b histograms in the domain (N_trk >= nthr), MC weighted with the NEW w_z; distinct HIJING events per b in the domain
    auto Fill = [&](const std::vector<double>* pois) {
        std::vector<std::vector<double>> h(kNB, std::vector<double>(kNG, 0.));
        for (const E& e : evs) {
            if (e.ntrk < nthr) continue;
            const double ww = e.w0 * e.wzf * (pois ? (*pois)[e.hid] : 1.);
            h[e.ib][e.ntrk] += ww;
        }
        return h;
    };
    const auto mc_b = Fill(nullptr);
    std::vector<int> n_b(kNB, 0);
    { std::vector<char> seen(hid_b.size(), 0); for (const E& e : evs) if (e.ntrk >= nthr && !seen[e.hid]) { seen[e.hid] = 1; ++n_b[e.ib]; } }
    std::vector<double> data(kNG, 0.);
    if (full) for (int n = 0; n < kNG; ++n) data[n] = hn80->GetBinContent(n + 1);          // data, FCal centrality 0-80 % (D18)
    else for (int n = nthr; n < kNG; ++n) data[n] = hall->GetBinContent(n + 1);            // data, occupancy 0-50 %
    if (full && hn80->GetBinContent(0) > 0.) throw std::runtime_error("data N_trk underflow (c080)");
    std::vector<double> h_b(kNB);
    for (int b = 0; b < kNB; ++b) {
        const double sw = Sum(mc_b[b]); double m = 0., m2 = 0.;
        for (int n = 0; n < kNG; ++n) { m += n * mc_b[b][n]; m2 += (double)n * n * mc_b[b][n]; }
        m /= sw; const double sig = std::sqrt(m2 / sw - m * m);
        const double iqr = Quantile(mc_b[b], 0.75) - Quantile(mc_b[b], 0.25);
        h_b[b] = 0.9 * std::min(sig, iqr / 1.34) * std::pow((double)n_b[b], -0.2);
        printf("b component %d: distinct HIJING events in the domain %d, mean %.1f sigma %.1f IQR %.1f -> h %.1f tracks\n", b, n_b[b], m, sig, iqr, h_b[b]);
    }

    auto Norm = [&](const std::vector<double>& wv) {   // c such that sum w_ntrk w = sum w over the MC domain
        double a = 0., s = 0.;
        for (const E& e : evs) if (e.ntrk >= nthr) { const double ww = e.w0 * e.wzf; s += ww; a += ww * wv[e.ntrk]; }
        return s / a;
    };
    KdeResult nom = Weight(mc_b, data, h_b, nthr);
    const double c_nom = Norm(nom.w);
    for (double& x : nom.w) x *= c_nom;
    printf("N_trk weight normalization c = %.5f\n", c_nom);
    std::vector<std::vector<double>> wsys;
    for (double f : {0.5, 2.0}) {
        std::vector<double> hh(h_b); for (double& x : hh) x *= f;
        KdeResult r = Weight(mc_b, data, hh, nthr); const double c = Norm(r.w); for (double& x : r.w) x *= c;
        wsys.push_back(r.w);
    }
    // Poisson bootstrap over distinct HIJING events
    std::vector<double> bs1(kNG, 0.), bs2(kNG, 0.);
    TRandom3 rng(20261126);
    for (int r = 0; r < n_boot; ++r) {
        std::vector<double> pois(hid_b.size());
        for (double& p : pois) p = rng.PoissonD(1.);
        KdeResult rr = Weight(Fill(&pois), data, h_b, nthr);
        double a = 0., s = 0.;
        for (const E& e : evs) if (e.ntrk >= nthr) { const double ww = e.w0 * e.wzf * pois[e.hid]; s += ww; a += ww * rr.w[e.ntrk]; }
        for (int x = 0; x < kNG; ++x) { const double v = rr.w[x] * s / a; bs1[x] += v; bs2[x] += v * v; }
        if ((r + 1) % 20 == 0) printf("  bootstrap %d / %d\n", r + 1, n_boot);
    }

    // ---------------- output ----------------
    TFile fo(out.c_str(), "RECREATE");
    TVectorD vF(nz), vZ(nz); for (int i = 0; i < nz; ++i) { vF[i] = F[i]; vZ[i] = zpt[i]; }
    vF.Write("vtxz_hat_fractions"); vZ.Write("vtxz_points_mm");
    fo.cd(); tg.Write();
    TGraph gw(kNG), gl(kNG), gh(kNG), gbm_(kNG), gbr(kNG), gpm(kNG), gpd(kNG);
    const double nm = Sum(nom.pmc), nd = Sum(nom.pdata);
    double wmax = 0.; int xmax = 0;
    for (int x = 0; x < kNG; ++x) {
        const double mb = n_boot > 0 ? bs1[x] / n_boot : nom.w[x];
        gw.SetPoint(x, x, nom.w[x]); gl.SetPoint(x, x, wsys[0][x]); gh.SetPoint(x, x, wsys[1][x]);
        gbm_.SetPoint(x, x, mb); gbr.SetPoint(x, x, n_boot > 1 ? std::sqrt(std::max(0., bs2[x] / n_boot - mb * mb)) : 0.);
        gpm.SetPoint(x, x, nom.pmc[x] / nm); gpd.SetPoint(x, x, nom.pdata[x] / nd);
        if (nom.pmc[x] / nm > 1e-6 && nom.w[x] > wmax) { wmax = nom.w[x]; xmax = x; }
    }
    gw.Write(("w_ntrk_hitight_" + D).c_str()); gl.Write(("w_ntrk_hitight_" + D + "_bw0p5").c_str()); gh.Write(("w_ntrk_hitight_" + D + "_bw2").c_str());
    gbm_.Write(("w_ntrk_hitight_" + D + "_boot_mean").c_str()); gbr.Write(("w_ntrk_hitight_" + D + "_boot_rms").c_str());
    gpm.Write(("kde_mc_" + D).c_str()); gpd.Write(("kde_data_" + D).c_str());
    TVectorD vh(kNB), vn(kNB); for (int b = 0; b < kNB; ++b) { vh[b] = h_b[b]; vn[b] = n_b[b]; }
    vh.Write("kde_bandwidth_b"); vn.Write(("n_distinct_hijing_" + D + "_b").c_str());
    TNamed("ntrk_weight_domain", D.c_str()).Write();
    TParameter<double>("fcal_c050_edge_TeV", e50).Write();
    TParameter<double>("fcal_c080_edge_TeV", e80).Write();
    TParameter<int>("occ_ntrk_c050_threshold", nthr_c050).Write();   // occupancy 0-50 % <=> N_trk >= this (map edge; the c050 weight domain)
    { TVectorD vo(occN.size()), vf(fedges.size()); for (size_t c = 0; c < occN.size(); ++c) { vo[c] = occN[c]; vf[c] = fedges[c]; }
      vo.Write("occ_ntrk_edges"); vf.Write("occ_fcal_edges"); }   // [c] = lower edge of percentile c+1 (N_trk real; FCal TeV)
    {   // validity range of the N_trk weight = MC support in the domain; consumers must not evaluate it outside (KDE-tail ratio meaningless)
        int lo = kNG, hi = -1;
        for (const E& e : evs) if (e.ntrk >= nthr) { lo = std::min(lo, e.ntrk); hi = std::max(hi, e.ntrk); }
        TParameter<int>("w_ntrk_valid_min", lo).Write(); TParameter<int>("w_ntrk_valid_max", hi).Write();
        printf("N_trk weight valid range (MC support, %s): [%d, %d]\n", dlab.c_str(), lo, hi);
    }
    TParameter<double>("w_ntrk_norm_c", c_nom).Write();
    TParameter<int>("n_boot", n_boot).Write();
    TNamed("farm_record", record.c_str()).Write();
    TNamed("ntp_file", kNTP.c_str()).Write();
    {   // config set of the NTP (file-name token _cfgset_<set>), checked by OverlayEvGeo::CheckNtpFile
        const size_t a = kNTP.find("_cfgset_") + 8, b = kNTP.find_first_of("_.", a);
        if (a < 8 || b == std::string::npos) throw std::runtime_error("cannot parse the config set from " + kNTP);
        TNamed("config_set", kNTP.substr(a, b - a).c_str()).Write();
    }
    TNamed("ntrk_kde_method", "D14: KDE of the summed raw MC (b components added before smoothing), local kernel h(N) = sum_b s_b(N) h_b, identical kernel on the data").Write();
    TNamed("note", (std::string("w_vtxz_new is DYNAMIC: re-derive with every NTP rerun on a new farm record (per-z proportions change). "
                   "MC centrality = OCCUPANCY-matched (occ_ntrk_edges: first c with N_trk >= edge[c]), NOT the MC FCal. ") +
                   (full ? "N_trk weight (domain full, D18): MC all events vs data FCal 0-80 %; apply to EVERY MC event. "
                         : "N_trk weight: apply only for N_trk >= occ_ntrk_c050_threshold (occupancy 0-50 %), w = 1 otherwise; alternative: domain full (D18, derive-only). ") +
                   "Evaluate with TGraph::Eval (linear), only inside [w_ntrk_valid_min, w_ntrk_valid_max] (throw or clamp outside).").c_str()).Write();

    // validation histograms: MC with NTP weight / + new w_z / + N_trk weight; data
    TDirectory* dv = fo.mkdir("validation"); dv->cd();
    const char* st[3] = {"ntp", "wz", "wz_wntrk"};
    std::vector<TH1D*> hzs, hns, hfs; std::vector<TH2D*> h2s;
    for (int s = 0; s < 3; ++s) {
        hzs.push_back(new TH1D(Form("mc_vtxz_%s", st[s]), ";z_{vtx} [mm];events", 5000, -250., 250.));
        hns.push_back(new TH1D(Form("mc_ntrk_%s_%s", D.c_str(), st[s]), ";N_{trk}^{HI Tight};events", kNG, 0., kNG));
        hfs.push_back(new TH1D(Form("mc_fcal_%s", st[s]), ";FCal #Sigma E_{T} [TeV];events", 300, -0.2, 5.8));
        // same axes as the data h_ntrk_vs_fcal of fill_event_geometry.cxx -> per-centrality-class N_trk closure
        h2s.push_back(new TH2D(Form("mc_ntrk_vs_fcal_%s", st[s]), ";FCal #Sigma E_{T} [TeV];N_{trk}^{HI Tight}", 300, -0.2, 5.8, 200, 0., 4000.));
    }
    for (const E& e : evs) {
        const double wn = e.ntrk >= nthr ? gw.Eval(e.ntrk) : 1.;
        const double ws[3] = {e.w0, e.w0 * e.wzf, e.w0 * e.wzf * wn};
        for (int s = 0; s < 3; ++s) {
            hzs[s]->Fill(e.vz, ws[s]); hfs[s]->Fill(e.fcal, ws[s]); h2s[s]->Fill(e.fcal, e.ntrk, ws[s]);
            if (e.ntrk >= nthr) hns[s]->Fill(e.ntrk, ws[s]);
        }
    }
    for (int s = 0; s < 3; ++s) { hzs[s]->Write(); hns[s]->Write(); hfs[s]->Write(); h2s[s]->Write(); }
    ((TH2D*)fd.Get("h_ntrk_vs_fcal"))->Write("data_ntrk_vs_fcal");
    if (full) hn80->Write("data_ntrk_full");   // data FCal 0-80 % (the D18 data domain)
    else {   // data in occupancy 0-50 % (same domain as the MC), and in FCal 0-50 % (reference)
        auto* d = (TH1D*)hall->Clone("data_ntrk_c050"); for (int n = 0; n < nthr; ++n) { d->SetBinContent(n + 1, 0.); d->SetBinError(n + 1, 0.); }
        d->SetBinContent(0, 0.); d->Write("data_ntrk_c050");
        hn->Write("data_ntrk_fcal_c050");
    }
    ((TH1D*)fd.Get("h_vtxz"))->Write("data_vtxz"); ((TH1D*)fd.Get("h_fcal"))->Write("data_fcal");

    // ---------------- table: <N_trk> per crossx centrality class (0-50 %; 0-80 % for the full domain) ----------------
    // data: FCal classes; <N_trk> and std. dev. from the stored 2D histogram (20-track x 0.02 TeV bins, class by FCal bin centre),
    //       class fractions exactly from h_fcal;
    // MC: exact per event -- FCal classes (new w_z; new w_z x w(N_trk)) and OCCUPANCY classes (new w_z x w(N_trk)).
    {
        auto* d2 = (TH2D*)fd.Get("h_ntrk_vs_fcal");
        if (!d2) throw std::runtime_error("data h_ntrk_vs_fcal missing");
        std::vector<std::pair<int, int>> cls;
        for (size_t k = 0; k + 1 < ParamsSet::ctrbins.size(); ++k) if (ParamsSet::ctrbins[k + 1] <= (full ? 80 : 50)) cls.push_back({ParamsSet::ctrbins[k], ParamsSet::ctrbins[k + 1]});
        auto InF = [&](double f, int ic) { return f >= fedges.at(cls[ic].second - 1) && (cls[ic].first == 0 || f < fedges.at(cls[ic].first - 1)); };
        auto InN = [&](int n, int ic) { return n >= occN.at(cls[ic].second - 1) && (cls[ic].first == 0 || n < occN.at(cls[ic].first - 1)); };
        const int nc = (int)cls.size();
        struct Acc { double w = 0., wn = 0., wn2 = 0.; void Add(double ww, double n) { w += ww; wn += ww * n; wn2 += ww * n * n; }
                     double M() const { return wn / w; } double S() const { return std::sqrt(std::max(0., wn2 / w - M() * M())); } };
        std::vector<Acc> ad(nc), aF1(nc), aF2(nc), aO2(nc);
        for (int ix = 1; ix <= d2->GetNbinsX(); ++ix) for (int iy = 1; iy <= d2->GetNbinsY(); ++iy)
            for (int ic = 0; ic < nc; ++ic) if (InF(d2->GetXaxis()->GetBinCenter(ix), ic)) ad[ic].Add(d2->GetBinContent(ix, iy), d2->GetYaxis()->GetBinCenter(iy));
        for (const E& e : evs) {
            const double w1 = e.w0 * e.wzf, w2 = w1 * (e.ntrk >= nthr ? gw.Eval(e.ntrk) : 1.);
            for (int ic = 0; ic < nc; ++ic) {
                if (InF(e.fcal, ic)) { aF1[ic].Add(w1, e.ntrk); aF2[ic].Add(w2, e.ntrk); }
                if (InN(e.ntrk, ic)) aO2[ic].Add(w2, e.ntrk);
            }
        }
        auto Tot = [&](const std::vector<Acc>& a) { double t = 0.; for (const auto& x : a) t += x.w; return t; };
        const double t1 = Tot(aF1), t2 = Tot(aF2), t3 = Tot(aO2);
        // data class fractions EXACTLY from h_fcal (linear within the 0.02 TeV bin), not from the 2D bin-centre classification
        std::vector<double> fd_exact(nc);
        {
            const double tF = hfc->Integral(0, hfc->GetNbinsX() + 1);
            auto Above = [&](double E) { const int b = hfc->FindBin(E);
                return (hfc->GetBinContent(b) * (hfc->GetXaxis()->GetBinUpEdge(b) - E) / hfc->GetBinWidth(b) + hfc->Integral(b + 1, hfc->GetNbinsX() + 1)) / tF; };
            const double fdom = Above(fedges.at(cls.back().second - 1));   // data fraction in the table's 0-50 % (0-80 %) range
            for (int ic = 0; ic < nc; ++ic)
                fd_exact[ic] = (Above(fedges.at(cls[ic].second - 1)) - (cls[ic].first == 0 ? 0. : Above(fedges.at(cls[ic].first - 1)))) / fdom;
        }
        const std::string tab = kOutDir + "event_geometry_ntrk_per_class_" + (!out_tag.empty() ? out_tag : hist_dir.rfind("/", 0) == 0 ? std::string("test") : hist_dir) + ".txt";
        FILE* ft = std::fopen(tab.c_str(), "w");
        if (!ft) throw std::runtime_error("cannot write " + tab);
        for (FILE* o : {stdout, ft}) {
            std::fprintf(o, "# <N_trk^{HI Tight}> +- std. dev. [fraction of 0-%d %%] per centrality class; HLT_mu4, >= 2 reco muons; Pb+Pb 2024 data vs\n"
                            "# Pythia8+HIJING overlay MC (frozen 11-25 record). MC FCal = classes from the MC FCal; MC occ. = occupancy-matched (D13).\n"
                            "# N_trk weight domain: %s.\n", cls.back().second, dlab.c_str());
            std::fprintf(o, "%-8s | %-22s | %-22s | %-22s | %-22s\n", "class", "data (FCal)", "MC FCal, w_z", "MC FCal, w_z w(N)", "MC occ., w_z w(N)");
            for (int ic = 0; ic < nc; ++ic)
                std::fprintf(o, "%3d-%2d %% | %5.0f +- %4.0f [%.3f] | %5.0f +- %4.0f [%.3f] | %5.0f +- %4.0f [%.3f] | %5.0f +- %4.0f [%.3f]\n",
                             cls[ic].first, cls[ic].second, ad[ic].M(), ad[ic].S(), fd_exact[ic], aF1[ic].M(), aF1[ic].S(), aF1[ic].w / t1,
                             aF2[ic].M(), aF2[ic].S(), aF2[ic].w / t2, aO2[ic].M(), aO2[ic].S(), aO2[ic].w / t3);
        }
        std::fclose(ft);
        printf("table written %s\n", tab.c_str());
    }
    fo.Close();
    printf("max N_trk weight (where MC density > 1e-6) %.3f at N_trk = %d\n", wmax, xmax);
    printf("written %s\n", out.c_str());
}
