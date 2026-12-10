// =================================================================================================
// table_pair_eta_reweight_stats.cxx -- statistics of the eta^pair-reweighting inputs (STUDY tables;
// docs/tracking/pbpb_reco_eff_pair_eta_reweighting.md deliverables 1-2). Reads the reweighting INPUT files only (no event loop):
//   Pb+Pb 2024 data   PbPbRwYearFile(24): h_pair_eta_fine_{counts,trig}<ntrk tag>_pt<j>      (+ 2023-26 summed, for reference)
//   overlay MC        fill_overlay_fullsim_pair_eta_reweight_ref.C: h_reco_{counts,sf2024}<ntrk tag>_pt<j>
//   pp24 data         fill_pp24_data_pair_eta_reweight_target.C: h_pair_eta_fine_{counts,trig}_pt<j>
//   pp24 MC           fill_pp24_fullsim_pair_eta_reweight_ref.C: h_reco_sf2024_pt<j> (N_eff); raw count from its _kde tree
// Per cell: N = raw pairs, N_eff = (sum w)^2 / sum w^2 of the weight the reweighting uses. Columns = the reweighting pT groups
// (pair_pt_coarse_bins, bins >= rw::kMergeFromPtBin merged); rows = N_trk^{HI Tight} classes (PbPbRecoEffNtrkBins.h).
// Output: text table (markdown) to stdout and to <out_file> (data area).
// Usage: root -l -b -q 'table_pair_eta_reweight_stats.cxx+("<data-area txt>")'
// =================================================================================================
#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <TFile.h>
#include <TH1D.h>
#include <TTree.h>

#include "../../../MuonObjectsParamsAndHelpers/ParamsSet.h"
#include "../../../MuonObjectsParamsAndHelpers/FullSimSampleType.h"
#include "../../../MuonObjectsParamsAndHelpers/PbPbRecoEffNtrkBins.h"
#include "pbpb_pair_eta_smoothness_common.h"

namespace {
const int kMergeFromPtBin = 4;   // == rw::kMergeFromPtBin of build_pp24_pair_eta_reweight.cxx (one group above 36.7 GeV)
struct S { double s = 0, s2 = 0; };
S Sum(TFile& f, const std::string& base, int j0, int j1, bool unweighted)
{
    S r;
    for (int j = j0; j < j1; ++j) {
        auto* h = dynamic_cast<TH1D*>(f.Get(Form("%s_pt%d", base.c_str(), j)));
        if (!h) throw std::runtime_error("missing " + base + Form("_pt%d", j) + " in " + f.GetName());
        double e2 = 0; const double s = h->IntegralAndError(1, h->GetNbinsX(), e2);   // e2 = error, not squared
        r.s += s; r.s2 += unweighted ? s : e2 * e2;
    }
    return r;
}
double Neff(const S& x) { return x.s2 > 0 ? x.s * x.s / x.s2 : 0; }
}  // namespace

void table_pair_eta_reweight_stats(std::string out_file)
{
    if (out_file.find("/usatlasdata/") == std::string::npos) throw std::runtime_error("out_file must be in the data area");
    static const ParamsSet pms{};
    const std::vector<double>& ept = pms.pair_pt_coarse_bins;
    const int npt = ept.size() - 1;
    std::vector<std::pair<int, int>> grp;
    for (int g = 0; g <= kMergeFromPtBin && g < npt; ++g) grp.push_back({g, g == kMergeFromPtBin ? npt : g + 1});
    std::ostringstream o;
    auto header = [&](const std::string& first) {
        o << "| " << first << " |";
        for (auto& p : grp) o << Form(" %.1f-%.1f GeV |", ept[p.first], ept[p.second]);
        o << " all |\n|---|"; for (size_t i = 0; i <= grp.size(); ++i) o << "---|"; o << "\n";
    };
    auto cell = [&](const S& raw, const S& w) { o << Form(" %.0f (%.0f) |", raw.s, Neff(w)); };

    const std::string pbd = PbPbRwYearFile(24, true), pbc = PbPbRwCombinedFile(true);
    const std::string ovr = FullSimRecoEffDir(FullSimSampleInputDir(FullSimSampleType::hijing, false, 24))
                          + "pair_eta_reweight/pair_eta_reweight_ref_hijing_overlay_pbpb24_full_ntrk_tightWP.root";
    const std::string ppd = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/pp_2024/pair_eta_reweight/pair_eta_reweight_target_pp24_2mu4.root";
    const std::string ppr = FullSimRecoEffDir(FullSimSampleInputDir(FullSimSampleType::pp, false)) + "pair_eta_reweight/pair_eta_reweight_ref_pp24_full_tightWP.root";
    const std::string ppk = FullSimRecoEffDir(FullSimSampleInputDir(FullSimSampleType::pp, false)) + "pair_eta_reweight/pair_eta_reweight_ref_pp24_full_tightWP_kde.root";
    TFile fpb(pbd.c_str()), fpc(pbc.c_str()), fov(ovr.c_str()), fpd(ppd.c_str()), fpr(ppr.c_str()), fpk(ppk.c_str());
    for (TFile* f : {&fpb, &fpc, &fov, &fpd, &fpr, &fpk}) if (f->IsZombie()) throw std::runtime_error(std::string("cannot open ") + f->GetName());

    o << "# Statistics of the eta^pair-reweighting inputs (Tight). Cell = N raw pairs (N_eff of the reweighting weight).\n"
      << "# Reco pair pT, crossx signal selection. Weights: Pb+Pb data weight*w_trig (D29 fits); overlay weight*evgeo*SF1SF2, both muons\n"
      << "# Pythia-real; pp data weight*lumi*w_trig; pp MC weight*SF1SF2. Inputs:\n#  " << pbd << "\n#  " << ovr << "\n#  " << ppd << "\n#  " << ppr << "\n";
    struct Tab { std::string title; TFile* f; std::string raw, w; };
    for (const Tab& t : {Tab{"Table 1: Pb+Pb 2024 data", &fpb, "h_pair_eta_fine_counts", "h_pair_eta_fine_trig"},
                         Tab{"Table 2: HIJING overlay MC (Pb+Pb 2024 conditions)", &fov, "h_reco_counts", "h_reco_sf2024"},
                         Tab{"(reference) Pb+Pb 2023+2024+2025+2026 data summed", &fpc, "h_pair_eta_fine_counts", "h_pair_eta_fine_trig"}}) {
        o << "\n## " << t.title << "\n\n";
        header("N_trk^{HI Tight}");
        S colr[16], colw[16];
        for (int k = 0; k < PbPbRecoEffNtrk::NBins(); ++k) {
            const std::string tag = PbPbRecoEffNtrk::Tag(k);
            o << "| " << PbPbRecoEffNtrk::Lo(k) << "-" << PbPbRecoEffNtrk::HiStr(k) << " |";
            S rr, rw;
            for (size_t g = 0; g < grp.size(); ++g) {
                const S r = Sum(*t.f, t.raw + tag, grp[g].first, grp[g].second, true), w = Sum(*t.f, t.w + tag, grp[g].first, grp[g].second, false);
                cell(r, w);
                rr.s += r.s; rr.s2 += r.s2; rw.s += w.s; rw.s2 += w.s2;
                colr[g].s += r.s; colr[g].s2 += r.s2; colw[g].s += w.s; colw[g].s2 += w.s2;
            }
            cell(rr, rw); o << "\n";
        }
        o << "| all |"; S tr, tw;
        for (size_t g = 0; g < grp.size(); ++g) { cell(colr[g], colw[g]); tr.s += colr[g].s; tr.s2 += colr[g].s2; tw.s += colw[g].s; tw.s2 += colw[g].s2; }
        cell(tr, tw); o << "\n";
    }
    // pp: raw MC count from the per-pair _kde tree (same population and weight as h_reco_sf2024)
    auto* tk = dynamic_cast<TTree*>(fpk.Get("kde_pairs"));
    if (!tk) throw std::runtime_error("no kde_pairs in " + ppk);
    o << "\n## Table 3: pp24 data\n\n"; header("sample");
    o << "| pp24 data |"; { S tr, tw; for (auto& p : grp) { S r = Sum(fpd, "h_pair_eta_fine_counts", p.first, p.second, true), w = Sum(fpd, "h_pair_eta_fine_trig", p.first, p.second, false); cell(r, w); tr.s += r.s; tr.s2 += r.s2; tw.s += w.s; tw.s2 += w.s2; } cell(tr, tw); } o << "\n";
    o << "\n## Table 4: pp24 Pythia fullsim MC\n\n"; header("sample");
    o << "| pp24 MC |"; { S tr, tw;
        for (auto& p : grp) {
            S r; r.s = r.s2 = tk->GetEntries(Form("pair_pt >= %.10g && pair_pt < %.10g", ept[p.first], ept[p.second]));
            S w = Sum(fpr, "h_reco_sf2024", p.first, p.second, false); cell(r, w); tr.s += r.s; tr.s2 += r.s2; tw.s += w.s; tw.s2 += w.s2; }
        cell(tr, tw); } o << "\n";
    const std::string s = o.str();
    std::cout << s;
    std::ofstream(out_file) << s;
    std::cout << "[stats] -> " << out_file << "\n";
}
