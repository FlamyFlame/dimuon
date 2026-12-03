#pragma once
// Pb+Pb event-selection ("pileup-cut") cumulative survival per year and centrality bin, for the R_AA N_events
// correction.  N_evt^{bin,sel} = f_bin * sigma_PbPb * L_int * S_bin  =>  crossx factor / S_bin.
// S_bin = (events passing all 5 cuts) / (HLT_mu4 skim events, bad runs/LBs removed) in the bin; written by
// plotting_codes/event_selection/plot_pbpb_event_sel_cuts.cxx as
//   <plots>/single_b_analysis/event_selection/pbpb_20YY/event_sel_survival_accum_ctr_<version>_pbpb_20YY.csv
// (version = "default" analysis binning or "merged0_10").  MUST be regenerated whenever ANY event-selection cut,
// bad-run list or the centrality definition changes -- otherwise the correction is stale (nothing detects this).
// Throws on a missing file / missing bin / non-positive S: never a silent S = 1.
#include <string>
#include <vector>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <cstdlib>
#include "PbPbCentralityBins.h"

inline std::string PbPbSurvivalCsvPath(int run_year, const std::string& version) {
    const int yr = run_year % 2000;
    const std::string y = std::to_string(yr);
    return "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/single_b_analysis/event_selection/pbpb_20" + y +
           "/event_sel_survival_accum_ctr_" + version + "_pbpb_20" + y + ".csv";
}

// Survival S (after cut 5) per centrality bin for `edges` (must equal PbPbCtrBinEdges(version) for a known version).
inline std::vector<double> PbPbPileupSurvival(int run_year, const std::vector<int>& edges) {
    std::string version;
    for (const char* v : {"default", "merged0_10"})
        if (PbPbCtrBinEdges(v) == edges) version = v;
    if (version.empty())
        throw std::runtime_error("PbPbPileupSurvival: centrality edges match no PbPbCtrBinEdges() version");
    const std::string path = PbPbSurvivalCsvPath(run_year, version);
    std::ifstream f(path);
    if (!f) throw std::runtime_error("PbPbPileupSurvival: missing " + path + " (run plot_pbpb_event_sel_cuts(" +
                                     std::to_string(run_year % 2000) + "))");
    std::vector<double> S(edges.size() - 1, -1.);
    std::string line;
    std::getline(f, line);  // header
    while (std::getline(f, line)) {
        std::stringstream ss(line); std::string tok; std::vector<std::string> c;
        while (std::getline(ss, tok, ',')) c.push_back(tok);
        if (c.size() < 9 || std::atoi(c[3].c_str()) != 5) continue;   // cut_index 5 = cumulative after all cuts
        const int lo = std::atoi(c[1].c_str()), hi = std::atoi(c[2].c_str());
        for (size_t b = 0; b + 1 < edges.size(); ++b)
            if (edges[b] == lo && edges[b + 1] == hi) S[b] = std::atof(c[7].c_str());
    }
    for (size_t b = 0; b < S.size(); ++b)
        if (!(S[b] > 0. && S[b] <= 1.))
            throw std::runtime_error("PbPbPileupSurvival: bad/missing survival for bin " + std::to_string(edges[b]) +
                                     "-" + std::to_string(edges[b + 1]) + " in " + path);
    return S;
}
