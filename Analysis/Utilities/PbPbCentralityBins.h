#pragma once
// Single source of the Pb+Pb centrality-bin edges [%] used by the analysis.
//   "default"     : the analysis binning  0-5, 5-10, 10-20, 20-30, 30-50, 50-80
//   "merged0_10"  : alternative under consideration: the two most central bins merged to 0-10 %, rest identical
// PbPbBaseClass::BuildPbPbMaps uses "default" for its ctr_binning_map["default"]; the event-selection survival
// (plot_pbpb_event_sel_cuts.cxx) evaluates BOTH. Never retype these edges elsewhere.
#include <vector>
#include <string>
#include <stdexcept>

inline std::vector<int> PbPbCtrBinEdges(const std::string& version) {
    if (version == "default")    return {0, 5, 10, 20, 30, 50, 80};
    if (version == "merged0_10") return {0, 10, 20, 30, 50, 80};
    throw std::runtime_error("PbPbCtrBinEdges: unknown centrality binning version '" + version + "'");
}
