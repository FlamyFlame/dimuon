#include "RDFBasedHistFillingPythiaFullsim.cxx"
#include "../MuonObjectsParamsAndHelpers/PbPbBaseClass.h"
#include "../MuonObjectsParamsAndHelpers/FullSimSampleType.h"
#include "../MuonObjectsParamsAndHelpers/OverlayEventGeometryRDF.h"   // D26 event-geometry weights (FULL sample)
#include "../Utilities/GeneralUtils.h"
#include <cmath>
#include <iomanip>
#include <limits>
#include <set>
#include <sstream>

class RDFBasedHistFillingPythiaFullsimOverlay
  : public virtual RDFBasedHistFillingPythiaFullsim
  , public PbPbBaseClass<RDFBasedHistFillingPythiaFullsimOverlay>
{
    friend class PbPbBaseClass<RDFBasedHistFillingPythiaFullsimOverlay>;
    int RunYear() const { return 24; }

public:
    // Which fullsim production to read. FALSE (DEFAULT since 2026-11-11, user decision D39) = the
    // HIJING-overlay FULL production, config set b0to12p (D25, since 2026-12-16) (input/output names carry the
    // "_cfgset_b0to12p" token, FullSimOverlayNtpSetSuffix); TRUE = the LEGACY small TEST sample. The
    // SAME switch fixes the isospin treatment upstream (FullSimSampleType.h) so the two cannot disagree.
    // (Only the HIJING overlay has a FULL production; zmumu / data overlays exist as TEST samples only.)
    bool is_test_sample = false;
    // HIJING-overlay conditions year (FullSimSampleType.h): 24 (default) = the full production /
    // pbpb24 test sample, 23 = the _pbpb23 test sample (is_test_sample = true only). MUST match the
    // overlay_pbpb_year the NTuple-processing output was produced with (it is in the label).
    int overlay_pbpb_year = 24;

protected:

protected:
    void SetIOPathsHook() override {
        // is_test_sample: which fullsim production to read (default FALSE = the HIJING-overlay FULL
        // production, D39). It also fixes the isospin treatment upstream (FullSimSampleType.h) -- one switch.
        if (!is_test_sample && fullsim_sample_type != FullSimSampleType::hijing)
            throw std::runtime_error("RDFBasedHistFillingPythiaFullsimOverlay: only the HIJING overlay has a FULL "
                                     "production; set is_test_sample = true for the zmumu / data overlays");
        const std::string data_dir = FullSimSampleInputDir(fullsim_sample_type, is_test_sample, overlay_pbpb_year);
        const std::string label    = FullSimSampleLabel(fullsim_sample_type, overlay_pbpb_year);
        const std::string cut_suffix = with_data_resonance_cuts
            ? "_with_data_resonance_cuts"
            : "_no_data_resonance_cuts";
        // FULL production: the config-set token of the NTuple-processing output ("_cfgset_b0to12p", the
        // hadded config set A; never the BAD_CONFIG set b12p). "" for every TEST sample (names unchanged).
        const std::string set_suffix = (fullsim_sample_type == FullSimSampleType::hijing)
            ? FullSimOverlayNtpSetSuffix(is_test_sample, overlay_pbpb_year) : "";

        input_files.clear();
        input_files.push_back(data_dir + "muon_pairs_pythia_fullsim_" + label + cut_suffix + set_suffix + extra_suffix + ".root");
        output_file = data_dir + "histograms_pythia_fullsim_" + label + cut_suffix + set_suffix + extra_suffix + ".root";
        infile_var1D_json = "var1D_pythia_fullsim.json";
    }

    // D26 provenance stamp of the weighted FULL product (checked by the truth-binned builder)
    void WriteOutputExtra() override {
        RDFBasedHistFillingPythiaFullsim::WriteOutputExtra();
        if (!is_test_sample) { m_outfile->cd(); TNamed(OverlayEvGeo::kStampKey, OverlayEvGeo::Get().tag.c_str()).Write(); }
    }

    void InitializePythiaExtra() override {
        RDFBasedHistFillingPythiaFullsim::InitializePythiaFullsimExtra();
        InitializePbPb();
    }

    void CreateBaseRDFsPythiaExtra() override {
        // D26 (pbpb_overlay_full_efficiencies.md, user 2026-12-02): FULL production -> event-geometry weights + OCCUPANCY-matched
        // centrality, Redefined on the four base nodes BEFORE any derived node exists, so every leg / centrality filter
        // (avg_centrality) / weighted fill below uses them. TEST samples: unchanged.
        if (!is_test_sample) {
            if (input_files.size() != 1) throw std::runtime_error("RDFBasedHistFillingPythiaFullsimOverlay: expected ONE FULL NTP input");
            for (const std::string k : {"df_ss", "df_op", "df_ss_weighted", "df_op_weighted"}) {
                ROOT::RDF::RNode n = OverlayEvGeo::ApplyPair(map_at_checked(df_map, k, ("CreateBaseRDFsPythiaExtra (overlay): " + k).c_str()),
                                                             input_files.front());
                df_map.erase(k);
                df_map.emplace(k, n);
            }
        }
        RDFBasedHistFillingPythiaFullsim::CreateBaseRDFsPythiaFullsimExtra();

        ROOT::RDF::RNode& df_op_weighted = map_at_checked(df_map, "df_op_weighted",
            "CreateBaseRDFsPythiaExtra (overlay): df_op_weighted");
        ROOT::RDF::RNode& df_ss_weighted = map_at_checked(df_map, "df_ss_weighted",
            "CreateBaseRDFsPythiaExtra (overlay): df_ss_weighted");

        for (int ictr = 0; ictr < nCtrBins; ictr++) {
            int lo = ctr_bin_edges[ictr];
            int hi = ctr_bin_edges[ictr + 1];
            const std::string& ctr_tag = ctr_bins[ictr];

            auto ctr_filter = [lo, hi](int ctr) { return ctr >= lo && ctr < hi; };

            df_map.emplace("df_op" + ctr_tag + "_weighted",
                df_op_weighted.Filter(ctr_filter, {"avg_centrality"}));
            df_map.emplace("df_ss" + ctr_tag + "_weighted",
                df_ss_weighted.Filter(ctr_filter, {"avg_centrality"}));

            ROOT::RDF::RNode& df_sb = map_at_checked(df_map, "df_single_b_weighted",
                "CreateBaseRDFsPythiaExtra (overlay): df_single_b_weighted");
            df_map.emplace("df_single_b" + ctr_tag + "_weighted",
                df_sb.Filter(ctr_filter, {"avg_centrality"}));

            for (const std::string& pair_catgr : {"_ss", "_op", "_single_b"}) {
                const std::string base = "df" + pair_catgr + ctr_tag;
                ROOT::RDF::RNode& node = map_at_checked(df_map, base + "_weighted",
                    Form("CreateBaseRDFsPythiaExtra (overlay): %s_weighted", base.c_str()));

                // Per-centrality mirror of the pp24 legs (RDFBasedHistFillingPythiaFullsim.cxx
                // CreateBaseRDFsPythiaFullsimExtra): the DENOMINATOR is the truth SIGNAL region
                // only (mass window + pair pT); the GAP cuts (single-muon q*eta windows on both
                // muons + |eta^pair| < 2.2) sit on the RECO leg only, so the gap acceptance is
                // part of eps_reco (docs/tracking/pair_reco_eff_gap_acceptance.md, 2026-09-17).
                // Expressions come from the shared class helpers, never retyped. No per-centrality
                // `_gapcut` truth family: the MC-vs-data comparison is inclusive (base class).
                auto node_sig = node
                    .Define("pass_signal_truth" + ctr_tag,
                        ParamsSet::SignalMinvCutExpr("truth_minv") + " && "
                        + ParamsSet::SignalPairPtCutExpr("truth_pair_pt"))
                    .Define("pass_signal_reco" + ctr_tag,
                        std::string("(m1.reco_match && m2.reco_match) ? (") + ParamsSet::SignalMinvCutExpr("minv") + " && "
                        + ParamsSet::SignalPairPtCutExpr("pair_pt") + " && " + RecoGapCutExpr() + ") : false");

                df_map.emplace(base + "_pass_medium_weighted",
                    node_sig.Filter("pair_pass_medium"));
                df_map.emplace(base + "_pass_tight_weighted",
                    node_sig.Filter("pair_pass_tight"));
                df_map.emplace(base + "_pass_signal_truth_weighted",
                    node_sig.Filter("pass_signal_truth" + ctr_tag));
                df_map.emplace(base + "_pass_medium_and_signal_truth_and_reco_weighted",
                    node_sig.Filter("pair_pass_medium && pass_signal_truth" + ctr_tag + " && pass_signal_reco" + ctr_tag));
                df_map.emplace(base + "_pass_tight_and_signal_truth_and_reco_weighted",
                    node_sig.Filter("pair_pass_tight && pass_signal_truth" + ctr_tag + " && pass_signal_reco" + ctr_tag));
            }
        }
    }

    void FillHistogramsFullSim() override {
        RDFBasedHistFillingPythiaFullsim::FillHistogramsFullSim();

        for (int ictr = 0; ictr < nCtrBins; ictr++) {
            const std::string& ctr_tag = ctr_bins[ictr];

            for (const std::string& pair_catgr : {"_ss", "_op", "_single_b"}) {
                const std::vector<std::string> quality_cats = {
                    "", "_pass_medium", "_pass_tight",
                    "_pass_signal_truth",
                    "_pass_medium_and_signal_truth_and_reco",
                    "_pass_tight_and_signal_truth_and_reco"
                };

                for (const std::string& qc : quality_cats) {
                    const std::string filter = pair_catgr + ctr_tag + qc;
                    const std::string df_name = "df" + filter + "_weighted";
                    auto it = df_map.find(df_name);
                    if (it == df_map.end()) continue;
                    FillHistogramsSingleDataFrame(filter, "", it->second);
                }
            }
        }
    }

    void HistPostProcessExtra() override {
        RDFBasedHistFillingPythiaFullsim::MakeAndWriteMuPairRecoEffProjGraphs();

        for (int ictr = 0; ictr < nCtrBins; ictr++) {
            const std::string& ctr_tag = ctr_bins[ictr];
            MakeAndWriteMuPairRecoEffProjGraphsHelper(
                {"_ss" + ctr_tag, "_op" + ctr_tag, "_single_b" + ctr_tag}, true);
            MakeAndWriteMuPairRecoEffProjGraphsHelper(
                {"_ss" + ctr_tag, "_op" + ctr_tag, "_single_b" + ctr_tag}, true, true);
        }
    }

    void BuildFilterToVarListMapExtra() override {
        RDFBasedHistFillingPythiaFullsim::BuildFilterToVarListMapExtra();

        for (int ictr = 0; ictr < nCtrBins; ictr++) {
            const std::string& ctr_tag = ctr_bins[ictr];
            std::vector<std::string> ctr_reco_effcy_filters;
            std::vector<std::string> ctr_detector_response_filters;

            for (const std::string& pair_catgr : {"_ss", "_op", "_single_b"}) {
                const std::vector<std::string> quality_cats_eff = {
                    "", "_pass_medium", "_pass_tight",
                    "_pass_signal_truth",
                    "_pass_medium_and_signal_truth_and_reco",
                    "_pass_tight_and_signal_truth_and_reco"
                };
                for (const std::string& qc : quality_cats_eff)
                    ctr_reco_effcy_filters.push_back(pair_catgr + ctr_tag + qc);
            }

            for (const std::string& pair_catgr : {"_single_b"}) {
                for (const std::string& qc : {"_pass_medium", "_pass_tight"})
                    ctr_detector_response_filters.push_back(pair_catgr + ctr_tag + qc);
            }

            for (auto& f : ctr_reco_effcy_filters)
                InsertOrAppend(df_filter_and_weight_to_var1D_list_map, std::make_pair(f, ""), reco_effcy_var1Ds);
            for (auto& f : ctr_reco_effcy_filters)
                InsertOrAppend(df_filter_and_weight_to_var2D_list_map, std::make_pair(f, ""), reco_effcy_var2Ds);
            for (auto& f : ctr_reco_effcy_filters)
                InsertOrAppend(df_filter_and_weight_to_var3D_list_map, std::make_pair(f, ""), reco_effcy_var3Ds);

            for (auto& f : ctr_detector_response_filters)
                InsertOrAppend(df_filter_and_weight_to_var1D_list_map, std::make_pair(f, ""), detec_resp_var1Ds);
            for (auto& f : ctr_detector_response_filters)
                InsertOrAppend(df_filter_and_weight_to_var2D_list_map, std::make_pair(f, ""), detec_resp_var2Ds);
        }
    }

public:
    FullSimSampleType fullsim_sample_type = FullSimSampleType::hijing;
    std::string extra_suffix = ""; // appended to NTP input and histogram output filenames

    explicit RDFBasedHistFillingPythiaFullsimOverlay(
        FullSimSampleType sample_type = FullSimSampleType::hijing)
        : fullsim_sample_type(sample_type)
    {
        is_fullsim = true;
        is_fullsim_overlay = true;
    }
    ~RDFBasedHistFillingPythiaFullsimOverlay(){}
};
