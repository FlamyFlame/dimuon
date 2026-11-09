// =================================================================================================
// fill_pp24_tp_pt80.C
//
// pp24 DATA tag-and-probe single-muon mu4 efficiency (2mu4 | mu4 tag, the eps^nc of Pipeline 2) on the
// ALTERNATIVE pT axis of doc mu4_fine_q_eta_no_dr_scale.md D19: ParamsSet::pT_bins_8 below 8 GeV and
// 4 log bins 8 -> 80 GeV above (the nominal axis stops at 60 GeV). Opt-in study; never the nominal file.
//
// MECHANISM (== tag_gap_study/fill_pp24_tp_tag_gap_variants.C): subclass of RDFBasedHistFillingPP in
// trigger_mode 1, reusing its input, df_ss/df_op and columns. Selection = RDFBasedHistFillingPP::
// FillHistogramsDimuTrigGivenMu4 VERBATIM: Tight pair filter, tag = m<i>.passmu4 (both orderings), probe =
// the other muon, probe fiducial gap cut, per probe charge (sign1 = mu+, sign2 = mu-), trigger filter
// from trig_to_filter_str_map ("_mu4" = none = denominator, "_2mu4" = numerator), passSeparated (_sepr).
// Summed over SS+OS and both tag orderings into the nominal names h_pt2nd_vs_q_eta2nd_<sign>_<trg>_sepr.
// Also booked on the NOMINAL axis ("pT_bins_single_muon", suffix _nomaxis) as a reproduction check
// against the nominal T&P file.
//
// Usage (from Analysis/plotting_codes/trig_effcy/pt80_study/): root -l -b -q 'fill_pp24_tp_pt80.C+'
// =================================================================================================
#include "../../../RDFBasedHistFilling/RDFBasedHistFillingPP.cxx"

constexpr int kPt80NBins = 4;   // log bins 8 -> 80 GeV (D19)

class TpPt80PP : public RDFBasedHistFillingPP {
public:
    explicit TpPt80PP(const std::string& out) : RDFBasedHistFillingPP(24), my_out(out) {}

protected:
    std::string my_out;
    std::map<std::string, std::vector<std::string>> parts;   // summed name -> per-node booked names
    std::vector<TH2D*> summed;

    void SetIOPathsHook() override
    {
        RDFBasedHistFillingPP::SetIOPathsHook();
        output_file = my_out;   // NEVER the nominal T&P hist file
        infile_var1D_json = "/usatlas/u/yuhanguo/workarea/dimuon_codes/Analysis/RDFBasedHistFilling/var1D_pp.json";
        gSystem->mkdir(gSystem->DirName(my_out.c_str()), kTRUE);
        std::cout << "[pt80] input " << input_files.front() << " -> output " << output_file << std::endl;
    }

    void FillHistograms() override
    {
        if (!trigger_effcy_calc || trigger_mode != 1) throw std::runtime_error("pt80: must run in trigger_mode 1");
        if (!apply_fiducial_gap_cut) throw std::runtime_error("pt80: nominal probe gap cut must be on");
        const std::vector<double>& qeta = map_at_checked(hist_binning_map, std::string("eta_bins_trig_effcy"), "pt80: eta_bins_trig_effcy");
        const std::vector<double>& ptn  = map_at_checked(hist_binning_map, std::string("pT_bins_single_muon"), "pt80: pT_bins_single_muon");
        static std::vector<double> pta;
        pta = pms.pT_bins_8;
        std::vector<double> hi;
        pms.fillLogBinningArray(hi, kPt80NBins, 8.0, 80.0);
        pta.insert(pta.end(), hi.begin(), hi.end());   // duplicated 8 GeV edge, as the nominal axis
        std::cout << "[pt80] alternative pT axis:";
        for (double x : pta) std::cout << " " << x;
        std::cout << std::endl;

        for (std::string pair_sign : pair_signs) {
            ROOT::RDF::RNode node = map_at_checked(df_map, "df" + pair_sign, "pt80: df_map");
            if (isTight) node = node.Filter("pair_pass_tight", "tight_tag_and_probe");
            for (std::string mu4sel : {"_mu1passmu4", "_mu2passmu4"}) {
                const std::string i1 = (mu4sel == "_mu1passmu4") ? "1" : "2";
                const std::string i2 = (mu4sel == "_mu1passmu4") ? "2" : "1";
                ROOT::RDF::RNode probe = node.Filter("m" + i1 + ".passmu4")
                    .Define("pt2nd", "m" + i2 + ".pt")
                    .Define("charge2nd", "m" + i2 + ".charge")
                    .Define("eta2nd", "m" + i2 + ".eta")
                    .Define("q_eta2nd", "charge2nd * eta2nd")
                    .Filter(ParamsSet::FiducialGapCutExpr("q_eta2nd"), "probe fiducial gap cut");
                for (std::string sgn : {"_sign1", "_sign2"}) {
                    ROOT::RDF::RNode ps = probe.Filter(sgn == "_sign1" ? "charge2nd > 0" : "charge2nd < 0");
                    for (std::string trg : {"_mu4", "_2mu4"}) {
                        const std::string f = map_at_checked(trig_to_filter_str_map, trg, "pt80: trig_to_filter_str_map");
                        ROOT::RDF::RNode d = (f.empty() ? ps : ps.Filter(f)).Filter("passSeparated");
                        for (auto& [ax, pt] : std::vector<std::pair<std::string, const std::vector<double>*>>{{"", &pta}, {"_nomaxis", &ptn}}) {
                            const std::string sum = "h_pt2nd_vs_q_eta2nd" + sgn + trg + "_sepr" + ax;
                            const std::string n = sum + pair_sign + mu4sel;
                            hist2d_rresultptr_map[n] = d.Histo2D(
                                ROOT::RDF::TH2DModel(n.c_str(), ";q#eta;p_{T} [GeV]", (int)qeta.size() - 1, qeta.data(),
                                                     (int)pt->size() - 1, pt->data()),
                                "q_eta2nd", "pt2nd");
                            parts[sum].push_back(n);
                        }
                    }
                }
            }
        }
        std::cout << "[pt80] booked " << hist2d_rresultptr_map.size() << " histograms" << std::endl;
    }

    void HistPostProcessExtra() override   // sum the parts only (no Pipeline-2 graph/fit post-processing)
    {
        for (const auto& [sum, ns] : parts) {
            TH2D* h = static_cast<TH2D*>(hist2D_map.at(ns.front())->Clone(sum.c_str()));
            h->SetDirectory(nullptr);
            for (size_t i = 1; i < ns.size(); ++i) h->Add(hist2D_map.at(ns[i]));
            summed.push_back(h);
            for (const auto& n : ns) hists_to_not_write.push_back(n);
        }
    }

    void WriteOutputExtra() override
    {
        RDFBasedHistFillingPP::WriteOutputExtra();
        m_outfile->cd();
        for (auto* h : summed) h->Write();
        TNamed("input", input_files.front().c_str()).Write();
        TNamed("working_point", isTight ? "tight" : "medium").Write();
        TNamed("definition",
               "pp24 data T&P single-muon mu4 eps (2mu4 | tag mu4), RDFBasedHistFillingPP::FillHistogramsDimuTrigGivenMu4 "
               "selection, _sepr, per probe charge; summed SS+OS and both tag orderings; pT axis pT_bins_8 + 4 log bins 8-80 GeV "
               "(D19); *_nomaxis = nominal pT axis (reproduction check)").Write();
    }
};

void fill_pp24_tp_pt80(bool tight_WP = true)
{
    const std::string out = std::string("/usatlas/u/yuhanguo/usatlasdata/dimuon_data/pp_2024/trig_eff_pt80_study/")
                          + "tp_pp24_single_mu4_pt80" + (tight_WP ? "" : "_medium_wp") + ".root";
    gSystem->Unlink(out.c_str());
    TpPt80PP pp(out);
    pp.trigger_mode = 1;
    pp.isTight = tight_WP;
    pp.Run();
    std::cout << "[pt80] done -> " << out << std::endl;
}
