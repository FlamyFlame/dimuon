// =================================================================================================
// fill_pp24_tp_qeta002.C  (doc mu4_fine_q_eta_no_dr_scale.md D24, diagnosis only)
//
// pp24 DATA tag-and-probe single-muon mu4 eps (2mu4 | mu4 tag) on a UNIFORM 0.02 q*eta axis over
// [-2.4, 2.4] (nominal filled axis: 0.01 / 0.02 / 0.1) and the NOMINAL pT axis pT_bins_single_muon.
// Selection = RDFBasedHistFillingPP::FillHistogramsDimuTrigGivenMu4 VERBATIM, exactly as
// pt80_study/fill_pp24_tp_pt80.C (which this is a copy of; only the axes differ). Output is a separate file.
//
// Usage (from this directory): root -l -b -q 'fill_pp24_tp_qeta002.C+'
// =================================================================================================
#include "../../../RDFBasedHistFilling/RDFBasedHistFillingPP.cxx"


class TpQEta002PP : public RDFBasedHistFillingPP {
public:
    explicit TpQEta002PP(const std::string& out) : RDFBasedHistFillingPP(24), my_out(out) {}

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
        std::cout << "[qeta002] input " << input_files.front() << " -> output " << output_file << std::endl;
    }

    void FillHistograms() override
    {
        if (!trigger_effcy_calc || trigger_mode != 1) throw std::runtime_error("qeta002: must run in trigger_mode 1");
        if (!apply_fiducial_gap_cut) throw std::runtime_error("qeta002: nominal probe gap cut must be on");
        static std::vector<double> qeta;   // uniform 0.02 over [-2.4, 2.4]
        qeta.clear();
        for (int i = 0; i <= 240; ++i) qeta.push_back(-2.4 + 0.02 * i);
        qeta.back() = 2.4;
        const std::vector<double>& pta = map_at_checked(hist_binning_map, std::string("pT_bins_single_muon"), "qeta002: pT_bins_single_muon");

        for (std::string pair_sign : pair_signs) {
            ROOT::RDF::RNode node = map_at_checked(df_map, "df" + pair_sign, "qeta002: df_map");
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
                        const std::string f = map_at_checked(trig_to_filter_str_map, trg, "qeta002: trig_to_filter_str_map");
                        ROOT::RDF::RNode d = (f.empty() ? ps : ps.Filter(f)).Filter("passSeparated");
                        for (auto& [ax, pt] : std::vector<std::pair<std::string, const std::vector<double>*>>{{"", &pta}}) {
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
        std::cout << "[qeta002] booked " << hist2d_rresultptr_map.size() << " histograms" << std::endl;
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
               "selection, _sepr, per probe charge; summed SS+OS and both tag orderings; nominal pT axis, uniform 0.02 q*eta axis (D24)").Write();
    }
};

void fill_pp24_tp_qeta002(bool tight_WP = true)
{
    const std::string out = std::string("/usatlas/u/yuhanguo/usatlasdata/dimuon_data/pp_2024/trig_eff_qeta002_study/")
                          + "tp_pp24_single_mu4_qeta002" + (tight_WP ? "" : "_medium_wp") + ".root";
    gSystem->Unlink(out.c_str());
    TpQEta002PP pp(out);
    pp.trigger_mode = 1;
    pp.isTight = tight_WP;
    pp.Run();
    std::cout << "[qeta002] done -> " << out << std::endl;
}
