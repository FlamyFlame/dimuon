// =================================================================================================
// fill_pp24_tp_tag_gap_variants.C
//
// pp24 DATA tag-and-probe single-muon mu4 efficiency (the 2mu4-given-mu4 eps^nc of Pipeline 2) in two
// detector-gap variants, ONE event loop (docs/tracking/pair_eta_w_shape_reco_eff_closure.md, 2026-10-19 (c)).
// Diagnosis.
//   probe    = NOMINAL (round 8): ParamsSet::single_mu_fiducial_gap_cuts on the PROBE only.
//   tagprobe = the same windows on the TAG as well (pairs with either muon in a gap are dropped).
//
// MECHANISM (== fill_pp24_data_sf_decomposition.C): subclass of RDFBasedHistFillingPP in trigger_mode 1,
// reusing its input (the single_mu4 _res_cut_v2 ntuple), df_ss/df_op and columns. The T&P selection is
// RDFBasedHistFillingPP::FillHistogramsDimuTrigGivenMu4 VERBATIM (Tight pair filter, tag = m<i>.passmu4
// for both orderings, probe = the other muon, probe gap cut, passSeparated; den = "_mu4" (no extra
// filter), num = "_2mu4" (pass2mu4)); only the tag gap cut is added for the tagprobe variant.
// Summed over SS+OS, both tag orderings and both probe charges (q*eta already folds the charge).
// Axes: q*eta = hist_binning_map "eta_bins_trig_effcy" (the T&P fine axis);
//   pT = ParamsSet::single_mu_pt_coarse_bins (the canonical coarse single-muon axis), and
//   pT = "pT_bins_single_muon" (nominal axis; reproduction check vs the nominal T&P file).
//
// Usage (from Analysis/plotting_codes/trig_effcy/tag_gap_study/):
//   root -l -b -q 'fill_pp24_tp_tag_gap_variants.C+'
// =================================================================================================
#include "../../../RDFBasedHistFilling/RDFBasedHistFillingPP.cxx"

class TagGapVariantsPP : public RDFBasedHistFillingPP {
public:
    explicit TagGapVariantsPP(const std::string& out) : RDFBasedHistFillingPP(24), my_out(out) {}

protected:
    std::string my_out;
    std::map<std::string, std::vector<std::string>> parts;   // summed name -> per-node booked names

    void SetIOPathsHook() override
    {
        RDFBasedHistFillingPP::SetIOPathsHook();
        output_file = my_out;   // NEVER the nominal T&P hist file
        infile_var1D_json = "/usatlas/u/yuhanguo/workarea/dimuon_codes/Analysis/RDFBasedHistFilling/var1D_pp.json";
        gSystem->mkdir(gSystem->DirName(my_out.c_str()), kTRUE);
        std::cout << "[taggap] input " << input_files.front() << " -> output " << output_file << std::endl;
    }

    void FillHistograms() override
    {
        if (!trigger_effcy_calc || trigger_mode != 1) throw std::runtime_error("taggap: must run in trigger_mode 1");
        if (!apply_fiducial_gap_cut) throw std::runtime_error("taggap: nominal probe gap cut must be on");
        const std::vector<double>& qeta = map_at_checked(hist_binning_map, std::string("eta_bins_trig_effcy"), "taggap: eta_bins_trig_effcy");
        const std::vector<double>& ptn  = map_at_checked(hist_binning_map, std::string("pT_bins_single_muon"), "taggap: pT_bins_single_muon");
        const std::vector<double>& ptc  = pms.single_mu_pt_coarse_bins;
        const std::string gap_probe = ParamsSet::FiducialGapCutExpr("q_eta2nd");
        const std::string gap_tag   = ParamsSet::FiducialGapCutExpr("q_eta1st");
        std::cout << "[taggap] probe gap cut: " << gap_probe << "\n[taggap] tag gap cut: " << gap_tag << std::endl;

        for (std::string pair_sign : pair_signs) {
            ROOT::RDF::RNode node = map_at_checked(df_map, "df" + pair_sign, "taggap: df_map");
            if (isTight) node = node.Filter("pair_pass_tight", "tight_tag_and_probe");
            for (std::string mu4sel : {"_mu1passmu4", "_mu2passmu4"}) {
                const std::string i1 = (mu4sel == "_mu1passmu4") ? "1" : "2";
                const std::string i2 = (mu4sel == "_mu1passmu4") ? "2" : "1";
                ROOT::RDF::RNode probe = node.Filter("m" + i1 + ".passmu4")
                    .Define("pt2nd", "m" + i2 + ".pt")
                    .Define("q_eta2nd", "m" + i2 + ".charge * m" + i2 + ".eta")
                    .Define("q_eta1st", "m" + i1 + ".charge * m" + i1 + ".eta")
                    .Filter(gap_probe, "probe fiducial gap cut")
                    .Filter("passSeparated");
                ROOT::RDF::RNode tagprobe = probe.Filter(gap_tag, "tag fiducial gap cut");
                for (auto& [var, d] : std::vector<std::pair<std::string, ROOT::RDF::RNode>>{{"probe", probe}, {"tagprobe", tagprobe}}) {
                    for (auto& [lvl, dd] : std::vector<std::pair<std::string, ROOT::RDF::RNode>>{{"den", d}, {"num", d.Filter("pass2mu4")}}) {
                        for (auto& [ax, pt] : std::vector<std::pair<std::string, const std::vector<double>*>>{{"ptcoarse", &ptc}, {"ptnom", &ptn}}) {
                            const std::string sum = "h_" + var + "_" + lvl + "_" + ax;
                            const std::string n = sum + pair_sign + mu4sel;
                            hist2d_rresultptr_map[n] = dd.Histo2D(
                                ROOT::RDF::TH2DModel(n.c_str(), ";q#eta;p_{T} [GeV]", (int)qeta.size() - 1, qeta.data(),
                                                     (int)pt->size() - 1, pt->data()),
                                "q_eta2nd", "pt2nd");
                            parts[sum].push_back(n);
                        }
                    }
                }
            }
        }
        std::cout << "[taggap] booked " << hist2d_rresultptr_map.size() << " histograms" << std::endl;
    }

    void HistPostProcessExtra() override   // no Pipeline-2 graph/fit post-processing: sum the parts only
    {
        for (const auto& [sum, ns] : parts) {
            TH2D* h = static_cast<TH2D*>(hist2D_map.at(ns.front())->Clone(sum.c_str()));
            h->SetDirectory(nullptr);
            for (size_t i = 1; i < ns.size(); ++i) h->Add(hist2D_map.at(ns[i]));
            summed.push_back(h);
            for (const auto& n : ns) hists_to_not_write.push_back(n);
        }
    }
    std::vector<TH2D*> summed;

    void WriteOutputExtra() override
    {
        RDFBasedHistFillingPP::WriteOutputExtra();
        m_outfile->cd();
        for (auto* h : summed) h->Write();
        TNamed("input", input_files.front().c_str()).Write();
        TNamed("working_point", isTight ? "tight" : "medium").Write();
        TNamed("definition",
               "pp24 data T&P single-muon mu4 eps (2mu4 | tag mu4), RDFBasedHistFillingPP::FillHistogramsDimuTrigGivenMu4 "
               "selection, _sepr; summed SS+OS, both tag orderings, both probe charges; probe = probe-only gap cut (nominal), "
               "tagprobe = + tag gap cut (ParamsSet::single_mu_fiducial_gap_cuts)").Write();
    }
};

void fill_pp24_tp_tag_gap_variants(bool tight_WP = true)
{
    const std::string out = std::string("/usatlas/u/yuhanguo/usatlasdata/dimuon_data/pp_2024/trig_eff_tag_gap_study/")
                          + "tp_tag_gap_variants_pp24_single_mu4" + (tight_WP ? "" : "_medium_wp") + ".root";
    gSystem->Unlink(out.c_str());
    TagGapVariantsPP pp(out);
    pp.trigger_mode = 1;
    pp.isTight = tight_WP;
    pp.Run();
    std::cout << "[taggap] done -> " << out << std::endl;
}
