// =================================================================================================
// fill_pbpb_data_pair_eta_smoothness.C
//
// Pb+Pb DATA fine-eta^pair target D_k of the HIJING-overlay reco-eff split closure's "rw" prior
// (fill_overlay_fullsim_reco_eff_split_closure.C; user decision D6, 2026-11-12): RECO eta^pair of Pb+Pb data in the
// FINE 0.1 bins (PairEtaFineSmoothnessBins), the Pb+Pb CROSSX signal selection, per FCal centrality bin of the
// crossx binning (PbPbBaseClass "default" = the overlay's ctr_bin binning), per coarse pair-pT panel
// (PairRecoEffRecoBinnedEvaluator::PtEdges()), weighted with the CURRENT Pb+Pb crossx per-pair trigger weight w_trig;
// years PbPbRwYears() = 2023+2024+2025+2026 SUMMED by combine_pbpb_data_pair_eta_smoothness().
//
// !! REVISIT once the Pb+Pb trigger efficiencies are finalized (user, 2026-11-12): D_k is filled with w_trig as the
// crossx applies it TODAY (RDFBasedHistFillingData::EvaluateSingleMuonEffcy fits, OR logic eps1+eps2-eps1*eps2). !!
//
// MECHANISM (mirrors fill_pp24_data_pair_eta_smoothness.C, and goes one step further: NO cut is retyped): a subclass of
// RDFBasedHistFillingPbPb, configured exactly as run_crossx_hist_filling_pbpb<yy>.sh (trigger_mode = 1,
// mu4_nominal_pbpb_NO_trig_calc = true, mindR_trig = 0.02 -> the V1 _single_mu4_mindR_0_02 ntuple; isTight nominal).
// It overrides ONLY
//   * SetIOPathsHook  -> after the parent's, redirect output_file to THIS file (the base InitOutput RECREATEs
//                        output_file, so this is what keeps the crossx hist file untouched) and make the var1D json absolute;
//   * FillHistograms  -> call the parent's OWN RDFBasedHistFillingPbPb::FillHistogramsCrossx() (WP filter
//                        pair_pass_tight, centrality acceptance, signal_cuts, w_trig chain), DROP every histogram it booked
//                        (never filled, never written), and book this file's histograms on its df_map
//                        "df_single_b_crossx_weighted" node (= df_with_trig + weights), with the crossx's own per-centrality
//                        filter string (avg_centrality >= lo && avg_centrality < hi).
// Weights: counts = 1; raw = weight; trig = weight * w_trig. NO luminosity factor: the combined Pb+Pb crossx is
// lumi-combined as sum N / sum L (RDFBasedHistFillingPbPb.cxx, weight_for_dsigma_trig_corr comment), so the year sum of
// weight * w_trig has the combined spectrum's shape; only the shape of D_k inside each coarse eta^pair cell is used.
// No reco-efficiency weight (D_k is the RECO-level target of the reweighted MC reco numerator).
//
// Outputs (pbpb_pair_eta_smoothness_common.h): PbPbRwYearFile(yy, wp) per year, PbPbRwCombinedFile(wp) summed, in
// /usatlas/u/yuhanguo/usatlasdata/dimuon_data/pbpb_combined_reco_eff_rw/ (beside, never inside, the per-year crossx dirs).
// Histograms h_pair_eta_fine_<w>_ctr<lo>_<hi>[_pt<k>], w in {counts, raw, trig}; the combined file also keeps each
// year's copy with suffix _y<yy>.
//
// Usage (from Analysis/plotting_codes/reco_effcy/reco_binned/; ONE year per process -- the trigger-eff TF1 map is
// process-static, RDFBasedHistFillingPbPb::OpenEffcyPtFitFile returns early once loaded):
//   for y in 23 24 25 26; do root -l -b -q "fill_pbpb_data_pair_eta_smoothness.C+($y,true)"; done
//   root -l -b -q -e '.L fill_pbpb_data_pair_eta_smoothness.C+' -e 'combine_pbpb_data_pair_eta_smoothness(true)'
//   (Medium: false; test: last argument out_dir = a scratch dir, never in usatlasdata)
// =================================================================================================
#include "../../../RDFBasedHistFilling/RDFBasedHistFillingPbPb.cxx"
#include "pbpb_pair_eta_smoothness_common.h"
#include "../../../MuonObjectsParamsAndHelpers/PbPbRecoEffNtrkBins.h"

class PairEtaSmoothnessPbPb : public RDFBasedHistFillingPbPb {
public:
    PairEtaSmoothnessPbPb(int year, const std::string& out) : RDFBasedHistFillingPbPb(year), my_out(out) {}

protected:
    std::string my_out;

    void SetIOPathsHook() override
    {
        RDFBasedHistFillingPbPb::SetIOPathsHook();
        output_file = my_out;   // NEVER the crossx hist file
        infile_var1D_json = "/usatlas/u/yuhanguo/workarea/dimuon_codes/Analysis/RDFBasedHistFilling/var1D_pbpb.json";
        gSystem->mkdir(gSystem->DirName(my_out.c_str()), kTRUE);
        std::cout << "[pbpb smoothness] input " << input_files.front() << " -> output " << output_file << std::endl;
    }

    void FillHistograms() override
    {
        if (trigger_effcy_calc) throw std::runtime_error("pbpb smoothness: must run in the crossx mode (mu4_nominal_pbpb_NO_trig_calc)");
        if (low_mass_template_calc || ss_subtr_crossx) throw std::runtime_error("pbpb smoothness: nominal crossx pass only");
        RDFBasedHistFillingPbPb::FillHistogramsCrossx();   // the crossx selection + weight chain, booked lazily
        hist1d_rresultptr_map.clear();                     // drop the crossx histograms: never run, never written
        hist2d_rresultptr_map.clear();
        hist3d_rresultptr_map.clear();
        ROOT::RDF::RNode df = map_at_checked(df_map, "df_single_b_crossx_weighted", "pbpb smoothness: df_single_b_crossx_weighted")
            .Define("rwt_raw", "weight")
            .Define("rwt_trig", "weight * w_trig");

        const std::vector<double> fine = PairEtaFineSmoothnessBins();
        const std::vector<double> ept = PairRecoEffRecoBinnedEvaluator::PtEdges();
        const std::vector<std::pair<std::string, std::string>> weights = {{"counts", ""}, {"raw", "rwt_raw"}, {"trig", "rwt_trig"}};
        auto book = [&](ROOT::RDF::RNode d, const std::string& tag) {
            for (const auto& w : weights) {
                const std::string n = "h_pair_eta_fine_" + w.first + tag;
                ROOT::RDF::TH1DModel m(n.c_str(), ";#eta^{pair};", (int)fine.size() - 1, fine.data());
                hist1d_rresultptr_map[n] = w.second.empty() ? d.Histo1D(m, "pair_eta") : d.Histo1D(m, "pair_eta", w.second);
            }
        };
        std::string ctr_list;
        for (int ictr = 0; ictr < nCtrBins; ++ictr) {
            const int lo = ctr_bin_edges.at(ictr), hi = ctr_bin_edges.at(ictr + 1);
            // == FillHistogramsCrossx's per-centrality ctr_filter
            const std::string ctr_filter = "avg_centrality >= " + std::to_string(lo) + " && avg_centrality < " + std::to_string(hi);
            const std::string ctr = Form("_ctr%d_%d", lo, hi);
            ctr_list += (ctr_list.empty() ? "" : ",") + ctr.substr(1);
            ROOT::RDF::RNode dc = df.Filter(ctr_filter);
            book(dc, ctr);
            for (size_t k = 0; k + 1 < ept.size(); ++k)   // [lo, hi) panels; reco pT above the top edge is in no panel
                book(dc.Filter(Form("pair_pt >= %.10g && pair_pt < %.10g", ept[k], ept[k + 1])), ctr + Form("_pt%zu", k));
        }
        my_ctr_list = ctr_list;
        // N_trk^{HI Tight} event classes of the Pb+Pb reco efficiency (PbPbRecoEffNtrkBins.h; docs/tracking/pbpb_reco_eff_ntrk_binning.md
        // §6): the same crossx node (its FCal 0-80 % centrality acceptance included), pair-level ntrk_HItight in [lo, hi).
        std::string ntrk_list;
        for (int k = 0; k < PbPbRecoEffNtrk::NBins(); ++k) {
            const std::string tag = PbPbRecoEffNtrk::Tag(k);
            ntrk_list += (ntrk_list.empty() ? "" : ",") + tag.substr(1);
            ROOT::RDF::RNode dn = df.Filter("ntrk_HItight >= " + std::to_string(PbPbRecoEffNtrk::Lo(k)) + " && ntrk_HItight < "
                                            + std::to_string(PbPbRecoEffNtrk::Hi(k)));
            book(dn, tag);
            for (size_t j = 0; j + 1 < ept.size(); ++j)
                book(dn.Filter(Form("pair_pt >= %.10g && pair_pt < %.10g", ept[j], ept[j + 1])), tag + Form("_pt%zu", j));
        }
        my_ntrk_list = ntrk_list;
        std::cout << "[pbpb smoothness] booked " << hist1d_rresultptr_map.size() << " histograms, centrality bins " << ctr_list << std::endl;
    }

    void WriteOutputExtra() override
    {
        RDFBasedHistFillingPbPb::WriteOutputExtra();
        m_outfile->cd();
        TNamed("input", input_files.front().c_str()).Write();
        TNamed("working_point", isTight ? "tight" : "medium").Write();
        TNamed("centrality_bins", my_ctr_list.c_str()).Write();
        TNamed("ntrk_bins", my_ntrk_list.c_str()).Write();
        TNamed("definition",
               ("Pb+Pb 20" + std::to_string(run_year) + " single_mu4 data, RDFBasedHistFillingPbPb::FillHistogramsCrossx selection "
                "(WP filter, centrality acceptance, signal_cuts) node df_single_b_crossx_weighted; counts / raw = weight / "
                "trig = weight*w_trig (CURRENT crossx trigger weight; revisit when the Pb+Pb trigger efficiencies are final); "
                "no lumi factor, no reco weight; eta^pair in pair_eta_fine_smoothness; per crossx centrality bin AND per N_trk^HI-Tight class (PbPbRecoEffNtrkBins.h), and coarse pair-pT "
                "panel; target of the overlay reco-eff split closure rw prior (D6 2026-11-12)").c_str()).Write();
    }

    std::string my_ctr_list, my_ntrk_list;
};

void fill_pbpb_data_pair_eta_smoothness(int year, bool tight_WP = true, std::string out_dir = "")
{
    const std::string out = PbPbRwYearFile(year, tight_WP, out_dir);
    if (!gSystem->AccessPathName(out.c_str()))
        std::cout << "[pbpb smoothness] NOTE: overwriting this macro's own previous output " << out << std::endl;
    PairEtaSmoothnessPbPb pbpb(year, out);
    pbpb.trigger_mode = 1;                       // == run_crossx_hist_filling_pbpb<yy>.sh
    pbpb.mu4_nominal_pbpb_NO_trig_calc = true;
    pbpb.mindR_trig = 0.02;
    pbpb.isTight = tight_WP;
    pbpb.Run();
    std::cout << "[pbpb smoothness] done -> " << out << std::endl;
}

// Sums the per-year files of PbPbRwYears() into PbPbRwCombinedFile. THROWS if a year is missing (the target is defined
// as the 4-year sum, D6) or if the years disagree on WP / centrality bins / histogram set.
void combine_pbpb_data_pair_eta_smoothness(bool tight_WP = true, std::string out_dir = "")
{
    std::map<std::string, TH1D*> sum;
    std::vector<TH1D*> per_year;
    std::string ctr_ref, ntrk_ref, inputs;
    for (int y : PbPbRwYears()) {
        const std::string fn = PbPbRwYearFile(y, tight_WP, out_dir);
        std::unique_ptr<TFile> f(TFile::Open(fn.c_str(), "READ"));
        if (!f || f->IsZombie()) throw std::runtime_error("combine: missing year file " + fn);
        auto* wpn = (TNamed*)f->Get("working_point");
        auto* ctn = (TNamed*)f->Get("centrality_bins");
        if (!wpn || std::string(wpn->GetTitle()) != (tight_WP ? "tight" : "medium")) throw std::runtime_error("combine: WP mismatch in " + fn);
        if (!ctn) throw std::runtime_error("combine: no centrality_bins in " + fn);
        if (ctr_ref.empty()) ctr_ref = ctn->GetTitle();
        else if (ctr_ref != ctn->GetTitle()) throw std::runtime_error("combine: centrality bins differ in " + fn);
        auto* ntn = (TNamed*)f->Get("ntrk_bins");
        if (!ntn) throw std::runtime_error("combine: no ntrk_bins in " + fn + " (filled before 2026-12-07) -- refill the year");
        if (ntrk_ref.empty()) ntrk_ref = ntn->GetTitle();
        else if (ntrk_ref != ntn->GetTitle()) throw std::runtime_error("combine: ntrk bins differ in " + fn);
        inputs += (inputs.empty() ? "" : ";") + fn;
        int n = 0;
        for (auto* k : *f->GetListOfKeys()) {
            const std::string name = k->GetName();
            if (name.rfind("h_pair_eta_fine_", 0) != 0) continue;
            auto* h = dynamic_cast<TH1D*>(f->Get(name.c_str()));
            if (!h) continue;
            ++n;
            auto* c = (TH1D*)h->Clone((name + "_y" + std::to_string(y)).c_str());
            c->SetDirectory(nullptr);
            per_year.push_back(c);
            auto it = sum.find(name);
            if (it == sum.end()) { auto* s = (TH1D*)h->Clone(name.c_str()); s->SetDirectory(nullptr); sum[name] = s; }
            else it->second->Add(h);
        }
        if (n != (int)sum.size()) throw std::runtime_error("combine: histogram set of " + fn + " differs from the previous years");
        std::cout << "[combine] 20" << y << ": " << n << " histograms from " << fn << std::endl;
    }
    const std::string out = PbPbRwCombinedFile(tight_WP, out_dir);
    gSystem->mkdir(gSystem->DirName(out.c_str()), kTRUE);
    TFile fo(out.c_str(), "RECREATE");
    for (auto& kv : sum) kv.second->Write();
    for (auto* h : per_year) h->Write();
    TNamed("inputs", inputs.c_str()).Write();
    TNamed("working_point", tight_WP ? "tight" : "medium").Write();
    TNamed("centrality_bins", ctr_ref.c_str()).Write();
    TNamed("ntrk_bins", ntrk_ref.c_str()).Write();
    TNamed("definition", "sum over Pb+Pb data years of h_pair_eta_fine_<w>_{ctr<lo>_<hi>,ntrk<lo>_<hi>}[_pt<k>] (fill_pbpb_data_pair_eta_smoothness.C; "
                         "crossx selection, trig = weight*w_trig with the CURRENT trigger weight -- revisit when the Pb+Pb trigger "
                         "efficiencies are final); _y<yy> = per-year copies; D6 2026-11-12").Write();
    fo.Close();
    std::cout << "[combine] done -> " << out << std::endl;
}
