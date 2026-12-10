// Overlay FULL MC mu4 single-muon fits for the opt-in ΔR-chain variant MCTRIGEFF_MU4_SINGLES_VARIANT
// (docs/tracking/pbpb_mu4_fullpt_monotonic_fit.md step 6, USER 2026-12-10).
// Per centrality class k (the 6 crossx classes): copy the NOMINAL production file
//   <overlay FULL>/mc_trig_eff/singles_fits/single_mu_effcy_pT_fit_mc_<label>_ctr<lo>_<hi>.root
// object by object into the VARIANT tree (DrCorrSinglesFitFile under the env = <overlay FULL>/mu4_singles_variants/<v>/mc_trig_eff/
// singles_fits/, same basename), replacing ONLY the fitted TF1s f_mc_pt_vs_q_eta_<chg>_<q·η> by the class curve of the joint full-pT
// fit <overlay FULL>/mc_trig_eff/singles_fits/fullpt_mono/single_mu_effcy_pT_fit_iso_<v>.root (fit_pbpb_mu4_ctr_fullpt_mono.cxx).
// Graphs, exclusion graphs, ratio maps and stamps stay the nominal ones. Guards (throw): the fit file's sample/method stamps; the
// fitted points of the joint fit identical to the production graph (same measurement); identical formula string and range (the
// consumers evaluate the same TF1 form); one-to-one unit coverage. Nominal files are only READ.
// Usage: MCTRIGEFF_MU4_SINGLES_VARIANT=fp_D_l8_w2_d03 root -l -b -q 'make_mc_mu4_singles_variant_files.cxx+'
#include "../mc_based/dr_correction_sample_cfg.h"
#include <TFile.h>
#include <TF1.h>
#include <TKey.h>
#include <TNamed.h>
#include <TGraphAsymmErrors.h>
#include <TSystem.h>
#include <cmath>
#include <iostream>
#include <memory>
#include <stdexcept>

void make_mc_mu4_singles_variant_files()
{
    const std::string v = DrCorrMu4SinglesVariant();
    if (v.empty()) throw std::runtime_error("make_mc_mu4_singles_variant_files: set MCTRIGEFF_MU4_SINGLES_VARIANT");
    const bool kTight = true;
    const DrCorrSample s0 = GetDrCorrSample("overlay", kTight, 24, 0);
    const std::string src = FullSimMCTrigEffSinglesFitDir(s0.sample_dir) + "fullpt_mono/single_mu_effcy_pT_fit_iso_" + v + ".root";
    std::unique_ptr<TFile> fj(TFile::Open(src.c_str(), "READ"));
    if (!fj || fj->IsZombie()) throw std::runtime_error("cannot open " + src);
    auto stamp = [&](const char* k) { auto* n = dynamic_cast<TNamed*>(fj->Get(k)); if (!n) throw std::runtime_error(src + " has no " + k); return std::string(n->GetTitle()); };
    if (stamp("sample") != "mc" || stamp("iso_method") != v) throw std::runtime_error(src + ": not the MC fit of " + v);
    const std::string formula = stamp("iso_formula");
    const std::vector<std::string> chg = {"muplus", "muminus"}, sgn = {"sign1", "sign2"};   // sign1 = mu+, sign2 = mu- (verified on the points)
    for (int k = 0; k < 6; ++k) {
        const DrCorrSample s = GetDrCorrSample("overlay", kTight, 24, k);
        const std::string nom = FullSimMCSinglesFitFile(s.sample_dir, s.mc_label + s.ctr_file_suffix, "", DrCorrWpSuffix(kTight) + MCTrigEffBinning::FileSuffix());
        const std::string out = DrCorrSinglesFitFile(s, kTight);
        if (out == nom || out.find("/mu4_singles_variants/" + v + "/") == std::string::npos) throw std::runtime_error("variant path is not separate: " + out);
        std::unique_ptr<TFile> fn(TFile::Open(nom.c_str(), "READ"));
        if (!fn || fn->IsZombie()) throw std::runtime_error("cannot open " + nom);
        gSystem->mkdir(out.substr(0, out.rfind('/')).c_str(), true);
        std::unique_ptr<TFile> fo(TFile::Open(out.c_str(), "RECREATE"));
        int nrep = 0, nother = 0;
        double maxdev = 0;
        for (auto* ko : *fn->GetListOfKeys()) {
            const std::string nm = ko->GetName();
            TObject* o = fn->Get(nm.c_str());
            if (auto* f = dynamic_cast<TF1*>(o)) {
                const std::string pre = "f_mc_pt_vs_q_eta_";
                if (nm.rfind(pre, 0) != 0) throw std::runtime_error("unexpected TF1 " + nm);
                const std::string rest = nm.substr(pre.size());
                int ic = rest.rfind("muplus_", 0) == 0 ? 0 : rest.rfind("muminus_", 0) == 0 ? 1 : -1;
                if (ic < 0) throw std::runtime_error("cannot parse charge of " + nm);
                const std::string sfx = rest.substr(chg[ic].size() + 1);
                const std::string jb = "pt2nd_vs_q_eta2nd" + s.ctr_tag + "_" + sgn[ic] + "_2mu4_sepr_py_" + sfx + "_divided";
                auto* fjf = dynamic_cast<TF1*>(fj->Get(("f_" + jb).c_str()));
                auto* gj = dynamic_cast<TGraphAsymmErrors*>(fj->Get(("g_" + jb).c_str()));
                auto* gn = dynamic_cast<TGraphAsymmErrors*>(fn->Get(("g_mc_pt_vs_q_eta_" + rest).c_str()));
                if (!fjf || !gj || !gn) throw std::runtime_error("missing joint-fit / production object for " + nm);
                if (gj->GetN() != gn->GetN()) throw std::runtime_error("point count differs: " + nm);
                for (int i = 0; i < gn->GetN(); ++i)
                    if (gj->GetX()[i] != gn->GetX()[i] || gj->GetY()[i] != gn->GetY()[i] || gj->GetErrorYlow(i) != gn->GetErrorYlow(i)
                        || gj->GetErrorYhigh(i) != gn->GetErrorYhigh(i))
                        throw std::runtime_error("joint-fit points differ from the production graph: " + nm);
                if (std::string(fjf->GetTitle()) != formula || std::string(f->GetTitle()) != formula)
                    throw std::runtime_error("formula differs: " + nm);
                if (fjf->GetXmin() != f->GetXmin() || fjf->GetXmax() != f->GetXmax()) throw std::runtime_error("range differs: " + nm);
                auto* c = static_cast<TF1*>(fjf->Clone(nm.c_str()));
                for (double x = 5; x < 60; x += 1) maxdev = std::max(maxdev, std::fabs(c->Eval(x) - f->Eval(x)));
                fo->cd(); c->Write(nm.c_str());
                ++nrep;
            } else {
                fo->cd(); o->Write(nm.c_str());
                ++nother;
            }
        }
        if (nrep != 88) throw std::runtime_error("expected 88 fitted units per class, replaced " + std::to_string(nrep));
        fo->cd();
        TNamed("mu4_singles_variant", v.c_str()).Write();
        TNamed("mu4_singles_variant_source", src.c_str()).Write();
        TNamed("mu4_singles_variant_nominal_copy", nom.c_str()).Write();
        fo->Close();
        std::cout << "ctr" << s.ctr_lo << "_" << s.ctr_hi << ": " << nrep << " TF1 replaced, " << nother << " objects copied, max |Δε| (5-60 GeV) vs nominal "
                  << maxdev << " -> " << out << std::endl;
    }
}
