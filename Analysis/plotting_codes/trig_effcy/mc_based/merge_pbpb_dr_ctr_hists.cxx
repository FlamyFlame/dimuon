// merge_pbpb_dr_ctr_hists.cxx
//
// D18 (user 2026-11-23, docs/tracking/pbpb_overlay_full_efficiencies.md): the Step-3 / Step-4 histogram file of a MERGED
// centrality unit of the Pb+Pb HIJING-overlay FULL production (0-10 %, 20-80 %, 0-80 %: DrCorrPbPbCtrGroupDefs), as the SUM of
// its member classes' files (FillMCTrigEffHists, one per "default" class). Every histogram of those files is a weighted SUM
// over pairs (num = Sum w/eps.., denom = Sum w, errA/errB/covP/covQ = the conditional-error sums), so the sum over classes is
// exactly the file a fill of the merged range would give WHILE each member keeps its OWN single-muon eps in its inverse weight
// (the eps are centrality-binned; a re-fill of the merged range would need one eps for the whole range, which does not exist).
// The ratio is formed only downstream, from the summed num / denom (dr_correction_ratio.h).
// Non-histogram objects (TNamed provenance tokens: binning space, mu4 eps form, forward exclusion) must be IDENTICAL in every
// member -- otherwise the members were filled with different procedures and summing them is meaningless -> THROW.
//
// Usage (from plotting_codes/trig_effcy/mc_based/):
//   root -l -b -q 'merge_pbpb_dr_ctr_hists.cxx+(6, 3)'     // unit 6 = 0-10 %, Step 3
// Output: DrCorrHistFile(<unit>, wp, "_step<N>") -- i.e. mc_trig_eff_hists_hijing_overlay_pbpb24_full_ctr<lo>_<hi>_step<N>.root
#include <iostream>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include <TFile.h>
#include <TH1.h>
#include <TKey.h>
#include <TNamed.h>
#include <TSystem.h>

#include "dr_correction_sample_cfg.h"

void merge_pbpb_dr_ctr_hists(int ctr_unit, int step, bool use_tight_wp = true, int overlay_year = 24)
{
    if (step != 3 && step != 4) throw std::invalid_argument("merge_pbpb_dr_ctr_hists: step must be 3 or 4");
    const DrCorrSample u = GetDrCorrSampleCtrUnit("overlay", use_tight_wp, overlay_year, ctr_unit);
    if (u.ctr_members.size() < 2)
        throw std::invalid_argument("merge_pbpb_dr_ctr_hists: unit " + std::to_string(ctr_unit) + " is a single class, not a merged group");
    const std::string variant = MCTrigEffPairPt::FileSuffix() + "_step" + std::to_string(step);
    const std::string out = DrCorrHistFile(u, use_tight_wp, variant);
    std::cout << "merge_pbpb_dr_ctr_hists: Step " << step << ", " << u.ctr_lo << "-" << u.ctr_hi << " % <- classes";
    for (int m : u.ctr_members) std::cout << " " << m;
    std::cout << std::endl;

    std::map<std::string, std::unique_ptr<TH1>> sum;       // histograms, summed
    std::map<std::string, std::string> named;              // TNamed name -> title (must agree)
    std::vector<std::string> order;
    bool first = true;
    for (int m : u.ctr_members) {
        const DrCorrSample c = GetDrCorrSample("overlay", use_tight_wp, overlay_year, m);
        const std::string in = DrCorrHistFile(c, use_tight_wp, variant);
        std::unique_ptr<TFile> f(TFile::Open(in.c_str(), "READ"));
        if (!f || f->IsZombie()) throw std::runtime_error("merge_pbpb_dr_ctr_hists: cannot open " + in);
        std::map<std::string, bool> seen;
        for (auto* ko : *f->GetListOfKeys()) {
            auto* k = static_cast<TKey*>(ko);
            const std::string nm = k->GetName();
            if (seen[nm]) throw std::runtime_error("merge_pbpb_dr_ctr_hists: duplicate key " + nm + " (cycles) in " + in);
            seen[nm] = true;
            TObject* o = k->ReadObj();
            if (auto* h = dynamic_cast<TH1*>(o)) {
                if (first) {
                    auto* c2 = static_cast<TH1*>(h->Clone(nm.c_str()));
                    c2->SetDirectory(nullptr);
                    if (!c2->GetSumw2N()) c2->Sumw2();
                    sum[nm].reset(c2);
                    order.push_back(nm);
                } else {
                    auto it = sum.find(nm);
                    if (it == sum.end()) throw std::runtime_error("merge_pbpb_dr_ctr_hists: " + nm + " in " + in + " but not in the first member");
                    if (!it->second->Add(h)) throw std::runtime_error("merge_pbpb_dr_ctr_hists: incompatible binning for " + nm + " in " + in);
                }
                delete o;
            } else if (auto* t = dynamic_cast<TNamed*>(o); t && std::string(o->ClassName()) == "TNamed") {
                if (first) { named[nm] = t->GetTitle(); order.push_back(nm); }
                else if (!named.count(nm) || named[nm] != t->GetTitle())
                    throw std::runtime_error("merge_pbpb_dr_ctr_hists: provenance token " + nm + " = '" + t->GetTitle() + "' in " + in
                                             + " differs from the first member ('" + (named.count(nm) ? named[nm] : std::string("absent"))
                                             + "') -- the classes were filled with different procedures");
                delete o;
            } else {
                throw std::runtime_error("merge_pbpb_dr_ctr_hists: object " + nm + " of class " + o->ClassName() + " in " + in
                                         + " -- unknown how to merge it");
            }
        }
        if (!first && seen.size() != order.size())
            throw std::runtime_error("merge_pbpb_dr_ctr_hists: " + in + " has " + std::to_string(seen.size()) + " objects, the first member "
                                     + std::to_string(order.size()));
        std::cout << "  + " << in << std::endl;
        first = false;
    }
    gSystem->mkdir(gSystem->DirName(out.c_str()), kTRUE);
    TFile fo(out.c_str(), "RECREATE");
    if (fo.IsZombie()) throw std::runtime_error("merge_pbpb_dr_ctr_hists: cannot write " + out);
    for (const auto& nm : order) {
        if (sum.count(nm)) sum[nm]->Write(nm.c_str());
        else TNamed(nm.c_str(), named[nm].c_str()).Write();
    }
    std::string mem;
    for (int m : u.ctr_members) mem += (mem.empty() ? "" : ",") + std::to_string(m);
    TNamed("d18_merged_ctr_classes", mem.c_str()).Write();
    fo.Close();
    std::cout << "  -> " << out << " (" << sum.size() << " histograms summed, " << named.size() << " tokens checked)" << std::endl;
}
