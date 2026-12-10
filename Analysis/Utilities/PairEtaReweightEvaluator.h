#ifndef PAIR_ETA_REWEIGHT_EVALUATOR_H
#define PAIR_ETA_REWEIGHT_EVALUATOR_H
// =================================================================================================
// PairEtaReweightEvaluator -- the data-driven TRUTH eta^pair weight of the pp24 Pythia fullsim, applied per pair to the
// numerator AND the denominator of the reco efficiency (docs/tracking/pp_reco_eff_pair_eta_reweighting.md §2, D10).
// Producer: plotting_codes/reco_effcy/reco_binned/build_pp24_pair_eta_reweight.cxx.
//
//   w(pT^truth, eta^truth) = weight of pT GROUP g (pair_pt_coarse_bins, upper bins merged; edges stored in the file),
//   evaluated at the pair's TRUTH eta^pair. Per group the file holds ONE of two forms:
//     "bin_linear": w = p0_i + p1_i * eta inside fine eta^pair bin i (0.1 axis): gap bins p1 = 0 (raw merged ratio),
//                   plateau bins the pol0/pol1 fit of their (sub-)plateau            -> version rw_smooth (all groups),
//                                                                                        rw_interp (groups > 25.8 GeV)
//     "graph":      w = linear interpolation in eta^pair between the raw merged data/MC points (x = M-weighted mean
//                   eta^pair of each point), CONSTANT beyond the first / last point -> version rw_interp (9-25.8 GeV)
//     "graph" is also the form of version rw_pspline (STUDY, reweighting doc R10): the penalised cubic spline sampled every
//                   0.002 in eta^pair (all groups).
//   Both forms already include the normalisation N_g (sum_T w weight = sum_T weight per group).
// CLAMPING (user 2026-11-23, D10): a truth pT outside the group range -> nearest group; |truth eta^pair| beyond the axis ->
//   the edge (bin_linear: evaluated at the axis end; graph: constant beyond the end points). Counted, never silent.
// =================================================================================================
#include <atomic>
#include <cmath>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include <TFile.h>
#include <TGraph.h>
#include <TH1D.h>
#include <TNamed.h>
#include <TVectorD.h>

#include "../MuonObjectsParamsAndHelpers/FullSimSampleType.h"

namespace PairEtaReweightDefinition {
inline const char* Key() { return "pair_eta_reweight_definition"; }
inline const char* Value() {
    return "w(truth pair pT group, truth eta^pair) = N_g * S_g(eta): smoothed (gap bins raw, plateaus pol<=1 with 2 sigma "
           "breakpoints) or raw-point linear interpolation of data(2mu4 trigger-corrected) / Pythia fullsim (reco-seeded, "
           "crossx sel, x SF_2024) reco eta^pair shapes; clamped outside the grid; "
           "docs/tracking/pp_reco_eff_pair_eta_reweighting.md";
}
}  // namespace PairEtaReweightDefinition

inline std::string PairEtaReweightFile(const std::string& version, bool tight)
{
    if (version != "rw_smooth" && version != "rw_interp" && version != "rw_pspline")
        throw std::runtime_error("PairEtaReweightFile: version must be rw_smooth, rw_interp or rw_pspline, got '" + version + "'");
    return FullSimRecoEffDir(FullSimSampleInputDir(FullSimSampleType::pp, false)) + "pair_eta_reweight/pair_eta_reweight_weights_pp24_full_"
         + (tight ? "tight" : "medium") + "WP_" + version + ".root";
}

struct PairEtaReweightEvaluator {
    struct Group { bool graph = false; std::vector<double> p0, p1, gx, gy; };
    std::vector<double> pt_edges, eta_edges;
    std::vector<Group> groups;
    std::string version, path;
    mutable std::atomic<long long> n_eval{0}, n_clamp_pt{0}, n_clamp_eta{0};

    void Load(const std::string& file, const std::string& want_version)
    {
        path = file;
        std::unique_ptr<TFile> f(TFile::Open(file.c_str(), "READ"));
        if (!f || f->IsZombie()) throw std::runtime_error("PairEtaReweightEvaluator: cannot open " + file);
        auto* def = dynamic_cast<TNamed*>(f->Get(PairEtaReweightDefinition::Key()));
        if (!def || std::string(def->GetTitle()) != PairEtaReweightDefinition::Value())
            throw std::runtime_error("PairEtaReweightEvaluator: " + file + " carries no/a different definition marker -- rebuild it");
        auto* tv = dynamic_cast<TNamed*>(f->Get("version"));
        version = tv ? tv->GetTitle() : "";
        if (version != want_version)
            throw std::runtime_error("PairEtaReweightEvaluator: " + file + " is version '" + version + "', expected '" + want_version + "'");
        auto* vp = dynamic_cast<TVectorD*>(f->Get("pt_group_edges"));
        auto* ve = dynamic_cast<TVectorD*>(f->Get("eta_edges"));
        if (!vp || !ve) throw std::runtime_error("PairEtaReweightEvaluator: missing edge vectors in " + file);
        pt_edges.assign(vp->GetMatrixArray(), vp->GetMatrixArray() + vp->GetNrows());
        eta_edges.assign(ve->GetMatrixArray(), ve->GetMatrixArray() + ve->GetNrows());
        const int ng = pt_edges.size() - 1, ne = eta_edges.size() - 1;
        groups.assign(ng, {});
        for (int g = 0; g < ng; ++g) {
            auto* tf = dynamic_cast<TNamed*>(f->Get(Form("form_g%d", g)));
            const std::string form = tf ? tf->GetTitle() : "";
            if (form == "graph") {
                auto* gr = dynamic_cast<TGraph*>(f->Get(Form("g_w_g%d", g)));
                if (!gr || gr->GetN() < 1) throw std::runtime_error("PairEtaReweightEvaluator: missing g_w_g" + std::to_string(g));
                groups[g].graph = true;
                groups[g].gx.assign(gr->GetX(), gr->GetX() + gr->GetN());
                groups[g].gy.assign(gr->GetY(), gr->GetY() + gr->GetN());
                for (size_t k = 1; k < groups[g].gx.size(); ++k)
                    if (!(groups[g].gx[k] > groups[g].gx[k - 1])) throw std::runtime_error("PairEtaReweightEvaluator: graph x not increasing");
            } else if (form == "bin_linear") {
                auto* h0 = dynamic_cast<TH1D*>(f->Get(Form("h_p0_g%d", g)));
                auto* h1 = dynamic_cast<TH1D*>(f->Get(Form("h_p1_g%d", g)));
                if (!h0 || !h1 || h0->GetNbinsX() != ne || h1->GetNbinsX() != ne)
                    throw std::runtime_error("PairEtaReweightEvaluator: missing/mis-sized h_p0/h_p1 for group " + std::to_string(g));
                for (int i = 1; i <= ne; ++i) { groups[g].p0.push_back(h0->GetBinContent(i)); groups[g].p1.push_back(h1->GetBinContent(i)); }
            } else {
                throw std::runtime_error("PairEtaReweightEvaluator: unknown form '" + form + "' for group " + std::to_string(g));
            }
        }
        std::cout << "PairEtaReweightEvaluator [" << version << "]: " << ng << " pT groups, " << ne << " eta^pair bins, from " << file << "\n";
    }

    double Eval(double pt, double eta) const
    {
        ++n_eval;
        int g = 0;
        if (pt < pt_edges.front()) { ++n_clamp_pt; g = 0; }
        else if (pt >= pt_edges.back()) { ++n_clamp_pt; g = (int)groups.size() - 1; }
        else while (g + 1 < (int)groups.size() && pt >= pt_edges[g + 1]) ++g;
        const Group& G = groups[g];
        double x = eta;
        if (x < eta_edges.front() || x > eta_edges.back()) { ++n_clamp_eta; x = std::min(std::max(x, eta_edges.front()), eta_edges.back()); }
        if (G.graph) {
            if (x <= G.gx.front()) return G.gy.front();
            if (x >= G.gx.back()) return G.gy.back();
            size_t k = 1;
            while (G.gx[k] < x) ++k;
            const double t = (x - G.gx[k - 1]) / (G.gx[k] - G.gx[k - 1]);
            return G.gy[k - 1] + t * (G.gy[k] - G.gy[k - 1]);
        }
        int i = 0;
        const int ne = eta_edges.size() - 1;
        while (i + 1 < ne && x >= eta_edges[i + 1]) ++i;
        return G.p0[i] + G.p1[i] * x;
    }

    void PrintStats() const
    {
        std::cout << "PairEtaReweightEvaluator [" << version << "]: " << n_eval << " evaluations, truth pT clamped " << n_clamp_pt
                  << ", |truth eta^pair| clamped " << n_clamp_eta << "\n";
    }
};

#endif
