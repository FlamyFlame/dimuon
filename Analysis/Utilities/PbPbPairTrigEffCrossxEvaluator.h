#ifndef PBPB_PAIR_TRIG_EFF_CROSSX_EVALUATOR_H
#define PBPB_PAIR_TRIG_EFF_CROSSX_EVALUATOR_H
// =================================================================================================
// PbPbPairTrigEffCrossxEvaluator -- THE Pb+Pb PER-PAIR mu4 TRIGGER EFFICIENCY applied to DATA (crossx / R_AA), PRELIMINARY.
// docs/tracking/raa_real_pbpb_efficiencies_202612.md §2, §3b, §3c (USER 2026-12-03).
//
//   eps^pair = eps_dR^(4)(dR) (eps1 + eps2) - eps1 eps2 eps_dR^(3)(dR),   capped at 1 (counted), w_trig = 1/eps^pair
//   (union of the single-mu4 trigger; the overlay MC closure expression, pbpb_overlay_full_efficiencies.md D10).
//   eps1, eps2: the Pb+Pb DATA single-muon mu4 efficiencies, evaluated by the CALLER.
//   eps_dR^(3) (Step 3, cross term) and eps_dR^(4) (Step 4, single leg): HIJING-overlay FULL fits (2024 conditions; applied to every
//   year), barrel / endcap |eta^pair| cells (DrCorrD18Mode "nocorr_2eta"), form DrCorrPbPbNominalForm() (polyu_enh_rp05).
//
// OPPOSITE SIGN -- source of BOTH steps per (coarse pair-pT bin, |eta^pair| cell, centrality class); "accepted" = the Step-3 AND
// the Step-4 fit of the unit are accepted (JOINT rejection, USER 2026-12-03):
//   bins with pair pT < 52.23 GeV: the unit of the overlay D20 rule (DrCorrD20Rule: own class below 36.7 GeV; 36.7-52.23 barrel
//     0-10 / 10-20 / 20-80 %, endcap 0-80 %). A jointly rejected unit takes the MEAN of its two neighbouring units (centrality
//     order inside the rule's unit list) when both are jointly accepted, else the fit of the ONE jointly accepted neighbour, else
//     eps_dR = 1 (counted, printed loudly).
//   52.23-74.24 GeV barrel: the 0-80 % fit (jointly accepted, else 1). 52.23-74.24 GeV endcap and pair pT >= 74.24 GeV: eps_dR = 1.
// SAME SIGN: the 0-80 % per-pT SS fits with joint S3/S4 rejection (PbPbDrCorrSSD20Evaluator, overlay D20 (iv); preliminary), in the
//   OS-corrected (pT, |eta|) cells ONLY (D10, USER 2026-12-03); eps_dR = 1 elsewhere.
// Pairs outside the coarse grid (pair pT >= 150 GeV) get eps_dR = 1 (counted).
// =================================================================================================
#include <atomic>
#include <cmath>
#include <iostream>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "../plotting_codes/trig_effcy/mc_based/dr_correction_apply.h"

struct PbPbPairTrigEffCrossxEvaluator {
    enum Kind { kUnity = 0, kOwn = 1, kMean = 2, kNeighbour = 3 };
    struct Src { Kind kind = kUnity; std::vector<int> units; std::string why; };

    static constexpr int kOverlayYear = 24;
    std::string method;
    int n_classes = 0;
    std::unique_ptr<TAxis> pt_axis;                                    // ParamsSet::pair_pt_coarse_bins
    std::map<int, std::unique_ptr<DrCorrectionEvaluator>> s3, s4;       // OS fits per unit
    std::vector<std::vector<std::vector<Src>>> src;                     // [class][pt bin - 1][|eta| cell - 1]
    PbPbDrCorrSSD20Evaluator ss;
    int n_cells_uncovered = 0;
    std::atomic<long long> n_eval{0}, n_ss{0}, n_outside{0}, n_cap{0}, n_nonpos{0}, n_ss_restricted{0};
    std::atomic<long long> n_kind[4] = {{0}, {0}, {0}, {0}};

    // The barrel / endcap |eta^pair| edge of the fits being evaluated, READ from the fit files (D31, user 2026-12-10: production 1.05;
    // a frozen pre-D31 snapshot has 1.0) and required identical over every OS unit, both steps, and the SS fits.
    double eta_barrel_edge = -1.0;
    double EtaCellUpEdgeBarrel() const
    {
        if (eta_barrel_edge <= 0.0) throw std::runtime_error("PbPbPairTrigEffCrossxEvaluator: no fit loaded (barrel edge unknown)");
        return eta_barrel_edge;
    }
    void CheckEtaEdge(const TAxis* ay, const std::string& what)
    {
        if (ay->GetNbins() != kDrCorrD20NEtaCells || std::fabs(ay->GetBinLowEdge(1)) > 1e-6)
            throw std::runtime_error("PbPbPairTrigEffCrossxEvaluator: " + what + " is not on the barrel / endcap |eta^pair| cells");
        if (eta_barrel_edge < 0.0) eta_barrel_edge = ay->GetBinUpEdge(1);
        else if (std::fabs(ay->GetBinUpEdge(1) - eta_barrel_edge) > 1e-6)
            throw std::runtime_error("PbPbPairTrigEffCrossxEvaluator: " + what + " has another barrel / endcap edge");
    }

    void LoadUnit(int u, bool use_tight_wp)
    {
        if (s3.count(u)) return;
        const DrCorrSample cfg = GetDrCorrSampleCtrUnit("overlay", use_tight_wp, kOverlayYear, u);
        for (int step : {3, 4}) {
            auto ev = std::make_unique<DrCorrectionEvaluator>();
            ev->Load(cfg, use_tight_wp, method, "os", DrCorrD18Mode(), step);
            const TAxis* ax = ev->h_fit_ok->GetXaxis();
            if (ax->GetNbins() != pt_axis->GetNbins())
                throw std::runtime_error("PbPbPairTrigEffCrossxEvaluator: unit " + std::to_string(u) + " has another pair-pT axis");
            for (int i = 1; i <= ax->GetNbins() + 1; ++i)
                if (std::fabs(ax->GetBinLowEdge(i) - pt_axis->GetBinLowEdge(i)) > 1e-6 * std::fabs(pt_axis->GetBinLowEdge(i)))
                    throw std::runtime_error("PbPbPairTrigEffCrossxEvaluator: fit-file pair-pT edges != ParamsSet::pair_pt_coarse_bins");
            const TAxis* ay = ev->h_fit_ok->GetYaxis();
            CheckEtaEdge(ay, "unit " + std::to_string(u) + " step " + std::to_string(step));
            (step == 3 ? s3 : s4)[u] = std::move(ev);
        }
    }
    bool JointAccepted(int u, int ib, int iz) const
    {
        return s3.at(u)->cells.at(ib - 1).at(iz - 1).fit != nullptr && s4.at(u)->cells.at(ib - 1).at(iz - 1).fit != nullptr;
    }

    // Which coarse bins are corrected for OS (USER 2026-12-03): every |eta| cell below 52.23 GeV (D20 units), the barrel of
    // 52.23-74.24 GeV (0-80 %); nothing else. Expressed on the canonical edges (checked against ParamsSet in Load).
    static bool OSCellCorrected(int ib, int iz) { return ib <= 5 || (ib == 6 && iz == 1); }

    void Load(bool use_tight_wp)
    {
        // the crossx writes NOMINAL outputs: it must never read a study chain (pbpb_mu4_fullpt_monotonic_fit.md step 6)
        if (!DrCorrMu4SinglesVariant().empty())
            throw std::runtime_error("PbPbPairTrigEffCrossxEvaluator: MCTRIGEFF_MU4_SINGLES_VARIANT is set -- the crossx reads the nominal dR fits only; unset it");
        method = DrCorrPbPbNominalForm();
        static const ParamsSet pms{};
        const auto& e = pms.pair_pt_coarse_bins;
        if ((int)e.size() - 1 != kDrCorrD20NPtBins)
            throw std::runtime_error("PbPbPairTrigEffCrossxEvaluator: written for the 8-bin coarse pair-pT axis");
        // the bin-index rule above names 52.23 (= lower edge of bin 6) and 74.24 (= lower edge of bin 7) GeV
        if (std::fabs(e[5] - 52.23) > 0.01 || std::fabs(e[6] - 74.24) > 0.01)
            throw std::runtime_error("PbPbPairTrigEffCrossxEvaluator: coarse edges moved; the 52.23 / 74.24 GeV rule must be re-decided");
        pt_axis.reset(new TAxis((int)e.size() - 1, e.data()));
        n_classes = DrCorrNCtrClasses(kOverlayYear);
        for (int u : DrCorrD20AllUnits()) LoadUnit(u, use_tight_wp);

        src.assign(n_classes, std::vector<std::vector<Src>>(kDrCorrD20NPtBins, std::vector<Src>(kDrCorrD20NEtaCells)));
        std::cout << "PbPbPairTrigEffCrossxEvaluator [OS, " << method << ", Steps 3+4 joint rejection]:" << std::endl;
        for (int c = 0; c < n_classes; ++c)
            for (int ib = 1; ib <= kDrCorrD20NPtBins; ++ib)
                for (int iz = 1; iz <= kDrCorrD20NEtaCells; ++iz) {
                    Src& s = src[c][ib - 1][iz - 1];
                    const DrCorrD20CellRule& r = DrCorrD20Rule(ib, iz);
                    if (!OSCellCorrected(ib, iz) || r.units.empty()) {
                        s.kind = kUnity; s.why = "no dR correction (USER 2026-12-03)";
                        continue;
                    }
                    const int u = DrCorrD20CtrUnit(ib, iz, c, kOverlayYear);
                    if (JointAccepted(u, ib, iz)) { s.kind = kOwn; s.units = {u}; continue; }
                    if (ib == 6) { s.kind = kUnity; s.why = "0-80 % fit rejected (52.23-74.24 GeV): eps_dR = 1"; ++n_cells_uncovered; continue; }
                    // neighbours in centrality order inside the rule's unit list
                    int pos = -1;
                    for (int k = 0; k < (int)r.units.size(); ++k) if (r.units[k] == u) pos = k;
                    std::vector<int> ok;
                    for (int k : {pos - 1, pos + 1})
                        if (k >= 0 && k < (int)r.units.size() && JointAccepted(r.units[k], ib, iz)) ok.push_back(r.units[k]);
                    if (ok.size() == 2) { s.kind = kMean; s.units = ok; s.why = "jointly rejected -> mean of both neighbours"; }
                    else if (ok.size() == 1) { s.kind = kNeighbour; s.units = ok; s.why = "jointly rejected -> the one accepted neighbour"; }
                    else { s.kind = kUnity; s.why = "jointly rejected, NO accepted neighbour -> eps_dR = 1"; ++n_cells_uncovered; }
                }
        for (int c = 0; c < n_classes; ++c) {
            const DrCorrCtrBin cb = GetDrCorrCtrBin(c, kOverlayYear);
            for (int ib = 1; ib <= kDrCorrD20NPtBins; ++ib)
                for (int iz = 1; iz <= kDrCorrD20NEtaCells; ++iz) {
                    const Src& s = src[c][ib - 1][iz - 1];
                    if (s.kind == kOwn) continue;   // print the non-trivial sources only (own fits are the default)
                    std::cout << Form("  class %d-%d %%, pair pT [%.4g, %.4g) GeV, %s: ", cb.lo, cb.hi, e[ib - 1], e[ib],
                                      iz == 1 ? "barrel" : "endcap");
                    if (s.kind == kUnity) std::cout << "eps_dR = 1";
                    else for (int u : s.units) std::cout << "unit " << u << " ";
                    std::cout << " (" << s.why << ")" << std::endl;
                }
        }
        if (n_cells_uncovered)
            std::cout << "  ** PbPbPairTrigEffCrossxEvaluator: " << n_cells_uncovered
                      << " (class, cell) with a jointly rejected fit and NO backup -> eps_dR = 1" << std::endl;
        ss.Load(use_tight_wp, method, kOverlayYear);
        CheckEtaEdge(ss.s3->h_fit_ok->GetYaxis(), "SS step 3");
        CheckEtaEdge(ss.s4->h_fit_ok->GetYaxis(), "SS step 4");
        std::cout << "PbPbPairTrigEffCrossxEvaluator: barrel / endcap edge |eta^pair| = " << eta_barrel_edge << " (from the fit files)" << std::endl;
    }

    // eps_dR of one step for an OS pair of centrality class `c`
    double EvalOS(int step, int c, double dr, double pair_pt, double pair_eta)
    {
        const int ib = pt_axis->FindBin(pair_pt);
        const int iz = (std::fabs(pair_eta) < EtaCellUpEdgeBarrel()) ? 1 : 2;
        if (ib < 1 || ib > kDrCorrD20NPtBins) { if (step == 3) ++n_outside; return 1.0; }   // counted once per pair
        const Src& s = src.at(c)[ib - 1][iz - 1];
        if (step == 3) ++n_kind[s.kind];
        auto& m = (step == 3) ? s3 : s4;
        switch (s.kind) {
            case kOwn: case kNeighbour: return m.at(s.units[0])->Eval(dr, pair_pt, pair_eta);
            case kMean: return 0.5 * (m.at(s.units[0])->Eval(dr, pair_pt, pair_eta) + m.at(s.units[1])->Eval(dr, pair_pt, pair_eta));
            default: return 1.0;
        }
    }

    // eps_dR of one step for a SAME-SIGN pair (centrality-independent: the 0-80 % SS fits). D10 (USER 2026-12-03): the SAME
    // high-pT restriction as OS -- SS fits only in the OS-corrected (pT, |eta|) cells; *restricted set when it does not apply.
    // Also the entry point of the applied-eps_dR figures (plot_pbpb_dr_fit_applied.cxx), so they draw what Eval applies.
    double EvalSS(int step, double dr, double pair_pt, double pair_eta, bool* restricted = nullptr)
    {
        const int ib = pt_axis->FindBin(pair_pt);
        const int iz = (std::fabs(pair_eta) < EtaCellUpEdgeBarrel()) ? 1 : 2;
        if (ib >= 1 && ib <= kDrCorrD20NPtBins && OSCellCorrected(ib, iz)) return ss.Eval(step, dr, pair_pt, pair_eta);
        if (restricted) *restricted = true;
        return 1.0;
    }

    // eps^pair (capped at 1). e1, e2 = data single-muon mu4 efficiencies; c = centrality class index (0..n_classes-1).
    double Eval(double dr, double pair_pt, double pair_eta, double e1, double e2, int c, bool same_sign)
    {
        ++n_eval;
        if (c < 0 || c >= n_classes) throw std::runtime_error("PbPbPairTrigEffCrossxEvaluator: centrality class out of range");
        double f3, f4;
        if (same_sign) {
            ++n_ss;
            bool restricted = false;
            f3 = EvalSS(3, dr, pair_pt, pair_eta, &restricted); f4 = EvalSS(4, dr, pair_pt, pair_eta);
            if (restricted) ++n_ss_restricted;
        }
        else { f3 = EvalOS(3, c, dr, pair_pt, pair_eta); f4 = EvalOS(4, c, dr, pair_pt, pair_eta); }
        double p = f4 * (e1 + e2) - e1 * e2 * f3;
        if (p <= 0.) { ++n_nonpos; throw std::runtime_error(Form("PbPbPairTrigEffCrossxEvaluator: eps^pair = %g <= 0 (e1 %g, e2 %g, "
                                                                 "f3 %g, f4 %g, pT %g, eta %g, dR %g)", p, e1, e2, f3, f4, pair_pt, pair_eta, dr)); }
        if (p > 1.0) { p = 1.0; ++n_cap; }
        return p;
    }

    void PrintStats() const
    {
        std::cout << "PbPbPairTrigEffCrossxEvaluator: " << n_eval << " evaluations, " << n_ss << " same-sign ("
                  << n_ss_restricted << " in cells without dR correction, D10); OS Step-3 sources: own "
                  << n_kind[kOwn] << ", neighbour mean " << n_kind[kMean] << ", single neighbour " << n_kind[kNeighbour]
                  << ", eps_dR = 1 " << n_kind[kUnity] << ", outside the coarse grid " << n_outside << "; capped at 1: " << n_cap
                  << std::endl;
    }
    std::string Describe() const
    {
        return std::string("union eps4(e1+e2)-e1e2 eps3; overlay FULL pbpb24 ") + method + " nocorr_2eta; OS joint S3/S4 rejection, "
               "neighbour backup < 52.23 GeV, 52.23-74.24 barrel 0-80 %, none in the 52.23-74.24 endcap and >= 74.24 GeV; SS 0-80 % per pT "
               "joint rejection, OS high-pT restriction (raa_real_pbpb_efficiencies_202612.md)";
    }
};

#endif  // PBPB_PAIR_TRIG_EFF_CROSSX_EVALUATOR_H
