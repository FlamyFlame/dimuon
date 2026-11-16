#ifndef SINGLE_MU_EFF_EVALUATOR_H
#define SINGLE_MU_EFF_EVALUATOR_H

#include <algorithm>
#include <atomic>
#include <cmath>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>

#include <TF1.h>
#include <TFile.h>
#include <TGraph.h>
#include <TKey.h>
#include <TString.h>

#include "../RDFBasedHistFilling/CommonEffcyConfig.h"
#include "proj_range_to_suffix.cxx"
#include "MCTrigEffBinningSpace.h"
#include "Mu4EffLowPtStitch.h"
#include "Mu4FineQEta.h"

// =================================================================================================
// The single-muon mu4 efficiency eps(pT, q*eta), from EITHER of the two fitted turn-on sets the
// trigger chain produces. One struct, because the two differ ONLY in the lookup key -- the
// evaluation and all three guards below must be IDENTICAL, or a ratio of the two (which is what
// the MC closure and the corrected-MC study both form) would carry a guard difference instead of
// a physics difference.
//
//   kDataTagAndProbe  eps^nc, the DATA tag-and-probe turn-on the ANALYSIS applies in its per-pair
//                     trigger weight (mu4_trig_effcy_implementation.md;
//                     RDFBasedHistFillingData.cxx EvaluateSingleMuonEffcyPtFitted). Key:
//                     f_pt2nd_vs_q_eta2nd<ctr>_<sign1|sign2>_2mu4_sepr_py_<qeta>_divided
//                     (sign1 = mu+, sign2 = mu-, the data sign convention).
//   kMCDirect         eps_MC, the MC direct conditional probability P[mu4 | reco muon]
//                     (mc_trigger_efficiency.md §3.1; FitMCSinglesEffcy.cxx). Key:
//                     f_mc_pt_vs_q_eta_<muplus|muminus>_<qeta>
//
// THREE GUARDS, and each one is a scar:
//   * CLAMP pT into the fit's [xmin, xmax]. A TF1 read back from a file returns 0 outside its
//     stored range; that produced eps -> floor -> a x13-88 blow-up of the pp 2mu4 product weight
//     above ~58 GeV (docs/tracking/pp_trig_eff_highpt_jump.md).
//   * CAP at 1. An efficiency cannot exceed 1.
//   * FLOOR at 0.02, COUNTED. An unfloored eps -> 0 makes 1/eps diverge; a SILENT floor hides how
//     often it happened.
// The function is evaluated CONTINUOUSLY at the muon's exact pT -- never resample-to-nearest.
//
// APPLIED eps (pp24, mu4_fine_q_eta_no_dr_scale.md D36; Mu4EffLowPtStitch.h): the TF1 (clamped as above), except in the
// Mu4FineQEta::InterpUnits (MC only), where the fitted graph's points are interpolated over the unit's range. Guards
// apply afterwards. Every caller states its request; MCTRIGEFF_MU4_FIT_ONLY=1 forces the fit everywhere.
//
// q*eta BINNING. Read from the fit file (Mu4FineQEta.h): width 0.1 for a stamped file, coarse
// otherwise. A muon in a hole of the fine list (a bin wholly inside a gap window) reaches the throw.
//
// NO 2D FALLBACK. Since 2026-08-04 the coarse q*eta binning is contiguous over [-2.4, 2.3) and the
// fiducial gap cut removes q*eta > 2.3, so every surviving muon lands in a fitted bin. Reaching
// the "no fitted turn-on" branch means the fits and the selection disagree -> THROW. A silent
// fallback there is what produced the w_trig = 0 pair-dropping bug on the data side.
//
// ⚠ MIRROR NOTICE. RDFBasedHistFilling/FillMCTrigEffHists.cxx carries the same lookup inline as
// `DataEffEvaluator` (~lines 398-478); this header was extracted from it verbatim. That file was
// deliberately not migrated onto this header at extraction time (a concurrent session was
// re-running it). Migrate it the next time it is touched.
// =================================================================================================
struct SingleMuEffEvaluator {
    enum class Src { kDataTagAndProbe, kMCDirect };

    Src src = Src::kDataTagAndProbe;
    std::string name;                // what the printout calls this efficiency
    std::map<std::string, TF1*> tf1_map;
    std::map<std::string, TGraph*> graph_map;   // the fitted points, keyed by the TF1 name
    std::map<std::string, double> eval_min;     // lower evaluation limit per TF1 (Mu4FineQEta::FitEvalMin)
    bool low_pt_interp = false;                 // EFFECTIVE: apply the D36 interpolation units (after the fit-only switch)
    // provenance token of the eps ACTUALLY applied ("interp" only if some unit applies; = Mu4Stitch::FileFormToken)
    std::string Token() const {
        bool any = false;
        for (const auto& kv : interp_range) any |= (kv.second != Mu4FineQEta::InterpRange::kNone);
        return Mu4Stitch::FormToken(any, fit_form);
    }
    std::map<std::string, Mu4FineQEta::InterpRange> interp_range;   // per TF1 (kNone unless an interpolation unit)
    std::string fit_form;                       // Mu4FineQEta::FormNameOf of the file's TF1s
    std::string ctr;                 // "" (pp) or "_ctr0_5" (PbPb 0-5%, doc D2); data key only
    const QEtaBinning* q_eta_ranges = nullptr;  // set by Load from the file's stamp
    bool fine_q_eta = false;                    // the file's Mu4FineQEta stamp (selects the forward exclusion)
    // ATOMIC (2026-09-17): Eval() runs inside RDF lambdas under ImplicitMT (the crossx SF path);
    // a plain ++ lost ~0.4 % of the counts and made the "0 floored / 0 capped" guards untrustworthy.
    std::atomic<long long> n_floor{0}, n_cap{0}, n_eval{0};

    void Load(Src source, const std::string& fit_file, bool want_low_pt_interp,
              const std::string& ctr_suffix = "")
    {
        src  = source;
        low_pt_interp = Mu4Stitch::Effective(want_low_pt_interp);
        ctr  = ctr_suffix;
        name = (src == Src::kDataTagAndProbe) ? "eps^nc (data, P(2mu4 | mu4, dR > 0.8))" : "eps_MC";
        TFile* ff = TFile::Open(fit_file.c_str(), "READ");
        if (!ff || ff->IsZombie())
            throw std::runtime_error("SingleMuEffEvaluator: cannot open " + fit_file);
        // Binning space (MCTrigEffBinningSpace.h): a data tag-and-probe file has no stamp = reco,
        // so a truth-binned job refuses it -- data has no truth to evaluate it at.
        MCTrigEffBinning::CheckStamp(ff, "SingleMuEffEvaluator(" + name + ")");
        q_eta_ranges = &Mu4FineQEta::RangesOf(ff);
        TIter next(ff->GetListOfKeys());
        TKey* key;
        while ((key = static_cast<TKey*>(next())))
            if (std::string(key->GetClassName()) == "TF1")
                tf1_map[key->GetName()] = static_cast<TF1*>(key->ReadObj());
        if (tf1_map.empty())
            throw std::runtime_error("SingleMuEffEvaluator: no TF1s in " + fit_file);
        const bool fine = Mu4FineQEta::IsStamped(ff);
        fine_q_eta = fine;
        if (low_pt_interp && fine) Mu4Stitch::CheckAxis();
        for (const auto& kv : tf1_map) {
            const std::string fm = Mu4FineQEta::FormNameOf(kv.second);
            if (fit_form.empty()) fit_form = fm;
            else if (fm != fit_form) throw std::runtime_error("SingleMuEffEvaluator: mixed fit forms in " + fit_file);
            eval_min[kv.first] = kv.second->GetXmin();
            interp_range[kv.first] = (low_pt_interp && fine) ? Mu4Stitch::RangeOfName(kv.first) : Mu4FineQEta::InterpRange::kNone;
            if (!fine) continue;
            const std::string gname = Mu4Stitch::GraphNameOf(kv.first);
            auto* g = dynamic_cast<TGraph*>(ff->Get(gname.c_str()));
            Mu4Stitch::CheckGraph(g, gname + " in " + fit_file, interp_range[kv.first]);
            eval_min[kv.first] = Mu4FineQEta::FitEvalMin(kv.second, g);
            graph_map[kv.first] = g;
        }
        std::cout << "SingleMuEffEvaluator [" << name << "]: loaded " << tf1_map.size()
                  << " TF1s from " << fit_file << " (ctr=\"" << ctr << "\", "
                  << q_eta_ranges->size() << " q*eta bins), form "
                  << Token() << std::endl;
    }

    std::string FindQEtaSuffix(float q_eta) const
    {
        for (const auto& range : *q_eta_ranges)
            if (q_eta >= range.first && q_eta < range.second) return pairToSuffix(range);
        return "";
    }

    // The ONE place the two sets differ.
    std::string Key(int charge, const std::string& q_eta_suffix) const
    {
        if (src == Src::kDataTagAndProbe)
            return "f_pt2nd_vs_q_eta2nd" + ctr + (charge > 0 ? "_sign1" : "_sign2")
                 + "_2mu4_sepr_py_" + q_eta_suffix + "_divided";
        return std::string("f_mc_pt_vs_q_eta_") + (charge > 0 ? "muplus" : "muminus")
             + "_" + q_eta_suffix;
    }

    double Eval(float pt, float eta, int charge)
    {
        ++n_eval;
        const float q_eta = charge * eta;
        const std::string q_eta_suffix = FindQEtaSuffix(q_eta);

        double val = -1.0;
        if (!q_eta_suffix.empty()) {
            auto it = tf1_map.find(Key(charge, q_eta_suffix));
            if (it != tf1_map.end()) {
                const double x = std::min(std::max(static_cast<double>(pt), eval_min.at(it->first)),
                                          it->second->GetXmax());
                val = it->second->Eval(x);
                const auto r = interp_range.at(it->first);
                if (r != Mu4FineQEta::InterpRange::kNone) val = Mu4Stitch::Apply(graph_map.at(it->first), r, pt, val);
            }
        }
        if (val < 0.0)
            throw std::runtime_error("SingleMuEffEvaluator [" + name + "]: no fitted turn-on for "
                                     + Form("charge=%+d q_eta=%.3f pt=%.2f", charge, q_eta, pt) +
                                     " -- the fits and the selection disagree (the q_eta"
                                     " binning + the fiducial gap cut should make this"
                                     " impossible)");
        if (val > 1.0)  { val = 1.0;  ++n_cap; }
        if (val < 0.02) { val = 0.02; ++n_floor; }
        return val;
    }

    void PrintStats(const std::string& tag) const
    {
        const long long ne = n_eval, nc = n_cap, nf = n_floor;
        std::cout << "SingleMuEffEvaluator [" << name << " / " << tag << "]: " << ne
                  << " evaluations, "
                  << nc << " capped at 1 (" << (ne ? 100.0 * nc / ne : 0.0) << "%), "
                  << nf << " floored at 0.02 ("
                  << (ne ? 100.0 * nf / ne : 0.0) << "%)" << std::endl;
    }
};

#endif  // SINGLE_MU_EFF_EVALUATOR_H
