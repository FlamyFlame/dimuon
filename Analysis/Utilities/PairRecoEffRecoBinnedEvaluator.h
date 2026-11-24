#ifndef PAIR_RECO_EFF_RECO_BINNED_EVALUATOR_H
#define PAIR_RECO_EFF_RECO_BINNED_EVALUATOR_H

#include <atomic>
#include <cmath>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include <TAxis.h>
#include <TFile.h>
#include <TH2D.h>
#include <TH3D.h>
#include <TNamed.h>
#include <TParameter.h>

#include "../MuonObjectsParamsAndHelpers/ParamsSet.h"
#include "../RDFBasedHistFilling/CommonEffcyConfig.h"

// =================================================================================================
// PairRecoEffRecoBinnedEvaluator -- the RECO-BINNED pair reconstruction efficiency of the 3D
// bin-by-bin correction in (pair pT, eta^pair, m_mumu)
// (docs/tracking/pair_reco_eff_bin_by_bin_reco_binned.md, Physics Procedure §2).
//
//   eps^reco_j = N[R_j] / N[T_j]          (= 1 / C_j, the bin-by-bin correction factor)
//
//   T_j : truth OS pair (any origin) in the truth signal region (truth mass window, truth pair pT;
//         NTuple truth fiducial muon pT > 4.5, |eta| < 2.4), TRUTH (pT, eta^pair, m) in cell j.
//         NO truth gap cut.
//   R_j : truth-matched OS pair, both muons reco-matched, passing the WP and the DATA reco signal
//         selection incl. the gap cuts, RECO (pT, eta^pair, m) in cell j, TRUTH ANYWHERE (incl. outside T:
//         migration-in, corrected by the 1/eps weight). User decision D11 2026-11-23 REVERTS D7 (2026-10-13, which
//         had excluded the out-of-T pairs as template-fit fakes): migration-in pairs have a signal-like shape that a
//         template fit cannot separate (docs/tracking/pp_reco_eff_pair_eta_reweighting.md D11).
//   The SF-corrected product (ValueSF, the pp24 crossx input) is on the same fine axis with interpolation nodes since
//   2026-11-24 (SF_2024; versions none / rw_smooth / rw_interp; docs/tracking/pp_crossx_propagation_202611.md).
//
// Numerator and denominator are binned in DIFFERENT kinematics (reco vs truth) on the SAME
// canonical axes, so this is a ratio of yields, not a binomial efficiency: eps^reco_j > 1 is
// possible (net in-T migration into the cell) and is NOT capped (Physics Procedure §4.2; C_j < 1 is allowed).
//
// EVALUATED AT THE DATA PAIR'S RECO (pair pT, eta^pair, m_mumu) -- the binning it is defined in, so
// unlike PairRecoEffEvaluator (truth-binned, evaluated at reco as an approximation) this IS the
// bin-by-bin correction, exact up to the MC truth-shape (prior) dependence of C_j.
//
// GUARDS (mirroring PairRecoEffEvaluator, each counted, never silent):
//   * definition marker (kDefinitionKey/Value) -- a product built under another definition refuses
//     to load;
//   * all three axes are CHECKED against the canonical source (pair pT: the product's TNamed "pair_pt_binning" =
//     "pair_pt_reco_effcy_bins" -> ParamsSet::pair_pt_reco_effcy_bins, "pair_pt_coarse_bins" or ABSENT (products
//     before 2026-10-30) -> ParamsSet::pair_pt_coarse_bins, anything else THROWS;
//     CommonEffcyConfig::pair_eta_proj_ranges_coarse_incl_gap, ParamsSet::SignalMinvRecoEffcyBins());
//     a mismatch THROWS;
//   * PAIR-pT INTERPOLATION (docs/tracking/pair_reco_eff_fine_low_pt_interp.md §2, D2) iff the product carries the
//     TNamed PairRecoEffRecoBinnedDefinition::InterpKey() (value InterpValue()) and the node histograms
//     h_lnpt_node_<wp>{,_minv_integrated} (N[R]-weighted mean ln reco pair pT per cell): eps is linear in ln pT between
//     the nodes of the neighbouring pT bins of the SAME (eta^pair, m) cell, each node with its own fallback level
//     (3D -> 2D -> inclusive; inclusive node = geometric bin centre), constant beyond the first / last node. A product
//     without the marker is evaluated cell-wise as before.
//   * pT / eta^pair / m are CLAMPED into the measured range (counted). With the crossx signal cuts
//     only reco pT above the top pair-pT edge can occur;
//   * a cell without a measurement (content <= 0: N[T_j] = 0 or N[R_j] = 0) falls back to the
//     m-INTEGRATED (pT, eta^pair) value, then to the INCLUSIVE value; -1 only if even that is missing;
//   * FLOORED at kMinEff (counted). NO cap at 1.
// =================================================================================================
namespace PairRecoEffRecoBinnedDefinition {
inline const char* Key() { return "pair_reco_eff_reco_binned_definition"; }
inline const char* Value() {
    return "eps^reco_j = N[R_j]/N[T_j], j = (pair pT, eta^pair, m_mumu) cell on the canonical axes; "
           "T_j = truth OS pair (any origin), truth signal cuts (mass window, pair pT; no gap cut), TRUTH "
           "kinematics in j; R_j = both reco-matched + WP + reco signal cuts incl. gap cuts, RECO kinematics "
           "in j, truth anywhere (out-of-T migration-in INCLUDED, decision D11 2026-11-23, reverts D7); no cap at 1; "
           "docs/tracking/pair_reco_eff_bin_by_bin_reco_binned.md";
}
// DATA-CORRECTED variant: every R_j pair weighted by the product of its two single-muon data/MC
// efficiency scale factors (SF_2024, MuonRecoSFMap), eps^{reco,SF}_j = sum_{R_j} w SF_1 SF_2 / N[T_j]
// (docs/tracking/crossx_raa_reco_binned_propagation_20261013.md §2). A distinct marker, so the
// MC-only and the SF-corrected products can never be swapped silently.
// Pair-pT interpolation marker (see the header comment); its presence switches Eval to interpolation.
inline const char* InterpKey() { return "pair_reco_eff_pt_interpolation"; }
inline const char* InterpValue() {
    return "eps linear in ln(pair pT) between per-cell nodes u_i = N[R]-weighted mean ln(reco pair pT) of pT bins i of the "
           "same (eta^pair, m) cell (node fallback 3D -> m-integrated 2D -> inclusive at the geometric bin centre), constant "
           "beyond the outermost nodes, floor kMinEff after interpolation; docs/tracking/pair_reco_eff_fine_low_pt_interp.md";
}
inline const char* ValueSF() {
    return "eps^{reco,SF}_j = sum_{R_j} w*SF_1*SF_2 / sum_{T_j} w (SF_i = SF_2024, MuonRecoSFMap at reco pT, eta, phi; pT < 5 GeV "
           "-> [5,6) GeV map bin), w = MC weight x truth eta^pair weight of TNamed 'reweight' (none = 1) on both legs, "
           "j = (pair pT, eta^pair, m_mumu) cell; T_j, R_j as the MC-only product (migration-in included D11, no cap); "
           "docs/tracking/pp_crossx_propagation_202611.md";
}
// The 2026-10-13 product (stored SF_2022, coarse pT axis), archived in reco_eff/backup/sf2022_coarse_20261013/: anchor of the
// frozen Pb+Pb scaled placeholder only (build_pbpb_reco_eff_scaled_placeholder.C).
inline const char* ValueSF2022Coarse() {
    return "eps^{reco,SF}_j = sum_{R_j} w*SF_1*SF_2 / N[T_j] (SF_i = m_i.eff_sf_<wp>, skim MuonEfficiencyScaleFactors; "
           "pT < 5 GeV (no SF) -> MC-weighted mean filled SF of WP muons in [5,6) GeV at the muon eta (0.1 lookup), D5), "
           "j = (pair pT, eta^pair, m_mumu) cell on the canonical axes; T_j, R_j as the MC-only "
           "product (feed-in included, no cap); docs/tracking/crossx_raa_reco_binned_propagation_20261013.md";
}
}  // namespace PairRecoEffRecoBinnedDefinition

struct PairRecoEffRecoBinnedEvaluator {

    static constexpr double kMinEff = 0.05;   // same floor as PairRecoEffEvaluator

    std::unique_ptr<TH3D> h_eff;      // eps^reco(pair pT, eta^pair, m_mumu)
    std::unique_ptr<TH2D> h_eff2d;    // m-integrated fallback (ratio of summed N[R] / N[T])
    std::unique_ptr<TH3D> h_node;     // interpolation nodes: mean ln(reco pT) per 3D cell (interp_pt only)
    std::unique_ptr<TH2D> h_node2d;   //   ... per m-integrated 2D cell
    bool interp_pt = false;           // set from the product (InterpKey marker)
    std::string pt_binning;           // "pair_pt_reco_effcy_bins" | "pair_pt_coarse_bins"
    double eff_incl = -1.0;           // inclusive fallback
    std::string wp, path;
    // ATOMIC: Eval() runs inside RDF lambdas under ImplicitMT; only the census is written.
    std::atomic<long long> n_eval{0}, n_clamp_pt{0}, n_clamp_eta{0}, n_clamp_m{0};
    std::atomic<long long> n_3d{0}, n_2d{0}, n_incl{0}, n_none{0}, n_floor{0}, n_above1{0};

    bool with_sf = false;   // true = the SF-corrected product (ValueSF marker)

    void Load(const std::string& file_path, bool use_tight, bool use_sf = false, const std::string& want_rw = "")
    {
        wp   = use_tight ? "tight" : "medium";
        path = file_path;
        with_sf = use_sf;
        const std::string want = use_sf ? PairRecoEffRecoBinnedDefinition::ValueSF()
                                        : PairRecoEffRecoBinnedDefinition::Value();
        std::unique_ptr<TFile> f(TFile::Open(path.c_str(), "READ"));
        if (!f || f->IsZombie())
            throw std::runtime_error("PairRecoEffRecoBinnedEvaluator: cannot open " + path + " -- build it with "
                "plotting_codes/reco_effcy/reco_binned/build_pp24_fullsim_pair_reco_eff_reco_binned.C");
        auto* def = dynamic_cast<TNamed*>(f->Get(PairRecoEffRecoBinnedDefinition::Key()));
        if (!def || std::string(def->GetTitle()) != want)
            throw std::runtime_error("PairRecoEffRecoBinnedEvaluator: " + path + " carries "
                + (def ? "a DIFFERENT" : "NO") + " '" + PairRecoEffRecoBinnedDefinition::Key()
                + "' marker -- rebuild it");

        if (use_sf) {   // truth eta^pair reweighting version: never swapped silently ("" = none)
            auto* tr = dynamic_cast<TNamed*>(f->Get("reweight"));
            const std::string got = tr ? std::string(tr->GetTitle()) : "", got_v = got.substr(0, got.find(' '));
            if (got_v != (want_rw.empty() ? "none" : want_rw))
                throw std::runtime_error("PairRecoEffRecoBinnedEvaluator: " + path + " has reweight '" + got + "', expected '"
                                         + (want_rw.empty() ? "none" : want_rw) + "'");
        } else if (!want_rw.empty()) {
            auto* tr = dynamic_cast<TNamed*>(f->Get("reweight"));
            if (!tr || std::string(tr->GetTitle()).rfind(want_rw + " ", 0) != 0)
                throw std::runtime_error("PairRecoEffRecoBinnedEvaluator: " + path + " is not the '" + want_rw + "' version");
        }

        const std::string key = "h_eps_reco_binned_" + wp;
        auto* h = dynamic_cast<TH3D*>(f->Get(key.c_str()));
        if (!h) throw std::runtime_error("PairRecoEffRecoBinnedEvaluator: no " + key + " in " + path);
        h_eff.reset(static_cast<TH3D*>(h->Clone("h_eps_reco_binned_eval")));
        h_eff->SetDirectory(nullptr);

        auto* h2 = dynamic_cast<TH2D*>(f->Get((key + "_minv_integrated").c_str()));
        if (!h2) throw std::runtime_error("PairRecoEffRecoBinnedEvaluator: no " + key
                                          + "_minv_integrated in " + path + " (fallback is REQUIRED)");
        h_eff2d.reset(static_cast<TH2D*>(h2->Clone("h_eps_reco_binned_eval2d")));
        h_eff2d->SetDirectory(nullptr);

        auto* p = dynamic_cast<TParameter<double>*>(f->Get(("eps_reco_binned_inclusive_" + wp).c_str()));
        if (!p) throw std::runtime_error("PairRecoEffRecoBinnedEvaluator: no eps_reco_binned_inclusive_" + wp
                                         + " in " + path);
        eff_incl = p->GetVal();

        auto* tb = dynamic_cast<TNamed*>(f->Get("pair_pt_binning"));
        pt_binning = tb ? tb->GetTitle() : "pair_pt_coarse_bins";   // absent = products before 2026-10-30
        if (pt_binning != "pair_pt_reco_effcy_bins" && pt_binning != "pair_pt_coarse_bins")
            throw std::runtime_error("PairRecoEffRecoBinnedEvaluator: " + path + " has unknown pair_pt_binning '" + pt_binning + "'");
        auto* ti = dynamic_cast<TNamed*>(f->Get(PairRecoEffRecoBinnedDefinition::InterpKey()));
        if (ti && std::string(ti->GetTitle()) != PairRecoEffRecoBinnedDefinition::InterpValue())
            throw std::runtime_error("PairRecoEffRecoBinnedEvaluator: " + path + " carries a DIFFERENT pT-interpolation marker -- rebuild it");
        interp_pt = (ti != nullptr);
        if (interp_pt) {
            auto* hn  = dynamic_cast<TH3D*>(f->Get(("h_lnpt_node_" + wp).c_str()));
            auto* hn2 = dynamic_cast<TH2D*>(f->Get(("h_lnpt_node_" + wp + "_minv_integrated").c_str()));
            if (!hn || !hn2) throw std::runtime_error("PairRecoEffRecoBinnedEvaluator: interpolation marker but no node histograms in " + path);
            h_node.reset(static_cast<TH3D*>(hn->Clone("h_lnpt_node_eval")));     h_node->SetDirectory(nullptr);
            h_node2d.reset(static_cast<TH2D*>(hn2->Clone("h_lnpt_node_eval2d"))); h_node2d->SetDirectory(nullptr);
        }

        CheckCanonicalBinning();

        int n_empty = 0, n_gt1 = 0;
        for (int ix = 1; ix <= h_eff->GetNbinsX(); ++ix)
            for (int iy = 1; iy <= h_eff->GetNbinsY(); ++iy)
                for (int iz = 1; iz <= h_eff->GetNbinsZ(); ++iz) {
                    const double v = h_eff->GetBinContent(ix, iy, iz);
                    if (v <= 0.) ++n_empty;
                    if (v > 1.) ++n_gt1;
                }
        std::cout << "PairRecoEffRecoBinnedEvaluator [" << wp << " WP" << (with_sf ? ", SF-corrected" : ", MC only")
                  << "]: loaded eps^reco("
                  << h_eff->GetNbinsX() << " pT x " << h_eff->GetNbinsY() << " eta^pair x "
                  << h_eff->GetNbinsZ() << " m) = "
                  << h_eff->GetNbinsX() * h_eff->GetNbinsY() * h_eff->GetNbinsZ() << " cells, "
                  << n_empty << " without measurement (fallback), " << n_gt1
                  << " with eps > 1 (not capped), inclusive " << eff_incl << "; pT axis " << pt_binning
                  << (interp_pt ? ", INTERPOLATED in ln pT between cell nodes" : ", cell-wise (no pT interpolation)")
                  << ", from " << path << std::endl;
    }

    // RECO kinematics of the pair. Returns eps^reco, or -1 if no level carries a measurement.
    double Eval(double pair_pt, double pair_eta, double minv)
    {
        ++n_eval;
        const TAxis *ax = h_eff->GetXaxis(), *ay = h_eff->GetYaxis(), *az = h_eff->GetZaxis();
        double x = pair_pt, y = pair_eta, z = minv;
        if (x < ax->GetXmin() || x >= ax->GetXmax()) { ++n_clamp_pt;  x = Clamp(x, ax); }
        if (y < ay->GetXmin() || y >= ay->GetXmax()) { ++n_clamp_eta; y = Clamp(y, ay); }
        if (z < az->GetXmin() || z >= az->GetXmax()) { ++n_clamp_m;   z = Clamp(z, az); }
        const int ix = ax->FindFixBin(x), iy = ay->FindFixBin(y), iz = az->FindFixBin(z);
        int level = 0;
        double v = CellValue(ix, iy, iz, level);
        if      (level == 3) ++n_3d;
        else if (level == 2) ++n_2d;
        else if (level == 1) ++n_incl;
        else { ++n_none; return -1.0; }
        if (interp_pt) {
            // ln of the TRUE pT (beyond the outermost node the interpolation is constant, so no clamp is needed)
            const double lnx = std::log(pair_pt > 0. ? pair_pt : ax->GetBinCenter(1));
            v = InterpLnPt(lnx, ix - 1, ax->GetNbins(),
                           [&](int i) { int l; return CellValue(i + 1, iy, iz, l); },
                           [&](int i) { return CellNode(i + 1, iy, iz); });
        }
        if (v < kMinEff) { ++n_floor; return kMinEff; }
        if (v > 1.0) ++n_above1;   // counted, NOT capped
        return v;
    }

    void PrintStats() const
    {
        const long long N = n_eval;
        auto pct = [&](long long n) { return N ? 100.0 * n / N : 0.0; };
        std::cout << "PairRecoEffRecoBinnedEvaluator [" << wp << " WP]: " << N << " evaluations -- clamped: pT "
                  << n_clamp_pt << " (" << pct(n_clamp_pt) << "%), eta^pair " << n_clamp_eta << " ("
                  << pct(n_clamp_eta) << "%), m " << n_clamp_m << " (" << pct(n_clamp_m) << "%); 3D "
                  << n_3d << " (" << pct(n_3d) << "%), m-integrated fallback " << n_2d << " (" << pct(n_2d)
                  << "%), inclusive fallback " << n_incl << " (" << pct(n_incl) << "%), none " << n_none
                  << " (" << pct(n_none) << "%); floored at " << kMinEff << ": " << n_floor << " ("
                  << pct(n_floor) << "%); eps > 1 (uncapped): " << n_above1 << " (" << pct(n_above1) << "%)"
                  << std::endl;
    }

    // Linear interpolation in ln pT (D2): bin i (0-based) of n holds x; pair (i-1, i) if lnx is below node i, else
    // (i, i+1); constant beyond the outermost nodes. val(i) = cell value with fallback (<= 0: none), node(i) = its ln pT.
    // Shared with the closure filler (fill_pp24_fullsim_reco_eff_split_closure.C), which builds its own eps tables.
    template <class Val, class Node>
    static double InterpLnPt(double lnx, int i, int n, Val val, Node node)
    {
        const double vi = val(i);
        const double ui = node(i);
        int a, b;
        if (lnx < ui) { if (i == 0) return vi;     a = i - 1; b = i; }
        else          { if (i == n - 1) return vi; a = i; b = i + 1; }
        const double va = val(a), vb = val(b), ua = node(a), ub = node(b);
        if (va <= 0. || vb <= 0. || !(ub > ua)) return vi;
        return va + (vb - va) * (lnx - ua) / (ub - ua);
    }

    // Canonical axes as edge vectors, shared with the builder / plotter. PtEdges() = the COARSE axis (archived SF_2022 product,
    // crossx, Pb+Pb placeholder, data panels); PtEdgesRecoEffcy() = the pp24 MC-only product's finer low-pT axis.
    static std::vector<double> PtEdges()  { static const ParamsSet p{}; return p.pair_pt_coarse_bins; }
    static std::vector<double> PtEdgesRecoEffcy() { static const ParamsSet p{}; return p.pair_pt_reco_effcy_bins; }
    static std::vector<double> PtEdgesFor(const std::string& binning)
    {
        if (binning == "pair_pt_reco_effcy_bins") return PtEdgesRecoEffcy();
        if (binning == "pair_pt_coarse_bins") return PtEdges();
        throw std::runtime_error("PairRecoEffRecoBinned: unknown pair_pt_binning '" + binning + "'");
    }
    static std::vector<double> EtaEdges()
    {
        static const CommonEffcyConfig c{};
        std::vector<double> e{c.pair_eta_proj_ranges_coarse_incl_gap.front().first};
        for (const auto& r : c.pair_eta_proj_ranges_coarse_incl_gap) e.push_back(r.second);
        return e;
    }
    static std::vector<double> MinvEdges() { return ParamsSet::SignalMinvRecoEffcyBins(); }

    static void CheckAxis(const TAxis* ax, const std::vector<double>& edges, const std::string& what,
                          const std::string& where)
    {
        if (ax->GetNbins() != (int)edges.size() - 1)
            throw std::runtime_error("PairRecoEffRecoBinned: " + what + " axis of " + where + " has "
                + std::to_string(ax->GetNbins()) + " bins, canonical " + std::to_string(edges.size() - 1));
        for (int i = 1; i <= ax->GetNbins() + 1; ++i)
            if (std::fabs(ax->GetBinLowEdge(i) - edges[i - 1]) > 1e-5)
                throw std::runtime_error("PairRecoEffRecoBinned: " + what + " edge " + std::to_string(i - 1)
                    + " of " + where + " is " + std::to_string(ax->GetBinLowEdge(i)) + ", canonical "
                    + std::to_string(edges[i - 1]));
    }

private:
    // value of 3D cell (1-based bins) with the fallback chain; level 3 / 2 / 1 (inclusive) / 0 (none, returns -1)
    double CellValue(int ix, int iy, int iz, int& level) const
    {
        double v = h_eff->GetBinContent(ix, iy, iz);
        if (v > 0.) { level = 3; return v; }
        v = h_eff2d->GetBinContent(ix, iy);
        if (v > 0.) { level = 2; return v; }
        if (eff_incl > 0.) { level = 1; return eff_incl; }
        level = 0; return -1.0;
    }
    // interpolation node (ln pT) of the level CellValue uses
    double CellNode(int ix, int iy, int iz) const
    {
        if (h_eff->GetBinContent(ix, iy, iz) > 0.) return h_node->GetBinContent(ix, iy, iz);
        if (h_eff2d->GetBinContent(ix, iy) > 0.) return h_node2d->GetBinContent(ix, iy);
        const TAxis* ax = h_eff->GetXaxis();
        return 0.5 * (std::log(ax->GetBinLowEdge(ix)) + std::log(ax->GetBinUpEdge(ix)));
    }
    static double Clamp(double v, const TAxis* a)
    {
        const double lo = a->GetBinCenter(1), hi = a->GetBinCenter(a->GetNbins());
        return v < lo ? lo : (v > hi ? hi : v);
    }
    void CheckCanonicalBinning() const
    {
        const std::vector<double> ept = PtEdgesFor(pt_binning);
        CheckAxis(h_eff->GetXaxis(), ept, "pair-pT", path);
        CheckAxis(h_eff->GetYaxis(), EtaEdges(), "pair-eta", path);
        CheckAxis(h_eff->GetZaxis(), MinvEdges(), "m_mumu", path);
        CheckAxis(h_eff2d->GetXaxis(), ept, "pair-pT (2D)", path);
        if (interp_pt) {
            CheckAxis(h_node->GetXaxis(), ept, "pair-pT (node)", path);
            CheckAxis(h_node2d->GetXaxis(), ept, "pair-pT (node 2D)", path);
            for (int ix = 1; ix <= h_eff->GetNbinsX(); ++ix)   // every measured node must lie inside its bin
                for (int iy = 1; iy <= h_eff->GetNbinsY(); ++iy)
                    for (int iz = 0; iz <= h_eff->GetNbinsZ(); ++iz) {
                        const bool measured = iz ? h_eff->GetBinContent(ix, iy, iz) > 0. : h_eff2d->GetBinContent(ix, iy) > 0.;
                        if (!measured) continue;
                        const double u = iz ? h_node->GetBinContent(ix, iy, iz) : h_node2d->GetBinContent(ix, iy);
                        if (u < std::log(ept[ix - 1]) - 1e-9 || u > std::log(ept[ix]) + 1e-9)
                            throw std::runtime_error("PairRecoEffRecoBinnedEvaluator: pT node outside its bin in " + path);
                    }
        }
        CheckAxis(h_eff2d->GetYaxis(), EtaEdges(), "pair-eta (2D)", path);
    }
};

#endif  // PAIR_RECO_EFF_RECO_BINNED_EVALUATOR_H
