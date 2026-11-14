// =============================================================================
// dr_correction_coarse_dr.h -- COARSE far-dR points for the Pb+Pb (HIJING overlay FULL) dR fits
// (docs/tracking/pbpb_overlay_full_efficiencies.md D13, user 2026-11-14).
//
// The Step-3/4 zoom histograms are filled in 0.05-wide dR bins over [0, 1]. In Pb+Pb the dR
// structure (a small-dR enhancement) lives below dR ~ 0.3; above it the 0.05 bins are flat within
// large statistical fluctuations that pull the fit. This header merges the bins ABOVE a per-step
// threshold into the coarse bins below, keeps the fine bins below it, and forms the ratio from the
// SUMMED num / denom / errA / errB (/ covP / covQ) -- exactly what filling a coarser axis would give
// -- with the same conditional (binomial-correct) errors as every other dR ratio
// (dr_correction_ratio.h SetConditionalRatioErrors). Never an average of per-bin ratios.
//
// THIS FILE IS THE SINGLE SOURCE of the coarse far-dR edges (a fit-point grouping of the filled
// 0.05 axis, not a new filled binning). Every edge must coincide with an edge of the filled axis;
// that is checked, not assumed.
//
// Point abscissa: the bin CENTRE, as for the fine bins. Every coarse bin lies where all the D13 shapes
// are flat at their baseline C (beyond R_p, or beyond R_e for expo_enh where the excess is < 1 % of
// A), so the abscissa inside a coarse bin does not move the fit; bin centres also keep the SS and OS
// series on identical x (the plotter's SS/OS ratio pad matches points by x). Fits use EX0.
// =============================================================================
#ifndef DR_CORRECTION_COARSE_DR_H
#define DR_CORRECTION_COARSE_DR_H

#include "dr_correction_ratio.h"
#include "dr_correction_cell_groups.h"

#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH3D.h>

#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// Coarse edges ABOVE the fine region: the first edge is the threshold (fine 0.05 bins below it).
// Step 3 (cross term): fine below 0.4; Step 4 (single leg): fine below 0.3 (user 2026-11-14).
// Width 0.2 = 4x the filled 0.05 (last Step-4 bin 0.3 wide, the flattest, sparsest part).
inline const std::vector<double>& DrCoarseFarEdges(int step)
{
    static const std::vector<double> s3 = {0.4, 0.6, 0.8, 1.0};
    static const std::vector<double> s4 = {0.3, 0.5, 0.7, 1.0};
    if (step == 3) return s3;
    if (step == 4) return s4;
    throw std::runtime_error("DrCoarseFarEdges: step must be 3 or 4, got " + std::to_string(step));
}

// Full edge list on the filled axis `ax`: every filled edge below the threshold, then the coarse
// edges. Throws if a coarse edge is not an edge of the filled axis or the axis does not reach the
// last coarse edge.
inline std::vector<double> DrCoarseEdgeList(const TAxis* ax, int step)
{
    const std::vector<double>& far = DrCoarseFarEdges(step);
    const double thr = far.front();
    std::vector<double> e;
    for (int i = 1; i <= ax->GetNbins() + 1; ++i) {
        const double lo = ax->GetBinLowEdge(i);
        if (lo < thr - 1e-9) e.push_back(lo);
    }
    for (double c : far) {
        bool found = false;
        for (int i = 1; i <= ax->GetNbins() + 1; ++i)
            if (std::fabs(ax->GetBinLowEdge(i) - c) < 1e-9) { found = true; break; }
        if (!found)
            throw std::runtime_error("DrCoarseEdgeList: coarse edge " + std::to_string(c)
                                     + " is not an edge of the filled dR axis");
        e.push_back(c);
    }
    return e;
}

// Ratio of ONE fit cell (union of pair-pT x pair-eta sub-ranges, as DrCellRatioMultiRange) on the
// coarse-far dR grid, returned as the graph that is fitted: x = bin centre,
// y = ratio, ey = conditional error, ex = 0. Bins with zero error (empty denominator) are dropped,
// as in the fine-bin path. Only bins inside [lo, hi] (bin CENTRE test, as the fine path) are kept.
inline TGraphErrors* DrCoarseCellGraph(TH3D* hn, TH3D* hd, TH3D* ha, TH3D* hb, TH3D* hp, TH3D* hq,
                                       const DrAxisGroups& Gpt, const DrAxisGroups& Geta,
                                       int iy, int iz, int step, double lo, double hi,
                                       const char* nm_in)
{
    const std::string name(nm_in);   // own copy: callers may pass a Form() buffer that later calls reuse
    const char* nm = name.c_str();
    if (iy < 0 || iy > Gpt.n || iz < 0 || iz > Geta.n)
        throw std::runtime_error("DrCoarseCellGraph: fit cell (" + std::to_string(iy) + "," + std::to_string(iz)
                                 + ") out of range [0," + std::to_string(Gpt.n) + "]x[0," + std::to_string(Geta.n) + "]");
    const int npt = hn->GetYaxis()->GetNbins(), neta = hn->GetZaxis()->GetNbins();
    std::vector<std::pair<int,int>> yr = (iy == 0) ? std::vector<std::pair<int,int>>{{1, npt}}
                                                   : Gpt.ranges[iy - 1];
    std::vector<std::pair<int,int>> zr = (iz == 0) ? std::vector<std::pair<int,int>>{{1, neta}}
                                                   : Geta.ranges[iz - 1];
    TH1D *n = nullptr, *d = nullptr, *a = nullptr, *b = nullptr, *p = nullptr, *q = nullptr;
    int idx = 0;
    for (const auto& y : yr)
        for (const auto& z : zr) {
            const std::string t = std::string(nm) + "_cs" + std::to_string(idx++);
            auto pr = [&](TH3D* h, const char* s) -> TH1D* {
                return h ? h->ProjectionX((t + s).c_str(), y.first, y.second, z.first, z.second, "e")
                         : nullptr;
            };
            TH1D *nn = pr(hn, "_n"), *dd = pr(hd, "_d"), *aa = pr(ha, "_a"), *bb = pr(hb, "_b"),
                 *pp = pr(hp, "_p"), *qq = pr(hq, "_q");
            if (!n) { n = nn; d = dd; a = aa; b = bb; p = pp; q = qq; continue; }
            n->Add(nn); d->Add(dd); a->Add(aa); b->Add(bb);
            if (p) p->Add(pp);
            if (q) q->Add(qq);
            delete nn; delete dd; delete aa; delete bb; delete pp; delete qq;
        }

    const std::vector<double> e = DrCoarseEdgeList(n->GetXaxis(), step);
    const int nc = (int)e.size() - 1;
    auto rb = [&](TH1D*& h) {
        if (!h) return;
        TH1D* r = (TH1D*)h->Rebin(nc, (std::string(h->GetName()) + "_rb").c_str(), e.data());
        r->SetDirectory(nullptr);
        delete h;
        h = r;
    };
    rb(n); rb(d); rb(a); rb(b); rb(p); rb(q);

    auto* r = (TH1D*)n->Clone((std::string(nm) + "_ratio").c_str());
    r->SetDirectory(nullptr);
    r->Divide(d);
    SetConditionalRatioErrors(r, d, a, b, p, q);

    auto* g = new TGraphErrors();
    g->SetName(nm);
    int k = 0;
    for (int i = 1; i <= r->GetNbinsX(); ++i) {
        const double xc = r->GetBinCenter(i);
        if (xc < lo || xc > hi) continue;
        const double ey = r->GetBinError(i);
        if (ey <= 0.) continue;
        g->SetPoint(k, xc, r->GetBinContent(i));
        g->SetPointError(k, 0., ey);
        ++k;
    }
    delete n; delete d; delete a; delete b; delete p; delete q; delete r;
    return g;
}

#endif  // DR_CORRECTION_COARSE_DR_H
