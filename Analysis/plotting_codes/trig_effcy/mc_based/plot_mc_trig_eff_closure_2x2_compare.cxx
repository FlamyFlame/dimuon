// =============================================================================
// plot_mc_trig_eff_closure_2x2_compare.cxx
//
// Closure of the crossx hybrid weight for the four chains of
// docs/tracking/mu4_fine_q_eta_no_dr_scale.md: {mu4 eps = fit only, low-pT interpolation} x
// {coarse, fine low-pT pair-pT axis}, all on 0.1 q*eta bins and eps_dR = f. Diagnosis figures.
// C = sum_{2mu4} w / eps_trig  /  sum_all w, conditional (binomial-correct) errors
// (dr_correction_ratio.h). Views: vs pair pT (eta^pair-summed, per eta^pair panel), vs eta^pair and
// vs m_mumu in the coarse pair-pT panels; signal/ and all_os/.
//
// Usage (from Analysis/plotting_codes/trig_effcy/mc_based/):
//   root -l -b -q 'plot_mc_trig_eff_closure_2x2_compare.cxx+()'
// =============================================================================
#include <algorithm>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include <TCanvas.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TNamed.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>

#include "../../../MuonObjectsParamsAndHelpers/ParamsSet.h"
#include "../../../RDFBasedHistFilling/CommonEffcyConfig.h"
#include "../../../Utilities/proj_range_to_suffix.cxx"
#include "../../../Utilities/Mu4EffLowPtStitch.h"
#include "dr_correction_ratio.h"

namespace {

const std::string kClosureDir =
    "/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_full_sample/mc_trig_eff/closure/";
const std::string kOutDir =
    "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/pp_trigger_efficiency/mc_based/closure_comparison_2x2/";

struct Proc {
    std::string file, label, form;   // form = the mu4_eff_form the file must carry
    int color, marker;
};

TH2D* Get2(TFile* f, const std::string& n)
{
    auto* h = dynamic_cast<TH2D*>(f->Get(n.c_str()));
    if (!h) throw std::runtime_error("closure compare: missing " + n + " in " + f->GetName());
    return h;
}

// one closure ratio, projected over [b1,b2] of the OTHER axis
TH1D* Ratio(TFile* f, const std::string& pre, bool along_x, int b1, int b2, const std::string& tag)
{
    const std::string s = "_epsmc_crossx_hybrid";
    TH2D* hd = Get2(f, pre + "den");
    TH2D* hn = Get2(f, pre + "num" + s);
    TH2D* ha = Get2(f, pre + "numA" + s);
    TH2D* hb = Get2(f, pre + "numB" + s);
    auto P = [&](TH2D* h, const char* t) {
        TH1D* p = along_x ? h->ProjectionX((tag + t).c_str(), b1, b2, "e")
                          : h->ProjectionY((tag + t).c_str(), b1, b2, "e");
        p->SetDirectory(nullptr);
        return p;
    };
    TH1D *d = P(hd, "_d"), *n = P(hn, "_n"), *a = P(ha, "_a"), *b = P(hb, "_b");
    TH1D* r = (TH1D*)n->Clone((tag + "_r").c_str());
    r->SetDirectory(nullptr);
    r->Divide(d);
    SetConditionalRatioErrors(r, d, a, b);
    delete d; delete n; delete a; delete b;
    return r;
}

// pair-pT panels = the coarse pair-pT bins, as bin ranges of the closure's pT_bins_150 axis
std::vector<std::pair<int, int>> CoarsePtPanels(const TAxis* ax)
{
    static const ParamsSet pms{};
    const auto& c = pms.pair_pt_coarse_bins;
    std::vector<std::pair<int, int>> out;
    for (size_t k = 0; k + 1 < c.size(); ++k) {
        const int b1 = ax->FindFixBin(c[k] * (1 + 1e-9)), b2 = ax->FindFixBin(c[k + 1] * (1 - 1e-9));
        if (std::fabs(ax->GetBinLowEdge(b1) - c[k]) > 1e-6 || std::fabs(ax->GetBinUpEdge(b2) - c[k + 1]) > 1e-6)
            throw std::runtime_error("closure compare: coarse pair-pT edges are not edges of the closure axis");
        out.push_back({b1, b2});
    }
    return out;
}

void DrawPanels(const std::string& outdir,
                const std::vector<std::unique_ptr<TFile>>& files, const std::vector<Proc>& procs,
                const std::string& pre, bool along_x, const std::vector<std::pair<int, int>>& ranges,
                const std::vector<std::string>& titles, const std::string& xtitle, bool logx,
                const std::string& png, const std::string& head)
{
    const int np = (int)ranges.size();
    const int ncol = (int)std::ceil(std::sqrt((double)np));
    const int nrow = (int)std::ceil((double)np / ncol);
    TCanvas c("c", "", std::max(520 * ncol, 1000), 430 * nrow + 60);
    TLatex hd; hd.SetNDC(); hd.SetTextFont(42); hd.SetTextSize(np > 1 ? 0.022 : 0.021);
    hd.DrawLatex(0.02, 0.965, head.c_str());
    TPad main("main", "", 0, 0, 1, 0.945);
    main.Draw(); main.cd();
    main.Divide(ncol, nrow, 0.002, 0.002);
    const bool free_pad = np < ncol * nrow;
    std::vector<TObject*> keep;
    for (int ip = 0; ip < np; ++ip) {
        main.cd(ip + 1);
        gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.03);
        gPad->SetTopMargin(0.12); gPad->SetBottomMargin(0.14);
        if (logx) gPad->SetLogx();
        std::vector<TH1D*> rs;
        double lo = 1.0, hi = 1.0;
        for (size_t k = 0; k < procs.size(); ++k) {
            TH1D* r = Ratio(files[k].get(), pre, along_x, ranges[ip].first, ranges[ip].second,
                            Form("%s_%d_%zu", gSystem->BaseName(png.c_str()), ip, k));
            for (int b = 1; b <= r->GetNbinsX(); ++b)
                if (r->GetBinContent(b) > 0.) { lo = std::min(lo, r->GetBinContent(b) - r->GetBinError(b));
                                                hi = std::max(hi, r->GetBinContent(b) + r->GetBinError(b)); }
            rs.push_back(r);
        }
        lo = std::max(lo, 0.0); hi = std::min(hi, 3.0);
        const double pad = 0.08 * std::max(hi - lo, 0.1);
        TH1D* fr = (TH1D*)rs[0]->Clone(Form("fr_%d", ip));
        fr->Reset(); fr->SetDirectory(nullptr);
        fr->SetMinimum(lo - pad); fr->SetMaximum(hi + pad);
        fr->GetXaxis()->SetTitle(xtitle.c_str());
        fr->GetYaxis()->SetTitle("corrected / all pairs");
        fr->GetXaxis()->SetTitleSize(0.055); fr->GetYaxis()->SetTitleSize(0.055);
        fr->GetXaxis()->SetLabelSize(0.048); fr->GetYaxis()->SetLabelSize(0.048);
        fr->GetYaxis()->SetTitleOffset(1.3);
        if (logx) { fr->GetXaxis()->SetMoreLogLabels(); fr->GetXaxis()->SetNoExponent(); }
        fr->Draw("AXIS");
        auto* one = new TLine(fr->GetXaxis()->GetXmin(), 1.0, fr->GetXaxis()->GetXmax(), 1.0);
        one->SetLineStyle(2); one->SetLineColor(kGray + 2); one->Draw();
        keep.push_back(fr); keep.push_back(one);
        // the three series are drawn at small horizontal offsets (+-15 % of the bin width, as
        // graphs) so their error bars stay distinguishable
        for (size_t k = 0; k < rs.size(); ++k) {
            TH1D* r = rs[k];
            auto* g = new TGraphErrors();
            const double off = (double(k) - 0.5 * (rs.size() - 1)) * 0.15;
            for (int b = 1; b <= r->GetNbinsX(); ++b) {
                if (!(r->GetBinContent(b) > 0.)) continue;
                const double xl = r->GetXaxis()->GetBinLowEdge(b), xh = r->GetXaxis()->GetBinUpEdge(b);
                const double x = logx ? std::exp(0.5 * (std::log(xl) + std::log(xh)) + off * std::log(xh / xl))
                                      : 0.5 * (xl + xh) + off * (xh - xl);
                const int i = g->GetN();
                g->SetPoint(i, x, r->GetBinContent(b));
                g->SetPointError(i, 0., r->GetBinError(b));
            }
            g->SetLineColor(procs[k].color); g->SetMarkerColor(procs[k].color);
            g->SetMarkerStyle(procs[k].marker); g->SetMarkerSize(0.8);
            g->Draw("P SAME");
            keep.push_back(g);
            r->SetLineColor(procs[k].color); r->SetMarkerColor(procs[k].color);
            r->SetMarkerStyle(procs[k].marker);
            keep.push_back(r);   // legend handle
        }
        TLatex tx; tx.SetNDC(); tx.SetTextFont(42); tx.SetTextSize(0.055);
        tx.DrawLatex(0.17, 0.91, titles[ip].c_str());
        if (ip == (free_pad ? np - 1 : 0)) {
            if (free_pad) main.cd(np + 1);
            auto* leg = free_pad ? new TLegend(0.08, 0.35, 0.97, 0.90) : new TLegend(0.17, 0.66, 0.97, 0.88);
            leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(free_pad ? 0.065 : 0.045);
            for (size_t k = 0; k < rs.size(); ++k) leg->AddEntry(rs[k], procs[k].label.c_str(), "pe");
            leg->Draw();
            keep.push_back(leg);
        }
    }
    c.SaveAs((outdir + png).c_str());
    for (auto* o : keep) delete o;
}

}  // namespace

void plot_mc_trig_eff_closure_2x2_compare(bool use_tight_wp = true)
{
    const std::string wp = use_tight_wp ? "" : "_medium_wp";   // registry: docs/muon_wp_registry.md
    const std::string outdir = kOutDir + (use_tight_wp ? "" : "medium/");
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0);
    // D36-ARCHIVE macro: with no interpolation units (D45, 2026-11-12) "interp" and "fit" are the same eps.
    if (Mu4FineQEta::InterpUnits().empty())
        throw std::runtime_error("plot_mc_trig_eff_closure_2x2_compare: no interpolation units since D45 -- interp == fit, nothing to compare");
    const std::string stitched = Mu4Stitch::FormToken(true, Mu4FineQEta::DefaultFormName()),
                      fit_only = Mu4Stitch::FormToken(false, Mu4FineQEta::DefaultFormName());
    const std::string stem = kClosureDir + "mc_trig_eff_closure_pp24_full" + wp;
    const std::vector<Proc> procs = {
        {stem + "_mu4fitonly_nocorr.root",        "#varepsilon_{mu4} fit, coarse p_{T}^{pair}",    fit_only, kBlack,     20},
        {stem + "_ptfine_mu4fitonly_nocorr.root", "#varepsilon_{mu4} fit, fine p_{T}^{pair}",      fit_only, kAzure + 1, 21},
        {stem + "_nocorr.root",                   "#varepsilon_{mu4} interp., coarse p_{T}^{pair}", stitched, kRed + 1,   22},
        {stem + "_ptfine_nocorr.root",            "#varepsilon_{mu4} interp., fine p_{T}^{pair}",   stitched, kGreen + 2, 23},
    };
    std::vector<std::unique_ptr<TFile>> files;
    for (const auto& P : procs) {
        files.emplace_back(TFile::Open(P.file.c_str(), "READ"));
        if (!files.back() || files.back()->IsZombie()) throw std::runtime_error("cannot open " + P.file);
        auto* t = dynamic_cast<TNamed*>(files.back()->Get("mu4_eff_form"));
        const std::string form = t ? t->GetTitle() : "fit_only";
        if (form != P.form)
            throw std::runtime_error(P.file + " carries mu4_eff_form '" + form + "', expected " + P.form);
    }
    if (kOutDir.rfind("/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/", 0) != 0)
        throw std::runtime_error("output outside the data area");
    gSystem->mkdir(outdir.c_str(), kTRUE);

    static const CommonEffcyConfig ecfg{};
    const auto& er = ecfg.pair_eta_proj_ranges_coarse_incl_gap;
    TH2D* h0 = Get2(files[0].get(), "h_closure_signal_den");
    const int neta = h0->GetNbinsY();
    if (neta != (int)er.size()) throw std::runtime_error("closure compare: eta axis != pair_eta_proj_ranges_coarse_incl_gap");

    std::vector<std::pair<int, int>> er_bins; std::vector<std::string> er_t;
    for (int i = 1; i <= neta; ++i) { er_bins.push_back({i, i}); er_t.push_back(pairToLegendLabel(er[i - 1])); }
    for (auto& t : er_t) { const size_t p = t.find("q * #eta"); if (p != std::string::npos) t.replace(p, 8, "#eta^{pair}"); }
    const auto pt_panels = CoarsePtPanels(h0->GetXaxis());
    std::vector<std::string> pt_t;
    for (const auto& pr : pt_panels)
        pt_t.push_back(Form("%.4g < p_{T}^{pair} < %.4g GeV", h0->GetXaxis()->GetBinLowEdge(pr.first),
                            h0->GetXaxis()->GetBinUpEdge(pr.second)));
    struct Samp { std::string dir, pre, pre_m, title; };
    for (const Samp& sp : {Samp{"signal/", "h_closure_signal_", "h_closure_signal_minv_", "single-b signal region"},
                           Samp{"all_os/", "h_closure_all_os_", "", "all opposite-sign pairs"}}) {
        const std::string out = outdir + sp.dir, &pre = sp.pre, &pre_m = sp.pre_m, &sample_title = sp.title;
        gSystem->mkdir(out.c_str(), kTRUE);
        const std::string head = "Pythia8 pp, 5.36 TeV (2024 conditions), Tight muons, " + sample_title
                               + ": closure of the cross-section trigger weight";
        DrawPanels(out, files, procs, pre, true, {{1, neta}}, {"#eta^{pair} summed"},
                   "p_{T}^{pair} [GeV]", true, "closure_vs_pair_pt_eta_summed.png", head);
        DrawPanels(out, files, procs, pre, true, er_bins, er_t, "p_{T}^{pair} [GeV]", true,
                   "closure_vs_pair_pt_in_pair_eta.png", head);
        DrawPanels(out, files, procs, pre, false, pt_panels, pt_t, "#eta^{pair}", false,
                   "closure_vs_pair_eta_in_pair_pt.png", head);
        if (!pre_m.empty())   // the closure books the mass view for the signal sample only
            DrawPanels(out, files, procs, pre_m, false, pt_panels, pt_t, "m_{#mu#mu} [GeV]", false,
                       "closure_vs_minv_in_pair_pt.png", head);
    }

    // inclusive numbers, for the log
    for (size_t k = 0; k < procs.size(); ++k) {
        TH2D* d = Get2(files[k].get(), "h_closure_signal_den");
        TH2D* n = Get2(files[k].get(), "h_closure_signal_num_epsmc_crossx_hybrid");
        printf("inclusive C %s : %.5f\n", procs[k].label.c_str(), n->Integral() / d->Integral());
    }
}
