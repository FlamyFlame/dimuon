// =================================================================================================
// plot_overlay_fullsim_pair_reco_eff_pt_binning_compr.cxx
//
// HIJING overlay (Pb+Pb 2024 FULL), ONE FCal centrality bin per call: the RECO-binned pair reco efficiency
// eps^reco_S = N[R_S](reco; truth anywhere, D11) / N[T_S](truth) on the two pair-pT axes overlaid per subplot,
//   coarse = ParamsSet::pair_pt_coarse_bins     (opt-in _ptcoarse; the Pb+Pb nominal until D17)
//   fine   = ParamsSet::pair_pt_reco_effcy_bins (the pp24 AND, since D17 2026-11-23, the Pb+Pb nominal; coarse cells 1-3
//            split 4/4/2, identical above) -- the evidence for D17 (pbpb_overlay_full_efficiencies.md). Same three figures and page
// layout as the reco- vs truth-binned views of plot_pp24_fullsim_pair_reco_eff_reco_binned.cxx (whose helpers are
// reused); every point is a ratio of SUMMED counts over its cells (reco_binned_cells.h), never a ratio projection.
//
// Inputs (both from GetPairRecoEffSample("overlay", 24, ctr_bin); the coarse one with env PAIR_RECO_EFF_OVERLAY_PTCOARSE=1
// set inside this macro and restored afterwards -- the "_ptcoarse" label then comes from the single source):
//   <sample>/reco_eff/pair_bin_migration_hijing_overlay_pbpb24_full_ctr<lo>_<hi>[_ptcoarse].root
//   <sample>/reco_eff/pair_reco_eff_reco_binned_hijing_overlay_pbpb24_full_ctr<lo>_<hi>[_ptcoarse].root
// Checks (THROW): every fine edge set contains every coarse edge; T, R (truth anywhere, D11), TR of the fine cells summed onto
// each coarse cell == the coarse cells (relative 1e-9); each axis' cells == its applied product; centrality TNamed.
//
// Figures (<sample>/plots/reco_eff_pair/<wp>/ctr<lo>_<hi>/reco_binned/pt_binning_comparison/):
//   vs_pair_pt/pair_pt_in_pair_eta_bins_<wp>WP.png   per eta^pair cell: coarse and fine series vs pair pT (horizontal
//                                                    bars = the pT bin), m-integrated
//   vs_pair_eta/pair_eta_in_pair_pt_bins_<wp>WP.png  per COARSE pT panel: coarse series + one series per fine sub-bin
//   vs_minv/minv_in_pair_pt_bins_<wp>WP.png          of that panel (in panels >= 25.85 GeV the one sub-bin = the coarse bin)
//   pt_binning_values_<wp>WP.txt
// Ratio pad: eps(fine bin) / eps(coarse bin containing it), same eta/m cell. The fine bin is a SUBSET of the coarse bin,
// so the two are positively correlated; the drawn error is the fine bin's (asymmetric) error / eps_coarse only.
// Main-pad errors = AsymErr of the reco-binned series (max(linear propagation, Wilson at N_eff[T])), as in the
// reco- vs truth-binned figures. Points beyond the ratio frame: arrows at the frame edge.
//
// Usage (from Analysis/plotting_codes/reco_effcy/reco_binned/):
//   root -l -b -q 'plot_overlay_fullsim_pair_reco_eff_pt_binning_compr.cxx+(0)'          // 0-5 %, Tight
//   root -l -b -q 'plot_overlay_fullsim_pair_reco_eff_pt_binning_compr.cxx+(3, false)'   // 20-30 %, Medium
// =================================================================================================
#include "plot_pp24_fullsim_pair_reco_eff_reco_binned.cxx"

namespace ptcompr {

struct Series {
    std::string label;                 // legend text
    int color = kBlack, marker = 20;
    std::vector<double> xlo, xhi;      // x bin of each point
    std::vector<CellRatio> pts;        // reco-binned eps per x bin
    std::vector<double> parent_eps;    // eps of the coarse bin containing the point (ratio pad); <= 0: no ratio
    bool xbars = false;                // draw the x bin as horizontal error bar
};
struct Panel { std::string label; std::vector<Series> s; bool legend = false; };
struct Fig { std::string path, xtitle, extra; std::vector<double> xedges; bool logx = false; std::vector<Panel> panels; };

// index of the coarse bin containing [lo, hi] (fine edges are a superset of the coarse ones; checked by the caller)
int Parent(const std::vector<double>& ec, double lo, double hi)
{
    for (size_t i = 0; i + 1 < ec.size(); ++i)
        if (lo > ec[i] - 1e-6 && hi < ec[i + 1] + 1e-6) return (int)i;
    throw std::runtime_error(Form("pt_binning_compr: fine bin [%g, %g] lies in no coarse bin", lo, hi));
}

double XAt(const Fig& F, double lo, double hi, double f)
{ return F.logx ? std::exp(std::log(lo) + f * (std::log(hi) - std::log(lo))) : lo + f * (hi - lo); }

void Draw(const Fig& F, const std::string& header, const std::string& wp_text, const std::vector<std::pair<int, std::string>>& head_legend)
{
    const int np = F.panels.size();
    const int ncol = (np <= 3) ? np : (int)std::ceil(std::sqrt((double)np));   // ncols >= nrows
    const int nrow = (int)std::ceil((double)np / ncol);
    const int hstrip = 150, hpanel = 450;
    const double fsplit = 0.30;
    const double rlo = 0.5, rhi = 1.5;
    TCanvas c("c_cmp", "", 430 * ncol, hpanel * nrow + hstrip);
    const double fh = (double)hstrip / ((double)hpanel * nrow + hstrip);
    TPad* head = new TPad("head", "", 0.0, 1.0 - fh, 1.0, 1.0);
    TPad* body = new TPad("body", "", 0.0, 0.0, 1.0, 1.0 - fh);
    head->SetFillStyle(0); body->SetFillStyle(0);
    head->Draw(); body->Draw();

    // graphs: main + ratio per (panel, series)
    std::vector<std::vector<TGraphAsymmErrors*>> g(np), gr(np);
    std::vector<std::vector<std::pair<double, bool>>> arrows(np);   // (x, up) off-frame ratio points
    std::vector<std::vector<int>> arrow_col(np);
    double ymax = 1.1;
    for (int p = 0; p < np; ++p) {
        const Panel& P = F.panels[p];
        const int ns = P.s.size();
        for (int s = 0; s < ns; ++s) {
            const Series& S = P.s[s];
            auto* gm = new TGraphAsymmErrors();
            auto* gq = new TGraphAsymmErrors();
            // offsets inside the x bin so overlapping series stay visible: series s of ns at (s+1)/(ns+1)
            const double f = S.xbars ? (s == 0 ? 0.42 : 0.58) : (double)(s + 1) / (ns + 1);
            for (size_t b = 0; b < S.pts.size(); ++b) {
                const CellRatio& r = S.pts[b];
                if (!r.measured) continue;
                const double x = XAt(F, S.xlo[b], S.xhi[b], f);
                const auto [elo, ehi] = AsymErr(r, 0);
                const int n = gm->GetN();
                gm->SetPoint(n, x, r.eps);
                gm->SetPointError(n, S.xbars ? x - S.xlo[b] : 0., S.xbars ? S.xhi[b] - x : 0., elo, ehi);
                ymax = std::max(ymax, 1.08 * (r.eps + ehi));
                if (s == 0 || S.parent_eps[b] <= 0) continue;   // ratio: fine series only
                const double q = r.eps / S.parent_eps[b];
                if (q >= rlo && q <= rhi) {
                    const int m = gq->GetN();
                    gq->SetPoint(m, x, q);
                    gq->SetPointError(m, 0., 0., elo / S.parent_eps[b], ehi / S.parent_eps[b]);
                } else { arrows[p].push_back({x, q > rhi}); arrow_col[p].push_back(S.color); }
            }
            for (auto* gg : {gm, gq}) {
                gg->SetMarkerStyle(S.marker); gg->SetMarkerColor(S.color); gg->SetLineColor(S.color);
                gg->SetLineWidth(2); gg->SetMarkerSize(1.0);
            }
            g[p].push_back(gm); gr[p].push_back(gq);
        }
    }

    head->cd();
    {
        const double sz = (ncol <= 2 ? 0.20 : 0.24) * 110.0 / hstrip;
        TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(sz);
        double y = 0.80;
        t.DrawLatex(0.02, y, header.c_str());
        t.SetTextAlign(31); t.DrawLatex(0.98, y, wp_text.c_str()); t.SetTextAlign(11);
        y -= 1.35 * sz;
        t.DrawLatex(0.02, y, "All opposite-sign pairs, truth signal region; N_{reco} incl. detector-gap cuts; reco-binned #varepsilon");
        y -= 1.35 * sz;
        t.DrawLatex(0.02, y, F.extra.c_str());
        TLegend* leg = new TLegend(0.02, 0.04, 0.98, y - 0.5 * sz);
        leg->SetNColumns(2); leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(sz);
        // legend entries refer to the series index in panel 0 with the most series
        int pref = 0;
        for (int p = 0; p < np; ++p) if (g[p].size() > g[pref].size()) pref = p;
        for (const auto& [s, txt] : head_legend) leg->AddEntry(g[pref][s], txt.c_str(), "lp");
        leg->Draw();
    }
    body->cd();
    body->Divide(ncol, nrow);
    for (int p = 0; p < np; ++p) {
        const Panel& P = F.panels[p];
        body->cd(p + 1);
        TVirtualPad* cell = gPad;
        TPad* top = new TPad(Form("top%d", p), "", 0.0, fsplit, 1.0, 1.0);
        TPad* bot = new TPad(Form("bot%d", p), "", 0.0, 0.0, 1.0, fsplit);
        top->SetLeftMargin(0.14); top->SetRightMargin(0.04); top->SetTopMargin(0.12); top->SetBottomMargin(0.02);
        bot->SetLeftMargin(0.14); bot->SetRightMargin(0.04); bot->SetTopMargin(0.04); bot->SetBottomMargin(0.36);
        for (TPad* q : {top, bot}) { q->SetTicks(1, 1); q->SetLogx(F.logx); q->SetFillStyle(0); }
        top->Draw(); bot->Draw();

        top->cd();
        const double ts = 0.052 / (1.0 - fsplit) * 0.75;
        auto* fr = new TH1D(Form("fr%d", p), "", (int)F.xedges.size() - 1, F.xedges.data());
        fr->SetDirectory(nullptr); fr->SetStats(0);
        fr->GetXaxis()->SetLabelSize(0); fr->GetXaxis()->SetTitleSize(0);
        fr->GetYaxis()->SetTitle("#varepsilon_{reco}^{pair}");
        fr->GetYaxis()->SetRangeUser(0.0, P.legend ? 1.45 * ymax : ymax);
        fr->GetYaxis()->SetTitleSize(ts); fr->GetYaxis()->SetLabelSize(0.85 * ts); fr->GetYaxis()->SetTitleOffset(1.2);
        fr->Draw("AXIS");
        TLine* one = new TLine(F.xedges.front(), 1.0, F.xedges.back(), 1.0);
        one->SetLineStyle(2); one->SetLineColor(kGray + 1); one->Draw();
        for (int s = (int)g[p].size() - 1; s >= 0; --s) g[p][s]->Draw("P SAME");   // coarse on top
        TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(ts);
        t.DrawLatex(0.17, 0.905, P.label.c_str());
        if (P.legend) {   // fine sub-bin ranges of this coarse panel
            TLegend* pl = new TLegend(0.17, 0.62, 0.95, 0.88);
            pl->SetNColumns(2); pl->SetBorderSize(0); pl->SetFillStyle(0); pl->SetTextSize(0.80 * ts);
            for (size_t s = 1; s < P.s.size(); ++s) pl->AddEntry(g[p][s], P.s[s].label.c_str(), "p");
            pl->Draw();
        }

        bot->cd();
        const double bs = ts * (1.0 - fsplit) / fsplit;
        auto* fb = new TH1D(Form("fb%d", p), "", (int)F.xedges.size() - 1, F.xedges.data());
        fb->SetDirectory(nullptr); fb->SetStats(0);
        fb->GetYaxis()->SetRangeUser(rlo, rhi);
        fb->GetYaxis()->SetNdivisions(504);
        fb->GetYaxis()->SetTitle("fine / coarse");
        fb->GetYaxis()->SetTitleSize(bs); fb->GetYaxis()->SetLabelSize(0.85 * bs);
        fb->GetYaxis()->SetTitleOffset(1.2 * fsplit / (1.0 - fsplit));
        fb->GetXaxis()->SetTitle(F.xtitle.c_str());
        fb->GetXaxis()->SetTitleSize(bs); fb->GetXaxis()->SetLabelSize(0.85 * bs); fb->GetXaxis()->SetTitleOffset(1.0);
        fb->GetXaxis()->SetNoExponent(); fb->GetXaxis()->SetMoreLogLabels(F.logx);
        fb->GetXaxis()->SetTickLength(0.03 * (1.0 - fsplit) / fsplit);
        fb->Draw("AXIS");
        TLine* l1 = new TLine(F.xedges.front(), 1.0, F.xedges.back(), 1.0);
        l1->SetLineStyle(2); l1->SetLineColor(kGray + 1); l1->Draw();
        for (size_t s = 1; s < gr[p].size(); ++s) if (gr[p][s]->GetN() > 0) gr[p][s]->Draw("P SAME");
        for (size_t a = 0; a < arrows[p].size(); ++a) {
            const auto [x, up] = arrows[p][a];
            const double y0 = up ? rhi - 0.40 * (rhi - rlo) : rlo + 0.40 * (rhi - rlo);
            const double y1 = up ? rhi - 0.03 * (rhi - rlo) : rlo + 0.03 * (rhi - rlo);
            auto* ar = new TArrow(x, y0, x, y1, 0.02, "|>");
            ar->SetLineColor(arrow_col[p][a]); ar->SetFillColor(arrow_col[p][a]); ar->SetLineWidth(2);
            ar->Draw();
        }
        cell->cd();
    }
    gSystem->mkdir(gSystem->DirName(F.path.c_str()), kTRUE);
    c.SaveAs(F.path.c_str());
}

void Table(std::ofstream& tab, const Fig& F)
{
    tab << "\n### " << gSystem->BaseName(F.path.c_str()) << "  (x = " << Ascii(F.xtitle) << "; " << Ascii(F.extra) << ")\n";
    for (const auto& P : F.panels) {
        tab << "  [" << Ascii(P.label) << "]\n";
        for (const auto& S : P.s) {
            tab << "    series: " << Ascii(S.label) << "\n";
            for (size_t b = 0; b < S.pts.size(); ++b) {
                const CellRatio& r = S.pts[b];
                const auto e = AsymErr(r, 0);
                const std::string sv = r.measured ? std::string(Form("%.4f -%.4f +%.4f", r.eps, e.first, e.second)) : std::string("-");
                const std::string sq = (r.measured && S.parent_eps[b] > 0)
                                           ? std::string(Form("%.4f", r.eps / S.parent_eps[b])) : std::string("-");
                tab << Form("      [%g,%g]  eps ", S.xlo[b], S.xhi[b]) << sv << "   /coarse " << sq
                    << Form("   N[R]=%.4g N[T]=%.4g Neff[T]=%.0f\n", r.nR, r.nT, r.NeffT());
            }
        }
    }
}

// cells of C equal to the sum of the cells of Fn (fine pT bins mapped to their coarse parent)
void CheckSummed(const MigrationCells& Cc, const MigrationCells& Cf, const std::vector<int>& parent)
{
    const int neta = Cc.neta, nm = Cc.nm;
    double maxrel = 0;
    for (int i = 0; i < Cc.npt; ++i)
        for (int j = 0; j < neta; ++j)
            for (int k = 0; k < nm; ++k) {
                std::vector<int> fc;
                for (int f = 0; f < Cf.npt; ++f) if (parent[f] == i) fc.push_back(Cf.Cell(f, j, k));
                const CellRatio rf = RatioOverCells(Cf, fc), rc = RatioOverCells(Cc, {Cc.Cell(i, j, k)});
                for (auto [a, b] : {std::pair<double, double>{rf.nT, rc.nT}, {rf.nR, rc.nR}, {rf.nTR, rc.nTR}})
                    maxrel = std::max(maxrel, std::fabs(a - b) / std::max(std::fabs(b), 1e-300) * (b != 0 || a != 0));
            }
    if (maxrel > 1e-9) throw std::runtime_error(Form("pt_binning_compr: fine cells summed differ from coarse by %g (rel)", maxrel));
    std::cout << "[check] fine cells summed onto coarse == coarse cells (T, R, TR; max rel diff " << maxrel << ")\n";
}

// cells == applied product (same check as PlotPairRecoEffRecoBinned)
void CheckProduct(const PairRecoEffSample& S, const MigrationCells& C, TFile* fm, bool tight_WP)
{
    PairRecoEffRecoBinnedEvaluator ev;
    ev.Load(S.RecoBinnedFile(), tight_WP);
    if (ev.pt_binning != S.pt_binning_name)
        throw std::runtime_error("product pT binning '" + ev.pt_binning + "' != sample's '" + S.pt_binning_name + "'");
    const std::string want = Form("%s %d-%d %%", S.ctr_kind.c_str(), S.ctr_lo, S.ctr_hi);
    std::unique_ptr<TFile> fp(TFile::Open(S.RecoBinnedFile().c_str(), "READ"));
    if (!fp || fp->IsZombie()) throw std::runtime_error("cannot open product " + S.RecoBinnedFile());
    for (TFile* f : {fm, fp.get()}) {
        auto* tc = dynamic_cast<TNamed*>(f->Get("centrality"));
        if (!tc || std::string(tc->GetTitle()).rfind(want, 0) != 0)
            throw std::runtime_error(std::string(f->GetName()) + ": centrality TNamed missing/different, expected '" + want + "'");
    }
    double maxdiff = 0;
    for (int i = 0; i < C.npt; ++i) for (int j = 0; j < C.neta; ++j) for (int k = 0; k < C.nm; ++k) {
        const CellRatio r = RatioOverCells(C, {C.Cell(i, j, k)});
        maxdiff = std::max(maxdiff, std::fabs((r.measured ? r.eps : 0.) - ev.h_eff->GetBinContent(i + 1, j + 1, k + 1)));
    }
    if (maxdiff > 1e-9) throw std::runtime_error(S.RecoBinnedFile() + ": cells differ from the product by " + std::to_string(maxdiff));
    std::cout << "[check] " << S.pt_binning_name << " cells == product (max |diff| " << maxdiff << ")\n";
}

}  // namespace ptcompr

void plot_overlay_fullsim_pair_reco_eff_pt_binning_compr(int ctr_bin = 0, bool tight_WP = true)
{
    using namespace ptcompr;
    using ptcompr::Fig; using ptcompr::Panel; using ptcompr::Draw; using ptcompr::Table;
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0);
    using EV = PairRecoEffRecoBinnedEvaluator;

    // the two samples: fine (env unset = the overlay default, D17) and coarse (env PAIR_RECO_EFF_OVERLAY_PTCOARSE = 1),
    // labels/axes from GetPairRecoEffSample
    const char* env0 = gSystem->Getenv("PAIR_RECO_EFF_OVERLAY_PTCOARSE");
    const std::string env_saved = env0 ? env0 : "";
    gSystem->Unsetenv("PAIR_RECO_EFF_OVERLAY_PTCOARSE");
    const PairRecoEffSample Sf = GetPairRecoEffSample("overlay", 24, ctr_bin);
    gSystem->Setenv("PAIR_RECO_EFF_OVERLAY_PTCOARSE", "1");
    const PairRecoEffSample Sc = GetPairRecoEffSample("overlay", 24, ctr_bin);
    if (env0) gSystem->Setenv("PAIR_RECO_EFF_OVERLAY_PTCOARSE", env_saved.c_str()); else gSystem->Unsetenv("PAIR_RECO_EFF_OVERLAY_PTCOARSE");
    if (Sc.pt_binning_name != "pair_pt_coarse_bins" || Sf.pt_binning_name != "pair_pt_reco_effcy_bins")
        throw std::runtime_error("pt_binning_compr: unexpected sample axes " + Sc.pt_binning_name + " / " + Sf.pt_binning_name);

    const std::vector<double> ec = Sc.pt_edges, ef = Sf.pt_edges, eeta = EV::EtaEdges(), em = EV::MinvEdges();
    const int npc = ec.size() - 1, npf = ef.size() - 1, neta = eeta.size() - 1, nm = em.size() - 1;
    for (double e : ec)
        if (std::none_of(ef.begin(), ef.end(), [&](double x) { return std::fabs(x - e) < 1e-5; }))
            throw std::runtime_error(Form("pt_binning_compr: coarse edge %g is not a fine edge", e));
    std::vector<int> parent(npf);
    for (int f = 0; f < npf; ++f) parent[f] = Parent(ec, ef[f], ef[f + 1]);

    const std::string wp = tight_WP ? "tight" : "medium";
    const std::string wp_text = tight_WP ? "Tight muons" : "Medium muons";
    std::unique_ptr<TFile> fmc(TFile::Open(Sc.MigrationFile().c_str(), "READ"));
    std::unique_ptr<TFile> fmf(TFile::Open(Sf.MigrationFile().c_str(), "READ"));
    if (!fmc || fmc->IsZombie()) throw std::runtime_error("cannot open " + Sc.MigrationFile());
    if (!fmf || fmf->IsZombie()) throw std::runtime_error("cannot open " + Sf.MigrationFile());
    const MigrationCells Cc = LoadMigrationCells(fmc.get(), wp, npc, neta, nm);
    const MigrationCells Cf = LoadMigrationCells(fmf.get(), wp, npf, neta, nm);
    CheckProduct(Sc, Cc, fmc.get(), tight_WP);
    CheckProduct(Sf, Cf, fmf.get(), tight_WP);
    CheckSummed(Cc, Cf, parent);

    const std::string outdir = Sf.PlotDir(wp, "reco_binned") + "pt_binning_comparison/";   // the nominal (fine) plot tree
    const std::string lab_c = Form("coarse p_{T}^{pair} bins (%d)", npc);
    const std::string lab_f = Form("fine low-p_{T} p_{T}^{pair} bins (%d)", npf);
    const int fine_col[4] = {kRed + 1, kBlue + 1, kGreen + 2, kMagenta + 1};
    const int fine_mk[4] = {24, 25, 26, 32};
    int max_sub = 0;
    for (int i = 0; i < npc; ++i) max_sub = std::max<int>(max_sub, std::count(parent.begin(), parent.end(), i));
    if (max_sub > 4) throw std::runtime_error("pt_binning_compr: more than 4 fine sub-bins per coarse bin; extend the palette");

    std::vector<std::pair<Fig, std::vector<std::pair<int, std::string>>>> figs;
    {   // pair pT in eta^pair cells
        Fig F; F.path = outdir + "vs_pair_pt/pair_pt_in_pair_eta_bins_" + wp + "WP.png";
        F.xtitle = "p_{T}^{pair} [GeV]"; F.xedges = ec; F.logx = true;
        F.extra = Form("%g < m_{#mu#mu} < %g GeV (integrated)", em.front(), em.back());
        for (int j = 0; j < neta; ++j) {
            Panel P; P.label = EtaLabel(eeta, j);
            Series c; c.label = lab_c; c.color = kBlack; c.marker = 20; c.xbars = true;
            std::vector<double> eps_c(npc, 0.);
            for (int i = 0; i < npc; ++i) {
                c.xlo.push_back(ec[i]); c.xhi.push_back(ec[i + 1]);
                c.pts.push_back(RatioOverCells(Cc, CellsIn(Cc, i, i, j, j, 0, nm - 1)));
                eps_c[i] = c.pts.back().measured ? c.pts.back().eps : 0.;
                c.parent_eps.push_back(0.);
            }
            Series f; f.label = lab_f; f.color = kRed + 1; f.marker = 24; f.xbars = true;
            for (int i = 0; i < npf; ++i) {
                f.xlo.push_back(ef[i]); f.xhi.push_back(ef[i + 1]);
                f.pts.push_back(RatioOverCells(Cf, CellsIn(Cf, i, i, j, j, 0, nm - 1)));
                f.parent_eps.push_back(eps_c[parent[i]]);
            }
            P.s = {c, f};
            F.panels.push_back(P);
        }
        figs.push_back({F, {{0, lab_c}, {1, lab_f}}});
    }
    // eta^pair / m in coarse pT panels: coarse + fine sub-bins of that panel
    for (int view = 0; view < 2; ++view) {
        const bool is_eta = (view == 0);
        Fig F;
        F.path = outdir + (is_eta ? "vs_pair_eta/pair_eta_in_pair_pt_bins_" : "vs_minv/minv_in_pair_pt_bins_") + wp + "WP.png";
        F.xtitle = is_eta ? "#eta^{pair}" : "m_{#mu#mu} [GeV]";
        F.xedges = is_eta ? eeta : em;
        F.extra = is_eta ? Form("%g < m_{#mu#mu} < %g GeV (integrated)", em.front(), em.back())
                         : Form("%.1f < #eta^{pair} < %.1f (integrated)", eeta.front(), eeta.back());
        const int nx = F.xedges.size() - 1;
        auto cells = [&](const MigrationCells& C, int i, int x) {
            return is_eta ? CellsIn(C, i, i, x, x, 0, nm - 1) : CellsIn(C, i, i, 0, neta - 1, x, x);
        };
        for (int i = 0; i < npc; ++i) {
            Panel P; P.label = PtLabel(ec, i);
            Series c; c.label = "coarse p_{T}^{pair} bin (panel range)"; c.color = kBlack; c.marker = 20;
            for (int x = 0; x < nx; ++x) {
                c.xlo.push_back(F.xedges[x]); c.xhi.push_back(F.xedges[x + 1]);
                c.pts.push_back(RatioOverCells(Cc, cells(Cc, i, x))); c.parent_eps.push_back(0.);
            }
            P.s.push_back(c);
            int n = 0;
            for (int fb = 0; fb < npf; ++fb) {
                if (parent[fb] != i) continue;
                Series f; f.color = fine_col[n]; f.marker = fine_mk[n];
                f.label = Form("%.4g-%.4g GeV", ef[fb], ef[fb + 1]);
                for (int x = 0; x < nx; ++x) {
                    f.xlo.push_back(F.xedges[x]); f.xhi.push_back(F.xedges[x + 1]);
                    f.pts.push_back(RatioOverCells(Cf, cells(Cf, fb, x)));
                    f.parent_eps.push_back(c.pts[x].measured ? c.pts[x].eps : 0.);
                }
                P.s.push_back(f);
                ++n;
            }
            P.legend = true;
            F.panels.push_back(P);
        }
        figs.push_back({F, {{0, "coarse p_{T}^{pair} bin (panel range)"},
                            {1, "fine low-p_{T} sub-bins (open markers; ranges in each panel)"}}});
    }

    gSystem->mkdir(outdir.c_str(), kTRUE);
    std::ofstream tab(outdir + "pt_binning_values_" + wp + "WP.txt");
    tab << "Reco-binned pair reco efficiency eps^reco_S = N[R_S](reco; truth anywhere, D11) / N[T_S](truth), " << Sc.text_table << ", "
        << wp_text << ", all truth OS pairs: COARSE pair-pT axis (" << Sc.pt_binning_name << ") vs FINE (" << Sf.pt_binning_name << ").\n"
        << "Errors: value -lower +upper (68 %), per side max(linear propagation, Wilson at N_eff[T] with eps capped at 1).\n"
        << "/coarse = eps(fine bin)/eps(coarse bin containing it), same eta/m cell (fine is a subset of coarse: correlated).\n"
        << "Inputs " << Sc.MigrationFile() << "\n       " << Sf.MigrationFile() << "\n";
    for (const auto& [F, hl] : figs) { Draw(F, Sc.text_reco_binned, wp_text, hl); Table(tab, F); }
    tab.close();
    std::cout << "[done] " << figs.size() << " figures -> " << outdir << std::endl;
}
