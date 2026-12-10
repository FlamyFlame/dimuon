// plot_raa_version_compr.cxx -- R_AA of two input versions, old vs new, for the three main R_AA views
// (RAA_plotting mode 6: 1 = vs pair pT per centrality, 2 = vs eta^pair per centrality, 3 = vs centrality per pair-pT group).
// The R_AA is computed by RAAPlotting itself (same code path, compute_only, input override) -- nothing is recomputed here.
// One panel per line of the original plot; upper pad old vs new, lower pad new/old (no error bars: both versions use the SAME
// events, so the statistical errors are almost fully correlated and an uncorrelated ratio error would be meaningless).
// DIAGNOSIS plot (version cross-check, docs/tracking/crossx_raa_propagation_20261210.md); written to the data area only.
//
//   root -l -b -q 'plot_raa_version_compr.cxx()'
#include "RAA_plotting.cxx"

namespace RAAVersionCompr {

const std::string kData = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/";

struct Version {
    std::string label, pp;
    std::vector<std::string> pbpb;   // years 23, 24, 25, 26 (RAA_plotting mode-6 order)
};

Version OldVersion()
{
    const std::string b = kData + "plots/single_b_analysis/backup_pre_raa20261210/inputs/";
    Version v{"2026-12-03", b + "pp_2024/histograms_real_pairs_pp_2024_2mu4_nominal.root", {}};
    for (int y : {23, 24, 25, 26})
        v.pbpb.push_back(b + Form("pbpb/histograms_real_pairs_pbpb_20%d_single_mu4_no_trg_plots_nominal.root", y));
    return v;
}
Version NewVersion() { return {"2026-12-10", "", {}}; }   // empty = RAA_plotting's own (current) inputs

std::vector<TH1D*> Compute(int mode, const Version& v, std::vector<std::string>& labels, const std::string& tag)
{
    RAAPlotting p(mode, 6);
    p.subtract_ss = true;
    p.compute_only = true;
    p.pp_infile_override = v.pp;
    p.pbpb_infiles_override = v.pbpb;
    p.RunPlotting();
    labels = p.LineLabels();
    std::vector<TH1D*> out;
    for (size_t i = 0; i < p.RAAList().size(); ++i) {
        TH1D* h = (TH1D*)p.RAAList()[i]->Clone(Form("raa_%s_m%d_%zu", tag.c_str(), mode, i));
        h->SetDirectory(nullptr);
        out.push_back(h);
    }
    return out;
}

void Draw(int mode, const std::string& outdir)
{
    const Version vo = OldVersion(), vn = NewVersion();
    std::vector<std::string> lab_o, lab_n;
    std::vector<TH1D*> ho = Compute(mode, vo, lab_o, "old"), hn = Compute(mode, vn, lab_n, "new");
    if (ho.size() != hn.size() || lab_o != lab_n) throw std::runtime_error("plot_raa_version_compr: old/new line sets differ");
    const int n = (int)hn.size();
    for (int i = 0; i < n; ++i) {   // same binning, else the comparison is meaningless
        if (ho[i]->GetNbinsX() != hn[i]->GetNbinsX()) throw std::runtime_error("plot_raa_version_compr: binning differs");
        for (int b = 1; b <= hn[i]->GetNbinsX() + 1; ++b)
            if (std::fabs(ho[i]->GetXaxis()->GetBinLowEdge(b) - hn[i]->GetXaxis()->GetBinLowEdge(b)) > 1e-6)
                throw std::runtime_error("plot_raa_version_compr: bin edges differ");
    }
    const int ncol = (int)std::ceil(std::sqrt((double)n)), nrow = (n + ncol - 1) / ncol;   // ncols >= nrows
    const int kHeadPx = 100, cw = 520 * ncol, ch = 480 * nrow + kHeadPx;   // fixed-pixel header strip, independent of nrow
    const double kHead = (double)kHeadPx / ch;
    TCanvas* c = new TCanvas(Form("c_cmp_%d", mode), "", cw, ch);
    TPad* head = new TPad("head", "", 0., 1. - kHead, 1., 1.);
    head->Draw();
    head->cd();
    // text sizes relative to the header pad, whose height is a fixed number of pixels -> constant on-screen size
    TLatex t; t.SetNDC(); t.SetTextFont(72); t.SetTextSize(34. / kHeadPx);
    TLatex* a = t.DrawLatex(0.01, 0.55, "ATLAS");
    UInt_t aw = 0, ah = 0; a->GetBoundingBox(aw, ah);
    t.SetTextFont(42); t.DrawLatex(0.01 + (aw + 12.) / cw, 0.55, "Internal");
    t.SetTextSize(22. / kHeadPx);
    t.DrawLatex(0.01, 0.15, Form("Pb+Pb 2023+2024+2025+2026 HLT_mu4 / pp 2024 HLT_2mu4, opposite sign #minus same sign, tight WP, "
                                 "m_{#mu#mu}#in(1.08,2.9) GeV, p_{T}^{pair}>%g GeV", ParamsSet::signal_pair_pt_min));
    c->cd();

    const char* xt = mode == 1 ? "p_{T}^{pair} [GeV]" : mode == 2 ? "#eta^{pair}" : "Centrality [%]";
    for (int i = 0; i < n; ++i) {
        const int col = i % ncol, row = i / ncol;
        const double x0 = (double)col / ncol, x1 = (double)(col + 1) / ncol;
        const double yt = (1. - kHead) * (1. - (double)row / nrow), yb = (1. - kHead) * (1. - (double)(row + 1) / nrow);
        const double ysplit = yb + 0.32 * (yt - yb);
        c->cd();
        TPad* up = new TPad(Form("up%d", i), "", x0, ysplit, x1, yt);
        TPad* dn = new TPad(Form("dn%d", i), "", x0, yb, x1, ysplit);
        up->SetBottomMargin(0.02); up->SetTopMargin(0.06); up->SetLeftMargin(0.16); up->SetRightMargin(0.04);
        dn->SetTopMargin(0.02); dn->SetBottomMargin(0.34); dn->SetLeftMargin(0.16); dn->SetRightMargin(0.04);
        if (mode == 1) { up->SetLogx(); dn->SetLogx(); }
        up->Draw(); dn->Draw();

        // style + ranges from well-measured points (error < 50 % of the value), both versions
        TH1D* o = ho[i]; TH1D* w = hn[i];
        double ymax = 0., dmax = 0.02;
        TH1D* r = (TH1D*)w->Clone(Form("ratio_%d_%d", mode, i));
        r->SetDirectory(nullptr); r->Reset();
        for (int b = 1; b <= w->GetNbinsX(); ++b) {
            const double a = w->GetBinContent(b), z = o->GetBinContent(b);
            for (TH1D* h : {o, w})
                if (h->GetBinContent(b) > 0. && h->GetBinError(b) < 0.5 * h->GetBinContent(b))
                    ymax = std::max(ymax, h->GetBinContent(b) + h->GetBinError(b));
            if (a > 0. && z > 0.) {
                r->SetBinContent(b, a / z);
                r->SetBinError(b, 0.);
                dmax = std::max(dmax, std::fabs(a / z - 1.));   // every drawn ratio point stays on scale (cap below)
            }
        }
        if (ymax <= 0.) ymax = 1.;
        o->SetMarkerStyle(24); o->SetMarkerColor(kAzure + 1); o->SetLineColor(kAzure + 1); o->SetLineWidth(2);
        w->SetMarkerStyle(20); w->SetMarkerColor(kBlack);     w->SetLineColor(kBlack);     w->SetLineWidth(2);

        up->cd();
        TH1D* fr = (TH1D*)w->Clone(Form("frame_%d_%d", mode, i));
        fr->SetDirectory(nullptr); fr->Reset();
        fr->GetYaxis()->SetRangeUser(0., 1.9 * ymax);
        fr->GetYaxis()->SetTitle("R_{AA}");
        fr->GetYaxis()->SetTitleSize(0.07); fr->GetYaxis()->SetLabelSize(0.06); fr->GetYaxis()->SetTitleOffset(1.05);
        fr->GetXaxis()->SetLabelSize(0.);
        if (mode == 2) fr->GetXaxis()->SetRangeUser(-ParamsSet::pair_eta_fiducial_max, ParamsSet::pair_eta_fiducial_max);
        fr->Draw("AXIS");
        o->Draw("E1 SAME");
        w->Draw("E1 SAME");
        TLatex pl; pl.SetNDC(); pl.SetTextFont(42); pl.SetTextSize(0.065);
        pl.DrawLatex(0.20, 0.86, (mode == 3 ? "p_{T}^{pair}: " + lab_n[i] : lab_n[i]).c_str());
        TLegend* lg = new TLegend(0.55, 0.70, 0.95, 0.92);
        lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(42); lg->SetTextSize(0.06);
        lg->AddEntry(o, ("R_{AA} " + vo.label).c_str(), "lp");
        lg->AddEntry(w, ("R_{AA} " + vn.label).c_str(), "lp");
        lg->Draw();

        dn->cd();
        const double dr = std::min(0.7, 1.2 * dmax);
        r->GetYaxis()->SetRangeUser(1. - dr, 1. + dr);
        r->SetMarkerStyle(20); r->SetMarkerColor(kBlack); r->SetLineColor(kBlack);
        r->GetYaxis()->SetTitle(Form("%s / %s", vn.label.substr(5).c_str(), vo.label.substr(5).c_str()));   // "12-10 / 12-03"
        r->GetYaxis()->SetTitleSize(0.10); r->GetYaxis()->SetTitleOffset(0.75); r->GetYaxis()->SetLabelSize(0.10);
        r->GetYaxis()->SetNdivisions(505);
        r->GetXaxis()->SetTitle(xt); r->GetXaxis()->SetTitleSize(0.13); r->GetXaxis()->SetLabelSize(0.12);
        r->GetXaxis()->SetTitleOffset(1.1);
        if (mode == 1) r->GetXaxis()->SetMoreLogLabels();
        if (mode == 2) r->GetXaxis()->SetRangeUser(-ParamsSet::pair_eta_fiducial_max, ParamsSet::pair_eta_fiducial_max);
        r->Draw("P");
        TLine* one = new TLine(r->GetXaxis()->GetBinLowEdge(r->GetXaxis()->GetFirst()), 1.,
                               r->GetXaxis()->GetBinUpEdge(r->GetXaxis()->GetLast()), 1.);
        one->SetLineStyle(2); one->Draw();
        r->Draw("P SAME");
    }
    const char* obs = mode == 1 ? "pair_pt" : mode == 2 ? "pair_eta" : "ctr";
    c->SaveAs((outdir + Form("raa_version_compr_%s_pbpb23_24_25_26_combined_pp24_2mu4.png", obs)).c_str());
    delete c;
}

}  // namespace RAAVersionCompr

void plot_raa_version_compr(std::string outdir = "")
{
    const std::string area = RAAVersionCompr::kData + "plots/";
    if (outdir.empty()) outdir = area + "single_b_analysis/RAA/version_compr_20261203_vs_20261210/";
    if (outdir.back() != '/') outdir += '/';
    if (outdir.compare(0, area.size(), area) != 0)
        throw std::runtime_error("plot_raa_version_compr: outdir must lie under " + area);
    gSystem->mkdir(outdir.c_str(), true);
    for (int mode : {1, 2, 3}) RAAVersionCompr::Draw(mode, outdir);
}
