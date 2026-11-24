// Pb+Pb DATA mu4 efficiency: raw ratio of each year (2023-2026) to the 2024+2025+2026 combined baseline in (pT, q*eta).
// Tracking doc: docs/tracking/pbpb_mu4_year_combined_baseline.md (Physics Procedure 3b, 3c).
//   r_Y = eps_Y / eps_base,  eps = sum(num) / sum(den) (T&P: 2mu4 / mu4), summed over the 6 crossx centrality classes (0-80 %)
//   and over the charge selection; cells = Mu4FineQEta::PtEdges(data) x Mu4FineQEta::Ranges. No fit, no interpolation.
//   Uncertainty: for a year inside the baseline eps_base = f eps_Y + (1-f) eps_rest, f = den_Y / den_base (disjoint data sets
//   Y and rest, binomial errors with eps(1-eps)/n, Bayes-regularized (k+1)/(n+2) so that k = 0, n has a non-zero error); 2023: independent of the baseline.
// Outputs: plots/pbpb_trigger_efficiency/mu4_fine_q_eta/year_dependence/[{muplus,muminus}/]
//            ratio_to_24_25_26_2d.png            2D ratio, one subplot per year
//            ratio_to_24_25_26_vs_q_eta.png      ratio vs q*eta, pT bins overlaid; columns = years, rows = pT groups
//            ratio_to_24_25_26.csv, ratio_to_24_25_26_summary.txt
// Usage: root -l -b -q 'plot_pbpb_mu4_year_ratio.cxx+("both")'    // or "muplus" | "muminus"
#include "../mc_based/plot_mu4_singles_qeta_split.cxx"
#include <TColor.h>
#include <TH2D.h>
#include <TMath.h>
#include <array>
#include <fstream>
#include <map>

namespace YearRatio {
const std::string kDA = "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/";
const std::string kOut = kDA + "plots/pbpb_trigger_efficiency/mu4_fine_q_eta/year_dependence/";
const std::vector<int> kYears = {23, 24, 25, 26};
bool InBaseline(int y) { return y != 23; }
const int kNCtr = 6;
const char* kEpsTex = "#varepsilon = P(2mu4 | mu4, #DeltaR > 0.8)";

struct Cnt { double k = 0., n = 0.;
    double e() const { return n > 0 ? k / n : 0.; }
    double v() const { const double p = (k + 1) / (n + 2); return n > 0 ? p * (1 - p) / n : 0.; }
    void add(const Cnt& o) { k += o.k; n += o.n; } };
struct Rat { bool ok = false; double r = 0., e = 0.; };

// y = year, b = baseline counts (b contains y iff inb)
Rat Ratio(const Cnt& y, const Cnt& b, bool inb)
{
    Rat q;
    if (y.n <= 0 || b.n <= 0 || b.k <= 0) return q;
    const double eb = b.e();
    q.ok = true; q.r = y.e() / eb;
    double dy, dr, vr;
    if (inb) {
        Cnt rest; rest.k = b.k - y.k; rest.n = b.n - y.n;
        const double f = y.n / b.n;
        dy = (1 - f) * rest.e() / (eb * eb); dr = -(1 - f) * y.e() / (eb * eb); vr = rest.v();
        if (rest.n <= 0) return Rat();
    } else { dy = 1. / eb; dr = -y.e() / (eb * eb); vr = b.v(); }
    q.e = std::sqrt(dy * dy * y.v() + dr * dr * vr);
    return q;
}
struct Chi { double c = 0.; int n = 0; double wm = 0.; };
Chi Flat(const std::vector<Rat>& v)   // chi2 of the points about their weighted mean
{
    Chi o; double sw = 0, sx = 0;
    for (auto& q : v) if (q.ok && q.e > 0) { sw += 1 / (q.e * q.e); sx += q.r / (q.e * q.e); ++o.n; }
    if (!o.n) return o;
    o.wm = sx / sw;
    for (auto& q : v) if (q.ok && q.e > 0) o.c += std::pow((q.r - o.wm) / q.e, 2);
    o.n -= 1;
    return o;
}
void DivergingPalette()
{
    const int n = 5;
    double s[n] = {0., 0.25, 0.5, 0.75, 1.};
    double r[n] = {0.02, 0.40, 0.97, 0.96, 0.60}, g[n] = {0.19, 0.65, 0.97, 0.55, 0.02}, b[n] = {0.47, 0.85, 0.97, 0.42, 0.12};
    TColor::CreateGradientColorTable(n, s, r, g, b, 100);
    gStyle->SetNumberContours(100);
}
void Font(TAxis* a, double off, double sz = 24) { a->SetLabelFont(43); a->SetTitleFont(43); a->SetLabelSize(sz - 3); a->SetTitleSize(sz); a->SetTitleOffset(off); }
void Txt(double x, double y, const std::string& s, double sz = 26) { TLatex t; t.SetNDC(); t.SetTextFont(43); t.SetTextSize(sz); t.DrawLatex(x, y, s.c_str()); }
}  // namespace YearRatio

void plot_pbpb_mu4_year_ratio(std::string charge = "both")
{
    using namespace YearRatio;
    gROOT->SetBatch(kTRUE); gStyle->SetOptStat(0); gStyle->SetOptTitle(0);
    std::vector<std::string> signs;
    std::string chgTex;
    if (charge == "both") { signs = {"sign1", "sign2"}; chgTex = "#mu^{+} + #mu^{-}"; }
    else if (charge == "muplus") { signs = {"sign1"}; chgTex = "#mu^{+}"; }
    else if (charge == "muminus") { signs = {"sign2"}; chgTex = "#mu^{-}"; }
    else throw std::runtime_error("plot_pbpb_mu4_year_ratio: charge = both | muplus | muminus");
    const std::string dir = kOut + (charge == "both" ? "" : charge + "/");
    Split::RequireDataArea(dir); gSystem->mkdir(dir.c_str(), kTRUE);

    const auto& qr = Mu4FineQEta::Ranges();
    const std::vector<double> pe = Mu4FineQEta::PtEdges(true);
    const int nq = (int)qr.size(), np = (int)pe.size() - 1;

    // counts [year][ctr][q][p]
    using Grid2 = std::vector<std::vector<Cnt>>;
    const Grid2 zero(nq, std::vector<Cnt>(np));
    std::map<int, std::vector<Grid2>> cnt;
    for (int y : kYears) {
        cnt[y].assign(kNCtr, zero);
        TFile* f = Split::Open(kDA + Form("pbpb_20%d/histograms_real_pairs_pbpb_20%d_single_mu4_coarse_q_eta_bin_qeta_fid_unrebinned_q_eta.root", y, y));
        for (int c = 0; c < kNCtr; ++c)
            for (const auto& s : signs) {
                const std::string b = "h_pt2nd_vs_q_eta2nd" + GetDrCorrCtrBin(c, 24).tag + "_" + s;
                auto* hn = Split::Get<TH2>(f, b + "_2mu4_sepr"); auto* hd = Split::Get<TH2>(f, b + "_mu4_sepr");
                for (TH2* h : {hn, hd}) Mu4FineQEta::RequireAlignedQEta(h, "plot_pbpb_mu4_year_ratio");
                for (int q = 0; q < nq; ++q) {
                    std::unique_ptr<TH1D> gn(Mu4FineQEta::detail::Group(hn, qr[q], pe, "gn", nullptr)), gd(Mu4FineQEta::detail::Group(hd, qr[q], pe, "gd", nullptr));
                    for (int p = 0; p < np; ++p) { Cnt a; a.k = gn->GetBinContent(p + 1); a.n = gd->GetBinContent(p + 1); cnt[y][c][q][p].add(a); }
                }
            }
        f->Close();
    }
    // year, baseline summed over centrality; baseline per centrality
    std::map<int, Grid2> yr; Grid2 base = zero; std::vector<Grid2> baseC(kNCtr, zero);
    for (int y : kYears) {
        yr[y] = zero;
        for (int c = 0; c < kNCtr; ++c) for (int q = 0; q < nq; ++q) for (int p = 0; p < np; ++p) {
            yr[y][q][p].add(cnt[y][c][q][p]);
            if (InBaseline(y)) { base[q][p].add(cnt[y][c][q][p]); baseC[c][q][p].add(cnt[y][c][q][p]); }
        }
    }
    std::map<int, std::vector<std::vector<Rat>>> R;
    FILE* csv = fopen((dir + "ratio_to_24_25_26.csv").c_str(), "w");
    if (!csv) throw std::runtime_error("cannot write csv");
    fprintf(csv, "year,qeta_lo,qeta_hi,pt_lo,pt_hi,num_year,den_year,num_base,den_base,ratio,err,ratio_ctr_standardized\n");
    FILE* sum = fopen((dir + "ratio_to_24_25_26_summary.txt").c_str(), "w");
    if (!sum) throw std::runtime_error("cannot write summary");
    for (int y : kYears) {
        R[y].assign(nq, std::vector<Rat>(np));
        double maxd = 0, sd = 0, sn = 0;
        for (int q = 0; q < nq; ++q) for (int p = 0; p < np; ++p) {
            R[y][q][p] = Ratio(yr[y][q][p], base[q][p], InBaseline(y));
            double exp = 0; bool ok = true;   // expected passing = sum_c den_Y,c x eps_base,c
            for (int c = 0; c < kNCtr; ++c) { const double n = cnt[y][c][q][p].n; if (n > 0 && baseC[c][q][p].n <= 0) ok = false; exp += n * baseC[c][q][p].e(); }
            const double rs = ok && exp > 0 ? yr[y][q][p].k / exp : -1;
            const Rat& a = R[y][q][p];
            if (a.ok && rs > 0) { const double n = yr[y][q][p].n, d = a.r - rs; sd += n * d; sn += n; if (n > 1000) maxd = std::max(maxd, std::fabs(d)); }
            fprintf(csv, "20%d,%.2f,%.2f,%.4f,%.4f,%.0f,%.0f,%.0f,%.0f,%.5f,%.5f,%.5f\n", y, qr[q].first, qr[q].second, pe[p], pe[p + 1],
                    yr[y][q][p].k, yr[y][q][p].n, base[q][p].k, base[q][p].n, a.ok ? a.r : -1, a.ok ? a.e : -1, rs);
        }
        // inclusive ratios
        fprintf(sum, "=== 20%d / (24+25+26), %s ===\n", y, charge.c_str());
        fprintf(sum, "centrality composition: r_raw - r_standardized: mean (den-weighted) %+.4f, max |.| (den_year > 1000) %.4f\n", sd / sn, maxd);
        // (i) pT dependence at fixed q*eta: chi2 of r(pT) about its weighted mean per q*eta bin; (ii) q*eta dependence at fixed pT
        double c1 = 0, c2 = 0; int n1 = 0, n2 = 0; double cl = 0, ch = 0; int nl = 0, nh = 0, nbad = 0;
        std::vector<double> rq;
        for (int q = 0; q < nq; ++q) {
            Chi a = Flat(R[y][q]); c1 += a.c; n1 += a.n; rq.push_back(a.wm);
            if (a.n > 0 && TMath::Prob(a.c, a.n) < 1e-3) ++nbad;
            std::vector<Rat> lo, hi;
            for (int p = 0; p < np; ++p) (pe[p + 1] <= 8.001 ? lo : hi).push_back(R[y][q][p]);
            Chi l = Flat(lo), h = Flat(hi); cl += l.c; nl += l.n; ch += h.c; nh += h.n;
        }
        for (int p = 0; p < np; ++p) { std::vector<Rat> v; for (int q = 0; q < nq; ++q) v.push_back(R[y][q][p]); Chi a = Flat(v); c2 += a.c; n2 += a.n; }
        fprintf(sum, "pT dependence at fixed q*eta: chi2/ndf %.1f/%d = %.2f (pT<8: %.2f, pT>8: %.2f); q*eta bins with p < 1e-3: %d/%d\n", c1, n1, c1 / n1, cl / nl, ch / nh, nbad, nq);
        fprintf(sum, "q*eta dependence at fixed pT: chi2/ndf %.1f/%d = %.2f\n", c2, n2, c2 / n2);
        for (double ptmin : {4.5, 5.99}) {
            double c = 0; int n = 0;
            for (int q = 0; q < nq; ++q) { std::vector<Rat> v; for (int p = 0; p < np; ++p) if (pe[p] >= ptmin - 1e-3) v.push_back(R[y][q][p]); Chi a = Flat(v); c += a.c; n += a.n; }
            fprintf(sum, "pT dependence at fixed q*eta, pT > %.2f: chi2/ndf %.1f/%d = %.2f\n", ptmin, c, n, c / n);
        }
        // pT dependence after removing the q*eta profile, i.e. <r / r(q*eta)> per pT bin; and the raw q*eta-integrated ratio
        for (int p = 0; p < np; ++p) {
            Cnt a, b; std::vector<Rat> v;
            for (int q = 0; q < nq; ++q) { a.add(yr[y][q][p]); b.add(base[q][p]);
                Rat t = R[y][q][p]; if (t.ok) { t.r /= rq[q]; t.e /= rq[q]; } v.push_back(t); }
            const Rat i = Ratio(a, b, InBaseline(y)); const Chi m = Flat(v);
            fprintf(sum, "  pT %6.2f-%6.2f  den_year %8.0f  r(q*eta-integrated) %.4f +- %.4f   <r/r_mean(q*eta)> %.4f\n", pe[p], pe[p + 1], a.n, i.r, i.e, m.wm);
        }
        fprintf(sum, "r_mean(q*eta) (pT-weighted mean), chi2/ndf of its pT dependence:\n");
        for (int q = 0; q < nq; ++q) { Chi a = Flat(R[y][q]); fprintf(sum, "  [%5.2f,%5.2f) %.4f  %.2f\n", qr[q].first, qr[q].second, a.wm, a.n ? a.c / a.n : 0.); }
    }
    fclose(csv); fclose(sum);

    const std::string sel = "0-80%, " + chgTex;
    // ---- 2D
    DivergingPalette();
    std::vector<double> qe;   // q*eta edges incl. the gap cells (left empty)
    for (const auto& r : qr) { if (qe.empty() || std::fabs(qe.back() - r.first) > 1e-4) qe.push_back(r.first); qe.push_back(r.second); }
    const double zr = 0.2;
    {
        TCanvas c("c2", "", 1800, 1300); c.Divide(2, 2, 0.002, 0.002);
        int ip = 0;
        for (int y : kYears) {
            auto* p = c.cd(++ip); p->SetMargin(0.09, 0.15, 0.12, 0.14); p->SetLogy(); p->SetTicks(1, 1); p->SetFrameFillColor(kGray + 1);
            auto* h = new TH2D(Form("h2_%d", y), "", (int)qe.size() - 1, qe.data(), np, pe.data());
            for (int q = 0; q < nq; ++q) for (int k = 0; k < np; ++k) if (R[y][q][k].ok) {
                const int b = h->GetXaxis()->FindBin(0.5 * (qr[q].first + qr[q].second));
                h->SetBinContent(b, k + 1, std::min(std::max(R[y][q][k].r, 1 - zr + 1e-4), 1 + zr - 1e-4));   // saturate at the colour-scale ends
            }
            h->SetMinimum(1 - zr); h->SetMaximum(1 + zr);
            h->GetXaxis()->SetTitle("q#upoint#eta"); h->GetYaxis()->SetTitle("p_{T} [GeV]"); h->GetYaxis()->SetMoreLogLabels();
            h->GetZaxis()->SetTitle("#varepsilon(year) / #varepsilon(2024+25+26)");
            Font(h->GetXaxis(), 1.1); Font(h->GetYaxis(), 1.3); Font(h->GetZaxis(), 1.6);
            h->Draw("COLZ");
            Txt(0.09, 0.945, Form("Pb+Pb 20%d / 2024+25+26, ", y) + sel);
            Txt(0.09, 0.885, kEpsTex + std::string(",  colour scale limited to 0.8 to 1.2"), 22);
        }
        c.SaveAs((dir + "ratio_to_24_25_26_2d.png").c_str());
    }
    // ---- vs q*eta: columns = years, rows = pT groups
    const std::vector<std::vector<int>> grp = {{0, 1, 2, 3}, {4, 5, 6}, {7, 8, 9, 10}};
    { size_t t = 0; for (auto& g : grp) t += g.size(); if ((int)t != np) throw std::runtime_error("pT groups do not cover the pT bins"); }
    const std::vector<Color_t> col = {kBlack, kRed + 1, kAzure + 1, kGreen + 2};
    const std::vector<Style_t> mk = {20, 21, 22, 33};
    {
        const int nr = (int)grp.size(), nc = (int)kYears.size();
        TCanvas c("cq", "", 800 * nc, 560 * nr); c.Divide(nc, nr, 0.001, 0.001);
        for (int ig = 0; ig < nr; ++ig) for (int iy = 0; iy < nc; ++iy) {
            const int y = kYears[iy];
            auto* p = c.cd(ig * nc + iy + 1); p->SetMargin(0.11, 0.02, 0.13, 0.25); p->SetTicks(1, 1);
            // y range per panel: all points; error bars; at least 0.85-1.15
            double lo = 0.85, hi = 1.15;
            for (int k : grp[ig]) for (int q = 0; q < nq; ++q) { const Rat& a = R[y][q][k]; if (!a.ok) continue;
                const double e = a.e; lo = std::min(lo, a.r - e - 0.02); hi = std::max(hi, a.r + e + 0.02); }
            TH1F* fr = p->DrawFrame(qe.front(), lo, qe.back(), hi);
            fr->GetXaxis()->SetTitle("q#upoint#eta"); fr->GetYaxis()->SetTitle("#varepsilon(year) / #varepsilon(2024+25+26)");
            Font(fr->GetXaxis(), 1.2); Font(fr->GetYaxis(), 1.5);
            auto* l1 = new TLine(qe.front(), 1., qe.back(), 1.); l1->SetLineStyle(2); l1->SetLineColor(kGray + 2); l1->Draw();
            auto* leg = new TLegend(0.11, 0.775, 0.98, 0.885); leg->SetNColumns(2); leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextFont(43); leg->SetTextSize(21);
            const int m = (int)grp[ig].size();
            for (int j = 0; j < m; ++j) {
                auto* g = new TGraphAsymmErrors(); const int k = grp[ig][j];
                for (int q = 0; q < nq; ++q) {
                    const Rat& a = R[y][q][k]; if (!a.ok) continue;
                    const double w = qr[q].second - qr[q].first, x = 0.5 * (qr[q].first + qr[q].second) + w * 0.18 * (j - 0.5 * (m - 1));
                    const int n = g->GetN(); g->SetPoint(n, x, a.r); g->SetPointError(n, 0, 0, a.e, a.e);
                }
                g->SetMarkerColor(col[j]); g->SetLineColor(col[j]); g->SetMarkerStyle(mk[j]); g->SetMarkerSize(mk[j] == 33 ? 1.2 : 0.8);
                g->Draw("PZ same");
                leg->AddEntry(g, Form("%.2f < p_{T} < %.2f GeV", pe[k], pe[k + 1]), "PE");
            }
            leg->Draw();
            Txt(0.11, 0.950, Form("Pb+Pb 20%d / 2024+25+26, ", y) + sel);
            Txt(0.11, 0.900, kEpsTex, 22);
        }
        c.SaveAs((dir + "ratio_to_24_25_26_vs_q_eta.png").c_str());
    }
}
