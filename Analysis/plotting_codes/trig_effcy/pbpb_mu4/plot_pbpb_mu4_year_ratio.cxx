// Pb+Pb DATA mu4 efficiency: raw ratio of each year (2023-2026) to the 2024+2025+2026 combined baseline in (pT, q*eta).
// Tracking doc: docs/tracking/pbpb_mu4_year_combined_baseline.md (Physics Procedure 3b, 3c).
//   r_Y = eps_Y / eps_base,  eps = sum(num) / sum(den) (T&P: 2mu4 / mu4), summed over the 6 crossx centrality classes (0-80 %)
//   and over the charge selection; cells = Mu4FineQEta::PtEdges(data) x Mu4FineQEta::Ranges. No fit, no interpolation.
//   Uncertainty: for a year inside the baseline eps_base = f eps_Y + (1-f) eps_rest, f = den_Y / den_base (disjoint data sets
//   Y and rest, binomial errors with eps(1-eps)/n, Bayes-regularized (k+1)/(n+2) so that k = 0, n has a non-zero error); 2023: independent of the baseline.
// Outputs: plots/pbpb_trigger_efficiency/mu4_fine_q_eta/year_dependence/[{muplus,muminus}/]
//            ratio_to_24_25_26_2d.png            2D ratio, one subplot per year (fine pT axis)
//            ratio_to_24_25_26_vs_q_eta.png      ratio vs q*eta, pT bins overlaid; columns = years, rows = 4-6 GeV / 6-8 GeV + ONE
//                                                merged pT >= 8 GeV bin (ratio of the counts summed over the fine bins; USER 2026-11-26)
//            ratio_to_24_25_26_vs_pt_coarse_q_eta.png  ratio vs pT, one panel per coarse cell = the 9 eta^pair cells
//                                                CommonEffcyConfig::pair_eta_proj_ranges_coarse_incl_gap applied to the muon q*eta,
//                                                first cell widened to the q*eta axis start (-2.4: those muons are in the analysis,
//                                                no -2.4 gap window; USER 2026-11-26); years overlaid; illustrative
//            ratio_to_24_25_26.csv, ratio_to_24_25_26_coarse_q_eta.csv, ratio_to_24_25_26_summary.txt
//            centrality/ratio_to_24_25_26_vs_q_eta_ctr_pt<lo>_<hi>.png  (shown as r_c / r_10-20%, USER 2026-11-27) one PNG per pT bin of the vs-q*eta rows (fine 4-8 GeV
//                                                bins + merged >= 8 GeV), 2x2 = years, the 6 crossx centrality classes overlaid;
//                                                r_Y,c = eps_Y,c / eps_base,c (baseline of the SAME class; USER 2026-11-26)
//            centrality/ratio_to_24_25_26_2d_ctr_20YY.png  2D ratio per year, one subplot per centrality class (same-class baseline)
//            centrality/ratio_to_24_25_26_ctr.csv
//          year_dependence/ratio_to_24_25_26_vs_q_eta_by_charge_20YY.png (plot_pbpb_mu4_year_ratio_by_charge): per year 3x2:
//                                                rows mu+ / mu- / flat R(mu+)/R(mu-) (R = year/baseline of that charge), columns = the two pT rows
//                                                of ratio_to_24_25_26_vs_q_eta.png (4-6 GeV left; 6-8 GeV + merged >= 8 GeV right)
// Usage: root -l -b -q 'plot_pbpb_mu4_year_ratio.cxx+("both")'    // or "muplus" | "muminus"
//        root -l -b -q -e '.L plot_pbpb_mu4_year_ratio.cxx+' -e 'plot_pbpb_mu4_year_ratio_by_charge()'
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
const double kRowSplitPt = 6.0, kMergePt = 8.0;   // vs-q*eta rows: [4, 6) | [6, 8) + merged [8, 60) (USER 2026-11-26)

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


using Grid2 = std::vector<std::vector<Cnt>>;   // [q][p]
struct Data {
    std::string charge, chgTex;
    std::vector<double> pe; int nq = 0, np = 0;
    std::map<int, std::vector<Grid2>> cnt;    // [year][ctr]
    std::map<int, Grid2> yr; Grid2 base; std::vector<Grid2> baseC;
    std::map<int, std::vector<std::vector<Rat>>> R;
};
Data Load(const std::string& charge)
{
    Data d; d.charge = charge;
    std::vector<std::string> signs;
    if (charge == "both") { signs = {"sign1", "sign2"}; d.chgTex = "#mu^{+} + #mu^{-}"; }
    else if (charge == "muplus") { signs = {"sign1"}; d.chgTex = "#mu^{+}"; }
    else if (charge == "muminus") { signs = {"sign2"}; d.chgTex = "#mu^{-}"; }
    else throw std::runtime_error("plot_pbpb_mu4_year_ratio: charge = both | muplus | muminus");
    const auto& qr = Mu4FineQEta::Ranges();
    d.pe = Mu4FineQEta::PtEdges(true);
    d.nq = (int)qr.size(); d.np = (int)d.pe.size() - 1;
    const int nq = d.nq, np = d.np;
    const Grid2 zero(nq, std::vector<Cnt>(np));
    for (int y : kYears) {
        d.cnt[y].assign(kNCtr, zero);
        TFile* f = Split::Open(kDA + Form("pbpb_20%d/histograms_real_pairs_pbpb_20%d_single_mu4_coarse_q_eta_bin_qeta_fid_unrebinned_q_eta.root", y, y));
        for (int c = 0; c < kNCtr; ++c)
            for (const auto& s : signs) {
                const std::string b = "h_pt2nd_vs_q_eta2nd" + GetDrCorrCtrBin(c, 24).tag + "_" + s;
                auto* hn = Split::Get<TH2>(f, b + "_2mu4_sepr"); auto* hd = Split::Get<TH2>(f, b + "_mu4_sepr");
                for (TH2* h : {hn, hd}) Mu4FineQEta::RequireAlignedQEta(h, "plot_pbpb_mu4_year_ratio");
                for (int q = 0; q < nq; ++q) {
                    std::unique_ptr<TH1D> gn(Mu4FineQEta::detail::Group(hn, qr[q], d.pe, "gn", nullptr)), gd(Mu4FineQEta::detail::Group(hd, qr[q], d.pe, "gd", nullptr));
                    for (int p = 0; p < np; ++p) { Cnt a; a.k = gn->GetBinContent(p + 1); a.n = gd->GetBinContent(p + 1); d.cnt[y][c][q][p].add(a); }
                }
            }
        f->Close();
    }
    d.base = zero; d.baseC.assign(kNCtr, zero);
    for (int y : kYears) {
        d.yr[y] = zero;
        for (int c = 0; c < kNCtr; ++c) for (int q = 0; q < nq; ++q) for (int p = 0; p < np; ++p) {
            d.yr[y][q][p].add(d.cnt[y][c][q][p]);
            if (InBaseline(y)) { d.base[q][p].add(d.cnt[y][c][q][p]); d.baseC[c][q][p].add(d.cnt[y][c][q][p]); }
        }
    }
    for (int y : kYears) {   // after the baseline is complete
        d.R[y].assign(nq, std::vector<Rat>(np));
        for (int q = 0; q < nq; ++q) for (int p = 0; p < np; ++p) d.R[y][q][p] = Ratio(d.yr[y][q][p], d.base[q][p], InBaseline(y));
    }
    return d;
}
// Ratio of the counts summed over the (q, p) cells qs x ps (merged bins: never an average of cell ratios).
Rat CellRatio(const Data& d, int y, const std::vector<int>& qs, const std::vector<int>& ps)
{
    Cnt a, b;
    for (int q : qs) for (int p : ps) { a.add(d.yr.at(y)[q][p]); b.add(d.base[q][p]); }
    return Ratio(a, b, InBaseline(y));
}
int EdgeIndex(const std::vector<double>& e, double x)
{
    for (size_t i = 0; i < e.size(); ++i) if (std::fabs(e[i] - x) < 1e-6) return (int)i;
    throw std::runtime_error(Form("plot_pbpb_mu4_year_ratio: %.3f GeV is not a PtEdges(data) edge", x));
}
// Series of the two vs-q*eta rows: each = a set of fine pT bins drawn as one point per q*eta cell.
struct Series { std::vector<int> ps; std::string label; };
std::vector<std::vector<Series>> QEtaRows(const std::vector<double>& pe)
{
    const int np = (int)pe.size() - 1, i6 = EdgeIndex(pe, kRowSplitPt), i8 = EdgeIndex(pe, kMergePt);
    auto lab = [&](int a, int b) { return std::string(Form("%.2f < p_{T} < %.2f GeV", pe[a], pe[b])); };
    std::vector<std::vector<Series>> rows(2);
    for (int p = 0; p < i6; ++p) rows[0].push_back({{p}, lab(p, p + 1)});
    for (int p = i6; p < i8; ++p) rows[1].push_back({{p}, lab(p, p + 1)});
    Series m; for (int p = i8; p < np; ++p) m.ps.push_back(p);
    m.label = lab(i8, np);
    rows[1].push_back(m);
    return rows;
}
std::vector<double> QEtaEdges()   // q*eta edges incl. the gap cells (left empty)
{
    std::vector<double> qe;
    for (const auto& r : Mu4FineQEta::Ranges()) { if (qe.empty() || std::fabs(qe.back() - r.first) > 1e-4) qe.push_back(r.first); qe.push_back(r.second); }
    return qe;
}
const std::vector<Color_t> kCol = {kBlack, kRed + 1, kAzure + 1, kGreen + 2};
const std::vector<Style_t> kMk = {20, 21, 22, 33};
void YRange(const Data& d, int y, const std::vector<Series>& row, double& lo, double& hi)
{
    for (const auto& s : row) for (int q = 0; q < d.nq; ++q) { const Rat a = CellRatio(d, y, {q}, s.ps); if (!a.ok) continue;
        lo = std::min(lo, a.r - a.e - 0.02); hi = std::max(hi, a.r + a.e + 0.02); }
}
void DrawQEtaPanel(TVirtualPad* p, const Data& d, int y, const std::vector<Series>& row, double lo, double hi)
{
    const auto& qr = Mu4FineQEta::Ranges();
    const std::vector<double> qe = QEtaEdges();
    p->SetMargin(0.11, 0.02, 0.13, 0.25); p->SetTicks(1, 1);
    TH1F* fr = p->DrawFrame(qe.front(), lo, qe.back(), hi);
    fr->GetXaxis()->SetTitle("q#upoint#eta"); fr->GetYaxis()->SetTitle("#varepsilon(year) / #varepsilon(2024+25+26)");
    Font(fr->GetXaxis(), 1.2); Font(fr->GetYaxis(), 1.5);
    auto* l1 = new TLine(qe.front(), 1., qe.back(), 1.); l1->SetLineStyle(2); l1->SetLineColor(kGray + 2); l1->Draw();
    auto* leg = new TLegend(0.11, 0.775, 0.98, 0.885); leg->SetNColumns(2); leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextFont(43); leg->SetTextSize(21);
    const int m = (int)row.size();
    if (m > (int)kCol.size()) throw std::runtime_error("plot_pbpb_mu4_year_ratio: more series than colours");
    for (int j = 0; j < m; ++j) {
        auto* g = new TGraphAsymmErrors();
        for (int q = 0; q < d.nq; ++q) {
            const Rat a = CellRatio(d, y, {q}, row[j].ps); if (!a.ok) continue;
            const double w = qr[q].second - qr[q].first, x = 0.5 * (qr[q].first + qr[q].second) + w * 0.18 * (j - 0.5 * (m - 1));
            const int n = g->GetN(); g->SetPoint(n, x, a.r); g->SetPointError(n, 0, 0, a.e, a.e);
        }
        g->SetMarkerColor(kCol[j]); g->SetLineColor(kCol[j]); g->SetMarkerStyle(kMk[j]); g->SetMarkerSize(kMk[j] == 33 ? 1.2 : 0.8);
        g->Draw("PZ same");
        leg->AddEntry(g, row[j].label.c_str(), "PE");
    }
    leg->Draw();
    Txt(0.11, 0.950, Form("Pb+Pb 20%d / 2024+25+26, 0-80%%, ", y) + d.chgTex);
    Txt(0.11, 0.900, kEpsTex, 22);
}
// Ratio of one centrality class c to the baseline of the same class, counts summed over the fine pT bins ps.
Rat CtrRatio(const Data& d, int y, int c, int q, const std::vector<int>& ps, Cnt* ny = nullptr, Cnt* nb = nullptr)
{
    Cnt a, b;
    for (int p : ps) { a.add(d.cnt.at(y)[c][q][p]); b.add(d.baseC[c][q][p]); }
    if (ny) *ny = a; if (nb) *nb = b;
    return Ratio(a, b, InBaseline(y));
}
const std::vector<Color_t> kCtrCol = {kRed + 1, kOrange + 7, kGreen + 2, kAzure + 1, kBlue + 2, kViolet + 1};   // as plot_pbpb_mu4_centrality_shapes
const std::vector<Style_t> kCtrMk  = {20, 21, 22, 23, 33, 34};
// The 9 coarse eta^pair cells applied to the muon q*eta, first cell widened to the q*eta axis start; each = its 0.1 cells.
struct Coarse { double lo, hi; std::vector<int> qs; };
std::vector<Coarse> CoarseQEtaCells()
{
    static const CommonEffcyConfig cfg{};
    const auto& c = cfg.pair_eta_proj_ranges_coarse_incl_gap;
    const auto& qr = Mu4FineQEta::Ranges();
    if (std::fabs(c.back().second - qr.back().second) > 1e-4) throw std::runtime_error("CoarseQEtaCells: upper edges differ");
    std::vector<Coarse> out;
    for (size_t i = 0; i < c.size(); ++i) out.push_back({i == 0 ? (double)qr.front().first : (double)c[i].first, (double)c[i].second, {}});
    for (int q = 0; q < (int)qr.size(); ++q) {
        int n = 0;
        for (auto& o : out) if (qr[q].first >= o.lo - 1e-4 && qr[q].second <= o.hi + 1e-4) { o.qs.push_back(q); ++n; }
        if (n != 1) throw std::runtime_error(Form("CoarseQEtaCells: 0.1 cell [%.2f,%.2f) in %d coarse cells", qr[q].first, qr[q].second, n));
    }
    return out;
}
// by-charge layout: rows = mu+, mu-, mu+/mu-; columns = pT rows of QEtaRows. Ratio panel: R+/R- (R = year / baseline of that charge),
// mu+ and mu- are disjoint muon samples -> errors in quadrature.
Rat ChargeRatio(const Rat& a, const Rat& b)
{
    Rat q;
    if (!a.ok || !b.ok || a.r <= 0 || b.r <= 0) return q;
    q.ok = true; q.r = a.r / b.r; q.e = q.r * std::sqrt(std::pow(a.e / a.r, 2) + std::pow(b.e / b.r, 2));
    return q;
}
// kind 0 = mu+, 1 = mu-, 2 = mu+/mu-; pad height hpx in pixels fixes the margins (header 140 px, or 50 px without legend).
void DrawChargePanel(TVirtualPad* p, const Data& dp, const Data& dm, int kind, int y, const std::vector<Series>& row, double lo, double hi, double hpx)
{
    const auto& qr = Mu4FineQEta::Ranges();
    const std::vector<double> qe = QEtaEdges();
    const bool last = kind == 2;
    p->SetMargin(0.11, 0.02, (last ? 75. : 38.) / hpx, (last ? 55. : 140.) / hpx); p->SetTicks(1, 1);
    TH1F* fr = p->DrawFrame(qe.front(), lo, qe.back(), hi);
    fr->GetYaxis()->SetTitle(last ? "R(#mu^{+}) / R(#mu^{-})" : "#varepsilon(year) / #varepsilon(2024+25+26)");
    if (last) fr->GetXaxis()->SetTitle("q#upoint#eta");
    Font(fr->GetXaxis(), 1.2); Font(fr->GetYaxis(), last ? 1.5 : 1.5);
    if (last) fr->GetYaxis()->SetNdivisions(505);
    auto* l1 = new TLine(qe.front(), 1., qe.back(), 1.); l1->SetLineStyle(2); l1->SetLineColor(kGray + 2); l1->Draw();
    TLegend* leg = nullptr;
    if (!last) { leg = new TLegend(0.11, 0.78, 0.98, 0.89); leg->SetNColumns(2); leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextFont(43); leg->SetTextSize(21); }
    const int m = (int)row.size();
    if (m > (int)kCol.size()) throw std::runtime_error("plot_pbpb_mu4_year_ratio: more series than colours");
    for (int j = 0; j < m; ++j) {
        auto* g = new TGraphAsymmErrors();
        for (int q = 0; q < dp.nq; ++q) {
            const Rat a = kind == 0 ? CellRatio(dp, y, {q}, row[j].ps) : kind == 1 ? CellRatio(dm, y, {q}, row[j].ps)
                        : ChargeRatio(CellRatio(dp, y, {q}, row[j].ps), CellRatio(dm, y, {q}, row[j].ps));
            if (!a.ok) continue;
            const double w = qr[q].second - qr[q].first, x = 0.5 * (qr[q].first + qr[q].second) + w * 0.18 * (j - 0.5 * (m - 1));
            const int n = g->GetN(); g->SetPoint(n, x, a.r); g->SetPointError(n, 0, 0, a.e, a.e);
        }
        g->SetMarkerColor(kCol[j]); g->SetLineColor(kCol[j]); g->SetMarkerStyle(kMk[j]); g->SetMarkerSize(kMk[j] == 33 ? 1.2 : 0.8);
        g->Draw("PZ same");
        if (leg) leg->AddEntry(g, row[j].label.c_str(), "PE");
    }
    if (leg) leg->Draw();
    const std::string chg = kind == 0 ? "#mu^{+}" : kind == 1 ? "#mu^{-}" : "#mu^{+} / #mu^{-}";
    if (last) Txt(0.11, 0.90, Form("Pb+Pb 20%d / 2024+25+26, 0-80%%, ", y) + chg, 22);
    else {
        Txt(0.11, 1. - 22. / hpx, Form("Pb+Pb 20%d / 2024+25+26, 0-80%%, ", y) + chg);
        Txt(0.11, 1. - 58. / hpx, kEpsTex, 22);
    }
}
}  // namespace YearRatio

void plot_pbpb_mu4_year_ratio_by_charge()
{
    using namespace YearRatio;
    gROOT->SetBatch(kTRUE); gStyle->SetOptStat(0); gStyle->SetOptTitle(0);
    Split::RequireDataArea(kOut); gSystem->mkdir(kOut.c_str(), kTRUE);
    const Data dp = Load("muplus"), dm = Load("muminus");
    const auto cols = QEtaRows(dp.pe);   // 2 pT groups -> left / right
    const double W = 1700, H = 1500;
    const double fr[3] = {0.375, 0.375, 0.25};
    const double yb[3] = {1. - fr[0], 1. - fr[0] - fr[1], 0.};
    for (int y : kYears) {
        TCanvas c(Form("cc%d", y), "", (int)W, (int)H);
        for (size_t ic = 0; ic < cols.size(); ++ic) {
            double lo = 0.85, hi = 1.15;   // common y range of mu+ and mu- within a column
            YRange(dp, y, cols[ic], lo, hi); YRange(dm, y, cols[ic], lo, hi);
            double rlo = 0.95, rhi = 1.05;   // flat ratio row
            for (const auto& s : cols[ic]) for (int q = 0; q < dp.nq; ++q) {
                const Rat a = ChargeRatio(CellRatio(dp, y, {q}, s.ps), CellRatio(dm, y, {q}, s.ps));
                if (a.ok) { rlo = std::min(rlo, a.r - a.e - 0.02); rhi = std::max(rhi, a.r + a.e + 0.02); }
            }
            for (int k = 0; k < 3; ++k) {
                const double x0 = ic * 0.5, x1 = x0 + 0.5;
                auto* pad = new TPad(Form("p%d_%zu_%d", y, ic, k), "", x0, yb[k], x1, yb[k] + fr[k]);
                pad->Draw(); pad->cd();
                DrawChargePanel(pad, dp, dm, k, y, cols[ic], k == 2 ? rlo : lo, k == 2 ? rhi : hi, fr[k] * H);
                c.cd();
            }
        }
        c.SaveAs((kOut + Form("ratio_to_24_25_26_vs_q_eta_by_charge_20%d.png", y)).c_str());
    }
}

void plot_pbpb_mu4_year_ratio(std::string charge = "both")
{
    using namespace YearRatio;
    gROOT->SetBatch(kTRUE); gStyle->SetOptStat(0); gStyle->SetOptTitle(0);
    const Data d = Load(charge);
    const std::string chgTex = d.chgTex;
    const std::string dir = kOut + (charge == "both" ? "" : charge + "/");
    Split::RequireDataArea(dir); gSystem->mkdir(dir.c_str(), kTRUE);
    const auto& qr = Mu4FineQEta::Ranges();
    const std::vector<double>& pe = d.pe;
    const int nq = d.nq, np = d.np;
    const auto& cnt = d.cnt; const auto& yr = d.yr; const auto& base = d.base; const auto& baseC = d.baseC;
    const auto& R = d.R;
    FILE* csv = fopen((dir + "ratio_to_24_25_26.csv").c_str(), "w");
    if (!csv) throw std::runtime_error("cannot write csv");
    fprintf(csv, "year,qeta_lo,qeta_hi,pt_lo,pt_hi,num_year,den_year,num_base,den_base,ratio,err,ratio_ctr_standardized\n");
    FILE* sum = fopen((dir + "ratio_to_24_25_26_summary.txt").c_str(), "w");
    if (!sum) throw std::runtime_error("cannot write summary");
    for (int y : kYears) {
        double maxd = 0, sd = 0, sn = 0;
        for (int q = 0; q < nq; ++q) for (int p = 0; p < np; ++p) {
            double exp = 0; bool ok = true;   // expected passing = sum_c den_Y,c x eps_base,c
            for (int c = 0; c < kNCtr; ++c) { const double n = cnt.at(y)[c][q][p].n; if (n > 0 && baseC[c][q][p].n <= 0) ok = false; exp += n * baseC[c][q][p].e(); }
            const double rs = ok && exp > 0 ? yr.at(y)[q][p].k / exp : -1;
            const Rat& a = R.at(y)[q][p];
            if (a.ok && rs > 0) { const double n = yr.at(y)[q][p].n, d = a.r - rs; sd += n * d; sn += n; if (n > 1000) maxd = std::max(maxd, std::fabs(d)); }
            fprintf(csv, "20%d,%.2f,%.2f,%.4f,%.4f,%.0f,%.0f,%.0f,%.0f,%.5f,%.5f,%.5f\n", y, qr[q].first, qr[q].second, pe[p], pe[p + 1],
                    yr.at(y)[q][p].k, yr.at(y)[q][p].n, base[q][p].k, base[q][p].n, a.ok ? a.r : -1, a.ok ? a.e : -1, rs);
        }
        // inclusive ratios
        fprintf(sum, "=== 20%d / (24+25+26), %s ===\n", y, charge.c_str());
        fprintf(sum, "centrality composition: r_raw - r_standardized: mean (den-weighted) %+.4f, max |.| (den_year > 1000) %.4f\n", sd / sn, maxd);
        // (i) pT dependence at fixed q*eta: chi2 of r(pT) about its weighted mean per q*eta bin; (ii) q*eta dependence at fixed pT
        double c1 = 0, c2 = 0; int n1 = 0, n2 = 0; double cl = 0, ch = 0; int nl = 0, nh = 0, nbad = 0;
        std::vector<double> rq;
        for (int q = 0; q < nq; ++q) {
            Chi a = Flat(R.at(y)[q]); c1 += a.c; n1 += a.n; rq.push_back(a.wm);
            if (a.n > 0 && TMath::Prob(a.c, a.n) < 1e-3) ++nbad;
            std::vector<Rat> lo, hi;
            for (int p = 0; p < np; ++p) (pe[p + 1] <= 8.001 ? lo : hi).push_back(R.at(y)[q][p]);
            Chi l = Flat(lo), h = Flat(hi); cl += l.c; nl += l.n; ch += h.c; nh += h.n;
        }
        for (int p = 0; p < np; ++p) { std::vector<Rat> v; for (int q = 0; q < nq; ++q) v.push_back(R.at(y)[q][p]); Chi a = Flat(v); c2 += a.c; n2 += a.n; }
        fprintf(sum, "pT dependence at fixed q*eta: chi2/ndf %.1f/%d = %.2f (pT<8: %.2f, pT>8: %.2f); q*eta bins with p < 1e-3: %d/%d\n", c1, n1, c1 / n1, cl / nl, ch / nh, nbad, nq);
        fprintf(sum, "q*eta dependence at fixed pT: chi2/ndf %.1f/%d = %.2f\n", c2, n2, c2 / n2);
        for (double ptmin : {4.5, 5.99}) {
            double c = 0; int n = 0;
            for (int q = 0; q < nq; ++q) { std::vector<Rat> v; for (int p = 0; p < np; ++p) if (pe[p] >= ptmin - 1e-3) v.push_back(R.at(y)[q][p]); Chi a = Flat(v); c += a.c; n += a.n; }
            fprintf(sum, "pT dependence at fixed q*eta, pT > %.2f: chi2/ndf %.1f/%d = %.2f\n", ptmin, c, n, c / n);
        }
        // pT dependence after removing the q*eta profile, i.e. <r / r(q*eta)> per pT bin; and the raw q*eta-integrated ratio
        for (int p = 0; p < np; ++p) {
            Cnt a, b; std::vector<Rat> v;
            for (int q = 0; q < nq; ++q) { a.add(yr.at(y)[q][p]); b.add(base[q][p]);
                Rat t = R.at(y)[q][p]; if (t.ok) { t.r /= rq[q]; t.e /= rq[q]; } v.push_back(t); }
            const Rat i = Ratio(a, b, InBaseline(y)); const Chi m = Flat(v);
            fprintf(sum, "  pT %6.2f-%6.2f  den_year %8.0f  r(q*eta-integrated) %.4f +- %.4f   <r/r_mean(q*eta)> %.4f\n", pe[p], pe[p + 1], a.n, i.r, i.e, m.wm);
        }
        fprintf(sum, "r_mean(q*eta) (pT-weighted mean), chi2/ndf of its pT dependence:\n");
        for (int q = 0; q < nq; ++q) { Chi a = Flat(R.at(y)[q]); fprintf(sum, "  [%5.2f,%5.2f) %.4f  %.2f\n", qr[q].first, qr[q].second, a.wm, a.n ? a.c / a.n : 0.); }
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
            for (int q = 0; q < nq; ++q) for (int k = 0; k < np; ++k) if (R.at(y)[q][k].ok) {
                const int b = h->GetXaxis()->FindBin(0.5 * (qr[q].first + qr[q].second));
                h->SetBinContent(b, k + 1, std::min(std::max(R.at(y)[q][k].r, 1 - zr + 1e-4), 1 + zr - 1e-4));   // saturate at the colour-scale ends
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
    // ---- 2D per centrality class: one PNG per year, the 6 classes as subplots (USER 2026-11-26); same-class baseline
    {
        const std::string cdir = dir + "centrality/";
        gSystem->mkdir(cdir.c_str(), kTRUE);
        const int ncol = (int)std::ceil(std::sqrt((double)kNCtr)), nrow = (kNCtr + ncol - 1) / ncol;
        for (int y : kYears) {
            TCanvas c(Form("c2ctr_%d", y), "", 900 * ncol, 650 * nrow); c.Divide(ncol, nrow, 0.002, 0.002);
            for (int k = 0; k < kNCtr; ++k) {
                auto* p = c.cd(k + 1); p->SetMargin(0.09, 0.15, 0.12, 0.14); p->SetLogy(); p->SetTicks(1, 1); p->SetFrameFillColor(kGray + 1);
                auto* h = new TH2D(Form("h2c_%d_%d", y, k), "", (int)qe.size() - 1, qe.data(), np, pe.data());
                for (int q = 0; q < nq; ++q) for (int j = 0; j < np; ++j) {
                    const Rat a = CtrRatio(d, y, k, q, {j}); if (!a.ok) continue;
                    const int b = h->GetXaxis()->FindBin(0.5 * (qr[q].first + qr[q].second));
                    h->SetBinContent(b, j + 1, std::min(std::max(a.r, 1 - zr + 1e-4), 1 + zr - 1e-4));   // saturate at the colour-scale ends
                }
                h->SetMinimum(1 - zr); h->SetMaximum(1 + zr);
                h->GetXaxis()->SetTitle("q#upoint#eta"); h->GetYaxis()->SetTitle("p_{T} [GeV]"); h->GetYaxis()->SetMoreLogLabels();
                h->GetZaxis()->SetTitle("#varepsilon(year, cent.) / #varepsilon(2024+25+26, cent.)");
                Font(h->GetXaxis(), 1.1); Font(h->GetYaxis(), 1.3); Font(h->GetZaxis(), 1.6);
                h->Draw("COLZ");
                Txt(0.09, 0.945, Form("Pb+Pb 20%d / 2024+25+26, %d-%d%%, ", y, GetDrCorrCtrBin(k, 24).lo, GetDrCorrCtrBin(k, 24).hi) + chgTex);
                Txt(0.09, 0.885, kEpsTex + std::string(",  colour scale limited to 0.8 to 1.2"), 22);
            }
            c.SaveAs((cdir + Form("ratio_to_24_25_26_2d_ctr_20%d.png", y)).c_str());
        }
    }
    // ---- vs q*eta: columns = years, rows = [4, 6) GeV | [6, 8) GeV + merged [8, 60) GeV
    {
        const auto rows = QEtaRows(pe);
        const int nr = (int)rows.size(), nc = (int)kYears.size();
        TCanvas c("cq", "", 800 * nc, 560 * nr); c.Divide(nc, nr, 0.001, 0.001);
        for (int ig = 0; ig < nr; ++ig) for (int iy = 0; iy < nc; ++iy) {
            double lo = 0.85, hi = 1.15;   // all points incl. error bars; at least 0.85-1.15
            YRange(d, kYears[iy], rows[ig], lo, hi);
            DrawQEtaPanel(c.cd(ig * nc + iy + 1), d, kYears[iy], rows[ig], lo, hi);
        }
        c.SaveAs((dir + "ratio_to_24_25_26_vs_q_eta.png").c_str());
    }
    // ---- vs pT in the coarse cells (eta^pair cells applied to q*eta); years overlaid
    {
        const auto cells = CoarseQEtaCells();
        FILE* cc = fopen((dir + "ratio_to_24_25_26_coarse_q_eta.csv").c_str(), "w");
        if (!cc) throw std::runtime_error("cannot write coarse csv");
        fprintf(cc, "year,qeta_lo,qeta_hi,pt_lo,pt_hi,num_year,den_year,num_base,den_base,ratio,err\n");
        const int n = (int)cells.size(), ncol = (int)std::ceil(std::sqrt((double)n)), nrow = (n + ncol - 1) / ncol;
        TCanvas c("cpt", "", 700 * ncol, 560 * nrow); c.Divide(ncol, nrow, 0.001, 0.001);
        for (int i = 0; i < n; ++i) {
            const auto& cl = cells[i];
            std::map<int, std::vector<Rat>> v;
            double lo = 0.85, hi = 1.15;
            for (int y : kYears) for (int p = 0; p < np; ++p) {
                const Rat a = CellRatio(d, y, cl.qs, {p}); v[y].push_back(a);
                Cnt ny, nb; for (int q : cl.qs) { ny.add(yr.at(y)[q][p]); nb.add(base[q][p]); }
                fprintf(cc, "20%d,%.2f,%.2f,%.4f,%.4f,%.0f,%.0f,%.0f,%.0f,%.5f,%.5f\n", y, cl.lo, cl.hi, pe[p], pe[p + 1], ny.k, ny.n, nb.k, nb.n, a.ok ? a.r : -1, a.ok ? a.e : -1);
                if (a.ok) { lo = std::min(lo, a.r - a.e - 0.02); hi = std::max(hi, a.r + a.e + 0.02); }
            }
            auto* p = c.cd(i + 1); p->SetMargin(0.13, 0.03, 0.13, 0.25); p->SetTicks(1, 1); p->SetLogx();
            TH1F* fr = p->DrawFrame(pe.front(), lo, pe.back(), hi);
            fr->GetXaxis()->SetTitle("p_{T} [GeV]"); fr->GetYaxis()->SetTitle("#varepsilon(year) / #varepsilon(2024+25+26)");
            fr->GetXaxis()->SetMoreLogLabels(); fr->GetXaxis()->SetNoExponent();
            Font(fr->GetXaxis(), 1.2); Font(fr->GetYaxis(), 1.7);
            auto* l1 = new TLine(pe.front(), 1., pe.back(), 1.); l1->SetLineStyle(2); l1->SetLineColor(kGray + 2); l1->Draw();
            // legend in the top margin, above the frame
            auto* leg = new TLegend(0.13, 0.775, 0.97, 0.86); leg->SetNColumns(4); leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextFont(43); leg->SetTextSize(21);
            for (int iy = 0; iy < (int)kYears.size(); ++iy) {
                const int y = kYears[iy];
                auto* g = new TGraphAsymmErrors();
                for (int k = 0; k < np; ++k) {
                    const Rat& a = v[y][k]; if (!a.ok) continue;
                    const double x = std::sqrt(pe[k] * pe[k + 1]) * std::pow(pe[k + 1] / pe[k], 0.12 * (iy - 1.5));   // log-x offset per year
                    const int m = g->GetN(); g->SetPoint(m, x, a.r); g->SetPointError(m, 0, 0, a.e, a.e);
                }
                g->SetMarkerColor(kCol[iy]); g->SetLineColor(kCol[iy]); g->SetMarkerStyle(kMk[iy]); g->SetMarkerSize(kMk[iy] == 33 ? 1.3 : 0.9);
                g->Draw("PZ same");
                leg->AddEntry(g, Form("20%d", y), "PE");
            }
            leg->Draw();
            Txt(0.13, 0.94, Form("Pb+Pb year / 2024+25+26, %.1f < q#upoint#eta < %.1f, 0-80%%, ", cl.lo, cl.hi) + chgTex, 24);
            Txt(0.13, 0.885, kEpsTex, 20);
        }
        fclose(cc);
        c.SaveAs((dir + "ratio_to_24_25_26_vs_pt_coarse_q_eta.png").c_str());
    }
    // ---- centrality: one PNG per pT bin of the vs-q*eta rows, 2x2 = years, the 6 classes overlaid
    {
        const std::string cdir = dir + "centrality/";
        gSystem->mkdir(cdir.c_str(), kTRUE);
        FILE* cc = fopen((cdir + "ratio_to_24_25_26_ctr.csv").c_str(), "w");
        if (!cc) throw std::runtime_error("cannot write centrality csv");
        fprintf(cc, "year,ctr,qeta_lo,qeta_hi,pt_lo,pt_hi,num_year,den_year,num_base,den_base,ratio,err\n");
        const std::vector<double> qe = QEtaEdges();
        for (const auto& row : QEtaRows(pe)) for (const auto& s : row) {
            const double plo = pe[s.ps.front()], phi = pe[s.ps.back() + 1];
            TCanvas c(Form("cctr_%d", s.ps.front()), "", 1600, 1120); c.Divide(2, 2, 0.001, 0.001);
            for (int iy = 0; iy < (int)kYears.size(); ++iy) {
                const int y = kYears[iy];
                double lo = 0.9, hi = 1.1;
                std::vector<std::vector<Rat>> v(kNCtr, std::vector<Rat>(nq));
                for (int k = 0; k < kNCtr; ++k) for (int q = 0; q < nq; ++q) {
                    Cnt ny, nb; const Rat a = CtrRatio(d, y, k, q, s.ps, &ny, &nb); v[k][q] = a;
                    fprintf(cc, "20%d,%s,%.2f,%.2f,%.4f,%.4f,%.0f,%.0f,%.0f,%.0f,%.5f,%.5f\n", y, GetDrCorrCtrBin(k, 24).tag.c_str(), qr[q].first, qr[q].second,
                            plo, phi, ny.k, ny.n, nb.k, nb.n, a.ok ? a.r : -1, a.ok ? a.e : -1);
                }
                // double ratio to the reference class 10-20 % of the same year: r_{Y,c} / r_{Y,10-20} (disjoint data: errors in quadrature)
                int kref = -1; for (int k = 0; k < kNCtr; ++k) if (GetDrCorrCtrBin(k, 24).lo == 10 && GetDrCorrCtrBin(k, 24).hi == 20) kref = k;
                if (kref < 0) throw std::runtime_error("10-20% class not found");
                std::vector<std::vector<Rat>> w(kNCtr, std::vector<Rat>(nq));
                for (int k = 0; k < kNCtr; ++k) for (int q = 0; q < nq; ++q) if (k != kref) {
                    w[k][q] = ChargeRatio(v[k][q], v[kref][q]);   // generic quotient of two independent ratios
                    if (w[k][q].ok) { lo = std::min(lo, w[k][q].r - w[k][q].e - 0.02); hi = std::max(hi, w[k][q].r + w[k][q].e + 0.02); }
                }
                auto* p = c.cd(iy + 1); p->SetMargin(0.11, 0.02, 0.13, 0.25); p->SetTicks(1, 1);
                TH1F* fr = p->DrawFrame(qe.front(), lo, qe.back(), hi);
                fr->GetXaxis()->SetTitle("q#upoint#eta"); fr->GetYaxis()->SetTitle("r(cent.) / r(10-20%)");
                Font(fr->GetXaxis(), 1.2); Font(fr->GetYaxis(), 1.5);
                auto* l1 = new TLine(qe.front(), 1., qe.back(), 1.); l1->SetLineStyle(2); l1->SetLineColor(kGray + 2); l1->Draw();
                auto* leg = new TLegend(0.11, 0.775, 0.98, 0.885); leg->SetNColumns(5); leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextFont(43); leg->SetTextSize(21);
                for (int k = 0; k < kNCtr; ++k) {
                    if (k == kref) continue;
                    auto* g = new TGraphAsymmErrors();
                    for (int q = 0; q < nq; ++q) {
                        const Rat& a = w[k][q]; if (!a.ok) continue;
                        const double wd = qr[q].second - qr[q].first, x = 0.5 * (qr[q].first + qr[q].second) + wd * 0.13 * (k - 0.5 * (kNCtr - 1));
                        const int n = g->GetN(); g->SetPoint(n, x, a.r); g->SetPointError(n, 0, 0, a.e, a.e);
                    }
                    g->SetMarkerColor(kCtrCol[k]); g->SetLineColor(kCtrCol[k]); g->SetMarkerStyle(kCtrMk[k]); g->SetMarkerSize(kCtrMk[k] == 33 ? 1.1 : 0.7);
                    g->Draw("PZ same");
                    leg->AddEntry(g, Form("%d-%d%%", (int)GetDrCorrCtrBin(k, 24).lo, (int)GetDrCorrCtrBin(k, 24).hi), "PE");
                }
                leg->Draw();
                Txt(0.11, 0.950, Form("Pb+Pb 20%d / 2024+25+26, %.2f < p_{T} < %.2f GeV, ", y, plo, phi) + chgTex);
                Txt(0.11, 0.900, "r = #varepsilon(year, cent.) / #varepsilon(2024+25+26, cent.);  #varepsilon = P(2mu4 | mu4, #DeltaR > 0.8)", 19);
            }
            c.SaveAs((cdir + Form("ratio_to_24_25_26_vs_q_eta_ctr_pt%s_%s.png", Form("%.2f", plo), Form("%.2f", phi))).c_str());
        }
        fclose(cc);
    }
}
