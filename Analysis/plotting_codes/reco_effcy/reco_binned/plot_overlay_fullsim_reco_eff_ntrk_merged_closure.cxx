// =================================================================================================
// plot_overlay_fullsim_reco_eff_ntrk_merged_closure.cxx
//
// Pb+Pb (HIJING-overlay FULL) pair reco efficiency: MERGED N_trk^{HI Tight} study classes vs the current classes
// (docs/tracking/pbpb_reco_eff_ntrk_binning.md, 2026-12-15 (b); user: merge 1800-2000 with 2000-2250 and 2250-2550 with 2550-inf,
// 3+1D (ptfine3D_m_interp) and 2+1D (ptfine2D_interp, m integrated) each). STUDY: the canonical PbPbRecoEffNtrkBins.h edges are unchanged.
// Inputs (fill_overlay_fullsim_reco_eff_split_closure.C, with_minv_integrated = true, MC-truth prior "nom"):
//   merged : ..._ntrk<lo>_<hi>_<wp>WP[_strict_same_sample]_with2D.root (ctr_bin_last, header (8)); histograms "" = merged population,
//            "_member_ntrk<lo>_<hi>" = the merged eps applied to one member class's pairs
//   current: the member classes' own ..._ntrk<lo>_<hi>_<wp>WP[_strict_same_sample]_with2D.root
// Comparisons on IDENTICAL pairs (checked: truth histograms equal per replica to 1e-9 relative):
//   merged population: current eps (each pair its own class, = sum of the member files' corr / truth) vs merged eps;
//   each member class : its own class eps vs the merged eps.
// Errors = RMS over the 50 Poisson bootstrap replicas (per-event replicas; the event hash is class independent, so summing
// member files per replica is the same bootstrap).
// Outputs (PNG + txt), <sample>/plots/reco_eff_pair/<wp>/ntrk_merged_closure/:
//   <mode>/closure_<view>_<pop>_<wp>WP.png   views pt_in_eta, ptfine_in_eta, eta_in_pt, m_in_pt; pop = merged class or member class
//   <mode>/closure_summary_<wp>WP.png        integrated closure, inclusive and per m_mumu bin, every population
//   summary_<wp>WP.txt
// Usage (from Analysis/plotting_codes/reco_effcy/reco_binned/):
//   root -l -b -q 'plot_overlay_fullsim_reco_eff_ntrk_merged_closure.cxx+'
// =================================================================================================
#include "plot_overlay_fullsim_reco_eff_2d_vs_3d_closure.cxx"

namespace ovl_merge {
using namespace ovl_split_plot;
using ovl_2d3d::Integ;
using ovl_2d3d::Integrated;
using ovl_2d3d::Get;
using ovl_2d3d::kP3;
using ovl_2d3d::kP2;

std::string Lab(int lo, int hi_excl_or_open, bool open)   // N_trk range text, as PbPbRecoEffNtrk::Text
{
    return open ? Form("> %d HI-Tight tracks", lo - 1) : Form("%d-%d HI-Tight tracks", lo, hi_excl_or_open - 1);
}
std::string Short(int lo, int hi, bool open) { return open ? Form("#geq%d", lo) : Form("%d-%d", lo, hi - 1); }
// a + b (per replica), detached clone
TH2D* Sum(const std::vector<TH2D*>& hs, const std::string& name)
{
    auto* o = (TH2D*)hs.front()->Clone(name.c_str());
    o->SetDirectory(nullptr);
    for (size_t i = 1; i < hs.size(); ++i) o->Add(hs[i]);
    return o;
}
void SameTruth(const TH2D* a, const TH2D* b, const std::string& what)
{
    if (a->GetNbinsX() != b->GetNbinsX() || a->GetNbinsY() != b->GetNbinsY()) throw std::runtime_error(what + ": binning differs");
    for (int i = 1; i <= a->GetNbinsX(); ++i)
        for (int j = 1; j <= a->GetNbinsY(); ++j) {
            const double x = a->GetBinContent(i, j), y = b->GetBinContent(i, j);
            if (std::fabs(x - y) > 1e-9 * std::max(std::fabs(x), std::fabs(y)) && !(x == 0 && y == 0))
                throw std::runtime_error(what + Form(": truth differs in (%d, %d): %.12g vs %.12g -- not the same pairs", i, j, x, y));
        }
}
// series s = 0 current 3+1D, 1 current 2+1D, 2 merged 3+1D, 3 merged 2+1D
const Color_t kCol[4] = {kGreen + 2, kBlue + 1, kGreen + 2, kBlue + 1};
const Style_t kMk[4] = {22, 21, 26, 25};
}  // namespace ovl_merge

void plot_overlay_fullsim_reco_eff_ntrk_merged_closure(bool use_tight = true)
{
    using namespace ovl_merge;
    gROOT->SetBatch(true);
    gStyle->SetOptStat(0);
    const std::string wp = use_tight ? "tight" : "medium";
    // the user's merges (study), as index ranges into PbPbRecoEffNtrk::Edges(): [1800, 2250) and [2250, inf)
    const std::vector<std::pair<int, int>> groups = {{6, 7}, {8, 9}};
    for (const auto& g : groups)
        if (g.second >= PbPbRecoEffNtrk::NBins() || g.first >= g.second) throw std::runtime_error("bad merge group");
    // the user's request names these ranges: fail loudly if the canonical edges ever move under the index groups
    if (PbPbRecoEffNtrk::Lo(6) != 1800 || PbPbRecoEffNtrk::Hi(7) != 2250 || PbPbRecoEffNtrk::Lo(8) != 2250 || PbPbRecoEffNtrk::Hi(9) != PbPbRecoEffNtrk::kOpen)
        throw std::runtime_error("merge groups no longer match the requested [1800, 2250) and [2250, inf)");
    const PairRecoEffSample S0 = GetPairRecoEffSample(OverlayRecoEffKey(false, "ntrk"), 24, 0);
    const std::string pdir = S0.plots_root + "reco_eff_pair/" + wp + "/ntrk_merged_closure/";
    if (pdir.rfind("/usatlas/u/yuhanguo/usatlasdata/", 0) != 0) throw std::runtime_error("plot dir not in the data area: " + pdir);
    for (const char* sd : {"split_nominal", "strict_same_sample"}) gSystem->mkdir((pdir + sd).c_str(), true);
    const std::string txt_path = pdir + "summary_" + wp + "WP.txt";
    std::ofstream txt(txt_path);
    if (!txt) throw std::runtime_error("cannot open " + txt_path);
    txt << "Pb+Pb overlay FULL, " << wp << " WP, MC-truth prior. Closure = sum(reco x 1/eps) / sum(truth); error = bootstrap rms.\n"
        << "3+1D = " << kP3 << ", 2+1D = " << kP2 << "; 'current' = eps of each pair's own current N_trk class, 'merged' = eps of the merged class.\n";
    const std::string closure_dir = S0.reco_dir + "closure/pair_reco_eff_split_closure_";

    for (int strict = 0; strict < 2; ++strict) {
        const std::string mode = strict ? "strict_same_sample" : "split_nominal";
        const std::string mode_txt = strict ? "strict same-sample" : "split sample (#varepsilon: half A, closure: half B)";
        const std::string fsuf = "_" + wp + "WP" + (strict ? "_strict_same_sample" : "") + "_with2D.root";
        txt << "\n== " << mode << " ==\n";
        std::vector<std::string> cat_lab;                       // summary x categories (populations)
        std::vector<std::vector<std::vector<Integ>>> summ;      // [panel: 0 incl, 1..nm][series][category]
        std::vector<double> em;
        auto open = [](const std::string& p) {
            std::unique_ptr<TFile> f(TFile::Open(p.c_str(), "READ"));
            if (!f || f->IsZombie()) throw std::runtime_error("cannot open " + p);
            if (f->Get("test_run")) throw std::runtime_error("test-run file " + p);
            auto* pr = (TNamed*)f->Get("procedures");
            const std::string pl = pr ? pr->GetTitle() : "";
            if (pl.find(kP3) == std::string::npos || pl.find(kP2) == std::string::npos)
                throw std::runtime_error(p + ": procedures '" + pl + "' lack " + kP3 + " / " + kP2);
            return f;
        };
        for (const auto& grp : groups) {
            const int lo = PbPbRecoEffNtrk::Lo(grp.first), hi = PbPbRecoEffNtrk::Hi(grp.second);
            const bool mopen = hi == PbPbRecoEffNtrk::kOpen;
            const std::string mtag = "_ntrk" + std::to_string(lo) + "_" + PbPbRecoEffNtrk::HiStr(grp.second);
            const std::string label = S0.product_label.substr(0, S0.product_label.size() - S0.ctr_tag.size());
            auto fM = open(closure_dir + label + mtag + fsuf);
            if (!fM->Get("merged_member_classes")) throw std::runtime_error("not a merged-class file: " + std::string(fM->GetName()));
            std::vector<std::unique_ptr<TFile>> fC;
            std::vector<std::string> ctag;
            for (int j = grp.first; j <= grp.second; ++j) {
                const PairRecoEffSample S = GetPairRecoEffSample(OverlayRecoEffKey(false, "ntrk"), 24, j);
                fC.push_back(open(S.reco_dir + "closure/pair_reco_eff_split_closure_" + S.product_label + fsuf));
                ctag.push_back(S.ctr_tag);
            }
            const auto ept = Vec(fM.get(), "edges_pt"), eeta = Vec(fM.get(), "edges_eta"), ept150 = Vec(fM.get(), "edges_pt150"),
                       eptF = Vec(fM.get(), "edges_pt_reco_effcy");
            em = Vec(fM.get(), "edges_m");
            const int nm = em.size() - 1, npt = ept.size() - 1;
            if (summ.empty()) summ.assign(nm + 1, std::vector<std::vector<Integ>>(4));
            // populations: p = 0 merged class, p = 1.. member class j
            const int npop = 1 + (int)fC.size();
            for (int ipop = 0; ipop < npop; ++ipop) {
                const bool merged_pop = ipop == 0;
                const int jm = grp.first + ipop - 1;
                const std::string ptag = merged_pop ? mtag : ctag[ipop - 1];
                const std::string sub = merged_pop ? "" : "_member" + ctag[ipop - 1];
                const std::string pop_text = merged_pop ? Lab(lo, hi, mopen) + " (merged class)"
                                                        : Lab(PbPbRecoEffNtrk::Lo(jm), PbPbRecoEffNtrk::Hi(jm), PbPbRecoEffNtrk::Hi(jm) == PbPbRecoEffNtrk::kOpen);
                const std::string mshort = Short(lo, hi, mopen);
                cat_lab.push_back(merged_pop ? Short(lo, hi, mopen) + " (all)"
                                             : Short(PbPbRecoEffNtrk::Lo(jm), PbPbRecoEffNtrk::Hi(jm), PbPbRecoEffNtrk::Hi(jm) == PbPbRecoEffNtrk::kOpen));
                // series histograms for view v: {truth, corr[4]}; the current ones summed over members for the merged population
                auto series = [&](const std::string& v, std::vector<TH2D*>& own) {
                    std::vector<TH2D*> c(4);
                    TH2D* t = Get(fM.get(), "h_" + v + "_truth_nom" + sub);
                    c[2] = Get(fM.get(), "h_" + v + "_corr_" + kP3 + "_nom" + sub);
                    c[3] = Get(fM.get(), "h_" + v + "_corr_" + kP2 + "_nom" + sub);
                    std::vector<TH2D*> tc, c3, c2;
                    for (int i = 0; i < (int)fC.size(); ++i) {
                        if (!merged_pop && i != ipop - 1) continue;
                        tc.push_back(Get(fC[i].get(), "h_" + v + "_truth_nom"));
                        c3.push_back(Get(fC[i].get(), "h_" + v + "_corr_" + std::string(kP3) + "_nom"));
                        c2.push_back(Get(fC[i].get(), "h_" + v + "_corr_" + std::string(kP2) + "_nom"));
                    }
                    TH2D* tcur = Sum(tc, "tcur_" + v + ptag); own.push_back(tcur);
                    SameTruth(t, tcur, mode + " " + v + " " + ptag);
                    c[0] = Sum(c3, "c3cur_" + v + ptag); own.push_back(c[0]);
                    c[1] = Sum(c2, "c2cur_" + v + ptag); own.push_back(c[1]);
                    c.push_back(t);   // c[4] = truth
                    return c;
                };
                // ---- integrated closure from m_in_pt (bins p*nm + m)
                {
                    std::vector<TH2D*> own;
                    const auto c = series("m_in_pt", own);
                    {   // plain text in the txt (no TLatex)
                        std::string r = Short(lo, hi, mopen) + " | pop " + cat_lab.back();
                        for (size_t q; (q = r.find("#geq")) != std::string::npos;) r.replace(q, 4, ">=");
                        txt << Form("%-22s", r.c_str());
                    }
                    for (int j = 0; j <= nm; ++j) {
                        std::vector<int> bins;
                        for (int p = 0; p < npt; ++p) for (int m = 0; m < nm; ++m) if (j == 0 || m == j - 1) bins.push_back(p * nm + m);
                        txt << (j ? Form("  m%d:", j - 1) : "  incl:");
                        for (int s = 0; s < 4; ++s) {
                            summ[j][s].push_back(Integrated(c[s], c[4], bins));
                            txt << Form(" %s %.3f+-%.3f", s == 0 ? "cur3" : s == 1 ? "cur2" : s == 2 ? "mrg3" : "mrg2", summ[j][s].back().v, summ[j][s].back().e);
                        }
                    }
                    txt << "\n";
                    for (auto* h : own) delete h;
                }
                // ---- closure views
                struct V { std::string name; std::vector<double> x, panel; std::string xt, pvar, punit; bool logx; };
                const std::vector<V> views = {
                    {"pt_in_eta", ept150, eeta, "p_{T}^{pair} [GeV]", "#eta^{pair}", "", true},
                    {"ptfine_in_eta", eptF, eeta, "p_{T}^{pair} [GeV]", "#eta^{pair}", "", true},
                    {"eta_in_pt", eeta, ept, "#eta^{pair}", "p_{T}^{pair}", " GeV", false},
                    {"m_in_pt", em, ept, "m_{#mu#mu} [GeV]", "p_{T}^{pair}", " GeV", false}};
                for (const auto& v : views) {
                    std::vector<TH2D*> own;
                    const auto c = series(v.name, own);
                    const int nx = v.x.size() - 1, np = v.panel.size() - 1;
                    const int ncol = np <= 3 ? np : (int)std::ceil(std::sqrt((double)np)), nrow = (np + ncol - 1) / ncol;
                    const double band = 95.;
                    TCanvas cv("cv", "", 420 * ncol, 360 * nrow + band);
                    const double fb = band / (360. * nrow + band);
                    auto* pleg = new TPad("pleg", "", 0., 1. - fb, 1., 1.); auto* pmain = new TPad("pmain", "", 0., 0., 1., 1. - fb);
                    pleg->Draw(); pmain->Draw(); pmain->Divide(ncol, nrow);
                    std::vector<TObject*> keep;
                    std::vector<TH1D*> lh(4, nullptr);
                    for (int p = 0; p < np; ++p) {
                        pmain->cd(p + 1); gPad->SetLogx(v.logx); gPad->SetGridy(); gPad->SetLeftMargin(0.16); gPad->SetBottomMargin(0.14);
                        gPad->SetTopMargin(0.12);
                        std::vector<Series> ss;
                        for (int s = 0; s < 4; ++s) ss.push_back(Extract(c[s], c[4], p * nx, nx));
                        TH1D* fr = new TH1D(Form("fr_%s_%d", v.name.c_str(), p), "", nx, v.x.data()); keep.push_back(fr);
                        const auto yr = IsEtaView(v.name) ? EtaRatioRange(ss) : CappedRatioRange(ss);
                        fr->SetMinimum(yr.first); fr->SetMaximum(yr.second);
                        fr->GetYaxis()->SetTitle("corrected / truth"); fr->GetXaxis()->SetTitle(v.xt.c_str());
                        fr->GetXaxis()->SetTitleSize(0.05); fr->GetYaxis()->SetTitleSize(0.05); fr->Draw("AXIS");
                        for (int s = 0; s < 4; ++s) {
                            auto* g = new TGraphErrors(); keep.push_back(g);
                            for (int i = 0; i < nx; ++i) {
                                if (ss[s].v[i] <= 0) continue;
                                const double off = 0.2 + 0.2 * s, xl = v.x[i], xh = v.x[i + 1];
                                const double x = v.logx ? std::exp(std::log(xl) + (std::log(xh) - std::log(xl)) * off) : xl + (xh - xl) * off;
                                g->AddPoint(x, ss[s].v[i]); g->SetPointError(g->GetN() - 1, 0, ss[s].e[i]);
                            }
                            g->SetMarkerStyle(kMk[s]); g->SetMarkerSize(0.9); g->SetMarkerColor(kCol[s]); g->SetLineColor(kCol[s]); g->SetLineWidth(2);   // width 1: the batch PNG renderer draws some vertical bars black
                            g->Draw("P same");
                            std::vector<double> xs(g->GetX(), g->GetX() + g->GetN()), ys(g->GetY(), g->GetY() + g->GetN());
                            OffScaleArrows(xs, ys, fr->GetMinimum(), fr->GetMaximum(), kCol[s], keep);
                            if (p == 0) {
                                auto* hl = new TH1D(Form("hl_%s_%d", v.name.c_str(), s), "", 1, 0, 1); keep.push_back(hl);
                                hl->SetMarkerStyle(kMk[s]); hl->SetMarkerColor(kCol[s]); hl->SetLineColor(kCol[s]); hl->SetLineWidth(2);
                                lh[s] = hl;
                            }
                        }
                        auto* l1 = new TLine(v.x.front(), 1, v.x.back(), 1); l1->SetLineStyle(2); l1->Draw(); keep.push_back(l1);
                        TLatex lt; lt.SetNDC(); lt.SetTextSize(0.05);
                        lt.DrawLatex(0.20, 0.91, Range(v.panel[p], v.panel[p + 1], v.pvar.c_str(), v.punit.c_str()).c_str());
                    }
                    pleg->cd();
                    auto* lg = new TLegend(0.01, 0.02, 0.99, 0.98); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetNColumns(2);
                    lg->SetTextSize(std::min(0.20, 0.20 * 3. / ncol)); keep.push_back(lg);
                    lg->AddEntry((TObject*)nullptr, ("Pythia8+HIJING, Pb+Pb 2024 conditions, " + pop_text).c_str(), "");
                    lg->AddEntry((TObject*)nullptr, mode_txt.c_str(), "");
                    lg->AddEntry(lh[0], "#varepsilon(p_{T}, #eta^{pair}, m_{#mu#mu}), current N_{trk} classes", "pe");
                    lg->AddEntry(lh[1], "#varepsilon(p_{T}, #eta^{pair}), current N_{trk} classes", "pe");
                    lg->AddEntry(lh[2], ("#varepsilon(p_{T}, #eta^{pair}, m_{#mu#mu}), merged class " + mshort).c_str(), "pe");
                    lg->AddEntry(lh[3], ("#varepsilon(p_{T}, #eta^{pair}), merged class " + mshort).c_str(), "pe");
                    lg->Draw();
                    cv.SaveAs((pdir + mode + "/closure_" + v.name + "_" + ptag.substr(1) + "_" + wp + "WP.png").c_str());
                    for (auto* o : keep) delete o;
                    delete pleg; delete pmain;
                    for (auto* h : own) delete h;
                }
            }
        }

        // ---- summary: integrated closure per population, inclusive + per m bin
        const int nm = em.size() - 1, np = nm + 1, ncat = cat_lab.size();
        const int ncol = (int)std::ceil(std::sqrt((double)np)), nrow = (np + ncol - 1) / ncol;
        const double band = 95.;
        TCanvas cv("cvs", "", 520 * ncol, 400 * nrow + band);
        const double fb = band / (400. * nrow + band);
        auto* pleg = new TPad("plegs", "", 0., 1. - fb, 1., 1.); auto* pmain = new TPad("pmains", "", 0., 0., 1., 1. - fb);
        pleg->Draw(); pmain->Draw(); pmain->Divide(ncol, nrow);
        std::vector<TObject*> keep;
        std::vector<TGraphErrors*> lgr(4, nullptr);
        for (int j = 0; j < np; ++j) {
            pmain->cd(j + 1); gPad->SetGridy(); gPad->SetLeftMargin(0.16); gPad->SetBottomMargin(0.20); gPad->SetTopMargin(0.12);
            TH1D* fr = new TH1D(Form("frs_%d", j), "", ncat, 0, ncat); keep.push_back(fr);
            std::vector<Series> rs(4);
            for (int s = 0; s < 4; ++s) for (int k = 0; k < ncat; ++k) rs[s].v.push_back(summ[j][s][k].v);
            const auto yr = CappedRatioRange(rs);
            fr->SetMinimum(yr.first); fr->SetMaximum(yr.second);
            for (int k = 0; k < ncat; ++k) fr->GetXaxis()->SetBinLabel(k + 1, cat_lab[k].c_str());
            fr->GetXaxis()->SetLabelSize(0.05); fr->GetXaxis()->SetTitle("N_{trk}^{HI Tight} population"); fr->GetXaxis()->SetTitleSize(0.05);
            fr->GetXaxis()->SetTitleOffset(1.6);
            fr->GetYaxis()->SetTitle("corrected / truth"); fr->GetYaxis()->SetTitleSize(0.05); fr->Draw("AXIS");
            for (int s = 0; s < 4; ++s) {
                auto* g = new TGraphErrors(); keep.push_back(g);
                for (int k = 0; k < ncat; ++k) { g->AddPoint(k + 0.2 + 0.2 * s, summ[j][s][k].v); g->SetPointError(k, 0, summ[j][s][k].e); }
                g->SetMarkerStyle(kMk[s]); g->SetMarkerSize(1.0); g->SetMarkerColor(kCol[s]); g->SetLineColor(kCol[s]); g->SetLineWidth(2); g->Draw("P same");   // width 1: the batch PNG renderer draws some vertical bars black
                std::vector<double> xs(g->GetX(), g->GetX() + ncat), ys(g->GetY(), g->GetY() + ncat);
                OffScaleArrows(xs, ys, fr->GetMinimum(), fr->GetMaximum(), kCol[s], keep);
                lgr[s] = g;
            }
            for (int k = 3; k < ncat; k += 3) { auto* ls = new TLine(k, fr->GetMinimum(), k, fr->GetMaximum()); ls->SetLineColor(kGray + 1); ls->Draw(); keep.push_back(ls); }
            auto* l1 = new TLine(0, 1, ncat, 1); l1->SetLineStyle(2); l1->Draw(); keep.push_back(l1);
            TLatex lt; lt.SetNDC(); lt.SetTextSize(0.05);
            lt.DrawLatex(0.20, 0.91, j == 0 ? Form("%.4g < m_{#mu#mu} < %.4g GeV (all)", em.front(), em.back())
                                            : Form("%.4g < m_{#mu#mu} < %.4g GeV", em[j - 1], em[j]));
        }
        pleg->cd();
        auto* lg = new TLegend(0.01, 0.02, 0.99, 0.98); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetNColumns(2);
        lg->SetTextSize(0.20); keep.push_back(lg);
        lg->AddEntry((TObject*)nullptr, "Pythia8+HIJING, Pb+Pb 2024 conditions", "");
        lg->AddEntry((TObject*)nullptr, mode_txt.c_str(), "");
        lg->AddEntry(lgr[0], "#varepsilon(p_{T}, #eta^{pair}, m_{#mu#mu}), current N_{trk} classes", "pe");
        lg->AddEntry(lgr[1], "#varepsilon(p_{T}, #eta^{pair}), current N_{trk} classes", "pe");
        lg->AddEntry(lgr[2], "#varepsilon(p_{T}, #eta^{pair}, m_{#mu#mu}), merged class", "pe");
        lg->AddEntry(lgr[3], "#varepsilon(p_{T}, #eta^{pair}), merged class", "pe");
        lg->Draw();
        cv.SaveAs((pdir + mode + "/closure_summary_" + wp + "WP.png").c_str());
        for (auto* o : keep) delete o;
        delete pleg; delete pmain;
    }
    txt.close();
    if (!txt) throw std::runtime_error("write failed: " + txt_path);
    std::cout << "[done] " << pdir << "\n";
}
