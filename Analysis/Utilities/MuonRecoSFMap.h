#ifndef MUON_RECO_SF_MAP_H
#define MUON_RECO_SF_MAP_H

#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include <TFile.h>
#include <TH2.h>

// =================================================================================================
// MuonRecoSFMap -- OFFLINE per-muon reco scale factor SF = eps_data / eps_MC, read directly from the
// MCP maps of CP::MuonEfficiencyScaleFactors (docs/tracking/pair_eta_w_shape_reco_eff_closure.md F11/F15).
//
// Why offline: the skim runs no PileupReweightingTool, so MC has no RandomRunNumber and the tool returns
// its FIRST period (2022) -> the stored eff_sf_<wp> are SF_2022. SF_2024 is the working assumption
// (user 2026-10-27; REVISIT with MCP -- roadmap Q2.7: the pp24 reference runs 488210-488589 lie in no
// period of any release, the 2024 period ends at run 486894).
//
// Same lookup as the tool (verified: all 4.87M Tight / 5.30M Medium (WP-passing, reco-matched, whole tree) stored eff_sf with pT >= 5 GeV reproduced from the stored m.pt/eta/phi
// with the 2022 maps, J/psi below 10 GeV, Z from 10 GeV):
//   5 <= pT < 10 GeV : Reco_<WP>_JPsi.root SF_<period>, x = pT, y = signed eta
//   pT >= 10 GeV     : Reco_<WP>_Z.root    SF_<period>, x = phi, y = signed eta
//   pT < 5 GeV       : outside the maps (tool returns no SF) -> the [5,6) GeV J/psi SF at the muon's eta
//                      (= the nearest-valid substitution D5 of fill_pp24_fullsim_pair_reco_sf_cells.C).
// No charge dependence. Throws outside the maps' eta / phi range.
// =================================================================================================
class MuonRecoSFMap {
public:
    static constexpr const char* kRelease = "251211_Preliminary_r24run3";
    static constexpr double kZMapMinPt = 10.0;   // GeV, J/psi -> Z map switch (tool behaviour, verified)

    MuonRecoSFMap(bool tight_WP, const std::string& period = "2024")
    {
        const std::string dir = std::string("/cvmfs/atlas.cern.ch/repo/sw/database/GroupData/MuonEfficiencyCorrections/")
                              + kRelease + "/Reco_" + (tight_WP ? "Tight" : "Medium");
        jpsi_ = Load(dir + "_JPsi.root", "SF_" + period);
        z_    = Load(dir + "_Z.root",    "SF_" + period);
        const std::vector<double> ej = Edges(*jpsi_->GetYaxis()), ez = Edges(*z_->GetYaxis());
        if (ej != ez) throw std::runtime_error("MuonRecoSFMap: J/psi and Z maps have different eta edges");
        eta_edges_ = ej;
    }

    // The maps' signed-eta bin edges (shared by both maps): the SF is constant in eta inside each bin.
    const std::vector<double>& EtaEdges() const { return eta_edges_; }

    double Eval(double pt, double eta, double phi) const
    {
        if (pt < kZMapMinPt) {
            const TAxis* ax = jpsi_->GetXaxis();
            const double x = pt < ax->GetXmin() ? ax->GetBinCenter(1) : pt;   // pT < 5 -> [5,6) bin
            return Get(*jpsi_, x, eta);
        }
        return Get(*z_, phi, eta);
    }

private:
    std::unique_ptr<TH2> jpsi_, z_;
    std::vector<double> eta_edges_;

    static std::vector<double> Edges(const TAxis& a)
    {
        std::vector<double> e;
        for (int i = 1; i <= a.GetNbins() + 1; ++i) e.push_back(a.GetBinLowEdge(i));
        return e;
    }

    static std::unique_ptr<TH2> Load(const std::string& file, const std::string& name)
    {
        std::unique_ptr<TFile> f(TFile::Open(file.c_str(), "READ"));
        if (!f || f->IsZombie()) throw std::runtime_error("MuonRecoSFMap: cannot open " + file);
        auto* h = dynamic_cast<TH2*>(f->Get(name.c_str()));
        if (!h) throw std::runtime_error("MuonRecoSFMap: no TH2 " + name + " in " + file);
        std::unique_ptr<TH2> c(static_cast<TH2*>(h->Clone()));
        c->SetDirectory(nullptr);
        return c;
    }
    static double Get(const TH2& h, double x, double y)
    {
        const int bx = h.GetXaxis()->FindFixBin(x), by = h.GetYaxis()->FindFixBin(y);
        if (bx < 1 || bx > h.GetNbinsX() || by < 1 || by > h.GetNbinsY())
            throw std::runtime_error(std::string("MuonRecoSFMap: (") + std::to_string(x) + ", " + std::to_string(y)
                                     + ") outside " + h.GetName());
        return h.GetBinContent(bx, by);
    }
};

#endif
