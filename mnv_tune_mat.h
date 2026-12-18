#ifndef MINERVA_TUNE_MAT_H
#define MINERVA_TUNE_MAT_H

#include "event/CVUniverse.h"
#include "event/MichelEvent.h"
#include "PlotUtils/FluxAndCVReweighter.h"
#include "PlotUtils/weight_fsi.h"
#include "PlotUtils/MINOSEfficiencyReweighter.h"
#include "PlotUtils/RPAReweighter.h"

#include <stdexcept>
#include <string>
#include <tuple>

class MinervaTuneSource
{
public:
  MinervaTuneSource(const std::string& path, const std::string& tree,
                    const std::string& playlist, int analysisPDG, bool useDeuteriumFit)
      : chain_(tree.c_str()), universe_(&chain_), isTruth_(tree == "Truth")
  {
    if(path.find_first_of("*?[]") != std::string::npos ||
       chain_.AddFiles(path.c_str()) != 1 || chain_.GetEntries() <= 0)
      throw std::runtime_error("Expected one local master tuple with a nonempty requested tree");

    const auto settings = std::make_tuple(playlist, analysisPDG, useDeuteriumFit);
    static const auto configured = [&] {
      CVUniverse::SetNuEConstraint(true);
      CVUniverse::SetPlaylist(playlist);
      CVUniverse::SetAnalysisNuPDG(analysisPDG);
      CVUniverse::SetNFluxUniverses(100);
      CVUniverse::SetZExpansionFaReweight(true);
      CVUniverse::RPAMaterials(true);
      CVUniverse::SetNonResPiReweight(true);
      CVUniverse::SetDeuteriumGeniePiTune(useDeuteriumFit);
      return settings;
    }();
    if(settings != configured)
      throw std::runtime_error("Use a fresh process to change MAT playlist, analysis PDG, or pion fit");
    fsi_.UseTrackingThreshold();
  }

  Long64_t entries() const { return chain_.GetEntries(); }
  void set_entry(Long64_t entry)
  {
    CVUniverse::SetTruth(isTruth_);
    universe_.SetEntry(entry);
  }
  const CVUniverse& universe() const { return universe_; }
  double flux() const { return flux_.GetWeight(universe_, event_); }
  double rpa() const { return rpa_.GetWeight(universe_, event_); }
  double elastic_fsi()
  {
    const auto& u = universe_;
    fsi_.calcWeights(
        u.GetInt("mc_incoming"), u.GetInt("mc_primaryLepton"), u.GetInt("mc_charm"),
        u.GetInt("mc_intType"), u.GetInt("mc_targetA"), u.GetInt("mc_targetZ"),
        u.GetInt("mc_resID"), u.GetInt("mc_er_nPart"), u.GetVecInt("mc_er_ID"),
        u.GetVecInt("mc_er_status"), u.GetVecInt("mc_er_FD"), u.GetVecInt("mc_er_LD"),
        u.GetVecInt("mc_er_mother"), u.GetVecDouble("mc_er_Px"),
        u.GetVecDouble("mc_er_Py"), u.GetVecDouble("mc_er_Pz"),
        u.GetVecDouble("mc_er_E"), u.GetEntry());
    return fsi_.GetElasticWeight(1);
  }
  double minos() const { return minos_.GetWeight(universe_, event_); }

private:
  PlotUtils::ChainWrapper chain_;
  CVUniverse universe_;
  const bool isTruth_;
  MichelEvent event_{};
  PlotUtils::FluxAndCVReweighter<CVUniverse, MichelEvent> flux_;
  PlotUtils::RPAReweighter<CVUniverse, MichelEvent> rpa_;
  PlotUtils::weight_fsi fsi_;
  PlotUtils::MINOSEfficiencyReweighter<CVUniverse, MichelEvent> minos_;
};

#endif
