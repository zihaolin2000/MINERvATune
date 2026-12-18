#ifndef MINERVA_BDT_PAPER_CUTS_H
#define MINERVA_BDT_PAPER_CUTS_H

#include <iomanip>
#include "event/CVUniverse.h"
#include "event/MichelEvent.h"
#include "cuts/NumuTKICuts.h"
#include "cuts/NumuTKISignal.h"

class BdtPaperCuts
{
public:
  BdtPaperCuts()
  {
    reco_.emplace_back(new reco::PassInteractionVertexCut<CVUniverse, MichelEvent>());
    reco_.emplace_back(new reco::PassDeadTimeCut<CVUniverse, MichelEvent>());
    reco_.emplace_back(new reco::PassNuHelicityCut<CVUniverse, MichelEvent>());
    reco_.emplace_back(new PlotUtils::Minimum<CVUniverse, double, &CVUniverse::GetMultiplicity, MichelEvent>(
        2., "At least two tracks"));
    reco_.emplace_back(new reco::PassImproveMichelCut<CVUniverse, MichelEvent>());
    reco_.emplace_back(new reco::PassExtraTracksProtonsCut<CVUniverse, MichelEvent>());
    reco_.emplace_back(new reco::PassNBlobsCut<CVUniverse, MichelEvent>());
    reco_.emplace_back(new reco::PassTrackAngleCut<CVUniverse, MichelEvent>());
    reco_.emplace_back(new reco::PassProtonContainmentCut<CVUniverse, MichelEvent>(1100.));
    reco_.emplace_back(new reco::PassHybridProtonNodeCut<CVUniverse, MichelEvent>(10.));
    truth_.emplace_back(new truth::IsNeutrino<CVUniverse>());
    truth_.emplace_back(new truth::IsCC<CVUniverse>());
    truth_.emplace_back(new truth::HasNoMeson<CVUniverse>());
  }

  std::string first_truth_failure(const CVUniverse& universe)
  {
    for (const auto& cut : truth_)
      if (!cut->passes(universe)) return cut->getName();
    return "";
  }

  std::string first_reco_failure(const CVUniverse& universe)
  {
    MichelEvent event{};
    for (const auto& cut : reco_)
    {
      if (cut.get() == reco_.back().get())
      {
        // The paper cut reads the first five values for any nonempty short list.
        const auto count = universe.GetNProtonNodesNormE();
        if (count > 0 && universe.GetProtonNodesNormE().size() < (count > 5 ? 6u : 5u))
          return "Invalid proton node vector";
      }
      if (!cut->passesCut(universe, event)) return cut->getName();
    }
    return "";
  }

private:
  PlotUtils::cuts_t<CVUniverse, MichelEvent> reco_;
  PlotUtils::constraints_t<CVUniverse> truth_;
};

#endif
