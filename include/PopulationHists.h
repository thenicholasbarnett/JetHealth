#ifndef POPULATIONHISTS_H
#define POPULATIONHISTS_H

#include "TDirectory.h"
#include "THnSparse.h"
#include "TString.h"
#include "Rtypes.h"

#include "Binning.h"
#include "JetCorrections.h"
#include "JetSelector.h"

#include <array>
#include <string>
#include <vector>

// corrected pT sparses, from HIN-L2Residuals-JER runPopulation

// the two Run 3 veto map types, in axis order
constexpr Int_t kNMaps = 2;
constexpr std::array<const char *, kNMaps> VetoMapTypes = {"jetvetomap",
                                                           "jetvetomap_all"};
// the one the best-guess selection uses
constexpr Int_t kBestMap = 1;

struct VetoMaps {
  std::vector<JetSelector> js;

  VetoMaps(JetSelector::System sys, const std::string &idFile,
           const std::string &mapFile);
  bool Outside(Int_t m, Double_t eta, Double_t phi) const {
    return !js[m].InVetoRegion(eta, phi);
  }
};

// jets of one collection (PF, calo, gen)
struct JetList {
  std::vector<Float_t> pt, eta, phi;

  Int_t n() const { return (Int_t)pt.size(); }
  void Clear();
  // index of the highest pT, -1 if empty; skip leaves one jet out
  Int_t Leading(Int_t skip = -1) const;
};

struct PopulationEvent {
  Double_t w = 1.0;
  Int_t hiBin = 0;
  // PF jets, pt = last correction step
  JetList pf;
  std::vector<LevelPts> levels;
  std::vector<Float_t> refpt; // < 0 = unmatched, MC
  // jet ID, CEF + NEF, dropped by the MC jet cuts
  std::vector<char> id, drop;
  std::vector<Float_t> emf;
  // gen: MC. calo, gen: only filled for the population sparses
  JetList calo, gen;

  void Clear();
};

// two leading corrected jets, no jet ID. 0 / -1 = no cut
struct LeadingJetCuts {
  Double_t leadPtMin = 0, subleadPtMin = 0;
  Double_t leadAbsEtaMax = -1, subleadAbsEtaMax = -1;

  bool Any() const;
  bool Pass(const JetList &jets) const;
};

// MC pthat spikes: DiJetJERC's cut (leading gen jet >= f pthat and leading
// jet >= f leading gen jet), unmatched also drops an unmatched leading jet
// > f pthat
bool IsSpike(Double_t lead, Double_t leadRef, Double_t gen1, Double_t pthat,
             Double_t f, bool unmatched);

struct PopulationHists {
  // {level, |eta|, pT^gen, hiBin, pT / pT^gen}
  enum RespStagesAxis {
    kRSLevel = 0,
    kRSAbsEta,
    kRSGenPt,
    kRSHiBin,
    kRSResp,
    kNRS
  };
  // {level, eta, hiBin, pT}
  enum StagesAxis { kStLevel = 0, kStEta, kStHiBin, kStPt, kNSt };
  // p_T^veto of a map: highest corrected pT among the jets that would veto
  // the event (jet ID, EMF < 0.9, inside the map), 0 = none. The event
  // passes a threshold T if p_T^veto <= T (JME: 15 GeV)
  enum PopAxis {
    kPopEta = 0,
    kPopPhi,
    kPopPt,
    kPopID,
    kPopOutside, // one per map
    kPopVetoPt = kPopOutside + kNMaps,
    kPopLead = kPopVetoPt + kNMaps,
    kPopMatchPF,
    kPopMatchGen,
    kPopHiBin,
    kNPop
  };
  enum RespSelAxis {
    kSelAbsEta = 0,
    kSelGenPt,
    kSelResp,
    kSelID,
    kSelOutside,
    kSelVetoPt = kSelOutside + kNMaps,
    kSelHiBin = kSelVetoPt + kNMaps,
    kNSel
  };

  // best-guess selection only
  THnSparseD *stages = nullptr;
  THnSparseD *respStages = nullptr; // MC
  // every jet, selection on the axes; only with population
  THnSparseD *popPF = nullptr;
  THnSparseD *popCalo = nullptr;
  THnSparseD *popGen = nullptr;  // MC
  THnSparseD *respSel = nullptr; // MC

  PopulationHists(const BinningStruct &bins, const JetCorrections &jec,
                  bool isMC, bool population, Double_t coneR);
  ~PopulationHists();

  void Fill(const PopulationEvent &e, const VetoMaps &maps);
  void Write(TDirectory *dir) const;

private:
  bool isMC_;
  Double_t coneR_;

  void FillMatched(THnSparseD *h, const PopulationEvent &e,
                   const JetList &jets, const VetoMaps &maps,
                   const std::array<Double_t, kNMaps> &vetoPt, bool isGen);
};

#endif
