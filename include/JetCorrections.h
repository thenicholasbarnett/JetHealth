#ifndef JETCORRECTIONS_H
#define JETCORRECTIONS_H

#include "TString.h"
#include "Rtypes.h"

#include <array>
#include <memory>

// jet pT after each correction step, in order. Forest is the forest's own
// jtpt, not a step of the chain
enum JecLevel {
  kLvRaw = 0,
  kLvForest,
  kLvL1,
  kLvL2Rel,
  kLvL2Res,   // data
  kLvSmeared, // MC
  kNLevels
};
using LevelPts = std::array<Float_t, kNLevels>;

// pT of a level that isn't there
constexpr Float_t kNoLevel = -1.0;

// correction text files, empty = no such step
struct JecFiles {
  TString l1, l2rel, l2res, jerRes, jerSF;
};

// "akCs4PFJetAnalyzer/t" -> "akCs4PF"
TString CollectionName(const TString &jetTree);
// "akCs4PF" -> 4
Int_t ConeSize(const TString &collection);

// files under data/jec/ for a dataset, whichever exist.
// system: pp, OO or PbPb
JecFiles DefaultJecFiles(const TString &system, Int_t year, Int_t cone);

// raw pT -> L1 -> L2Relative -> L2Residual (data) / JER smearing (MC)
class JetCorrections {
public:
  JetCorrections(const JecFiles &files, bool isMC, bool hasForestPt);
  ~JetCorrections();

  bool Has(JecLevel l) const { return has_[l]; }
  bool NeedsArea() const { return has_[kLvL1]; }
  bool NeedsRho() const { return has_[kLvL1] || has_[kLvSmeared]; }
  // "L1 + L2Rel", "n/a" if the level isn't there
  TString Title(JecLevel l) const;

  // refpt < 0 = no gen match
  LevelPts Levels(Float_t rawpt, Float_t jtpt, Float_t eta, Float_t phi,
                  Float_t area, Float_t rho, Float_t refpt, ULong64_t evt);
  // the chain without smearing, for any jet (calo)
  Float_t Correct(Float_t rawpt, Float_t eta, Float_t phi, Float_t area,
                  Float_t rho);
  // last step of the chain. Past the L2Residual file's eta range it's the
  // step before; no L1 / L2Relative value gives kNoLevel
  Float_t Final(const LevelPts &pts) const;
  // the level Final() is, for titles
  JecLevel FinalLevel() const;

private:
  struct Impl;
  std::unique_ptr<Impl> impl_;
  std::array<bool, kNLevels> has_;
};

#endif
