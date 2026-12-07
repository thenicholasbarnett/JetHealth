#ifndef JETHEALTHHISTS_H
#define JETHEALTHHISTS_H

#include "TDirectory.h"
#include "TH1D.h"
#include "TH2D.h"
#include "THnSparse.h"
#include "TString.h"
#include "Rtypes.h"

#include "Binning.h"

#include <array>
#include <vector>

enum PFType { kCH = 0, kNH = 1, kCE = 2, kNE = 3, kMU = 4, kNPFTypes = 5 };
constexpr std::array<const char *, kNPFTypes> PFFracNames = {
    "CHF", "NHF", "CEF", "NEF", "MUF"};

// |pdgId| -> flavor axis bin center, 0 = unmatched/unknown
enum FlavorBin {
  kFlavNone = 0,
  kFlavD,
  kFlavU,
  kFlavS,
  kFlavC,
  kFlavB,
  kFlavG,
  kNFlav
};
constexpr std::array<const char *, kNFlav> FlavorNames = {"none", "d", "u", "s",
                                                          "c",    "b", "g"};
Int_t FlavorToBin(Int_t pdgId);

struct JetHealthHists {
  // {rawpt, eta, phi, hiBin}
  enum KinAxis { kKinPt = 0, kKinEta, kKinPhi, kKinHiBin, kNKin };
  // {rawpt, eta, hiBin, PF type, value}, one entry per type per jet
  enum PFAxis { kPFPt = 0, kPFEta, kPFHiBin, kPFType, kPFValue, kNPF };
  // {rawpt, refpt, eta, hiBin, rawpt/refpt, flavor}
  enum RespAxis {
    kRespPt = 0,
    kRespGenPt,
    kRespEta,
    kRespHiBin,
    kRespR,
    kRespFlavor,
    kNResp
  };

  // event hists
  TH1D *vz_all = nullptr;
  TH1D *vz = nullptr;
  TH1D *filters = nullptr;
  TH1D *jets = nullptr;
  // centrality bin used, the forest's own, used - forest
  TH1D *hiBin = nullptr;
  TH1D *hiBinForest = nullptr;
  TH1D *hiBinDiff = nullptr;
  TH1D *hiHF = nullptr;
  TH1D *nref = nullptr;
  TH1D *pthat = nullptr;
  // MC: pthat vs leading raw pT / pthat, before the spike cut
  TH2D *leadOverPthat = nullptr;

  THnSparseD *kin = nullptr;
  THnSparseD *pfFrac = nullptr;
  // MC only
  THnSparseD *response = nullptr;

  // isIon false (pp): no centrality hists (hiBin, hiHF)
  JetHealthHists(const BinningStruct &bins,
                 const std::vector<TString> &filterNames, bool isMC,
                 bool isIon = true);
  // hfilters bin of the spike cut (MC)
  Int_t spikeBin = -1;
  ~JetHealthHists();

  void FillKin(Double_t pt, Double_t eta, Double_t phi, Int_t hiBinVal,
               Double_t w);
  void FillPF(Double_t pt, Double_t eta, Int_t hiBinVal,
              const std::array<Float_t, kNPFTypes> &frac, Double_t w);
  void FillResponse(Double_t pt, Double_t genPt, Double_t eta, Int_t hiBinVal,
                    Int_t pdgId, Double_t w);

  void Write(TDirectory *dir) const;
};

#endif
