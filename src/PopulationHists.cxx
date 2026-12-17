#include "PopulationHists.h"

#include "TMath.h"

#include "JetSmearer.h"

#include <algorithm>

namespace {

// gen, calo and PF jets are matched one to one within this x R
constexpr Double_t kMatchDRFraction = 0.5;

// 0 / 1
Axis FlagAxis(const TString &name, const TString &title) {
  return {name, title, {0, 1, 2}};
}

// pT edges + the event veto's 15 GeV, 0 (no vetoing jet) is underflow
Axis VetoPtAxis(const Axis &pt, Int_t m) {
  Axis a = {Form("vetopt_%s", VetoMapTypes[m]),
            Form("p_{T}^{veto} %s (GeV)", VetoMapTypes[m]), pt.edges};
  const Double_t cut = JetSelector::kEventVetoMinPt;
  if (std::find(a.edges.begin(), a.edges.end(), cut) == a.edges.end()) {
    a.edges.insert(std::upper_bound(a.edges.begin(), a.edges.end(), cut), cut);
  }
  return a;
}

Axis OutsideAxis(Int_t m) {
  return FlagAxis(Form("outside_%s", VetoMapTypes[m]),
                  Form("outside %s", VetoMapTypes[m]));
}

std::vector<Int_t> MatchJets(const JetList &a, const JetList &b, Double_t R) {
  return JetSmearing::Match(a.n(), a.eta.data(), a.phi.data(), b.n(),
                            b.eta.data(), b.phi.data(), R,
                            JetSmearing::Mode::OneToOne, kMatchDRFraction);
}

} // namespace

VetoMaps::VetoMaps(JetSelector::System sys, const std::string &idFile,
                   const std::string &mapFile) {
  for (const char *type : VetoMapTypes) {
    js.emplace_back(sys, idFile, mapFile);
    js.back().SetVetoMap(type);
  }
}

void JetList::Clear() {
  pt.clear();
  eta.clear();
  phi.clear();
}

Int_t JetList::Leading(Int_t skip) const {
  Int_t lead = -1;
  for (Int_t j = 0; j < n(); j++) {
    if (j != skip && (lead < 0 || pt[j] > pt[lead])) {
      lead = j;
    }
  }
  return lead;
}

void PopulationEvent::Clear() {
  for (JetList *l : {&pf, &calo, &gen}) {
    l->Clear();
  }
  levels.clear();
  refpt.clear();
  id.clear();
  drop.clear();
  emf.clear();
}

bool LeadingJetCuts::Any() const {
  return leadPtMin > 0 || subleadPtMin > 0 || leadAbsEtaMax >= 0 ||
         subleadAbsEtaMax >= 0;
}

bool LeadingJetCuts::Pass(const JetList &jets) const {
  auto ok = [&](Int_t j, Double_t ptMin, Double_t absEtaMax) {
    if (ptMin <= 0 && absEtaMax < 0) {
      return true;
    }
    return j >= 0 && jets.pt[j] > ptMin &&
           (absEtaMax < 0 || TMath::Abs(jets.eta[j]) < absEtaMax);
  };
  const Int_t lead = jets.Leading();
  const Int_t sublead = lead < 0 ? -1 : jets.Leading(lead);
  return ok(lead, leadPtMin, leadAbsEtaMax) &&
         ok(sublead, subleadPtMin, subleadAbsEtaMax);
}

bool IsSpike(Double_t lead, Double_t leadRef, Double_t gen1, Double_t pthat,
             Double_t f, bool unmatched) {
  if (f <= 0) {
    return false;
  }
  if (!(gen1 < f * pthat || lead < f * gen1)) {
    return true;
  }
  return unmatched && leadRef < 0 && lead > f * pthat;
}

PopulationHists::PopulationHists(const BinningStruct &bins,
                                 const JetCorrections &jec, bool isMC,
                                 bool population, Double_t coneR)
    : isMC_(isMC), coneR_(coneR) {
  // the plots read it for their legends
  const TString best = "jet ID + jetvetomap_all + p_{T}^{veto} = 15 GeV";
  std::vector<TString> titles;
  std::vector<const char *> labels;
  for (Int_t l = 0; l < kNLevels; l++) {
    titles.push_back(jec.Title((JecLevel)l));
  }
  for (const TString &t : titles) {
    labels.push_back(t.Data());
  }
  const Axis level = LabelAxis("level", kNLevels);

  stages =
      MakeSparse("hs_stages", best, {level, bins.eta, bins.centClass, bins.pt});
  SetLabels(stages, kStLevel, labels.data(), kNLevels);
  if (isMC) {
    respStages = MakeSparse(
        "hs_response_stages", best,
        {level, bins.absEta, bins.genptLog, bins.centClass, bins.jes});
    SetLabels(respStages, kRSLevel, labels.data(), kNLevels);
  }
  if (!population) {
    return;
  }

  // corrected pT as far as the chain goes
  const TString final = jec.Title(jec.FinalLevel());
  auto book = [&](const TString &name, const TString &ptTitle) {
    Axis pt = bins.pt;
    pt.title = ptTitle;
    std::vector<Axis> a = {bins.eta, bins.phiPi, pt,
                           FlagAxis("id", "passes jet ID")};
    for (Int_t m = 0; m < kNMaps; m++) {
      a.push_back(OutsideAxis(m));
    }
    for (Int_t m = 0; m < kNMaps; m++) {
      a.push_back(VetoPtAxis(bins.pt, m));
    }
    a.push_back(FlagAxis("lead", "leading jet"));
    a.push_back(FlagAxis("matchPF", "matched PF jet"));
    a.push_back(FlagAxis("matchGen", "matched gen jet"));
    a.push_back(bins.centClass);
    return MakeSparse(name, final, a);
  };
  popPF = book("hs_population_PF", "corrected p_{T} (GeV)");
  popCalo = book("hs_population_Calo", "corrected calo p_{T} (GeV)");
  if (isMC) {
    popGen = book("hs_population_Gen", "gen p_{T} (GeV)");
    std::vector<Axis> a = {bins.absEta, bins.genptLog, bins.jes,
                           FlagAxis("id", "passes jet ID")};
    for (Int_t m = 0; m < kNMaps; m++) {
      a.push_back(OutsideAxis(m));
    }
    for (Int_t m = 0; m < kNMaps; m++) {
      a.push_back(VetoPtAxis(bins.pt, m));
    }
    a.push_back(bins.centClass);
    respSel = MakeSparse("hs_response_selection", final, a);
  }
}

PopulationHists::~PopulationHists() {
  delete stages;
  delete respStages;
  delete popPF;
  delete popCalo;
  delete popGen;
  delete respSel;
}

void PopulationHists::Fill(const PopulationEvent &e, const VetoMaps &maps) {
  const JetList &pf = e.pf;
  const Int_t n = pf.n();

  std::vector<std::array<bool, kNMaps>> outside(n);
  std::array<Double_t, kNMaps> vetoPt;
  vetoPt.fill(0.0);
  for (Int_t j = 0; j < n; j++) {
    const bool vetoes = e.id[j] && e.emf[j] < JetSelector::kEventVetoMaxEMF;
    for (Int_t m = 0; m < kNMaps; m++) {
      outside[j][m] = maps.Outside(m, pf.eta[j], pf.phi[j]);
      if (vetoes && !outside[j][m] && pf.pt[j] > vetoPt[m]) {
        vetoPt[m] = pf.pt[j];
      }
    }
  }
  const bool eventPass = vetoPt[kBestMap] <= JetSelector::kEventVetoMinPt;
  const Double_t cent = e.hiBin;

  const Int_t lead = pf.Leading();
  std::vector<Int_t> genMatch(n, -1);
  if (popPF && isMC_) {
    genMatch = MatchJets(pf, e.gen, coneR_);
  }

  for (Int_t j = 0; j < n; j++) {
    if (pf.pt[j] < 0 || e.drop[j]) {
      continue;
    }
    const Double_t eta = pf.eta[j];
    const bool id = e.id[j];
    if (popPF) {
      const Double_t x[kNPop] = {eta,
                                 pf.phi[j],
                                 pf.pt[j],
                                 (Double_t)id,
                                 (Double_t)outside[j][0],
                                 (Double_t)outside[j][1],
                                 vetoPt[0],
                                 vetoPt[1],
                                 (Double_t)(j == lead),
                                 1.0,
                                 (Double_t)(genMatch[j] >= 0),
                                 cent};
      popPF->Fill(x, e.w);
    }
    const Double_t ref = isMC_ ? e.refpt[j] : -1;
    if (respSel && ref > 0) {
      const Double_t x[kNSel] = {TMath::Abs(eta),
                                 ref,
                                 pf.pt[j] / ref,
                                 (Double_t)id,
                                 (Double_t)outside[j][0],
                                 (Double_t)outside[j][1],
                                 vetoPt[0],
                                 vetoPt[1],
                                 cent};
      respSel->Fill(x, e.w);
    }

    if (!id || !outside[j][kBestMap] || !eventPass) {
      continue;
    }
    for (Int_t l = 0; l < kNLevels; l++) {
      const Double_t pt = e.levels[j][l];
      if (pt < 0) {
        continue;
      }
      const Double_t x[kNSt] = {(Double_t)l, eta, cent, pt};
      stages->Fill(x, e.w);
      if (respStages && ref > 0) {
        const Double_t xr[kNRS] = {(Double_t)l, TMath::Abs(eta), ref, cent,
                                   pt / ref};
        respStages->Fill(xr, e.w);
      }
    }
  }

  if (popCalo) {
    FillMatched(popCalo, e, e.calo, maps, vetoPt, false);
  }
  if (popGen) {
    FillMatched(popGen, e, e.gen, maps, vetoPt, true);
  }
}

// gen or calo jets: own position and pT, jet ID of the matched PF jet (fails
// if unmatched)
void PopulationHists::FillMatched(THnSparseD *h, const PopulationEvent &e,
                                  const JetList &jets, const VetoMaps &maps,
                                  const std::array<Double_t, kNMaps> &vetoPt,
                                  bool isGen) {
  const Int_t n = jets.n();
  const std::vector<Int_t> match = MatchJets(jets, e.pf, coneR_);
  std::vector<Int_t> genMatch(n, isGen ? 0 : -1);
  if (!isGen && isMC_) {
    genMatch = MatchJets(jets, e.gen, coneR_);
  }
  const Int_t lead = jets.Leading();
  for (Int_t j = 0; j < n; j++) {
    if (jets.pt[j] < 0) {
      continue;
    }
    const Double_t x[kNPop] = {
        jets.eta[j],
        jets.phi[j],
        jets.pt[j],
        (Double_t)(match[j] >= 0 && e.id[match[j]]),
        (Double_t)maps.Outside(0, jets.eta[j], jets.phi[j]),
        (Double_t)maps.Outside(1, jets.eta[j], jets.phi[j]),
        vetoPt[0],
        vetoPt[1],
        (Double_t)(j == lead),
        (Double_t)(match[j] >= 0),
        (Double_t)(genMatch[j] >= 0),
        (Double_t)e.hiBin};
    h->Fill(x, e.w);
  }
}

void PopulationHists::Write(TDirectory *dir) const {
  TDirectory::TContext ctx(dir);
  for (THnSparseD *h :
       {stages, respStages, popPF, popCalo, popGen, respSel}) {
    if (h) {
      h->Write();
    }
  }
}
