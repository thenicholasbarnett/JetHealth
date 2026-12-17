#include "JetCorrections.h"

#include "TRegexp.h"
#include "TSystem.h"

// not inline, include it here only
#include "JetCorrector.h"
#include "JetSmearer.h"

#include <cstdint>
#include <stdexcept>

TString CollectionName(const TString &jetTree) {
  const Ssiz_t i = jetTree.Index("JetAnalyzer");
  if (i == kNPOS) {
    throw std::invalid_argument(Form(
        "ERROR: expected <collection>JetAnalyzer/t, got %s", jetTree.Data()));
  }
  return jetTree(0, i);
}

Int_t ConeSize(const TString &collection) {
  const TString digits = collection(TRegexp("[0-9]+"));
  return digits.IsNull() ? 4 : digits.Atoi();
}

JecFiles DefaultJecFiles(const TString &system, Int_t year, Int_t cone) {
  // first of names that exists, %d = cone
  auto pick = [&](std::initializer_list<const char *> names) {
    for (const char *n : names) {
      const TString f =
          Form("%s/data/jec/%s", ANALYSIS_DIR, TString::Format(n, cone).Data());
      if (!gSystem->AccessPathName(f)) {
        return f;
      }
    }
    return TString("");
  };
  JecFiles f;
  if (system == "pp" && year == 2024) {
    f.l1 = pick({"2024ppRef/Prompt24HIpp_V1_MC_L1FastJet_AK%dPF.txt"});
    f.l2rel = pick({"2024ppRef/Prompt24HIpp_V2_MC_L2Relative_AK%dPF.txt"});
    // ak4: the preliminary files L2Res runPopulation used
    f.l2res =
        pick({"2024ppRef/L2Residual_jme_fineeta4_v110_ak%dPF_eta_norm.txt",
              "2024ppRef/Prompt24HIpp_V1_DATA_L2Residual_AK%dPF.txt"});
    f.jerRes = pick({"2024ppRef/ptres_v110_ak%dPF_eta_ptresolution.txt"});
    f.jerSF = pick({"2024ppRef/2024ppref_V4_sf_dijetjerc_fineeta4_v110_ak%dPF_"
                    "eta_jer_norm.txt"});
  } else if (system == "pp" && year == 2023) {
    f.l2rel = pick({"2023ppRef/L2Relative_AK%dPF_ppReco_v1.txt",
                    "2023ppRef/L2Relative_AK%dPF_ppReco_v0.txt"});
    f.l2res = pick({"2023ppRef/L2Residuals_2023ppRef_ppReco_v0.txt"});
  } else if (system == "PbPb" && year == 2023) {
    f.l2rel = pick({"2023PbPb/Prompt23HIPbPb_V1_MC_L2Relative_AK%dPF.txt"});
    f.l2res = pick({"2023PbPb/Prompt23HIPbPb_V1_DATA_L2Residual_AK%dPF.txt"});
  } else if (system == "OO" && year == 2025) {
    f.l2rel = pick({"2025OO/Prompt25HIOO_V1_MC_L2Relative_AK%dPF.txt"});
    f.l2res =
        pick({"2025OO/2026_05_25_OO_cent_80_90_run3_AK%d_ptFitnokFSR.txt"});
  }
  return f;
}

struct JetCorrections::Impl {
  // one corrector per step, each on the pT of the step before
  std::array<std::unique_ptr<JetCorrector>, kNLevels> steps;
  std::unique_ptr<JetSmearerJME::JetResolution> jerRes;
  std::unique_ptr<JetSmearerJME::JetResolutionScaleFactor> jerSF;

  Double_t Step(JecLevel l, Double_t pt, Float_t eta, Float_t phi, Float_t area,
                Float_t rho) {
    JetCorrector &jc = *steps[l];
    jc.SetJetPT(pt);
    jc.SetJetEta(eta);
    jc.SetJetPhi(phi);
    jc.SetJetArea(area);
    jc.SetRho(rho);
    return jc.GetCorrectedPT();
  }
};

JetCorrections::JetCorrections(const JecFiles &files, bool isMC,
                               bool hasForestPt)
    : impl_(std::make_unique<Impl>()) {
  // the text file readers don't complain about a missing file
  for (const TString &f :
       {files.l1, files.l2rel, files.l2res, files.jerRes, files.jerSF}) {
    if (!f.IsNull() && gSystem->AccessPathName(f)) {
      throw std::runtime_error(Form("ERROR: no correction file %s", f.Data()));
    }
  }
  if (files.jerRes.IsNull() != files.jerSF.IsNull()) {
    throw std::runtime_error(
        "ERROR: JER smearing needs a resolution and a scale factor file");
  }
  has_.fill(false);
  has_[kLvRaw] = true;
  has_[kLvForest] = hasForestPt;
  auto add = [&](JecLevel l, const TString &f) {
    if (!f.IsNull()) {
      impl_->steps[l] = std::make_unique<JetCorrector>(f.Data());
      has_[l] = true;
    }
  };
  add(kLvL1, files.l1);
  add(kLvL2Rel, files.l2rel);
  if (!isMC) {
    add(kLvL2Res, files.l2res);
  } else if (!files.jerRes.IsNull()) {
    impl_->jerRes =
        std::make_unique<JetSmearerJME::JetResolution>(files.jerRes.Data());
    impl_->jerSF = std::make_unique<JetSmearerJME::JetResolutionScaleFactor>(
        files.jerSF.Data());
    has_[kLvSmeared] = true;
  }
}

JetCorrections::~JetCorrections() = default;

TString JetCorrections::Title(JecLevel l) const {
  if (!has_[l]) {
    return "n/a";
  }
  if (l == kLvRaw) {
    return "raw";
  }
  if (l == kLvForest) {
    return "forest jtpt";
  }
  const char *names[kNLevels] = {"", "", "L1", "L2Rel", "L2Res", "smeared"};
  TString t;
  for (Int_t k = kLvL1; k <= l; k++) {
    if (has_[k]) {
      t += (t.IsNull() ? "" : " + ");
      t += names[k];
    }
  }
  return t;
}

LevelPts JetCorrections::Levels(Float_t rawpt, Float_t jtpt, Float_t eta,
                                Float_t phi, Float_t area, Float_t rho,
                                Float_t refpt, ULong64_t evt) {
  LevelPts out;
  out.fill(kNoLevel);
  out[kLvRaw] = rawpt;
  if (has_[kLvForest]) {
    out[kLvForest] = jtpt;
  }
  Double_t pt = rawpt;
  for (JecLevel l : {kLvL1, kLvL2Rel, kLvL2Res}) {
    if (!has_[l]) {
      continue;
    }
    pt = impl_->Step(l, pt, eta, phi, area, rho);
    if (pt < 0) {
      return out;
    }
    out[l] = (Float_t)pt;
  }
  if (has_[kLvSmeared]) {
    const Float_t corr = (Float_t)pt;
    const JetSmearing::Result sm = JetSmearing::ComputeSmearFactor(
        corr, eta, rho, refpt, (std::int64_t)evt, *impl_->jerRes,
        *impl_->jerSF);
    out[kLvSmeared] = (Float_t)JetSmearing::SmearedPt(corr, sm.smearFactor);
  }
  return out;
}

Float_t JetCorrections::Correct(Float_t rawpt, Float_t eta, Float_t phi,
                                Float_t area, Float_t rho) {
  Double_t pt = rawpt;
  for (JecLevel l : {kLvL1, kLvL2Rel, kLvL2Res}) {
    if (!has_[l]) {
      continue;
    }
    const Double_t next = impl_->Step(l, pt, eta, phi, area, rho);
    if (next < 0) {
      return l == kLvL2Res ? (Float_t)pt : kNoLevel;
    }
    pt = next;
  }
  return (Float_t)pt;
}

JecLevel JetCorrections::FinalLevel() const {
  for (JecLevel l : {kLvSmeared, kLvL2Res, kLvL2Rel, kLvL1}) {
    if (has_[l]) {
      return l;
    }
  }
  return kLvRaw;
}

Float_t JetCorrections::Final(const LevelPts &pts) const {
  const JecLevel l = FinalLevel();
  if (l != kLvL2Res || pts[l] >= 0) {
    return pts[l];
  }
  return has_[kLvL2Rel] ? pts[kLvL2Rel]
         : has_[kLvL1]  ? pts[kLvL1]
                        : pts[kLvRaw];
}
