#ifndef JETHEALTH_POPULATION_H
#define JETHEALTH_POPULATION_H

// opening runJetHealth outputs, legend lines and the population sparse's
// axes, shared by the corrected pT plot macros

#include "TFile.h"
#include "TLatex.h"
#include "TObjArray.h"
#include "TObjString.h"
#include "TPad.h"
#include "TString.h"
#include "TSystem.h"
#include "THnSparse.h"

#include "PopulationHists.h"
#include "nsbsw/plotting/Colors.h"
#include "plotting/Regions.h"

#include <stdexcept>
#include <string>
#include <vector>

inline std::string GetFlag(int argc, char *argv[], const std::string &flag,
                           const std::string &fallback = "") {
  for (int i = 1; i < argc - 1; ++i) {
    if (flag == argv[i]) {
      return argv[i + 1];
    }
  }
  return fallback;
}

// one collection of one output
struct PlotInput {
  TFile *f = nullptr;
  TDirectory *dir = nullptr;
  TString path, system, collection, trigger, filters;
  // right of the header, "2024 pp (5.36 TeV)"
  TString header;
  bool isMC = false;

  bool IsPP() const { return system == "pp"; }
  // throws if it isn't there
  THnSparse *Sparse(const TString &name) const {
    THnSparse *h = (THnSparse *)dir->Get(name);
    if (!h) {
      throw std::runtime_error(Form("ERROR: no %s for %s in %s", name.Data(),
                                    collection.Data(), path.Data()));
    }
    return h;
  }
};

// collection "" = the first one
inline PlotInput OpenOutput(const TString &path,
                            const TString &collection = "") {
  PlotInput in;
  in.path = path;
  in.f = TFile::Open(path, "read");
  if (!in.f || in.f->IsZombie()) {
    throw std::runtime_error(Form("ERROR: cannot open %s", path.Data()));
  }
  in.dir = CollectionDir(in.f, collection);
  if (!in.dir) {
    throw std::runtime_error(
        Form("ERROR: no %s jets in %s", collection.Data(), path.Data()));
  }
  in.system = SystemOf(in.dir);
  in.collection = CollectionOf(in.dir);
  in.trigger = InfoText(in.dir, "trigger", "none");
  in.filters = InfoText(in.dir, "filters");
  in.isMC = in.dir->Get("hs_response_stages") || in.dir->Get("hs_response");
  const TString year = InfoText(in.dir, "year");
  in.header = (year.IsNull() ? "" : year + " ") + in.system + " (5.36 TeV)";
  return in;
}

// every jet collection in an output
inline std::vector<TString> CollectionsIn(const TString &path) {
  std::vector<TString> out;
  TFile *f = TFile::Open(path, "read");
  if (!f || f->IsZombie()) {
    throw std::runtime_error(Form("ERROR: cannot open %s", path.Data()));
  }
  for (TObject *k : *f->GetListOfKeys()) {
    TDirectory *d = f->GetDirectory(k->GetName());
    if (d && (d->Get("hs_kin") || d->Get("hs_stages"))) {
      out.push_back(k->GetName());
    }
  }
  f->Close();
  return out;
}

inline std::vector<TString> SplitLines(const TString &s, const char *sep) {
  std::vector<TString> out;
  TObjArray *parts = s.Tokenize(sep);
  for (int i = 0; i < parts->GetEntries(); i++) {
    out.push_back(((TObjString *)parts->At(i))->GetString());
  }
  delete parts;
  return out;
}

// legend lines naming the sample: dataset split at ';', default the MC
// generator or the HLT path; then the centrality class
inline std::vector<TString>
SampleLines(const TString &dataset, const PlotInput &in, const Region &cent) {
  std::vector<TString> lines = SplitLines(dataset, ";");
  if (lines.empty() && in.isMC) {
    lines = MCLines(in.system);
  } else if (lines.empty()) {
    lines = {in.trigger == "none" ? TString("data") : in.trigger};
  }
  if (!in.IsPP()) {
    lines.push_back("Centrality " + cent.title);
  }
  return lines;
}

// the selection in a stages sparse's title, one line per requirement. The
// jet ID goes unsaid
inline std::vector<TString> SelectionLines(const THnSparse *hs) {
  TString s = hs->GetTitle();
  s.ReplaceAll("jet ID + ", "");
  s.ReplaceAll(" + ", ";");
  return SplitLines(s, ";");
}

// a full dataset path ("/PD/era/tier") is too long for a legend column:
// TakePathLine removes it from the sample lines (empty if there is none) and
// DrawPathLine puts it on one line of its own, right-aligned to pad p's frame
// and centered on y (NDC)
inline TString TakePathLine(std::vector<TString> &lines) {
  if (lines.empty() || !lines[0].BeginsWith("/")) {
    return "";
  }
  const TString path = lines[0];
  lines.erase(lines.begin());
  return path;
}

inline void DrawPathLine(const TPad *p, const TString &path, double y,
                         double size, double xFrame = 0.98) {
  if (path.IsNull()) {
    return;
  }
  const double l = p->GetLeftMargin(), r = p->GetRightMargin();
  TLatex *t = new TLatex(l + xFrame * (1.0 - l - r), y, path);
  t->SetNDC();
  t->SetTextFont(42);
  t->SetTextAlign(32);
  t->SetTextSize(size);
  t->Draw();
}

// hiBin bin of a filled sparse bin inside the class
inline bool InCent(const THnSparse *hs, int axis, const Int_t *x,
                   const Region &cent) {
  return InRegion(cent, hs->GetAxis(axis)->GetBinCenter(x[axis]));
}

// restrict a hiBin axis to a class, for projections
inline void SetRegion(TAxis *a, const Region &r) {
  a->SetRange(a->FindFixBin(r.lo + 1e-6), a->FindFixBin(r.hi - 1e-6));
}

// the correction levels in a stages sparse, with their legend titles
struct Level {
  int bin; // on the level axis
  TString title;
  Color_t color;
  int marker;
};

inline std::vector<Level> LevelsIn(const THnSparse *hs, int axis = 0) {
  const Color_t colors[kNLevels] = {kBlack,
                                    nsbsw::plotting::KlimtGreen(),
                                    nsbsw::plotting::KlimtBlue(),
                                    nsbsw::plotting::KlimtRed(),
                                    nsbsw::plotting::HiroshigeOrange(),
                                    nsbsw::plotting::HiroshigeOrange()};
  const int markers[kNLevels] = {20, 21, 33, 34, 24, 24};
  std::vector<Level> out;
  for (int l = 0; l < kNLevels; l++) {
    const TString t = hs->GetAxis(axis)->GetBinLabel(l + 1);
    if (t != "n/a" && !t.IsNull()) {
      out.push_back({l + 1, t, colors[l], markers[l]});
    }
  }
  return out;
}

inline int MapIndex(const TString &type) {
  for (int m = 0; m < kNMaps; m++) {
    if (type == VetoMapTypes[m]) {
      return m;
    }
  }
  throw std::invalid_argument(Form(
      "ERROR: map must be jetvetomap or jetvetomap_all, got %s", type.Data()));
}

// JME event veto threshold
constexpr double kPopVetoPt = JetSelector::kEventVetoMinPt;

// p_T^veto bin passes threshold T: all of it at or below T (underflow = no
// vetoing jet)
inline bool VetoPasses(const TAxis *ax, int bin, double T = kPopVetoPt) {
  return bin == 0 || ax->GetBinUpEdge(bin) <= T * (1 + 1e-9);
}

// flags of one filled population bin for map type m
struct PopFlags {
  bool id, map, evt, lead, match, genMatch;
};

inline PopFlags GetPopFlags(const THnSparse *hs, const Int_t *x, int m) {
  using P = PopulationHists;
  const int v = P::kPopVetoPt + m;
  return {x[P::kPopID] == 2,
          x[P::kPopOutside + m] == 2,
          VetoPasses(hs->GetAxis(v), x[v]),
          x[P::kPopLead] == 2,
          x[P::kPopMatchPF] == 2,
          x[P::kPopMatchGen] == 2};
}

// <outDir>/<label>/<collection>/<cent>
inline TString PlotDir(const TString &outDir, const TString &label,
                       const PlotInput &in, const Region &cent) {
  return (outDir.IsNull() ? TString("plots") : outDir) + "/" + label + "/" +
         in.collection + "/" + cent.key;
}

#endif
