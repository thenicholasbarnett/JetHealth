// USAGE
//
// Binary:
//
// ./build/bin/mergeStages -input "/eos/.../output_*.root" -output out.root
//
// Interpreted, no build needed:
//
// root -l -b -q 'macros/mergeStages.C("/eos/.../output_*.root", "out.root")'
//
// Quick merge of runJetHealth outputs for the corrected pT plots
// (plotResponseStages, plotStages, plotFinalCompare): hs_stages,
// hs_response_stages, the 1D hists and info/ of every collection. Leaves out
// hs_kin, hs_pfFrac, hs_response (millions of bins, what makes hadd slow),
// the population sparses and the spikes tree. hadd / batch_hadd.sh for those.

#include "TError.h"
#include "TFile.h"
#include "TH1D.h"
#include "TKey.h"
#include "THnSparse.h"
#include "TNamed.h"
#include "TString.h"
#include "TSystem.h"

#include <cstdio>
#include <exception>
#include <iostream>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

void mergeStages(TString input, TString output) {
  TH1::AddDirectory(false);
  std::vector<TString> files;
  {
    // the shell expands the wildcard
    std::unique_ptr<FILE, int (*)(FILE *)> p(
        gSystem->OpenPipe("ls " + input, "r"), [](FILE *f) {
          return gSystem->ClosePipe(f);
        });
    TString line;
    while (p && line.Gets(p.get())) {
      files.push_back(line);
    }
  }
  if (files.empty()) {
    throw std::runtime_error(Form("ERROR: no files match %s", input.Data()));
  }

  // [collection][object], info/ from the first file
  std::map<TString, std::map<TString, TObject *>> sum;
  std::map<TString, std::vector<TNamed *>> info;
  size_t nBad = 0;
  for (size_t i = 0; i < files.size(); i++) {
    std::unique_ptr<TFile> f(TFile::Open(files[i]));
    if (!f || f->IsZombie() || f->TestBit(TFile::kRecovered)) {
      std::cerr << "mergeStages: WARNING skipping " << files[i] << "\n";
      nBad++;
      continue;
    }
    for (TObject *kc : *f->GetListOfKeys()) {
      const TString coll = kc->GetName();
      TDirectory *d = f->GetDirectory(coll);
      if (!d) {
        throw std::runtime_error(
            Form("ERROR: %s has no collection directories", files[i].Data()));
      }
      for (TObject *k : *d->GetListOfKeys()) {
        const TString name = k->GetName();
        const TString cls = ((TKey *)k)->GetClassName();
        const bool stages = name == "hs_stages" || name == "hs_response_stages";
        if (name == "info" && info[coll].empty()) {
          TDirectory *di = d->GetDirectory("info");
          for (TObject *n : *di->GetListOfKeys()) {
            info[coll].push_back((TNamed *)di->Get(n->GetName())->Clone());
          }
        }
        if (!stages && !cls.BeginsWith("TH1") && !cls.BeginsWith("TH2")) {
          continue;
        }
        TObject *o = ((TKey *)k)->ReadObj();
        TObject *&s = sum[coll][name];
        if (!s) {
          s = o;
          continue;
        }
        if (stages) {
          ((THnSparse *)s)->Add((THnSparse *)o);
        } else {
          ((TH1 *)s)->Add((TH1 *)o);
        }
        delete o;
      }
    }
    if ((i + 1) % 20 == 0 || i + 1 == files.size()) {
      std::cout << "  " << i + 1 << " / " << files.size() << "\n";
    }
  }
  if (sum.empty()) {
    throw std::runtime_error("ERROR: nothing merged");
  }

  TFile fo(output, "recreate");
  if (fo.IsZombie()) {
    throw std::runtime_error(Form("ERROR: could not create %s", output.Data()));
  }
  for (const auto &c : sum) {
    TDirectory *d = fo.mkdir(c.first);
    d->cd();
    for (const auto &o : c.second) {
      o.second->Write(o.first);
    }
    d->mkdir("info")->cd();
    for (TNamed *n : info[c.first]) {
      n->Write();
    }
  }
  fo.Close();
  std::cout << "mergeStages: " << files.size() - nBad << " of " << files.size()
            << " files in " << output << "\n";
}

#ifndef __CLING__
int main(int argc, char *argv[]) {
  std::string input, output;
  for (int i = 1; i < argc - 1; i++) {
    const std::string f = argv[i];
    if (f == "-input") {
      input = argv[i + 1];
    } else if (f == "-output") {
      output = argv[i + 1];
    }
  }
  if (input.empty() || output.empty()) {
    std::cerr << "Usage: mergeStages -input \"dir/output_*.root\" -output "
                 "out.root\n";
    return 1;
  }
  try {
    mergeStages(input, output);
  } catch (const std::exception &e) {
    std::cerr << e.what() << "\n";
    return 1;
  }
  return 0;
}
#endif
