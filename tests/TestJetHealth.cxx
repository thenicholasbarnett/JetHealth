#include "RunJetHealth.h"

#include "ToyForest.h"

#include "TFile.h"
#include "TH1D.h"
#include "THnSparse.h"

#include <cmath>
#include <cstdio>
#include <iostream>
#include <stdexcept>

// assert() vanishes in Release builds, this doesn't
#define CHECK(cond)                                                            \
  if (!(cond)) {                                                               \
    throw std::runtime_error("CHECK failed: " #cond);                          \
  }

int main() {
  try {
    const char *input = "test_jethealth_forest.root";
    const char *output = "test_jethealth_output.root";
    MakeToyForest(input);

    // forest hiBin, the toy hiHF isn't from any real table
    runJetHealth(input, output, 2024, "akCs4PFJetAnalyzer/t", -1,
                 "pprimaryVertexFilter,pclusterCompatibilityFilter,"
                 "pphfCoincFilter2Th4",
                 "refparton_flavorForB", "forest");

    TFile fo(output, "read");
    CHECK(!fo.IsZombie());

    // only event 0 survives
    TH1D *hvz = (TH1D *)fo.Get("hvz");
    CHECK(hvz && hvz->GetEntries() == 1);
    TH1D *hf = (TH1D *)fo.Get("hfilters");
    CHECK(hf->GetBinContent(4) == 4.0);
    CHECK(hf->GetBinContent(5) == 2.0);

    // 3 jets, 1 in the veto map
    TH1D *hj = (TH1D *)fo.Get("hjets");
    CHECK(hj->GetBinContent(1) == 6.0);
    CHECK(hj->GetBinContent(2) == 4.0);

    // 2 jets, 5 PF types each, weight 2
    THnSparse *kin = (THnSparse *)fo.Get("hs_kin");
    THnSparse *pf = (THnSparse *)fo.Get("hs_pfFrac");
    THnSparse *resp = (THnSparse *)fo.Get("hs_response");
    CHECK(kin && pf && resp);
    CHECK(kin->GetEntries() == 2);
    CHECK(pf->GetEntries() == 10);
    CHECK(std::fabs(kin->Projection(0)->Integral() - 4.0) < 1e-9);

    // one matched jet, response 0.8, flavor g
    CHECK(resp->GetEntries() == 1);
    TH1D *r = resp->Projection(4);
    CHECK(std::fabs(r->GetMean() - 0.8) < 0.02);
    TH1D *g = resp->Projection(1);
    CHECK(std::fabs(g->GetMean() - 52.5) < 1e-6);
    TH1D *fl = resp->Projection(5);
    CHECK(fl->GetBinContent(fl->GetXaxis()->FindBin(6)) == 2.0);

    // forest hiBin
    TH1D *hd = (TH1D *)fo.Get("hhiBin_diff");
    CHECK(hd->GetBinContent(hd->FindBin(0.0)) == 2.0);
    fo.Close();

    // toy table, edges 2000, 1990, ... so hiHF 1600 is bin 40, forest says 30
    const char *table = "test_jethealth_table.txt";
    {
      FILE *ft = std::fopen(table, "w");
      std::fprintf(ft, "# toy\n");
      for (int i = 0; i < 200; i++) {
        std::fprintf(ft, "%d\n", 2000 - 10 * i);
      }
      std::fclose(ft);
    }
    runJetHealth(input, output, 2024, "akCs4PFJetAnalyzer/t", -1,
                 "pprimaryVertexFilter,pclusterCompatibilityFilter,"
                 "pphfCoincFilter2Th4",
                 "refparton_flavorForB", table);
    TFile fc(output, "read");
    TH1D *hc = (TH1D *)fc.Get("hhiBin_diff");
    CHECK(hc->GetBinContent(hc->FindBin(10.0)) == 2.0);
    THnSparse *kc = (THnSparse *)fc.Get("hs_kin");
    TH1D *kh = kc->Projection(3);
    CHECK(kh->GetBinContent(kh->FindBin(40.0)) == 4.0);
    fc.Close();
    // unmatched jet (30 GeV, pthat 50) dropped at 0.5 x pthat
    runJetHealth(input, output, 2024, "akCs4PFJetAnalyzer/t", -1,
                 "pprimaryVertexFilter,pclusterCompatibilityFilter,"
                 "pphfCoincFilter2Th4",
                 "refparton_flavorForB", "forest", 1.5, false, 0.5, 3.0);
    {
      TFile fu(output, "read");
      THnSparse *ku = (THnSparse *)fu.Get("hs_kin");
      CHECK(ku->GetEntries() == 1);
      TH1D *hju = (TH1D *)fu.Get("hjets");
      CHECK(hju->GetBinContent(3) == 2.0);
    }
    std::remove(table);

    std::remove(input);
    std::remove(output);
  } catch (const std::exception &e) {
    std::cerr << e.what() << "\n";
    return 1;
  }
  return 0;
}
