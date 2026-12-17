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
    JetHealthOptions opt;
    opt.centTable = "forest";
    runJetHealth(input, output, 2024, opt);

    TFile fo(output, "read");
    CHECK(!fo.IsZombie());

    // only event 0 survives
    TH1D *hvz = (TH1D *)fo.Get("akCs4PF/hvz");
    CHECK(hvz && hvz->GetEntries() == 1);
    TH1D *hf = (TH1D *)fo.Get("akCs4PF/hfilters");
    CHECK(hf->GetBinContent(4) == 4.0);
    CHECK(hf->GetBinContent(5) == 2.0);

    // 3 jets, 1 in the veto map
    TH1D *hj = (TH1D *)fo.Get("akCs4PF/hjets");
    CHECK(hj->GetBinContent(1) == 6.0);
    CHECK(hj->GetBinContent(2) == 4.0);

    // 2 jets, 5 PF types each, weight 2
    THnSparse *kin = (THnSparse *)fo.Get("akCs4PF/hs_kin");
    THnSparse *pf = (THnSparse *)fo.Get("akCs4PF/hs_pfFrac");
    THnSparse *resp = (THnSparse *)fo.Get("akCs4PF/hs_response");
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
    TH1D *hd = (TH1D *)fo.Get("akCs4PF/hhiBin_diff");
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
    opt.centTable = table;
    runJetHealth(input, output, 2024, opt);
    TFile fc(output, "read");
    TH1D *hc = (TH1D *)fc.Get("akCs4PF/hhiBin_diff");
    CHECK(hc->GetBinContent(hc->FindBin(10.0)) == 2.0);
    THnSparse *kc = (THnSparse *)fc.Get("akCs4PF/hs_kin");
    TH1D *kh = kc->Projection(3);
    CHECK(kh->GetBinContent(kh->FindBin(40.0)) == 4.0);
    fc.Close();
    // unmatched jet (30 GeV, pthat 50) dropped at 0.5 x pthat
    opt.centTable = "forest";
    opt.unmatchedMax = 0.5;
    runJetHealth(input, output, 2024, opt);
    {
      TFile fu(output, "read");
      THnSparse *ku = (THnSparse *)fu.Get("akCs4PF/hs_kin");
      CHECK(ku->GetEntries() == 1);
      TH1D *hju = (TH1D *)fu.Get("akCs4PF/hjets");
      CHECK(hju->GetBinContent(3) == 2.0);
    }
    std::remove(table);

    // OO: both collections, raw / jtpt / L2Rel, the rest isn't there
    MakeToyForest(input, {"ak4PFJetAnalyzer", "akCs4PFJetAnalyzer"});
    JetHealthOptions oo;
    oo.population = true;
    bool threw = false;
    try {
      runJetHealth(input, output, 2025, oo);
    } catch (const std::invalid_argument &) {
      threw = true; // OO or PbPb?
    }
    CHECK(threw);
    oo.system = "OO";
    // same events as above
    oo.filters = "pprimaryVertexFilter,pphfCoincFilter2Th4";
    runJetHealth(input, output, 2025, oo);
    {
      TFile f2(output, "read");
      for (TString c : {"ak4PF", "akCs4PF"}) {
        CHECK(((THnSparse *)f2.Get(c + "/hs_kin")));
        THnSparse *rs = (THnSparse *)f2.Get(c + "/hs_response_stages");
        THnSparse *st = (THnSparse *)f2.Get(c + "/hs_stages");
        CHECK(rs && st);
        TH1D *lv = rs->Projection(PopulationHists::kRSLevel);
        CHECK(lv->GetBinContent(kLvRaw + 1) == 2.0);
        CHECK(lv->GetBinContent(kLvForest + 1) == 2.0);
        CHECK(lv->GetBinContent(kLvL1 + 1) == 0.0);
        CHECK(lv->GetBinContent(kLvL2Rel + 1) == 2.0);
        CHECK(lv->GetBinContent(kLvSmeared + 1) == 0.0);
        CHECK(TString(rs->GetAxis(0)->GetBinLabel(kLvL1 + 1)) == "n/a");
        CHECK(TString(rs->GetAxis(0)->GetBinLabel(kLvL2Rel + 1)) == "L2Rel");
        // forest jtpt / pT^gen = 44 / 50
        rs->GetAxis(0)->SetRange(kLvForest + 1, kLvForest + 1);
        TH1D *r2 = rs->Projection(PopulationHists::kRSResp);
        CHECK(std::fabs(r2->GetMean() - 0.88) < 0.02);
        // OO table on hiHF_pf: 246 is hiBin 24, 10-30% (hiHF would be 0)
        TH1D *hb = (TH1D *)f2.Get(c + "/hhiBin_diff");
        CHECK(hb->GetBinContent(hb->FindBin(24.0 - 30.0)) == 2.0);
        TH1D *h2 = rs->Projection(PopulationHists::kRSHiBin);
        CHECK(h2->GetBinContent(2) == 2.0);
        THnSparse *pop = (THnSparse *)f2.Get(c + "/hs_population_PF");
        CHECK(pop && f2.Get(c + "/hs_population_Calo") &&
              f2.Get(c + "/hs_population_Gen") &&
              f2.Get(c + "/hs_response_selection"));
        // event veto on the axis: events 0 and 3
        CHECK(pop->GetEntries() == 6);
      }
    }

    std::remove(input);
    std::remove(output);
  } catch (const std::exception &e) {
    std::cerr << e.what() << "\n";
    return 1;
  }
  return 0;
}
