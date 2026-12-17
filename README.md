# JetHealth

Jet health from HiForests: kinematics, PF composition and (MC) jet energy
response as THnSparses. First use is comparing prompt vs rereco PbPb MC
(2023 and 2024 DiJet pThat15), then PbPb data (2023A / 2024B
HIPhysicsRawPrime0: prompt, rereco with the prompt GT, rereco with the
offline GT). Laid out like
[nsb-sw/root-analysis](https://github.com/nsb-sw/root-analysis), with
[nsbsw](https://github.com/nsb-sw/nsbsw) (plotting, fitting, io, HiForest
names) as a submodule in `external/nsbsw`.

It also does the jet population studies that used to live in
HIN-L2Residuals-JER (`runPopulation`), for ppRef, OO and PbPb: kinematics, JES
and JER after each correction level, and what the jet ID, veto maps and event
veto remove.

The `hs_kin`, `hs_pfFrac` and `hs_response` sparses are in **raw pT**; each
forest's `jtpt` corrections come from whatever GlobalTag it was made with. The
corrected pT sparses are separate, see Corrections.

## Build

```sh
git clone --recurse-submodules git@github.com:thenicholasbarnett/JetHealth.git && cd JetHealth
cmsenv   # inside any CMSSW area, on lxplus
cmake -S . -B build
cmake --build build -j
ctest --test-dir build
```

An existing clone needs `git pull && git submodule update --init` to pick up
nsbsw (private, needs access to the `nsb-sw` org). After a later nsbsw bump,
the same command moves the submodule to the new pin. On lxplus run `cmsenv` first. `ctest` runs the compiled test and the
same toy forest through `root -b -q`.

## Compiled vs. interpreted

Every macro runs both ways, from the repo root:

- **Compiled** (condor, real processing): `./build/bin/runJetHealth ...`
- **Interpreted**, no build needed:
  `root -l -b -q 'macros/runJetHealth.C("forest.root", "out.root", 2024)'`.
  It includes the `src/*.cxx` it uses, so it always runs the code on disk.
  The plot macros only use headers, so editing a plot and rerunning
  `root -l -b -q 'macros/plotPromptVsRereco.C(...)'` needs no rebuild.

## File lists

On lxplus:

```sh
hf=/eos/cms/store/group/phys_heavyions/nbarnett/HiForest
bash data/lists/make_lists.sh ${hf}/MC/2026rereco MC            # /eos/... paths
bash data/lists/make_lists.sh ${hf}/DATA/2026rereco DATA xrootd # root://eoscms.cern.ch//eos/... for condor
```

`make_lists.sh BASE NAME [xrootd]` writes `data/lists/NAME_<version>_<system>.txt`
for every `BASE/<version>/<system>/` directory, e.g.
`MC_{prompt,rereco}_{2023PbPb,2024PbPb}.txt` and
`DATA_{prompt,rereco_promptGT,rereco_offlineGT}_{2023PbPb,2024PbPb}.txt`. For one sample by
hand it's

```sh
find /eos/cms/store/group/phys_heavyions/nbarnett/HiForest/MC/2026rereco/prompt/2024PbPb \
    -name '*.root' -not -path '*/failed/*' | sort > data/lists/MC_prompt_2024PbPb.txt
```

`failed/` is where CRAB puts outputs of failed jobs.

Local tests: put one forest per sample in `data/sample/` (`*.root` is
gitignored).

## Running

```sh
./build/bin/runJetHealth -input data/lists/MC_prompt_2024PbPb.txt -output out/MC_prompt_2024PbPb.root -year 2024
```

```sh
root -l -b -q 'macros/runJetHealth.C("forest.root", "out.root", 2024)'
```

| Flag | Default | |
| :-: | - | - |
| `-input` | | one forest `.root` or a file list |
| `-output` | | output ROOT file |
| `-year` | | `2023`, `2024` or `2025`, picks the jet veto map and corrections |
| `-system` | `auto` | `pp`, `OO`, `PbPb` (or `ion`). `auto`: `pp` if the forest has no `hiBin` or no `akCs4PF` jets, else `PbPb` for 2023 / 2024. 2025 ion forests need it |
| `-jets` | `auto` | jet trees, comma separated; `auto` = `akCs4PFJetAnalyzer/t` (PbPb), `ak4PFJetAnalyzer/t` (pp), whichever of the two the forest has (OO) |
| `-maxevents` | `-1` | |
| `-filters` | `auto` | skim branches, ANDed, `none` = off (needed if the forest has no skim tree); `auto` = `pprimaryVertexFilter,pclusterCompatibilityFilter,pphfCoincFilter2Th4` (PbPb), `pprimaryVertexFilter` (pp, OO) |
| `-flavor` | `refparton_flavorForB` | MC flavor branch |
| `-centtable` | `auto` | `auto`, `forest` or a table file, see Centrality |
| `-spike` | `1.5` | MC pthat spike cut factor, `0` = off |
| `-spikeunmatched` | `0` | `1` also drops an unmatched leading jet > factor x pthat |
| `-unmatchedmax` | `3` | MC: drop unmatched jets with raw pT > this x pthat, `0` = off |
| `-mismatchmax` | `3` | MC: drop matched jets with raw pT > this x refpt, `0` = off |
| `-trigger` | `auto` | HLT path required (any `_vN`): `auto` = `HLT_HIMinimumBiasHF1ANDZDC1nOR` in PbPb data, off in MC, pp and OO (pass the PD's path, e.g. `HLT_AK4PFJet80`, `HLT_PPRefZeroBias`); `none` = off |
| `-golden` | `none` | certification JSON (data): a file, or `auto` = the dataset's in `data/json/` (2024 ppRef) |
| `-jec` | `auto` | `auto` = the dataset's correction files, `none` = raw and forest pT only |
| `-l1` `-l2rel` `-l2res` `-jerres` `-jersf` | | one step's text file, or `none`, in place of the default |
| `-leadptmin` `-subleadptmin` `-leadabseta` `-subleadabseta` | off | cuts on the two leading corrected jets, for every output. `-leadptmin` doubles as the trigger plateau cut |
| `-population` | `0` | `1` also writes the jet ID / veto map / event veto sparses (big) |

MC is detected from `refpt` in the jet tree. MC fills are weighted by
`weight`.

pp mode (ppRef): AK4CHS TightLeptonVeto jet ID inside the event veto instead
of the ion-mode cuts, no centrality: the `hiBin` axes of the sparses are
filled with 0 and `hhiBin*`/`hhiHF` aren't written. `info/system` records
the mode.

Event selection: `|vz| < 15`, the trigger (data), the skim filters, then the JME Run 3 event
veto (any jet with pT > 15, passing ID, CEF + NEF < 0.9, in a vetoed region
kills the event). Jets: `|eta| < 5.2` and outside the veto map. No jet ID
on the filled jets, so the PF fractions aren't sculpted by it.

Jet ID and veto maps come from HIN-Jets' `JetSelector` (v1.0, copied into
`include/JetSelector.h`, JSONs in `data/json/`), `System::Ion`,
`jetvetomap_all`:

| `-year` | Veto map |
| :-: | - |
| 2023 | `Summer23BPixPrompt23_RunD_V1` |
| 2024 | `Summer24Prompt24_RunBCDEFGHI_V1` |
| 2025 | `Summer24Prompt25_RunCDEFG_V1` |

The event veto uses **raw pT** for the 15 GeV threshold (no JECs yet). The
stock forests cut at raw pT > 15 anyway, so every jet is a candidate.
`data/json` and `data/centrality` are found through `ANALYSIS_DIR`, the
repo root baked in at build time (`"."` in interpreted runs, so run those
from the repo root).

## Corrections

`-jec auto` takes the files of the dataset from `data/jec/` (copies from
[HIN-Jets](https://github.com/thenicholasbarnett/Run3HeavyIonJetCalibrations),
the 2024 ppRef ak4 L2Residual / JER files are L2Res' preliminary ones).
Levels without a file are left out, not faked:

| Dataset | L1 | L2Rel | L2Res (data) | JER smearing (MC) |
| - | :-: | :-: | :-: | :-: |
| 2023 ppRef | | x | x | |
| 2024 ppRef | x | x | x | ak4 |
| 2023 PbPb | | x | x | |
| 2024 PbPb | | | | |
| 2025 OO | | x | ak2, ak4, \|eta\| < 2.5 | |

The same files are used with and without constituent subtraction. The `AK4PF`
in a name doesn't say which one it was derived for; for OO that's still open.
To add files: `-l1 file.txt` etc., or a line in `DefaultJecFiles`
(`src/JetCorrections.cxx`).

```sh
# 2024 ppRef MC
./build/bin/runJetHealth -input ppRef_MC.txt -output ppRef_MC.root -year 2024 -spikeunmatched 1 -population 1
# ppRef jet80 data above the plateau
./build/bin/runJetHealth -input ppRef_HP.txt -output ppRef_HP.root -year 2024 -golden auto -trigger HLT_AK4PFJet80 -leadptmin 100 -population 1
# OO, ak4PF and akCs4PF if the forest has both
./build/bin/runJetHealth -input OO_MC.txt -output OO_MC.root -year 2025 -system OO
```

To reproduce L2Res `runPopulation` bin by bin in MC, add `-filters none
-unmatchedmax 0 -mismatchmax 0 -spikeunmatched 1 -population 1`.

## Condor

On lxplus, after building with `cmsenv` active:

```sh
bash data/lists/make_lists.sh /eos/cms/store/group/phys_heavyions/nbarnett/HiForest/MC/2026rereco MC xrootd
bash condor/submit.sh data/lists/MC_prompt_2024PbPb.txt 2024 /eos/cms/store/group/phys_heavyions/nbarnett/JetHealth
```

`submit.sh LIST YEAR OUTDIR [NFILES] [-n]` splits the list into `NFILES`
forests per job (default 2, `microcentury` flavour), one condor cluster per
list. Each job runs `build/bin/runJetHealth` under the CMSSW
area that was `cmsenv`'d at submit time and `xrdcp`s
`output_N.root` to `OUTDIR/<list name>/<timestamp>/`. The submission (chunk
lists, `submit.condor`, logs) is in `condor/submissions/<list
name>/<timestamp>/`. `-n` writes it without submitting. Jet tree etc. go
through `JETHEALTH_ARGS`:

```sh
JETHEALTH_ARGS="-jets akCs4FlowPFJetAnalyzer/t" bash condor/submit.sh ...
```

Jobs read the binary, the chunk lists and `data/json` from the repo on AFS,
so keep the clone on AFS and don't rebuild while jobs run. Merge with
`condor/batch_hadd.sh` (+ `draw_bar.sh`, copied from
[cms-condor-wrapper](https://github.com/thenicholasbarnett/cms-condor-wrapper) @ 041c409;
batches of 100, 8 in parallel, zombie check):

```sh
bash condor/batch_hadd.sh MC_prompt_2024PbPb.root "/eos/.../MC_prompt_2024PbPb/<timestamp>/output_*.root" 100 8 -z
```

Only need the corrected pT plots? `mergeStages` is much lighter: it keeps
`hs_stages`, `hs_response_stages`, the 1D hists and `info/`, and leaves out the
big sparses.

```sh
root -l -b -q 'macros/mergeStages.C("/eos/.../<timestamp>/output_*.root", "out.root")'
```

## Plotting

```sh
./build/bin/plotPromptVsRereco -prompt MC_prompt_2024PbPb.root -rereco MC_rereco_2024PbPb.root -label 2024PbPb
./build/bin/plotPromptVsRereco -prompt data/root/data/DATA_prompt_2024PbPb.root \
  -rereco data/root/data/DATA_rereco_promptGT_2024PbPb.root,data/root/data/DATA_rereco_offlineGT_2024PbPb.root \
  -names "prompt,rereco prompt GT,rereco offline GT" -label 2024PbPb -output plots/data
```

One output on its own (no `-rereco`) gets the same plots without the ratio
pad. Any two outputs compare the same way, e.g. 2023 vs 2024 of one version (the
ratio is / the first `-names` entry; a label that isn't `<year>PbPb` gets a
plain "PbPb (5.36 TeV)" header, and a trigger that differs only in `_vN` is
shown without it):

```sh
./build/bin/plotPromptVsRereco -prompt data/root/data/DATA_prompt_2023PbPb.root \
  -rereco data/root/data/DATA_prompt_2024PbPb.root \
  -names "2023 prompt,2024 prompt" -label 2023vs2024PbPb_prompt -output plots/data
```

Merged outputs, prompt (black) and one or more rereco (blue, ..., red; a
single rereco is red), each / prompt in the ratio panels. Data outputs (no
`hs_response`) get raw pT and PF plots only. Per
|eta^reco| region (< 5.2, < 1.3, 1.3-2.5, 2.5-3, 3-5.2) and centrality class
(0-100, 0-10, 10-30, 30-50, 50-70, 70-90%), into `plots/<label>/`:

| Dir | |
| - | - |
| `rawpt/` | raw pT per event |
| `rawpt_counts/` | raw pT, not normalized (weighted in MC) |
| `response/` | raw pT / pT^gen, unit area, pT^gen 30-40, 60-80, 100-120, 200-250 |
| `jes/` | JES = mean of a Gaussian fit to the response core vs pT^gen |
| `jer/` | JER = sigma / mean of the same fit vs pT^gen |
| `pf_mean/` | mean PF fraction (CHF NHF CEF NEF MUF) vs raw pT |
| `pf_dist/` | PF fraction distributions, unit area, raw pT 30-60 and 100-200 |
| `hihf/` | `hhiHF` (after the event selection), unit area incl. overflow, linear and log x, each with log and linear (`_liny`) y, dashed at the 10/30/50/70/90% edges of each sample's `info/centrality` table (sample color per distinct table); one plot, no eta / centrality split, not in pp |

`-only rawpt,rawpt_counts,response,jes,pf,hihf` makes just those quantities (`jes` makes JES
and JER), so a change to one plot type doesn't redo the rest.

Every quantity also gets a centrality grid in `<quantity>/grid/`, 2 rows x 3
columns (inclusive | 0-10 | 10-30 / 30-50 | 50-70 | 70-90%), each cell the
same plot as the single PNG.

pp outputs (`info/system` = `pp`) have one centrality region,
`<quantity>/inclusive/`, and no grid; the legend reads PYTHIA8 (MC) or the
HLT path (data), ak4PF, no centrality line, and a `<year>ppRef` label gets a
"<year> pp (5.36 TeV)" header. Mixing pp and PbPb outputs in one call is an
error. `plotResponseFlavor` handles pp the same way.

```sh
./build/bin/plotPromptVsRereco -prompt ppRef_A.root -rereco ppRef_B.root -names A,B -label 2024ppRef
```

`-fit dgauss` uses the truncated double Gaussian instead (into `jes_dgauss/`,
`jer_dgauss/`): two Gaussians over the central 95% of the response, as in
L2Res `local/checks/PlotFinalResponseFit.C`, mean / sigma of the mixture with
amplitude x sigma weights. Fits with a component outside the window or wider
than it are dropped. The mixture errors add the component errors in
quadrature, ignoring their correlation, so they're overestimated.

```sh
./build/bin/plotResponseFlavor -input MC_prompt_2023PbPb.root -label 2023PbPb -sample prompt
```

Quark (d u s c b) vs gluon response, one MC file, into
`plots/<label>/flavor_<sample>/`: `dist/` (q + g, quark, gluon with the
double Gaussian on q + g and its components, single Gaussians on q and g, all
over the trunc95 window), `mean/` and `width/` (component means and sigma /
mean vs pT^gen, double Gaussian narrow / wide vs quark / gluon), `fraction/`
(narrow fraction vs quark fraction).

Fit: mean +- 1.5 sigma, 3 iterations from the histogram mean and RMS, 50
effective entries minimum (same as L2Res `plotResponseStages`). pT^gen bins
are in `GenPtEdges()` in the macro. Low pT^gen is biased by the forest's raw
pT > 15 cut (the low tail of the response is missing), more so in central
events.

### Corrected pT

```sh
./build/bin/plotResponseStages -input MC.root -label 2024ppRef_MC   # JES / JER per level
bash macros/populationPlots.sh 2024ppRef plots MC=MC.root HP=HP.root ZB=ZB.root   # all of them
```

Into `<output>/<label>/<collection>/<cent>/` (`inclusive` in pp):

| Macro | Dir | |
| - | - | - |
| `plotResponseStages` | `response_stages/` | JES, JER vs pT^gen and response distributions, every level overlaid. Ions: also `<collection>/response_stages_cent/`, every centrality class overlaid per level |
| | `response_stages/{jes,jer}_final/` | the last level alone with a tight y range, and as a table (`.txt`): JES - 1 and JER in % |
| `plotFinalCompare` | `<label>/final/`, `final_cent/` | pp and ion MC on one plot, each at its last level, inclusive and per centrality class; `nosmear*/`: pp without JER smearing |
| `plotStages` | `stages/` | pT and eta after each level; `-inputMC`: last level, data / MC |
| `plotPopulation` * | `population/<jets>/<map>/` | corrected pT of PF, calo, gen jets: all, veto map, event veto, both |
| `plotPopulationEtaPhi` * | `population/etaphi/` | the same in eta-phi, next to the veto map |
| `plotVetoMapCompare` * | `vetomap_compare/` | `jetvetomap` vs `jetvetomap_all` |
| `plotResponseSelection` * | `response_selection/` | JES, JER of the last level per selection |
| `plotVetoPt` * | `vetopt/` | retained jets / events vs the event veto threshold |
| `plotVetoMap` | | a veto map JSON on its own |

\* needs `-population 1`.

## Spike cut (MC)

Low-pthat events carry huge weights, so one odd high-pT jet in one makes a
spike. Same cut as L2Res `runPopulation` (DiJetJERC's): drop the event if the
leading gen jet >= 1.5 pthat and the leading jet (raw pT) >= 1.5 x that gen
jet. L2Res also drops an unmatched leading jet > 1.5 pthat (pileup); in PbPb
that's mostly underlying-event jets in central low-pthat events (20-40% of
the weighted sample forests), so it's off unless `-spikeunmatched 1`.
`hfilters` has a "spike cut" bin.

That cut barely matters in the embedded PbPb MC. The spikes there are reco
jets with no gen match (HYDJET's own hard jets, the forest gen jets are
signal only) in low-pthat events, carrying the signal's large weight: unmatched
jets above 3 pthat were 25-64% of the weighted |eta| < 2.5 spectrum above
60 GeV (2024 prompt), and one pthat 21 event with a 250 GeV unmatched jet was
~90% of the 240-260 GeV barrel bin. So jets (not events) are dropped when
unmatched with raw pT > 3 pthat (`-unmatchedmax`), or matched with raw pT >
3 refpt (`-mismatchmax`, a background jet on a small signal jet). `hjets` has
a third bin for these, `info/jetCuts` records them. For picking a better PbPb cut: `spikes`
tree (every jet with raw pT > 2.5 pthat and > 50 GeV, before the cut: event
ids, pthat, weight, hiBin, jet raw pT / eta / refpt, leading gen and reco pT,
cut flag) and `hleadOverPthat` (pthat vs leading raw pT / pthat).

## Centrality

The forest's `hiBin` comes from `hiHF` (HF tower E_T sum) through the
HFtowers centrality table of the GlobalTag the forest was made with, so
forests from different GTs bin the same `hiHF` differently (the rereco
forests use the 2025 table). `runJetHealth` can redo the lookup from `hiHF`
with one table, same as CMSSW's `CentralityBinProducer`:

- `-centtable auto` (default): `data/centrality/<GT>.txt` if it's there,
  else the forest's `hiBin` (with a warning). MC: the prompt MC GT of
  `-year`. Data: `170X_dataRun3_v3` for both years, the Run 3 offline table
  (`..._Run3v1302x04_Nominal_Offline`, same as the 2023 prompt GT's), so all
  data versions share a table. The 2024 prompt GT (`141X_dataRun3_Prompt_v3`)
  carries `CentralityTable_HFtowers200_v0_express`, last IOV from 2015, so
  2024 prompt forests' `hiBin` is off
- `-centtable forest`: the forest's `hiBin`
- `-centtable table.txt`: that table, a bare name is looked up in
  `data/centrality/`

OO: the forests' `hiBin` isn't OO centrality (in the 2025 OO MC every event
lands in 45-100%), so `auto` uses `OO2025_data_hiHF_pf.txt`, the OO data table
from [cmsdijet](https://github.com/ahingrajiya/cmsdijet/blob/main/src/Centrality.cc),
for data and MC. Its edges are for `hiHF_pf`, not `hiHF`: a `# variable NAME`
line in a table file says which HiTree branch it's for (default `hiHF`).

`makeCentralityTable` makes a table from the `hiHF` percentiles of a minimum
bias sample; `OO2025_PYTHIA_HIJING_hiHF.txt` is one, kept for outputs that
used it.

Tables are 200 `bin_edge`s, most central first. Get them on lxplus (cmsenv)
from the conditions DB:

```sh
bash data/centrality/get_table.sh 132X_mcRun3_2023_realistic_HI_v10
bash data/centrality/get_table.sh 141X_mcRun3_2024_realistic_HI_v11
bash data/centrality/get_table.sh 170X_dataRun3_v3 388784
```

Data tags can have several IOVs: the second argument picks the one covering
that run (the script lists them all).

`hhiBin_diff` (used - forest `hiBin`) checks it: all at 0 for a prompt
forest with its own GT's table. `info/centrality` says what was used.

## Output

One directory per jet collection (`ak4PF/`, `akCs4PF/`), each with its own
`info/`. The plot macros take `-collection` and still read older outputs with
everything at the top level.

| Object | Axes |
| - | - |
| `hs_kin` | rawpt, eta, phi, hiBin |
| `hs_pfFrac` | rawpt, eta, hiBin, PF type (CHF NHF CEF NEF MUF), fraction |
| `hs_response` (MC) | rawpt, refpt (pT^gen), eta, hiBin, rawpt/refpt, flavor (none d u s c b g) |

| `hs_stages` | level, eta, hiBin, pT |
| `hs_response_stages` (MC) | level, \|eta\|, pT^gen, hiBin, pT / pT^gen |
| `hs_population_PF`, `_Calo`, `_Gen` (MC) * | eta, phi, corrected pT, jet ID, outside each map, p_T^veto of each map, leading, matched PF / gen jet, hiBin |
| `hs_response_selection` (MC) * | \|eta\|, pT^gen, last level / pT^gen, jet ID, outside each map, p_T^veto of each map, hiBin |

\* with `-population 1`. Levels: raw, forest jtpt, L1, L2Rel, L2Res (data),
smeared (MC), `n/a` labels for the ones without a file. The stages sparses
hold jets passing the jet ID, outside `jetvetomap_all`, in events with
p_T^veto <= 15 GeV (corrected pT, so not quite the raw pT event veto above).
p_T^veto is the highest corrected pT among the jets that would veto the event.
Calo and gen jets carry the jet ID of their matched PF jet. hiBin here is in
the plots' classes, not 2.5% bins.

Plus `hvz_all`, `hvz`, `hfilters` (each filter, all, event veto), `hjets`
(all, outside veto map), `hhiBin` (used), `hhiBin_forest`, `hhiBin_diff`,
`hhiHF`, `hnref`, `hpthat` (MC), and `info/` with the GlobalTag, jet tree,
filters, centrality, veto map and flavor branch used.

The PF sparse gets one entry per PF type per jet, so it keeps each
fraction's distribution vs (pT, eta, hiBin) but not the correlations between
fractions. Binning is in `include/Binning.h`.

## Layout

```
include/        ForestTrees.h (TTreeReader structs), Binning.h, Centrality.h,
                JetCorrections.h (pT levels), PopulationHists.h (corrected pT
                sparses), JetCorrector.h, JetSmearer.h (HIN-Jets copies),
                JetHealthHists.h, RunJetHealth.h, JetSelector.h (HIN-Jets copy),
                plotting/Regions.h (eta / centrality regions for the plots)
src/            implementations, compiled into libanalysis
macros/         runJetHealth.C, plotPromptVsRereco.C, plotResponseFlavor.C,
                the corrected pT plots, populationPlots.sh
                (compiled binaries + interactive macros)
external/nsbsw/ submodule: plotting (PlotStyle, Colors, Ranges), fitting
                (GaussFits), io (Chain, Leaves), hin (HiForest tree names)
data/json/      jetid.json + veto maps (HIN-Jets), 2024 ppRef golden JSON
data/jec/       correction text files per dataset
data/centrality/ get_table.sh + HFtowers tables (<GT>.txt)
data/lists/     make_lists.sh + the file lists it writes
data/sample/    local test forests (not committed)
condor/         submit.sh + run_job.sh, batch_hadd.sh + draw_bar.sh
tests/          ToyForest.h, TestJetHealth.cxx (compiled), interpretedJetHealth.C (root -b -q)
cmake/          CMSSWCompat.cmake + FindVdt.cmake from root-analysis
```
