# SkimCode — ATLAS dimuon AOD skim

Runs the `TrigRates` Athena algorithm to produce a flat ntuple (`HeavyIonD3PD`
TTree) from heavy-ion and pp AODs, for dimuon trigger + physics studies.

Main features of `TrigRates`:

- Event cleaning (GRL, detector-error checks, vertex cut)
- Trigger decisions and prescales (L1 + HLT)
- Muon trigger matching (single-muon and dimuon chains)
- Muon MCP tools: selection, momentum calibration, efficiency corrections (Medium + Tight), trigger matching
- Optional storage of tracks, vertex, MET, truth, and MC event info
- ZDC information (energy, time, status, per-module PreSampleAmp; optional RPD centroid)
- HI event-shape quantities (FCal Et A/C, Q-vectors, centrality)


## Repository layout

```
SkimCode/
├── setup_21.sh / setup_25.sh    # base AthAnalysis release setup
├── source/                      # C++ package (shared across releases)
│   └── HFtrigValidation/
│       ├── HFtrigValidation/    # public headers (TrigRates.h, Module_*.h)
│       └── src/                 # TrigRates.cxx + Module_EventShape.cxx etc.
├── build_21/ build_25/          # per-release cmake build dirs (gitignored)
├── scripts/                     # canonical Python/bash templates
│   ├── TrigRates_CA.py          # CA config (master copy; R25)
│   ├── TrigRates_JO.py          # legacy JO config (R21)
│   ├── TruthTrigRates.py        # truth-only skim config
│   ├── grid_sub.sh              # pathena submission template
│   ├── grid_monitor.sh          # post-submission: monitor → download → hadd → validate
│   ├── print_ds_size.sh         # rucio helper: list datasets + sizes
│   ├── add_replication_rule_data23.sh  # batch rucio add-rule example
│   └── useful_rucio_commands.txt
├── run_<year/sample>/           # one per dataset family (see "Run modes")
├── xmls/                        # GRL XMLs (data-quality lumiblock lists)
└── datasetnames/                # txt files listing rucio datasets per year
    ├── may2026_skim/            # input AOD dataset lists (full + per-part) actually submitted May 2026
    └── sep2026_skim/            # same for the Sep 2026 Pb+Pb 2026 skim + the recovery parts (file lists)
```

Available AthAnalysis releases: see
<https://twiki.cern.ch/twiki/bin/viewauth/AtlasProtected/AnalysisRelease>.


## Build

Two releases are maintained side by side:

| Script | Release | Build dir | Use for |
|---|---|---|---|
| `setup_25.sh` | AthAnalysis **25.2.89** | `build_25/` | data23_hi, data24_hi, data25_hi, pp24, all fullsim MC |
| `setup_26.sh` | AthAnalysis **25.2.90** | `build_26/` | **data26_hi** |

```bash
cd SkimCode
source setup_25.sh      # or setup_26.sh for the 2026 skim
```

Each script runs `asetup AthAnalysis,<version>` and configures the `acm` work area in its
build dir. After any C++ change in `source/`, in the same shell:

```bash
cd build_25 && acm compile && cd ..     # build_26 for the 2026 release
```

If you hit mysterious build problems, delete the build dir and re-run its setup script.

### Why 2026 needs a different release

25.2.89 **cannot read 2026 data**. Its `TrigConfData` L1-menu parser does not know the
gFEX `EnergyThreshold` algorithm flavour `gRISTRETTO` that appears in the 2026 L1 menu, so
every job dies on its first event with

```
ERROR: problem when building L1 menu structure (algorithms).
       Flavour gRISTRETTO for EnergyThreshold algorithm not recongnised!
```

25.2.90 is the **first** release containing `gRISTRETTO` (verified with `strings` on
`libTrigConfData.so` across the series) and keeps the same `x86_64-el9-gcc14-opt` platform
as 25.2.89, so it is the smallest step away from the release the other years used.

**The step is physics-neutral, and this was measured rather than assumed.** The muon
tool libraries do change between 25.2.89 and 25.2.90, so the same `data25_hi` AOD was
skimmed under `TRIGRATES_RUNMODE=hi2025` with **both** releases and the outputs compared
branch by branch: 488/1311 events kept in both, identical output size, and all **169
branches agree exactly** (per-branch element count, sum and sum-of-squares). The
2023/24/25 skims therefore need no regeneration and 2026 is directly combinable with them.

**No C++ source change was needed for 2026.** `Module_EventShape.cxx` already has
`case 2026:` falling through to the PbPb2023 FCal-E_T centrality thresholds, and `RunYear`
is used nowhere else in the algorithm.


## Run modes (`TRIGRATES_RUNMODE`)

`scripts/TrigRates_CA.py` selects per-year / per-sample configuration via a
single global run mode. Dispatch priority (first match wins):

1. Environment variable `TRIGRATES_RUNMODE=<mode>` (most robust; used in grid submission).
2. `--filesInput=...` substring match (`data23_hi` → `hi2023`, etc.).
3. `basename($PWD)` (running from `run_25hi/` implies `hi2025`, etc.).

Supported modes:

| Mode                       | Year  | Sample                                | Input     | GRL                                  | Triggers | ZDC readout |
|----------------------------|------:|---------------------------------------|-----------|--------------------------------------|----------|-------------|
| `hi2023`                   | 2023  | data23_hi Pb+Pb                       | data      | v120-pro33-03                        | yes      | yes         |
| `hi2024`                   | 2024  | data24_hi Pb+Pb                       | data      | HI2024_50ns                          | yes      | yes         |
| `hi2025`                   | 2025  | data25_hi Pb+Pb                       | data      | HI2025_50ns                          | yes      | yes         |
| `hi2026`                   | 2026  | data26_hi Pb+Pb                       | data      | HI2026_50ns_noIBL_updated‡           | yes      | yes         |
| `pp2024`                   | 2024  | data24_5p36TeV pp reference           | data      | ppref2024_all_good‡ (v144-pro42-02)  | yes      | no          |
| `pp2024jet`§               | 2024  | data24_5p36TeV pp, JET-triggered      | data      | ppref2024_all_good (v144-pro42-02)   | yes      | no          |
| `ppmcfullsim2024`          | –     | Pythia8 pp fullsim MC                 | geant4    | (none)                               | **yes**† | no          |
| `ppmcfullsim_hioverlay24`* | 2024  | Pythia8 pp fullsim + HIJING overlay   | geant4    | (none)                               | **yes**† | **off** — overlay AOD has no ZDC |

‡GRL now configured in `TrigRates_CA.py` (2026-10-12). The existing skims were made with the
previous GRLs: `physics_HI2026_50ns_noIBL.xml` (35 runs) and `physics_2024ppRef_25ns.xml`
(now renamed `physics_2024ppRef_25ns_legend_old_lumi_calib.xml`; pp24 part13 too). Analysis-level
exclusions on top of the GRLs are applied in the NTuple stage, not the skim (pp24 run 488456
LB 84–220; Pb+Pb 2026 D8 runs 522200, 522041 → 31 analysed runs).

§`pp2024jet` (2026-12-08, `Analysis/docs/tracking/pp24_jet_triggered_dimuon_skim.md`): selected ONLY via
`TRIGRATES_RUNMODE=pp2024jet` (never inferred). Identical to `pp2024` (same muon chain lists → same 2mu4/mu4 decision and
per-muon / per-leg matching branches) except the event selection: `alg.EventFilterChains` = OR of 39 jet-only chains of
`physics_Main` (every jet-only chain with HLT and L1 PS > 0 in ≥ 1 good-GRL LB, from the trigger DB; no mu+jet chains)
REPLACES the OR of the stored chains as the keep decision, and `alg.MinNumMuons = 2` (≥ 2 entries in the `Muons`
container, any author/quality). Jet decisions are stored as `b_HLT_j…`/`b_HLT_noalg_L1jJ…` (+ L1 TBP/TAP/TAV); 10 b-jet
chains are stored but not in the filter. Purpose: a muon-trigger-unbiased sample for the data check of the 2mu4 ΔR
correction. Both `TrigRates` properties default OFF (every other mode unchanged). Submission:
`run_24pp/grid_sub_jettrig.sh <part>` (inputs: `datasetnames/dec2026_jettrig_skim/`); outDS `…pp2024jetdata…` →
`grid_monitor.sh` maps to `pp_2024_jettrig/data_pp24jet_partN.root` (explicitly before the `*pp2024*` glob).
Validation (3000 events of run 488589): offline (jet OR ∧ ≥2 muons) on an all-events run selects exactly the 25 events
the filter kept.

*Lives in `run_pythia_fullsim_HIJING_overlay/TrigRates_CA.py`, not in
`scripts/TrigRates_CA.py`. Uses a specialized config that adds the overlay run
mode and an environment-driven output filename (`TRIGRATES_OUTPUT_FILE`,
see below). Keep in mind when syncing from `scripts/`.

†**Trigger is ON for Run-3 fullsim MC since the July 2026 skim.** The reco tags
r16578 (pp24 conditions), r17618 and r17662 (HIJING overlay) all carry the AMI
steering `"doRDO_TRIG" "doTRIGtoALL"`, so the trigger was simulated before
reconstruction and the trigger EDM is present in the AOD. The configs gate trigger
on `mc_has_trigger_sim` / `use_trigger`, **not** on `is_MC`. Simulated HLT menus:
`PhysicsP1_pp_lowMu_run3_v1` (pp fullsim) and `Dev_HI_run3_v1` (overlay); `mu4`,
`2mu4` and `mu4_mu4noL1` are unprescaled in both. Legacy Run-2 fullsim
(`do_pp_MC_fullsim_17`) and the EvGen/truth-only skims keep trigger OFF.

The overlay mode's `Muon_triggers` list follows the **`hi2024` data mode** (since
the Sep 2026 r17864 skim). The 2023-menu `_VTE50` chains recorded by the r17618
(2023-conditions) skim do not exist in the 2024 HI menu (`_VjTE50` there); a chain
absent from the menu only yields a `Is Not Configured` warning and no branch.
Overlay submission scripts, one per production:
`run_pythia_fullsim_HIJING_overlay/grid_sub_pbpb23_test_sample.sh` (r17618, 6 slices,
NTUPs now in `~/usatlasdata/pythia_fullsim_hijing_overlay_test_sample_pbpb23/`) and
`grid_sub_pbpb24_test_sample.sh` (r17864, Pb+Pb 2024 conditions, pTH125_300 only,
NTUP in `~/usatlasdata/pythia_fullsim_hijing_overlay_test_sample/`; see
`Analysis/docs/tracking/hijing_overlay_pbpb24_test_sample_skim.md` for the r-tag
verification — its calorimeter response is broken).

**Overlay NTUP naming (since 2026-09-17):**
`Pythia_5p36TeV_<beam>_hQCD_DiMu_pTH<lo>_<hi>.FullSimHIJINGOverlayPbPb<yy>.vtxz<z>mm_b<lo>_<hi>fm.NTUP.root`.
Besides the isospin beam and the pT-hat slice, every overlay dataset is one point of a
(pinned vertex z, HIJING impact-parameter interval) grid — Pb+Pb 2024 requests five z
points −71.2 / −28.5 / −4.8 / 18.9 / 61.6 mm (x = −0.7, y = −0.6 mm always) × four b
intervals 0–5 / 5–9 / 9–12 / 12+ fm — so the file tag spells the configuration out
(z in mm with `.`→`_`, sign kept; b from the HITS `ip` token, `ip0_5` → `b0_5fm`):
pbpb24 `FullSimHIJINGOverlayPbPb24.vtxz-71_2mm_b0_5fm`, pbpb23
`FullSimHIJINGOverlayPbPb23.vtxz-3_3mm_b0_5fm` (r17618: vtx (−0.6,−0.4,−3.3) mm).
The `grid_sub_pbpb2?_test_sample.sh` scripts build it with `_cfg_tag <z> <ip>`, one
`_submit` line per (beam, slice, z, b); the reader side is
`Analysis/MuonObjectsParamsAndHelpers/FullSimSampleType.h` (`FullSimSampleFileTag`,
`FullSimOverlayConfigTag`). The legacy tag `FullSimHIJINGOverlayPP24` ("PP24" was
wrong — the overlay is Pb+Pb) survives only in the GRID dataset names skimmed before
that date and in the `.bak_20260709` LOCALGROUPDISK copies; the local NTUPs were `mv`'d.

**MC keeps every event.** `alg.StoreAllEvents = (is_MC and mc_has_trigger_sim)`.
With `StoreAllEvents=False`, `TrigRates::execute` (`TrigRates.cxx:305`) drops any
event failing the OR of all configured chains — correct for the data skim, but it
would trigger-bias the MC and destroy the reco-efficiency and MC trigger-efficiency
denominators. In MC the decision is only *recorded*; any trigger requirement is a
downstream (NTupleProcessing/RDF) choice.

Centrality calibration (`Module_EventShape.cxx`, as of 2026-04): Run-3 years
2023/24/25/26 all map to the PbPb2023 FCal-ET thresholds. Update the switch
when per-year calibrations are finalised.


### Sync `scripts/TrigRates_CA.py` → run dirs

`scripts/TrigRates_CA.py` is the canonical copy for the data-skim run modes
(`hi*`, `pp*`, `ppmcfullsim2024`). After every change:

```bash
for d in run_23hi run_24hi run_24pp run_25hi run_26hi run_pythia_fullsim; do
  cp scripts/TrigRates_CA.py $d/TrigRates_CA.py
done
```

`run_pythia_fullsim_HIJING_overlay/` has its own specialization and should be
synced manually when shared config (triggers, GRL paths, muon-tool settings)
changes.


## Workflow

### Local test (one AOD, 20–100 events)

```bash
cd run_<dir>/
source ../setup_25.sh
athena.py TrigRates_CA.py --evtMax=20
```

Output: `myfile.root` (TTree `HeavyIonD3PD`). Default `m_EvtMax = 1000` if
`--evtMax` is omitted. If `athena.py` isn't found, source of `setup_25.sh`
failed silently — re-run without piping its output (see Pitfalls).

### Grid submission

```bash
cd run_<dir>/
source ../setup_25.sh && lsetup panda
voms-proxy-init -voms atlas        # if proxy expired
bash grid_sub.sh                   # submits one pathena task per line
```

Bump the `.v<N>.` tag in `grid_sub.sh` before every resubmission; task names
are immutable and reusing a tag fails at submission.

Monitor:
- `pbook` (interactive)
- BigPanDA web UI: <https://bigpanda.cern.ch/?user=yuhang>


## Output conventions

### Dataset naming

```
user.yuhang.<type>.<sample>.<campaign>.v<N>.part<K>.
```
Trailing dot is required by pathena (it appends a 10-char hash).

### NTUP file naming (`TRIGRATES_OUTPUT_FILE`)

The `THistSvc` output filename in `TrigRates_CA.py` is (in the HIJING-overlay
run dir) taken from `TRIGRATES_OUTPUT_FILE`, defaulting to `myfile.root` for
local tests. In `grid_sub.sh`, both the env var and `--extOutFile` are set to
the same sample-specific name so that pathena picks up the produced file:

```bash
pathena --trf "TRIGRATES_RUNMODE=... TRIGRATES_OUTPUT_FILE=${fname} athena.py TrigRates_CA.py --filesInput=%IN --evtMax=%MAXEVENTS" \
        --inDS ... --outDS ... --extOutFile "${fname}" --mergeOutput ...
```

`scripts/TrigRates_CA.py` currently hardcodes `myfile.root`. Standard
data-skim run dirs therefore produce `myfile.root` inside their output
datasets (downloaded files land as
`user.yuhang.<...>._EXT0.myfile.root`).


## Skim provenance — which code produced which data NTUP

What goes into a skimmed data file is fully determined by three tracked files at one
commit: `scripts/TrigRates_CA.py` (CA config: GRL, trigger list, muon tools + working
points, event/muon cuts, stored branches), `source/HFtrigValidation/` (the `TrigRates`
algorithm) and `scripts/grid_sub.sh` (pathena submission template). The `run_*/`
directories are gitignored working copies: their `TrigRates_CA.py` equals `scripts/`
except for the local-test `InputFile` path, and their `grid_sub*.sh` differ from the
template only in `--inDsTxt/--outDS/--excludedSite` bookkeeping and the GRL passed via
`--extFile` (the GRL XMLs are tracked in `xmls/`). The input AOD dataset lists actually
submitted (`--inDsTxt`, full-year + per-part) and the file-level `--inputFileList`s of the
recovery parts are tracked in `datasetnames/may2026_skim/` and `datasetnames/sep2026_skim/`
(copies of the gitignored `run_*/` originals). The merged local files and the
Rucio output datasets they came from are listed in
`~/usatlasdata/dimuon_data/data-merging-record.txt`; the task IDs are in
`~/usatlasdata/dimuon_data/{may2026_skim,sep2026_pbpb26_skim,sep2026_may26_recovery}.txt`.

| data | run mode | local merged files | outDS campaign | submitted | release | code (commit of this repo) |
|---|---|---|---|---|---|---|
| Pb+Pb 2023 | `hi2023` | `pbpb_2023/data_pbpb23_part1-4` | `PbPb2023data.May2026.v1/v2` | 2026-05-13 | AthAnalysis 25.2.89 | `fe3b18b` |
| Pb+Pb 2024 | `hi2024` | `pbpb_2024/data_pbpb24_part1-2` | `PbPb2024data.May2026.v1` | 2026-05-13 | 25.2.89 | `fe3b18b` |
| Pb+Pb 2025 | `hi2025` | `pbpb_2025/data_pbpb25_part1-6` | `PbPb2025data.May2026.v1` | 2026-05-13 | 25.2.89 | `fe3b18b` |
| pp 2024 | `pp2024` | `pp_2024/data_pp24_part1-12` | `pp2024data.May2026.v1` | 2026-05-13 | 25.2.89 | `fe3b18b` |
| Pb+Pb 2026 parts 1-4 | `hi2026` | `pbpb_2026/data_pbpb26_part1-4` | `PbPb2026data.Sep2026.v1/v2` | 2026-09-10/11 | 25.2.90 | `a341dcc` |
| Pb+Pb 2026 part 5 (v3) + part 6 (recovery) | `hi2026` | `pbpb_2026/data_pbpb26_part5-6` | `PbPb2026data.Sep2026.v3/v2` | 2026-09-13/14 | 25.2.90 | `cbc700a` |
| Pb+Pb 2026 part 7 (recovery) | `hi2026` | `pbpb_2026/data_pbpb26_part7` | `PbPb2026data.Sep2026.v2` | 2026-09-15 | 25.2.90 | `fe04e1f` |
| May-2026 recovery parts: Pb+Pb23 p5, Pb+Pb25 p7, pp24 p13 | `hi2023`/`hi2025`/`pp2024` | `data_pbpb23_part5`, `data_pbpb25_part7`, `data_pp24_part13` | `*.Sep2026.v1` | 2026-09-15 | 25.2.89 | `fe04e1f` |
| Pb+Pb23 p6: lost events of 463315/462759 | `hi2023` | `data_pbpb23_part6` (re-skim minus events already in part2/3; `SkimCode/scripts/make_pbpb23_part6.C`) | `PbPb2023data.Oct2026.v1.rerun463315_462759` | 2026-10-12 | 25.2.89 | `fe04e1f` |
| pp 2024 JET-triggered (`pp2024jet`, ≥2 μ) | `pp2024jet` | `pp_2024_jettrig/data_pp24jet_part1-4` (part 3 + recovery of 201 orphaned 488534 AODs) | `pp2024jetdata.Dec2026.v2` (+ `.v2.part3recov`) | 2026-12-10 / 12-16 | 25.2.89 | `f15fb79` |

`fe3b18b` (2026-05-14) is the May-2026 configuration synced back from the run dirs
(`m_EvtMax = -1`); `source/` had last changed at `b01ce6e` (2026-05-04). The Sep-2026
commits after `a341dcc` change only the handling of events whose ZDC/RPD aux data is
absent (`cbc700a`: guard optional RPD reads; `fe04e1f`: skip such events, never throw);
on events with complete ZDC data the output is branch-for-branch identical to `fe3b18b`
(verified on 2025 data, 169/169 branches), so the May-2026 and Sep-2026 parts of one year
can be used together. The stored branches are documented in "Output branch reference"
below; the physics selection applied at skim level is in `scripts/TrigRates_CA.py`
(search `TRIGRATES_RUNMODE`) and `source/HFtrigValidation/src/TrigRates.cxx`.


## Output branch reference

### `StoreTracks` bitmap (`alg.StoreTracks`)

| Value     | Branches stored |
|-----------|-----------------|
| `0`       | nothing |
| `1`       | `trk_numqual[8]` only — per-event track counts for all / PPMinBias / HILoose / HITight, with and without pt > 400 MeV cut |
| `1+2`     | + per-track vectors: `trk_pt`, `trk_eta`, `trk_phi`, `trk_charge`, `trk_qual` |
| `1+2+4`   | + hit details: `trk_d0`, `trk_z0_wrtPV`, pixel/SCT hits, chi² |
| `1+2+4+8` | + truth links (MC only): `trk_truth_index`, `trk_truth_prob` |

Current setting: `StoreTracks = 1` in all run modes.

`trk_numqual` layout: `[0–3]` with pt > 400 MeV (all / PPMinBias / HILoose /
HITight); `[4–7]` no pt cut.

### `StoreZdc` bitmap (`alg.StoreZdc`)

| Value | Branches stored |
|-------|-----------------|
| `0`   | ZDC disabled |
| `1`   | Basic: `zdc_ZdcAmp[2]`, `zdc_ZdcAmpErr[2]`, `zdc_ZdcEnergy[2]`, `zdc_ZdcEnergyErr[2]`, `zdc_ZdcTime[2]`, `zdc_ZdcStatus[2]`, `zdc_ZdcModuleMask`, `zdc_ZdcModulePreSampleAmp[2][4]` |
| `1+2` | + RPD / centroid: `zdc_RpdSubAmpSum[2]`, `zdc_xDetCentroid[2]`, `zdc_yDetCentroid[2]`, `zdc_xCentroid[2]`, `zdc_yCentroid[2]`, `zdc_xDetCentroidUnsub[2]`, `zdc_yDetCentroidUnsub[2]`, `zdc_xDetRowCentroidStdev[2]`, `zdc_yDetColCentroidStdev[2]`, `zdc_reactionPlaneAngle[2]`, `zdc_cosDeltaReactionPlaneAngle`, `zdc_centroidStatus[2]` |

Array index: `[0]` = **C**-side (`zdcSide < 0`), `[1]` = **A**-side (`zdcSide > 0`) —
`iside = (zdcSide > 0) ? 1 : 0` in `ProcessZdc()`, matching the project convention
(`FCal_Et_P` = A, `FCal_Et_N` = C).

**ZDC data-quality policy (since 2026-09-15, tracking doc D9):** an event whose *required*
ZDC data is absent is **not written**. With `StoreZdc = 1` that means: `ZdcSums` must carry
both sides, each with `CalibEnergy`, `CalibEnergyErr`, `UncalibSum`, `UncalibSumErr`,
`AverageTime`, `Status`, `ModuleMask`; `ZdcModules` must carry all 8 modules, each with
`PreSampleAmp`. Anything missing → the event is skipped (never thrown on), counted by
`(run, LB)`, and a per-LB table is printed as a `WARNING` at `finalize()`. Rationale: the
downstream PbPb event selection reads `zdc_ZdcEnergy`/`ZdcTime`/`PreSampleAmp` directly and
never checks `zdc_ZdcStatus`, so a zero-filled event would *pass* every ZDC cut. Observed in
`data26_hi` run 522200 LB 250: 3.8 % of events lack every ZDC aux item on both sides while
the container is present — a per-event reconstruction failure. RPD quantities (bit 2) are
never read unless bit 2 is set. A missing *container* (`ZdcSums`/`ZdcModules` absent
entirely) is still a hard failure — that is a configuration/input error, not an event
condition.

Current setting:
- HI data modes (`hi2023/24/25/26`): `StoreZdc = 1`.
- pp modes and Pythia fullsim: `StoreZdc = 0`.
- HIJING-overlay MC: `StoreZdc = 0` — the overlay AOD has no
  `ZdcSums`/`ZdcModules` containers even though `is_HION = True`.

### `StoreEventInfo` bitmap

Flag `& 1` always writes `RunNumber / lbn / bcid / eventNumber / (Act|Avg)IntPerXing`. Flag `& 4` additionally writes `NumTrackNoCuts`, `NumTrackPPMinBias`, `NumTrackHILoose`, `NumTrackHITight`, `FCalET_aux`, `FCalETP_aux`, `FCalETN_aux` — **but** those auxdata entries come from a private derivation and don't exist on production AODs. Leave `StoreEventInfo = 1` unless you know you're reading a derivation that has them.


## Non-obvious details

- **HIJING-overlay MC has no ZDC containers.** The reco chain skips ZDC
  digitization. `StoreZdc = 1` will fail with
  `No valid proxy for object ZdcSums`. The overlay-specific config forces
  `StoreZdc = 0`.
- **Run-3 centrality uses 2023 bins for all years.** See
  `Module_EventShape.cxx` — the year switch falls through for 2023–2026.
  Events in a mode without a year case (e.g. pp-only MC with
  `RunYear = 0`) get the default sentinel and should be treated as
  unreliable centrality.
- **`--nGBPerJob MAX` is mandatory for large PbPb AOD tasks.** Without it
  PanDA assumes local staging (~490 GB scratch/job for 60 × ~8 GB files) and
  no site qualifies. `MAX` enables XRootD remote-read brokerage; only
  output + workdir disk is required (~50 GB).
- **`HLT_MuonsCB_RoI` is required whenever `UseTrigger` is on.**
  `TrigRates::ProcessMuons` (`TrigRates.cxx:1159`) hard-fails if the key is set
  but the container is absent, so the key is gated on `use_trigger`, not on
  `is_MC`. The Run-3 fullsim/overlay AODs (r16578 / r17618 / r17662) *do* contain
  `HLT_MuonsCB_RoI` and `HLT_MuonsCB_FS` — the old "data-only" note applied to MC
  produced before trigger simulation was enabled. (`HLTMuonsFSKey` is a dead
  property: `Module_TrigMuonMatching.cxx:256` hardcodes the `HLT_MuonsCB_FS` string.)
- **`asetup` must run in the same shell that later calls `athena.py`.**
  Piping its output (e.g. `source foo.sh | tail -3`) puts `source` in a
  subshell — env changes never reach the caller. Use
  `source foo.sh > /tmp/log 2>&1` instead, then inspect the log.


## External resources

- **BigPanDA** (no auth for JSON API):
  - Task info: `https://bigpanda.cern.ch/task/<tid>/?json`
  - Failed jobs: `https://bigpanda.cern.ch/jobs/?jeditaskid=<tid>&jobstatus=failed&json&limit=2000`
  - User dashboard: <https://bigpanda.cern.ch/?user=yuhang>
- **Rucio scopes**:
  - user outputs: `user.yuhang`
  - data inputs: `data23_hi`, `data24_hi`, `data25_hi`, `data24_5p36TeV`
  - MC inputs: `mc23_5p36TeV`, …
- **pathena client reference**:
  <https://panda-wms.readthedocs.io/en/latest/client/pathena.html>
  (full option list also via `pathena --help`).
- **ATLAS AnalysisRelease list**:
  <https://twiki.cern.ch/twiki/bin/viewauth/AtlasProtected/AnalysisRelease>


## Post-submission: monitoring, download, and merge

`scripts/grid_monitor.sh` automates the full post-submission pipeline:
check task status → download completed output → hadd → validate → update
the merging record. Designed to run unattended in a **tmux** session.

```bash
# In tmux on the submission node:
cd ~/usatlasdata
./grid_monitor.sh ~/usatlasdata/dimuon_data/may2026_skim.txt

# Custom check interval (default 5h):
./grid_monitor.sh -i 3 ~/usatlasdata/dimuon_data/may2026_skim.txt

# Or pass task IDs directly:
./grid_monitor.sh 50267206 50267236 50267371
```

The input file can be any text file containing 8-digit JEDI task IDs
(with optional `user.yuhang..._EXT0` outDS on the same line).  Comment
lines and decoration are ignored, so `may2026_skim.txt` works directly.

**What it does each cycle:**

1. Queries BigPanDA REST API (`/task/<tid>/?json`) for each pending task.
2. **done** or **finished** (≥90% file success): checks VOMS proxy →
   `rucio download` to the correct dataset directory (e.g. `pbpb_2023/`) →
   `hadd` → validates entry counts → appends to `data-merging-record.txt` →
   cleans up the downloaded subdirectory.
3. **broken / aborted / exhausted** or <90% success: logs to
   `grid_monitor_errors.log`, marks the task failed, continues with others.
4. **Still running**: skips, retries next cycle.
5. Exits when all tasks are resolved (completed or failed).

**Output files** (all in `~/usatlasdata/dimuon_data/`):

| File | Purpose |
|------|---------|
| `grid_monitor_status.log` | Progress log (timestamped) |
| `grid_monitor_errors.log` | Failed tasks and download/merge errors |
| `grid_monitor_state.txt`  | Persistent state (pending/completed/failed per task); survives script restart |
| `data-merging-record.txt` | Merged-file bookkeeping (appended by the script) |

**Modes** (`--mode`): `data` (default), `overlay` (HIJING-overlay MC), and
`fullsim_pp` (pp24-fullsim MC). The two MC modes write NTUPs flat into their
`DATA_BASE` (no `partN` subdirectories) and skip the chunked-hadd fallback and the
NTupleProcessing code auto-update; internally they share the `IS_MC_FLAT` flag.

**outDS → directory mapping** (automatic):

| outDS pattern | Target directory | Output name |
|---------------|-----------------|-------------|
| `PbPb2023data...partN._EXT0` | `pbpb_2023/` | `data_pbpb23_partN.root` |
| `PbPb2024data...partN._EXT0` | `pbpb_2024/` | `data_pbpb24_partN.root` |
| `PbPb2025data...partN._EXT0` | `pbpb_2025/` | `data_pbpb25_partN.root` |
| `PbPb2026data...partN._EXT0` | `pbpb_2026/` | `data_pbpb26_partN.root` |
| `pp2024data...partN._EXT0`   | `pp_2024/`   | `data_pp24_partN.root`   |
| `pp2024jetdata...partN._EXT0` | `pp_2024_jettrig/` | `data_pp24jet_partN.root` |
| `NTUP.Pythia_5p36TeV_<s>.FullSimPP24...._EXT0` | `pythia_fullsim_test_sample/` | `Pythia_5p36TeV_<s>.FullSimPP24.NTUP.root` |
| `NTUP.Pythia_5p36TeV_<s>.FullSimHIJINGOverlayPbPb<yy>.<cfg>...._EXT0` | `pythia_fullsim_hijing_overlay_test_sample/` | `Pythia_5p36TeV_<s>.FullSimHIJINGOverlayPbPb<yy>.<cfg>.NTUP.root` |

The MC file tag (`FullSim…`) may contain a dot (the overlay's `.<cfg>`), so the parser
delimits it by the trailing `<Month><Year>.v<n>._EXT0` version token, not by the next dot;
legacy `FullSimHIJINGOverlayPP24` datasets still map (to their old local name).

The pp24-fullsim family is submitted from **`run_pythia_fullsim/grid_sub.sh`**
(24 DSIDs = 4 isospin beams {pp,pn,np,nn} × 6 pTHat slices, 802758–802781, reco tag
r16578). Monitor it with `grid_monitor.sh --mode fullsim_pp <task ids>`.

**VOMS proxy:** The script checks proxy validity before each download.
If expired, it logs a message and skips the download (retries next cycle).
Renew from another session on the **same node**:

```bash
voms-proxy-init -voms atlas
```

The proxy file (`/tmp/x509up_u<uid>`) is shared across all sessions on
that node — the running script picks it up automatically.

**Prerequisites:** The script runs `source ~/setup.sh && lsetup rucio`
internally, providing ROOT (for hadd / entry counting) and rucio (for
download).


## Data-staging helpers (tape-only datasets)

If the Rucio query shows an input container has replicas only on tape
(common for older `data23_hi` reprocessings), use the helpers in `scripts/`
before submitting:

- `scripts/print_ds_size.sh` — list datasets with size (TB/GB/MB) for a
  given year/collision-type/stream. Copy into the target run dir and edit
  the filter.
- `scripts/add_replication_rule_data23.sh` — batched `rucio add-rule`
  commands to pull datasets to a SCRATCHDISK RSE. See the script header
  for the expected form.
- `scripts/useful_rucio_commands.txt` — grab-bag of common rucio
  invocations (list-rules, list-dataset-replicas, update-rule, quota
  checks).

Workflow sketch:
1. `rucio list-dataset-replicas <scope:container>` — check disk vs tape.
2. If disk-only: submit directly.
3. If partial or tape-only: add a replication rule to a SCRATCHDISK RSE
   with enough free quota, wait for OK, then submit. For stuck rules, a
   user can only edit `--source-replica-expression`; `--boost-rule` and
   `--priority` are privileged.


## Dataset inventory and partition plan — 2025 Pb+Pb HardProbes

**Source container:** `data25_hi.00512049.physics_HardProbes.merge.AOD.f1671_m2272`
**Query used:** `rucio list-dids "data25_hi:data25_hi.*physics_HardProbes.merge.AOD.f*" --filter type=DATASET`

### Per-dataset summary

| Run | f-tag | Files | Size (TB) | Events |
|-----|-------|------:|----------:|-------:|
| 510493 | f1655 | 177 | 1.7 | 913,064 |
| 510501 | f1655 | 653 | 4.6 | 2,380,959 |
| 510510 | f1655 | 1,452 | 16.4 | 8,208,685 |
| 510547 | f1655 | 1,281 | 13.5 | 6,826,787 |
| 510583 | f1655 | 1,077 | 11.0 | 5,541,343 |
| 510587 | f1658 | 1,899 | 20.5 | 10,772,329 |
| 510594 | f1658 | 1,045 | 11.3 | 5,951,748 |
| 510601 | f1658 | 104 | 0.4 | 244,062 |
| 510639 | f1658 | 4,373 | 47.1 | 24,671,037 |
| 510703 | f1658 | 5,850 | 65.2 | 33,617,500 |
| 510732 | f1658 | 1,951 | 22.6 | 11,672,220 |
| 510816 | f1658 | 5,863 | 65.7 | 34,138,968 |
| 510878 | f1661 | 6,401 | 72.6 | 37,713,469 |
| 510992 | f1661 | 3,080 | 34.7 | 18,041,617 |
| ~~511013~~ | f1661 | ~~1~~ | ~~0.004 GB~~ | ~~8~~ — **EXCLUDED** (empty run) |
| 511020 | f1661 | 4,211 | 46.5 | 24,251,231 |
| 511026 | f1661 | 4,338 | 48.0 | 25,066,852 |
| 511035 | f1661 | 4,032 | 43.7 | 22,827,689 |
| 511094 | f1661 | 1,933 | 21.8 | 11,362,830 |
| 511115 | f1661 | 2,635 | 28.7 | 14,989,285 |
| 511132 | f1661 | 456 | 5.0 | 2,628,288 |
| 511151 | f1668 | 3,632 | 41.1 | 21,378,815 |
| 511244 | f1668 | 3,907 | 43.2 | 22,538,346 |
| 511278 | f1668 | 3,738 | 41.4 | 21,576,139 |
| 511360 | f1668 | 13 | 0.1 | 30,842 |
| 511382 | f1668 | 391 | 4.4 | 2,292,474 |
| 511399 | f1668 | 2,184 | 24.6 | 12,808,315 |
| 511436 | f1668 | 4,782 | 53.1 | 27,695,803 |
| 511463 | f1668 | 4,579 | 50.9 | 26,524,848 |
| 511506 | f1668 | 4,794 | 53.1 | 27,687,139 |
| 511519 | f1668 | 4,044 | 44.9 | 23,378,777 |
| 511552 | f1668 | 4,425 | 48.3 | 25,117,779 |
| 511617 | f1668 | 2,182 | 24.8 | 12,913,701 |
| 511649 | f1668 | 102 | 1.1 | 567,288 |
| 511650 | f1668 | 1,440 | 16.2 | 8,135,377 |
| 511658 | f1671 | 4,798 | 51.7 | 27,424,097 |
| 511703 | f1674 | 76 | 0.7 | 411,890 |
| 511783 | f1671 | 4,342 | 48.1 | 25,288,410 |
| 511857 | f1671 | 5,026 | 55.3 | 29,109,824 |
| 511866 | f1671 | 4,915 | 53.9 | 28,416,691 |
| 511894 | f1671 | 4,555 | 50.1 | 26,424,662 |
| 511902 | f1671 | 5,319 | 58.7 | 30,938,864 |
| 511920 | f1671 | 4,733 | 52.3 | 27,549,147 |
| 511967 | f1671 | 5,286 | 58.2 | 30,689,624 |
| 511978 | f1671 | 4,335 | 47.8 | 25,158,610 |
| 512013 | f1671 | 5,008 | 58.3 | 29,376,001 |
| 512028 | f1671 | 1,001 | 11.2 | 5,911,121 |
| 512049 | f1671 | 1,110 | 12.6 | 6,646,963 |

**Totals (47 active datasets):** 143,528 files | 1587 TB | ~827.8 M events
**Average per file:** 11.3 GB | 5,768 events

### Partition plan (`--nGBPerJob MAX`, ≤500 jobs/task)

**Strategy:** sequential greedy grouping by run number. Each task targets
~30 k input files (≤500 jobs × ~60 files/job) to stay within the
~500-jobs/user-task PanDA practical guideline.

| Part | Datasets (runs) | Files | Jobs | Size (TB) | Events |
|------|-----------------|------:|-----:|----------:|-------:|
| 1 | 510493–510816 (12 ds) | 25,725 | 429 | 279.9 | 144.9 M |
| 2 | 510878–511132 (8 ds)  | 27,086 | 452 | 301.1 | 156.9 M |
| 3 | 511151–511506 (9 ds)  | 28,020 | 467 | 311.8 | 162.5 M |
| 4 | 511519–511857 (9 ds)  | 26,435 | 441 | 291.2 | 152.3 M |
| 5 | 511866–511978 (6 ds)  | 29,143 | 486 | 321.0 | 169.2 M |
| 6 | 512013–512049 (3 ds)  |  7,119 | 119 |  82.2 |  41.9 M |
| **Total** | **47 datasets** | **143,528** | **2,394** | **1587** | **827.8 M** |

Partition text files: `run_25hi/InDstxt_PbPb2025_5p36TeV_part{1..6}.txt`.
Submission script: `run_25hi/grid_sub.sh`.

### Notes on dataset scale (2025 vs 2024)

- 2024 PbPb HardProbes: ~41 datasets, processed in 3 tasks with `nFilesPerJob=60`.
- 2025 PbPb HardProbes: 47 active datasets, **requires 6 tasks** at the same
  per-job setting. The largest individual runs (510878, 510703, 510816) each
  have 5,800–6,400 files (~65–73 TB), comparable to the entire 2024 dataset.
- Run 511013 (1 file, 8 events) is excluded as an empty/corrupt run.

### Re-running with different `nFilesPerJob`

| `nFilesPerJob` | Total jobs | Tasks needed |
|---------------:|-----------:|-------------:|
| 30 | ~4,785 | ~10 |
| 40 | ~3,588 |  ~8 |
| 60 | ~2,394 |   6 |
| 100 | ~1,436 |  ~3 |

Alternative: `--nGBPerJob MAX` lets PanDA auto-size per site; most adaptive
but per-task job count is less predictable.


## Dataset inventory and partition plan — 2026 Pb+Pb HardProbes

**Query:** `rucio list-dids "data26_hi:data26_hi.*physics_HardProbes*AOD*" --filter type=DATASET`
→ 124 DIDs, **42 `merge.AOD`**. The CONTAINER query returns only `deriv.DAOD_HION5.*_p7386`
containers (plus one PhysCont and one `OpenEnded.AOD`) — **no `merge.AOD` container
exists**, so the DATASET query is the complete enumeration.

**Selection:** f-tags only. One x-tag rejected
(`data26_hi.00522056...merge.AOD.x973_m2281`; that run keeps its f1714 dataset). **No run
carries two f-tags**, so no "keep the latest f-tag" resolution was needed and no run can
be double-counted. 41 f-tag datasets in total; f1714 (13 runs), f1717 (2), f1720 (13),
f1723 (12), f1727 (1).

**GRL (skim record):** `xmls/physics_HI2026_50ns_noIBL.xml` — 35 runs, periods J+K, defect tag
`DetStatus-v144-pro58-01`, ignoring `PIXEL_PERFORMANCE_INTOLERABLE`,
`TRIG_HLT_IDT_BSPOT_INVALID_STATUS`, `ID_IBL_TRACKCOVERAGE_SEVERE`, `PIXEL_IBL_DISABLED`.
All 35 GRL runs have an AOD dataset. **Six AOD runs are not in the GRL and are excluded
from submission**: 522011, 522089, 522112, 522145, 522185 (the pre-GRL block at the start
of the year) and 523168 (an *interior* run that is also near-empty: 3 files / 17 905
events, the 2026 analogue of 2025's excluded run 511013). Excluding them costs 977 files /
8.7 TB / 4 562 969 events = 0.87 % of files, 0.63 % of events, and changes no physics —
`alg.UseGRL = True` means the skim drops every event of those runs anyway. They are parked
in `run_26hi/InDstxt_PbPb2026_5p36TeV_nonGRL.txt` so a reissued GRL can be served by
re-running just those.

**Updated GRL (2026-10-12):** `xmls/physics_HI2026_50ns_noIBL_updated.xml` (33 runs: minus 522384,
522408, 522336 LB 344–521, 522355 LB ≥ 448) is now the configured `hi2026` GRL and the analysis/lumi
GRL; the existing skim (old GRL) is a superset and the NTuple stage drops the removed runs/LBs
(plus the D8 runs 522200, 522041, TEMPORARY, not a GRL change). `run_26hi/grid_sub.sh` was
regenerated with it on 2026-10-13 (not submitted); `grid_sub_part*.sh` remain the submission record.

### Partition plan (`--nGBPerJob MAX`, ≤ ~500 jobs/task)

| Part | Runs | #ds | Files | Jobs @60 f/job | Size (TB) | Events |
|------|------|----:|------:|---------------:|----------:|-------:|
| 1 | 522041–522327 | 8 | 23,879 | 398 | 273.8 | 142.1 M |
| 2 | 522336–522518 | 7 | 23,559 | 393 | 298.1 | 157.6 M |
| 3 | 522541–522780 | 8 | 22,542 | 376 | 288.4 | 149.5 M |
| 4 | 522830–522998 | 6 | 20,965 | 350 | 266.3 | 138.2 M |
| 5 | 523023–523437 | 6 | 20,334 | 339 | 257.6 | 134.1 M |
| **Total** | **522041–523437** | **35** | **111,279** | **1,856** | **1,384.2** | **721.5 M** |

**Average per file: 12.41 GB / 6,468 events** — larger than 2025's 11.3 GB, so
`--nGBPerJob MAX` matters even more than last year (local staging would need ~745 GB/job).
Partition chosen by contiguous-by-run grouping minimising the largest part: K=4 → 486 jobs
in the biggest part, **K=5 → 398 (chosen**, ~100 jobs of headroom**)**, K=6 → 345.

**Replicas: 100 % disk, zero tape.** All 41 datasets have a complete disk replica; all are
complete at `CERN-PROD_DERIVED` and 13 are additionally complete at `BNL-OSG2_DATADISK`.
**No staging rule is needed** — unlike the older `data23_hi` reprocessings.

Partition files: `run_26hi/InDstxt_PbPb2026_5p36TeV_part{1..5}.txt`.
Submission script: `run_26hi/grid_sub.sh`, **generated** by `run_26hi/make_grid_sub.sh`
(regenerate rather than hand-edit, so the part count / outDS tags / run ranges stay in
lock-step with the partition files on disk). Submit from a shell set up with
`../setup_26.sh` so the tasks carry AthAnalysis 25.2.90.

Scale vs 2025: 87 % of the events (721 M vs 828 M) in 5 tasks instead of 6.


## Legacy R21 JO workflow

For legacy samples that still need R21 (`run_powheg_pp17fullsim/`, etc.):

```bash
setupATLAS -c centos7      # enter CentOS7 container
```

Inside the container:

```bash
export ATLAS_LOCAL_ROOT_BASE=/cvmfs/atlas.cern.ch/repo/ATLASLocalRootBase
source $ATLAS_LOCAL_ROOT_BASE/user/atlasLocalSetup.sh
cd build_21
acmSetup --sourcedir=../source AthAnalysis,21.2.200
cd ../run_powheg_pp17fullsim
cp ../scripts/TrigRates_JO.py ./TrigRates_JO.py
athena TrigRates_JO.py --evtMax=100
```

Legacy local scripts such as `TrigRates.py` are kept in some run dirs for
compatibility; new work should use `TrigRates_JO.py` (R21) or
`TrigRates_CA.py` (R25). Do not mix R21 and R25 setups in the same shell.
