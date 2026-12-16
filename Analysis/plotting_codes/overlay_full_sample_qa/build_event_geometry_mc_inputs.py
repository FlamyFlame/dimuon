#!/usr/bin/env python3
# Input list for fill_event_geometry.cxx (MC side): the raw overlay NTUP parts of EXACTLY the datasets the
# production NTP (set b0to12p) read, each tagged with its (slice, beam, z, b) config group.
# Tracking doc: docs/tracking/hijing_overlay_pbpb24_full_sample_ntp_qa.md (2026-11-16 event-geometry plan).
#
# Selection of datasets: groups present in the NTP's cfgset_counts; within a group the merging-record tids
# farmed on or before the NTP submission day (2026-11-12) whose summed entries EQUAL the NTP n_events of the
# group (throws otherwise -> no silent mismatch between the weight's N and the events read).
# Output lines: <xrootd path> <kin> <beam> <cfg_vtxz> <cfg_b>
# Run: python3 build_event_geometry_mc_inputs.py <out_list>
import glob, os, re, sys
import ROOT

MC_DIR = "/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_hijing_overlay_full_sample/"
NTP = MC_DIR + "muon_pairs_pythia_fullsim_hijing_overlay_pbpb24_no_data_resonance_cuts_cfgset_b0to12p.root"
NTP_DAY = "2026-11-12"   # LIVE-record NTPs only: the 2026-11-12 pass read the live record as of that day
KIN_LO = [8, 14, 24, 40, 70, 125]                                      # PythiaAlgCoreT kinRanges
BEAMS = ["pp", "pn", "np", "nn"]                                         # PythiaAlgCoreT beam_names
ZTAGS = ["vtxz-71_2mm", "vtxz-28_5mm", "vtxz-4_8mm", "vtxz18_9mm", "vtxz61_6mm"]   # FullSimSampleType.h
BTAGS = ["b0_5fm", "b5_9fm", "b9_12fm", "b12pfm"]                        # set b0to12p (b > 12 fm = the re-merged regenerated 12+, D25)
XRD = "root://dcgftp.usatlas.bnl.gov:1096/"

f = ROOT.TFile.Open(NTP)
t = f.Get("cfgset_counts")
nev = {}
for r in t:
    nev[(r.kin, r.beam, r.cfg_vtxz, r.cfg_b)] = r.n_events
# n_events excludes the second copies of duplicated Pythia events (dropped_pythia_duplicates; absent before 2026-11-24)
dropped = {}
td = f.Get("dropped_pythia_duplicates")
if td:
    for r in td:
        k = (r.kin, r.beam, r.cfg_vtxz, r.cfg_b)
        dropped[k] = dropped.get(k, 0) + 1
# which farm record the NTP read (stamp since 2026-11-25, D23): a FROZEN record is the exact input list -> no date filter
ui = f.Get("meta_tree_out").GetUserInfo().FindObject("overlay_farm_record")
RECORD = ui.GetTitle() if ui else "merging-record.txt"
DAY_CUT = NTP_DAY if RECORD == "merging-record.txt" else "9999-99-99"
f.Close()

rx = re.compile(r"^Pythia_5p36TeV_(pp|pn|np|nn)_hQCD_DiMu_pTH(\d+)_(\d+)\.FullSimHIJINGOverlayPbPb24\.(vtxz[-0-9_]+mm)_(b[0-9p_]+fm)\.tid(\d+)$")
rec = {}
for line in open(MC_DIR + RECORD):
    if not line.strip():
        continue
    cols = [c.strip() for c in line.split("|")]
    base = cols[0].replace(".NTUP.root", "")
    m = rx.match(base)
    if not m:
        raise RuntimeError("unparsable merging-record line: " + line)
    beam, lo, _, zt, bt, tid = m.groups()
    if bt not in BTAGS:
        continue
    key = (KIN_LO.index(int(lo)), BEAMS.index(beam), ZTAGS.index(zt), BTAGS.index(bt))
    rec.setdefault(key, []).append((base, cols[2], int(cols[3].split()[0])))

out, nfiles, nskip_new = [], 0, 0
for key, n in sorted(nev.items()):
    sel = [r for r in rec.get(key, []) if r[1] <= DAY_CUT]
    nskip_new += len(rec.get(key, [])) - len(sel)
    tot = sum(r[2] for r in sel)
    if tot - dropped.get(key, 0) != n:
        raise RuntimeError(f"group {key}: record entries {tot} (tids {[r[0][-12:] for r in sel]}) != NTP n_events {n}")
    for base, _, _ in sel:
        for p in sorted(glob.glob(MC_DIR + base + ".NTUP.part*.root")):
            tgt = os.readlink(p)
            if not tgt.lstrip("/").startswith("pnfs/"):
                raise RuntimeError("symlink target not /pnfs: " + p)
            out.append(f"{XRD}{tgt} {key[0]} {key[1]} {key[2]} {key[3]}")
            nfiles += 1
extra = sorted(set(rec) - set(nev))
print(f"record {RECORD}; {len(nev)} NTP groups, {nfiles} files; record tids after {DAY_CUT} skipped: {nskip_new}; "
      f"record groups not in the NTP (skipped): {len(extra)}")
open(sys.argv[1], "w").write("\n".join(out) + "\n")
