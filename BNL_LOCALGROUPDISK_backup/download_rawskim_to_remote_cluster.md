# Download the dimuon raw-skim NTUPs from BNL LOCALGROUPDISK to this cluster

Instructions for a Claude agent running on the group cluster (not BNL SDCC). State as of 2026-12-11.

## Goal

Copy the ATLAS Run-3 dimuon **raw-skim NTUPs** (one ROOT file per "part", tree `HeavyIonD3PD`) for
Pb+Pb 2023, 2024, 2025, 2026 and pp 2024 (5.36 TeV) onto this cluster, complete and checksum-verified,
in this layout (same as the BNL layout, so the analysis code finds the files by name):

```
<DEST>/pbpb_2023/data_pbpb23_part{1..6}.root
<DEST>/pbpb_2024/data_pbpb24_part{1,2}.root
<DEST>/pbpb_2025/data_pbpb25_part{1..7}.root
<DEST>/pbpb_2026/data_pbpb26_part{1..7}.root
<DEST>/pp_2024/data_pp24_part{1..13}.root
```

Ask the user for `<DEST>` if it was not given. Keep the filenames unchanged, except for the pp24 part3
swap described below.

## Where the files are

Rucio scope `user.yuhang`, RSE `BNL-OSG2_LOCALGROUPDISK`, one dataset per sample. Every dataset's
rule is in state OK on LGD. The total is about 1.31 TB, of which 1.25 TB is needed.

| Rucio dataset | Files | Size | Download to |
|---|---|---|---|
| `user.yuhang:dimuon_rawskim_pbpb23` | part1–6 | 137.0 GB | `pbpb_2023/` |
| `user.yuhang:dimuon_rawskim_pbpb24` | part1–2 | 107.2 GB | `pbpb_2024/` |
| `user.yuhang:dimuon_rawskim_pbpb25` | part1–7 | 264.5 GB | `pbpb_2025/` |
| `user.yuhang:dimuon_rawskim_pbpb26` | part1–7 | 274.3 GB | `pbpb_2026/` |
| `user.yuhang:dimuon_rawskim_pp24`   | part1–13 | 469.8 GB | `pp_2024/` (part3 inside is WRONG, see below) |
| `user.yuhang:dimuon_rawskim_pp24_fix488239` | `data_pp24_part3_fix488239.root` | 55.4 GB | `pp_2024/`, then rename |

### Gotcha: pp24 part3 exists in two versions on LGD

`data_pp24_part3.root` in `dimuon_rawskim_pp24` contains **every event of run 488239 twice**: two AOD
processings, f1529 and f1532, were both skimmed. Rucio file names cannot be overwritten, so the
corrected file (f1532 block removed, 74 950 303 entries) was uploaded as
`data_pp24_part3_fix488239.root` in its own dataset. After both downloads:

```bash
cd "$DEST/pp_2024"
mv data_pp24_part3.root              data_pp24_part3.LGD_DUPLICATED_488239.root   # or delete it
mv data_pp24_part3_fix488239.root    data_pp24_part3.root
```

The duplicated file must never sit under a name that matches the `data_pp24_part*.root` glob that
the analysis code uses (`*.LGD_DUPLICATED_*` does not match). To save 60 GB, download
`dimuon_rawskim_pp24` file by file and skip its part3.

## Prerequisites (check before downloading)

- **Grid identity:** a valid ATLAS grid certificate in `~/.globus/` on this cluster. Proxy:
  `voms-proxy-init -voms atlas -valid 96:00`. The proxy passphrase prompt is interactive: **ask the user
  to type it; never handle the passphrase yourself.** Check with `voms-proxy-info -all`.
- **Rucio client:** the simplest route is CVMFS:
  ```bash
  export ATLAS_LOCAL_ROOT_BASE=/cvmfs/atlas.cern.ch/repo/ATLASLocalRootBase
  source $ATLAS_LOCAL_ROOT_BASE/user/atlasLocalSetup.sh --quiet
  lsetup rucio
  export RUCIO_ACCOUNT=yuhang      # use your own account if the certificate is not yuhang's
  rucio whoami                     # must print status ACTIVE
  ```
  - In a non-interactive shell, run these lines directly. **Do not pipe `source ... | tail`**: a pipe
    runs `source` in a subshell, `lsetup` is then undefined, and the only symptom is
    `rucio: command not found`.
  - ATLAS setup scripts reference unbound variables. Under `set -u` they kill the shell with no
    message, so use `set +u` around them.
  - Reading another user's `user.*` scope needs no special permission. Any ATLAS account can download it.
  - If there is no CVMFS, ask the user. Do not `pip install` a Rucio client without permission.
- **Disk:** about 1.3 TB free on `<DEST>`. Check free space and quota first. Files reach 89 GB each,
  so the filesystem must handle large files. Do not download into a home area with a small quota.

## Download

Run it under `tmux` or `nohup` so it survives the chat closing, with a log per dataset:

```bash
dl() {  # $1 = dataset key, $2 = target subdir
  mkdir -p "$DEST/$2"
  rucio download --rses BNL-OSG2_LOCALGROUPDISK --no-subdir --dir "$DEST/$2" \
        --transfer-timeout 7200 "user.yuhang:dimuon_rawskim_$1" > "$DEST/dl_$1.log" 2>&1
  echo "EXIT $1 $?" >> "$DEST/dl_$1.log"
}
dl pbpb23           pbpb_2023
dl pbpb24           pbpb_2024
dl pbpb25           pbpb_2025
dl pbpb26           pbpb_2026
dl pp24             pp_2024
dl pp24_fix488239   pp_2024
# then the pp24 part3 rename above
```

Notes:
- These flags were checked with rucio-clients 35.6.0. Newer clients also have `rucio did download`,
  and flag names can differ between versions, so check `rucio download --help`. `--no-subdir` puts the
  files straight into the target directory; without it Rucio adds a scope/dataset subdirectory.
- `--transfer-timeout` is needed because the default can be shorter than the time to move an 89 GB file.
- Rucio verifies the adler32 checksum of every file. If you run it again, it skips files that are already
  complete and fetches only the missing or failed ones, so rerunning is the retry.
- Pick the protocol only if the default fails: root:// (BNL door currently on **port 1096**; it was 1094
  earlier in 2026) or davs/https (port 443) through the site firewall. Diagnose with
  `rucio list-file-replicas --pfns user.yuhang:dimuon_rawskim_pbpb24`.
- **Waiting:** keep exactly one wake mechanism alive. Either the harness owns the process (it notifies
  on exit), or a waiter polls the logs for the `EXIT` lines. **Never wait with `pgrep -f <name>`**: the
  pattern matches the waiter's own command line, so it waits forever.

## Rules: read-only on the Rucio side

- Run only `download`, `list-*` and `whoami`. **Never** `add-rule`, `delete-rule`, `update-rule`, `erase`,
  `detach` or `upload` on these datasets. In particular, `update-rule --lifetime 0` means "expire now"
  and would delete the only LGD replica.
- Do not touch anything at BNL.

## Verify (required before reporting done)

1. Every `dl_*.log` ends with `EXIT <key> 0`. Rerun `dl` for any that does not.
2. File count and size match `rucio list-files user.yuhang:dimuon_rawskim_<key>`. Expected adler32 values
   are below. Rucio already checked them; use these for an independent check with `xrdadler32 <file>`,
   **one file per call**, since it silently ignores extra arguments.

   | file | adler32 | | file | adler32 |
   |---|---|---|---|---|
   | data_pbpb23_part1 | af9044c2 | | data_pp24_part1  | 0572400c |
   | data_pbpb23_part2 | 029bb962 | | data_pp24_part2  | 20493fd5 |
   | data_pbpb23_part3 | 22cdf0b3 | | **data_pp24_part3 (= `_fix488239`, correct)** | **5fde315f** |
   | data_pbpb23_part4 | 3716ca55 | | data_pp24_part3 LGD duplicated (do not use) | edbf8433 |
   | data_pbpb23_part5 | 87eef5c5 | | data_pp24_part4  | 976fe207 |
   | data_pbpb23_part6 | aa14aeab | | data_pp24_part5  | 6b6d0f68 |
   | data_pbpb24_part1 | 9f9043ed | | data_pp24_part6  | 57e363e3 |
   | data_pbpb24_part2 | 0fe4cf8c | | data_pp24_part7  | f9756b4b |
   | data_pbpb25_part1 | e755765b | | data_pp24_part8  | 21c20939 |
   | data_pbpb25_part2 | 07fb7b33 | | data_pp24_part9  | 16f47cd7 |
   | data_pbpb25_part3 | 3fef72cb | | data_pp24_part10 | c6072bdb |
   | data_pbpb25_part4 | 7570a79a | | data_pp24_part11 | dfe72226 |
   | data_pbpb25_part5 | f2c6f2e3 | | data_pp24_part12 | 60cd4b23 |
   | data_pbpb25_part6 | cfa234b1 | | data_pp24_part13 | 5d0a4a8f |
   | data_pbpb25_part7 | 924a92ec | | | |
   | data_pbpb26_part1 | e68ffe3d | | data_pbpb26_part5 | 221b8891 |
   | data_pbpb26_part2 | 616c3e24 | | data_pbpb26_part6 | 559f4e4b |
   | data_pbpb26_part3 | f48fa49e | | data_pbpb26_part7 | 206ed771 |
   | data_pbpb26_part4 | 790c2663 | | | |

3. Each file opens in ROOT and has a non-empty `HeavyIonD3PD` tree:
   `root -l -b -q -e 'TFile f("X.root"); auto t=(TTree*)f.Get("HeavyIonD3PD"); printf("%lld\n", t?t->GetEntries():-1LL);' || true`.
   The `|| true` is needed because `root -q` exits with the value of the last expression, which here is
   printf's character count, and a nonzero exit is fatal under `set -e`.
   `pp_2024/data_pp24_part3.root` must have exactly **74 950 303** entries; otherwise it is the
   duplicated version.
4. Report a table to the user: file, size, entries, OK/FAIL.

## Background (no action needed)

- `data_pbpb23_part6.root` is a recovery part added 2026-10-13. It holds events that a grid merge step had
  silently dropped from part3 (runs 463315 and 462759), and contains no events that are also in
  part1–5. It adds to part1–5 and replaces nothing.
- Pb+Pb 2026 and the two pieces above were uploaded to LGD on 2026-12-11 (rules OK, sizes equal to the
  BNL originals, adler32 spot-checked against the local files).
