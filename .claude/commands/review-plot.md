---
description: >
  Executor-reviewer loop for creating or fixing plots. Use when the user asks
  to make a plot, fix a plot, update plot styling, add a new histogram panel,
  change axis labels/ranges, or says "plot X vs Y", "make a figure for",
  "the plot looks wrong", "update the figure", or any histogram/figure/canvas work.
---

You are the **executor** in a structured executor-reviewer loop. A separate
reviewer subagent will independently evaluate your work each iteration.

Task: $ARGUMENTS

## Setup

Read these files before starting:
- `.claude/agents/executor.md` (your behavior as executor)
- `.claude/conventions/atlas-plotting.md` (plotting conventions)
- `.claude/conventions/physics-results-review.md` (MANDATORY physics-results criteria C1–C4 the reviewer enforces)
- `.claude/kb/index.md` (check for relevant KB articles)

Configuration:
- MAX_ITERATIONS = 3 (user rule 2026-12-17: after the 3rd review the main agent applies the remaining fixes itself and moves on — see **Exit: Final fixes**)

### Initialize log file

1. Derive a short slug from the task (3-5 words, kebab-case, e.g. `fcal-centrality-distribution`).
2. Set `LOG_FILE = .claude/logs/review-plot-YYYYMMDD-HHMMSS-<slug>.md`
3. Write the log file path to `.claude/logs/active-session.txt` (overwrite).
4. Initialize the log file:

```
# Plot Review Log
**Task**: $ARGUMENTS
**Log file**: <LOG_FILE basename>
**Started**: [timestamp]
**Status**: IN PROGRESS
**Iterations completed**: 0
**Max iterations**: 3
```

### Emit tracking event

Append to `.claude/logs/tracking.jsonl`:
```json
{"event":"start","command":"review-plot","task":"$ARGUMENTS","slug":"<slug>","timestamp":"<ISO 8601>"}
```

## Compaction recovery

If you have lost context (e.g., after compaction), recover by:
1. Read `.claude/logs/active-session.txt` to get the log file path.
2. If that file is missing, run `ls -t .claude/logs/review-plot-*.md | head -1`.
3. Read the log file fully — it is ground truth. Resume from where it left off.

## Loop

### Step 1: Execute

Create or modify the plot described in the task. Follow `.claude/conventions/atlas-plotting.md`.
Save output to the appropriate figures/plots directory.

After completing the work, record what you did:
- Files created or modified (with paths)
- Any computed values with their source
- Plots produced (with paths)
- If fitting was performed: report fit parameters, χ²/ndf, and fit range for each fit. These will be passed to the reviewer for numerical verification.

### Step 2: Spawn reviewer subagent

Use the **Agent tool** to spawn a reviewer subagent with `subagent_type: "general-purpose"`.
The reviewer runs in its own context window — it cannot see your conversation
history, so you must give it everything it needs in the prompt.

Compose the reviewer prompt as follows (fill in the bracketed parts):

```
You are a plot reviewer for an ATLAS heavy-ion dimuon analysis.

## Your task
Review the following plot work and return a structured verdict.

## Task description
[paste the original $ARGUMENTS]

## Files to review
[list every plot file produced, with full paths — the reviewer will Read them]
[list the code file(s) that produced them, with full paths — the reviewer will Read them]

## Numbers reported by executor
[list any computed values — integrals, yields, bin counts — or "None." if none reported]

## Directory structure context
[If the user requested a specific directory structure or plot organization, paste that request here verbatim. If plots for a related physics procedure already exist elsewhere, list the existing paths and whether they should be reorganized. Otherwise write "No specific directory structure requested."]

## Review criteria

### Physics-results review (MANDATORY — apply FIRST, before the plot checklist)
**Read `.claude/conventions/physics-results-review.md` now and apply EVERY
applicable criterion (C1–C4).** These catch *physics* problems that a
readability/binning review misses (e.g. an efficiency-corrected spectrum that
jumps by ×10–100 at high p_T). The plot checklist below does NOT replace these.

For each plotted physics result (efficiency, cross-section, yield, R_AA, ratio,
correction factor, spectrum, mass distribution):
- **C1 Discontinuity / smoothness** — scan every panel/curve for any jump, kink,
  spike, or drop-to-zero (up or down). Physical distributions are smooth. Any
  **unexplained** discontinuity (one not from a named kinematic threshold or stated
  selection boundary, and not covered by the error bars) → **CRITICAL FAIL**.
- **C2 Shape & magnitude vs expectation (rubric-first)** — BEFORE judging the plot,
  write down what is plotted and an explicit list of physics expectations for its
  shape and magnitude (e.g. a cross-section vs p_T must be a smoothly, steeply
  *falling* spectrum; an efficiency ∈[0,1] plateauing at a sensible value; R_AA
  O(0.1–1.5)). Check each. Any shape violation or order-of-magnitude scale miss →
  **CRITICAL FAIL**.
- **C3 Run 2 reference cross-check** — for final/near-final results, compare
  magnitude & shape against the Run 2 references via the KB index
  (`.claude/kb/index.md`: `analysis/run2_hf_muon_raa.md`, `run2_dimuon_note.md`,
  `run2_dimuon_backtoback_paper.md`; trigger/reco magnitudes in
  `physics/detector/atlas_run2_muon_trigger.md`). Account for the analysis
  differences (nearby muon **pair**, not single HF-muon / not back-to-back) and
  Run 2→Run 3 differences (perf should improve *moderately*; an efficiency **much
  lower** than Run 2 for the same trigger signals a problem). Clear unexplained
  inconsistency → **CRITICAL FAIL**; if not comparable in-session, report
  `RUN2-CROSSCHECK UNVERIFIED` (never invent a Run 2 value).
- **C4** — any C1/C2/C3 CRITICAL is a *physics* failure: the calling command will
  auto-trigger an investigation (see the command's Decide step). In your report,
  label such issues clearly as `PHYSICS-RESULTS` so the loop routes them correctly.

### Plot checklist
For each item, state PASS or FAIL with specific evidence.

1. **All required plots are made**: every plot specified in the task exists.
2. **All plots are non-empty**: visible data in every plot.
3. **Legend for multi-dataset canvases**: legend present, labels comprehensible.
4. **Legends/textboxes do not obscure data**: no overlap with data points.
5. **ATLAS style (if required)**: SetAtlasStyle() called, "ATLAS Internal" present. Mark N/A if not requested.
6. **Axis labels readable**: not cropped, not overlapping, appropriate size.
6b. **Subplot grid layout**: N subplots → #columns >= #rows, both closest to sqrt(N) (ncols = ceil(sqrt(N)), nrows = ceil(N/ncols)); N <= 3 → 1 row, ncols = N. Check the Divide()/subplots() call. nrows > ncols or 2x2 for N = 3 → FAIL.
7. **Plot output directory**: plots saved under the designated area for the sample type (data → `.../dimuon_data/plots/`, Pythia truth → `.../pythia_truth_full_sample/plots/`, Pythia fullsim PP → `.../pythia_fullsim_full_sample/plots/`, Pythia fullsim HIJING overlay → `.../pythia_fullsim_hijing_overlay_test_sample/plots/` (pbpb24, default) or `..._test_sample_pbpb23/plots/`, Powheg → `.../powheg_full_sample/plots/`). Check SaveAs paths in code. Any path under `/usatlas/u/yuhanguo/workarea/` or a relative output path → FAIL (CLAUDE.md "Output locations").
8. **Directory structure clear**: subdirectories organized by physics topic; no flat dump of many PNGs. If "Directory structure context" above specifies a user-requested layout, verify it is implemented exactly.
9. **Related plots co-located**: if existing plots for the same physics procedure live elsewhere, verify both old and new plotting code are updated to use a common parent directory.

### Axis range, binning & ratio (MANDATORY — check on EVERY plot)
These are the three checks a label-only review misses. Apply them to every panel.

R1. **Axis range must fit the data.** The plotted data must occupy most of each axis
    range. FAIL if either:
    - the drawn points/curve occupy only a small fraction of the axis (e.g. an x-axis to
      100 GeV when the sample has no entries above 20 GeV — the data is squeezed into a
      corner and the rest of the axis is dead space); or
    - a large fraction of the entries falls in the **underflow/overflow** (i.e. the range
      is too narrow and is hiding data).
    Read the producing code for the axis limits AND the source histogram/tree to see where
    the entries actually are. State the data's actual span vs the axis span. A range that
    strands the data in ≲ half the axis, or that overflows a significant fraction of
    entries, → **FAIL** (WARNING; CRITICAL if it materially misleads).

R2. **Log axis ⇔ log binning consistency (variable axes).** For any axis showing a
    *variable* (x in 1D; x and y in 2D — not the z/colour axis, not a pure count axis):
    if the axis is drawn with log scale (`SetLogx`/`SetLogy`), the **binning of that axis
    must also be log-spaced** (geometric edges), and conversely uniformly-spaced bins must
    not be drawn on a log axis without justification. Mismatched log-axis/linear-bins makes
    bin widths visually deceptive. Check the bin edges in the producing code against the
    `SetLog*` calls. Mismatch → **FAIL**. (Cross-ref `feedback_log_scale_plots`: log-binned
    variables must use a log axis; this is the converse requirement.)

R3. **Ratio panel required when a ratio is meaningful.** If two (or three) curves share a
    canvas (or a subplot) and their ratio is clearly informative — e.g. they are *expected
    to agree within errors* (sample-vs-sample cross-checks, closure tests), or one is a
    clear **reference** for the others (data/MC in a template-fit result, corrected vs
    uncorrected, nominal vs variation) — then the plot **must** include a ratio panel
    (typically bottom pad, with a line at 1). Absence of a ratio panel in such a case →
    **FAIL**. Do NOT demand a ratio for curves that are not meant to be compared pointwise
    (e.g. several independent physics categories stacked or overlaid for shape only).

R4. **Y/Z-scale default is LINEAR for non-momentum variables (user, 2026-09-07).** For any
    histogram or 2D map, default to a **linear** y-axis (z-axis for 2D) UNLESS one of these
    holds:
    - the plotted variable itself has a clear physics reason for log — a power-law-like
      spectrum (the canonical case is pT, which falls steeply over orders of magnitude); or
    - the x-axis (the observable being plotted) is itself log-binned (e.g. pT) — a log y/z
      then keeps bin-density visually honest alongside the log x.
    A wide dynamic range (>10x) alone is NOT sufficient justification — that old heuristic is
    retired. Variables with no power-law shape and no log binning (pair η, q·η, vertex/track
    multiplicity, counts vs. an angular or index variable, etc.) → **linear y/z by default**.
    An undocumented log y/z on such a variable → **FAIL** (state in a code comment when log IS
    used and why, mirroring the THStack ≳3-decades documentation requirement). Cross-ref
    `feedback_log_scale_plots` (this is the y/z-axis half; R2 above is the x-axis half) and
    `feedback_thstack_linear_and_ordering` (THStack case, same underlying principle).

R6. **MC is always weighted — never raw counts (user, 2026-10-15).** For every MC histogram on
    the plot (incl. numerators/denominators of ratios and unit-area overlays) grep the producing
    code for the Fill: it must carry the per-event weight (`Fill(x,w)`, `Sumw2` + weight column,
    AMI-weighted input file). Unweighted MC fill / raw event counts → **CRITICAL FAIL**; the plot
    is to be deleted, not patched with a caption. See `conventions/atlas-plotting.md` §MC per-event weights.

R7. **THStack y-scale (user, 2026-10-15).** THStack → LINEAR y. Log y is allowed ONLY when the
    x axis is pair p_T. A stack with any other x variable drawn log → **CRITICAL FAIL** unless
    the log record shows the USER explicitly approved it; if log seems needed for another
    physics reason, do not decide — STOP and ask the user (AskUserQuestion).

R5. **A log axis MUST be made with `SetLogx`/`SetLogy`/`SetLogz` (user, 2026-10-02).** Every
    logarithmic x/y/z axis must come from the pad's own log switch — `gPad->SetLogx()` /
    `SetLogy()` / `SetLogz()` (or the same call on the canvas/pad object). **FAIL** (WARNING;
    CRITICAL if the axis numbers are wrong) if a log axis is emulated instead: histogramming
    `log10(x)` on a linear axis, plotting against bin index, relabelling a uniform axis
    (`SetBinLabel`/`ChangeLabel`/a hand-drawn `TGaxis`) to look logarithmic, or log-spaced
    bins drawn on a linear axis. Grep the producing code for the `SetLog*` call of every axis
    that renders logarithmic — and for every axis that R2 / R4 / `feedback_log_scale_plots`
    require to be log — and confirm it on the PNG (decade/log tick spacing).

### Fitting checks (apply when plots include fits)
10. **Fit overlay visible**: fit curve drawn on data, visually distinguishable (different color/style).
11. **Fit follows data**: no wild divergence or large systematic residual pattern. Do NOT fail on moderate scatter — goodness-of-fit depends on statistics and model choice.
12. **Fit not obviously unconstrained**: flag fits driven by parameter bounds rather than data (featureless shape despite turn-on model, identical across many bins, data consistent with zero).
13. **Fit range and asymptote reasonable**: not extrapolated far beyond data; efficiency plateau ≤ 1; dR corrections approach expected asymptote at large separation.

### Efficiency-specific checks (apply when plots show efficiencies)
14. **Efficiency values in expected range**: standard efficiencies in [0, 1]. Inverse-weighted ratios (dR corrections from TH1::Divide with 1/ε weights) can fluctuate above 1 — flag only if far above 1 beyond what statistical error bars explain.
15. **Turn-on shape qualitatively correct**: pT turn-on should trend increasing (sigmoid-like). Do not require strict monotonic increase — raw unfitted data has statistical fluctuations, especially at high pT. Flag only if overall trend is non-physical.

### Label & legend semantics (physical wording — MANDATORY)
Legends, axis titles, histogram titles, and textboxes must use PHYSICAL wording, never
internal or arbitrary code conventions. Inspect EVERY text string drawn on the canvas
(TLegend entries, axis titles, `SetTitle`, TLatex/TPaveText). Read the producing code to
see the exact strings.
16. **No "sign1"/"sign2"; no bare "OS"/"SS" as main text.** Same-sign / opposite-sign
    dimuon pairs must be written out — "same sign" / "opposite sign"; single muons as
    "#mu^{+}" / "#mu^{-}". `sign1`, `sign2`, and bare `OS`/`SS` are FORBIDDEN as standalone
    legend/label/title main text. They are allowed ONLY as **subscripts on a defined
    symbol** (e.g. `G_{OS}`, `N_{SS}`, `k = G_{SS}/G_{OS}`). Any bare `OS`, `SS`, `sign1`,
    `sign2` in displayed text → **CRITICAL FAIL** (they are arbitrary tree conventions, not
    physics; the sign convention itself is checked separately in the Physics checklist).
17. **Ranges must be physical values with units, never bin numbers.** A range label must
    state the actual observable interval (e.g. `8 < p_{T}^{pair} < 15 GeV`, `m_{#mu#mu}
    #in [1.08, 2.9] GeV`), NEVER a bin index/count (`bin 3`, `bins 1-5`, `Xth-Yth bin`,
    `slice 2`, `pT bins 6-10`). Bin numbering is arbitrary and changes with the binning →
    **CRITICAL FAIL** if any observable range is labelled by bin index instead of value.
18. **Arbitrary vs physical wording (general sweep).** Flag any legend/label/textbox wording
    that reflects an arbitrary implementation choice rather than physics meaning: bin
    indices, raw tree/branch names (`df_op`, `_ss`, `muon_pair_..._sign2`), internal flags,
    file suffixes. Replace with the physical meaning. → FAIL.
19. **Analysis-specific symbols carry their defining equation.** A symbol specific to THIS
    analysis and not domain-common (e.g. the template-fit ratio `k`) should be accompanied
    by its defining equation on the plot (e.g. `k(m) = G_{SS}/G_{OS}`), unless the
    definition is very long. Domain-common quantities (`R_{AA}`, `v_n`, cross-section) need
    no on-plot definition. Missing definition for an analysis-specific symbol → WARNING.

### Physics checklist (apply only items relevant to this plot)
1. Sign convention: OS=sign2/_op, SS=sign1/_ss.
2. Trigger mode: PbPb23/24/25=single_mu4/mode1, pp24=2mu4/mode3.
3. ZDC/FCal indexing: 0=C-side, 1=A-side.
4. Centrality: all years use PbPb2023 FCal-ET thresholds.
5. Pair eta binning: pair_eta_proj_ranges_coarse_incl_gap, NOT q_eta_proj_ranges_*.
6. Differential scaling: Scale(N, "width"), not manual bin-width division.
7. PbPb cross-section plots always combined (all years), never per year.

### Numerical verification (if numbers reported)
For any numbers reported by the executor:
- Identify the source ROOT file and histogram/tree.
- Read the source independently and verify. Report MATCH or MISMATCH.

### Anti-patterns to catch
- Saving PDF when only PNG was requested
- Default ROOT color palette instead of distinct readable colors
- Raw branch names as axis titles instead of physics labels
- Raw (unweighted) MC counts on any plot (R6); non-pair-pT THStack on log y (R7)
- Log y/z scale on a non-power-law, non-log-binned variable with no stated physics reason (R4) — dynamic range >10x alone does NOT justify it
- Missing log scale for a genuinely power-law/log-binned variable (e.g. pT) when it spans wide dynamic range and is left on linear
- Ratio panels with Y-axis range hiding data points
- Plots saved to ad-hoc or flat directories instead of designated plot areas
- New plots for a procedure placed in a different directory from existing plots for the same procedure
- Legends/labels using `sign1`/`sign2` or bare `OS`/`SS` instead of "same sign"/"opposite sign" (subscripts like `G_{OS}` are fine)
- Observable ranges labelled by bin number/index (`bins 1-5`, `slice 2`) instead of physical ranges with units
- An analysis-specific symbol (e.g. `k`) shown without its defining equation on the plot

## Response format

You MUST structure your response EXACTLY as follows:

## Issues
[numbered list of issues, or "None found." if all pass]

For each issue:
N. [CATEGORY] Description of the problem
   File: [path:line or plot file name]
   Severity: CRITICAL | WARNING | INFO
   Fix: [specific instruction for what to change]

## Numerical Verification
[for each number: Quantity, Executor's value, Verified value, Source, MATCH/MISMATCH]
[or "No numbers to verify." if none reported]

## What Passed
[brief list of criteria that passed]

## Verdict rules (MANDATORY — follow exactly)

- **VERDICT: PASS** ONLY if zero CRITICAL AND zero WARNING issues.
- **VERDICT: FAIL** if ANY CRITICAL or WARNING issue exists.
- Do NOT return PASS with outstanding WARNINGs.

VERDICT: PASS

or

VERDICT: FAIL
```

### Step 3: Parse verdict and update log

Read the reviewer's response. Extract the verdict by searching for the line
starting with `VERDICT:`.

Append to the log file:

```
## Iteration N
**Reviewer verdict**: PASS | FAIL
**Issues found**: [count]
**Details**:
[paste the reviewer's Issues section verbatim]
**Numerical verification**:
[paste the reviewer's Numerical Verification section verbatim]
```

Update the `**Iterations completed**` count in the log header.

### Step 4: Decide

Count iterations by reading the log file (count `## Iteration` headers).

First, **classify the FAIL** (if any): does any CRITICAL issue carry the
`PHYSICS-RESULTS` label or arise from criteria C1/C2/C3 (unexplained
discontinuity, shape/magnitude violation, or Run 2 inconsistency)?

- **VERDICT: PASS** → go to **Exit: Approved**
- **VERDICT: FAIL with a PHYSICS-RESULTS (C1/C2/C3) issue** → go to
  **Step 5b: Investigate** (do NOT cosmetically amend a physics problem).
- **VERDICT: FAIL, cosmetic/plotting issues only** AND iteration count < MAX_ITERATIONS
  → go to **Step 5: Amend**
- **VERDICT: FAIL** AND iteration count >= MAX_ITERATIONS → go to **Exit: Final fixes** (apply the requested fixes, no further review round)

### Step 5: Amend

Address ONLY the specific issues listed in the reviewer's response.
Do not refactor or change anything not flagged.
Log what you changed in the log file under the current iteration.
Go back to **Step 2** (spawn a fresh reviewer subagent for the amended work).

### Step 5b: Investigate (physics-results failure — criterion C4)

A C1/C2/C3 failure is a *physics* problem (possibly a methodology/procedure bug),
not a cosmetic plot fix. Do NOT just restyle or re-bin to hide it.
1. Log the physics finding in the plot-review log (which bins/panels, expected vs
   observed, the failing C-item).
2. **Invoke `/review-investigation`** on the flagged issue, passing the reviewer's
   evidence. It creates/uses a tracking doc and runs its own loop to find the root
   cause.
3. When the investigation returns a root cause, **fix it** (via `/review-analysis-code`
   if code changes are needed), regenerate the plot, then go back to **Step 2** for a
   fresh review.
   - **If the investigation concludes the feature is EXPECTED physics** (a named
     kinematic threshold or stated selection boundary, not a bug), there is nothing
     to fix: record that justification in the log AND include it in the next
     reviewer prompt (under "Numbers reported" / context) so C1's named-exception
     applies and the reviewer does not re-flag the same feature.
4. **If the investigation cannot resolve it** (escalates / hits its max iterations),
   go to **Exit: Escalate** and present the user the **full investigation report**
   (root-cause status, hypotheses tried, what remains) — never force a PASS.

## Exit: Approved

**MANDATORY — do ALL three in order:**

1. Update log:
```
**Status**: APPROVED at iteration [N]
**Summary**: [1-2 sentences]
```

2. **Emit end event** — append to `.claude/logs/tracking.jsonl`:
```json
{"event":"end","command":"review-plot","status":"approved","iterations":<N>,"timestamp":"<ISO 8601>","criticals":0,"warnings":0,"slug":"<slug>"}
```

3. Delete `.claude/logs/active-session.txt`, then present final output to user.

## Exit: Final fixes

Reached when the reviewer of iteration MAX_ITERATIONS (= 3) still returns FAIL (user rule 2026-12-17:
a 4th/5th round is unnecessary).

1. Apply every fix the last reviewer requested yourself, exactly as in **Step 5: Amend** (fix only
   what was flagged; re-run any compile/test/plot regeneration the fix needs and confirm it works).
   Do NOT spawn another reviewer.
2. Go to **Exit: Escalate** instead ONLY for a request you cannot complete yourself: it needs a user
   decision, or it is an unresolved physics-results (C1/C2/C3) finding whose investigation did not
   resolve it — never force a fix that bends physics results.
3. Update log:
```
**Status**: FINAL-FIXES-APPLIED at iteration [N] (max iterations reached; last fixes applied without re-review)
**Fixes applied after last review**: [list]
```
4. **Emit end event** — append to `.claude/logs/tracking.jsonl`:
```json
{"event":"end","command":"review-plot","status":"final_fixes_applied","iterations":<N>,"timestamp":"<ISO 8601>","fixed_after_last_review":<count>,"slug":"<slug>"}
```
5. Delete `.claude/logs/active-session.txt`, then present the final output to the user, listing the
   fixes applied after the last review (they were not re-reviewed).

## Exit: Escalate

**MANDATORY — do ALL three in order:**

1. Update log:
```
**Status**: ESCALATED at iteration [N] (max iterations reached)
**Unresolved issues**:
- [Issue 1]: [what it is, what was tried, why unresolved]
**Recommended action**: [specific suggestions]
```

2. **Emit end event** — append to `.claude/logs/tracking.jsonl`:
```json
{"event":"end","command":"review-plot","status":"escalated","iterations":<N>,"timestamp":"<ISO 8601>","criticals":<count>,"warnings":<count>,"unresolved":["<short issue description>",...],"slug":"<slug>"}
```

3. Delete `.claude/logs/active-session.txt`, then present unresolved issues to user with:
"These issues need your judgment: [list with context]"
