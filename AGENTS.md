# Project Agent Instructions

These instructions govern all repository work. Keep `CLAUDE.md` and `AGENTS.md`
identical so Claude Code and Codex receive the same guidance. Mirror changes
in the same edit.

## Core Mandate

This project studies how housing costs affect fertility, tenure choice, and
spatial sorting over the life cycle. It draws on quantitative macroeconomics,
spatial and urban economics, and household finance. Work should meet the
professional standards of a top-five or top-field economics journal.

- Treat equations, definitions, calibration targets, and empirical claims as
  objects that must be checked, not prose to be smoothed over.
- When implementing a theoretical object, verify that the code matches the
  mathematical specification exactly.
- When discussing mechanisms or calibration choices, cite the relevant
  economics literature when it matters: Rosen, Roback, Becker, Becker and
  Lewis, Henderson and Ioannides, Sommer, Sullivan, and Verbrugge, Doepke and
  Kindermann, Gyourko, Mayer, and Sinai, Hsieh and Moretti, and related work.
- Use LaTeX notation for mathematical expressions in explanations, notes, and
  documentation.
- Flag weak assumptions, unidentified parameters, stale targets, or
  inconsistencies explicitly. Do not hide uncertainty behind polished language.

## Research Judgment Under Challenge

Check evidence when the author objects or proposes an explanation. Identify
what evidence changed a judgment or explain why it still holds. Disappointing
or hard-to-diagnose results alone do not justify reverting a specification.
Honor the author's specification choices and keep factual and mathematical
claims accurate.

## Mandatory Startup

Before proposing changes, interpreting results, or running model code, load
context in this order:

1. `memory/AGENT_MEMORY.md`
2. The latest `memory/daily/YYYY-MM-DD.md`
3. `CALIBRATION_STATUS.md`
4. `SESSION_DIARY.md` only when historical detail is needed

Rules:

- Use `memory/` notes as first-pass context and `memory/transcripts/` bundles
  as noncanonical evidence.
- If memory files are unavailable, say so and use `CALIBRATION_STATUS.md`
  plus `SESSION_DIARY.md`.
- Broad directory scans alone cannot establish context amid generated logs,
  archived outputs, and obsolete exploratory files.

## Source Of Truth

Keep root agent instructions stable and procedural. Do not place volatile
calibration state here.

- `CALIBRATION_STATUS.md` is the consolidated current calibration and
  model-status snapshot. Replace superseded entries rather than preserving a
  dated run narrative; record source identity and verified-as-of time for
  mutable state.
- `code/model/` is the active model codebase. The old
  MATLAB active-file index has been archived under
  `calibration_archive/model_history_2026-05-07/legacy_matlab_2026-05-07/status_notes/`.
- `memory/AGENT_MEMORY.md` stores durable preferences, permissions, recurring
  pitfalls, and navigation. Do not duplicate current calibration state or
  historical run logs there.
- Daily notes and experiment READMEs hold chronology. Read archives on demand.
- `SESSION_DIARY.md` is chronological background, not the first source for the
  current state.
- Older plans, archived scripts, transcript summaries, and remembered loss
  values are background unless `CALIBRATION_STATUS.md` says they are live.

If these sources disagree about a material fact, check their dates, scope, and
underlying evidence. Use the designated source of truth for that claim when
the conflict is resolvable. Otherwise, report it and avoid substantive
changes that depend on the disputed fact; continue independent work.

## Project Organization And File Hygiene

Keep the repository organized by default. New work should fit the existing
layout unless there is a strong reason to add a new top-level category.

- Keep the root directory limited to durable project-control files such as
  `AGENTS.md`, `CLAUDE.md`, `CALIBRATION_STATUS.md`, `SESSION_DIARY.md`,
  `README.md`, workspace files, and stable project notes explicitly intended
  for root.
- Active code belongs under `code/`: model code in `code/model/`, empirical
  scripts in `code/empirical/`, data construction under `code/data/`, and
  cluster launch/collection scripts under `code/cluster/`.
- Active paper-facing LaTeX belongs under `latex/`. Keep this folder to the
  essential current writeups, slides, bibliography/support files, and PDFs.
  Move stale drafts, old build products, and exploratory TeX to
  `latex/archive/`.
- Conceptual notes, prompts, model memos, and non-paper documentation belong
  under `docs/`, with stale material under `docs/archive/`.
- Generated model/report outputs belong under `output/`, ideally in a named
  subfolder with the script or source that produced them. Data-pipeline outputs
  may stay in the relevant `code/data/.../output/` folder when that is the
  established local pattern.
- Calibration histories, obsolete implementations, old cluster outputs, and
  exploratory work that is no longer active should go under
  `calibration_archive/`, not in root or active code folders.
- Avoid creating many small one-off notes or scripts. Prefer one clear driver
  script, one readable output folder, and one README or status note for a
  nontrivial workflow.
- Do not create dated workhorse folders for active code. Use dates for archive
  folders, result folders, or externally meaningful run labels.
- Before adding a new directory, check whether an existing folder already owns
  that responsibility. After adding a durable new artifact, update the nearest
  relevant `README.md` or status file so the next agent can find it.
- Clean obvious transient byproducts from active folders when feasible
  (`.aux`, `.log`, caches, scratch plots), but do not delete or move user work
  or potentially important generated results without explicit instruction.

## Author-Owned JMP Draft

`latex/JMP_DS_draft/` is Tommaso De Santo's author-controlled manuscript.
The September 16 authorization permits only these narrow exceptions to the
read-only rule established on September 3:

- Agents may write appendix material and add tables and figures directly.
- Exercise strict parsimony: make only the additions needed for the requested
  work, with minimal LaTeX wiring, captions, labels, and table/figure notes.
- Preserve all existing author wording, including in appendices, captions,
  footnotes, and comments. Permission to add material does not authorize
  rewriting, deleting, moving, or reformatting existing text.
- Proposed main-text prose and revisions to existing author wording belong in
  `latex/JMP_DS_mock/` for Tommaso to copy and paste by hand.
- Outside these exceptions, the manuscript remains read-only. Ordinary drafting
  requests do not expand these permissions; further exceptions require explicit
  author authorization.
- Keep all compilation artifacts and generated manuscript PDFs outside the
  subtree. Compile a temporary copy when checking the manuscript.

## Frozen September 14 Reference

Preserve tag `paper-baseline-2026-09-14` and its reference checkout at
`tmp/paper_baseline_sep14/`. Do not edit the reference, move the tag, or overwrite
its retained results. New earnings, model and calibration work belongs in
separate working code and output locations. Use its `PAPER_BASELINE.md` and
`code/model/tools/check_paper_baseline.py` to verify source identity. Changes
claimed to preserve behavior require regression comparisons; economic changes
must be labeled explicitly. Preservation does not certify the old calibration
or transition results, and does not imply a fresh numerical replay.

## Coordinated JMP Documents

Maintain three coordinated document roles, with exact source paths recorded in
`latex/README.md`: the author-owned **JMP Draft**, the single evolving **JMP
Slides**, and the agent-maintained **JMP Draft mock**. Reuse the existing
sources; do not create competing dated decks or another mock manuscript.

For an accepted change to model mathematics, definitions, timing, notation,
empirical measurements or quantitative results, check all three representations
and the implemented model. Synchronize the mock only when Tommaso explicitly
requests it; draft, slide or model changes do not trigger automatic mock updates. Typesetting
changes are the standing exception: mirror draft heading styles, spacing, and
other formatting changes in the mock without a separate request, preserving
its wording. This does not authorize automatic content synchronization.
Update other authorized documents within the assigned scope and record material
discrepancies in `latex/README.md`. An
experimental result is not an accepted specification change. Different levels
of exposition are allowed; contradictory economics are not.

Preserve the author's draft and existing wording under the permissions above.
Synchronization does not authorize overwriting that draft: provide the exact
corresponding proposed change in the mock or suggestions area for author
integration unless the author explicitly delegates the protected edit. Read
new author changes before revising the other documents. Do not claim full
synchronization while a required author-side change or source identity remains
unresolved.

## Calibration Guidance

Calibration changes frequently. Do not hard-code current targets, losses, best
candidates, parameter regions, job IDs, cluster status, or benchmark
interpretations in these root instruction files.

For any calibration, target, model-fit, benchmark, figure-refresh, or cluster-run
question, read these first:

1. `CALIBRATION_STATUS.md`
2. `code/model/README.md`
3. The active Python calibration files named by `CALIBRATION_STATUS.md`
4. Any live benchmark, diagnostic, or cluster-status file named by
   `CALIBRATION_STATUS.md`

When reporting calibration results, distinguish live benchmark results from
historical or pre-revision results. Never compare losses across target systems,
geographies, room-unit normalizations, or objective definitions unless you have
verified they are comparable.

When reporting any calibration result, include the full target-fit table for the
active target system: every target moment, target value, model moment, gap,
weight, and loss contribution. Do not report only selected moments, only losses,
or only model moments when the target system is available. Also report every
estimated/free parameter with its estimate, search bound or external restriction,
and whether the estimate is near a bound. If a concise chat answer is needed,
lead with the scalar loss and a short interpretation, then link to or include
the complete tables rather than omitting them.

Experimental-change disclosure:

- Before launching an experiment and when presenting its results, prominently
  list every economic change relative to the named reference: earnings,
  initial wealth and income distributions, timing, transfers/floors, preferences
  and targets. Label each as author-adopted, proposed or experimental.
- Experimental authorization permits exploration, not silent adoption. A fallback
  introduced to obtain a feasible run must be disclosed as an additional change
  in the user-facing update and result comparison; recording it only in files is
  insufficient. Never describe a bundled change as changing only one object.
- Present target and model moments first when the author requests fit; a weighted
  loss cannot substitute for the economic comparison. Keep specification changes
  separate from recalibration and numerical corrections in any attribution.

Counterfactual contract discipline:

- Before a production policy run, reconcile every entry, population, fiscal,
  and geographic-closure object against the live `CALIBRATION_STATUS.md`.
  A task handoff or old sensitivity packet cannot silently override that
  contract.
- Production metadata must classify each closure object as estimated,
  empirically normalized, externally fixed, or outstanding.
- Arbitrary diagnostic values must not be production defaults. A production
  driver should derive the object from its approved empirical target or fail;
  any sensitivity override must be explicit and labeled diagnostic.
- Keep unresolved policy objects in a visible outstanding-items section of
  `CALIBRATION_STATUS.md` until the author closes them.

Identification discipline for SMM:

- Every active empirical calibration row must record its authoritative
  builder, estimator, sample, fixed effects, clustering, event-time or
  measurement definition, estimate, and uncertainty where available. A
  robustness specification cannot become the calibration source without an
  explicit author decision and a new target-contract name.
- Production calibration launchers must pin the complete target-and-weight
  fingerprint and fail before solving if it differs. Collectors must reject
  mixed fingerprints across chains. Reproducing an already hard-coded scalar
  is not a provenance check.

- Never underidentify an SMM calibration. A calibration with \(x\) free
  parameters needs at least \(x\) informative moments or explicitly stated
  external restrictions. If the hard target count falls below the number of
  free parameters, report the calibration as underidentified rather than
  proceeding silently.
- Do not respond to an unreachable target by simply dropping or demoting it.
  First ask: (1) are we sure the target is unreachable rather than a coding,
  measurement, objective, or search-design failure; (2) if the code is correct,
  what economic mechanism in the model makes the target unreachable; and
  (3) what replacement moment or variation identifies the same parameter block.
- Any proposal to remove, demote, or reweight a calibration target must name
  the affected parameters and the replacement identifying moments. If no
  replacement moment exists, either fix the affected parameter externally,
  change the model, or explicitly state that the target system is
  underidentified.
- Diagnostic frontier runs may temporarily vary target subsets to locate a
  failure, but they are not calibrated SMM specifications unless the resulting
  target system preserves identification.

## Long-Run Search Safety

For calibration sweeps, overnight searches, cluster jobs, or any run expected to
take more than 30 minutes:

1. Estimate the run size before launch: grid dimensions, total solve count, and
   rough wall-clock time using the latest observed solve time.
2. Smoke-test the exact loop structure first, not just a single model solve.
3. Confirm that checkpoints, summaries, and any expected plots are written.
4. Define the time budget, round budget, per-stage budget, and stop criteria.
5. Write progress at least every case or every 5 minutes.
6. Keep two readable artifacts during the run: latest completed-case summary and
   best-so-far summary.
7. If no checkpoint or heartbeat appears for 30 minutes, treat the run as
   unhealthy and investigate.
8. Follow `docs/workflow/run_storage_policy.md` for what a run may write,
   the free-space budget, and cleanup on completion.


Smoke tests must be genuinely small on both local machines and clusters. Use
loose numerical tolerances (low accuracy), minimal grids/horizons where suitable,
and small iteration/call/time budgets to check interfaces, loop execution,
state handoffs, checkpoints and expected outputs. State the smoke budget before
launch. Do not turn a smoke into full synthetic estimation or production-scale
validation. A smoke pass certifies execution only, not economic results or
numerical convergence. Keep production convergence, accounting and acceptance
gates separate and unchanged; label smoke outputs diagnostic. If reduced
controls cannot test a required object, report that limitation and scope a
separate validation check rather than silently expanding the smoke.

Do not launch long searches just to "see what happens." The search design must
be stated and recoverable.

## Delegation And Cost Discipline

Delegate code implementation and fixes to the least expensive adequate
model-selected workers. Use the same cost standard for volume work and
independent passes. The lead owns specification, review, coordination,
scientific verification, and judgment on economics, identification, and
calibration. Verify delegated calibration conclusions against the
target-fit table and identification standards above. Keep worker prompts
bounded, use the repository task template, and verify outputs before reporting
completion. Store current model IDs and reasoning effort settings only in
`ops/codex-workers/config/models.env`.
See `docs/workflow/delegation_and_cluster_playbook.md` for routing, Torch and
Codex procedures.

Default routing:

- Code search, grounding, log parsing, and table building use the read-only fast
  profile through `ops/codex-workers/scripts/codex-worker.sh`.
- Scoped implementation and independent diagnosis use a model-selected profile
  through the same wrapper, with exclusive file ownership.
- Tiny one-shot mechanical tasks use the fastest reviewed profile if deep
  validation can be skipped.
- Use built-in subagents for shared context and parallel work. Do not assume
  cost savings without explicit model selection.
- An individual model or equilibrium run can run locally on one core, including
  overnight, with explicit time and memory budgets. Limit Numba, BLAS and OpenMP
  to one thread. Use Torch for long batches, calibration sweeps, grid or DE
  searches, and parallel computation. Smoke-test first (see Long-Run Search
  Safety). Duration alone does not require Torch for an individual run.
- The lead owns model-critical numerics or verifies delegated diffs line by line
  against the mathematics before relying on them. Past bugs arose here, in the
  SMM objective, solver, discrete-time down-payment `(1 - phi)` threshold, KFE,
  and target measurement.

A repository-wrapper worker with `context_mode=minimal` may skip Mandatory
Startup only on a tightly bounded task without interpretation of economics,
calibration, targets, model results, or model code. Examples include formatting,
file location, log reduction, and deterministic extraction. Stop and relaunch
with full context if substantive model or research judgment becomes necessary.

### Autonomous Routing And Progress Control

Atop each active analysis README, maintain compact, source-linked facts
(reference identity, units, core distributions, rules, verified results).
Update upon first verification. Answer routine facts immediately from this
section or verified conversation context. Use at most one narrow direct read
for a missing fact.
Skip workers, repeat audits or extraction, and bookkeeping delays. Recheck
evidence only for changed identity, conflict, or new facts, and state why.
Never guess missing facts. This path overrides default delegation.

Use the saved-result index under `output/model/production/`. Keep selected 2007,
2023, and transition snapshots, full fit and parameter tables, and standard plots
ready for direct local reads. Run `code/model/tools/read_results.py` first. For
routine readouts, skip delegation, conversation retrieval, cluster access, model
imports, source reconstruction, and new solves. Report missing artifacts or
unresolved certification immediately without starting recovery. Update the
index pointers explicitly when selecting a replacement, preserving prior
identities and verification status. A newer diagnostic or
provisional best never silently replaces a presentation baseline. Cached reads
should take milliseconds and saved-data plot regeneration seconds. Use the
retained September 14 designs and current saved values for the fertility-fit
panel and the four-panel fertility, household heads, total housing, and
house-price display. Name supplemental diagnostics separately and retain the
standard figures. Never extrapolate an unsaved horizon.

The user normally supplies the outcome, deadline or urgency, and hard
constraints. The lead chooses the route and asks about models or profiles only
if the table is insufficient. Classify the judgment and evidence needed before
delegating. By default, route bounded file searches, deterministic extraction,
routine edits, and well-specified code changes to the least expensive adequate
model-selected worker. Answer brief questions when the current context suffices,
and keep a task with the lead if doing it takes less time than handing it off.
The lead decides economic interpretation, identification, specification,
conflicting evidence, high-impact changes, and open-ended science regardless of
prompt length, with bounded search or coding delegated as needed. The lead
defines the question, inspects cited evidence or diffs, and runs the smallest
relevant check.

Workers report evidence and uncertainty and stop if the task needs an economic
assumption, changes a target or model contract, finds conflicting sources, or
reaches a search or time limit. The lead resolves the issue or assigns a newly
scoped pass at the needed capability. No guessing, silent expansion, or
automatic frontier escalation. After the smallest
useful check, ask Tommaso about material ambiguity, pause dependent decisions,
and continue independent work. Label assumptions and provisional results.
Apply the same evidence and verification standards at every cost. Check cited
lines and outputs for routine work, run targeted code checks, and follow the
model-critical review above. Answer concisely with
links to auditable evidence.

Tommaso authorizes proactive parallel work. Use as many workers as have useful
independent tasks or distinct verification roles, up to the agent limit. Assign
bounded scopes, separate deliverables, and exclusive write ownership. Specify
how the lead will verify and combine results. Skip duplicate or low-value work.

Before nontrivial delegation, announce route, reason, time limit and stop
condition in one line. Use the wrapper profile's default limit unless an
explicit override is justified. At the limit, return best result, unresolved
items and next decision. Retry only after materially changing hypothesis, scope,
or method. Never silently restart, broaden, or multiply work.

For work that may outlast one interaction, report
`phase | elapsed | route | artifact/evidence | next decision`. For urgent or
time-critical work, default to a bounded read-only investigation or small
verified edit. Announce any broad audit, full-context fan-out, or long computation
before starting. Local and Torch runs require explicit budgets, checkpoints,
and health checks.

## Economic And Numerical Standards

Use the following checks when results look wrong or surprising:

- Value functions should be monotone in wealth unless there is a clearly
  explained numerical or economic reason.
- Choice probabilities must remain in `[0,1]` and aggregate consistently.
- Housing markets and spatial equilibrium conditions must clear to the tolerance
  implied by the active solver.
- Boundary behavior at poorest, richest, youngest, oldest, renter, owner, and
  high-child states must be inspected when policies look irregular.
- Do not accept implausible moments, wrong-signed comparative statics, or broken
  ownership/fertility gradients without diagnosis.

Think about identification when working with calibration or empirical targets:
which variation identifies each parameter, which moments are informative, and
which parameters are likely substitutable.

## Model Solution Diagnostics

Every model solution or equilibrium run should produce an easily accessible
visual diagnostic packet before or alongside tables. A solution is not fully
inspectable if it only writes CSVs, losses, or scalar moments.

- Provide one simple command or function that regenerates the full diagnostic
  packet for the active solution.
- Keep the agreed diagnostic graph set stable across calibration readouts. Do
  not redesign, rename, swap, or add ad hoc alternative plots when reporting a
  new calibration unless the user explicitly asks for a graph change. If a new
  diagnostic view is useful, label it as supplemental and keep the standard set
  intact.
- Plot policy functions over the relevant state spaces, including wealth,
  age, fertility/child states, location, tenure or housing product, and any
  active market-choice dimensions.
- Plot prices in all relevant markets and submarkets.
- Plot quantities, demand, supply, market residuals, and capacity/resource use
  in all relevant markets and submarkets.
- Plot the spatial distribution of households, choices, and market quantities
  whenever location is a state or choice.
- Include boundary-state plots for poorest, richest, youngest, oldest, renter,
  owner, parent, nonparent, and high-child states when those margins exist.
- Tables are useful supporting artifacts, but visual diagnostics are the first
  object to inspect because they reveal the full equilibrium shape.

## Terminology

Maintain precise terminology:

- Do not use "parity" in author-facing prose, slides, or figure labels. Use
  "number of children," "children ever born," or "fertility," as appropriate.
  Distinguish children ever born ($n$) from children currently at home ($m$).
  Existing internal code identifiers need not be renamed.

- "Fertility" can mean a flow or hazard; "completed fertility" is a stock.
- "Childlessness" is the extensive margin; "number of children" is the intensive
  margin.
- "Housing services", "housing wealth", "house prices", rents, and unit rents
  are distinct objects.
- "Event-study housing responses" are not the same object as fertility parity
  progression.
- Do not reinterpret a one-shot completed-fertility model as a sequential
  second-birth hazard model unless the state space has been changed to support
  that interpretation.

## Stable Project Gotchas

These points have caused repeated errors. Verify against `CALIBRATION_STATUS.md`
if the live model has changed.

- `parity_progression_1to2` should remain diagnostic-only unless it is redefined
  for the active fertility architecture and remeasured consistently.
- The second-birth housing response target disciplines housing demand, not a
  sequential second-birth fertility hazard.
- In the discrete-time model, `phi` is the financed share, so the down-payment
  threshold uses `(1 - phi)`.
- Conditional renter housing policies are not the same as active realized
  housing after the tenure choice.
- `MIGPUMA1` is not residence `PUMA`; do not join it as if it were current
  residence geography.
- Historical pre-MMS or pre-room-scale calibration losses are not directly
  comparable to live broad-core room-scale benchmark losses.
- The repository has substantial generated output. Prefer canonical status files
  and active file indexes over raw search by filename.
- In PSID event-window code, indicators must remain missing outside the window
  and when the source outcome is unobserved; a Boolean expression that includes
  the window condition silently turns non-observations into zeros.
- The PSID is biennial after 1997. Measure transitions from the previous observed
  interview, not Stata's calendar-year `L.` operator. Treat `ACTUALROOMS_` codes
  `0` and `99` as non-room values unless an authoritative codebook establishes
  otherwise.
- Fertility-IV outcome clocks must begin when the instrument is realized (first
  birth for a twins-at-first-birth design, second birth for first-two-child sex
  composition), and household outcomes need one observation per household or
  household-level clustering.

## Communication Standard

Explain everything as to an advisor: technically expert, not hands-on with
this project. Define every object in one plain sentence before using its
name; never assume session shorthand is remembered; one worked numeric
example beats three abstractions; do not inflate the pedigree of sources
(a report is a report, a paper is a paper); state clearly what is
established versus conjectured. Long-but-unclear is the failure mode.
When referencing files in chat, give absolute paths.

## Code And Workflow Standards

- Prefer existing local Python patterns and helper functions over new
  abstractions. Consult archived MATLAB code only for historical comparison or
  reference-parity checks.
- For slide deliverables, use LaTeX/Beamer and deliver a PDF. Do not create a
  PowerPoint file unless the user explicitly requests one.
- Keep edits scoped to the task. Do not refactor unrelated code or clean
  generated artifacts unless explicitly asked.
- Preserve reproducibility: deterministic seeds, explicit parameter overrides,
  and saved diagnostics for nontrivial runs.
- For empirical code, preserve sample definitions, weights, geography mappings,
  and event-time definitions. If any of these change, document the change.
- For paper-facing writing, follow `docs/style/econ_writing_style_guide.md`:
  environment-first structure, primitives before derived objects, and one sentence of
  economics around every display. For slide work, also follow
  `docs/style/econ_presentation_style_guide.md`, including the default three-column
  calibration table (`Moment | Target | Model`).
- Do not narrate computational conventions such as branch screening,
  infeasible-value sentinels, tie-breaking, or deterministic-limit implementation
  in paper prose unless economically substantive or explicitly requested.
- In slides, introduce household heterogeneity and choices in economic prose,
  not a standalone state-vector inventory. Keep numerical period lengths and
  calibration constants in quantification, not the model exposition.
- For LaTeX, keep notation consistent with the model and avoid claims that are
  stronger than the evidence.
- For paper-facing document edits, make the minimal required change. Do not
  rewrite surrounding prose, opening lines, footnotes, comments, or author notes
  while modifying a separate section. Preserve existing wording unless the user
  explicitly asks for a rewrite; if a note or footnote seems obsolete, flag it
  instead of deleting or rewriting it.
- Use `rg` for code search where available.

## Git And Backup Routine

The current local Git history was restarted on 2026-05-11 and is backed up to
GitHub `main` in `tommasodesanto/Fertility_Spring26`. The old local Git metadata
is preserved on disk under `.git_legacy_2026-05-11_70506af`.

At the start of any substantive session, run `git status -sb`. Before editing a
tracked document or code file, make sure the status is understood. Do not leave
important source files untracked.

At the end of any substantive session:

1. Run the relevant verification.
2. Run `git status -sb` and review the changed paths.
3. Commit coherent source/documentation changes with a short message.
4. Run `git push` to update GitHub `main`.

There is also a local `launchd` backup job under `ops/git-backup/` that runs
daily at 23:40 and pushes dated backup commits to GitHub `main` when there are
non-ignored source/documentation changes. Check `logs/git-backup/` if the
automatic backup appears not to have run.

Do not force-push GitHub `main` again unless the user explicitly asks for a
history rewrite.

## Verification

Before finishing substantive work:

- Run the smallest relevant check that validates the change.
- For documentation-only edits, inspect the rendered or referenced files when
  feasible; no model run is required unless the content changes a reproducible
  claim.
- For MATLAB model changes, run a smoke test or targeted script appropriate to
  the changed code path. If the appropriate command is unclear, inspect
  `CALIBRATION_STATUS.md`, active script headers, and nearby usage before
  choosing.
- For long or cluster-only checks, do not fake verification. State what was not
  run and why.

## Updating These Instructions

These files should stay concise and durable. Move volatile facts to
`CALIBRATION_STATUS.md` or `memory/AGENT_MEMORY.md`; move long procedures to
task-specific docs or scripts.

When an agent repeatedly makes a project-specific mistake, add a short,
verifiable rule here if it should apply to every future session.
