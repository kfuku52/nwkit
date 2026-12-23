<!-- BEGIN KF AGENT POLICY: source=https://github.com/kfuku52/kf-agent-policy; version=15; sha256=5b1ab97e403fd5da6de89933816e78c124a0d6d6cfc52d395f8639cf4d33824d -->
# Common agent policy

Repository-specific instructions refine or override these defaults.

## Goal and deliverables

Identify the requested outcome, deliverables and observable acceptance criteria.
Use relevant examples and contracts to choose a check that could fail. For a review,
investigation or plan, deliver that analysis. For implementation, keep working
through verification within the authorized scope. Resolve routine choices
without asking for approval of intermediate steps.

## Execution and verification

- Choose the simplest approach that meets the criteria. For long work, check
  progress against them and resume unfinished items after interruptions.
- Exercise affected behavior in the actual target. Use the repository's checks
  for the change and phase. On failure, diagnose the cause, correct it within
  scope and rerun affected checks. Change approach if progress stalls. Never
  weaken checks or hide errors to get a pass.
- If a decision, permission or dependency blocks one part, finish independent
  work. Verify the outcome of an uncertain external write before retrying.
  Stop at verified completion, an explicit limit or a concrete blocker
  with no authorized way forward.
- Finish by checking each deliverable and reviewing the diff. Report results,
  evidence and any unmet criteria, including skipped checks and blockers.

## Document editing

In Word and similar editors, use the application's default user name for new
tracked changes and comments, with configured initials as-is where supported,
unless explicitly directed otherwise. Never guess missing values or use the
assistant's name as a fallback. Preserve attribution for the original creator
and existing reviewers. Verify attribution in the saved document.

## Repository constraints

- Inspect the worktree and preserve unrelated edits. Keep the task branch or
  use the default branch for new work unless directed otherwise.
- Preserve public APIs, formats and saved data unless a breaking change is
  authorized. Update affected consumers, tests and docs together.
- Validate at trust boundaries and after relevant mutation. Reuse internal
  guarantees. Add runtime checks for concrete failure modes or requirements.
  Keep one-off audits out of normal runs.
- Require demonstrated incompatibility for library pins or upper bounds.
  Keep reproducibility locks separate.

Use the matching skill in `.agents/skills/` for the work in scope.

| Work | Skill | Acceptance |
| --- | --- | --- |
| GitHub push or release | `prepare-github-push` | Version bumped for push, protections and scope preserved |
| Software performance | `benchmark-performance` | Comparable measurements and equivalent results |
| GitHub Actions | `optimize-github-actions` | Required coverage retained, no untrusted PR code on self-hosted runners |
<!-- END KF AGENT POLICY -->

# Working in NWKIT

## Start here

- Use [DEVELOPMENT.md](DEVELOPMENT.md) for environment setup and the
  change-to-test table. [README.md](README.md) describes the command surface;
  [docs/README.md](docs/README.md) routes to command guides and research evidence.
- For CLI, tree I/O, or table changes, read
  [CLI/TSV conventions](docs/guides/CLI_TSV_CONVENTIONS.md) first.
- `nwkit/cli.py` defines parsing and dispatch; command modules expose
  `*_main` handlers. Shared tree/table I/O is in `nwkit/util.py`, conventions in
  `nwkit/conventions.py`, and staged writes in `nwkit/output_transaction.py`.
  Follow imports into the numerical model modules for scientific changes.
- Before a push, read [RELEASING.md](RELEASING.md) and use
  `.agents/skills/prepare-github-push/SKILL.md`. For selecting affected checks,
  use `.agents/skills/validate-change/SKILL.md`.

## Run and verify

Run from the repository root with an activated Python >=3.10 environment.
Use the setup/import preflight in DEVELOPMENT.md before trusting an existing
`.venv`; do not replace someone else's environment to repair it.

```sh
python -m nwkit --help
python tools/check.py quick -- tests/test_cli.py tests/test_cli_contracts.py tests/test_interface_conventions.py
```

The second command runs lint, formatting checks, incremental mypy, and small
offline CLI/interface cases using temporary test outputs. It is a starting
check, not sufficient validation for every change. Select affected tests from
DEVELOPMENT.md; `test` runs only pytest, `quick` adds static checks, and `release`
is the delivery gate. Report skipped optional backends separately from passes.

## Preserve scientific and output contracts

- Consult the affected guide before changing root assumptions, time/trait
  units, ML/REML likelihoods, missing-data handling, uncertainty interpretation,
  or random-seed behavior. ASR and native SHIFT have different tree requirements;
  do not apply one model's assumptions to another.
- Preserve documented CLI/Python interfaces, Newick/NHX properties, TSV columns,
  saved-model schemas and original-unit parameters. Include relevant consumer,
  round-trip and failure/rollback tests when changing shared serialization.
- Treat `examples/`, `reviews/`, and `docs/validation/` as evidence with their own
  inputs, seeds and protocols. Do not regenerate results or adjust scientific
  parameters/tolerances merely to make a check pass. Read the local study guide
  before intentionally revising an experiment.
- Keep bundled reference data in `nwkit/data_*` intact unless the task requires
  it. Avoid hand-editing build outputs, caches, `.venv`, `*.egg-info`, or local
  `output/` and `tmp/` contents. Put trial outputs in a fresh temporary directory;
  `dist`/`release` clear build directories, so preserve existing artifacts first.
