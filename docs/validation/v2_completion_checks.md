# Release completion preparation checks

No registration mathematics, default or optimizer policy changed. No completed
patient registration was repeated and neither new owner batch was launched.
Milestones00–10 remain owner-accepted. Missing Oxford results are still pending.

Prior full regression evidence is retained: CTest23/23, harness50/50 and installed
Pyable13/13. It was not rerun exhaustively. The final extension and installed CLI
are byte-identical to the tested candidate. Packaging/install changes contain
metadata/notices only, plus a guard excluding v2 tags from the historical Docker
publication workflow; no hosted workflow was executed.

Focused new harness tests:4 guard/adoption checks (completed success/failure reuse,
missing case scheduling, identity mismatch refusal, active-runner exclusion) and
1 preparation check (v2/cached-comparison jobs only, original Dixon file preserved,
executed plan SHA recovered), repeated after final manifest wording review. No long test matrix, tuning or registration.

Final wheel/source archives were checked for project and inherited notices and
absence of MRI/transform files. Native installation supplies
`share/licenses/Mplus`; Python supplies `mplus/licenses` and Pyable's dependency
notice. Separate virtual-environment installation/import and preset validation
passed. `--ignore-installed` is required with inherited system packages to ensure
the requested same-version candidate wheel actually overrides the inherited
installation. The initial check exposed that packaging detail; the corrected
command was verified, without modifying the benchmark environment.

Local ignored artifacts: `build-rc/final-wheels/`, `build-rc/final-sdists/`,
`build-rc/final-install/`, `build-rc/final-review-venv/`; checks/logs under
`build-rc/validation/final-*`. The exact command and state of private owner batches
are recorded in the benchmark's ignored `runs/rc-preflight/` handoff report.
See [release readiness](../release_readiness.md) for required evidence versus
limits. No merge, tag, registry/container publication or release approval occurred.
