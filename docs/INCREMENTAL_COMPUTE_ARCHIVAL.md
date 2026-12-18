# Incremental computation and immediate archival

**Status:** Mandatory project workflow extension.  
**Scope:** All numerical, symbolic, computational, data-processing, and validation work in this repository.

1. Divide long tasks into bounded, independently checkable units (matrix row/block, benchmark, parameter block, response channel, integration segment, or validation case).
2. Define each unit's inputs and acceptance checks before execution. Run the primary calculation in the explicitly selected local/primary environment; CI is supplementary and must not replace it.
3. When a unit finishes, run its integrity and scientific checks. A launched, partial, or interrupted process is not complete.
4. Create a run record with task/run/unit IDs, repository and exact source commit, input/configuration SHA-256, physical/numerical conventions, command, environment/dependencies, timestamps, output paths/counts, and checksums.
5. Commit native outputs, provenance, checksums, and necessary resume state to the appropriate research branch/PR immediately after the unit passes its checks.
6. Fetch the committed files back from GitHub and verify paths, byte sizes, counts, and SHA-256 against local files. Only then begin the next independent unit.
7. If remote archival is unavailable, stop at the completed-unit boundary, preserve the result locally, record the blocker, and do not accumulate further unarchived units absent a documented owner-approved exception.
8. Resume only from units whose source, input, configuration, and output fingerprints match. Never infer completion from stale PIDs, filenames, historical manifests, or CI artifacts.
9. Preserve accepted history; version changed outputs and record supersession. Follow existing branch/PR and licensing rules; do not push directly to main unless explicitly authorized.
10. Report computed, locally checked, remotely archived, numerically validated, and physically validated as separate statuses. Hash verification proves byte integrity, not physical correctness.
11. Prefer native individual output files; ZIP/TAR is supplementary and must not be the only usable representation.

For a single indivisible calculation, archive immediately after its checks finish. Stricter project-specific requirements remain in force.
