# Source material

Niccolò Lucioli, [Computer-Assisted Barrier Certificates for Certified Non-Reachability in Low-Thrust Orbital Escape](https://zenodo.org/records/24650146) and [Transferring Low-Thrust Reachability Bounds and Trajectory Feasibility Across Spacecraft Designs](https://zenodo.org/records/24650147), version 1.0.0 (2026). The root LICENSE contains the original transfer-release MIT notice. LICENSE-CONTENT.md states the terms for the reused manuscript and data. The 179 original and interior exports and the fit parameters come from the transfer artifact. The 240 export is the archived case_240/solution_replay.mat; the 318 export is case_318_loiter/zero_primer_corrected_global_replay.mat. Input digests are recorded in SHA256SUMS.txt and in the Taylor run records. The four control files are redistributed in full for this study.

clock_trial.m adapts the campaign's review_rebased_polar.m to vary clock origin and partition independently. native.py adapts the released polar replay for the event comparisons.

## Public releases and control replacements

Both v1.0.0 Zenodo deposits were retrieved without credentials on 2 December 2026. Their top-level main.tex and manuscript PDF matched the release copies used for the witness comparison.

| DOI | Archive in the deposit | Manuscript in that archive |
| --- | --- | --- |
| [10.5281/zenodo.24650146](https://doi.org/10.5281/zenodo.24650146) | sickn33/first-exit-reachability-barriers-v1.0.0.zip | Certified_Low_Thrust_Escape_Reachability_Barriers.pdf |
| [10.5281/zenodo.24650147](https://doi.org/10.5281/zenodo.24650147) | sickn33/propulsion-certificate-transfer-v1.0.0.zip | Transferring_Low_Thrust_Reachability_Bounds_v2.pdf |

The new Case 318 command starts from case318.mat. interior318.py specifies the zero-based half-open steering windows and fits the angles. results/interior318.json records the angles, terminal longitude increment and both forward replays. The distinction between nominal and replacement witnesses is set out in Sections 5.1–5.2 of the new paper.

The [joint correction](correction/First_Exit_Correction.pdf) maps the earlier version-specific claims to their current evidence. The [audit](correction/audit.py) uses the shared `inputs/` and `results/` directories, plus the original benchmark files in `correction/released/`.
