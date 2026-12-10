<!-- Modification history:
2026-12-10 Qingmeng Wen <wen1@cardiff.ac.uk>: Document the standalone experiment code release and external inputs.
2026-12-10 Qingmeng Wen <wen1@cardiff.ac.uk>: Document representative object provenance and score reproduction.
2026-11-24 Qingmeng Wen <wen1@cardiff.ac.uk>: Document minimal-change figures and a frozen initial-submission red review copy.
2026-11-23 Qingmeng Wen <wen1@cardiff.ac.uk>: Document complete figure audit and normalized opposing-contact validation.
2026-11-22 Qingmeng Wen <wen1@cardiff.ac.uk>: Add seed-block navigation analysis and source-only manuscript reconstruction instructions.
2026-11-21 Qingmeng Wen <wen1@cardiff.ac.uk>: Document reviewer validation, measured performance, and experimental limitations.
-->
# Skeleton quality validation experiments

This directory contains repeated Python diagnostic validation and completed native original-MATLAB/L1 extraction studies. MATLAB R2024b Update 6 with the MathWorks Statistics toolbox executes the repository's unchanged contraction and curve-extraction functions. No substitute PCA or PC-Skeletor result is used. This does not recompute the archived paper tables. The optional revised MATLAB enclosure/turn helpers and provenance guard have not yet been numerically validated; the completed native correspondence audit uses the unchanged original kernel directly.

## Reproduction

Use Python 3.10 and `requirements.txt`. Install Ripser for the H1 and performance scripts. From this directory run:

```powershell
python check_metrics.py
python run_controlled.py --seeds 20 --workers 4
python special_experiments.py
python performance.py
python make_figures.py
```

Consult each script's `--help` where available. Controlled-run parameters and seed sets are recorded in `protocol.json`. Each worker limits BLAS threads to avoid CPU oversubscription. The measured 48-task benchmark includes process startup: 20.1408 s serial versus 6.5511 s with four workers (3.0744×). CUDA float64 distances were checked on an RTX 4050 Laptop GPU but do not provide a consistent end-to-end advantage at these sizes; CPU MST is the default H0 backend. GUDHI 3.10.1 supplies diagram distances; Ripser supplies H1.

## Interpretation

- 1020 controlled cases use 20 seeds. Point-cloud perturbations and skeleton perturbations are separate, paired studies. Undefined centeredness is reported through valid fractions, never converted into a favorable score.
- Finite Euclidean H0 intervals equal MST edge lengths. They measure point-set connectivity and sampling, and cannot detect edge-only graph cuts. Graph components and H1 are separate diagnostics.
- GUDHI 3.10.1 was tested: `max_dimension=0` still produced finite H0 intervals in the tested construction. The earlier suspicion that this option alone invalidated the old results was not supported.
- The legacy enclosure implementation is a documented Python port with ordered convex-hull boundary completion. MATLAB equivalence has not been established. Rotation controls use a known oriented mesh winding reference.
- Fixed-scale directed-turn regularity removes the reversal and vertex-subdivision artifacts in the tested examples. The strongest jitter case remains nonmonotonic; this limitation must remain visible.
- Conditional centeredness near 1 under missing views can coexist with almost no valid samples. Always display both quantities.

## Native L1 navigation

The Qt6-compatible L1 executable is deployed separately at `l1_runtime/PointCloudL1.exe`; runtime DLLs are deliberately not committed here. Build it from the `feat/qt6-migration` source branch using its `Build.ps1`, then copy its deployed runtime directory. Run:

```powershell
python run_navigation.py --seeds 20 --workers 4
python reevaluate_navigation.py
python report_navigation.py
```

The reevaluation is mandatory for the first recorded batch: it replaces vertex attachment with edge projections, using the same convention for native candidates and reference graphs. It reads saved native graphs and does not rerun extraction. The task is geometric navigation of a spherical robot against an independent voxel clearance field; it is not a dynamics/controller simulation or a continuous collision guarantee. A separate same-input original MATLAB/L1 comparison is completed below; universal cross-algorithm rankings are not supported. The separately registered observation-stress extension is completed and reported below; it is a controlled proxy, not real-sensor robustness.

`data/` contains aggregate records; `figures/` contains vector PDFs and PNG previews. Raw native run logs and geometry stay outside git. Existing paper tables are previous reported values and must not be presented as rerun results from this study.

Navigation summary intervals resample 20 seed blocks jointly across held-out families because geometry draws share seeds. The 40 scene-seed environments and their 480 queries are not treated as mutually independent bootstrap units. Enclosure-only selection outperforms the predeclared vector rule in this dataset; both results and all alternatives are retained.

The analysis scripts can regenerate figure and table assets from saved records
provided in the accompanying reproducibility archive. Put those records in
experiments/revision_2026/data/ or pass an external results directory using
the relevant script's help options. The archive also supplies the Qt6-compatible
L1 extractor source, which is required to regenerate native L1 candidates.
MATLAB launchers locate the original kernels in this checkout.

## Added observation and reference studies

Run `python run_navigation_stress.py --seeds 6 --workers 4` and `python report_navigation_stress.py`. This adds 216 native extractions and retains the paired 72-row clean subset. All half-view queries fail clearance despite usable graphs; the original normals are retained under positional noise as an explicit simplification.

Run `python run_tree_reference.py --download-dir <external-data-cache> --workers 4` and `python report_tree_reference.py`. The public dataset files are downloaded without unpickling. Five preselected apple references, two observation sizes, and 20 seeds give 200 cases. Branches retain the source's disconnected-by-default representation; graph components are not called reference failures. Dense H0 is not substituted silently.

The original MATLAB wrapper is `matlab/extract_original_laplacian.m`; `launch_original_smoke.m` invokes one saved same-input case in a working desktop MATLAB. No clear/clc/close-all or original algorithm edits are introduced. Paths and random state are scoped and restored. A failed preflight is not counted as an algorithm outcome. `native_matlab_protocol.json` records the completed comparison and its declared settings.

## Original MATLAB comparison and provenance audit

After saving the clean L1 inputs, run `launch_original_smoke.m`, `launch_original_parity.m`, then `launch_original_full.m` in a licensed MATLAB with Statistics and Parallel Computing toolboxes. The full driver uses four process workers and restores session paths/random state. Run `python evaluate_matched_methods.py` and `python report_matched_methods.py` to evaluate all 480 candidates using a common evaluator and 512-point graph H0 supports. All 240 original MATLAB candidates succeed; the 21 L1 failures remain in the denominators. The serial/worker test has identical edges and coordinate error below 3.41e-10, not bitwise identity.

Run `launch_correspondence_audit.m` then `python report_correspondence_audit.py`. This tests 80 saved default MATLAB outputs with the unchanged native point-score function, changing only exact source provenance versus nearest-surface correspondence. Means are 0.639 versus 0.031. The nearest-surface fallback is withdrawn. Do not infer provenance from final coordinates or assume that finite scores establish valid provenance. `matlab/point_centeredness_with_provenance.m` is an optional input guard delegating to the original kernel; `launch_validate_provenance.m` provides a native check not yet executed. No navigation selector uses this point variant.

## Figure generation and normalized manipulation contacts

Run
`python illustrate_revision_methods.py` to regenerate shape-aware H0 controls,
directional projection/triangulation, finite-slab, ellipse-centre and Rips diagrams.
`python make_figures.py` uses shared geometry limits and labelled coincident
curves; diagrams are examples with explicit construction, not new native outputs.

Run `python run_grasp_geometry.py --workers 4` then
`python report_grasp_geometry.py`. The protocol declares 420 paired conditions,
three section shapes, 20 seeds and 30,240 proposed contact pairs. Skeleton origin
and supplied local tangent errors are perturbed separately at fixed observations.
The same ellipse-centredness diagnostic is also evaluated: tangent error can
leave its score near one while independently checked contact geometry degrades.
Local tangent-plane parallelism is reported separately from opposing cone and
opening checks. All invalid Fourier fits remain in the candidate denominator.

This is not physical grasp success or a force-closure benchmark. There are no
finger bodies, approach motions, arm IK, gravity or compliance. A correct origin
need not maximise candidates on an asymmetric shape. Friction/opening sensitivity
and every seed-level record are exported. Navigation experiments remain unchanged.

## Representative repository point clouds

Prepare observations with `python run_representative_objects.py prepare --repo <original-checkout> --run <run-directory>`.
From MATLAB add the experiment's `matlab` directory to the path and call
`run_representative_objects('<original-checkout>','<run-directory>')`.
Then run `python run_representative_objects.py score --run <run-directory>`.
The score record contains SHA-256 hashes of both checked-in and prepared inputs.
Fresh arrays are linked to each prepared observation by coordinate verification
and fixed extraction settings. The unidentified demo observation is retained in
the measured record, while the manuscript reports the three named objects.
Archived skeleton coordinates and edges are unavailable for direct score replication.
The object figure and measured records remain outside source control.
