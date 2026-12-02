# First-Exit Verification of Low-Thrust Spirals Near a Grazing Boundary

**Niccolò Lucioli** · [ORCID](https://orcid.org/0009-0002-6012-442X) · [Manuscript PDF](First_Exit_Replay.pdf) · [LaTeX source](main.tex)

The [joint correction](correction/First_Exit_Correction.pdf) uses the controls and flight results distributed here. From the package root, run `python correction/audit.py` to rebuild the case inventory, all 1,233 hardware comparisons and the 14 thrust-sizing rows. The comparison checks each record against `correction/released/archive_pairs.json`. To regenerate the flight evidence for the correction, run `python transition.py mpfr`, `python transition.py 318`, `python transition.py extension` and `python interior318.py` before the audit.

SOURCES.md identifies the previous papers and frozen controls. The five MAT files include the fitted Case 318 replacement. The 179 final hold is a command specification in results/transition-extension.json together with its base MAT. Its steering components are in the rotating radial/transverse frame.

## Rebuild tables, figures and PDF

From this directory run the following commands in order. The physical-configuration table is typeset in the manuscript. The other five table bodies and both figures read the archived numerical records.

    python tables.py
    python figure.py
    tectonic main.tex

## Recompute propagation results

The Python environment in environment.yml uses conda-forge, SciPy, heyoka.py and a C++17 compiler for the separate equinoctial implementation. A complete Python run includes the 318 steering fit, physical propagation, event brackets and second-method checks.

    python recompute.py
    python native.py native-inputs
    python native.py fine-native --fine

In MATLAB R2026b, start in the extracted supplement. The first command runs both partitions on the seven-member family and the four Case 240 clock experiments. The remaining commands run the six additional near-contact measurements.

    run_native
    addpath(fullfile(pwd,'fine-native'))
    clear suite event_replay
    suite(Inf)
    suite(2*pi)
    rmpath(fullfile(pwd,'fine-native'))

Return to the shell in this directory.

    python collect_native.py fine-native
    python check_results.py
    python tables.py
    python figure.py
    tectonic main.tex

The native replay can hold the terminal command to locate a later root. A null crossing in a Taylor or DOP853 record means none within that exported interval. A change in terminal longitude as the command varies can remove a terminal crossing without moving the preceding apogee. The binary64 Taylor rows use the original event-free integration setting, with dense-output bracketing near the apogee. Enabling all-step polynomial events changes the floating-point integration path. The multiprecision comparison includes all-step event detection. No exact tangency is inferred between measured offsets.

## Scope of regeneration and comparisons

The study takes the original 179, 240 and 318 steering exports and the earlier 179 interior variant as inputs. It does regenerate the new 318 replacement via interior318.py, which solves for four rotation angles and a terminal longitude, then checks the result from launch. Its MAT header includes a creation time. Within a distributed archive, use SHA256SUMS.txt to verify exact bytes before rerunning scripts. Across platforms, compare physical observables and passage labels. check_results.py allows 1 cm on the independent radius replays, 0.0001 day on crossing times and the original 1e-6 km²/s² energy gate. Table generation also checks both signs of each sampled fine bracket. A platform-dependent loss of the bracket warrants recording the local result and refining it on that platform.

The numerical and rendering versions are recorded in [environment.json](environment.json). Use `shasum -a 256 -c SHA256SUMS.txt` from the extracted directory to check the release before regenerating files.
