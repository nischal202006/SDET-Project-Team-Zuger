# Code: IoT Sensor Fault Detection using Sequential Change-Point Detection (Team Zuger)

All results in the report and slides come from these four notebooks. Each notebook has a plain MATLAB script with the same code.

| Notebook | Script | Parts |
|---|---|---|
| `notebooks/1.ipynb` | `matlab/nb1_single_sensor.m` | 1–3: CUSUM, Shewhart, EWMA, filtered derivative, GLR |
| `notebooks/2.ipynb` | `matlab/nb2_multi_sensor.m` | 4–6: max, sum and mixture rules; kernel CUSUM on one sensor. 7: the sensors of a room as one vector: the kernel (MMD) CUSUM on whole vectors (7.2), compared with per-sensor rules, residual variance, multivariate variance and Hotelling, with pros and cons (7.3) |
| `notebooks/3.ipynb` | `matlab/nb3_network_story.m` | 8–9: neighbour residual (fault or event), fault-type diagnosis; 10 (extension beyond the brief): using the estimate to correct the reading |
| `notebooks/4.ipynb` | `matlab/nb4_extensions.m` | 11: conformal e-detector and e-BH; 12: fault-size estimate; 13: real Intel Lab data: injected and real faults, alarm check, adaptive weights, and every other method on real data with injected faults (13.6–13.7) |

The parts are numbered in the order of the slides. The report copy submitted on 2 December 2026 used an earlier numbering: its Parts 7, 8, 9, 10 and 11 are Parts 8, 9, 10, 11 and 7 here.

## How to run

* **MATLAB R2026b, base installation only (no toolboxes).**
* Scripts: from `matlab/`, run `run_all` (runs the four scripts and saves every figure to `matlab/figures/`), or open one script and press Run.
* Notebooks: MATLAB kernel (`jupyter-matlab-proxy`), run top to bottom. Headless: `MWI_USE_EXISTING_LICENSE=True jupyter nbconvert --to notebook --execute --inplace 4.ipynb`.
* Every random cell sets its own seed, so the numbers repeat exactly.
* Both notebooks and scripts read data from `../data/`, so keep the three folders side by side.

## Data (`data/`)

* `data.txt.gz`: the original Intel Berkeley Research Lab download (Madden, 2004; http://db.csail.mit.edu/labdata/labdata.html).
* `intel_temp_volt_5min_full.csv`: 5-minute temperature and voltage of 8 motes, built by `python3 -I make_intel_full.py` (needs pandas). Used in Sections 13.3–13.5.
* `intel_temp_5min.csv`: 5.9 days of 5-minute temperatures of the same 8 motes, readings outside 5–45 °C removed. Used in Section 13.2. Its build script is not included.

## Notes

* The notebook text sometimes points to PDFs in `papers_new_parts/` or the project root; in this submission those papers are in `../references/` (see its README for which formula comes from which paper).
* Two earlier extensions (spreading faults, battery-aware transmission) were removed from Notebook 4 on 1 December 2026 and are not part of this submission.
