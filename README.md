# Modeling substance use among college students

**Final submission:** [Open the report, slide deck, speaker notes, executed notebook, and results](final_submission). The primary individual model now uses chronological monthly probabilities generated from the changing campus trajectory. Use the [final submission instructions](final_submission/README.md) for the current workflow.

## Earlier office-hours revision

MATH 4470 final project for Professor Slyman. The December 11 office-hours revision uses two complementary models for alcohol, nicotine vaping, marijuana and unprescribed opioids.

- An open SUAR population ODE estimates campus counts, equilibrium and the peer-only threshold.
- An individual four-state monthly Markov chain follows a fixed cohort to graduation. Eight transition matrices combine four substances with two hypothetical recovery-access scenarios. The cohort draws use reproducible random seeds.

## Submission files

| Deliverable | File |
|---|---|
| Mathematical report | [PDF](report/report.pdf) · [LaTeX](report/main.tex) · [bibliography](report/references.bib) |
| Ten-slide presentation | [Editable PowerPoint](presentation/slides.pptx) · [PDF](presentation/slides.pdf) · [speaker notes](presentation/speaker_notes.md) |
| Rates and assumptions | [Parameter provenance](outputs/tables/parameters.csv) · [scenario configuration](config/scenarios.json) |
| Population results | [Trajectories](outputs/tables/population.csv) · [equilibria and thresholds](outputs/tables/equilibria.csv) · [branch spectra](outputs/tables/threshold_branches.csv) |
| Individual results | [Matrices](outputs/matrices/monthly.csv) · [first passage and occupation](outputs/tables/individual.csv) · [monthly paths](outputs/tables/trajectories.csv) |
| Monte Carlo | [Estimates and intervals](outputs/tables/simulation.csv) · [cohort summary](outputs/tables/cohort_summary.csv) |
| Intervention and sensitivity | [Help-center outcomes](outputs/tables/interventions.csv) · [sensitivity scenarios](outputs/tables/scenarios.csv) · [figures](outputs/figures) |
| Verification | [Revised tests](outputs/logs/revision_tests.txt) · [legacy checks](outputs/logs/legacy_validation.txt) · [legacy numerical audit](outputs/tables/legacy_audit.csv) |
| Changes and limitations | [Changelog](CHANGELOG.md) · [Limitations and source audit](LIMITATIONS.md) |

## Reproduce the analysis

Use Python 3.10 or later from the repository root.

~~~sh
git clone --branch office-hours-final-revision https://github.com/dg-gitnew/Modeling-Proj.git
cd Modeling-Proj
python -m pip install -r requirements.txt
python run_all.py
python -m unittest discover -s tests -v
~~~

The model command writes the current outputs under **outputs/**. Use **--output** with a directory path to generate a separate copy. The input substance rates are defined in **SUAR_Model.py**. Scenario assumptions are in **config/scenarios.json**. Tests that audit committed outputs read the default output directory.

To rebuild the submission files from the numerical outputs:

~~~sh
python report/build_report.py
python presentation/build_slides.py
~~~

The report builder expects Pandoc and pdfLaTeX on the system path. The presentation builder uses python-pptx and ReportLab. It generates the editable deck and the PDF from a shared layout. Each deck slide includes its speaker notes.

## Reading the tables

The state order is S, U, A, R. The matrices table includes baseline, targeted and universal scenarios at each tested strength. The individual table's **EverA** metric includes the start state, and **ContinuousEverA** uses a stopped continuous-time generator for comparison. **LeftS** gives initiation probability for a start in S. **HitU** and **HitR** are sampled visits by graduation, respectively first relapse from R and first recovery from A. **MonthsA** credits the state at each interval start. **EntriesA** counts transitions from a different *observed* state into A. The trajectory table contains 49 observations for each of 1,000 students per substance, including month zero.

The cohort summary compares the stored first draw with the analytic expected count and variability across 150 cohorts. The lower/higher group allocation is 500/500 by design. Monte Carlo intervals concern numerical sampling under that design.

## Earlier work

The prior [derivations](DERIVATIONS.md), [write-up](MODEL_WRITEUP.md), [notebook](suard_analysis.ipynb), and [NotebookLM sources](NotebookLM) remain available. The earlier companion notebook and **run_full_analysis.py** reproduce the previous risk-group and continuous-time models. Use **run_all.py** for the December 11 revision.
