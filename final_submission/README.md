# MATH 4470 final submission

This package represents the final December office-hours model: a continuous-time open-campus SUAR model feeding chronological monthly exposures to a fixed-cohort discrete-time SUAR model. The earlier analyses remain available elsewhere in the repository.

| File | Contents |
|---|---|
| [Mathematical_Workings.pdf](Mathematical_Workings.pdf) | Complete analysis and earlier exploratory derivations |
| [Mathematical_Workings.tex](Mathematical_Workings.tex) | Standalone LaTeX source with relative figure paths |
| [references.bib](references.bib) | Empirical and contextual sources |
| [Presentation.pptx](Presentation.pptx) · [Presentation.pdf](Presentation.pdf) | Matching ten-slide deck and PDF |
| [Speaker_Notes.md](Speaker_Notes.md) · [Speaker_Notes.pdf](Speaker_Notes.pdf) | 9:30 of supported speaking time plus 0:30 for handoffs |
| [Model_Analysis.ipynb](Model_Analysis.ipynb) | Executed portable notebook with source, input targets, and displayed results |
| [Parameter_Provenance.csv](Parameter_Provenance.csv) | Historical and revised rates, calibration basis, initial-state and group assumptions |
| [data](data) · [figures](figures) | Underlying results, trajectories, monthly matrices, target data, tests, and figures |
| [Completion report](COMPLETION.md) | Findings, validation, and limitations |

## Reproduce

The notebook can be executed on its own in Jupyter or Colab with NumPy, SciPy, pandas and Matplotlib. It embeds the analysis code and the one empirical input CSV. Run its cells in order. Other outputs can be regenerated from the repository root:

~~~sh
python -m pip install -r requirements.txt
python -m final_model.analysis
python -m unittest discover -s tests -v
python -m final_model.documents
python -m final_model.slides
python -m pip install nbclient nbformat ipykernel
python -m final_model.notebook
~~~

The document builders require Pandoc and pdfLaTeX. The submitted mathematical TeX can also be compiled directly from this folder with pdfLaTeX, using the included figures and compiled-in bibliography. The deck's speaking script is embedded in the PowerPoint.

## Read the numerical outputs

The state order is S, U, A, R. Cohort counts are separate substance-specific outcomes. The same person can use multiple substances in practice. The data directory includes the conditional target incidences, optimizer diagnostics, full monthly matrices, analytical first-passage probabilities by month, sample trajectories, group-specific and aggregated cohort outcomes, intervention results, and sensitivity comparisons. Blank conditional means indicate an undefined quantity. Confidence intervals for repeated simulations are conditional on the assumed model and rates.
