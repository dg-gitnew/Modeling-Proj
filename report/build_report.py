"""Assemble the final report and compile it from the repository root."""
import re
import subprocess
import tempfile
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
REPORT = ROOT/"report"
OUTPUTS = ROOT/"outputs"


def read(name):
    return pd.read_csv(OUTPUTS/"tables"/f"{name}.csv")


def table(headers, rows):
    return "\n".join(["| "+" | ".join(headers)+" |",
                      "| "+" | ".join("-"*(10 if i == 0 else 5) for i, _ in enumerate(headers))+" |",
                      *["| "+" | ".join(map(str,row))+" |" for row in rows]])


def result_sections():
    pop = read("population")
    eq = read("equilibria")
    first = read("individual")
    interventions = read("interventions")
    legacy = read("legacy_audit")
    conversion = read("matrix_conversion")
    summaries = read("cohort_summary")
    group_s = first.query("Start == 'S'")
    main = pop.query("Year == 4 and Scenario == 'Open baseline'").merge(eq[["Substance","R0","CriticalMultiplier","Active"]],
        on="Substance",suffixes=("","Eq"))
    yield "## Four-year population and equilibrium"
    yield table(["Substance","S","U","A","R","Eq. active","Peer-only $R_0$","Critical multiplier"],
            [(x.Substance,*(f"{getattr(x,k):.1f}" for k in ["S","U","A","R","ActiveEq"]),
              f"{x.R0:.3f}",f"{x.CriticalMultiplier:.2f}") for x in main.itertuples()])
    yield "Equilibrium counts refer to the positive-initiation open model. Thresholds use zero independent initiation."
    for name,cap in (("population","Open-campus compartment trajectories"),("bifurcations",
        "Peer multipliers. Solid colored branches are stable; dashed colored branches are unstable. Gray curves show positive initiation.")):
        yield f'![{cap}](outputs/figures/{name}.png){{width=100%}}'
    yield "## Individual results"
    yield table(["Substance","Income","Start","Ever A (%)","End A (%)","A months"],
                [(r.Substance,r.Income,r.Start,f"{100*r.EverA:.2f}",f"{100*r.EndA:.2f}",f"{r.MonthsA:.2f}")
                 for r in first.query("Start in ['S','U']").itertuples()])
    opioid = group_s.query("Substance == 'Unprescribed Opioids'").iloc[0]
    opioid_u = first.query("Substance == 'Unprescribed Opioids' and Income == 'Lower income' and Start == 'U'").iloc[0]
    yield (f"In the lower-income recovery scenario, opioids yield {opioid.EverA:.1%} first observed addiction from $S$ "
           f"versus {opioid_u.EverA:.1%} from $U$. Starting state changes the outcome because someone in $S$ must first initiate.")
    yield table(["Substance","Event","Expected count","Demo count","Repeated mean","Cohort SD"],
                [(r.Substance,r.Outcome,f"{r.ExpectedCount:.1f}",r.DemoCount,
                  f"{r.MeanCount:.1f}",f"{r.CohortSD:.1f}") for r in summaries.itertuples()])
    yield "EverA includes students already in A at entry. The example count comes from the stored first cohort; the last column measures repetition variability."
    yield "## Help-center comparison"
    yield table(["Substance","Coverage","Income","Change A months","Change endpoint A (pp)"],
        [(r.Substance,r.Scenario,r.Income,f"{r.ChangeMonthsA:+.2f}",f"{100*r.ChangeEndA:+.2f}")
         for r in interventions.query("Strength == .5 and Start == 'Mixed'").itertuples()])
    yield '![Reduction relative to baseline at moderate help-center strength](outputs/figures/help_center.png){width=93%}'
    sensitivity = read("individual_sensitivity").query("Income == 'Lower income' and Outcome == 'MonthsA'")
    top = sensitivity.loc[sensitivity.Elasticity.abs().groupby(sensitivity.Substance).idxmax()]
    yield "### Sensitivity findings"
    yield table(["Substance","Largest absolute A-month elasticity from S","Signed elasticity"],
                [(r.Substance,r.Parameter.replace("_"," "),f"{r.Elasticity:+.2f}") for r in top.itertuples()])
    yield '![Selected normalized elasticities under 20 percent perturbations](outputs/figures/sensitivity.png){width=100%}'
    scenario = read("scenarios").query("Substance == 'Alcohol' and Income == 'Lower income'")
    yield "### Observation interval and peer environment"
    yield table(["Alcohol scenario","Ever A from S (%)","End A from S (%)","A months from S"],
        [(r.Scenario,f"{100*r.FromSEverA:.2f}",f"{100*r.FromSEndA:.2f}",f"{r.FromSMonthsA:.2f}")
         for r in scenario.itertuples()])
    yield ("At a fixed force, the graduation distribution is unchanged by the interval if the last observation is at year four. "
           "The visit and occupation metrics depend on the intervening observation grid. "
           "The same scenario comparisons are exported for both incomes and all substances.")
    spectra = read("threshold_branches").query("Substance == 'Alcohol' and AlphaRatio == 0")
    spectra = spectra.query("Branch == 'Substance-free'").copy()
    threshold = eq.iloc[0].CriticalMultiplier
    below = spectra[spectra.Multiplier<threshold-1e-8].iloc[-1]
    above = spectra[spectra.Multiplier>threshold+1e-8].iloc[0]
    yield "### Example of stability exchange"
    yield (f"For alcohol, the dominant real eigenvalue of the substance-free branch changes from "
           f"{below.MaxEigenvalue:+.4f} at {below.Multiplier:.3f} times baseline peer rates to "
           f"{above.MaxEigenvalue:+.4f} at {above.Multiplier:.3f} times baseline. "
           "The full spectral table gives all eigenvalues for every evaluated branch.")
    yield "## Legacy result audit and numerical checks"
    yield table(["Substance","Legacy 4y from S","Legacy lifetime S","Legacy lifetime U","Active yrs","A yrs"],
                [(r.Substance,f"{r.FirstA4FromS:.2%}",f"{r.FirstAFromS:.2%}",f"{r.FirstAFromU:.2%}",
                  f"{r.YearsActiveFromS:.3f}",f"{r.YearsAFromS:.3f}") for r in legacy.itertuples()])
    yield table(["Substance","Quoted threshold","Relapse-adjusted","Notebook without relapse"],
                [(r.Substance,f"{r.QuotedR0:.2f}",f"{r.ReproducedR0:.3f}",f"{r.NotebookNoRelapseR0:.3f}")
                 for r in legacy.itertuples()])
    yield ("The old first-passage and occupation results reproduce at their stated precision. The quoted threshold series "
           "does not match either the current relapse-adjusted model or the archived notebook's no-relapse formula. "
           "Its exact provenance is unavailable. We use the threshold derived from the original rates and current equations. "
           f"The largest absolute one-step Euler/exponential difference is {conversion.MaxOneStepAbsDifference.max():.4g}. "
           "Tests verify conservation and positivity, normalized/count agreement, equilibrium and threshold checks, "
           "transition stochasticity and absorption, reproducibility, and agreement between stochastic and analytical outputs.")
    yield "## Baseline transition matrices"
    mats = pd.read_csv(OUTPUTS/"matrices/monthly.csv").query("Scenario == 'Baseline'")
    for (substance,group), rows in mats.groupby(["Substance","Income"],sort=False):
        yield f"### {substance}, {group.lower()}"
        yield table(["From","S","U","A","R"],[(r.From,*(f"{getattr(r,k):.6f}" for k in ["S","U","A","R"]))
                                             for r in rows.itertuples()])
    yield "## Baseline rates and initial conditions"
    provenance = read("parameters")
    base_rates = provenance.pivot(index="Substance", columns="Parameter", values="Value")
    ordered = ["mu","alpha","beta_U","beta_A","gamma","delta_1","delta_2","rho"]
    yield table(["Drug",r"$\mu$",r"$\alpha$",r"$\beta_U$",r"$\beta_A$",r"$\gamma$",
                 r"$\delta_1$",r"$\delta_2$",r"$\rho$"],
        [(name.replace("Unprescribed Opioids","Opioids").replace("Nicotine (Vaping)","Vaping"),*(f"{v:.3g}" for v in row[ordered])) for name,row in base_rates.iterrows()])
    yield table(["Substance","Initial S","Initial U","Initial A","Initial R"],[(r.Substance,r.S,r.U,r.A,r.R)
        for r in pop.query("Year == 0 and Scenario == 'Open baseline'").itertuples()])
    yield "Rates are per year. Provenance and definitions are recorded row by row in the accompanying CSV."


def appendix():
    src = (ROOT/"DERIVATIONS.md").read_text()
    # Convert explicit GitHub inline math to portable Pandoc math.
    src = re.sub(r'\$\x60(.*?)\x60\$',r'$\1$',src)
    src = re.sub(r'~~~mermaid\n.*?\n~~~',
                 r'$A$ exits to $R$ on first recovery or to $D$ on departure.',src,flags=re.S)
    src = "\n".join(line for line in src.splitlines()[4:] if not line.startswith("["))
    src = src.replace("| Unprescribed opioids |", "| Opioids |")
    return "\n".join("### "+line[4:] if line.startswith("### ") else
                     "## "+line[3:] if line.startswith("## ") else line for line in src.splitlines())


if __name__ == "__main__":
    main = (REPORT/"study.md").read_text().replace("<<RESULTS>>","\n\n".join(result_sections()))
    final = main + "\n\n\\appendix\n\n# Full derivations and earlier SUARD work\n\n"+appendix()
    final += r'''

## Extensions

Under changing peers, let $P_n=\exp(Q(t_n)\Delta)$ with the generator held constant over each step.
Repeated conditioning gives $\mathbf{p}_n=\mathbf p_0P_0\cdots P_{n-1}$.
The scenario table evaluates the population-driven version at month midpoints. The shortcut
$\exp(\int Q)$ generally does not solve the variable-rate forward equation unless the generators
commute appropriately. A fixed constant generator instead has the semigroup property.

One possible treatment compartment $H_{\mathrm{trt}}$ would add entry $A\to H_{\mathrm{trt}}$
at a service-uptake rate, successful completion $H_{\mathrm{trt}}\to R$ and dropout
$H_{\mathrm{trt}}\to A$ at separate rates, plus a decision about whether students in care contribute
to peer exposure. The available inputs do not identify these rates. We retain the controlled
two-rate help-center scenario for the main comparison.

# References
'''
    with tempfile.TemporaryDirectory(prefix="suar-report-") as tmp:
        draft = Path(tmp)/"report.md"
        draft.write_text(final)
        subprocess.run(["pandoc",str(draft),"--from=markdown+tex_math_dollars+raw_tex",
                        "--standalone","--citeproc","--bibliography=report/references.bib",
                        "-o","report/main.tex"],cwd=ROOT,check=True)
        for _ in range(3):
            result=subprocess.run(["pdflatex","-interaction=nonstopmode","-halt-on-error",
                                   f"-output-directory={tmp}","report/main.tex"],
                                  cwd=ROOT,text=True,stdout=subprocess.PIPE)
            if result.returncode:
                raise RuntimeError(result.stdout[-5000:])
        (REPORT/"report.pdf").write_bytes((Path(tmp)/"main.pdf").read_bytes())
        messages = [line for line in (Path(tmp)/"main.log").read_text(errors="replace").splitlines()
                    if any(key in line for key in ("Overfull","LaTeX Warning","Package hyperref Warning"))]
        (OUTPUTS/"logs"/"latex.txt").write_text("\n".join(messages) or "No overfull boxes or LaTeX warnings.\n")
