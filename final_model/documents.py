"""Build the final report and speaker-notes PDFs from the submission data."""
from pathlib import Path
import re
import subprocess
import tempfile

import pandas as pd

from final_model.analysis import ROOT,SUBMISSION
from report.build_report import table


def read(name):
    return pd.read_csv(SUBMISSION/"data"/f"{name}.csv")


def short(name):
    return name.replace("Unprescribed Opioids","Opioids").replace("Nicotine (Vaping)","Vaping")


def results():
    calibration=read("calibration")
    yield "## Iterative refinement"
    yield table(["Substance","Year","Role","Observed","Original","Revised"],
        [(short(r.Substance),r.Year,r.Role,f"{r.Observed:.1%}",f"{r.Original:.2%}",f"{r.Final:.2%}")
         for r in calibration.itertuples()])
    yield table(["Substance","Scale","Original active","Final active","Original $R_0$","Final $R_0$"],
        [(short(r.Substance),f"{r.Scale:.3f}",f"{r.OriginalCampusActive:.1f}",f"{r.FinalCampusActive:.1f}",
          f"{r.OriginalR0:.3f}",f"{r.FinalR0:.3f}") for r in read("refinement").itertuples()])
    yield ("Active counts are open-campus year-four values. Marijuana's fitted scale falls and the opioid proxy's rises. "
           "Marijuana's withheld Year 4 remains overpredicted, consistent with a single scale failing to reproduce the whole decline. "
           "The opioid comparison is proxy-based. All four optimization starts reached the same scale for each fitted substance to the reported precision.")
    yield "![Study incidence and model comparison. Shaded region marks the withheld year.](figures/Calibration.png){width=90%}"
    yield "## Open campus outcomes"
    eq=read("equilibria")
    pop=read("population").query("Year==4 and Scenario=='Open baseline'")
    yield table(["Substance","S","U","A","R","Equil. active","Critical multiple"],
        [(short(r.Substance),*(f"{getattr(r,k):.1f}" for k in "SUAR"),f"{e.Active:.1f}",f"{e.CriticalMultiplier:.2f}")
         for r,e in zip(pop.itertuples(),eq.itertuples())])
    yield r"\clearpage"
    yield "![Revised campus trajectories by compartment](figures/Population.png){width=78%}"
    yield "![Solid colored branches are stable; dashed colored branches are unstable. The dotted gray curve uses positive independent initiation.](figures/Bifurcations.png){width=100%}"
    yield r"\clearpage"
    yield "## Fixed cohorts and Monte Carlo comparison"
    cohort=read("cohort_summary")
    count=["PriorUse","NewUse","EverUse","EndActive","NewA","EverA","EndA"]
    for name,rows in cohort.groupby("Substance",sort=False):
        data=rows.set_index("Measure")
        yield f"### {short(name)}"
        labels={"PriorUse":"Had used at entry","NewUse":"New initiation","EverUse":"Ever used by graduation",
                "EndActive":"Active at graduation","NewA":"New addiction","EverA":"Ever observed in A",
                "EndA":"Addicted at graduation","MonthsA":"Mean A months","MonthsActive":"Mean active months"}
        yield table(["Outcome","Expected","Example draw","MC mean","MC SE"],
            [(labels[k],f"{data.loc[k,'Expected']:.2f}",f"{data.loc[k,'Demo']:.2f}",
              f"{data.loc[k,'MCMean']:.2f}",f"{data.loc[k,'MCSE']:.2f}") for k in (*count,"MonthsActive","MonthsA")])
    yield ("Prior use counts everyone outside S at entry. New addiction excludes entrants already in A, "
           "and ever observed in A includes them. The last two table rows are months per student, all other values are counts. "
           "Cohort interval estimates and group-specific outcomes are supplied in the machine-readable tables.")
    yield "## Likelihood, speed, and persistence"
    individual=read("individual").query("Start in ['S','U'] and Group=='Low peer / Low access'")
    yield table(["Substance","Start","First A (%)","Conditional wait (months)","A months","A months given hit"],
        [(short(r.Substance),r.Start,f"{100*r.FirstNewA:.2f}",f"{r.ConditionalMonthsToA:.2f}",
          f"{r.MonthsA:.2f}",f"{r.MonthsAGivenEver:.2f}") for r in individual.itertuples()])
    opioids=individual.query("Substance=='Unprescribed Opioids'").set_index("Start")
    vaping=individual.query("Substance=='Nicotine (Vaping)'").set_index("Start")
    yield (f"From S, vaping produces a higher first-hit probability than opioids in this group "
           f"({vaping.loc['S','FirstNewA']:.1%} versus {opioids.loc['S','FirstNewA']:.1%}). "
           f"From U the comparison reverses ({vaping.loc['U','FirstNewA']:.1%} versus "
           f"{opioids.loc['U','FirstNewA']:.1%}), and opioids have shorter conditional wait and more "
           "unconditional addicted months in that starting group. The difference between entry from S and from U "
           "shows where initiation and progression enter the results.")
    yield "## Intervention and sensitivity"
    inter=read("interventions").query("Strength==.4 and Scope=='Individual only'")
    changes=inter.groupby(["Substance","Mechanism"])[["DeltaNewUse","DeltaNewA","DeltaMonthsA"]].mean().reset_index()
    yield table(["Substance","Mechanism","Change new use (pp)","Change new A (pp)","Change A months"],
        [(short(r.Substance),r.Mechanism,f"{100*r.DeltaNewUse:+.2f}",f"{100*r.DeltaNewA:+.2f}",
          f"{r.DeltaMonthsA:+.2f}") for r in changes.itertuples()])
    yield "![Controlled comparisons holding peer exposure fixed.](figures/Interventions.png){width=100%}"
    robustness=read("robustness")
    for name in ("Average peers","Weekly","Campus starts all S","All initially S"):
        sub=robustness.query("Scenario==@name")
        yield (f"**{name}.** Maximum absolute change across substances and groups was "
               f"{100*sub.DeltaNewA.abs().max():.2f} percentage points in new addiction and "
               f"{sub.DeltaMonthsA.abs().max():.3f} expected addicted months.")
    yield "![Centered sensitivity in the low-peer, low-access scenario.](figures/Sensitivity.png){width=95%}"
    yield "## Numerical checks and reproducibility"
    yield ("The ODE is compared with tighter integration tolerances, an independent numerical root, and a finite-difference reduced Jacobian. "
           "Eigenvalues verify the change of stability on opposite sides of the threshold. All monthly scenario matrices are checked, "
           "and first exits are cross-checked against the transient products. Simulation means and cohort variances agree with analytical "
           "calculations within predetermined tolerances. Output tables include the full ordered matrices and monthly CDF and mass series.")


def compile_document(markdown,target,log_name,citations=False):
    with tempfile.TemporaryDirectory(prefix="suar-submission-") as temp:
        source=Path(temp)/"input.md"
        source.write_text(markdown)
        command=["pandoc",str(source),"--from=markdown+tex_math_dollars+raw_tex","--standalone",
                 "-o",target+".tex"]
        if citations:
            command.extend(["--citeproc","--bibliography=references.bib"])
        subprocess.run(command,cwd=SUBMISSION,check=True)
        for _ in range(3 if citations else 2):
            proc=subprocess.run(["pdflatex","-interaction=nonstopmode","-halt-on-error",
                f"-output-directory={temp}",target+".tex"],cwd=SUBMISSION,text=True,stdout=subprocess.PIPE)
            if proc.returncode:
                raise RuntimeError(proc.stdout[-4500:])
        (SUBMISSION/(target+".pdf")).write_bytes((Path(temp)/(target+".pdf")).read_bytes())
        message=[line for line in (Path(temp)/(target+".log")).read_text(errors="replace").splitlines()
                 if any(token in line for token in ("Overfull","LaTeX Warning","Package hyperref Warning"))]
        (SUBMISSION/"data"/log_name).write_text("\n".join(message) or "No overfull boxes or LaTeX warnings.\n")


def build_report():
    src=(ROOT/"final_model/workings.md").read_text().replace("<<RESULTS>>","\n\n".join(results()))
    old=(ROOT/"DERIVATIONS.md").read_text()
    old=re.sub(r'\$\x60(.*?)\x60\$',r'$\1$',old)
    old=re.sub(r'~~~mermaid\n.*?\n~~~',r'$A$ can exit to $R$ or $D$.',old,flags=re.S)
    old="\n".join(line for line in old.splitlines()[4:] if not line.startswith("["))
    old=old.replace("| Unprescribed opioids |","| Opioids |")
    appendix=("\n\n\\appendix\n\n# Earlier exploratory work\n\n"
              "The following preserves the earlier SIR motivation and SUARD continuous-time algebra. "
              "Its group model and random departure outcomes are historical explorations. They are distinct from the "
              "primary fixed-entry monthly model in this report.\n\n"+old)
    compile_document(src.replace("\n# References\n",appendix+"\n\n# References\n"),
                     "Mathematical_Workings","latex_validation.txt",True)


if __name__=="__main__":
    build_report()
