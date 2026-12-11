"""Build and execute a portable notebook with embedded model code and data."""
import ast
import json
from pathlib import Path

import nbformat
from nbclient import NotebookClient

ROOT=Path(__file__).resolve().parents[1]
DEST=ROOT/"final_submission"
CELLS=[]


def md(text):
    CELLS.append(nbformat.v4.new_markdown_cell(text))


def code(text):
    CELLS.append(nbformat.v4.new_code_cell(text))


def pieces(path,names,imports):
    text=(ROOT/path).read_text()
    section=[]
    for node in ast.parse(text).body:
        name=getattr(node,"name",None)
        if isinstance(node,ast.Assign):
            name=getattr(node.targets[0],"id",None)
        if name in names:
            lines=text.splitlines()
            start=min([node.lineno]+[d.lineno for d in getattr(node,"decorator_list",[])])
            section.append("\n".join(lines[start-1:node.end_lineno]))
    return imports+"\n\n"+"\n\n".join(section)


def embedded(name,source):
    quote="'''"
    assert quote not in source
    code(f"register({name!r}, r{quote}\n{source.strip()}\n{quote})")


md("""# MATH 4470 · Final analysis

We ask how social influence, starting state and recovery access affect substance use among college students. The open-campus SUAR ODE feeds time-varying monthly exposure into a separate fixed-cohort Markov chain.

The data transcribed from [Arria et al., Table 1](https://doi.org/10.1080/00952990.2017.1310219) are embedded below, along with the source needed to run the complete analysis. Only NumPy, SciPy, pandas and Matplotlib are needed in addition to the notebook environment. Run from top to bottom in Jupyter or Colab. The notebook writes regenerated outputs to a temporary folder. The full report provides algebra, source definitions and limitations.

## Embedded implementation
The following code cells register the source modules in memory. The numerical outputs below run this same code.""")
code("""from pathlib import Path
import tempfile
import sys
import types

workspace = tempfile.TemporaryDirectory(prefix="math4470-")
work = Path(workspace.name)

def register(name, source):
    module = types.ModuleType(name)
    module.__file__ = str(work.joinpath(*name.split(".")).with_suffix(".py"))
    sys.modules[name] = module
    exec(compile(source, module.__file__, "exec"), module.__dict__)

package = types.ModuleType("final_model")
package.__path__ = []
sys.modules["final_model"] = package
""")
embedded("SUAR_Model",pieces("SUAR_Model.py",{"param_names","make_substance","substances"},""))
embedded("suard",pieces("suard.py",{"GROUPS","RISKS","WEIGHTS","TOL","integrate","College"},
"""from dataclasses import dataclass
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from SUAR_Model import param_names
S,U,A,R,D = range(5)"""))
embedded("individual_dtmc",pieces("individual_dtmc.py",{"STATES","absorb","exact"},
                                 "import numpy as np\nfrom suard import A,R,S,U"))
embedded("run_all",pieces("run_all.py",{"population_results"},
"""import numpy as np
from SUAR_Model import param_names
from suard import U,A,College
from individual_dtmc import STATES
ONE = np.ones((1,3))
CONFIG = {"help_strengths":[.25,.5,1.],"relapse_reduction_per_strength":.4}"""))
embedded("final_model.model",(ROOT/"final_model/model.py").read_text())
embedded("final_model.analysis",(ROOT/"final_model/analysis.py").read_text())
md("""## Data and constrained fit

Fit one shared scale of the initiation triple for marijuana and the nonmedical prescription analgesic proxy. In the objective, Year 2 and Year 3 residuals are divided by the reported standard errors. Year 4 is held out. The prediction is $1-\\sum_g w_g z_{g,m+12}/\\sum_g w_g z_{g,m}$; $z_{g,m}$ is the product of the first $m$ monthly susceptible stay probabilities. Progression and recovery literature motivates separate rates but does not supply estimates for these particular states. Alcohol and vaping retain the historical scale.""")
csv=(DEST/"data/initiation_targets.csv").read_text()
code(f"""from IPython.display import Image, display
from final_model.analysis import analyze

target_file = work / "incidence.csv"
target_file.write_text({csv!r})
output = work / "model_outputs"
results = analyze(output, targets_path=target_file)
display(results["calibration"].round(4))
display(results["optimizer"].round(5))
display(results["refinement"].round(4))
display(Image(filename=str(output/"figures"/"Calibration.png")))""")
md("""## Population equilibrium, bifurcations and trajectories
With $a^*=ku^*$ and $r^*=\\ell u^*$, set $H=1+k+\\ell$ and $B=\\beta_U+k\\beta_A$. The scalar balance is $HB(u^*)^2+(\\mu H+H\\alpha-B)u^*-\\alpha=0$. When $\\alpha=0$, the nonzero branch crosses the zero branch at the peer multiplier $1/R_0$. Solid colored curves are stable, dashed colored curves are unstable. The gray positive-initiation curve is a separate baseline response.""")
code("""display(results["equilibria"].round(4))
display(results["threshold_branches"].query("Substance=='Alcohol' and AlphaRatio==0").iloc[65:71])
display(results["population"].query("Year==4").round(2))
for filename in ("Population","Bifurcations"):
    display(Image(filename=str(output/"figures"/f"{filename}.png")))""")
md("""## Ordered monthly matrices and first passage
The Markov chain uses $\\phi_{g,n+1}=\\phi_{g,n}P_{g,n}$ in chronological order. Making the target absorbing gives its CDF, and taking successive differences gives the first-passage masses. Restrict waiting time at graduation or condition on observing a hit. Use the unmodified chain for occupation and transition counts.""")
code("""matrices=results["monthly_matrices"]
display(matrices.query("Substance=='Alcohol' and Group=='Low peer / Low access' and Month in [0,47]").round(5))
display(results["first_passage"].query("Substance=='Alcohol' and Group=='Low peer / Low access' and Start=='S'").iloc[::12].round(5))
cols=["Substance","Start","FirstNewA","ConditionalMonthsToA","RestrictedMonthsToA","MonthsA","MonthsAGivenEver"]
display(results["individual"].query("Group=='Low peer / Low access' and Start in ['S','U']")[cols].round(3))
display(results["individual"].query("Group=='Low peer / Low access' and Start in ['A','R']")[
    ["Substance","Start","HitR","HitU","ConditionalMonthsToR","ConditionalMonthsToU","Recoveries","Relapses","Cessations"]].round(3))""")
md("""## Fixed cohort simulation
We record 1,000 trajectories per substance in the first draw and repeat 150 cohorts. The means and Monte Carlo standard errors compare simulated and analytical results, while cohort quantiles describe between-cohort variability under the model assumptions.""")
code("""display(results["trajectories"].iloc[:5,:14])
display(results["cohort_summary"][["Substance","Measure","Expected","Demo","MCMean","MCSE","CohortSD"]].round(3))
display(results["group_cohort"].round(4))""")
md("""## Intervention, sensitivity and validation
Compare prevention, progression reduction and recovery support both with fixed external exposure and with revised campus trajectories. Recovery access and peer susceptibility vary by design. The weekly and frozen-peer scenarios quantify two distinct choices. The original versus revised cohort tables use the same architecture, changing only the fitted rates.""")
code("""cols=["Substance","Mechanism","Scope","DeltaNewUse","DeltaNewA","DeltaMonthsA"]
display(results["interventions"].query("Group=='Low peer / Low access' and Strength==0.4")[cols].round(4))
display(results["robustness"].query("Scenario in ['Weekly','Average peers']").groupby("Scenario")[
    ["DeltaNewUse","DeltaNewA","DeltaMonthsA"]].agg(["min","max"]).round(5))
display(results["elasticity"].query("Group=='Low peer / Low access' and Outcome=='MonthsA'").head(12).round(3))
for filename in ("Interventions","Sensitivity"):
    display(Image(filename=str(output/"figures"/f"{filename}.png")))
print((output/"data"/"validation.txt").read_text())""")
md("""## Conclusions
Campus results identify a peer-only threshold. The fixed cohort separates lifetime-to-date use at graduation from current use and new addiction. Starting in casual use changes the relative probability, timing and duration of addiction. Prevention, progression reduction and recovery support target different parts of the pathway. The target data, the initial state mix, and the recovery-access scenarios limit how far these numerical comparisons generalize.""")

notebook=nbformat.v4.new_notebook(cells=CELLS,metadata={"kernelspec":{"name":"python3","display_name":"Python 3","language":"python"}})
for i,cell in enumerate(notebook.cells,1):
    cell.id=f"math4470-{i}"
NotebookClient(notebook,timeout=300,kernel_name="python3",resources={"metadata":{"path":str(DEST)}}).execute()
nbformat.write(notebook,DEST/"Model_Analysis.ipynb")
