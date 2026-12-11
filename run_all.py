"""Regenerate final numerical results using the project configuration."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.integrate import quad_vec
from scipy.linalg import expm

from SUAR_Model import param_names, substances
from individual_dtmc import STATES, exact, sample, transition, wilson
from suard import A, S, U, College, individual
from validate_analysis import validate

ROOT = Path(__file__).resolve().parent
CONFIG = json.loads((ROOT / "config/scenarios.json").read_text())
ONE = np.ones((1, 3))
MONTHS = CONFIG["months"]
STEP = 1/12
GROUPS = CONFIG["recovery_access"]
HISTORICAL_R0 = [.75, .70, .43, .21]
KEYS = ("EverA", "EndA", "MonthsA", "MonthsActive", "EndActive")


def pairs(frame, initial):
    return frame.sol(initial).reshape(4, -1)[1:3] / 1000


def modify(rates, group, coverage="Baseline", strength=0):
    result = rates.copy()
    result[6] *= GROUPS[group]
    if coverage == "Universal" or (coverage == "Targeted" and group == "Lower income"):
        result[6] *= 1 + strength
        result[7] *= 1 - CONFIG["relapse_reduction_per_strength"]*strength
    return result


def flatten_matrix(name, group, scenario, strength, matrix):
    return [dict(Substance=name, Income=group, Scenario=scenario, Strength=strength,
                 From=state, **dict(zip(STATES, row))) for state, row in zip(STATES, matrix)]


def analyze(destination):
    for directory in ("tables", "figures", "matrices", "logs"):
        (destination/directory).mkdir(parents=True, exist_ok=True)
    records = {k: [] for k in ("population", "equilibria", "threshold_branches", "peer_environment",
               "individual", "simulation", "trajectories", "cohorts", "interventions",
               "individual_sensitivity", "population_sensitivity", "scenarios",
               "legacy_audit", "parameters", "matrix_conversion", "population_intervention",
               "income_gap_sensitivity", "cohort_summary")}
    matrices = []
    rng = np.random.default_rng(CONFIG["seed"])

    for (name, info), historical_r0 in zip(substances.items(), HISTORICAL_R0):
        model = College.build(info, ONE)
        rates = model.rates[0]
        initial = model.initial[0]/1000
        _, alpha, bu, ba, gamma, d1, d2, rho = rates
        eq = model.equilibrium()[0]
        base = model.solve()
        environments = {"Average": quad_vec(lambda t: pairs(base, t)[:, 0], 0, 4)[0]/4,
                        "Initial": initial[1:3], "Equilibrium": eq[1:3]/1000}
        for key, peer in environments.items():
            records["peer_environment"].append(dict(Substance=name, Scenario=key, U=peer[0],
                                                     A=peer[1], Lambda=alpha+rates[2:4]@peer))
        population_results(name, info, model, eq, base, records)
        legacy_results(name, model, historical_r0, records)
        for key, value, definition in zip(param_names, rates,
                ("turnover", "independent initiation", "peer influence from U", "peer influence from A",
                 "U to A progression", "U to R cessation", "A to R recovery", "R to U relapse")):
            records["parameters"].append(dict(Substance=name, Parameter=key, Definition=definition,
                Value=value, Unit="per year", Source="Historical SUAR_Model.py",
                PopulationStudied="No cohort fit; U.S. college literature gives context",
                Horizon="Continuous yearly intensity",
                Conversion="DTMC exp(Q/12); mu removed for fixed cohort",
                Limitation="Rate not identified by observed prevalence", Status="Hypothetical"))
        for group in GROUPS:
            labels = dict(Substance=name, Income=group)
            local = modify(rates, group)
            p, q = transition(local, environments["Average"])
            expected = exact([p]*MONTHS)
            matrices.extend(flatten_matrix(name, group, "Baseline", 0, p))
            euler = np.eye(4)+STEP*q
            records["matrix_conversion"].append(dict(**labels, MinEuler=euler.min(),
                MaxOneStepAbsDifference=np.max(np.abs(euler-p)),
                ExactEndA=expected["EndA"][S], EulerEndA=exact([euler]*MONTHS)["EndA"][S]))
            stopped_q = q.copy()
            stopped_q[A] = 0
            continuous_hit = expm(4*stopped_q)[:, A]
            for start, weights in zip((*STATES, "Mixed"), (*np.eye(4), initial)):
                records["individual"].append(dict(**labels, Start=start,
                    **{key: weights@v for key,v in expected.items()},
                    ContinuousEverA=weights@continuous_hit))
            group_simulation(rng, p, initial, labels, records)
            comparisons(name, group, model, base, local, rates, environments, p, initial,
                        records, matrices)

    summarize(records)
    for key, rows in records.items():
        pd.DataFrame(rows).to_csv(destination/"tables"/f"{key}.csv", index=False, float_format="%.10g")
    pd.DataFrame(matrices).to_csv(destination/"matrices"/"monthly.csv", index=False, float_format="%.13g")
    graphics(destination, {key: pd.DataFrame(rows) for key, rows in records.items()})


def population_results(name, info, model, eq, base, records):
    alternative = dict(info, y0=[1000, 0, 0, 0])
    yearly = np.linspace(0, 4, 49)
    for scenario, solution in (("Open baseline", base), ("Open all S", College.build(alternative, ONE).solve()),
                               ("Closed baseline", College.build(info, ONE, fixed=True).solve())):
        for year, counts in zip(yearly, solution.sol(yearly).T):
            records["population"].append(dict(Substance=name, Scenario=scenario, Year=year,
                **dict(zip(STATES, counts)), Active=counts[U]+counts[A], ActivePercent=(counts[U]+counts[A])/10))
    k, ell, loss = (v.item() for v in model.coefficients())
    records["equilibria"].append(dict(Substance=name, **dict(zip(STATES, eq)), Active=eq[U]+eq[A],
        R0=model.threshold(), CriticalMultiplier=1/model.threshold(), k=k, ell=ell, d=loss,
        MaxEigenvalue=np.linalg.eigvals(model.jacobian(eq[None,:])).real.max()))
    for multiplier in sorted(set(np.linspace(0, 1.5/model.threshold(), 151))|{1/model.threshold(), 1}):
        for alpha_ratio in (0, .25, 1):
            candidate = College(model.rates.copy(), model.initial, model.groups)
            candidate.rates[:,1] *= alpha_ratio
            candidate.rates[:,2:4] *= multiplier
            for branch, counts in candidate.homogeneous_branches().items():
                eig = np.linalg.eigvals(candidate.jacobian(counts))
                records["threshold_branches"].append(dict(Substance=name, Multiplier=multiplier,
                    AlphaRatio=alpha_ratio, Branch=branch, ActivePercent=counts[0,1:3].sum()/10,
                    Physical=counts.min()>=-1e-8, MaxEigenvalue=eig.real.max(),
                    **{f"Eigen{i}": str(x) for i,x in enumerate(eig)}))
    baseline = base.sol(4)[1:3].sum()
    for j, key in enumerate(param_names):
        low_high = []
        for modifier in (.8, 1.2):
            varied = College(model.rates.copy(), model.initial, model.groups)
            varied.rates[:,j] *= modifier
            low_high.append(varied.solve().sol(4)[1:3].sum())
        records["population_sensitivity"].append(dict(Substance=name, Parameter=key,
            Low=low_high[0], High=low_high[1], Elasticity=np.diff(low_high).item()/(.4*baseline)))
    for strength in CONFIG["help_strengths"]:
        varied = College(model.rates.copy(), model.initial, model.groups)
        varied.rates[:,6] *= 1+strength
        varied.rates[:,7] *= 1-CONFIG["relapse_reduction_per_strength"]*strength
        for scenario, counts in (("Baseline", base.sol(4)), ("Help center", varied.solve().sol(4))):
            records["population_intervention"].append(dict(Substance=name, Strength=strength, Scenario=scenario,
                Year4Active=counts[U]+counts[A], Year4Addicted=counts[A]))


def legacy_results(name, model, historical_r0, records):
    pop = model.solve(end=100)
    markov = individual(model, pop, 0, end=100)
    end = markov.sol(100)
    _, _, bu, ba, gamma, d1, d2, _ = model.rates[0]
    mu = model.rates[0,0]
    old_no_relapse = (bu+gamma*ba/(mu+d2))/(mu+gamma+d1)
    records["legacy_audit"].append(dict(Substance=name, QuotedR0=historical_r0,
        ReproducedR0=model.threshold(), NotebookNoRelapseR0=old_no_relapse,
        FirstA4FromS=markov.sol(4)[30+A], FirstAFromS=end[30+A], FirstAFromU=end[35+A],
        YearsAFromS=end[40], YearsActiveFromS=quad_vec(lambda t: markov.sol(t)[[U,A]].sum(),0,100)[0]))


def group_simulation(rng, p, initial, labels, records):
    size = CONFIG["group_size"]
    reps = CONFIG["replicates"]
    starts = rng.choice(4, size=size*reps, p=initial)
    paths = sample(p, starts, rng.random((size*reps, MONTHS)))
    for student, path in enumerate(paths[:size], 1):
        records["trajectories"].append(dict(**labels, Student=student,
            **{f"M{i}":STATES[state] for i,state in enumerate(path)}))
    event = (paths==A).any(axis=1).reshape(reps,size)
    for outcome, values in (("EverA",event), ("EndA",(paths[:,-1]==A).reshape(reps,size))):
        for rep,count in enumerate(values.sum(axis=1),1):
            records["cohorts"].append(dict(**labels, Outcome=outcome, Replicate=rep, Count=count))
    for start, code in (("Mixed",None),("S",S),("U",U)):
        selected = paths if code is None else paths[starts==code]
        for outcome, values in (("EverA",(selected==A).any(axis=1)), ("EndA",selected[:,-1]==A),
                                ("MonthsA",(selected[:,:-1]==A).sum(axis=1))):
            if outcome=="MonthsA":
                estimate = values.mean()
                se = values.std(ddof=1)/np.sqrt(len(values))
                low,high = estimate-1.96*se,estimate+1.96*se
            else:
                estimate,se,low,high = wilson(values)
            records["simulation"].append(dict(**labels, Start=start, Outcome=outcome,
                N=len(values), Estimate=estimate, SE=se, Low95=low, High95=high))


def comparisons(name, group, model, base, local, rates, environments, p, initial, records, matrices):
    labels = dict(Substance=name, Income=group)
    peer = environments["Average"]
    reference = exact([p]*MONTHS)
    for coverage, strength in [("Baseline", 0)]+[(c,s) for c in ("Universal","Targeted")
                                                   for s in CONFIG["help_strengths"]]:
        adjusted = modify(rates, group, coverage, strength)
        altered,_ = transition(adjusted, peer)
        if coverage != "Baseline":
            matrices.extend(flatten_matrix(name, group, coverage, strength, altered))
        result = exact([altered]*MONTHS)
        for start, weights in (("S",np.eye(4)[S]), ("U",np.eye(4)[U]), ("Mixed",initial)):
            records["interventions"].append(dict(**labels, Scenario=coverage, Strength=strength,
                Start=start, Delta2=adjusted[6], Rho=adjusted[7],
                **{key:weights@result[key] for key in KEYS},
                **{f"Change{key}":weights@(result[key]-reference[key]) for key in KEYS}))
    scenarios = [(key,[transition(local,value)[0]]*MONTHS,STEP,initial)
                 for key,value in environments.items()]
    for step in (1/52,.25,1):
        scenarios.append((f"{step:.6g} year steps",
            [transition(local,peer,step)[0]]*round(4/step),step,initial))
    scenarios.append(("Month-specific peers",[transition(local,pairs(base,(i+.5)*STEP)[:,0])[0]
                      for i in range(MONTHS)],STEP,initial))
    scenarios.append(("Initially all S",[p]*MONTHS,STEP,np.eye(4)[S]))
    for scenario, sequence, step, start in scenarios:
        result=exact(sequence,step)
        records["scenarios"].append(dict(**labels, Scenario=scenario, StepYears=step,
             **{f"Mixed{key}": start@result[key] for key in KEYS},
             **{f"FromS{key}": result[key][S] for key in KEYS}))
    for j,key in enumerate(param_names[1:],1):
        low_high=[]
        for factor in (.8,1.2):
            changed=local.copy()
            changed[j]*=factor
            varied,_=transition(changed,peer)
            low_high.append(exact([varied]*MONTHS))
        for key_out in KEYS:
            baseline = reference[key_out][S]
            lower,upper=(o[key_out][S] for o in low_high)
            records["individual_sensitivity"].append(dict(**labels, Parameter=key, Start="S",
                Outcome=key_out, Baseline=baseline, Low=lower,High=upper,
                AbsoluteDifference=upper-lower, Elasticity=(upper-lower)/(.4*baseline) if baseline>1e-10 else None))



def summarize(records):
    for name in substances:
        mixed = pd.DataFrame(records["individual"]).query("Substance == @name and Start == 'Mixed'")
        sample_counts = pd.DataFrame(records["cohorts"]).query("Substance == @name")
        for outcome in ("EverA","EndA"):
            counts = sample_counts.query("Outcome == @outcome").groupby("Replicate").Count.sum()
            records["cohort_summary"].append(dict(Substance=name, Outcome=outcome,
                ExpectedCount=500*mixed[outcome].sum(), DemoCount=counts.iloc[0], MeanCount=counts.mean(),
                CohortSD=counts.std(), CohortLow95=counts.quantile(.025), CohortHigh95=counts.quantile(.975)))
        frame = pd.DataFrame(records["individual_sensitivity"])
        for group in GROUPS:
            varied = frame.query("Substance == @name and Parameter == 'delta_2' and Income == @group")
            other_name = next(other for other in GROUPS if other != group)
            ref = frame.query("Substance == @name and Parameter == 'delta_2' and Income == @other_name")
            by_metric = ref.set_index("Outcome").Baseline
            multiplier = 1 if group == "Lower income" else -1
            for row in varied.itertuples(index=False):
                other = by_metric[row.Outcome]
                records["income_gap_sensitivity"].append(dict(Substance=name, VariedIncome=group,
                    Outcome=row.Outcome, Start="S", BaselineLowerMinusHigher=multiplier*(row.Baseline-other),
                    LowRecoveryGap=multiplier*(row.Low-other), HighRecoveryGap=multiplier*(row.High-other)))


def graphics(root, data):
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":11,"axes.spines.top":False,
                         "axes.spines.right":False,"axes.titleweight":"bold","text.color":"#18283c",
                         "axes.labelcolor":"#18283c","figure.facecolor":"white"})

    def save(fig,name):
        fig.savefig(root/"figures"/f"{name}.png",dpi=220,bbox_inches="tight")
        plt.close(fig)

    fig,axes=plt.subplots(2,2,figsize=(10,6),layout="constrained")
    for ax,(name,_) in zip(axes.flat,substances.items()):
        frame=data["population"].query("Substance == @name and Scenario == 'Open baseline'")
        for state,color in zip(STATES,("#287880","#356399","#a34b42","#805b91")):
            ax.plot(frame.Year,frame[state],label=state,color=color)
        ax.set(title=name,xlabel="Years",ylabel="Students",ylim=(0,1000))
    axes[0,0].legend(ncol=4,frameon=False)
    save(fig,"population")

    fig,axes=plt.subplots(1,4,figsize=(13,3),layout="constrained")
    for ax,(name,info) in zip(axes,substances.items()):
        frame=data["threshold_branches"].query("Substance == @name and Physical")
        for branch in ("Substance-free","Nonzero branch"):
            selection=frame.query("AlphaRatio == 0 and Branch == @branch")
            for positive,style in ((False,"-"),(True,"--")):
                mask=selection.MaxEigenvalue>=-1e-10 if positive else selection.MaxEigenvalue<=1e-10
                selected=selection[mask]
                ax.plot(selected.Multiplier,selected.ActivePercent,style,color=info["color"])
        for ratio, style in ((.25,":"),(1,"-.")):
            positive=frame.query("AlphaRatio == @ratio")
            ax.plot(positive.Multiplier,positive.ActivePercent,style,color="#747f91")
        crit=data["equilibria"].query("Substance == @name").CriticalMultiplier.item()
        ax.axvline(crit,color="#333333",linewidth=.7)
        ax.set(title=name,xlabel="Peer-rate multiplier",ylabel="Active (%)")
    save(fig,"bifurcations")

    summary=data["individual"].query("Start in ['S','U']")
    fig,axs=plt.subplots(1,2,figsize=(10,3.6),layout="constrained")
    for ax,metric,title,scale in zip(axs,("EverA","MonthsA"),
            ("First addiction observed","Expected time addicted"),(100,1)):
        for idx,((group,start),g) in enumerate(summary.groupby(["Income","Start"],sort=False)):
            vals=g.set_index("Substance")[metric].reindex(substances)
            ax.bar(np.arange(4)+.19*(idx-1.5),scale*vals,width=.18,
                   color=("#196f75","#c37843","#8ab8ae","#ecc39a")[idx],
                   label=f"{group} · {start}")
        ax.set(title=title,ylabel="Percent" if scale==100 else "Months",
               xticks=range(4),xticklabels=("Alcohol","Vaping","Marijuana","Opioids"))
    axs[0].legend(fontsize=8,frameon=False)
    save(fig,"individual")

    fig,ax=plt.subplots(figsize=(8.5,3.8),layout="constrained")
    subset=data["interventions"].query("Start == 'Mixed' and Strength == 0.5")
    for idx,((scenario,group),g) in enumerate(subset.groupby(["Scenario","Income"])):
        vals=g.set_index("Substance").ChangeMonthsA.reindex(substances)
        ax.bar(np.arange(4)+.19*(idx-1.5),-vals,width=.18,label=f"{scenario} · {group}",
               color=("#1a7278","#9fb9b7","#754d77","#ca9db5")[idx])
    ax.set(ylabel="Reduction in expected addicted months",xticks=range(4),
           xticklabels=("Alcohol","Vaping","Marijuana","Opioids"))
    ax.legend(ncol=2,frameon=False,fontsize=9)
    save(fig,"help_center")

    fig,axes=plt.subplots(1,2,figsize=(10,4),layout="constrained")
    for ax, data_frame,title in ((axes[0],data["population_sensitivity"],"Open active users at year 4"),
        (axes[1],data["individual_sensitivity"].query(
            "Income == 'Lower income' and Outcome == 'MonthsA'"),"Expected addicted months from S")):
        grid=data_frame.pivot(index="Parameter",columns="Substance",values="Elasticity").reindex(columns=substances)
        vmax=np.abs(grid.to_numpy()).max()
        heat=ax.imshow(grid,vmin=-vmax,vmax=vmax,cmap="RdBu_r",aspect="auto")
        ax.set(title=title,xticks=range(4),xticklabels=("Alcohol","Vaping","Marijuana","Opioids"),
               yticks=range(len(grid)),yticklabels=grid.index)
        fig.colorbar(heat,ax=ax,shrink=.65)
    save(fig,"sensitivity")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,default=ROOT/"outputs")
    args=parser.parse_args()
    analyze(args.output)
    (args.output/"logs"/"legacy_validation.txt").write_text(validate())
