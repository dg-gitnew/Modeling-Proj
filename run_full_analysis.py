"""Generate the extension tables and figures, after numerical validation."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from SUAR_Model import param_names, substances
from suard import (A, D, GROUPS, R, RISKS, S, U, WEIGHTS, College,
                   discrete_fundamental, fundamental, generator, individual)

BASE = Path(__file__).resolve().parent
STATES = ("S", "U", "A", "R", "D")
OUTCOMES = ("Active4", "Addicted4", "EquilibriumActive", "EverA_from_U",
            "HighLowActiveGap", "HitA4_from_S")
DESCRIPTIONS = ("student turnover", "independent initiation", "casual-user influence",
                "addicted-user influence", "progression to addiction",
                "early cessation", "addiction recovery", "relapse")
INTERVENTIONS = {
    "Initiation prevention": {"alpha": .5},
    "Peer norming": {"beta_U": .7, "beta_A": .7},
    "Progression prevention": {"gamma": .7},
    "Early cessation": {"delta_1": 1.5},
    "Addiction treatment": {"delta_2": 1.5},
    "Relapse prevention": {"rho": .6},
    "Treatment expansion": {"delta_2": 1.5, "rho": .6},
    "Combined strategy": {"alpha": .5, "beta_U": .7, "beta_A": .7, "delta_2": 1.5, "rho": .6},
}


class Outputs:
    def __init__(self, root):
        self.root = root

    def save(self, section, kind, filename):
        directory = self.root / f"{section} {kind}"
        directory.mkdir(parents=True, exist_ok=True)
        return directory / filename

    def table(self, section, name, rows):
        frame = pd.DataFrame(rows)
        frame.to_csv(self.save(section, "Tables", name + ".csv"),
                     index=False, float_format="%.10g")
        return frame

    def figure(self, section, name, fig):
        fig.savefig(self.save(section, "Graphs", name + ".png"), dpi=300,
                    bbox_inches="tight", facecolor="white")
        plt.close(fig)


def spectral_abscissa(model, counts):
    return np.linalg.eigvals(model.jacobian(counts)).real.max()


def parameter_table(out):
    rows = []
    for name, info in substances.items():
        for j, (group, share) in enumerate(zip(GROUPS, WEIGHTS)):
            model = College.build(info)
            for i, (key, description) in enumerate(zip(param_names, DESCRIPTIONS)):
                baseline = info["params"][key]
                adjusted = model.rates[j, i]
                rows.append(dict(Substance=name, Group=group, Symbol=key,
                                 Meaning=description, Unit="per year", Baseline=baseline,
                                 Multiplier=adjusted / baseline, Adjusted=adjusted,
                                 GroupShare=share,
                                 Source="SUAR_Model.py; NotebookLM context; illustrative risk factors",
                                 Status="Assumed"))
    out.table("Heterogeneity", "Parameters", rows)


def populations(out):
    rows, trajectories, transitions, hits, stationary = [], [], [], [], []
    for name, info in substances.items():
        for fixed in (False, True):
            scenario = "Fixed, pre-graduation" if fixed else "Open"
            for risks in (np.ones((1, 3)), RISKS):
                model = College.build(info, risks, fixed)
                structure = "Homogeneous" if len(risks) == 1 else "Heterogeneous"
                labels = dict(Substance=name, Scenario=scenario, Structure=structure)
                pop = model.solve()
                eq = None if fixed else model.equilibrium()
                for year in np.linspace(0, 4, 81):
                    counts = pop.sol(year).reshape(-1, 4)
                    for group, row in zip(("Total", *model.groups), (counts.sum(axis=0), *counts)):
                        trajectories.append(dict(**labels, Group=group, Year=year,
                                                 Active=row[U] + row[A], **dict(zip(STATES, row))))
                final = pop.sol(4).reshape(-1, 4)
                for group, mask in zip(("Total", *model.groups), (slice(None), *range(len(risks)))):
                    start = np.atleast_2d(model.initial[mask]).sum(axis=0)
                    end = np.atleast_2d(final[mask]).sum(axis=0)
                    eq_active = None if fixed else np.atleast_2d(eq[mask]).sum(axis=0)[1:3].sum()
                    rows.append(dict(**labels, Group=group, Size=start.sum(),
                                     InitialActive=start[1:3].sum(), Active=end[1:3].sum(),
                                     EquilibriumActivePercent=None if fixed else 100 * eq_active / start.sum(),
                                     **dict(zip(STATES, end))))
                if structure == "Homogeneous":
                    continue
                long_pop = None if fixed else model.solve(end=100)
                for g, group in enumerate(model.groups):
                    markov = individual(model, pop, g)
                    if not fixed:
                        rate = model.rates[g]
                        lam = model.initiation(eq)[g]
                        indexes, f, _ = fundamental(rate, lam)
                        _, _, use = fundamental(rate, lam, U)
                        _, _, add = fundamental(rate, lam, A)
                        _, annual = discrete_fundamental(rate, lam, A)
                        lifetime = individual(model, long_pop, g, end=100).sol(100)
                        survival = np.exp(-100*rate[0])
                        stationary.append(dict(
                            Substance=name, Group=group, EqInitiation=lam,
                            EverU_from_S_100yr=lifetime[25+U], EverA_from_S_100yr=lifetime[30+A],
                            YearsA_from_S_100yr=lifetime[40],
                            OmittedProbabilityBound=survival, OmittedOccupancyYearsBound=survival/rate[0],
                            EqEverU_from_S=use[0, 0], EqEverA_from_S=add[0, 0],
                            EverA_from_U=add[1, 0], AnnualChainEverA_from_S=annual[0, 0],
                            EqYearsToDeparture=f[0].sum(), EqYearsA_from_S=f[0, A],
                            **{f"ReplacementStationary_{state}": p
                               for state, p in zip(STATES, eq[g] / model.sizes[g])}))
                    for year in range(1, 5):
                        result = markov.sol(year)
                        for state, p in zip(STATES, result[:25].reshape(5, 5)):
                            # For the absorbing D start, continued enrollment has probability zero.
                            conditional = p[:4] / p[:4].sum() if state != "D" else [None] * 4
                            transitions.append(dict(
                                **labels, Group=group, Year=year, Start=state,
                                Active=p[U]+p[A], **dict(zip(STATES, p)),
                                **dict(zip(("GivenS", "GivenU", "GivenA", "GivenR"), conditional)),
                                GivenActive=None if state == "D" else conditional[U]+conditional[A]))
                        hits.append(dict(**labels, Group=group, Year=year,
                                         HitU_from_S=result[25+U], HitA_from_S=result[30+A],
                                         HitA_from_U=result[35+A], YearsA_from_S=result[40]))
    summary = out.table("Heterogeneity", "Year4", rows)
    out.table("Heterogeneity", "Trajectories", trajectories)
    out.table("Heterogeneity", "IndividualProbabilities", transitions)
    out.table("Absorption", "EquilibriumFundamentals", stationary)
    hits = out.table("Absorption", "FirstPassage", hits)
    plot_populations(out, summary, hits)


def plot_populations(out, summary, hits):
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.4), layout="constrained")
    names = list(substances)
    total = summary[summary.Group == "Total"]
    labels = ("Homogeneous open", "Heterogeneous open", "Heterogeneous fixed")
    for i, (scenario, structure) in enumerate(zip(
            ("Open", "Open", "Fixed, pre-graduation"), ("Homogeneous", "Heterogeneous", "Heterogeneous"))):
        data = total[(total.Scenario == scenario) & (total.Structure == structure)].set_index("Substance")
        for j, key in enumerate(("Active", "Addicted")):
            vals = data.reindex(names)[key if key == "Active" else "A"]
            axs[j].bar(np.arange(4)+(i-1)*.24, vals, width=.23, label=labels[i],
                       color=[substances[n]["color"] for n in names], alpha=(.42, 1, .68)[i],
                       hatch=("", "", "//")[i])
            axs[j].set(title=f"Year 4 · {key}", ylabel="Expected students per 1,000",
                       xticks=range(4), xticklabels=("Alcohol", "Vaping", "Marijuana", "Opioids"))
    from matplotlib.patches import Patch
    axs[0].legend(handles=[Patch(facecolor=".35", alpha=opacity, hatch=hatch, label=label)
                          for label, opacity, hatch in zip(labels, (.42, 1, .68), ("", "", "//"))],
                 frameon=False)
    out.figure("Heterogeneity", "Year4Comparison", fig)

    fig, axes = plt.subplots(2, 2, figsize=(9, 6.4), layout="constrained")
    for ax, (name, info) in zip(axes.flat, substances.items()):
        selection = hits[(hits.Substance == name) & (hits.Scenario == "Open")]
        for group, style, marker in zip(GROUPS, (":", "--", "-"), ("o", "s", "^")):
            group_data = selection[selection.Group == group]
            ax.plot(group_data.Year, 100 * group_data.HitA_from_S, style, marker=marker,
                    label=group, color=info["color"])
        ax.set(title=name, xlabel="Year", ylabel="Ever addicted (%)", xticks=[1, 2, 3, 4])
    axes[0, 0].legend(frameon=False)
    out.figure("Absorption", "FirstAddictionFromSusceptible", fig)


def bifurcations(out):
    rows, thresholds = [], []
    fig, axes = plt.subplots(4, 4, figsize=(16, 11), layout="constrained")
    for axes_row, (name, info) in zip(axes, substances.items()):
        base = info["params"]
        for label, risks in (("Homogeneous", np.ones((1, 3))), ("Heterogeneous", RISKS)):
            threshold = 1 / College.build(info, risks).threshold()
            thresholds.append(dict(Substance=name, Structure=label, R0=1/threshold,
                                   CriticalMultiplier=threshold,
                                   CriticalBaselineBetaU=threshold*base["beta_U"],
                                   CriticalBaselineBetaA=threshold*base["beta_A"]))
            grid = sorted(set(np.linspace(0, 1.5*threshold, 121)) | {1., threshold})
            local = []
            for scale in grid:
                for alpha_scale in (0., .25, 1.):
                    params = dict(base, alpha=alpha_scale*base["alpha"],
                                  beta_U=scale*base["beta_U"], beta_A=scale*base["beta_A"])
                    model = College.build(dict(info, params=params), risks)
                    if label == "Homogeneous":
                        branches = model.homogeneous_branches()
                    elif alpha_scale:
                        branches = {"Positive initiation": model.equilibrium()}
                    else:
                        branches = {"Substance-free": model.complete(np.zeros(9))}
                        if scale > threshold:
                            branches["Nonzero branch"] = model.equilibrium()
                    for branch, eq in branches.items():
                        eig = np.linalg.eigvals(model.jacobian(eq))
                        top = eig.real.max()
                        row = dict(Substance=name, Structure=label, PeerMultiplier=scale,
                                   AlphaMultiplier=alpha_scale, Branch=branch,
                                   Physical=eq.min() >= -1e-9,
                                   ActivePercent=eq[:, 1:3].sum()/10,
                                   MaxRealEigenvalue=top,
                                   Stability="Critical" if abs(top) < 1e-9 else
                                   ("Stable" if top < 0 else "Unstable"),
                                   Residual=np.abs(model.rhs(0, eq.ravel())).max())
                        for i, value in enumerate(sorted(eig, key=lambda v: (v.real, v.imag))):
                            row[f"Eig{i+1}Real"] = value.real
                            row[f"Eig{i+1}Imag"] = value.imag
                        local.append(row)
            rows.extend(local)
            data = pd.DataFrame(local)
            color = info["color"]
            if label == "Homogeneous":
                for axis, col in zip(axes_row[:2], ("ActivePercent", "MaxRealEigenvalue")):
                    for branch, shape in (("Substance-free", ".2"), ("Nonzero branch", color)):
                        for stability, style in (("Stable", "-"), ("Unstable", "--")):
                            sel = data[(data.Branch == branch) & (data.AlphaMultiplier == 0)
                                       & data.Stability.isin([stability, "Critical"])]
                            axis.plot(sel.PeerMultiplier, sel[col], style, color=shape,
                                      label=f"{branch}, {stability.lower()}")
                    axis.axvline(threshold, color=".4", lw=.9)
                    axis.axvline(1, color=".5", ls=":", lw=1)
                    axis.set_xlim(0.75, 1.5*threshold)
                axes_row[0].annotate(f"Critical ×{threshold:.2f}", (threshold, 0),
                                     xytext=(5, 9), textcoords="offset points", fontsize=8)
                axes_row[0].set(ylabel=f"{name}\nActive (%)")
                axes_row[0].set_ylim(-22, 1.13*data[(data.AlphaMultiplier == 0) &
                                                       data.Physical].ActivePercent.max())
                axes_row[1].set(ylabel="Largest Re(eigenvalue)")
            ax = axes_row[2 if label == "Homogeneous" else 3]
            for alpha, marker in ((0, None), (.25, "o"), (1, "^")):
                sel = data[(data.AlphaMultiplier == alpha) & data.Physical &
                           (data.Stability != "Unstable")].sort_values("PeerMultiplier")
                ax.plot(sel.PeerMultiplier, sel.ActivePercent, "-", color=color,
                        marker=marker, markevery=16, markersize=3, label=f"α × {alpha:g}")
            ax.axvline(threshold, color=".4", lw=.9)
            ax.axvline(1, color=".5", ls=":", lw=1)
            ax.set(ylabel="Active (%)")
    for ax, title in zip(axes[0], ("Homogeneous · α = 0", "Homogeneous stability · α = 0",
                                   "Homogeneous · initiation", "Heterogeneous · initiation")):
        ax.set_title(title)
    axes[0, 0].legend(frameon=False, fontsize=7, loc="upper left")
    axes[0, 2].legend(frameon=False, fontsize=8, loc="upper left")
    axes[0, 3].legend(frameon=False, fontsize=8, loc="upper left")
    for ax in axes[-1]:
        ax.set_xlabel("Multiplier on baseline peer rates (dotted at 1)")
    out.table("Bifurcation", "Branches", rows)
    out.table("Bifurcation", "Thresholds", thresholds)
    out.figure("Bifurcation", "PeerThresholds", fig)


def outcomes(model, by_group=False):
    pop = model.solve()
    end = pop.sol(4).reshape(-1, 4)
    eq = model.equilibrium()
    active = end[:, 1:3].sum(axis=1)
    risk = active / model.sizes
    hit, ever = [], []
    for i, rate in enumerate(model.rates):
        hit.append(individual(model, pop, i).sol(4)[30 + A])
        _, _, b = fundamental(rate, model.initiation(eq)[i], A)
        ever.append(b[1, 0])
    # Ever-addiction from a current U start is independent of initiation (no path to S).
    measures = np.array([active.sum(), end[:, A].sum(), eq[:, 1:3].sum()/10,
                         WEIGHTS @ ever, 100*(risk[-1]-risk[0]), WEIGHTS @ hit])
    if not by_group:
        return measures
    return measures, np.column_stack((active, end[:, A], 100*eq[:, 1:3].sum(axis=1)/model.sizes,
                                      ever, hit))


def sensitivity(out):
    rows = []
    for name, info in substances.items():
        baseline = outcomes(College.build(info))
        for step in (.2, .02):
            for param in (*param_names, "High initiation", "High peer", "High progression"):
                low_high = []
                for modifier in (1-step, 1+step):
                    params, risks = info["params"].copy(), RISKS.copy()
                    if param in params:
                        params[param] *= modifier
                    else:
                        risks[-1, ("High initiation", "High peer", "High progression").index(param)] *= modifier
                    low_high.append(outcomes(College.build(dict(info, params=params), risks)))
                low, high = low_high
                for key, value, lo, hi in zip(OUTCOMES, baseline, low, high):
                    rows.append(dict(Substance=name, Step=step, Parameter=param, Outcome=key,
                                     Baseline=value, Low=lo, High=hi, Difference=hi-lo,
                                     Elasticity=(hi-lo)/(2*step*value)))
    frame = out.table("Heterogeneity", "Sensitivity", rows)
    large = frame[frame.Step == .2].copy()
    small = frame[frame.Step == .02].copy()
    by = ["Substance", "Outcome", "Parameter"]
    check = large.merge(small, on=by, suffixes=("_20", "_2"))
    check["ElasticityDifference"] = check.Elasticity_20 - check.Elasticity_2
    check["Magnitude"] = check.Elasticity_2.abs()
    check = check.sort_values("Magnitude", ascending=False)
    check["Rank"] = check.groupby(["Substance", "Outcome"]).cumcount()+1
    out.table("Heterogeneity", "SensitivityRankings", check)
    fig, axes = plt.subplots(2, 3, figsize=(13, 8.2), layout="constrained")
    limit = check.Magnitude.max()
    for ax, key in zip(axes.flat, OUTCOMES):
        data = small[small.Outcome == key].pivot(index="Parameter", columns="Substance", values="Elasticity")
        data = data.reindex(columns=list(substances))
        im = ax.imshow(data, cmap="RdBu_r", vmin=-limit, vmax=limit, aspect="auto")
        ax.set(title=key, xticks=range(4), xticklabels=("Alcohol", "Vaping", "Marijuana", "Opioids"),
               yticks=range(len(data)), yticklabels=data.index)
        ax.tick_params(axis="x", labelrotation=30)
        for (i, j), value in np.ndenumerate(data.to_numpy()):
            ax.text(j, i, f"{value:.2f}", ha="center", va="center", fontsize=7,
                    color="white" if abs(value) > .65*limit else "black")
    fig.colorbar(im, ax=axes, shrink=.8, label="Centered elasticity (±2%)")
    out.figure("Heterogeneity", "SensitivityHeatmaps", fig)


def interventions(out):
    rows, groups = [], []
    for name, info in substances.items():
        model = College.build(info)
        baseline, reference = outcomes(model, by_group=True)
        for scenario, changes in {"Baseline": {}, **INTERVENTIONS}.items():
            for coverage in (("Baseline",) if not changes else ("Universal", "High only")):
                model = College.build(info)
                for key, factor in changes.items():
                    model.rates[slice(None) if coverage == "Universal" else -1, param_names.index(key)] *= factor
                overall, grouped = outcomes(model, by_group=True)
                labels = dict(Substance=name, Intervention=scenario, Coverage=coverage)
                for key, value, baseline_value in zip(OUTCOMES, overall, baseline):
                    rows.append(dict(**labels, Outcome=key, Value=value, Baseline=baseline_value,
                                     Change=value-baseline_value))
                fields = ("Active4", "Addicted4", "EquilibriumActivePercent", "EverA_from_U", "HitA4_from_S")
                for g, values, orig in zip(GROUPS, grouped, reference):
                    for key, value, baseline_value in zip(fields, values, orig):
                        groups.append(dict(**labels, Group=g, Outcome=key, Value=value,
                                           Baseline=baseline_value, Change=value-baseline_value))
    data = out.table("Intervention", "Outcomes", rows)
    out.table("Intervention", "OutcomesByRisk", groups)
    fig, axes = plt.subplots(2, 2, figsize=(11, 8), layout="constrained")
    for ax, (name, info) in zip(axes.flat, substances.items()):
        for coverage, offset, alpha in (("Universal", -.18, 1), ("High only", .18, .48)):
            selected = data[(data.Substance == name) & (data.Outcome == "Addicted4") &
                            (data.Coverage == coverage)].set_index("Intervention")
            ax.barh(np.arange(len(INTERVENTIONS))+offset, -selected.reindex(INTERVENTIONS).Change,
                    height=.35, color=info["color"], alpha=alpha, label=coverage)
        ax.set(title=name, xlabel="Fewer addicted students at year 4",
               yticks=range(len(INTERVENTIONS)), yticklabels=list(INTERVENTIONS))
        ax.invert_yaxis()
    axes[0, 0].legend(frameon=False)
    out.figure("Intervention", "AddictionReductions", fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=BASE, help="Output root")
    args = parser.parse_args()
    from validate_analysis import validate
    report = validate()
    args.output.mkdir(parents=True, exist_ok=True)
    (args.output / "VALIDATION_RESULTS.txt").write_text(report, encoding="utf-8")
    print(report, end="")
    plt.style.use("seaborn-v0_8-whitegrid")
    out = Outputs(args.output)
    parameter_table(out)
    populations(out)
    bifurcations(out)
    sensitivity(out)
    interventions(out)


if __name__ == "__main__":
    main()
