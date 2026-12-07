from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib

# Save figures automatically without opening blocking plot windows.
# Change to True if you also want to display the graphs on screen.
SHOW_PLOTS = False
if not SHOW_PLOTS:
    matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp


# Output directories: automatically use the folder containing this script.
# On your computer this is C:\Users\james\OneDrive\Desktop\Modeling Project
BASE_DIR = Path(__file__).resolve().parent if '__file__' in globals() else Path.cwd()
GRAPHS_DIR = BASE_DIR / 'Sens Graphs'
TABLES_DIR = BASE_DIR / 'Sens Tables'


def save_graph(fig, filename):
    output = GRAPHS_DIR / filename
    fig.savefig(output, dpi=300, bbox_inches='tight', facecolor='white')
    print(f'Saved graph: {output}')
    if SHOW_PLOTS:
        plt.show()
    plt.close(fig)


def save_table(df, filename, index=False):
    output = TABLES_DIR / filename
    df.to_csv(output, index=index, float_format='%.8f', encoding='utf-8-sig')
    print(f'Saved table: {output}')


def save_writeup(text, filename):
    output = TABLES_DIR / filename
    output.write_text(text, encoding='utf-8')
    print(f'Saved writeup: {output}')

# 1. Mathematical SUAR model
param_names = ['mu', 'alpha', 'beta_U', 'beta_A', 'gamma', 'delta_1', 'delta_2', 'rho']
param_labels = [r'$\mu$', r'$\alpha$', r'$\beta_U$', r'$\beta_A$', r'$\gamma$', r'$\delta_1$', r'$\delta_2$', r'$\rho$']

def suar_system(t, y, mu, alpha, beta_U, beta_A, gamma, delta_1, delta_2, rho):
    S, U, A, R = y
    N = S + U + A + R
    lam = alpha + beta_U * U / N + beta_A * A / N
    return [mu*N - (mu + lam)*S,
            lam*S + rho*R - (mu + gamma + delta_1)*U,
            gamma*U - (mu + delta_2)*A,
            delta_1*U + delta_2*A - (mu + rho)*R]

def calculate_R0(mu, beta_U, beta_A, gamma, delta_1, delta_2, rho):
    """Peer-transmission reproduction number when alpha=0, including relapse."""
    a = mu + gamma + delta_1
    b = mu + delta_2
    c = mu + rho
    return (beta_U + gamma*beta_A/b) / (a - rho/c*(delta_1 + gamma*delta_2/b))

def simulate(params, y0, end=4, times=None):
    if times is None:
        times = np.linspace(0, end, 201)
    sol = solve_ivp(suar_system, (0, end), y0, t_eval=times,
                    args=tuple(params[k] for k in param_names),
                    rtol=1e-9, atol=1e-10)
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol

# 2. Parameters and initial conditions (supplied assumptions)
def make_substance(values, y0, color):
    return {'params': dict(zip(param_names, values)), 'y0': y0, 'color': color}

substances = {
    'Alcohol': make_substance([.25,.15,.35,.15,.12,.25,.10,.30], [350,550,60,40], '#0072b2'),
    'Nicotine (Vaping)': make_substance([.25,.08,.30,.20,.40,.20,.08,.45], [750,180,40,30], '#d55e00'),
    'Marijuana': make_substance([.25,.10,.25,.10,.10,.35,.15,.25], [550,370,50,30], '#009e73'),
    'Unprescribed Opioids': make_substance([.25,.015,.08,.05,.50,.15,.05,.55], [950,35,10,5], '#cc79a7')
}

def sensitivity_outcomes(params, y0):
    S,U,A,R = simulate(params, y0, times=[4]).y[:, -1]
    return np.array([U+A,A])

def main():
    GRAPHS_DIR.mkdir(parents=True, exist_ok=True)
    TABLES_DIR.mkdir(parents=True, exist_ok=True)
    plt.style.use('seaborn-v0_8-whitegrid' if 'seaborn-v0_8-whitegrid' in plt.style.available else 'default')
    plt.rcParams['figure.dpi'] = 120
    parameter_rows = [{'Substance': name, **info['params'],
                       **dict(zip(['Initial S', 'Initial U', 'Initial A', 'Initial R'], info['y0']))}
                      for name, info in substances.items()]
    save_table(pd.DataFrame(parameter_rows), '01_Model_Parameters.csv')
    r0_rows = []
    print('--- BASIC REPRODUCTION NUMBERS (alpha = 0, including relapse) ---')
    for name, info in substances.items():
        p = info['params']
        r0 = calculate_R0(**{k: v for k, v in p.items() if k != 'alpha'})
        r0_rows.append({'Substance': name, 'R0 (alpha = 0)': r0})
        print(f'{name}: R0 = {r0:.3f}')
    save_table(pd.DataFrame(r0_rows), '02_Reproduction_Numbers.csv')

    # 3. Four-year population trajectories
    fig, axes = plt.subplots(2, 2, figsize=(14, 10))
    summary_rows = []
    trajectory_rows = []
    for ax, (name, info) in zip(axes.flat, substances.items()):
        sol = simulate(info['params'], info['y0'])
        S,U,A,R = sol.y
        trajectory_rows.extend({'Substance': name, 'Year': t, 'S': ss, 'U': uu,
                                'A': aa, 'R': rr, 'Active (U+A)': uu + aa}
                               for t, ss, uu, aa, rr in zip(sol.t, S, U, A, R))
        for values, label, color, style in zip(sol.y, ['S (Never Used)', 'U (Casual User)', 'A (Addicted)', 'R (Quit/Recovery)'], ['#0072b2','#e69f00','#d55e00','#009e73'], ['-','-','--','-']):
            ax.plot(sol.t, values, label=label, color=color, linestyle=style, lw=2)
        ax.set(title=f'{name} Dynamics (4 Years)', xlabel='Years', ylabel='Number of Students')
        ax.legend()
        summary_rows.append({'Substance':name, 'Start Active (U+A)':sum(info['y0'][1:3]), 'End S':S[-1], 'End U':U[-1], 'End A':A[-1], 'End R':R[-1], 'End Active (U+A)':U[-1]+A[-1], 'End Active %':100*(U[-1]+A[-1])/sum(info['y0'])})
    fig.tight_layout()
    print('\n--- 4-YEAR SUMMARY ---')
    df_summary = pd.DataFrame(summary_rows)
    print(df_summary.round(2).to_string(index=False))
    save_table(df_summary, '03_Four_Year_Summary.csv')
    save_table(pd.DataFrame(trajectory_rows), '04_Population_Trajectories.csv')
    save_graph(fig, '01_Four_Year_Population_Trajectories.png')

    # 4. Long-run peer-influence parameter sweep (not proof of a bifurcation)
    beta_vals = np.linspace(0, 1, 100)
    peer_rows = []
    fig, ax = plt.subplots(figsize=(10,6))
    for name, info in substances.items():
        p = info['params']
        ratio = p['beta_A']/p['beta_U']
        active = []
        for b in beta_vals:
            q = dict(p, beta_U=b, beta_A=b*ratio)
            sol = simulate(q, info['y0'], end=30, times=[30])
            S_eq, U_eq, A_eq, R_eq = sol.y[:, -1]
            active.append(U_eq + A_eq)
            peer_rows.append({'Substance': name, 'beta_U': b, 'beta_A': b*ratio,
                              'Year': 30, 'S': S_eq, 'U': U_eq, 'A': A_eq, 'R': R_eq,
                              'Active (U+A)': U_eq + A_eq})
        ax.plot(beta_vals, active, label=name, color=info['color'], lw=2.5)
    ax.set(title='Long-run Active Users vs. Peer Transmission Rate', xlabel=r'Peer Transmission Rate ($\beta_U$)', ylabel='Active Users at Year 30 (per 1,000)')
    ax.legend()
    fig.tight_layout()
    save_table(pd.DataFrame(peer_rows), '05_Peer_Influence_Sweep.csv')
    save_graph(fig, '02_Peer_Influence_Sweep.png')

    # 5. Intervention strategies
    fig, axes = plt.subplots(1,2,figsize=(15,6))
    intervention_rows = []
    intervention_summary_rows = []
    for ax, name in zip(axes, ['Alcohol','Unprescribed Opioids']):
        info = substances[name]
        p = info['params']
        peer = {'beta_U':p['beta_U']*.7,'beta_A':p['beta_A']*.7}
        treatment = {'delta_2':p['delta_2']*1.5,'rho':p['rho']*.6}
        scenarios = {
            'Baseline': {},
            'Peer Norming (-30% beta)': peer,
            'Treatment Expansion': treatment,
            'Combined Strategy': {**peer, **treatment, 'alpha':p['alpha']*.5}
        }
        for (label, mods), color in zip(scenarios.items(), ['#333333','#0072b2','#e69f00','#009e73']):
            sol = simulate(dict(p, **mods), info['y0'])
            active = sol.y[1] + sol.y[2]
            if label == 'Baseline':
                baseline_end = active[-1]
            intervention_rows.extend({'Substance': name, 'Scenario': label, 'Year': t,
                                      'Active (U+A)': n, 'Addicted (A)': a}
                                     for t, n, a in zip(sol.t, active, sol.y[2]))
            intervention_summary_rows.append({'Substance': name, 'Scenario': label,
                                              'Year 4 Active': active[-1],
                                              'Year 4 Addicted': sol.y[2,-1],
                                              'Active Reduction vs Baseline': baseline_end - active[-1],
                                              'Active Reduction vs Baseline (%)': 100*(baseline_end-active[-1])/baseline_end})
            ax.plot(sol.t, active, label=label, color=color, lw=2, linestyle='--' if label=='Combined Strategy' else '-')
        ax.set(title=f'{name} Interventions', xlabel='Years', ylabel='Active Users (per 1,000)')
        ax.legend()
    fig.tight_layout()
    df_interventions = pd.DataFrame(intervention_summary_rows)
    save_table(df_interventions, '06_Intervention_Summary.csv')
    save_table(pd.DataFrame(intervention_rows), '07_Intervention_Trajectories.csv')
    save_graph(fig, '03_Intervention_Strategies.png')

    # 6. Sensitivity analysis (one parameter at a time, +/-20%)
    perturbation = .20

    sensitivity_rows = []
    for name, info in substances.items():
        p = info['params']
        y0 = info['y0']
        baseline = sensitivity_outcomes(p,y0)
        for param in param_names:
            p_low = dict(p, **{param:p[param]*(1-perturbation)})
            p_high = dict(p, **{param:p[param]*(1+perturbation)})
            low = sensitivity_outcomes(p_low,y0)
            high = sensitivity_outcomes(p_high,y0)
            sensitivity = (high-low)/(2*perturbation*baseline)
            sensitivity_rows.append({'Substance':name,'Parameter':param,
                'Active Sensitivity':sensitivity[0], 'Addiction Sensitivity':sensitivity[1],
                'Baseline Active':baseline[0], 'Baseline Addicted':baseline[1],
                'Active (-20%)':low[0], 'Active (+20%)':high[0],
                'Addicted (-20%)':low[1], 'Addicted (+20%)':high[1]})

    df_sensitivity = pd.DataFrame(sensitivity_rows)
    active_matrix = df_sensitivity.pivot(index='Parameter',columns='Substance',values='Active Sensitivity').reindex(index=param_names,columns=list(substances))
    addiction_matrix = df_sensitivity.pivot(index='Parameter',columns='Substance',values='Addiction Sensitivity').reindex(index=param_names,columns=list(substances))
    print('\n--- ACTIVE USER SENSITIVITY ---')
    print(active_matrix.round(3).to_string())
    print('\n--- ADDICTION SENSITIVITY ---')
    print(addiction_matrix.round(3).to_string())
    save_table(df_sensitivity, '08_Full_Sensitivity_Results.csv')
    save_table(active_matrix, '09_Active_User_Sensitivity.csv', index=True)
    save_table(addiction_matrix, '10_Addiction_Sensitivity.csv', index=True)

    # Sensitivity heatmaps
    fig, axes = plt.subplots(1,2,figsize=(16,7))
    vmax = max(np.abs(active_matrix.values).max(),np.abs(addiction_matrix.values).max())
    for ax, matrix, title in zip(axes,[active_matrix,addiction_matrix],['Sensitivity of Active Users (U+A)','Sensitivity of Addicted Users (A)']):
        im = ax.imshow(matrix.values,cmap='RdBu_r',vmin=-vmax,vmax=vmax,aspect='auto')
        ax.set_xticks(range(len(matrix.columns)))
        ax.set_xticklabels(matrix.columns,rotation=25,ha='right')
        ax.set_yticks(range(len(param_names)))
        ax.set_yticklabels(param_labels)
        ax.set_title(title,fontweight='bold')
        for i in range(len(param_names)):
            for j in range(len(matrix.columns)):
                value = matrix.iloc[i,j]
                ax.text(j,i,f'{value:.3f}',ha='center',va='center',color='white' if abs(value)>.65*vmax else 'black')
        fig.colorbar(im,ax=ax,label='Normalized Sensitivity')
    fig.tight_layout()
    save_graph(fig, '04_Sensitivity_Heatmaps.png')

    # Rank parameters by absolute sensitivity
    ranking_rows = []
    for name in substances:
        subset = df_sensitivity[df_sensitivity['Substance']==name]
        print(f'\n--- {name.upper()} ---')
        for col in ['Active Sensitivity','Addiction Sensitivity']:
            ranked = subset.sort_values(col,key=lambda x:x.abs(),ascending=False)
            print(f'\n{col}:')
            print(ranked[['Parameter',col]].round(3).to_string(index=False))

            for rank, (_, row) in enumerate(ranked.iterrows(), start=1):
                ranking_rows.append({'Substance': name, 'Outcome': col, 'Rank': rank,
                                     'Parameter': row['Parameter'], 'Sensitivity': row[col],
                                     'Absolute Sensitivity': abs(row[col])})

    df_rankings = pd.DataFrame(ranking_rows)
    save_table(df_rankings, '11_Sensitivity_Parameter_Rankings.csv')

    # 7. Generate written interpretations from actual simulation results.
    parameter_descriptions = {
        'mu': 'student turnover', 'alpha': 'independent initiation',
        'beta_U': 'peer influence from casual users',
        'beta_A': 'peer influence from addicted users',
        'gamma': 'progression to addiction', 'delta_1': 'casual user cessation',
        'delta_2': 'addiction recovery', 'rho': 'relapse'
    }

    lines = [
        'SUAR MODEL: SENSITIVITY ANALYSIS',
        '================================', '',
        'Methodology',
        'Each parameter is increased and decreased by 20% independently, with all other parameters and initial conditions held constant.',
        'The outcomes are total active users U(4)+A(4) and addicted users A(4).',
        'Normalized sensitivity = [Y(1.2p) - Y(0.8p)] / [0.4 Y(p)].',
        'Positive values indicate that increasing the parameter increases the outcome; negative values indicate the opposite.',
        'For example, a coefficient of -0.5 implies an approximate 0.5% reduction in the outcome for a 1% parameter increase near the baseline.', '',
        'Results by substance', ''
    ]
    for name in substances:
        base_active, base_addicted = sensitivity_outcomes(substances[name]['params'], substances[name]['y0'])
        lines.extend([name, '-'*len(name),
                      f'Baseline year-4 active users: {base_active:.2f} per 1,000.',
                      f'Baseline year-4 addicted users: {base_addicted:.2f} per 1,000.'])
        for outcome, description in [('Active Sensitivity', 'active use'), ('Addiction Sensitivity', 'addiction')]:
            ranks = df_rankings[(df_rankings['Substance'] == name) & (df_rankings['Outcome'] == outcome)]
            top = ranks.iloc[0]
            lines.append(f"Largest absolute sensitivity for {description}: {top['Parameter']} ({parameter_descriptions[top['Parameter']]}), {top['Sensitivity']:+.3f}.")
            lines.append(f'Top three parameters excluding student turnover for {description}:')
            for _, row in ranks[ranks['Parameter'] != 'mu'].head(3).iterrows():
                lines.append(f"  {row['Parameter']} ({parameter_descriptions[row['Parameter']]}): {row['Sensitivity']:+.3f}")
        lines.append('')
    lines.extend([
        'Mathematical interpretation',
        'The direct progression term gamma*U cancels when the U and A equations are added. Gamma can still affect active use indirectly because peer influence and cessation differ between U and A.', '',
        'Limitations',
        'These are one-at-a-time, local finite-difference sensitivity estimates under the supplied parameter assumptions, not empirical causal estimates. The 20% perturbation is an analyst-selected scenario, not a confidence interval.',
        'The model includes continuous entry of susceptible students and departure from all compartments; it is an open college population, not a fixed cohort.',
        'Population turnover is a structural assumption rather than a direct prevention or treatment intervention.',
        'The supplied parameter values are not independently validated by this script.'
    ])
    save_writeup('\n'.join(lines) + '\n', '12_Sensitivity_Analysis_Writeup.txt')

    model_lines = ['SUAR MODEL: SIMULATION RESULTS', '==============================', '',
                   'Four-year trajectories (students per 1,000)', '']
    for _, row in df_summary.iterrows():
        model_lines.append(f"{row['Substance']}: active use changes from {row['Start Active (U+A)']:.0f} to {row['End Active (U+A)']:.2f} students; year-4 addiction is {row['End A']:.2f} students.")
    model_lines.extend(['', 'Reproduction numbers (assuming alpha = 0, including relapse)'])
    for row in r0_rows:
        model_lines.append(f"{row['Substance']}: R0 = {row['R0 (alpha = 0)']:.3f}.")
    model_lines.extend(['The reproduction number is a peer-transmission threshold for the hypothetical system without independent initiation. The baseline model has positive alpha, so this is not a claim that substance use disappears when R0 < 1.', '',
                        'Peer influence sweep',
                        'Both peer influence parameters are varied proportionally. Outcomes are evaluated at year 30; convergence to equilibrium and the existence of a bifurcation are not established by this sweep.', '',
                        'Intervention scenarios (year 4)',
                        'Peer norming: beta_U and beta_A decrease 30%. Treatment expansion: delta_2 increases 50% and rho decreases 40%. Combined strategy also decreases alpha 50%.'])
    for _, row in df_interventions[df_interventions['Scenario'] != 'Baseline'].iterrows():
        model_lines.append(f"{row['Substance']} - {row['Scenario']}: {row['Year 4 Active']:.2f} active users ({row['Active Reduction vs Baseline (%)']:+.2f}% reduction relative to baseline).")
    model_lines.extend(['', 'All intervention outcomes are conditional model projections based on assumed rates, not verified treatment effects.'])
    save_writeup('\n'.join(model_lines) + '\n', '13_Model_Results_Writeup.txt')

    print('\nAll outputs saved successfully.')
    print(f'Graphs: {GRAPHS_DIR}')
    print(f'Tables and writeups: {TABLES_DIR}')


if __name__ == '__main__':
    main()
