"""Monthly time-inhomogeneous SUAR student model and calibration."""
import numpy as np
from scipy.optimize import least_squares

from individual_dtmc import STATES, absorb, exact
from suard import A, R, S, U, College

GROUPS = {"Low peer / Low access": (.75,.75), "Low peer / High access": (.75,1.25),
          "High peer / Low access": (1.25,.75), "High peer / High access": (1.25,1.25)}
ONE = np.ones((1,3))
MONTH = 1/12
YEARS = 4


def campus(info, scale=1):
    model = College.build(info, ONE)
    model.rates[0,1:4] *= scale
    return model


def monthly(rates, peers, step=MONTH, factors=(1,1)):
    """One Euler step, checked without clipping or normalizing."""
    _,alpha,beta_u,beta_a,gamma,d1,d2,rho = rates
    susceptibility,access = factors
    lam = alpha + susceptibility*(beta_u*peers[:,0]+beta_a*peers[:,1])
    p = np.tile(np.eye(4), (len(peers),1,1))
    p[:,S,U],p[:,U,A],p[:,U,R],p[:,A,R],p[:,R,U] = (
        step*lam,step*gamma,step*d1,step*d2*access,step*rho)
    p[:,S,S] -= p[:,S,U]
    p[:,U,U] -= p[:,U,A]+p[:,U,R]
    p[:,A,A] -= p[:,A,R]
    p[:,R,R] -= p[:,R,U]
    if np.any(~np.isfinite(p)) or p.min()<0 or p.max()>1 or not np.allclose(p.sum(axis=2),1,rtol=0,atol=1e-14):
        raise ValueError("Invalid monthly transition probabilities")
    return p


def environment(solution, step=MONTH):
    return solution.sol(np.arange(round(YEARS/step))*step)[[U,A]].T/1000


def annual_incidence(model, groups=GROUPS):
    peers = environment(model.solve())
    survival = np.stack([np.r_[1,np.cumprod(monthly(model.rates[0],peers,factors=f)[:,S,S])]
                         for f in groups.values()])
    # All groups have the same initial S probability and design size.
    return np.array([1-survival[:,end].sum()/survival[:,end-12].sum() for end in (24,36,48)])


def fit(info, targets):
    """Fit a common initiation scale, with Year 4 withheld."""
    if tuple(targets.Year)!=(2,3,4) or tuple(targets.Role)!=("Fit","Fit","Holdout"):
        raise ValueError("Expected Years 2–3 for fitting and Year 4 for holdout")
    observed = targets.Incidence.to_numpy()
    se = targets.SE.to_numpy()

    def residual(x):
        return (annual_incidence(campus(info,x[0]))[:2]-observed[:2])/se[:2]

    # Scenario bounds and conservative stochasticity bound for any campus mix.
    _,alpha,bu,ba,*_ = campus(info).rates[0]
    upper = min(5,.99/(MONTH*(alpha+1.25*max(bu,ba))))
    fits = [least_squares(residual,[start],bounds=(.01,upper),xtol=1e-12,ftol=1e-12,gtol=1e-12)
            for start in (.1,1,2,4) if start<upper]
    if not all(item.success for item in fits):
        raise RuntimeError("Initiation optimization did not converge")
    best = min(fits,key=lambda item:item.cost)
    if best.cost > np.linalg.norm(residual([1]))**2/2 or np.ptp([r.x[0] for r in fits])>1e-5:
        raise RuntimeError("Initiation fit did not improve consistently across starts")
    diagnostics = [(result.x[0],2*result.cost,float(np.linalg.norm(result.jac))) for result in fits]
    return best.x[0],diagnostics


def first_passage(sequence, state, step=MONTH):
    """CDF including month zero, mass, restricted and conditional mean months."""
    stopped = np.eye(4)
    cumulative = [stopped[:,state].copy()]
    for p in sequence:
        stopped = stopped @ absorb(p,state)
        cumulative.append(stopped[:,state].copy())
    cdf = np.array(cumulative)
    mass = np.diff(cdf,axis=0)
    horizon = np.arange(1,len(cdf))*step*12
    chance = cdf[-1]-cdf[0]
    conditional = np.divide(horizon@mass,chance,out=np.full(4,np.nan),where=chance>0)
    restricted = step*12 * (1-cdf[:-1]).sum(axis=0)
    return cdf,mass,conditional,restricted


def transient_fundamental(sequence,target):
    """Finite ordered transient occupancy and exit sums."""
    transient = [i for i in range(4) if i!=target]
    survives = np.eye(len(transient))
    occupation = np.zeros_like(survives)
    exits = np.zeros(len(transient))
    for p in sequence:
        occupation += survives
        exits += survives @ p[transient,target]
        survives = survives @ p[np.ix_(transient,transient)]
    return transient,occupation,exits


def metrics(sequence, step=MONTH):
    result = exact(sequence,step)
    distribution = np.eye(4)
    counts = np.zeros((4,4,4))
    for p in sequence:
        counts += distribution[:,:,None]*p[None,:,:]
        distribution = distribution @ p
    hit,mass,wait,restricted = first_passage(sequence,A,step)
    _,_,recovery_wait,_ = first_passage(sequence,R,step)
    _,_,relapse_wait,_ = first_passage(sequence,U,step)
    result.update(FirstNewA=hit[-1]-hit[0], ConditionalMonthsToA=wait,
        RestrictedMonthsToA=restricted, ConditionalMonthsToR=recovery_wait,
        ConditionalMonthsToU=relapse_wait, Recoveries=counts[:,A,R], Relapses=counts[:,R,U],
        Cessations=counts[:,U,R], MonthsAGivenEver=np.divide(result["MonthsA"],hit[-1],
            out=np.full(4,np.nan),where=hit[-1]>0))
    return result


def simulate_sequence(sequence, starts, uniforms):
    """First column is entry, last is graduation; uniforms per student/month."""
    paths = np.empty((len(starts),len(sequence)+1),dtype=np.uint8)
    paths[:,0] = starts
    for n,p in enumerate(sequence):
        cumulative = p.cumsum(axis=1)
        paths[:,n+1] = (uniforms[:,n,None]>=cumulative[paths[:,n],:3]).sum(axis=1)
    return paths


def outcome_arrays(paths):
    start,end = paths[:,0],paths[:,-1]
    hit = (paths==A).any(axis=1)
    return dict(PriorUse=start!=S, NewUse=(start==S)&(end!=S), EverUse=end!=S,
                EndActive=(end==U)|(end==A), NewA=(start!=A)&hit, EverA=hit, EndA=end==A,
                MonthsActive=((paths[:,:-1]==U)|(paths[:,:-1]==A)).sum(axis=1),
                MonthsA=(paths[:,:-1]==A).sum(axis=1))


def expected_outcomes(result, initial):
    return dict(PriorUse=1-initial[S], NewUse=initial[S]*result["LeftS"][S],
        EverUse=initial@(1-result["EndS"]),EndActive=initial@result["EndActive"],
        NewA=initial@result["FirstNewA"],EverA=initial@result["EverA"],EndA=initial@result["EndA"],
        MonthsActive=initial@result["MonthsActive"],MonthsA=initial@result["MonthsA"])
