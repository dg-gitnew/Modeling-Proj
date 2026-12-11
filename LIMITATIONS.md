# Model limitations and source audit

## Assumptions that matter

- Yearly rates and initial compartment counts come from the original project and were not fitted to college data. The 500/500 design and recovery multipliers test an illustrative access gap. They do not establish income effects or represent Boston College's actual student mix.
- The ODE shares one peer environment across campus. The main student model freezes its four-year average and updates individual paths independently conditional on that environment. The monthly varying sensitivity is an alternative scenario, not a simultaneous feedback model.
- The open model's exponential time until departure has mean four years. The main student model keeps everyone enrolled until the four-year endpoint. Real dropout and time on campus are more varied.
- Monthly state observations may miss brief addiction or relapse episodes. Visit measures use monthly sampling, and the continuous first-addiction comparison uses a different stopping rule. Finite-time occupation counts use the month-start convention.
- Four separate substance models cannot represent co-use or substitute use. The modeled state A does not establish a clinical diagnosis. A hypothetical campus help center is a parameter experiment, with no intervention cost, capacity or measured effect.
- Monte Carlo intervals measure finite-run simulation uncertainty only. The scenario and rate sensitivity tables explore modeling assumptions separately.

## Sources and open issues

- The archived longitudinal Arria et al. paper follows 1,253 students and measures prevalence and incidence. Its findings help compare exposure patterns across substances, without identifying the SUAR rates used here. [Article](https://doi.org/10.1080/00952990.2017.1310219)
- Welsh et al. review substance use and treatment barriers on campuses, including financial and confidentiality concerns. The review motivates an access scenario, with no estimated lower/higher income multiplier. [Article](https://doi.org/10.1176/appi.focus.20180037)
- The archived PTTC resource discusses screening and referral. We used it to motivate the intervention question. The magnitude and scope of the help-center rate changes are hypothetical. [Research exports](NotebookLM/Sources)
- The brief supplies the assignment language and December 11 office-hours interpretation. A separate official assignment handout and sticky-note image were not located in the repository. The linked ChatGPT conversation did not expose its transcript in the available response. We used the detailed pasted brief for the revision.
- The quoted threshold series 0.75, 0.70, 0.43 and 0.21 has no matching implementation in the available history. Both auditable formulas are in the numerical audit. [Legacy audit](outputs/tables/legacy_audit.csv)
