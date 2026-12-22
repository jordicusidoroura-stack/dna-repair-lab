# Model cards

Every model in this package, with its assumptions named, its intended domain
stated, and its known biases listed. A model whose applicability domain is not
stated cannot be used responsibly, and the central finding of this repository
is what happens when that domain is left unstated.

These cards were written while this code lived in `cell-sentence-lab` and
moved here with it. Module names are given as they are now.

Models are listed in dependency order.

---

## 1. `dnarepair.pk` — pharmacokinetic simulator

**Type.** Mechanistic ODE simulation. No training data.

**Specification.** Two-compartment disposition with optional saturable
elimination, after an IV bolus of dose *D*:

```
dA1/dt = -E(C1) - (Q/V1) A1 + (Q/V2) A2
dA2/dt =          (Q/V1) A1 - (Q/V2) A2
dAe/dt =  E(C1)
C1     =  A1 / V1
```

with linear elimination `E(C) = CL * C` or Michaelis-Menten
`E(C) = Vmax * C / (Km + C)`. Mass balance `A1 + A2 + Ae = D` is asserted in
the test suite. The linear one-compartment case has the closed form
`C(t) = (D/V) exp(-(CL/V) t)`, against which the integrator is verified to
`rtol=1e-6`.

Population parameters, for individual *i*:

```
CL_i  = 5.0 * (GFR_i/90)^0.75 * (W_i/70)^0.75 * (age_i/50)^(-a) * exp(eta), eta ~ N(0, (0.22 b)^2)
V1_i  = 30.0 * (W_i/70) * exp(N(0, (0.15 b)^2))
Km_i  = Km_ref * exp(N(0, (0.25 b)^2))
```

with `a = age_effect`, `b = bsv`. Covariates: `W ~ N(72, 13)` kg clipped to
[40, 130], `GFR ~ N(92, 26)` mL/min/1.73m^2 clipped to [18, 150],
`age ~ N(54, 16)` years clipped to [18, 90].

**Intended domain.** Teaching the difference between extrapolation and
misspecification. **Not** dose selection, and not regulatory use.

**Known biases and limitations.**

- **This is a teaching model, not a PBPK model.** Real physiologically based
  models have dozens of tissue compartments, protein binding, transporters,
  metabolite tracking and species scaling, and are fitted to clinical data.
  Nothing here should inform a dose for any person.
- IV bolus only. No absorption, no first-pass metabolism, no multiple dosing.
- Covariate distributions are normal and independent. Real populations have
  correlated covariates (weight and renal function are not independent) and
  skewed distributions.
- No pharmacogenomics, no drug-drug interaction, no disease state.
- AUC is truncated at `t_end`. At the default 240 h this is negligible; at 48 h
  it biases apparent clearance upward for slow eliminators and attenuates the
  recovered GFR exponent from about 0.75 to about 0.60. This artifact is
  documented in the module and held in place by a test.

---

## 2. `dnarepair.phenytoin` — a real compound

**Type.** Mechanistic steady-state model with published parameters. No fitting.

**Parameters, all cited.** Vmax 415 mg/day at 70 kg scaling as weight^0.6 and
Km 5.7 mg/L from Grasela et al. 1983; volume of distribution 0.7 L/kg and ~90%
albumin binding from Richens 1979; therapeutic range 10-20 mg/L by clinical
convention. See `docs/further-reading.md` for DOIs.

**Specification.** At steady state `R = Vmax*Css/(Km+Css)`, so
`Css = Km*R/(Vmax-R)`. At or above Vmax no steady state exists and the function
returns `inf` rather than a number.

**Intended domain.** Teaching the clinical consequence of saturable
elimination. **Not** dose selection.

**Known biases and omissions.**

- Works in **total** concentration; protein binding is omitted, though phenytoin
  is ~90% albumin-bound and the free fraction is the active one. Published
  models include binding explicitly.
- **CYP2C9 and CYP2C19 genotype omitted**, although CPIC publishes dosing
  guidance based on it. Variability attributed here to a log-normal term is
  partly genotype in reality.
- No absorption, bioavailability, drug interactions or hepatic impairment.
- Covariate is weight only. Published analyses report that variability in
  phenytoin clearance is large and **not fully explained** by genotype or
  protein binding, so the residual term here is doing real work that better
  science would explain.
- Km estimates differ across populations (4 to 5.7 mg/L in the sources read),
  and the toxicity threshold moves with that choice.

---

## 3. `dnarepair.compare.MechanisticAUC`

**Type.** Fitted covariate model on top of an assumed kinetic structure.

**Training data.** Whichever population it is fitted to, usually the lower-dose
portion of a `make_population` sample. Named and seeded at the call site.

**Specification.** Assumes one-compartment linear kinetics, so `AUC = D / CL`.
Apparent clearance is estimated noncompartmentally as `CL_i = D_i / AUC_i` and
regressed in log space by ordinary least squares:

```
log CL = beta0 + beta1 * log(GFR/90) + beta2 * log(W/70)
AUC_hat = D / exp(X beta)
```

**Intended domain.** Any dose, by construction. That is the point and the
danger.

**Known biases.**

- **Misspecified whenever elimination saturates.** Exposure is proportional to
  dose in this model and is not in reality.
- **Omits age.** With `age_effect > 0` in the generator, this model is wrong in
  a way that varies entirely inside its training region, which is the
  in-domain misspecification used in notebook 10.
- Extrapolates confidently. Error grows without bound as the assumption is
  violated further, and nothing in the model signals it.

---

## 4. `dnarepair.compare.LearnedAUC`

**Type.** `sklearn.ensemble.GradientBoostingRegressor`, 400 trees, max depth 3,
learning rate 0.05, `random_state=0`.

**Training data.** As above. Features: dose, weight, GFR, age.

**Intended domain.** Strictly the convex range of the training features. A tree
ensemble cannot emit a value outside the range of targets it was trained on; at
400 mg and 4000 mg it returns identical predictions when trained to 100 mg.

**Known biases.**

- **Cannot extrapolate, at all.** This is structural, not a tuning problem.
- No uncertainty estimate. It is equally confident inside and outside its range.
- Inherits any sampling bias in the training population; with the covariate
  distributions above, it sees few patients under 40 kg or over 130 kg.

---

## 5. `dnarepair.domain` — applicability domain estimators

**Type.** Unsupervised novelty scores. No targets used.

**Specification.** See the module docstring for the equations. Leverage uses
`h(x) = x' (X'X)^-1 x` with the conventional threshold `h* = 3p/n`; k-NN uses
mean distance to the *k* nearest training points; range uses the largest
per-feature excursion outside the training bounding box.

**Known biases and limitations.**

- **Detects extrapolation, not misspecification.** A model with the wrong
  functional form is wrong inside its domain and no input-space score can see
  it.
- **Confounded when misspecification grows along the novel axis.** In the PK
  system, saturation error and dose novelty both increase with dose, so the
  score appears to track mechanistic error for a reason that is not
  detection.
- **Degrades to uselessness under high observation noise.** Measured in
  notebook 10: the most-novel third of points carries 5.4x the error of the
  least-novel third in a noiseless population, and 1.0x under realistic
  between-subject variability.
- Leverage assumes a roughly ellipsoidal training set; k-NN does not but costs
  O(n) per query; range ignores correlations entirely.

---

