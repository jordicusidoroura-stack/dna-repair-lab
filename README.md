# dna-repair-lab

**Pharmacology seen from the cell's DNA: a teaching model of repair, platinum,
PARP inhibition and resistance in BRCA2-mutant cells — calibrated against
published measurements, and falsified by them.**

The headline result of this repository is negative, and that is the point.

---

## What it does

A cell takes DNA damage. It repairs what it can, and what it cannot repair
kills it. Write that down as a few equations — repair with a saturable
capacity, a backup pathway that makes mistakes, lethality proportional to
unrepaired lesions — and a lot of familiar oncology falls out:

- why a BRCA2-deficient tumour is exquisitely sensitive to platinum
- why a PARP inhibitor kills the cells that cannot do homologous recombination
- why a clone that regains BRCA2 resists *both*, for the same reason
- why cumulative toxicity, not tumour biology, sets the length of treatment

Two interactive pages in `web/` let you move the dose and watch it happen,
with no libraries and no network.

## And what it cannot do

**It is structurally falsified.** [Farmer 2005](https://doi.org/10.1038/nature03445)
measured both drugs in the same cells: a PARP inhibitor was 133-fold more
effective against BRCA2-deficient cells than wild-type, cisplatin only about
3-fold — a ratio of roughly 44 between the two selectivities.

This model routes platinum damage and PARP-inhibitor lesions through **one**
repair capacity, so its selectivity is identical for the two drugs by
construction. The quantity Farmer measures as 44 is exactly **1** here, at
every parameter value. No fit closes that. It would need two capacities, which
is a different model.

**No parameter of it is determined.** Two anchors, four free parameters. Of a
20,160-point grid, 1,135 are compatible with the published values, and across
them the dose at which the therapeutic window peaks runs from 0.20 to 44.25 —
a factor of **221**.

**Measuring the anchor better would not help.** Narrowing the IC50 anchor from
18–28-fold to 22.9–23.1-fold moves the headline comparison from 84.1% to
80.2%. With a *perfect* anchor, `v_hr` still ranges from 1.87 to 80. One number
cannot pin four parameters at any precision: the constraint has the wrong
shape, not insufficient resolution.

**The published values disagree with each other.** The same quantity spans two
orders of magnitude depending on the cell system — PARP-inhibitor selectivity
from >10-fold in DLD-1 to >1000-fold in a hamster line; cisplatin from ~3-fold
in mouse ES cells to 18–28-fold in DLD-1. There was never a single number to
calibrate to.

## What survives

Three qualitative conclusions, at the rates shown across the compatible region
— not at 100%, and the rate is the result:

| | holds across the feasible region |
|---|---|
| the therapeutic window has an interior maximum | 94% |
| the survival ratio is monotone in dose | 85% |
| cross-resistance is mechanical, not coincidental | 81% |
| *Bliss excess is larger in the spared cell* | *14% — an artifact of invented parameters* |

So: a teaching model whose conclusions about **metrics and selection** are
sound, and whose conclusions about **the relative potency of two drug classes**
are not available to it at all.

---

## The pages

Both draw a **band**, not a line — every parameter set the published anchors
allow — with the median as the curve, and the parameter set the project
originally used kept as a thin dashed line *labelled as rejected by the data*.
Each computes its own **reliability threshold**:

- `web/regim-complet.ca.html` — the first period where the compatible region
  contains both an extinguished tumour and one above its starting size: the
  model cannot distinguish cure from progression. It also answers "how many
  rounds of platinum?" with the set of choices the data cannot separate, and
  what each costs in toxicity — because four reasonable metrics give four
  different winners.
- `web/llindar-deteccio.ca.html` — the first period where the region spans the
  detection threshold: the model cannot say whether a scan would show
  anything. For most settings that is period 1.

Both thresholds arrive *earlier* than the horizon the pages already drew as
unknown ground. The limit that was drawn was not the limit that bites.

Each page carries its own copy of the model so it runs offline. A copy can
drift, so it is checked rather than trusted: `scripts/verify_band_js.py` runs
each page's own JavaScript against the Python and compares every point
(largest relative error 2.5 × 10⁻¹⁵), and `scripts/render_sweep.js` renders
every control combination looking for coordinates that are not finite or leave
the canvas. Both run in CI.

---

## Layout

```
src/dnarepair/
  repair.py       saturable repair, survival, synthetic lethality, reversion
  regimen.py      dose budgets, toxicity ceilings, maintenance, switching
  calibration.py  the anchors, the falsification, the robustness sweep
  toll.py  pk.py  phenytoin.py  domain.py  compare.py

notebooks/        05, 10–16 — numbers kept from before the split, so that
                  every reference in docs/lessons.md still resolves
web/              the two interactive pages
scripts/          regenerate the feasible region; verify the pages
```

```bash
pip install -e ".[dev]"
pytest
python3 scripts/verify_band_js.py      # needs node
```

---

## Limitations

- **No parameter of this model is determined by published data** (lessons 19
  and 23). Before quoting any number it produces, read those.
- **The published anchors disagree with each other** by two orders of
  magnitude depending on the cell system.
- **It is a model of cells.** No patient, no pharmacokinetics, no organ. Its
  "cumulative toxicity" is one abstract number with an invented ceiling.
- **The web pages carry their own copy of the model** so they run offline. The
  copy is checked against the Python on every CI run rather than trusted.

---

## Read this first

`docs/lessons.md` — twenty-three entries, each pointing at the run that
produced it. It is the actual output of this project and it is shared whole
with the other repository, **`cell-sentence-lab`**, which asks a different
question: whether a language model given a cell's expression and a drug can
predict the response. (It cannot, for a reason that is also checkable.)

Before quoting any number this package produces, read lessons 17, 19 and 23.

---

## Not medical information

This is a teaching model of cells. It contains no patient, no pharmacokinetics,
no organ. Its "cumulative toxicity" is one abstract number with an invented
ceiling — not neuropathy, hearing or kidney function, which are what actually
decide how much platinum a person can be given, and which are assessed person
by person. Nothing here is clinical advice or has been validated for any
clinical use.

MIT licensed. Published values are cited to their DOIs in
`src/dnarepair/calibration.py`.
