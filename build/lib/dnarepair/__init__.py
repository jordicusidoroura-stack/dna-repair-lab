"""A teaching model of DNA repair, platinum, PARP inhibition and resistance.

This is the mechanistic half of a pair of repositories. The other,
``cell-sentence-lab``, asks whether a language model given a cell's expression
and a drug can predict the response. The two were one repository until the
questions turned out to need different evidence, and they share only
``docs/lessons.md``, which is kept whole in both.

Read ``docs/lessons.md`` before the code. In particular, before quoting any
number this package produces, read lessons 17, 19 and 23: the model is
structurally falsified for comparing two drug classes, no parameter of it is
determined by published data, and measuring the existing anchor more precisely
would not change that.
"""

__all__ = ["repair", "regimen", "calibration", "toll", "pk", "phenytoin",
           "domain", "compare", "metrics"]
