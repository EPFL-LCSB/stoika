# Tightening big-M made STRATA slower, not faster

## The prediction, and why it was put on record

STRATA derives each big-M from the reaction's own bounds; pyTFA hardcodes 1000.
While every model bound *was* 1000 the two coincided — 3,207 of STRATA's 3,209
big-M coefficients on iJO1366 were 1000 — which is why the tight-M advantage
was reported here as "nearly absent on this model".

Clamping all bounds to ±100 broke that coincidence: STRATA's big-Ms became 100,
pyTFA's stayed 1000, a 10× tighter relaxation. The prediction recorded in two
commit messages was that the MILP gap would **widen in STRATA's favour**, and
that any widening "is that effect".

## What happened

| iJO1366 no-thermo MILP | native solve | simplex iterations |
|---|---|---|
| both at big-M 1000 | pyTFA 77.45 ms, STRATA 61.96 ms — STRATA **1.25× faster** | 1,695 / 1,397 |
| pyTFA 1000, STRATA 100 | pyTFA 84.71 ms, STRATA 116.10 ms — STRATA **0.73×, slower** | 1,844 / **2,722** |

The gap did not widen. It **reversed**. STRATA now needs 2,722 iterations
against pyTFA's 1,844 on a problem with identical columns, identical binaries
and 1,955 *fewer* rows.

The indicator formulation flipped the other way in the same cell: 109.71 ms and
slowest of the STRATA encodings at big-M 1000; 94.97 ms and **fastest**, at
1,156 iterations — fewer than any other route — at big-M 100.

## Why the prediction was wrong

"Tighter big-M is better" is a claim about the **bound quality** of the LP
relaxation: a smaller M cannot make the relaxation weaker. It is not a claim
about **simplex iteration count**, which depends on the geometry of the relaxed
polytope and on the branching path taken through it. Those were conflated here.
A tighter M can leave the relaxation more degenerate, or move the vertex the
simplex method walks toward, and neither is bounded by the bound-quality
argument.

## What should be taken from this

Not "big-M 100 is worse than 1000", which would repeat the same mistake in the
opposite direction on a single cell. The supported statement is:

> On this problem, the relative performance of the directionality encodings is
> **not stable under a change of bound convention**. Matched big-M went from
> 1.25× faster than pyTFA to 0.73×, and indicator went from slowest to fastest,
> on the same model with only the bound ceiling changed.

So any claim of the form "encoding X beats encoding Y" must carry the bound
convention with it, and the four-route table should be reported rather than a
single ratio extracted from it.

## Process note

This was stated as a prediction in commit messages rather than as a hypothesis
to test. The measurement was already planned and would have answered it either
way; asserting the mechanism in advance added nothing and had to be retracted.
The pattern to avoid is reaching for a mechanism the moment a plausible one is
available — three were proposed for the yeast indicator anomaly and two were
refuted, and this makes a fourth.
