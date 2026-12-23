# How EM converges, and why it is not accelerated

`xrate -t` fits a grammar by expectation maximization. Each round is one
E-step over every alignment, followed by an M-step for each of the grammar's
parts: the null rule probabilities, and the initial distribution and rate
matrix of each Markov chain. `-mr` caps the number of rounds, `-mi` sets the
smallest fractional increase in log-likelihood worth continuing for (0.001 by
default), and `-f` forgives that many consecutive non-increasing rounds before
stopping.

The loop keeps the best parameters it has seen, not the last ones, so the
grammar it writes is the best round of the run. `ECFG_EM_PROGRESS` logs the
log-likelihood of each round; set `-mi 0 -f 99` to override the stopping rule
and see the whole trajectory.

## The shape of the trajectory

Across twelve grammar and alignment combinations, spanning total improvements
from 0.9 to 4847 bits, EM reaches 95% of its total climb within **2 to 13
rounds**, and the length of that climb does not grow with the size of the
problem. An HKY85 chain reaches it in 3 rounds on an 18-row, 1800-column
alignment and in 2 on a 4-row, 46-column one, and the longest climb measured,
13 rounds, is a pfold grammar on a 37-row alignment of 104 columns.

No run loses likelihood during the climb. Every decrease occurs after the
model has essentially arrived, as the parameters wander around the optimum
rather than settling exactly on it. The size of that wander scales with the
magnitude of the likelihood: on the small test alignments the worst single
drop is a few thousandths of a bit, and on the 1800-column alignment it
reaches two bits out of 4847.

Two consequences follow. A tolerance much tighter than the default buys no
better fit, only more rounds that end below a likelihood already reached; and
because the best round is what gets written, the wander costs time rather than
accuracy.

## Why there is no acceleration step

A fixed-point accelerator such as SQUAREM treats EM as a map, extrapolates
along `F(x) - x`, and falls back toward plain EM when the likelihood fails to
improve. It pays on problems whose likelihood creeps upward over hundreds of
rounds at a steady linear rate. The measurements above show xrate's EM is not
such a problem: there is no slow tail to extrapolate along, the climb is a
handful of rounds, and each accelerated step costs two E-steps instead of one,
so even halving a climb of five rounds loses.

The wander also removes the accelerator's safeguard. Deciding whether to keep
an extrapolated step means comparing likelihoods whose differences, near the
optimum, are the same size as the wander itself, so the decision would be made
inside the noise.

Were it ever worth revisiting, the obstacle to implementing it is that the
parameters are not a vector. They are split across a sparse transition matrix
held as quantized integer log-probabilities, one `EM_matrix_params` of
doubles per chain, and the `PScores` of a parametric grammar, with each
initial distribution and each normalized parameter group constrained to a
simplex and each rate matrix to zero row sums. Extrapolation would have to
flatten all of that into one unconstrained transform and map back.
