# SO3 Branch-and-Bound

## Problem

The SO3-BB algorithm (`bb_list_run_so3bb`) finds the exact global minimum RMSD
by simultaneous optimization over rotations and molecular permutations:

\[
\mathrm{RMSD}^2 = \frac{1}{N} \min_{R \in \mathrm{SO}(3),\, \sigma \in \mathcal{S}_n}
\sum_{i=1}^n \bigl\| X_i - R\, Y_{\sigma(i)} \bigr\|^2.
\]

The inner rotation problem reduces to maximizing the cross-covariance trace:

\[
\max_{R \in \mathrm{SO}(3)} \operatorname{Tr}\!\bigl(R\, C(\sigma)\bigr),
\qquad
C(\sigma) = \sum_{i=1}^n Y_{\sigma(i)} X_i^T.
\]

Via the quaternion parameterization \(R = R(q)\), this equals \(\lambda_{\max}(K(C(\sigma)))\),
where \(K(C)\) is the \(4\times 4\) symmetric matrix satisfying

\[
\operatorname{Tr}(R(q)\, C) = q^T K(C)\, q.
\]

## Key Bounds

### Constrained upper bound (CU)

For a convex region \(\mathcal{C} \subset S^3\) (the quaternion unit sphere), define

\[
\mathrm{CU}(K, \mathcal{C}) = \max_{\substack{q \in \mathcal{C} \\ \|q\|=1}} q^T K q
\;\leq\; \lambda_{\max}(K).
\]

Because \(K\) is linear in \(C\) and \(C(\sigma) = \sum_i C_{i,\sigma(i)}\),

\[
\mathrm{CU}\!\bigl(K(C(\sigma)),\, \mathcal{C}\bigr)
\;\leq\;
\sum_{i=1}^n \mathrm{CU}\!\bigl(K_{i,\sigma(i)},\, \mathcal{C}\bigr).
\]

### Hungarian lower bound

Define \(F^a_{ij} = -\mathrm{CU}(K_{ij}, \mathcal{C})\).
The Hungarian algorithm applied to \(F^a\) yields a valid lower bound on \(-\lambda_{\max}\):

\[
x_L
= \min_{\sigma} \sum_i F^a_{i,\sigma(i)}
\;\leq\;
-\lambda_{\max}\!\bigl(K(C(\sigma^*))\bigr).
\]

A node is **pruned** whenever \(x_L \geq \mathrm{UB}\) (current upper bound on \(-\lambda_{\max}\)).

## SO(3) Binary Tree

The hemisphere \(S^3 \cap \{q_1 \geq 0\}\) covers all distinct rotations.
At each level \(d = 0, \ldots, D_{\mathrm{conv}}-1\) it is bisected by a half-space constraint
\(a_d^T q \geq 0\), defining a binary tree.
At depth \(D_{\mathrm{conv}} = 9\) the tree has \(2^9 = 512\) leaves;
each leaf is a small convex region \(\mathcal{C}_\ell\) defined by \(\mathrm{ncs} \leq 11\) constraints.

Each internal node \((d, \mathcal{C})\) is bounded via \(x_L = \min_\sigma \sum_i F^a_{i,\sigma(i)}\),
where \(F^a_{ij} = -\mathrm{CU}(K_{ij}, \mathcal{C})\), and pruned if \(x_L \geq \mathrm{UB}\).

## Leaf Evaluation — Phases A / B / C

When a node reaches depth \(D_{\mathrm{conv}}\) without being pruned,
three phases attempt to improve the upper bound.

**Phase A — Hungarian permutation**

The assignment \(\sigma_H\) minimizing \(\sum_i F^a_{i,\sigma(i)}\) is extracted
from the Hungarian solution (with a fallback for degenerate reduced-cost ties).
Its unconstrained maximum \(\lambda_{\max}(K(C(\sigma_H)))\) updates UB if it is tighter.

**Phase B — Alternating optimization** (4 iterations × 2 starting points)

For a fixed quaternion \(q\), the optimal assignment is \(\sigma^* = \arg\max_\sigma q^T K(C(\sigma)) q\),
which is a linear assignment problem solved by Hungarian on \(C_{ij}(q) = q^T K_{ij} q\).
For a fixed \(\sigma\), the optimal quaternion is \(q^* = \arg\max_q q^T K(C(\sigma)) q\),
the leading eigenvector of \(K(C(\sigma))\).
Alternating between these two steps is run twice:
once from \(q_H\) (the optimal quaternion for \(\sigma_H\)) and once from the leaf-centroid quaternion.

**Phase C — Constrained sigma B&B**

An exact branch-and-bound over permutations within \(\mathcal{C}_\ell\) finds

\[
\sigma_{\mathrm{cu}}
= \operatorname{arg\,min}_\sigma\, \bigl(-\mathrm{CU}(K(C(\sigma)),\, \mathcal{C}_\ell)\bigr).
\]

Pruning uses the Hungarian lower bound
\(\mathrm{lb} = \sum_{i < l} F^a_{i,\sigma(i)} + \min_{\text{partial}} \sum_{i \geq l} F^a_{i,\sigma(i)}\).
A branch is cut when \(\mathrm{lb} \geq -\mathrm{CU}_{\mathrm{best}}\).

Unconstrained evaluation of \(\lambda_{\max}(K(C(\sigma_{\mathrm{cu}})))\) then updates UB.

### Exactness

For the leaf \(\mathcal{C}^*\) containing the global optimum \(R^*\),

\[
\mathrm{CU}(K(C(\sigma^*)),\, \mathcal{C}^*) = \lambda_{\max}(K(C(\sigma^*)))
\]

because \(R^* \in \mathcal{C}^*\).  This value is therefore the maximum over all permutations
of the CU objective, so Phase C at leaf \(\mathcal{C}^*\) returns \(\sigma^*\) exactly. \(\square\)

## Performance

Benchmarks use \(N_{\mathrm{apm}} = 3\), \(n_{\mathrm{sym}} = 1\), random inputs, double precision.

| nmol | sigma neval | SO3 leaves | sigma time | SO3-BB time |
|-----:|------------:|-----------:|-----------:|------------:|
| 3 | 12 | 292 | < 0.1 ms | 41 ms |
| 4 | 40 | 332 | < 0.1 ms | 86 ms |
| 5 | 168 | 485 | < 0.1 ms | 275 ms |
| 6 | 730 | 556 | < 0.1 ms | 848 ms |
| 7 | 3 026 | 554 | 5 ms | 2 866 ms |
| 8 | 9 541 | 608 | 8 ms | 17 230 ms |
| 9 | 51 022 | 631 | 78 ms | 109 000 ms |

The number of SO3 leaves visited remains nearly constant (~300–630) as \(n\) grows,
while sigma neval grows roughly as \(O(n!)\).
The current bottleneck is Phase C: each leaf runs a sigma B&B with CU evaluations,
which are ~100× more expensive than a plain eigenvalue computation.
All cases: **n_fail = 0**, max |RMSD diff| \(< 3 \times 10^{-16}\) (machine precision).
