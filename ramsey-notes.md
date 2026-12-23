# A four-cycle against a star

$R(C_4,K_{1,n})$ is the smallest number of vertices that forces either a red four-cycle or a blue star with n leaves in any red-blue colouring of the complete graph.

The [first note](ramsey/ramsey.md) proposes the exact value q² − q + 4 when n = q² − 2q + 4 and q = 4ʳ, r ≥ 2. At q = 16 this gives $R(C_4,K_{1,228})=244$. The [second note](ramsey/odd-degree.md) proposes the upper bound m² + m + 4 when n = m² + 3 and m is even, m ≥ 6. This second statement does not assert equality.

Both are proof candidates pending independent mathematical review. The computations check the arithmetic used in the arguments, not the structural graph lemmas or priority. Neither result settles the asymptotic question in [Erdős problem 552](https://www.erdosproblems.com/552). The notes describe the overlap with [Boza's earlier bounds](https://arxiv.org/abs/2409.12770) and other work.

## Checks

From this directory, using standard Python 3 and assertions enabled:

```sh
python -I ramsey/ramsey_check.py
python -I ramsey/check_odd.py
python -I ramsey/ramsey_interval.py --max 2000 --show 15 17 63 72 255 511
```

For the small cases q = 16 and 64 in the first note, the displayed decimal upper endpoints use the congruence on b as well as nonnegativity: b is at least 2. The coarser estimate already excludes the next odd integer in each case.
