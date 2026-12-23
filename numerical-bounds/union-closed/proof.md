# Repricing two entropy strips for Frankl's union-closed sets conjecture

**Conditional proof draft.** A small numerical improvement, subject to the correctness of the underlying entropy argument. This is far from the conjectured $1/2$.

Let $\mathcal F$ be a finite union-closed family with nonempty union. The proposed conclusion is that some element is present in at least
$$
 \frac{2807169}{6944881}=0.404206925935807\ldots
$$
of the sets. Compare the [Tao catalogue, 6a](https://teorth.github.io/optimizationproblems/constants/6a.html) entry $0.404206013319548\ldots$ marked unrefereed. The improvement is about $9.13\cdot10^{-7}$.

## Inputs and provenance

* We rely on [Shao and Zhou, *A frequency bound above 0.4042 for union-closed families*](https://aixiv.online/html/2612.04396v1), especially Sections 2, 5 and 9. Their [archive](https://github.com/Puniru01/frankl-4042) is pinned in [expose.py](expose.py).
* We use the [Tiruviluamala moment table and verifier](https://github.com/theslyprofessor/opt-certs-2026-12/tree/059163751e408b5b9ebebb0ce750ddda023480d0/C_6a_v2) as an exact arithmetic library. [tail_rates.py](tail_rates.py) pins both input hashes. Those authors supply the analytic argument, marks, grids, original comparisons and moment framework.
* The new data are 16 pairs of price functions, 37 changes to three dual coefficients and eight band subdivisions. We reuse the ten-symbol inequalities without modification. The core of the improvement is to condition both prices on the **same short entropy interval** before taking the convex combination. Using a single unmarked price on the much wider original interval throws away slack.

## 1. The target reserve

Keep $p=0.4042$, $s=1-p$, $B=0.765$, $\gamma=0.124$, $\gamma_m=0.13626373627$, $w=1-\gamma/\gamma_m$, $c=0.1316$ and $K=B+\gamma+1/2=1.389$. Increase the reserve to $\rho=0.0000238$. In Section 2 of Shao–Zhou the core and tail estimates at this reserve give $\rho t\le K(t-t^2)$, where $t=\min(1,p/p_*)$ and $p_*$ is the maximum element frequency. Thus $t<1$ and $p_*\ge pK/(K-\rho)=2807169/6944881$.

## 2. Why the core prices can be changed

The [recomputed rates](rates.json) for the 288 original strips, obtained by [core_rates.py](core_rates.py), show that the only section needing attention is M. Outside M-b05 all certified rates already exceed $\rho$. The exact last field of each record supplies the comparison. The first field is for sorting only.

On $0.575\le e\le0.580$, subdivide at multiples of $1/3200$ into 16 intervals $[l,r]$. For each use the marked M-b05 sheet for its original containing interval (split at $0.5775$), and the unchanged unmarked plain-s07 templates which cover $[0.575,0.590]$. The new price functions depend only on $e$ through the interval selected before the experiment. No change is made to the marks, the ten-symbol bound, its offsets or the common-mask profile at $0.67$.

Write $X,Y$ for the independent, identically distributed prediction parameters of Section 5 with $\mathbb E X\ge s$, $\mathbb E h(X)=e$. In each branch use linear splines $g,A,C$ on that sheet's own grid. We check that $g(x)\ge r_0(x-s)$ with $r_0\ge0$, $0\le A(x)\le b$, $C(x)\ge0$. Thus
$$
 J(x,y)=g(x)(y-s)+A(x)(h(y)-l)+C(x)(r-h(y))
$$
has nonnegative expectation. For the unmarked branch use $b=3B-1$ with no tilt or base tax. For the marked branch use $b=3B-1+\gamma_m c$ and the original tax $\tau(x)=\gamma_m[M+L u(x)-C_0\psi(x,0.67)]$ read from the pinned common-mask profile.

The expression checked in each rectangle is its old template price $D+L_{\rm row}\cdot(xy,x(1-y),y(1-x),(1-x)(1-y))$ plus
$$
 [b(h(x)+h(y))-\tau(x)-\tau(y)-J(x,y)-J(y,x)]/2,
$$
where $\tau=0$ on the unmarked side. This expression is separately concave. The coefficients of the entropies are nonnegative, the remaining spline terms are affine in each variable and the marked tax is convex on each side of the half knot, as in Shao–Zhou (5.2). Therefore the least corner value is a valid lower bound, including when entropy values at vertices are rounded down. The raw grid order in each rectangle is preserved. Taking the minimum of the template values at a common pair of vertices across neighboring rectangles is safe because the added terms agree there.

If the resulting lower bounds are $z_0,z_m$, the required condition is $(1-w)z_m+wz_0\ge \rho r$. The [16 paired witnesses](narrow16.json) give minimum ratio $0.00002385936872\ldots$. The unmarked lower bound itself may be negative. The weighted statement is the one needed in (3.8). The original template checks for these two sheets were also rerun directly, covering 2,377,761 pairs.

## 3. Moment reserve

The remaining dependence on $\rho$ is in the tail estimate (6.2), specifically $C_m=2N_0m-B-1+\gamma c-\rho$ and the large-$m$ check. Nine angular sectors are unchanged. The tables named `table_23800_i.json` list patches at zero-based indices of the pinned 675-band table. For each of eight difficult bands the `missed` entry refers to an **exact replacement by four subintervals** in the corresponding `split_23800_i_j.json`. The original endpoints are checked before substitution. At one final subinterval the tilt weight also changes. Only the numerical discovery scripts use linear programming. The final replay calls the original sector routines including subinterval continuity, endpoint slack, sign checks and entropy majorization on every band. The recorded replay has 699 bands and 354,929 intervals. A trial with an incorrect endpoint inequality was rejected and is superseded by this log.

## 4. Replay

Use Python 3 with assertions enabled in this directory. The reduced replay needs only the supplied files and Python's standard library. The full baseline replay also requires GNU C++17 with signed 128-bit support.

~~~powershell
python -I expose.py
python -B -S baseline.py
python -B -S core_rates.py
python -B -S check.py
~~~

The [baseline](baseline.py) completed a successful replay of all 46 template groups. It checks the source templates and original auxiliary inequalities. The local [refinement](check.py) independently verifies the changed prices and replays the upgraded moment table. The numerical search used to find the witnesses is not needed for this replay. The result remains dependent on the mathematical deductions in the source papers and their numerical checker design. There has been no outside mathematical review of this refinement.

