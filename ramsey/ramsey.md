# An exact family of quadrilateral versus star Ramsey numbers

Research draft, 20 December 2026. A proof candidate for review. No priority claim, external submission or automated formal verification.

Write $f(n)=R(C_4,K_{1,n})$, where the star has $n$ leaves.

**Theorem.** For every $q=4^r$ with $r\ge2$,
\[
 f(q^2-2q+4)=q^2-q+4.
\]
The same conclusion holds for every power of two $q\ge256$ such that $\lfloor\sqrt q\rfloor$ is even. Examples are $f(228)=244$, $f(3972)=4036$, $f(65028)=65284$ and $f(261124)=261636$.

The target lies one below Parsons' bound. The proof uses a local restriction on edges in triangles and a second restriction obtained by matching neighborhoods in the deficiency graph. The analytic input is an integer sign count. This addresses the exact-value part of [Erdős problem 552](https://www.erdosproblems.com/552). Its asymptotic question concerning arbitrarily large additive savings remains open.

## 1. Construction

Set $n=(q-1)^2+3$ and $N=n+q$. Over the field with $q$ elements, place an edge between distinct $(a,b),(c,d)$ precisely when $b+d=ac$. Two distinct vertices have at most one common neighbor, since its first coordinate solves the difference of the two equations. The graph is $C_4$-free. In characteristic two the equation for a loop holds exactly for $a=0$. Thus the points of the column $a=0$ have degree $q-1$ and all other points have degree $q$. Delete any $q-3$ vertices from that column. No edges are internal to the column and every outside point has exactly one neighbor in it. The resulting graph on $q^2-q+3=N-1$ vertices has minimum degree at least $q-1$. Its complement has maximum degree at most $n-1$, proving $f(n)\ge N$.

## 2. Two local obstructions

For the upper bound allow more generally $m>z\ge1$, $k=m+1$, $n=m^2+z$ and $N=n+k=mk+1+z$. A counterexample on $N$ vertices is a $C_4$-free graph $G$ of minimum degree at least $k$. Each vertex $v$ has $\sum_{w\sim v}(\deg w-1)\le N-1$ since two distinct two-edge paths from $v$ cannot end at the same other vertex. Thus $\deg v\le k+z/m<k+1$, proving regularity.

Let $A$ be the adjacency matrix. Let $D$ denote both the deficiency graph and its adjacency matrix, joining distinct vertices with no common neighbor in $G$. Then
\[
 A^2=mI+J-D,\quad D\mathbf 1=z\mathbf 1,\quad AD=DA.
\]
Write $D(v)$ for the neighborhood of $v$ in $D$. Let $u_v=|D(v)\cap N_G(v)|$, the number of edges at $v$ in no triangle. Since $G[N_G(v)]$ is a matching plus isolated vertices, $u_v\equiv k\pmod2$.

**Lemma 1.** If $xy$ belongs to a triangle of $G$, then $u_x+u_y\le z$.

*Proof.* Write $w$ for the third vertex of the triangle. For each triangle-free edge $xp$, consider $S_p=N_G(p)\setminus\{x\}$. These sets have size $k-1$, are pairwise disjoint by $C_4$-freeness, and are disjoint from $N_G(x)$ since $xp$ is triangle-free. Neither $x$ nor $w$ is adjacent to a point of $S_p$. For $w$ this uses the absence of a common neighbor of $x,p$, followed by $C_4$-freeness on $x,w,s,p$ for any prospective $s\in S_p$. Each of the remaining $k-2$ neighbors of $y$ is adjacent to at most one point of $S_p$ by $C_4$-freeness. Here $p$ itself cannot be a neighbor of $y$, since $xp$ is in no triangle. Hence $D(y)$ meets each $S_p$. Such points cannot be adjacent to $y$ since then $x,y,s,p$ would form a $C_4$. These $u_x$ points are therefore distinct from the $u_y$ points of $D(y)$ adjacent to $y$. This proves the claim. $\square$

Put $e_x=e(G[D(x)])$. Each point in $D(x)\cap N_G(x)$ is isolated in $G[D(x)]$, as any neighbor there would have a common neighbor with $x$.

**Lemma 2.** For each $x$, all but at most $2z(z-1)$ neighbors $y$ in $G$ satisfy $e_x+e_y\le {z\choose2}$. If $z\ge3$ and $e_x={z\choose2}$, there are at most $z(z-1)$ exceptions.

*Proof.* For $y\sim_G x$ and $p\in D(x)$, the number of neighbors of $p$ in $D(y)$ is
\[
 (DA)_{yp}=(AD)_{yp}=|N_G(y)\cap D(p)|\ge1
\]
since the last set contains $x$. To be larger than one, some $r\in D(p)\setminus\{x\}$ must also be adjacent to $y$. Each such $r$ gives at most one $y$ since $x,r$ have at most one common neighbor. Discarding at most $z(z-1)$ neighbors $y$ therefore makes all these counts one. The reverse counts for the points of $D(y)$ are at least one by the same argument. The two sets have equal size, so the edges across them give a perfect matching of the two labeled copies.

Also discard neighbors $y$ with $D(x)\cap D(y)\ne\varnothing$. There are at most $z(z-1)$ by counting length-two paths in $D$ from $x$. If $G[D(x)]$ is a clique with $z\ge3$, any such overlap would give a point of $D(y)$ with at least two neighbors in $D(x)$, already excluded. For the remaining $y$ the sets are disjoint. No pair in $D(x)$ that forms an edge in $G$ can map to an edge in $D(y)$, since the four endpoints and the matching edges would form a $C_4$. This proves the inequality. $\square$

## 3. Spectral estimates at excess three

From now on take $z=3$, $m$ odd, $k=q=m+1$. Every nonprincipal eigenvalue of $A$ has absolute value between $\sqrt{m-3}$ and $\rho=\sqrt{m+3}$ by the formula for $A^2$ and the regularity of $D$. For any set of $w$ vertices inducing at most $d w$ directed edges in $G$, applying this lower spectral bound $-\rho$ to the centered indicator gives
\[
 (k+\rho)w^2/N-\rho w\le dw,\qquad
 w\le H_d:=N(d+\rho)/(k+\rho).
\]

By parity $u_v\in\{0,2\}$. Let $B=\{v:u_v=2\}$, $b=|B|$. All internal edges of $B$ are triangle-free by Lemma 1. Thus $b\le H_2$. Counting triangle incidences gives $b\equiv Nk/2\bmod3$.

Write $T_j=\operatorname{tr}(AD^j)$. These are nonnegative counts, with $T_0=0$ and $T_1=2b$. Further,
\[
 T_2=2\sum_x e_x,\qquad
 T_2\le 2(N-b)+4H_{12}.
\]
Indeed $e_x=0$ on $B$, and the vertices with $e_x\ge2$ induce maximum degree at most $12$ by Lemma 2. All other vertices have $e_x\le1$.

For $T_3$, among walks of length three in the cubic graph $D$ with a backtrack there are exactly five per oriented edge with the specified endpoints, by inclusion-exclusion on the two possible immediate reversals. There are $3\cdot2^2=12$ walks without immediate reversal per start. Consequently
\[
 T_3\le 10b+12N,\qquad T_j\le N3^j\quad(j\ge4).
\]

Let $s$ be the number of negative eigenvalues of $A$ minus the number of positive ones on $\mathbf 1^\perp$. It is an odd integer since $N$ is even and the restricted operator is nonsingular. Simultaneously diagonalize $A,D$. On $\mathbf 1^\perp$, eigenvalues $\lambda,\delta$ satisfy $\lambda^2=m-\delta$. Expanding $(m-\delta)^{-1/2}$ by the binomial series and subtracting the principal eigenvalue contribution gives
\[
 s=\frac{k}{\sqrt{m-3}}-\frac1{\sqrt m}\sum_{j\ge1}
 \frac{\binom{2j}{j}}{4^j}\frac{T_j}{m^j}.
\]
The coefficients decrease, so for $j\ge4$ use $35/128$ and the geometric sum. Thus
\[
 \frac{k}{\sqrt{m-3}}-\frac{C}{\sqrt m}
 \le s\le \frac{k}{\sqrt{m-3}},
\quad
 C=\frac b m+\frac{3T_2}{8m^2}+\frac{5(10b+12N)}{16m^3}
 +\frac{35\cdot81N}{128m^3(m-3)}.
\]

## 4. A uniform cutoff

Set $x=\sqrt q\ge16$, so $m=x^2-1$ and $N=x^4-x^2+4$. We have $\rho=\sqrt{x^2+2}\le x+1/x$. Since $(d+t)/(k+t)$ increases in $t$ for $d<k$,
\[
 \frac b m\le \left(x^2+\frac4{x^2-1}\right)
 \frac{x+2+1/x}{x^2+x+1/x}\le x+1.
\]
For the last inequality, after clearing the final denominator the difference is $(x+1)(1-4/(x-1))/x$. Also $H_{12}/N\le (x+12+1/x)/x^2<0.11$ and $N/m^2=1+1/m+4/m^2<1.005$. Therefore
\[
 \frac{3T_2}{8m^2}<0.92,\quad
 \frac{5(10b+12N)}{16m^3}<0.016,\quad
 \frac{35\cdot81N}{128m^3(m-3)}<0.001.
\]
The middle estimate follows from $b/m^3\le(x+1)/(x^2-1)^2\le17/255^2$ and $N/m^3<1.005/255$. All decimals here denote exact rationals. Since $1/\sqrt m\le (1+0.6/x^2)/x$ by squaring,
\[
 C/\sqrt m < (1+1.94/x)(1+0.6/x^2) < 1+2/x.
\]
Now $x+2/x\le k/\sqrt{m-3}=x(1-4/x^2)^{-1/2}$ by the first-order binomial lower bound. This forces
\[
                    x-1<s\le q/\sqrt{q-4}<\sqrt{q+5}.
\]
Here $q^2/(q-4)=q+4+16/(q-4)<q+5$. When $\lfloor x\rfloor$ is even, the first possible odd integer is $t=\lfloor x\rfloor+1$. Thus if $t^2\ge q+5$, we have proved the upper bound even for arbitrary even $q$ in this range. For powers of two $t^2-q\equiv1\bmod8$. Equality $t^2-q=1$ would make $t-1,t+1$ powers of two differing by two, hence $q=8$. So $t^2-q\ge9$ and section 1 proves equality. Besides the even exponents, infinitely many odd exponents qualify since the binary expansion of $\sqrt2$ contains infinitely many zeros, giving $\lfloor2^r\sqrt2\rfloor$ even for the corresponding shifts.

## 5. The cases q = 16 and q = 64

The graph induced by $B$ is 2-regular. Every triangle-free edge has both endpoints in $B$ and there are no other edges inside $B$ by Lemma 1. For $v$ outside $B$ put $d_v=|N_G(v)\cap B|$. Then $\sum d_v=b(k-2)$. Among the $b(b-1)$ ordered pairs of distinct points of $B$, the $2b$ adjacent pairs have no common neighbor, and the $2b$ pairs connected by a two-edge path within $B$ already have their unique common neighbor there. These are disjoint families since the internal edges are triangle-free. Therefore $\sum d_v(d_v-1)\le b(b-5)$. Cauchy's inequality gives
\[
 b(k-2)^2\le(N-b)(b+k-7)
\]
for $b>0$. Together with the triangle congruence this gives $b\le68$ at $q=16$ and $b\le551$ at $q=64$. In both cases $b\equiv Nk/2\equiv2\bmod3$, hence $b\ge2$. The numerical upper endpoints below retain the first subtracted term of the series, giving $s\le k/\sqrt{m-3}-2/m^{3/2}$.

At $q=64$ use $\lfloor H_{12}\rfloor=1126$ in $T_2\le2(N-b)+4\lfloor H_{12}\rfloor$. Substituting this bound gives a bound for $C$ increasing in $b$. With $b=551$ it gives $7.0146<s<8.259$, impossible.

At $q=16$ let $u$ count vertices with $e_x=0$ and $c$ those with $e_x=3$. We have $u\ge b$. Lemma 2 gives each of the $c$ vertices at least $10$ neighbors in the set of $u$ vertices. Mixing applied to the two centered indicators gives
\[
 10c\le16cu/N+\rho\sqrt{c(N-c)u(N-u)}/N.
\]
Consequently, when $g=10N-16u>0$ and $h=18u(N-u)$, one has $c\le\lfloor Nh/(h+g^2)\rfloor$. Always $c\le N-u$. For $u=0,\ldots,244$ substitute these upper bounds into
\[
 4mb+3\sum_x e_x\le 60\min(68,u)+3(2(N-u)+c).
\]
The maximum right side is $5211$, attained in this numerical bound at $u=68,c=25$. Thus the first two terms of $C$ total at most $5211/(4m^2)$. With $b\le68$ in the third term, this gives $3.0031<s<4.585$, impossible. The function zero_clique_bound in ramsey_interval.py executes the 245 integer checks. All intervals are checked with rational arithmetic and outward-rounded square roots. This completes the proof. $\square$

## 6. Other consequences and checks

The same local argument yields another family of one-unit improvements over Parsons' bound. Take $z=5$, $m>5$ even, $k=m+1$. Parity gives $u_v\in\{1,3,5\}$, and $u_v=5$ is impossible since $k>5$ forces a triangle incident with $v$, contradicting Lemma 1 at its other endpoint. The set with $u_v=3$ induces maximum degree at most three. With $b$ its size and $\rho=\sqrt{m+5}$, the mixing bound gives $b\le H_3=m^{3/2}+O(m)$. Therefore $T_1=N+2b$. For $T_2$, a $C_4$-free graph on four vertices has at most four edges and one on two vertices has at most one. Since points on triangle-free incident edges are isolated in $G[D(v)]$, we get $T_2\le8(N-b)+2b$. The backtracking count is now $T_3\le9T_1+80N$. The sign formula with 5 in place of 3 implies
\[
 \tfrac12\sqrt m-1-O(m^{-1/2})\le s\le\tfrac12\sqrt m+O(m^{-1/2}).
\]
Thus on any fixed closed subinterval of $(0,1)$ for $\tfrac12\sqrt m\bmod 2$, for all sufficiently large even $m$ in that interval the odd integer again cannot exist. These intervals approach relative density $1/2$ among even $m$ by counting integers between consecutive squared endpoints. Similarly the bound in section 4 gives lower relative density at least $1/2$ among odd $m$ for excess 3 by using the sharper upper endpoint $x+O(1/x)$.

Reproduce finite exclusions with Python 3, using only the standard library.

    python -I ramsey_interval.py --max 2000 --show 15 17 63 72 255 511

For $z=3$ the script also uses $T_2\le6(N-b)$ and for both values of $z$ it uses triangle-incidence divisibility. All bounds substituted for $T_2$ have slope at least $-6$ in $b$, so increasing $b$ weakens the lower bound on $s$. A non-exclusion is inconclusive.

## 7. Background and scope

- [Boza, Exact Values and Bounds for Ramsey Numbers of C4 Versus a Star Graph](https://arxiv.org/abs/2409.12770), especially Theorem 4, covers $n=m^2+3$ for $m\equiv2\bmod6$ with $m\ge8$. Here section 3 treats odd $m$. The local blocks in Lemma 1 are related to the neighborhood decomposition in that work.
- [Zach7036, candidate resolutions for 39 and 51](https://github.com/zach7036/c4-star-ramsey), uses the commuting deficiency graph, spectral sign obstruction and fifth moments. These precede the present argument.
- [Kawane, Closed-Form Spectral Integrality Barriers, Jensen Pair-Counting Collapse, and Infinite Families of Star-Quadrilateral Ramsey Bounds for Erdős Problem 552, version 2](https://zenodo.org/records/24994501), dated December 8, 2026. The paper uses spectral power-series restrictions, including a density-one family for **even** $m$ at excess three. For excess two it uses the cycle structure of the triangle-deficient set and a Cauchy or Jensen count analogous to section 5. The present section 5 needs Lemma 1 to obtain that structure at excess three.
- [The aiXiv progress page for 552](https://aixiv.online/problems/erdos-552) lists several recent preprints at excess two. Candidate proofs indexed there are not assumed as inputs here.
- The affine lower construction is standard in spirit. No novelty is claimed for the lower bound or the use of spectral series. The main candidate contributions are Lemmas 1 and 2, their combination to control the second trace, and the resulting exact family. Priority remains to be checked against wider sources.
