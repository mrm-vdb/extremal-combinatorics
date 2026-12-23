# Quadrilateral–star Ramsey numbers at excess three and odd degree

Research draft for independent audit, 20 December 2026.

**Theorem.** For every even integer $m\ge6$,
\[
 R(C_4,K_{1,m^2+3})\le m^2+m+4 .
\]

Here $K_{1,n}$ has $n$ leaves. This is a one-unit improvement over Parsons' bound throughout this family. The argument is for the exact-value direction of [Erdős problem 552](https://www.erdosproblems.com/552). It leaves the question about unbounded additive improvements open.

[Boza, Theorem 4](https://arxiv.org/abs/2409.12770) proves the bound for $m\equiv2\bmod6$ with $m\ge8$. [Kawane, version 2, Theorem 1](https://zenodo.org/records/24994501) uses spectral sign information to reach a density-one set of even $m$, with narrow gaps. The same spectral method originates in the [work on $m=6$ by zach7036](https://github.com/zach7036/c4-star-ramsey/blob/main/R_C4_K1_39.md). The new ingredients here are a structural description of the second trace, a bound for the third trace and a counting obstruction at $m=28$. The previous [odd-$m$ argument](ramsey.md) treats the complementary parity.

## 1. Regularity and the matching

Put $k=m+1$ and $N=mk+4$. A counterexample on $N$ vertices is a $C_4$-free graph $G$ of minimum degree at least $k$. The two-edge paths from a fixed vertex $v$ avoiding immediate reversals have pairwise distinct endpoints, so
\[
 m\deg v\le\sum_{x\sim v}(\deg x-1)\le N-1.
\]
Thus $G$ is $k$-regular. Write $A$ for its adjacency matrix and $D$ for the graph joining distinct vertices with no common neighbor in $G$, as well as its adjacency matrix. Then
\[
 A^2=mI+J-D,\qquad D\mathbf1=3\mathbf1,\qquad AD=DA.
\]

Let $u_v$ be the number of incident edges in no triangle of $G$. Then $u_v=1$ or $3$, since the edges that are in triangles pair up at $v$ and $k$ is odd. If $xy$ belongs to a triangle $xyw$ in $G$, then $u_x+u_y\le3$. Indeed for each triangle-free edge $xp$ the set $S_p=N_G(p)\setminus\{x\}$ has size $k-1$, and the sets for different $p$ are disjoint by $C_4$-freeness. Neither $x$ nor $w$ has a neighbor in $S_p$, by triangle-freeness of $xp$ and the forbidden quadrilateral $x,w,s,p$. Each other neighbor of $y$ has at most one neighbor in $S_p$, since it is distinct from $p$ and common neighbors are unique when they exist. Thus one vertex in $S_p$ has no common neighbor with $y$. This vertex is not adjacent to $y$, since $x,y,s,p$ would be a quadrilateral. The $u_x$ vertices so obtained and the $u_y$ unmatched neighbors of $y$ all belong to $D(y)$, proving the bound.

Every vertex is on a triangle since $k>3$. Consequently $u_v=1$ everywhere. Also $Nm$ is divisible by six by counting edges in triangles, excluding $m\equiv2\bmod6$. The edges in $A\cap D$ form a perfect matching $U$. Write $U(x)$ for the partner of $x$. Then $D=U+F$, where $F$ is a union of disjoint cycles and no edge of $F$ belongs to $G$.

## 2. Only tetrahedral components contribute to the second trace

Write $T_j=\operatorname{tr}(AD^j)$ and let $t$ count the components of $D$ isomorphic to $K_4$.

**Lemma.** $T_2=8t$. Every triangle of $D$ outside its $K_4$ components is a cycle of $F$. If $m-3$ is not a square then $t\le k$.

Label a cycle of $F$ by $x_i$, with indices modulo its length. At $(x_i,x_{i+1})$, commutation of $A$ with $D$ gives
\[
 A_{x_i,x_{i+2}}=A_{x_{i-1},x_{i+1}}.
\]
Indeed $U(x_{i+1})$ cannot be adjacent in $G$ to $x_i$, as that would give a common neighbor of the two consecutive vertices. Thus all pairs two steps apart are adjacent in $G$, or none are. Call the former cycles active. A triangle of $F$ cannot be active.

On an active cycle put $p_i=1$ if $U(x_i)=x_{i+2}$ and $0$ otherwise. Suppose $p_i=0$. Since $x_i$ is adjacent in $G$ to $x_{i+2}$ and $U(x_i)$ is adjacent in $D$ to $x_i$, commutation forces $U(x_i)$ to have a $G$-neighbor in $D(x_{i+2})$. That neighbor cannot be $x_{i+1}$, by absence of a common neighbor for $x_i,x_{i+1}$. Nor can it be $U(x_{i+2})$, which would complete a quadrilateral using the two matching edges. Therefore
\[
                 U(x_i)\sim_G x_{i+3}.
\]
In a cycle of length four this is impossible, since $x_{i+3}$ is consecutive to $x_i$ in $F$. Thus an active four-cycle uses the two opposite pairs as matching edges and gives a $K_4$ component of $D$.

Suppose now the active cycle has length at least five. Consecutive zeros $p_i=p_{i+1}=0$ would force both $U(x_i)\sim_G x_{i+3}$ and $U(x_{i+3})\sim_G x_i$, by applying the same argument in reverse. This gives a quadrilateral using the two matching edges. The four vertices are distinct, since the forced edges exclude $U(x_i)=x_{i+3}$. Thus there are no consecutive zeros. Also $p_i=p_{i+2}=1$ is impossible since the matching edges would meet. Pick any one. Two steps later there is a zero, whose two neighbors must both be ones, impossible. This exhausts the active cycles.

In $D(x)$ the vertex $U(x)$ is isolated in the graph induced by $G$, since a neighbor there would share the common neighbor $U(x)$ with $x$. Thus $T_2=\operatorname{tr}(DAD)$ counts two directed edges at each vertex on an active cycle and zero elsewhere. Conversely every $K_4$ component of $D$ has an active four-cycle, giving the identity. A triangle of $D$ containing a matching edge would force an active cycle, proving the assertion about the remaining triangles.

Finally the space of vectors constant on each component of $D$ is exactly its eigenspace at three, so is invariant under $A$. In the component-indicator basis its restriction is the integer matrix recording the constant numbers of neighbors in each component. The trace is at least $t$, since each $K_4$ has internal degree one in $G$. On the all-ones vector the eigenvalue is $k$, and on its orthogonal complement within this space the eigenvalues are $\pm\sqrt{m-3}$ by the formula for $A^2$. If this root is irrational the integer trace must equal $k$. This proves the lemma.

## 3. The third trace

**Lemma.** $T_3\le12N$.

Put $Y=\operatorname{tr}(AUF^2)$, $Z=\operatorname{tr}(AFUF)$ and $C=\operatorname{tr}(AUFU)$. From $\operatorname{tr}(ADUF)=\operatorname{tr}(AUFD)$ we obtain $Z=Y+C$, since $U^2=I$ and $\operatorname{tr}(AF)=0$. In particular $Y\le Z$. Expanding $(U+F)^3$ without assuming $U$ commutes with $F$, and using transpose and cyclicity of trace, gives
\[
 T_3=N+C+2Y+Z+\operatorname{tr}(AF^3)=N+2Z+Y+\operatorname{tr}(AF^3).
\]
Here $Z$ sums over $x$ the number of ordered $G$-edges from the two neighbors of $x$ in $F$ to the two neighbors of $U(x)$ in $F$. This is at most three per $x$. An overlap would forbid a loop and otherwise all four would give a quadrilateral. Finally any three-step walk in $F$ with a backtrack ends at an $F$-neighbor, so only the two walks per start without immediate reversals can contribute to $\operatorname{tr}(AF^3)$. This proves $T_3\le N+3\cdot3N+2N$.

## 4. A spectral exclusion

The eigenvalues of $A$ on $\mathbf1^\perp$ have absolute values between $\sqrt{m-3}$ and $\sqrt{m+3}$. Let $s$ be the number of negative eigenvalues there minus the number of positive ones. It is an odd integer since $N$ is even. Simultaneously diagonalize $A,D$ and use $\lambda^2=m-\delta$ on this subspace. Expanding $(m-\delta)^{-1/2}$ and separating the principal term gives
\[
 H=s\sqrt m=(m+1)(1-3/m)^{-1/2}-
    \sum_{j\ge1}\frac{\binom{2j}{j}}{4^j}\frac{T_j}{m^j}.
\]
All traces are nonnegative, $T_1=N$ and $T_j\le N3^j$. The coefficients decrease. Writing $B=(m+1)(1-3/m)^{-1/2}-N/(2m)$, the two lemmas give
\[
 B-\frac{3t}{m^2}-\frac{15N}{4m^3}-\frac{35\cdot81N}{128m^3(m-3)}
 \le H \le B-\frac{3t}{m^2}.                                      \tag{1}
\]

First take $m\ge1000$. Direct binomial bounds give
\[
 m/2+2+\frac{23}{8m}\le B\le m/2+2+\frac3m .
\]
Indeed for the lower bound retain terms through the quadratic and for the upper bound replace all coefficients from the quadratic onward by $3/8$. Using $t\le N/4$ in (1) gives $m/2+1.24<H<m/2+2.01$, by $N/m^2<1.002$. Squaring yields $4<4s^2-m<9$, leaving only $6,8$ by parity. In either case $m-3$ differs from the square $(2s)^2$ by $9$ or $11$, too little for it to be a square. Thus $t\le m+1$. Substituting again in the lower bound of (1) gives
\[
 H> m/2+2-\frac{3.95}{m}.
\]
For example, the coefficient subtracted after the constant term is bounded by
$3(1.001)+(15/4)(1.002)+(35\cdot81/128)(1.002)/997-23/8<3.95$.
Yet $4s^2-m\le8$ gives
\[
 H\le\tfrac12\sqrt{m(m+8)}\le m/2+2-4/m+16/m^2
\]
by squaring. This is a contradiction.

For even $6\le m<1000$, the accompanying standard-library script [check_odd.py](check_odd.py) checks (1) with outward rational bounds for square roots. The upper endpoint uses $t\ge0$ and the lower endpoint uses $4t\le N$, strengthened to $t\le k$ when $m-3$ is nonsquare. The only intervals containing an odd integer occur at $m=28,92,188$. The last two violate the triangle count in section 1. At $m=28$ only $s=3$ remains.

## 5. The exceptional order 816

Take $m=28$, $k=29$, $N=816$. The checker applies (1) again to show $19\le t\le63$. Indeed $t\le18$ gives $s>3$ and $t\ge64$ gives $s<3$.

Let $E$ be the union of the $K_4$ components in $D$, so $b=|E|=4t$. For each vertex $x$, let $a_x=|N_G(x)\cap E|$. We first prove
\[
                     a_x\le2\qquad (x\notin E).                      \tag{2}
\]
A vertex has at most one $G$-neighbor in any particular $K_4$ component, since two such neighbors would have a common neighbor. Suppose a component $C$ of $D$ outside $E$ reaches at least three different $K_4$ components by $G$-edges. By the component-indicator argument in section 2, every vertex of $C$ has exactly one such neighbor in each of these three components.

Each of the three neighbor maps gives a four-coloring of $C$. Its fibers have equal size $w=|C|/4$, since the degrees from the corresponding $K_4$ into $C$ are constant. The colors on the three $D$-neighbors of a vertex are precisely the other three colors. Indeed this is $DA=AD$ evaluated between that vertex and each point of the $K_4$. In particular vertices at distance one or two in $D$ cannot have the same color. Any two colorings together are injective, since two shared colors would be two common neighbors in $G$. Hence $w\le4$. At each vertex the three colorings therefore give $3(w-1)$ distinct other vertices in its own color classes. At most $4w-4-3(w-1)=w-1\le3$ vertices can be at distance exactly two in $D$.

By section 2 every vertex of $C$ lies in at most one triangle of $D$. If it lies in one, its two neighbors on the triangle each lead to a vertex of the fourth color, and these must be distinct since two triangles cannot share an edge. Its third neighbor leads to two vertices of the remaining two colors. This gives four vertices at distance two, impossible.

Thus $C$ is triangle-free. At each vertex the six walks of length two without immediate reversal have endpoints in three colors, each reached twice. The bound just proved forces exactly three distinct endpoints, so $w=4$. Further, each pair of neighbors has a second common neighbor. To see the resulting contradiction, take a vertex with neighbors $a,b,c$. Write $r_a,r_b,r_c$ for the additional common neighbors of the pairs $bc,ca,ab$. These are distinct by their colors. The third neighbor of each $r_i$ has the starting color. At $a$ the pair $r_b,r_c$ must have an additional common neighbor, so their third neighbors coincide. Repeating at $b$ makes all three coincide. These eight vertices exhaust all their degrees, giving a component of size eight contrary to $w=4$. This proves (2).

Now $\sum a_x=kb$ and $\sum a_x^2=(m-3)b+b^2$ by applying the identity for $A^2$ to the indicator of $E$. By (2) we have $\sum_{x\in E}a_x\ge31b-2N$. Use $a_x^2\ge18a_x-81$ on $E$ and $a_x^2\ge a_x$ elsewhere. This gives
\[
 (25+b)b\ge 17(31b-2N)+29b-81b=475b-34N.
\]
Thus $b(450-b)\le34N=27744$, impossible for $76\le b\le252$ by checking both endpoints of this concave quadratic. This completes the proof. $\square$

## Verification and limitations

Run `python -I check_odd.py` in this directory. The script checks only the explicit arithmetic interval test and the final one-variable comparison, not the structural lemmas. The argument is a proof candidate requiring independent review and a wider priority check.

