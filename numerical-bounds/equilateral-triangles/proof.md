# A rhombus inequality and concentric polygon tests for unit triangles

**Computational proof draft, pending independent review.** Let $d$ be the upper Banach density of a measurable set in the plane containing no equilateral triangle of side one. Then
\[
 d\le\frac{562146650945}{1029031073143}
   =0.546287343129512\ldots
\]
This improves the [C100a catalog](https://teorth.github.io/optimizationproblems/constants/100a.html) value 0.546303906949 by about 0.00001656. It does not settle the conjectured half. The finite input comes from [Ahraz Arifuddin's earlier certificate](https://github.com/Foundation-0/math0/tree/db92f404c697264ea192a74334d05b8296d43e06/teorth_c100a). Independent implementations here check both his finite input and our new radial bound.

## The combinatorial inequality

It suffices to work with periodic measurable sets. Repeat the part of the set in a half-open square of side $L$ with period $L+2$ on both axes. The density loss tends to zero as $L$ grows, and different copies cannot contribute a unit pair. Take squares approaching the upper Banach density.

Place any finite configuration by a Haar-uniform element of $O(2)$ and an independent uniform translation modulo the period lattice. Write $d$ for periodic density, $F(r)$ for the probability that two points at distance $r$ are both occupied and $N(r)=d-F(r)$, half the probability of disagreement.

In a unit equilateral triangle the probability of exactly one occupied vertex is $3d-6F(1)$, by the first two moments and avoidance. Glue two such triangles along an edge. Their opposite vertices are at distance $\sqrt 3$. When those two vertices disagree, the common edge has at most one occupied endpoint and **exactly one** of the two triangles has a single occupied vertex. Hence
\[
 2N(\sqrt3)\le2(3d-6F(1)).
\]
Two steps of length $\sqrt3$ can join a unit pair. Disagreement across the pair forces disagreement on some step. Therefore
\[
 d-F(1)\le 2N(\sqrt3)\le 6d-12F(1),
 \qquad F(1)\le 5d/11.
\]
Only rotation and translation averaging enter here. No Fourier hypothesis or finite computation is used.

## The finite input and the modifications

Use the finite-probe part of [Arifuddin's proof](https://raw.githubusercontent.com/Foundation-0/math0/db92f404c697264ea192a74334d05b8296d43e06/teorth_c100a/proof.md). Specifically the three admissible mask maxima 17526406012, 17469176851, 16108658132, after cancellation of congruent-copy transfers, give
\[
 K_0d+\sum_r W^0_r F(r)\le B_0,\qquad
 B_0=51104240995,\quad K_0=102982223634,\quad
 K_0+\sum W^0_r=93545443013.
\]
The individual pair coefficients are specified as follows. The local file source_patch.json consists exactly of the fields of [patch.json](https://raw.githubusercontent.com/Foundation-0/math0/db92f404c697264ea192a74334d05b8296d43e06/teorth_c100a/patch.json) except delta and extra_transfers, checked by JSON equality. The bessel_weights at bessel_radii include the 19 original auxiliary tests. Subtract their listed contributions to obtain $W^0$. This identification of the finite input with the source data is also part of the dependency.

For any signs $b_i$ summing to one, let $X_i$ be the samples of the indicator and $T=\sum b_iX_i$. Since $T$ is an integer,
\[
 T(1-T)/2=-\sum_{b_i=-1}X_i-\sum_{i<j}b_i b_j X_i X_j\le0.
\]
Adding a nonnegative multiple of the mean of this test preserves the upper bound and preserves $K+\sum W$ because it vanishes when all bits equal one.

In rows_final.json, original_aux gives the new absolute multipliers in the original order. Each new row has format (kind, n, a, b, q, multiplier).

* ap uses $n$ points $ia/q$ for $0\le i<n$ with signs $(-1)^i$.
* reg uses the origin with positive sign, the regular $n$-gon of radius $a/q$ with all negative signs, and the equally oriented regular $n$-gon of radius $b/q$ with all positive signs. Thus a pair of angular difference $2\pi j/n$ on the same ring has multiplicity $n-j$ when counting increasing indices. Between rings each directed angular difference occurs $n$ times.

Finally add $U(F(1)-5d/11)$ with $U=5200000$. Denote the resulting coefficients by $K,W$. Then $K+\sum W=93545443013+6U/11$.

Let $S=10^{11}$. The check below proves
\[
 D(t)=S^{-1}\sum_r W_r(J_0(tr)-1)\ge0\qquad (t\ge0).
\]
Indeed, for the periodic indicator $f$, Parseval and angular averaging give
$F(r)=\sum_\xi|\widehat f(\xi)|^2J_0(r|\xi|)$
using angular frequencies, with $\sum_\xi|\widehat f(\xi)|^2=d$. The series is absolutely convergent. Hence the modified score is at least $(K+\sum W)d$. Its upper bound $B_0$ now gives the claimed fraction.

## Reproducing the finite check

The inputs are Nakul Tiruviluamala's [compressed certificate](https://raw.githubusercontent.com/theslyprofessor/planar-triangle-free-c100a/1b563af360e710635cf1f474f2b5e21d6bea6426/cert_c100a.json.gz), locally cert.json.gz, and Arifuddin's patch.json linked above. Both are pinned by SHA-256 inside finite.py. No external verifier is used.

    python -I finite.py
    g++ -O3 -march=native -std=c++17 -o finite.exe finite.cpp
    Get-Content finite.txt | .\finite.exe

Represent a vertex $(a,b,c,e)$ by $((a+b\sqrt{33})/36,\sqrt3(c+e\sqrt{33})/36)$. The Python script checks the exact squared distances, using the pair of integer coefficients after scaling by 1296. Every triple of mutually unit distances is forbidden. The base score is sing plus pairs in the input, with delta applied to pairs, including the convention $X_i^2=X_i$. Each transfer adds its table on the u copies with weight w_u, and subtracts it on the v copies with weight w_v. The script checks the ordered distance matrices agree and the total multiplicities balance. By polarization, equal distance matrices give isometric ordered configurations, whose expected table values coincide by placement invariance. Thus the transfers cancel in expectation. The script verifies the exact spectral input after adding the original 19 tests by rational arithmetic in the same basis.

The C++ checker evaluates every local table when its last vertex is assigned. Entries absent from a table have value zero. No term touches both wings of the input partition (checked). For every choice of center bits, enumerate both wings separately, rejecting any completed forbidden triangle within center plus one wing. For a triangle touching both wings, record one bit per wing indicating whether all vertices of this triangle in the center and that wing are occupied. The combination is valid precisely when the two bitmasks have bitwise AND zero. Keeping the highest score per mask in each wing therefore preserves the maximum. All partial sums fit signed 64-bit integers by the Python sum-of-absolute-maxima check. Running these commands reproduced the three maxima above.

## Reproducing the new radial check

Run in this directory with Python 3 and a GNU C++17 compiler supporting signed 128-bit integers. PowerShell commands follow.

    python -I make_input.py
    g++ -O3 -std=c++17 -o verify.exe verify.cpp
    Get-Content spectral.txt | .\verify.exe

Expected output includes 391 radii and 80440 evaluations. The floating-point diagnostic minimum near $t=486.2890625$ is approximately $7.58\cdot10^{-7}$. No proof comparison uses that diagnostic.

### Distances

Put $B=2^{46}$. Each initial or added term of signed weight $w$ gets radius $k/B$ with error at most $1/B$. make_input.py uses rational operations, lower square roots within $2^{-80}$ via integer square root, and Machin's identity with 45 terms per arctangent. The omitted error in $\pi$ is below $20/5^{91}<10^{-58}$. The script checks $P=\lfloor B\pi\rfloor$ and $A=\lfloor 2B/\pi\rfloor$. For a ring angle reduced by reflection, truncating $\pi$ at 38 decimals changes the angle by at most $2\cdot10^{-38}$. The cosine polynomial through degree 70 has error at most $4^{72}/72!$ by Taylor through degree 71. A q33 radius has squared value $(m+n\sqrt{33})/1296$ with $|n|<65536$. For rat the radius is $m/n$, and for sqrt_rat its square is $m/n$. Thus the squared-radius errors are bounded by $2^{-64}$. The script checks the dyadic enclosures by squaring their endpoints.

Use raw for the terms before grouping by $k$, and write $\widetilde D$ for the grouped dyadic function. The script checks $\sum_{\rm raw}|w|<4S$, grouped total absolute weight at most $3S$, and $\sum W<-0.02S$. Since $|J_0'|\le1$ by angular integration, $|D(t)-\widetilde D(t)|\le4t/B$. Exact equality of radii assigned to the same bin is unnecessary.

### Near zero, at infinity, and between samples

Angular integration gives $|J_0(x)-1+x^2/4|\le x^4/24$. For the true raw radii the script proves $\sum wr^2<-S$ and $\sum|w|r^4<30S$. Therefore $D(t)\ge t^2/4-30t^4/24\ge0$ up to $1/8$.

For $x>0$ we have $|J_0(x)|\le 1/\sqrt{x}$. Indeed $u=\sqrt{x}J_0(x)$ satisfies $u''+pu=0$ for $p=1+1/(4x^2)$. The function $u^2+u'^2/p$ is increasing and tends to $2/\pi$ by the large-argument expansions for $J_0,J_1$ and $J_0'=-J_1$. For $65536\le t\le131072$ the script's grouped inverse square root sum gives $D(t)>0.02-5/\sqrt{t}-4t/B>0$. Beyond that, the raw sum gives $D(t)>0.02-7/\sqrt{t}>0$.

We have $|J_0''(x)|\le1$ by angular integration and $|J_0''(x)|\le2/\sqrt x$ by the Bessel equation for $x\ge1$, trivially also below 1. The grouped $\sum |w|(k/B)^{3/2}<5S$ and $k/B<4$ imply $|\widetilde D''(t)|\le10$ globally, and at most $10/\sqrt{t}$ for positive $t$. On an interval $[l/G,r/G]$, where $G=2^{14}$, the checker uses $h=1$ below 1, otherwise the largest power of two with $h^2\le l/G$. The linear interpolation error is at most
\[
 \frac{10(r-l)^2}{8hG^2}.
\]
It bisects until the lesser endpoint value after subtracting $3\cdot10^{-8}$ exceeds this quantity. This budget covers endpoint errors and the uniform $4\cdot65536/B$ displacement for the entire interval.

### Integer evaluation of the Bessel function

The checker evaluates at $x=X/B$ where $X=\lfloor lk/G\rfloor$, introducing another error at most $1/B$. Each computed $J_0$ then has error below $4\cdot10^{-9}$. After the grouped absolute weight factor 3 and the displacement above, the total is below the allotted $3\cdot10^{-8}$.

For $x\le12$ use the power series through index 38 with $z=x^2/4$ at scale $2^{53}$. Rounding $z$ down costs at most $2^{-53} e^{12}$ in the series by differentiating the absolute series and bounding $\sum 36^i/(i!)^2\le e^{12}$. Each recurrence truncation costs at most the same after propagation, since the divisor product over the next $j$ steps is at least $(j!)^2$. The total error is bounded by $39e^{12}2^{-53}+36^{39}/(39!)^2+1/B<8\cdot10^{-10}$. A zero term stays zero in the fixed-point recurrence.

For $x>12$ use [DLMF 10.17(i), (iii)](https://dlmf.nist.gov/10.17#iii). With $\theta=x-\pi/4$, $b_0=1$, $b_j=b_{j-1}(2j-1)^2/(8jx)$, the approximation is
\[
 \sqrt{2/(\pi x)}\sum_{i=0}^9(-1)^i
 (b_{2i}\cos\theta+b_{2i+1}\sin\theta).
\]
The real-argument first neglected terms bound the error by $b_{20}+b_{21}<2\cdot10^{-11}$, evaluated at 12. All recurrence ratios through index 21 are below one, the absolute coefficient sum is below 1.02, and each fixed-point $b_j$ has error at most $j/B$.

Reduce the angle by $n=\lfloor 2X/P\rfloor$ quarters of a turn. Since $x<4\cdot65536$, $n<167000$, the reduced angle has magnitude at most 1 and error at most $((2n+1)/4+1)/B<1.2\cdot10^{-9}$. Restore the quadrant after Taylor sums through degrees 18 and 19. Their errors from truncation and arithmetic are below $1/20!+500/B$ each, since each step propagates the prior term error by a factor at most one and adds at most $2/B$. The amplitude uses the integer floor of $2^{38}\sqrt{A/X}$, verified by squaring on both sides. The floating seed has no role after these checks. Replacing $2/\pi$ by $A/B$ and rounding this amplitude costs less than $5\cdot10^{-12}$. Combining the bounds, including the final product truncations of at most $1/B$ each, gives the stated $4\cdot10^{-9}$ error.

All integer products fit the indicated types. For the small-argument branch the largest unsigned term before scaling is at most $36^6/(6!)^2<4200$, so the product before the shift is below $4200\cdot36\cdot2^{106}<2^{124}$. The large-argument amplitude numerator is below $2^{122}$. The interpolation products are at most $10SB\max(8G^2\cdot256, (4G)^2)$, below $2^{125}$. The scaled arguments use unsigned 64-bit storage with $X<2^{64}$.

