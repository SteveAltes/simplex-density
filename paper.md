# Density tolerance for nine-dimensional simplices

Working paper · 16 December 2026 · [Research roles and AI disclosure](README.md#research-process)

**Research direction:** Steve Altes and Remy Altes. **Mathematics, computation, code, writing, and initial self-review:** Perplexity Computer.

## Abstract

A nondegenerate nine-dimensional simplex has at least two stable facets whenever its measurable volume density is bounded almost everywhere between $m$ and $(191/169)m$ for some $m>0$. In particular, a 13% increase from minimum to maximum density cannot produce monostability, regardless of the shape of the simplex or the distribution of the material. The proof combines an exact finite calculation for rooted trees with a one-dimensional bound on the displacement of a weighted centroid. A directional estimate handles the only rooted tree that limits the ordinary trace bound. For the associated ten-vector optimization problem, we enclose the optimum in an interval of width $10^{-12}$ and prove that the normalized minimizing Gram matrix is unique up to relabeling and has rank two. We do not determine the optimal density tolerance.

## The question

Call a facet **stable** if the orthogonal projection of the center of mass onto the affine hull of that facet lies in its relative interior. A projection on its boundary does not count. A simplex with just one stable facet is called monostable.

**Theorem 1 (density tolerance).** Let $K$ be any nondegenerate nine-dimensional Euclidean simplex. Give it a measurable volume density $\rho$ satisfying, for some $m>0$,

$$
m\le \rho(x)\le \frac{191}{169}m
\quad\text{for almost every }x\in K.
$$

Then $K$ has at least two stable facets. The endpoints are included. In particular this holds with the simpler upper bound $1.13m$.

The quantitative question is how far nonuniform mass can move the center of mass before a second stable facet can disappear. The natural distance here is in barycentric coordinates, since it is independent of the shape of the simplex. With $\lambda$ the barycentric coordinate vector of the center of mass and $\mathbf u=(1/10,\ldots,1/10)$, we prove

$$
\begin{aligned}
\text{one stable facet} &\ \Longrightarrow\
 100\lVert\lambda-\mathbf u\rVert^2>0.0028,\\
\text{the stated density bound} &\ \Longrightarrow\
 100\lVert\lambda-\mathbf u\rVert^2<0.00275.
\end{aligned}
$$

All terminating decimals in this paper are exact rationals.

### Context

[Dawson and Finbow](https://link.springer.com/article/10.1023/A:1010339220243) excluded monostatic simplices in dimensions through eight. For a facet-normal construction, see [Domokos and Kovács, Section 2.2](https://arxiv.org/html/2103.13727v4). The equal-density case in dimension nine follows from the results of [Papp, Regős, Domokos and Bozóki, Theorem 7 and Corollary 6](https://arxiv.org/html/2302.04252v2), as explained below. Their treatment of point masses also supplies precedents for the tree and positive-matrix methods. Our proof of Theorem 1 does not require their computational data.

[Peng](https://hexagonmath.org/pdf/2612.01593v1) studies a different separation problem for three-dimensional homogeneous polyhedra. [Almádi, Dawson and Domokos, Theorem 2.5](https://arxiv.org/html/2612.20133v1) study optimal density weighting for a prescribed center of mass. Here the estimate is uniform over both the shape of a nine-simplex and the choice of its density. We make no priority claim.

## Facets and rooted trees

For now let $G$ be any interior point. Write $\ell_0,\ldots,\ell_9$ for the affine barycentric coordinates of $K$, put $\lambda_i=\ell_i(G)>0$, and set $v_i=\nabla\ell_i/\lambda_i$. Then

$$
 \ell_i(G+x)=\lambda_i(1+v_i\cdot x),
 \qquad \sum_i\lambda_i v_i=0.
$$

The projection of $G$ onto the hyperplane of facet $i$ is $G-v_i/\lVert v_i\rVert^2$. Substitution into the remaining barycentric coordinates shows that facet $i$ is not stable exactly when some $j\ne i$ satisfies

$$
 v_i\cdot v_j\ge\lVert v_i\rVert^2. \qquad (1)
$$

Such a $j$ has strictly larger norm: equality of norms would imply $v_j=v_i$ by Cauchy–Schwarz and hence identical facet planes. In particular a largest-norm vector gives a stable facet. If only one facet is stable, choose one witness $p(i)$ for each other $i$. Following these arrows strictly increases the norm, so every path ends at the same root. We have a rooted tree on ten vertices, which we label so that the root is 0 and $p(i)<i$.

For uniform density, $\lambda_i=1/10$ and $\sum_i v_i=0$. The gradients span nine dimensions, so the displayed positive dependence is the only dependence up to scale. Its coefficients do not sum to zero. Thus the $v_i$ are affinely independent and form the vertices of an auxiliary simplex whose equal-point-mass centroid is zero. The inequalities (1), ordered by decreasing norm, would give it a unique unstable vertex by [Theorem 7 of Papp et al.](https://arxiv.org/html/2302.04252v2). Their Corollary 6 requires at least eleven vertices. The point masses here are on the auxiliary simplex, not on $K$.

## Two bounds for ten vectors

Consider arbitrary real Euclidean vectors $v_0,\ldots,v_9$, not all zero, obeying (1) along a rooted tree. Write $V$ for the matrix with rows $v_i^T$, and put

$$
 H=VV^T,\quad S=\sum_i v_i,\quad T=\operatorname{tr}H,\quad
 L=\lambda_{\max}(H)=\lVert V\rVert_{\mathrm{op}}^2 .
$$

Define $C_{10}$ as the infimum of $\lVert S\rVert^2/T$ over all these choices, with no dimension restriction. For the geometric application it is more useful to compare with $L$ than with $T$.

**Theorem 2 (trace and direction).** The following statements hold:

$$
 0.002050755164<C_{10}<0.002050755165, \qquad (2)
$$

$$
 \lVert S\rVert^2>0.0028\,L. \qquad (3)
$$

Only the rooted path with arms of lengths five and four can attain the minimum in (2). The next two sections prove these claims by exact certificates. The final mathematical section describes the optimizer.

### The trace certificates

Let $e_i$ be the standard coordinate vectors in ten dimensions, $J$ the all-ones matrix and $I$ the identity. For a tree put

$$
 Q_i=2e_ie_i^T-e_ie_{p(i)}^T-e_{p(i)}e_i^T.
$$

Use the matrix inner product $\langle A,B\rangle=\operatorname{tr}(A^TB)$. The edge conditions give $\langle Q_i,H\rangle\le0$, and $\langle J,H\rangle=\lVert S\rVert^2$. A certificate consists of positive integer weights $w_1,\ldots,w_9$ such that, with $D=10^{15}$,

$$
 J-cI+D^{-1}\sum_{i=1}^9 w_iQ_i\succ0. \qquad (4)
$$

Pairing (4) with nonzero positive semidefinite $H$ gives $\lVert S\rVert^2>cT$. The [certificate file](certificates.json) and [integer verifier](verify.py) establish (4) for all 719 rooted shapes. For 718 of them $c=0.0028$, which proves (3) immediately since $T\ge L$. For the remaining shape, with parent list

$$
 (0,1,2,3,4,0,6,7,8) \qquad (5)
$$

in order of children 1 through 9, the value is $c=0.002050755164$. The minimum in (2) exists: after imposing $\operatorname{tr}H=1$ each feasible Gram set is compact, every positive semidefinite matrix is a Gram matrix, and the number of trees is finite. Thus strict lower bounds persist at the minimum.

For (5), the ten planar integer vectors in the same file satisfy all nine edge inequalities strictly and yield

$$
 \frac{\lVert S\rVert^2}{T}
 =\frac{2050755164929716059086262570}
 {999999999999784001589949922434}
 <0.002050755165.
$$

This proves (2) and isolates (5). The witness is not a nine-dimensional simplex and does not give an upper bound on the best physical density tolerance.

### The directional certificates

The trace estimate for (5) is too weak for (3). We use a small collection of projections so that one of them removes little of the leading eigenvector of $H$. Define the following two columns by their transposes:

$$
\begin{aligned}
 u^T&=(-864,-160,84,175,205,212,-162,80,172,205),\\
 v^T&=(-5,-514,-393,-240,-123,-45,511,399,255,147).
\end{aligned}
$$

Take both orders $(a,b)=(u,v),(v,u)$ and form $d=4a+kb$ for each integer $-4\le k\le4$. Put $P_d=dd^T/(d^Td)$. The two endpoints for the second order repeat projectors from the first, leaving sixteen. Each of the eighteen columns satisfies

$$
 d^Td\ge15\max(\lVert u\rVert^2,\lVert v\rVert^2).
$$

**Covering observation.** For any unit $y\in\mathbb R^{10}$, choose the order so $|a^Ty|\le|b^Ty|$. If both vanish, take $k=0$. Otherwise round $-4a^Ty/(b^Ty)$ to a nearest integer $k$, necessarily in the permitted range. Then $|d^Ty|\le |b^Ty|/2$, and hence $y^TP_dy\le1/60$.

For $\gamma=0.00285$, [sixteen further weight lists](directions.json) certify, on tree (5),

$$
 J-\gamma(I-P_d)+D^{-1}\sum_i w_i^{(d)}Q_i\succ0. \qquad (6)
$$

Take $y$ to be a unit eigenvector of $H$ for $L$ and choose $d$ by the covering observation. Since $H-Lyy^T$ and $I-P_d$ are positive semidefinite, their inner product is nonnegative. Pairing (6) with $H$ gives

$$
 \lVert S\rVert^2>\gamma\langle I-P_d,H\rangle
 \ge\gamma L(1-y^TP_dy)
 \ge 0.0028025\,L>0.0028\,L.
$$

This completes Theorem 2. The covering argument, rather than sampling eigenvectors, is what makes the finite check uniform in direction.

### Consequences for a center of mass

Return to the geometry. If just one facet is stable then $V^T\lambda=0$, so $S=10V^T(\mathbf u-\lambda)$. Equation (3) implies

$$
 0.0028\,L<\lVert S\rVert^2\le100L\lVert\lambda-\mathbf u\rVert^2.
$$

Here $L>0$, proving the required displacement bound. A second useful sufficient condition for at least two stable facets is $\max_i\lambda_i/\min_i\lambda_i\le1.034$. Indeed, taking $b$ to be the midpoint of the largest and smallest coordinates gives $S=V^T(\mathbf 1-\lambda/b)$ and

$$
 \lVert S\rVert^2\le L\sum_i(1-\lambda_i/b)^2
 \le10L(34/2034)^2<0.0028L.
$$

## How much can a density move the centroid?

Let $X$ be uniform in $K$ and $\Theta=(\ell_0(X),\ldots,\ell_9(X))$. Rescale the physical density to $1\le\rho\le r=191/169$. By affinity, the center of mass has barycentric coordinates

$$
 \lambda=\frac{\mathbb E[\rho(X)\Theta]}{\mathbb E[\rho(X)]}.
$$

These are strictly positive. For any unit $h\in\mathbb R^{10}$ perpendicular to $\mathbf1$, put $Y=\sqrt{110}\,h^T\Theta$. Then $Y$ has mean zero and variance one. Indeed dilation gives $\Pr(\Theta_i\ge t)=(1-t)^9$ for $0\le t\le1$, so $\mathbb E\Theta_i=1/10$ and $\mathbb E\Theta_i^2=2/110$. By barycentric symmetry and the unit sum, $\mathbb E\Theta_i\Theta_j=1/110$ when $i\ne j$.

The density of $Y$ is proportional to the eight-dimensional area of parallel sections of $K$. After translation to a common hyperplane, the Minkowski interpolation of two sections lies in the intermediate section by convexity. The [Brunn–Minkowski inequality](https://courses.grainger.illinois.edu/cs498sh3/sp2023/lec/22/jl.pdf) makes the eighth root of section area concave on the support. Thus the density is unimodal, with endpoint values assigned by one-sided limits. This covers repeated projection values among the vertices.

### A one-dimensional lemma

**Lemma.** For such a unimodal density of mean zero and variance one, with $a=11/200$,

$$
 \mathbb E|Y-a|<9/10. \qquad (7)
$$

Choose a sign so that $Z=\pm(Y-a)$ has a mode $s\ge0$. Put $z=\mathbb EZ=\pm a$. Then $\mathbb EZ^2=1+a^2$.

The density is a mixture of uniforms on intervals with common endpoint $s$. Indeed, write it as the integral over heights of the indicators of its superlevel intervals. Split each interval at $s$, give each positive-length piece weight equal to its length times the height differential, and normalize its indicator to integrate to one. The total weight is one. With $T'$ denoting the other endpoint, integrate the first moment, second moment and twice the negative part on each interval to get

$$
\begin{aligned}
 \mathbb ET'&=2z-s,\\
 \mathbb E(T')^2&=3(1+a^2)-2sz,\\
 \mathbb E|Z|&=z+\mathbb E g_s(T'),
\end{aligned}
$$

where $g_s(t)=t^2/(s-t)$ for $t<0$ and $g_s(t)=0$ otherwise. For every real $t$,

$$
 g_s(t)\le\frac{((s+1)t-2)^2}{(s+2)^3}.
$$

For nonnegative $t$ this is immediate. For $t=-x<0$, clear positive denominators and use

$$
 (s+x)((s+1)x+2)^2-(s+2)^3x^2
 =(x-2)^2\big((s+1)^2x+s\big)\ge0.
$$

Substitution of the two moments bounds $(s+2)^3\mathbb E|Z|$ from above by

$$
 N=z(s+2)^3+(s+1)^2\big(3(1+a^2)-2sz\big)-4(s+1)(2z-s)+4.
$$

The following identities give a strictly positive margin for all $s\ge0$:

$$
\begin{aligned}
 40000\big(\tfrac9{10}(s+2)^3-N\big)
 &=(s-1)^2(38200s+7637)+3948s && (z=a),\\
 &=(s-1)^2(33800s+7637)+17148s && (z=-a).
\end{aligned}
$$

At zero the right side is 7637, and elsewhere its last term is positive. Since reflection does not change the absolute value, this proves (7).

### Proof of Theorem 1

Use $Y-a$ before any reflection. The midpoint of the density interval gives

$$
 \mathbb E[\rho(X)(Y-a)]
 \le-\frac{r+1}{2}a+\frac{r-1}{2}\mathbb E|Y-a|<0,
$$

because $(r+1)a=(r-1)9/10$. No independence between density and projection is needed. Dividing by the positive average density yields $h^T(\lambda-\mathbf u)<a/\sqrt{110}$. Unless $\lambda=\mathbf u$, take $h$ in the direction of $\lambda-\mathbf u$. Including the centroid case, we obtain

$$
 100\lVert\lambda-\mathbf u\rVert^2
 <\frac{100a^2}{110}=\frac{11}{4000}=0.00275<0.0028.
$$

A unique stable facet is therefore impossible. A largest-norm vector supplies at least one, so there must be at least two.

## Structure of the trace minimizer

This section is independent of the density argument once (2) and the exceptional shape have been established. It concerns the trace quotient, not the directional bound.

**Theorem 3.** Fix the labeling (5) and normalize $T=1$. The Gram matrix attaining $C_{10}$ is unique, has rank two and satisfies equality on every tree edge. In particular all minimizing configurations are planar up to Euclidean isometry of their linear spans and relabeling.

**Proof.** Put $c=C_{10}$ and let $\mathcal H$ be the compact convex set of positive semidefinite matrices with trace one, without imposing the tree inequalities. There are positive semidefinite matrices in this set with all nine inequalities strict: take a scalar vector $x$ with $x_i=2^{-\operatorname{depth}(i)}$, add a sufficiently small positive multiple of $I$ to $xx^T$ and normalize the trace.

The image of $\mathcal H$ under

$$
 H\longmapsto(\langle Q_1,H\rangle,\ldots,\langle Q_9,H\rangle,
 \langle J,H\rangle-c)
$$

is compact convex and disjoint from the open strictly negative orthant by optimality. By separating these convex sets we obtain a nonzero nonnegative linear functional which is nonnegative on the image: nonnegativity of its coefficients follows from unboundedness of the orthant in each negative direction, and its supremum there is zero. Its last coefficient is positive by the strictly feasible point above. Normalizing that coefficient to one and testing rank-one matrices of trace one gives

$$
 M=J-cI+\sum_i t_iQ_i\succeq0,\qquad t_i\ge0.
$$

In fact $t_i>0$ for every child $i$. If $t_i=0$, test $M$ on $e_0-e_i$. The $J$ term vanishes, the identity term is $-2c$, and all remaining edge terms vanish because their child coordinate is zero. This contradicts $c>0$.

For any optimizer $H$, $\langle M,H\rangle=\sum_i t_i\langle Q_i,H\rangle$ is simultaneously nonnegative and nonpositive. Every edge is therefore tight. Moreover $MH=0$, since the squared Frobenius norm of $M^{1/2}H^{1/2}$ vanishes.

Order the vertices along the path from one leaf through the root to the other leaf. Then $M-J$ is tridiagonal with no zero on the first off-diagonal, since every $t_i>0$. A vector in its kernel is determined by its first entry by successive row equations. Its nullity is at most one. Adding $J$ of rank one gives $\dim\ker M\le2$, so every optimizer has rank at most two.

Rank one is impossible. For a scalar configuration satisfying (1), a nonzero child requires a parent of the same sign and at least the same magnitude. All nonzero entries therefore share the root's sign, giving quotient at least one, contrary to (2). Thus every optimizer has rank two and range exactly $\ker M$.

If two distinct optimizers existed, the line through them would preserve trace, all tight edge equations and the objective. On the common two-dimensional range both matrices are positive definite. Their nonzero difference has trace zero and is indefinite there. Following the line to the boundary of the positive semidefinite cone on that range therefore yields a rank-one optimizer, a contradiction. This proves uniqueness.

## Verification and limitations

The [standard-library checker](verify.py) enumerates all $9!=362880$ parent maps with $p(i)<i$. Each rooted tree admits such a labeling. Recursively code a vertex by the sorted tuple of its children's codes, with an empty tuple at leaves. Induction on size shows that equality of root codes is exactly rooted isomorphism. The verifier compares the 719 codes with the supplied data and checks the sixteen projector cases separately.

After multiplying (4) by $D$ and (6) by $D(d^Td)$, the matrices are integral. Fraction-free elimination checks exact divisions and all 7,350 leading principal determinants. Positivity implies positive definiteness by Sylvester's criterion. The checker also verifies the planar witness, covering norms, scalar comparisons and polynomial identities. For the identities, the degrees are at most three in each variable, so four exact evaluations per variable suffice by interpolation.

The [second checker](audit_simplex.py) roots all 106 nonisomorphic free trees on ten vertices and tests all 735 matrices using characteristic polynomials. For real symmetric $A$, strictly positive coefficients of $\det(tI+A)$ preclude any nonpositive eigenvalue. The second checker uses the same certificate files, but different enumeration and linear algebra. It expands the scalar identities symbolically.

These programs certify the finite calculations, not the full written proof. The small interval in (2) does not measure uncertainty in a physical threshold. The planar optimizer need not give a realizable nine-simplex, and the estimates for a density and for a direction need not be sharp simultaneously. We do not claim peer review, a Lean formalization or optimality of $191/169$.
