# Can an optimal Ising ring be cut open?

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)

## Question

Consider a ring of $n\ge3$ spins with cyclic indices, $\sigma_i=\pm1$, with zero field and dimensionless ferromagnetic bonds $J_i\ge0$. Its equilibrium law is
$$
           \pi(\sigma)\propto \exp\left(\sum_iJ_i\sigma_i\sigma_{i+1}\right).
$$
Each site at rate one redraws its spin from the conditional equilibrium law given the other spins. Write $\gamma$ for the smallest positive eigenvalue of minus the continuous-time generator.

At each fixed ring size $n$ and parameter $0<\mu<1$ maximize mean coupling at a prescribed minimum gap. With a factor two for convenience, put
$$
            K_n(\mu)=\max_{J}\left\{\frac2n\sum_i J_i:\ \gamma\ge1-\mu\right\},\quad K(\mu)=\sup_{n\ge3}K_n(\mu).
$$
A bond can vanish. Neither a list of bond strengths nor a number of occurrences of each strength is fixed.

Uniform bonds have best value $H=\operatorname{artanh}\mu$, as follows from (3) below.

**If $K_n(\mu)>H$, must some optimizer at this same size have at least one bond exactly zero?**

Cutting even one bond opens the cycle into a chain. Such a cut could permit stronger remaining bonds without sacrificing the requested rate of equilibration. The condition in the question isolates optimization gains beyond a uniform ring.

## Size selection

For comparison, let $p(\mu)$ be the least period of any bond pattern attaining $K(\mu)$. A period is a positive divisor of the ring size for which translation by that many sites preserves all the bonds. Uniform bonds have period one.

We determine $p$ and prove the zero-bond property in two limits of the fixed-size problem. The joint finite-size assertion remains open.

\newpage

# 1. Results for review

Set
$$
   k=\frac{\mu}{\sqrt{1-\mu^2}},\qquad H=\operatorname{arsinh} k
      =\operatorname{artanh}\mu,\qquad h=\pi/2,\qquad m=\pi/4 ,
$$
and define
$$
   f(z)=\operatorname{arsinh}(k\sin z),\qquad
   C(u,v)=f(u+v)+f(v-u),\qquad 0\le u,v\le h .
$$

**Theorem 1.** The supremum is attained for every $\mu$, including by a pattern containing an exactly zero bond. One finite search for $K$ is given in Sections 3–5.

**Theorem 2.** For $\mu\le1/\sqrt3$ one has $K=H$ and $p=1$. For $1/\sqrt3<\mu\le1/\sqrt2$ one has $p=4$. A winning cell in units of $2J_i$ is
$$
           (2f(a),\ H-f(2a-h),\ 2f(a),\ 0),
              \qquad a=\arcsin(1/(\sqrt3\mu)).                \tag{1}
$$
For every $\mu>1/\sqrt3$ this same formula gives mean strictly exceeding $H$.

**Theorem 3.** For $\mu$ sufficiently close to one, define $w>0$ by
$$
                  we^w=4k^2/\mathrm e.
$$
Only $j=\lfloor w\rfloor,\lceil w\rceil$ need be tested. Take the larger of
$$
   V_j=\frac1{j+1}\max_{0=u_0\le u_1\le\cdots\le u_j=h}
                         \sum_{i=1}^j C(u_{i-1},u_i) .         \tag{2}
$$
This gives $K$. Each problem (2) is strictly concave in the free coordinates. The least winning $j$ gives $p=j+1$. The optimal period increases by single steps, with one transition in each sufficiently large strip $q<w<q+1$ for integer $q$.

Theorem 4 determines all intervening periods. Sections 13–14 give fixed-size results including the leading constant of the odd-size threshold.

\newpage

# 2. A local spectral condition

Write $T_i=\cosh(2J_i)$, $S_i=\sinh(2J_i)$. Nacu [1, Corollary 6 and Lemma 9] gives the exact full gap through
$$
        1-\gamma=\max_{y\ne0}
             \frac{2\sum_i S_i y_i y_{i+1}}
                  {\sum_i T_i(y_i^2+y_{i+1}^2)}.              \tag{3}
$$
The reference uses a uniform single-site draw per step, with relaxation scaled by $n$. Our generator is $n$ times that transition matrix minus $nI$. The identity extends from positive to nonnegative bonds by continuity, since the finite chain is always irreducible and its reversible symmetrization varies continuously.

We claim that feasibility is equivalent to existence of cyclic labels $X_i\in[-1,1]$ satisfying
$$
   \begin{pmatrix}
    \mu(T_i+X_i)&-S_i\\
    -S_i&\mu(T_i-X_{i+1})
   \end{pmatrix}\succeq0\qquad\text{for every }i .             \tag{4}
$$
Sufficiency follows by summing the quadratic forms.

For necessity choose a strictly positive vector $v$ such that
$$
   S_{i-1}v_{i-1}+S_i v_{i+1}\le\mu(T_{i-1}+T_i)v_i.
$$
Such a vector exists by the Perron eigenvector on each connected component of positive edges in (3), taking value one at isolated sites. Set
$$
       X_i=\frac{S_i v_{i+1}}{\mu v_i}-T_i .
$$
The second diagonal in (4) is at least $S_iv_i/v_{i+1}$. The first equals $S_i v_{i+1}/v_i$. This gives positive semidefiniteness.

If $X_i<-1$ then $T_i+X_i>0$ and
$$
 X_{i+1}\le T_i-\frac{S_i^2}{\mu^2(T_i+X_i)}<X_i
$$
because $T_i^2-X_i^2<S_i^2/\mu^2$. Iteration contradicts cyclicity. Similarly if $X_{i+1}>1$, solving the determinant inequality backwards gives $X_i>X_{i+1}$. The label range follows.

\newpage
# 3. Increasing blocks

Set $X_i=\cos(2u_i)$ with $0\le u_i\le h$. Given consecutive labels $X=\cos(2u),Y=\cos(2v)$, (4) is equivalent to
$$
                       0\le2J_i\le C(u,v).                    \tag{5}
$$
Indeed the diagonal entries are nonnegative and the determinant condition with $T=T_i$ reads
$$
          T^2-k^2(X-Y)T-1-k^2(1-XY)\le0.
$$
The positive root is $\cosh C(u,v)$ by the addition formula, since
$$
 2\sin(u+v)\sin(v-u)=X-Y,\qquad
 \sin^2(u+v)+\sin^2(v-u)=1-XY .
$$
Also $C\ge0$ as $\sin(u+v)\ge|\sin(v-u)|$. Thus any angle cycle gives feasible bonds by taking equality in (5). Conversely for an optimal ring every edge must saturate (5) for any admissible labels.

## A telescoping correction

Put
$$
 P(u)=\tfrac12 f(2u-h),\qquad
 D(u,v)=C(u,v)+P(u)-P(v).
$$
The corrections sum to zero around any cycle. Whenever $u\ge v$,
$$
                          D(u,v)\le H,                         \tag{6}
$$
with equality exactly for $u+v=h$. In fact $P(u)-P(v)\le f(u-v)$ by integrating $f'$ on an interval of length $2(u-v)$ in $[-h,h]$ and moving it to the center, since $f'$ is even and decreases on $[0,h]$. Then use $f(u+v)\le H$.

Cut the cyclic list after each edge where $u_i\ge u_{i+1}$. There is at least one such edge. A block of $j$ strictly increasing steps followed by this type of edge contributes at most
$$
       B_j(u_0,\ldots,u_j)=
            H+\sum_{i=1}^j D(u_{i-1},u_i).
$$
This includes $B_0=H$. Thus $K$ is at most the supremum of $B_j/(j+1)$ over nondecreasing blocks of every length.

\newpage

## Reflection makes the bound exact

For a nondecreasing block, use a cycle with the successive labels
$$
        u_0,\ldots,u_j,\quad h-u_j,\ldots,h-u_0.
$$
Repeat if necessary to have at least three sites. The reflected internal edges have the same costs since $C(h-v,h-u)=C(u,v)$. Both connecting edges have corrected cost $H$ by substitution, even if they increase. This realizes $B_j/(j+1)$ as a feasible mean. In particular
$$
      K=\sup_{j\ge0}\ \max_{0\le u_0\le\cdots\le u_j\le h}
                          B_j/(j+1) .                          \tag{7}
$$
If $K=H$, the all-$m$ labels give uniform bonds and the alternating labels $0,h$ give a zero bond at the same mean. If $K>H$, a maximum is attained in (7), since
$$
                  B_j\le(j+1)H+kh+H .                        \tag{8}
$$
This follows by $f(v-u)\le k(v-u)$ for increasing steps and $|P|\le H/2$. In particular any trial value $U>H$ gives an explicit cutoff $j+1\le(kh+H)/(U-H)$ for the search.

## Consequences for all optimizers

In the case $K>H$, any maximizing block of (7) has strictly increasing steps. Otherwise a repeated angle could be removed and its contribution $f(2u_i)\le H$ deleted, improving the average. In any angle representation of an optimal ring the cut after each nonincreasing edge must therefore give maximizing blocks. Each nonincreasing edge must connect complementary angles by (6).

We show that every maximizing block for $K>H$ has $u_0=0$ or $u_j=h$. In the reflected construction either equality gives a zero bond. This step will also isolate the mechanism by which uniform couplings cease to be optimal.

\newpage

# 4. Endpoint comparison

**Lemma.** Fix $v\in(0,h)$ and vary $u$ over $0\le u\le\min(v,h-v)$. The maximum of $D(u,v)$ occurs only at endpoints.

To prove it let $X=\cos(2u)$, $Y=\cos(2v)$, $p_0=1/k^2$ and $T=\cosh C(u,v)$. Thus $-1<Y<1$ and $|Y|\le X\le1$. Solving the equality in (5) for $X$ gives
$$
 X=\frac{p_0 T^2+YT-p_0-1}{T-Y}
    =p_0T+(1+p_0)Y-\frac{(1+p_0)(1-Y^2)}{T-Y}.
$$
In particular $X$ increases strictly with $T$ and $T>1$. Up to an additive constant the objective is
$$
          \operatorname{arcosh}T-\tfrac12\operatorname{arsinh}(kX).
$$
Its derivative has the sign of
$$
               4(p_0+X^2)-(T^2-1)(dX/dT)^2,
$$
by comparing two positive terms. Multiplying by $(T-Y)^4$ and expanding gives the product
$$
                   (T-Y)(X+Y)\,Q(T-1).
$$
Writing $p=p_0$ within this identity, the coefficients of $Q(z)$ in ascending powers of $z$ are
$$
 \begin{aligned}
    &-4(p+1)(1-Y)^2,\qquad -6(1-Y)^2,\\
    &3(1-Y)(4p-1+Y),\qquad 4p(3-Y)+2Y,\qquad 3p .
 \end{aligned}
$$
They have exactly one sign change. If the quadratic coefficient is positive then the cubic coefficient is greater than $(1-Y)(3-Y)+2Y>0$. Hence $Q$ has exactly one positive root, by Descartes' rule and its endpoint signs. The prefactor is positive in the interior. The derivative can change sign only from negative to positive, proving the lemma.

\newpage
# 5. Attainment and the first change

For an increasing pair $u<v$ one can assume $u+v\le h$ by the reflection $(u,v)\mapsto(h-v,h-u)$ preserving $D$. If $v=h$ then $u=0$ and $D=H$. Otherwise apply the lemma. The endpoint $u=\min(v,h-v)$ gives $D\le H$ by equality of angles or complementarity. Thus any maximum exceeding $H$ for a single increasing step requires $u=0$ or, before reflection, $v=h$.

Now suppose a maximizing block in (7) has $j\ge2$ and $K>H$. By reflecting the entire block we may arrange $u_1\le m$. Indeed $u_{j-1}\ge u_1$, and under reflection the new second angle is $h-u_{j-1}$. Varying $u_0$ affects only the first step. By the lemma its optimal value must be zero, since equality with the next angle has already been excluded. This proves the assertion on the endpoints in Section 3 and the attainment statement in Theorem 1.

## Sharp uniform range

The one-step block with angles $0,v$ has mean
$$
       Y(v)=\frac{B_1(0,v)}2
           =f(v)+\frac{H-f(2v-h)}4 .
$$
In $0<v<h$ the sign of $Y'$ is that of $1+k^2-3k^2\sin^2 v$. Indeed compare $2f'(v)$ with $f'(2v-h)$, cancel the positive factor $2k\cos v$ and square. The resulting difference of numerators is
$$
          (1-\sin^2 v)(1+k^2-3k^2\sin^2 v).
$$
For $k\le1/\sqrt2$ the maximum is $Y(h)=H$. Thus every step satisfies $D\le H$ and $K=H$. Otherwise the unique maximizer is the angle $a$ of (1), with $Y(a)>H$. Reflecting this one-step block gives precisely (1). Together with (8) this also gives the promised finite search in the nonuniform regime.

\newpage

# 6. Why the first winning period is four

Suppose $1/\sqrt2<k\le1$. We rule out maximizing blocks in (7) with $j\ge2$. A useful bound is
$$
         f'(z)+f'(h-z)\le2f'(m)\qquad(0\le z\le h).           \tag{9}
$$
In fact
$$
  f'(z)=\frac{k\cos z}{\sqrt{1+k^2\sin^2z}},\qquad
  f''(z)=-\frac{k(1+k^2)\sin z}{(1+k^2\sin^2z)^{3/2}}.
$$
For $0\le z\le m$ we have $f''(z)\ge f''(h-z)$. On squaring the magnitudes and clearing denominators the relevant difference factors as
$$
    (\cos^2 z-\sin^2 z)
       [1-(3k^4+k^6)\cos^2 z\sin^2 z]\ge0 .
$$
This proves (9) by symmetry.

Use Section 5 to take $u_0=0$, $u_1\le m$. Fix $v=u_2$. The part depending on $u=u_1$ is
$$
                      2f(u)+f(u+v)+f(v-u).
$$
This is strictly concave on $[0,v]$. If $v\le m$ the derivative at $v$ is $2f'(v)+f'(2v)-k>0$, since $2f'(m)>k$ for $k\le1$. This contradicts strict increase of the maximizing angles. For $v>m$, the derivative at $m$ is
$$
                    2f'(m)-f'(h-z)-f'(z),\qquad z=v-m,
$$
nonnegative by (9). Thus $u_1=m$.

The reflected block has second angle at most $m$ as well. Applying the same reasoning gives $u_j=h$ and $u_{j-1}=m$, so $j=2$ by strict increase. Its mean $4f(m)/3$ is strictly below $H$ for $0<k\le1$. Indeed the derivative of $4f(m)-3H$ in $k$ is $4/\sqrt{2+k^2}-3/\sqrt{1+k^2}$, changing sign just once from minus to plus. The difference vanishes at zero and is negative at one, since $(2+\sqrt3)^2<(1+\sqrt2)^3$.

\newpage

## Least period and ties

Only single-step increasing blocks can therefore occur when $1/\sqrt2<k\le1$. Their maximizing pairs are precisely $(0,a)$ and $(h-a,h)$ by the strict endpoint comparison and uniqueness of the maximum of $Y$. Each intervening nonincreasing step must go to the complement by (6). Hence the two pairs alternate. The bond pattern in (1) has just one zero per four bonds since $a<h$. Its least period is four. This proves Theorem 2.

# 7. Large coupling

Write $A=\log(4k^2)=w+1+\log w$. For a strictly increasing step $u<v$ put
$$
                 s=\sin^2 v-\sin^2 u\in(0,1].
$$
The two sines in $C$ have product $s$. We use
$$
   A+\log s\le C(u,v)\le H+\operatorname{arsinh}(ks)
         \le A+\log(s+1/k)+O(k^{-2}).                        \tag{10}
$$
The first bound follows by $\operatorname{arsinh}x\ge\log(2x)$. For the second, the sum of two copies of $\operatorname{arsinh}(k e^y)$ with fixed sum of the arguments $y\le0$ is maximized at an endpoint by convexity. For the last use $H=\log(2k)+O(k^{-2})$ and $\operatorname{arsinh}x\le\log(2x+1)$.

For any $j\ge1$ the full block in (2) with $\sin^2 u_i=i/j$ therefore gives
$$
        V_j\ge U(j),\qquad
        U(x)=\frac{x}{x+1}(A-\log x).
$$
As $U'(x)=(A-\log x-x-1)/(x+1)^2$, its real maximum is $U(w)=w$. Taking the nearest integer to $w$ gives
$$
                      K\ge w-O(w^{-2}).                      \tag{11}
$$
A full block closing from $h$ to zero has zero closing cost in $C$, so (2) is a feasible mean. We call a nondecreasing block full when it has those two endpoints.

\newpage
# 8. Why full blocks suffice eventually

Take an optimal ring and a block obtained by the cut of Section 3. It begins at an angle at most $m$ and ends at an angle at least $m$, because the nonincreasing steps connect complementary angles. Reflect the block if necessary to assume $u_0=0$ by Section 5. Put $b=u_j\ge m$ and $S=\sin^2 b$. The correction to the sum of raw edge costs in this block is bounded by
$$
     H+P(0)-P(b)=\frac{H-\operatorname{arsinh}(k(2S-1))}{2}
                         \le H(1-S).                         \tag{12}
$$
This follows by concavity of $\operatorname{arsinh}$ on the positive half-line.

First $j=O(w)$. By (10) and Jensen's inequality the internal average is at most
$$
               A+\log(1/j+1/k)+O(k^{-2}).
$$
This upper estimate exceeds $H$ for large $k$ even when $j$ is arbitrarily large. By (12) it thus also bounds the full mean. Using (11) and $A=w+1+\log w$ gives $1/j+1/k\ge c/w$ with an absolute $c>0$, as required.

Let $\Phi(x)=x-1-\log x\ge0$. Apply (10) to each step with $s_i=\sin^2u_i-\sin^2u_{i-1}$. Since
$$
  A+\log(s_i+1/k)=w+w(s_i+1/k)-\Phi(w(s_i+1/k)),
$$
summing, using (12) and subtracting $(j+1)K$ gives
$$
      (w-H)(1-S)+\sum_{i=1}^j\Phi(w(s_i+1/k))
                         \le O(1/w).                          \tag{13}
$$
Here $k$ grows exponentially in $w$ up to powers of $w$. Since $H\sim w/2$, (13) implies $S\to1$ and $ws_i\to1$ uniformly. In particular $\sin^2 u_{j-1}\to1$, so $u_{j-1}>m$. Applying the endpoint comparison to the reflected block forces $b=h$. Every block of any optimizer is therefore full for all sufficiently large $k$.

\newpage

# 9. Integer selection and crossings

The functional (2) is strictly concave on its simplex. Indeed $f$ is strictly concave on $[0,\pi]$ and the step differences already determine all coordinates given $u_0=0$. Hence the maximizing angles in (2) are unique. By (10),
$$
           U(j)\le V_j\le U(j)+O(j/k)\quad(j=O(w)).
$$
The upper bound follows from Jensen as in Section 8 and vanishing of the correction in (12). By monotonicity on each side of $w$ and the expansion for bounded $z$,
$$
        U(w+z)=w-z^2/(2w^2)+O(w^{-3}),
$$
only $\lfloor w\rfloor,\lceil w\rceil$ can win. Any other integer has distance at least one, whereas a nearest integer has distance at most $1/2$. The resulting gap of order $w^{-2}$ dominates the error.

Every optimal ring is assembled from winning full blocks followed by their zero edges. There are no other zero edges, since the angles within the blocks strictly increase. Thus its period is at least the shortest distance between consecutive zero edges, and repeating a shortest winning block attains this lower bound.

## One crossing per strip

Use the parameter $A$ and an integer $q\to\infty$ with $q\le w\le q+1$. For $j=q,q+1$, one has $V_j\ge w-O(w^{-2})$ uniformly. The argument of (13) also applies to their respective maximizers in (2), since it uses only that lower bound and the full endpoints. In particular $s_i\ge1/(2w)$ eventually, and each of the two sines in a step is at least $s_i$.

Differentiate (2) at its unique maximizing vector, holding that vector fixed. This gives the derivative of the maximum by comparing the two maximizers at nearby parameters in both directions. Their continuity follows from uniqueness and compactness. Since $\partial_A f=\tfrac12\tanh f$, each step has derivative $1+O(w^2/k^2)$. Consequently
$$
        \frac{d}{dA}(V_{q+1}-V_q)
          =\frac{1}{(q+1)(q+2)}+O(w^2/k^2)>0.
$$
At the two ends of the strip the respective integer $w$ wins strictly. Hence exactly one crossing occurs, proving Theorem 3.

\newpage
# 10. Explicit start of the large-period rule

To locate the transitions we need an explicit starting point for Sections 8–9. We give details to avoid reliance on asymptotic error terms in that step.

**Lemma.** Their selection and crossing rules hold throughout $w\ge15$.

Here and through the interval comparisons, terminating decimal bounds are exact rationals. We use
$$
   \log(2x)\le\operatorname{arsinh}x\le\log(2x)+1/(4x^2),
                  \qquad x>0.
$$
The upper estimate follows from $\sqrt{1+z}\le1+z/2$ and $\log(1+z)\le z$. Uniformly for $w\ge15$,
$$
  \frac{1+9w^2}{4k^2}\le10w e^{-w-1}<0.004/w^2,
       \qquad H<2w/3 .
$$
The first strict inequality follows at 15 and $w^3 e^{-w}$ decreases. The second follows by $2H\le w+1+\log w+1/(2k^2)$.

For $|x-w|\le1$, the formula for $U'$ gives
$$
 |U'(x)|\le\frac{(1+1/(w-1))|x-w|}{w^2}.
$$
A nearest integer gives $K\ge w-0.15/w^2$. Either neighboring integer gives at least $w-0.54/w^2$. For any $j\ge3w$ the Jensen upper bound for an actual maximizing block, including the closing correction (12), would be
$$
    H+\operatorname{arsinh}(k/(3w))\le w+1-\log3+0.004/w^2 ,
$$
which is insufficient. In particular every winning block has $j<3w$.

**Tangent estimate.** For $0\le s\le1$ put
$$
    E(s)=w+ws+w^2/k^2-H-\operatorname{arsinh}(ks).
$$
We have $E(s)\ge0$. Use the tangent of $\operatorname{arsinh}(ks)$ at $1/w$. Its slope is between $w-w^3/(2k^2)$ and $w$. The extra cost on the left due to the slope discrepancy is at most $w^2/(2k^2)$, and the value estimate costs $(1+w^2)/(4k^2)$.

\newpage

## Forcing both endpoints

For any winning block, summing the tangent estimate as in (13) gives
$$
     (w-H)(1-S)+\sum_i E(s_i)
      \le 0.15(j+1)/w^2+j w^2/k^2 < 0.5/w .
$$
It follows that $1-S<1.5/w^2$. If the block were not full, writing $b=u_j$ we would have
$$
                        b+u_{j-1}<h.                         \tag{14}
$$
Indeed if the sum is at least $h$ apply the endpoint lemma to the reflected first pair. Unless $b=h$, the only possibility is a complementary pair since the angles strictly increase. A complementary pair at the end contributes $D=H$ and could be removed to improve the mean. The case $j=1$ follows directly from $u_0=0$.

Thus in a nonfull block $s_j>1-3/w^2$, giving
$$
                 E(s_j)\ge2w-3/w-2H>0.5/w ,
$$
a contradiction. For full blocks the upper and lower estimates become
$$
                     U(j)\le V_j\le U(j)+0.004/w^2
                    \quad (j<3w).
$$
Any integer outside the two neighbors has $U(j)\le w-1/[2(w+2)^2]$ by integrating $|U'|$ over the first unit away from $w$. Thus those integers cannot win.

## Checking the crossing derivative

For either $j=q,q+1$ on $q\le w\le q+1$ the same tangent estimate for the maximizer in (2) gives
$$
      \sum_i E(s_i)\le0.54(j+1)/w^2+jw^2/k^2<0.7/w .
$$
Zero increments are allowed in the upper estimates by continuity. On $s\le 1/(2w)$ one has $E(s)\ge E(1/(2w))\ge\log2-1/2-0.004/w^2>0.19$, using the derivative and the same value bound. Hence all $s_i>1/(2w)$. The per-step derivative in Section 9 is between $1-2w^2/k^2$ and one by $x/\sqrt{1+x^2}\ge1-1/(2x^2)$ for $x>0$. The difference of successive derivatives is positive since $2w^2/k^2<1/[(w+1)(w+2)]$.

\newpage

# 11. Periods between the analytic ranges

**Theorem 4.** For unrestricted ring size the least optimal period $p$ follows precisely the sequence
$$
                        1,\quad 4,\quad 3,\quad 4,\quad 5,\quad 6,\ldots
$$
as $\mu$ increases from zero to one. These are consecutive open intervals. The smaller of the two neighboring periods occurs at a transition.

We prove this by covering the remaining compact parameter interval in $s=\log k$ with rigorous inequalities. The data and checker are part of this proof. Theorem 2 reaches $s=0$. Section 10 applies at $s=8.7$, where $15<w<15.25$.

## Candidate functions

Above $s=0$, $K>H$. Normalize each increasing block of an optimal cycle as in Section 8 with $u_0=0$ and $b=u_j\ge m$. A full block gives (2). A nonfull block must satisfy (14), by its proof which uses only $K>H$. Thus the list of candidates is

- $j=1$, with $m\le b\le h$ and maximum $V_1^{\rm end}=Y(\max(a,m))$, using Section 5,
- full blocks $j\ge2$ with values $V_j$,
- nonfull blocks $j\ge2$ bounded by maximizing
$$
 \frac{\sum_{i=1}^j C(u_{i-1},u_i)+H/2-P(b)}{j+1},
 \qquad 0=u_0\le\cdots\le u_{j-1}\le h-b,\quad m\le b\le h .
                                                               \tag{15}
$$

All lower trials from full blocks or the one-step construction are feasible by Section 3. The full $j=1$ case has value $H$.

For $1\le k<\sqrt2$ it suffices to take $j\le2$. If $j\ge3$, normalize $u_0=0$ with $u_1\le m$ as in Section 5. The derivative argument of Section 6 for $v\le m$ still gives $u_2>m$. Therefore $u_{j-1}>m$, forcing $b=h$ by the endpoint lemma.

\newpage

This full block must be symmetric by strict concavity and reflection. Then $u_2>m$ forces $j=3$, with internal angles $c,h-c$, $c<m$. Its value is $Y(c)<Y(a)$ since $a>m$, a contradiction.

## Pointwise upper bounds

The first two inequalities in (10) have no asymptotic restriction. By concavity,
$$
      V_j\le R_j=\frac{j}{j+1}(H+\operatorname{arsinh}(k/j)).
$$
For (15) use either $R_j+H/(2(j+1))$ or
$$
        H+\frac{(j-1)\operatorname{arsinh}(k/(2(j-1)))+H/2}{j+1}.
$$
In the latter, the first $j-1$ increments of $\sin^2 u$ sum to at most $1/2$ and the last step costs at most $2H$. For all $j>J$ in both families, usable upper bounds are
$$
      H+\operatorname{arsinh}(k/(J+1)),\qquad
      H+\frac{k-H/2}{J+2}.
$$
The second uses $\operatorname{arsinh}(x)\le x$ and the first uses the internal average bound and $H/2$ for the correction.

## Supporting planes

For sharper bounds normalize angles as $x_i=u_i/h$. Let $G$ be the sum of the $j$ raw costs $C$ at $x_0=0$. It is concave in the ordered coordinates. The checker constructs its tangent upper bound $c+\sum_{i=1}^j g_i x_i$ at a supplied rational vector. Let $M$ be the largest suffix sum of $g_1,\ldots,g_{j-1}$, allowing the empty sum. At a fixed last coordinate $x$ the internal coordinates lie in
$$
                  0\le x_1\le\cdots\le x_{j-1}\le z.
$$
Here $z=1$ in the full case and $z=1-x$ in (15). Maximizing the tangent gives $c+g_j x+Mz$ since the internal vector is a nonnegative combination of suffix indicators with coefficients summing to at most $z$.

\newpage
For (15) the remaining correction $H/2-P(hx)$ is convex on $1/2\le x\le1$. Thus on any rational subinterval of that range it suffices to check the plane plus correction at the two endpoints. The plane may change between subintervals.

# 12. Interval verification

Use **panels.py**, its supporting functions from **verify.py** and **panels.json**. The integer denominators are $10^6$ for $s$, $10^{12}$ for normalized tangent coordinates and $2^{18}$ for partitions of $x$ in (15). The data cover $0\le s\le8.7$ by 244 consecutive closed intervals.

## Between two tested parameter values

In an interval $[l,r]$ select a fixed feasible trial from one branch. The checker bounds every excluded competitor at both ends by strictly less than
$$
            \text{trial at that end}-(r-l)^2/4 .
$$
This may use different upper estimates and planes at the two ends. It proves strict inferiority on the entire interval. Indeed for any *fixed* vector of angles and $k=e^s$,
$$
     \partial_s f=\tanh f,\qquad
     |\partial_s^2 f|=|\tanh f|\operatorname{sech}^2 f\le1/2 .
$$
Each mean in the comparison has absolute second derivative at most one by counting its terms. For (15) there are $2j$ terms plus a pair at half weight. This bound includes the one-step trial. Linear interpolation of a difference therefore costs at most $(r-l)^2/4$. Apply this to each fixed competitor before maximizing.

The check uses the reduction to $j\le2$ on intervals ending at or below $s=0.29$ and the tail bounds with $J=64$ elsewhere. It excludes (15) everywhere. On ordinary intervals only one of the remaining branches is kept. On 14 disjoint transition intervals two adjacent branches are kept. We index the one-step branch by 1 and the full ones by $j\ge2$.

\newpage

## Uniqueness of each crossing

On each transition interval the checker proves strict opposite endpoint orders by feasible evaluations and supporting planes. Full $V_j$ are convex in $s$ because all $f$ terms are nonnegative and convex in $s$ for fixed angles. With $d=0.005$ the program checks
$$
       \frac{V_{j+1}(l)-V_{j+1}(l-d)}{d}
                >\frac{V_j(r+d)-V_j(r)}{d}
$$
when $j\ge2$. This strictly separates the slopes throughout. For the first transition the earlier branch is $Y(a)$, whose derivative in $s$ is
$$
      \frac{(2+5k^2)/\sqrt{4+k^2}+k}{4\sqrt{1+k^2}} .
$$
This follows by substituting the optimizing $a$ in the partial derivative. An interval bound on this expression replaces the right secant.

Below are enclosing intervals for the crossings in $s$, rounded outwards. The full list with rational endpoints and slope lower bounds is in **transitions.txt**.

| Periods | Range | Periods | Range |
|---:|:---|---:|:---|
| $4\to3$ | $(0.147,0.152)$ | $9\to10$ | $(5.110,5.115)$ |
| $3\to4$ | $(1.083,1.088)$ | $10\to11$ | $(5.669,5.674)$ |
| $4\to5$ | $(1.971,1.976)$ | $11\to12$ | $(6.221,6.226)$ |
| $5\to6$ | $(2.698,2.703)$ | $12\to13$ | $(6.768,6.773)$ |
| $6\to7$ | $(3.348,3.353)$ | $13\to14$ | $(7.310,7.315)$ |
| $7\to8$ | $(3.957,3.962)$ | $14\to15$ | $(7.849,7.854)$ |
| $8\to9$ | $(4.541,4.546)$ | $15\to16$ | $(8.386,8.391)$ |

\newpage
## Concluding the period count

For each ordinary interval the matching branch value is attainable and every optimal block has that value. Indeed all the exclusions are strict compared with an attainable trial, and the only surviving branch supplies both a lower and an upper bound for $K$. At a transition use the larger of the two remaining branches, both attainable.

When only full blocks survive, every optimal ring is a concatenation of their maximizing patterns, each followed by one zero edge. The uniqueness assertion of Section 9 still holds. The winning full blocks are strictly increasing internally, since repeating any maximizing full block yields an optimizer of (7). If the one-step branch survives, then $a>m$ in its entire winning range. Its two possible increasing pairs are $(0,a)$ and $(h-a,h)$. The first must be followed by the second, and the second must have been preceded by the first. This is forced by the complementary joins, even in the presence of full blocks. Pair them as one four-edge cell including its final zero. Again there is exactly one zero per cell.

Thus the distances between consecutive zero bonds in an optimal ring equal winning cell lengths, and any winning cell is repeatable. This proves the least-period rule including all ties in the checked range. At $s=8.7$ the sole winner is the full block $j=15$. Hence on the strip $15\le w\le16$ the unique large-period transition of Section 10 is still ahead. Together with Theorems 2 and 3 this proves Theorem 4.

## What this implies at fixed size

For fixed $n$, write $K_n$ for the best mean at that size. It is a maximum by the continuous angle formulation (5). For $\mu>1/\sqrt3$, the preceding proof shows that
$$
       K_n=K
$$
if and only if $n$ is a nonnegative integer combination of the winning cell lengths. Sufficiency holds since each cell goes from zero back to zero in angle coordinates. Necessity follows by decomposing an optimal ring, including when it uses two winning lengths. For such $n$ every optimizer has a zero bond.

\newpage

# 13. Two fixed-size results

**Theorem 5.** For each fixed $\mu>1/\sqrt3$ and all sufficiently large $n$, every optimizer for $K_n$ has a zero bond. Also for each fixed $n\ge3$ and $\mu$ sufficiently close to one, every optimizer has exactly one zero bond. In the latter regime,
$$
                   K_n=\frac{n-1}{n}
                   \left(\log(4k^2)-\log(n-1)\right)+o(1).
$$

## Fixed rate, growing size

Fix the parameter with $K>H$. One can repeat an optimal cell and fill the remainder with zero angles between two zero angles. This gives $n(K-K_n)=O(1)$.

Take any sequence of fixed-size maximizers with $n\to\infty$ and partition their angle cycles at nonincreasing steps as in Section 3. Each block of length $j+1$ ending with a step $(b,d)$ contributes a deficit
$$
         [(j+1)K-B_j]+[H-D(b,d)]\ge0 .
$$
The sum stays bounded. By (8) the deficit grows at least as $(j+1)(K-H)-kh-H$, hence all block sizes stay bounded and the number of blocks diverges. There are three consecutive blocks whose combined deficit tends to zero, by averaging these sums of three. Pass to a subsequence with fixed sizes and converging angles for these blocks and their outgoing steps.

In the limit each block maximizes (7) and each join is complementary. The middle block starts at zero or ends at $h$ by Section 5. Thus some join between these three blocks is $(h,0)$. Write the four consecutive limit angles there as
$$
                         c,\quad h,\quad 0,\quad d .
$$
Both neighboring increasing blocks have at least one step. The adjoining angles satisfy $0<c,d<h$. Indeed $c=0$ or $d=h$ would give a terminal or initial complementary step of corrected cost only $H$, removable from a maximizing block. The other endpoints are excluded by strict increase.

\newpage

## An exact zero from a limiting zero

For a maximizing block beginning $0,d$ with $0<d<h$,
$$
                         f''(d)+\mu<0.                        \tag{16}
$$
In fact its first angle maximizes $D(u,d)$ at $u=0$. The polynomial in Section 4 must be strictly positive at the upper endpoint $X=1$. Otherwise the derivative in $T$ would be strictly negative throughout the interior and the upper endpoint could not maximize. Since $dX/dT$ is finite and positive, the derivative in $X$ there is positive. With $X=\cos(2u)$, the second derivative in $u$ is strictly negative. It is $2f''(d)+2\mu$, using $f''(h)=-\mu$. The preceding block similarly gives $f''(h-c)<-\mu$.

Now vary the two middle angles in
$$
            C(c,h-x)+C(h-x,y)+C(y,d).
$$
At $(x,y)=(0,0)$ the gradient vanishes identically for all neighboring $c,d$. The quadratic part is
$$
                  f''(h-c)x^2+2\mu xy+f''(d)y^2 .
$$
It is strictly negative definite at the limiting neighbors by (16), hence the maximizing pair in a fixed small neighborhood is exactly $(0,0)$ for every sufficiently close pair of neighbors. The original fixed-size maximizers must therefore already have the join $(h,0)$, giving a zero bond. This proves the first assertion by contradiction.

\newpage
## The finite-size deficit stabilizes exactly

Fix a winning length $p$. Put $a_n=n(K-K_n)$. For large $n$ the preceding argument supplies the exact join $(h,0)$ in an optimal angle cycle.

We may insert an optimal cell at a join $(h,0)$. Thus $a_{n+p}\le a_n$ eventually. In fact equality holds eventually. Suppose otherwise along a sequence with $a_n<a_{n-p}$. Repeat the compactness argument with $3(p+1)$ consecutive blocks instead of three. Each disjoint triple provides a limiting join $(h,0)$ internally and the local argument makes all these joins exact in the original maximizers for large indices. Among their $p+1$ positions two have the same residue modulo $p$. After another subsequence their positive distance $d$ is fixed and bounded.

The limiting segment from immediately after the first join through the second join has total cost $dK$. Indeed it is a succession of maximizing blocks with complementary exits, and both endpoint angles are zero. It is an admissible cell of length $d$, with repetitions allowed. The corresponding segment in a finite maximizer also has both angles zero, so its cost is at most $dK$ by repetition and at least $dK$ by replacement with that limit cell. Removing it gives $a_{n-d}\le a_n$. Since $d$ is a positive multiple of $p$, this contradicts $a_n<a_{n-p}$.

Thus for every fixed $\mu>1/\sqrt3$ the deficit becomes exactly periodic in $n$. This does not supply an effective threshold in $n$.

\newpage
## Fixed size, small required gap

Now fix $n\ge3$ and let $k\to\infty$. The full block of $n-1$ equally spaced increments in $\sin^2 u$ gives
$$
             nK_n\ge(n-1)(A-\log(n-1))
                       =2(n-1)H-O_n(1).
$$
Any angle cycle has at least one nonincreasing step. Each such step has raw cost at most $H$, and each increasing step at most $2H$. Thus an optimal cycle eventually has at most two nonincreasing steps.

If there were two along a sequence, both would have cost $H-O_n(1)$ and every increasing step cost $2H-O_n(1)$. Each nonincreasing angular difference would tend to zero since $f(u-v)$ stays bounded. But an increasing step must have $f(v-u)\ge H-O_n(1)$, keeping its difference bounded away from zero. This contradicts cyclicity. There is therefore just one nonincreasing step. Rotate the list into the order
$$
                 b=u_0<u_1<\cdots<u_{n-1}=a .
$$

The span $a-b$ stays bounded away from zero. Otherwise $f(a-b)\le H$ and
$$
        nK_n\le nH+(n-2)f(a-b)
$$
by bounding each increasing difference by $a-b$ and retaining the negative closing term. This forces $f(a-b)\ge H-O_n(1)$, a contradiction. Hence the closing cost is bounded and each increasing cost is $2H-O_n(1)$. In particular every $s_i=\sin^2 u_i-\sin^2 u_{i-1}$ is bounded away from zero, by (10).

Set $S=\sin^2 a-\sin^2 b$. The closing cost satisfies
$$
 C(a,b)\le \log\frac{\sin(a+b)}{\sin(a-b)}\le-\log S ,
$$
since $x\mapsto\operatorname{arsinh}(kx)-\log x$ decreases for $x>0$ and $\sin(a+b)\sin(a-b)=S$.

\newpage

Accordingly, (10) and the arithmetic-geometric mean inequality give
$$
 \begin{aligned}
    nK_n&\le(n-1)A+\sum_i\log s_i-\log S+o(1)\\
        &\le(n-1)(A-\log(n-1))+(n-2)\log S+o(1).
 \end{aligned}
$$
Comparison with the full block yields the stated asymptotic and forces $S\to1$. Equality in the limiting arithmetic-geometric mean inequality gives $s_i\to1/(n-1)$ for all steps, by compactness.

## Exact endpoints

It remains to exclude tiny positive closing bonds. Keep $u_1,\ldots,u_{n-2}$ fixed and change $b,a$ to $0,h$. The gain on the first and last internal steps is
$$
           (n-1+o(1))(b^2+(h-a)^2).
$$
Indeed on neighborhoods of the limiting internal pairs of angles, both sine arguments for each of these two steps stay positive with a uniform lower bound. On those neighborhoods
$$
        C(u,v)-A\ \longrightarrow\ \log(\sin^2 v-\sin^2 u)
$$
with two derivatives, by the explicit formula for $\operatorname{arsinh}$. The first derivatives at the outer endpoints are exactly zero for each finite $k$, and the second derivatives there tend to $-2(n-1)$. Taylor's formula yields the gain even for differences tending arbitrarily fast to zero.

The closing cost lost is at most
$$
             -\log S=(1+o(1))(b^2+(h-a)^2).
$$
Since $n-1>1$, optimality requires $b=0$ and $a=h$ exactly, for all sufficiently large $k$. Every increasing edge has positive cost, completing Theorem 5.

## Scope

Neither of these limits controls all finite rings and rates simultaneously. In particular the reflected construction of Section 3 can change the ring size. It therefore cannot be used directly for a prescribed length that is incompatible with the winning cells.

\newpage
# 14. The scale of the odd-size threshold

Write $k_0=1/\sqrt2$ and $\delta=k-k_0>0$. At even $n\ge4$ we have $K_n>H$ for every such $k$. Take the four-edge cell of (1) starting and ending at angle zero and fill the remaining length with copies of $0,h,0$ of mean $H$.

**Theorem 6.** There are absolute $0<c<C$ such that for every odd $n\ge3$,
$$
 \delta\le c n^{-2/3}\ \Longrightarrow\ K_n=H,\qquad
 \delta\ge C n^{-2/3}\ \Longrightarrow\ K_n>H .
$$
This gives the order of the first departure from uniform optimality without assuming there is just one transition.

## Gain on an increasing step

For small positive $\delta$, the maximum excess of $D$ over $H$ is $2(Y(a)-H)$ by Sections 4 and 5. It is bounded above and below by positive constants times $\delta^3$. To see this, let $r=\cos a$, so
$$
                 r^2=(2k^2-1)/(3k^2).
$$
For $a\le v\le h$ set $z=\cos v$. Rationalizing the difference in $Y'$ from Section 5 gives
$$
            -Y'(v)\asymp z^3(r^2-z^2).
$$
Indeed after factoring out $kz$ the comparison is between $(1+k^2\sin^2 v)^{-1/2}$ and $\sin v/(1+k^2\cos^2(2v))^{1/2}$. Their sum and both denominators stay bounded above and away from zero. The difference of the squared terms has numerator $3k^2 z^2(z^2-r^2)$. Integrating with $|dv|=dz/\sqrt{1-z^2}$ in increasing $z$ gives the order $r^6\asymp\delta^3$.

\newpage

## Cost of closing an odd cycle

Set $d=v-u$, $t=u+v-h$. Then
$$
       D(u,v)= f(h+t)+f(d)-\tfrac12(f(d+t)+f(d-t)).
$$
It is even in $t$, equals $H$ at zero, and has second derivative $-\mu-f''(d)$ there. At $k=k_0$ this is strictly negative for $|d|\le3h/4$. Indeed $x/(1+k_0^2x^2)^{3/2}$ is strictly increasing on $[0,1]$, and $f''(h)=-\mu$. Away from $t=0$, $D<H$ at $k_0$ by (6) and Sections 4 and 5, since $Y(v)<H$ for $v<h$. Compactness and Taylor's formula therefore give
$$
            D\le H-c_1 t^2\qquad (|d|\le 3h/4)
$$
for some $c_1>0$ uniformly for all sufficiently small $\delta$.

Let $F(u)$ be $4(u-m)/h$ clipped to $[-1,1]$. Then $|F(u)+F(v)|\le4|t|/h$, and this sum vanishes if $|d|>3h/4$. Thus for all edges
$$
   D-H\le C_2\delta^3-c_2(F(u)+F(v))^2
$$
with positive constants. Any cycle improving on $H$ has a step with $D>H$, hence with $|d|>3h/4$. Start it at such a step, so $|F(u_0)|=1$. For odd $n$, the sequence $(-1)^iF(u_i)$ ends at the negative of its initial value. Cauchy–Schwarz implies
$$
        \sum_{i=0}^{n-1}(F(u_i)+F(u_{i+1}))^2\ge 4/n .
$$
An improvement requires $n C_2\delta^3>4c_2/n$. This proves the first assertion.

\newpage

## A matching construction

For large odd $n$ take $\lfloor n/8\rfloor$ copies of the four-edge cell of (1) from zero back to zero. In the remaining odd number $q$ of edges use
$$
           u_i=m-(-1)^i m(1-2i/q),\qquad 0\le i\le q.
$$
These angles lie in $[0,h]$ and start and end at zero. Each step has $|t|=h/q$. Since the expression for $D$ is even in $t$, its loss relative to $H$ is at most $C_3/q^2$ per step by a uniform second derivative bound for $k$ near $k_0$. The total gain is therefore at least
$$
           c_4 n\delta^3-C_4/n .
$$
This is positive for $\delta\ge C n^{-2/3}$ with sufficiently large $C$ as long as $\delta$ stays in that neighborhood.

To handle larger $\delta$, use $\lfloor(n-1)/4\rfloor$ four-edge cells and then fill with two-edge cells and one self-loop at zero. This gives positive excess for all sufficiently large odd $n$, uniformly away from $k_0$, because
$$
              \inf_{k\ge k_0+\epsilon} (Y(a)-H)/H>0
                          \qquad(\epsilon>0).
$$
Indeed the ratio is continuous and positive and tends to $1/2$ as $k\to\infty$, since $a\to\arcsin(1/\sqrt3)<m$. Finally Theorem 5 gives strict improvement at large $k$ for each of the finitely many remaining sizes. Increasing $C$ finishes the proof.

\newpage

## Leading constant and limiting excess

We sharpen Theorem 6. Let $\mu_0=1/\sqrt3$, let $f_0$ denote $f$ at $k=k_0$, and set
$$
 \begin{aligned}
   g&=\tfrac{16}{81}\sqrt{2/3},\\
   b_\pm(x)&=\tfrac12(\mu_0\pm f_0''(h-2x)),\\
   B(x)&=\frac{2b_+(x)b_-(x)}{b_+(x)+b_-(x)},\qquad
   I=\int_0^h \sqrt{B(x)}\,dx .
 \end{aligned}
$$
The harmonic mean $B$ is positive in the interior, and continuous up to both endpoints. As $\delta\downarrow0$,
$$
                        Y(a)-H\sim g\delta^3.
$$
Indeed the ratio of $-Y'(v)$ to $z^3(r^2-z^2)$ in the rationalization above tends uniformly to $3\mu_0^3/2$ in the open integration interval, and $r^2/\delta\to4\sqrt2/3$. Use $\int_0^r z^3(r^2-z^2)\,dz=r^6/12$.

**Theorem 7.** Along odd sizes tending to infinity with $\delta>0$ and $n^{2/3}\delta\to s<\infty$,
$$
   n^2(K_n-H)\ \longrightarrow\
   \max\left(0,\ \sup_{0<y\le1}
               \left[(1-y)g s^3-I^2/y\right]\right).
$$
If $s<s_*=(4I^2/g)^{1/3}$, then $K_n=H$ eventually. If $s>s_*$, the limit is positive. In particular the infimum of $\delta>0$ giving strict improvement at odd size $n$ is asymptotic to $s_*n^{-2/3}$. We assert no decision at the exact leading-order threshold.

\newpage

## An upper bound for improving cycles

Suppose maximizers with strict improvement exist along a subsequence. Each positive excess $D-H$ is at most $2(Y(a)-H)=O(n^{-2})$ and occurs only on an increasing edge. Hence the total loss on edges below $H$ is $O(1/n)$. By compactness and strictness away from complementary angles at $k_0$, $\max_i |u_i+u_{i+1}-h|\to0$. Moreover every positive edge has $u_i\to0$ and $u_{i+1}\to h$ uniformly. Indeed the quadratic argument for $|d|\le3h/4$ works on every $|d|\le h-\epsilon$. Thus positive edges cannot be consecutive.

Start at a positive edge. Write $x_i=u_i$ for even $i$ and $x_i=h-u_i$ for odd $i$, including $x_n=h-u_0$. This path goes from near zero to near $h$ with increments $l_i=x_{i+1}-x_i=o(1)$ uniformly. On any compact subinterval of $(0,h)$, Taylor expansion gives
$$
       H-D(u_i,u_{i+1})=(b_{\pm}(x_i)+o(1))l_i^2
$$
with $+$ for even $i$, $-$ for odd $i$. Indeed $t=\mp l_i$ and $d=\pm(h-2x_i-l_i)$ with the same parity convention. The expansion with additive $o(1)$ in the coefficient holds even at the endpoints.

Fix $0<\epsilon<h/2$. Stop at the first $x_i\ge h-\epsilon$ and begin at the last $x_i\le\epsilon$ before this stop. The selected segment stays in $[\epsilon-o(1),h-\epsilon+o(1)]$, with endpoints tending to $\epsilon,h-\epsilon$. All its losses are nonnegative for large $n$. Write $q$ for its number of edges. On the complementary segment there are at most $(n-q+1)/2$ positive edges.

\newpage

## Pairing the two parities

For each consecutive pair within the selected segment, starting at $x$, the two losses sum to at least
$$
 (1-o(1))\frac{B(x)}{2}(l_i+l_{i+1})^2
 \ \ge\ \frac{1-o(1)}2
      \left(\int_{x_i}^{x_{i+2}}\sqrt{B(t)}\,dt\right)^2 .
$$
The first inequality minimizes the two weighted squares with fixed sum of increments. The second uses uniform continuity and a positive minimum on the compact interval. The errors tend to zero uniformly for fixed $\epsilon$. Take disjoint pairs and omit a possible last edge. The integrals telescope even for paths that go backwards. By Cauchy–Schwarz the total loss on the segment is at least
$$
               \frac{I_\epsilon^2-o(1)}{q},
      \qquad I_\epsilon=\int_\epsilon^{h-\epsilon}\sqrt{B(t)}\,dt .
$$
In particular $q/n$ stays bounded below for fixed $\epsilon$. Combining this with the positive-edge count yields
$$
 \limsup n^2(K_n-H)\le
    \sup_{0<y\le1}\left[(1-y)g s^3-I_\epsilon^2/y\right]
$$
on the improving subsequence. Send $\epsilon$ to zero. The supremum converges since sufficiently small $y$ can be excluded uniformly. The bound with $I$ is strictly negative if $g s^3<4I^2$, by $y(1-y)\le1/4$. This rules out even an arbitrarily small strict improvement in that case.

\newpage

## Realizing the limiting cost

Fix $0<y\le1$. Use $\lfloor(1-y)n/4\rfloor$ four-edge cells as above, leaving $q$ odd with $q/n\to y$. On the remaining edges take a path in the alternating coordinates $x_i$ from zero to $h$, starting at an even index. This closes the original cycle at zero.

For $\eta>0$ replace each $b_\pm$ by $b_\pm+\eta$, with harmonic mean $B_\eta$ and integral $I_\eta$ over $[0,h]$ of its square root. Use $N=(q-1)/2$ pairs to traverse the whole interval, followed by one step with zero increment. Select the pair endpoints so every pair spans integral $I_\eta/N$ of $\sqrt{B_\eta}$. Within each pair starting at $x$, split its distance into two nonnegative increments in the ratio
$$
                    (b_-(x)+\eta):(b_+(x)+\eta).
$$
For fixed $\eta$, all increments are $O_\eta(1/q)$. This split minimizes the two augmented squares. The Taylor expansion and continuity show that for large $n$ the actual loss is bounded above by the augmented squares evaluated at the pair start, since the errors in both coefficients become smaller than $\eta$. Thus each pair costs at most $(1+o(1)) I_\eta^2/(2N^2)$. The last step costs zero.

Multiply the total excess by $n$. The four-edge cells give $(1-y)g s^3+o(1)$ and the remaining loss after scaling is at most $I_\eta^2/y+o(1)$. Let $\eta\downarrow0$ and use continuity of the harmonic mean here, since $b_++b_-=\mu_0$. The uniform ring gives the additional option zero. This proves the limit and the strict assertions, using $y=1/2$ above threshold. For the infimum statement, any sequence beating the lower asymptotic bound by a fixed fraction would have a subsequence with a scaled parameter converging below $s_*$.

\newpage

## An enclosure of the leading constant

For orientation the limiting critical coefficient satisfies
$$
            1.49169319050144<s_*<1.49169319050145.
$$
Here is a separate way to check this with one power series and rational arithmetic. With $t=|\cos(2x)|$ one obtains
$$
 I=\sqrt{\frac{\mu_0}2}\int_0^1\sqrt{1-t^2}\,R(t^2)\,dt,
 \qquad R(z)=(1+z/8)^{1/2}(1+z/2)^{-3/2}.
$$
Indeed the square of $f_0''(h-2x)/\mu_0$ is $27t^2/(2+t^2)^3$. Use
$$
                 (2+z)^3-27z=(1-z)^2(8+z).
$$
On $|z|=3/2$, the analytic branch at zero has modulus below nine. Thus the degree 128 Taylor polynomial has uniform error at most $27(2/3)^{129}$ on $[0,1]$ by Cauchy's coefficient estimate. The same error bound applies to the weighted integral before multiplying by the square root prefactor. Integrate the two binomial series after multiplying and truncating, using
$$
   \int_0^1\sqrt{1-t^2}\,t^{2j}\,dt=
     \frac{\pi}{4^{j+1}(j+1)}\binom{2j}{j},
$$
by integration by parts. The function **certify** in **odd.py** performs the rational sum and encloses the remaining operations by ball arithmetic.

The rest of that file uses numerical integration and finite cycles as independent diagnostics. For the finite cycles the reference value is the expression at $y=1/2$ before maximizing. Negative values there indicate a trial below the uniform benchmark. They do not give an upper bound on the optimum.

\newpage

# 15. A direct finite-ring test

Let $Z_n$ maximize the mean of $C$ over cycles of exactly $n$ angles with a join $(h,0)$. Then the question on the first page is equivalent to
$$
                         K_n=\max(H,Z_n)
                       \qquad(n\ge3,\ 0<\mu<1).              \tag{17}
$$
Indeed in a maximizing angle cycle $C(u,v)=0$ holds exactly if $u=h$ or $v=0$, by the definition of $C$. If $u=h$, changing $v$ to zero keeps this edge at zero and cannot decrease the following edge $C(v,w)$ since $f'(v+w)\le f'(w-v)$. If $v=0$ use reflection. Thus any optimal cycle having a zero bond can be represented by an optimal cycle with the specified join. The converse follows by (5), and $K_n\ge H$ always.

\includegraphics[width=\linewidth]{periods.png}

The figure uses numerical crossing locations from the independent root calculation within the certified transition intervals. A filled endpoint denotes the smaller period. The two examples on the right both fit exactly into a ring of 12 spins. Their normalized mean couplings are approximately $0.8840$ and $1.5283$, respectively.

In an exploratory check we optimized the unrestricted and constrained sides of (17) separately for $3\le n\le11$ at 15 values of $k$. The largest positive numerical difference between the left and right sides was below $10^{-9}$. These local searches give no rigorous global upper bounds. A counterexample needs a strict improvement over both the uniform mean and **every** admissible arrangement with a zero bond at that size.

\newpage

# 16. Independent checks and references

The separate integer comparisons in **verify.py** use the same supporting-plane argument on nine fixed parameters. They use the weaker restriction $u_{j-1}\le h-b$ from (14), including equality, for nonfull blocks. The tail cut uses $(j+1)(K-H)\le k-H/2$ from (10) and (12). The maximizing period for each is certified by a full block lower trial strictly exceeding all competing sizes and all nonfull blocks. The trial need not maximize its own full block. Its upper error is certified below $10^{-6}$.

| $k$ | 1.2 | 2 | 4 | 10 | 20 | 50 | 70 | 100 | 200 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Period | 3 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |

For a second calculation **audit.py** reconstructs the trial bonds from the determinant in (4) and computes the two lowest eigenvalues of the full symmetrized heat-bath operator on $2^n$ configurations. In every case the first is numerically zero and the second agrees with $1-\mu$ to within $2\times10^{-10}$. A separate arbitrary-precision script **roots.py** solves the stationary equations of (2) and recomputes all 14 crossings. The calculations at 50 and 80 decimal digits agree to within $10^{-20}$ in $s$. The interval proof uses neither numerical eigensolvers nor stationarity solves.

## Related work

1. Ş. Nacu, [Glauber Dynamics on the Cycle is Monotone](https://arxiv.org/abs/math/0305056v1). We use the exact spectral reduction, including the normalization of time.
2. M. D. Grynberg and R. B. Stinchcombe, [Non-universal disordered Glauber dynamics](https://arxiv.org/abs/1303.1771v2). This studies disordered relaxation including binary and Gaussian coupling statistics.
3. X. Zhang and Z. Cui, [Physics Commons PC-91038](https://github.com/OpenRSI-Foundation/physics-commons/issues/9268). That problem fixes a binary histogram and varies only the order. Its observable is integrated magnetization time. The accompanying note also compares gaps within the prescribed histogram.

We found no result settling (17) for arbitrary nonnegative bond strengths at fixed size.

