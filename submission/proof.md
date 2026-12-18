# Folding a scalar Dirac mass defect: the cost is of inverse gap order

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)  
Physics Commons PC-90276

**The limit in PC-90276 is zero, disproving the proposed value $\pi/2$.** We construct scalar potentials with bounded amplitude and support area of order $1/\lambda$. The main idea is to design a local zero solution together with a long coordinate for cutting it off. Repeated folding lets the coordinate increase by the **area** of a rectangle while keeping its weighted Dirichlet energy at most of that same order.

## 1. Statement

As in [1], fix $2<p<\infty$, with Pauli matrices in the usual order. For real $V\in L^p(\mathbb R^2)$ let
$$
 H_V=-i\sigma_1\partial_x-i\sigma_2\partial_y+(1-V)\sigma_3
$$
on $H^1(\mathbb R^2;\mathbb C^2)$ and put
$$
 A_p(\lambda)=\inf_{\operatorname{dist}(0,\operatorname{spec} H_V)\le\lambda}
                 \int_{\mathbb R^2}|V|^p,\qquad C_p=p^p/(p-1)^{p-1}.
$$

**Theorem.** There is an absolute $C$ such that for all sufficiently small $\lambda>0$ there is a real $0\le V\le 3/2$ supported in a rectangle of area at most $C/\lambda$, with
$\operatorname{dist}(0,\operatorname{spec}H_V)\le\lambda$. In particular,
$$
 A_p(\lambda)\asymp_p\lambda^{-1},\qquad
 \lim_{\lambda\downarrow0}\frac{\lambda A_p(\lambda)}{C_p\log(1/\lambda)}=0.
$$
The matching order lower bound here is from [2]. We do not identify a leading coefficient on the $1/\lambda$ scale.

The lower bound is not required for the limit: it suffices that $A_p\ge0$. For the order assertion, [2, §1, (1)] gives $\liminf \lambda A_p(\lambda)>\pi C_{p/2}/4$ in the full class. By [3, Proposition 2.1 and Theorem 1.2] there is essential spectrum only outside the open free gap and no exact zero mode. Our compactly supported trial is not an exact zero mode. In contrast to the edge construction in [1], we prescribe the solution first, allowing the mass to vary throughout the rectangle.

## 2. An inverse construction and the geometric lemma

Write $z=x+iy$ and $2\partial_z=\partial_x-i\partial_y$. Let $d$ be a real $C^{1,1}$ function on a closed rectangle with $|\nabla d|>0$ everywhere. Set
$$
 w(t)=e^{-2\sqrt{1+t^2}},\qquad \Theta=\int_0^{d}w(t)\,dt,\qquad
 F=\Theta_x+i\Theta_y,\qquad f=|F|=w(d)|\nabla d|.
$$
Use the square-field observation of [3, §5.2] and [2, §3] in reverse. Choose $u$ with $u^2=F$. This is possible globally since the rectangle is simply connected and $F$ never vanishes. The continuous lift is Lipschitz by local smooth branches and compactness; **no uniform estimate on its Lipschitz constant** is needed. In the rectangle, almost everywhere,
$$
 2\partial_z F=\Delta\Theta,\qquad
 2\partial_z u=M\bar u,\qquad
 M=\frac{\Delta\Theta}{2f}
 =\frac{\Delta d}{2|\nabla d|}+\frac{w'(d)}{2w(d)}|\nabla d|. \tag{1}
$$
Indeed $2u(2\partial_z u)=2\partial_z F$. Here $u\bar u=f$, and the mixed derivatives in $2\partial_z F$ cancel. For this real mass, the spinor $\psi=(i\bar u,u)^t$ solves
$$
 \begin{pmatrix} M&-2i\partial_z\\-2i\partial_{\bar z}&-M\end{pmatrix}\psi=0,
 \qquad |\psi|^2=2f .
$$
For any real Lipschitz scalar $a$ vanishing at the boundary, $a\psi$ extends by zero to $H^1$ and
$$
 \frac{\|H_{1-M}(a\psi)\|_2^2}{\|a\psi\|_2^2}
 =\frac{\int f|\nabla a|^2}{\int f a^2}, \tag{2}
$$
when nonzero, with free mass outside. This follows from the product rule and $(\sigma\cdot\nabla a)^2=|\nabla a|^2 I$.

**Rectangle lemma.** There are constants $c>0$, $C<\infty$ such that, for $R$ sufficiently large, $R^4\le L\le 2R^4$, the rectangle
$$
 Q=[0,L]\times[-R,R],\qquad (s,r)\in Q,\qquad N=2RL
$$
admits $d\in C^{1,1}(Q)$ and a Lipschitz $S:Q\to[0,N]$ satisfying:

1. $d=r/\sqrt R$ in a neighborhood of the entire boundary, and on $|r|\ge R-1$. The trace of $S$ is $2Rs$ on the entire boundary.
2. Everywhere $0<|\nabla d|\le C$ and a.e. $|\Delta d|\le C|\nabla d|$.
3. With $f$ as above,
$$
 \int_Q f|\nabla S|^2\le CN,\qquad
 \int_Q f\sin^2(\pi S/N)\ge cN. \tag{3}
$$

**Consequence.** Take $L=R^4$ and $a=\sin(\pi S/N)\min(1,R-|r|)$. This has zero trace. On the two side layers of width one, $f\le C e^{-\sqrt R}$ by part 1. Thus the denominator of (2) is at least $cN/2$ for large $R$, and its numerator is at most
$$
 2(\pi/N)^2 CN+C N e^{-\sqrt R}\le C'/N.
$$
The residual norm divided by trial norm is at most $C''/N$. By (1) the mass is bounded by an absolute $M_*$ since $|w'/w|\le2$. Dilate the rectangle and the trial by the fixed factor $D=1+2M_*$, setting the new mass to $M(\cdot/D)/D$ inside and one outside. Both first derivatives and the interior mass acquire the factor $1/D$; no boundary distribution occurs. Hence $V$ has the stated amplitude and the relative residual is at most $C''/(DN)$. Choose $N=2R^5$ a sufficiently large fixed multiple of $1/\lambda$, possible for every small $\lambda$ without rounding. The spectral theorem gives the desired spectral point and the support area is at most $D^2 N$. This proves the theorem subject to the lemma.

## 3. A single folding step

We prove the lemma recursively. The large absolute threshold $R_0$ below will be fixed once, not changed with recursion depth. At $R\ge R_0$ put
$$
 W=R^{1/4},\quad B=R-10\sqrt R,\quad
 P=W+60\sqrt W+\log R,\qquad
 n=\left\lfloor\frac{L-4R}{2P}\right\rfloor .
$$
For $1\le j\le n$, set
$$
 s_j=2R+(2j-1)P,\quad \sigma_j=(-1)^{j-1},\quad
 Q_j=\{|s-s_j|\le W,\ |r|\le B\}.
$$
The $Q_j$ are the children. Give them coordinates
$$
 s'=B+\sigma_j r,\qquad r'=-\sigma_j(s-s_j).
$$
Each is a rotated rectangle with half-width $W$ and length $2B\in[W^4,2W^4]$. They occupy a fraction
$$
 \alpha=\frac{n\cdot4BW}{2RL},\qquad
 1-C R^{-1/8}\le\alpha\le1, \tag{4}
$$
by $P-W=O(\sqrt W)$ and $2Pn\ge L-4R-2P$: indeed $\alpha=(B/R)(W/P)(2Pn/L)$. In the remaining region we will construct $d,S$ so that on the boundaries of the children
$$
 d=r'/\sqrt W,\qquad S=(j-1)J+J s'/(2B),\qquad J=N/n. \tag{5}
$$
The equality for $d$ must hold in collars. Each child traverses the long direction of its own rectangle, reversing the physical direction of travel from one child to the next. At each turn we change $S$ away from the children only where $|d|$ is already large, so the weight suppresses the cost of making the connection.

### The background transverse profile

All cutoffs between two constants below may use $3v^2-2v^3$ on a rescaled unit interval, extended constantly. Thus on transition length $a$ their first and second derivatives are at most $2/a$ and $6/a^2$ in absolute value for unit change. Functions defined piecewise with matching first derivatives need only have the asserted second derivative bounds a.e.

First form an odd increasing $T(r)$. For $r\ge0$ start at $T(0)=0$ and set $v=(r-B)/\sqrt R$. Prescribe $\sqrt{T'}$ by the following rule:

* $R^{-1/2}$ for $v\le1$;
* $\sqrt b$ for $3\le v\le7$;
* $R^{-1/4}$ for $v\ge9$;
* affine interpolation in $v$ on the two intervening intervals.

Choose $b\in[1/16,1/4]$ so that $T(R)=\sqrt R$. For $b=1/16$ the integral up to $B$ is at most one and the rest at most $10\sqrt R/16$ for large $R$. At $b=1/4$ the constant middle portion alone contributes $\sqrt R$. Continuity suffices. We have
$$
 R^{-1}\le T'\le1,\qquad |T''|\le2T',\qquad
 T(r)=\begin{cases}r/R& |r|\le B+\sqrt R,\\ r/\sqrt R&|r|\ge R-\sqrt R.\end{cases} \tag{6}
$$
Indeed the square-root derivative profile has slopes of size at most $1/(2\sqrt R)$ and value at least $1/\sqrt R$.

Let $\eta(s)$ be zero near both ends, one on $[R,L-R]$, interpolating over $[R/2,R]$ and its reflection. Start with
$$
 d_0=(1-\eta)r/\sqrt R+\eta T(r).
$$
It has gradient bounded above, $(d_0)_r\ge 1/R$, and $|\Delta d_0|\le C(d_0)_r$. For the latter use (6) for the $r$ derivatives, and $O(R^{-2}\sqrt R)$ for the two $s$ derivatives. This interpolation will stay untouched near the ends.

### A zigzag in the long variable

We construct $g(s)$ supported in $[R,L-R]$. In the cell $|s-s_j|\le P$ set
$$
 g(s)=\sigma_j G(s-s_j),
$$
where $G$ is odd and $G(0)=0$. Put $a=W+40\sqrt W$, $\ell=\log R$. For $u\ge0$ take
$$
 G'(u)=\frac1{\sqrt W}
 \begin{cases}
 1 & 0\le u\le a,\\
 (e^{a+\ell-u}-1)/(R-1)&a\le u\le a+\ell,\\
 0 & a+\ell\le u\le P.
 \end{cases}
$$
The values at neighboring cell ends agree. Write $H=G(P)$, so $\sqrt W\le H\le 2\sqrt W$ for large $R$. Connect the first and last outer plateau values to zero over the two remaining end intervals within $[R,L-R]$, each of length at least $R$, by the cubic cutoff. In particular
$$
 |g|\le2\sqrt W,\qquad |g'|\le C/\sqrt W,\qquad
 |g''|\le C(|g'|+1/R). \tag{7}
$$
The last bound follows on the exponential ramp since $|G''|=G'+1/((R-1)\sqrt W)$, and on the end interpolations by their length. The ramp lets the slope reach zero when the other gradient component may be only $1/R$.

Let $\beta(r)$ be one for $v=(|r|-B)/\sqrt R\le4$ and zero for $v\ge6$, with a cutoff between. Set $d_1=d_0-\beta g$. Wherever the zigzag is used, $\eta=1$ and $d_0=T$. On $R\le s\le L-R$ with $\beta=1$, $|\nabla d_1|^2=(g')^2+(T')^2$, so (6)–(7) give $|\Delta d_1|\le C|\nabla d_1|$. With $s$ still in this interval, in the transition of $\beta$ we have $T'=b\ge1/16$ while $|\beta'g|=O(\sqrt{W/R})$. Thus $(d_1)_r\ge1/32$ there and all first and second derivatives are bounded. Elsewhere we retain the bounds on $d_0$. Consequently $d_1$ is a submersion with the two uniform bounds in part 2 of the lemma.

### Making the child collars exactly affine

Let $\zeta(r)$ be one for $|r|\le B+\sqrt R/4$ and zero for $|r|\ge B+\sqrt R/2$. For each $j$ take $\xi_j(s)$ one for $|s-s_j|\le W+\sqrt W$ and zero for $|s-s_j|\ge W+31\sqrt W$, again using the specified cutoffs. Put
$$
 d=d_1-\zeta(r)(r/R)\sum_j\xi_j(s).
$$
The corrections have disjoint supports, on which $T=r/R$, $\beta=1$ and $g'=\sigma_j/\sqrt W$. Hence $d=r'/\sqrt W$ throughout each child and in a collar, as needed before replacing the interior by the recursive construction. The change in the $s$ derivative is at most $2/(30\sqrt W)$, so $|d_s|\ge 1/(2\sqrt W)$ there. The correction has bounded first derivatives and Laplacian $O(1/W+1/R)$, by the cutoff scales. This gives all the bounds of part 2 up to the child replacements. At the outer boundary the required affine data follow from (6) and the supports. The use of $r/\sqrt R$ instead of $r$ as boundary value allows the rise of $T$ to take place in a strip of width $O(\sqrt R)$ with bounded slope.

## 4. Joining the long coordinate

Let $q(r)=\max(-1,\min(1,r/B))$ and put
$$
 U_j(r)=J\left(j-1+\frac{1+\sigma_j q(r)}2\right).
$$
On each cell use $S_0=U_j(r)$ except for a transition of total width two centered at each common cell boundary. There interpolate linearly in $s$ from $U_j$ to $U_{j+1}$. At the first and last outer cell edges use the same transition to connect from zero and to $N$, respectively. Outside all these pieces extend by the corresponding endpoint constants. The transitions all occur at $|g|\ge \sqrt W$: between cells this is a plateau, and at the two outer edges the end interpolation changes $g$ by $O(\sqrt W/R)$ within distance one, whereas $H\ge\sqrt W+40$.

Finally, let $S$ agree with $S_0$ up to $|r|=R-\sqrt R/2$, then interpolate in $|r|$ to $2Rs$ by $|r|=R-\sqrt R/4$, retaining the latter out to the boundary. All values are in $[0,N]$. This gives the required traces, including (5), since within the child $q(r)=r/B$ and no transition is active. Derivatives are needed only a.e.

**Cost away from the children.** Wherever $\nabla S$ is nonzero outside the children, up to null sets,
$$
 |d|\ \ge\ \tfrac12\sqrt W . \tag{8}
$$
To see this, in the outer side strips used to match $2Rs$, $d=r/\sqrt R$ by construction. Elsewhere consider $S_0$.

* Outside transitions it is constant or $U_j$. The latter can have nonzero derivative only for $|r|<B$. If outside the child then $|s-s_j|\ge W$ so $|g|\ge\sqrt W$. The $r/R$ term, even when partially removed, has size at most one.
* At transitions the corrections $\xi_j$ vanish, $\eta=1$, and $|g|\ge\sqrt W$. For $|r|\le B$ argue as before. For $|r|>B$ the sign matters. At a join from $j$ to $j+1$ we have $\operatorname{sign}g=\sigma_j$. If $\operatorname{sign} r=\sigma_j$, both clamped values are $jJ$, so the derivative vanishes. Likewise at the entrance ($g<0$) the values agree at zero for $r<-B$; at the exit ($\operatorname{sign}g=\sigma_n$) they agree at $N$ for $\operatorname{sign} r=\sigma_n$.

  On the opposite side, $T$ and $-\beta g$ have agreeing weak signs. Either $\beta=1$, or $|T|\ge\sqrt R/16$ by the constant portion of $T'$ between $v=3$ and 4. In both cases $|T-\beta g|\ge \sqrt W/2$ for large $R$. This proves (8).

In this region $|\nabla S|\le C N\le C R^5$ directly from the interpolation widths, and $|\nabla d|\le C$. Hence the contribution from outside all children satisfies
$$
 \int_{Q\setminus\bigcup_j Q_j} f|\nabla S|^2
 \ \le\ C N R^{10}\exp(-\sqrt W). \tag{9}
$$
It is essential here that the interpolation at a turn agrees exactly at the end where the weight may be large.

## 5. Iteration without a loss in the exponent

Stop when $R<R_0$, with $R_0$ a sufficiently large absolute constant for all the preceding inequalities. At a terminal box take $d=r/\sqrt R$ and $S=2Rs$ throughout. Otherwise insert the recursively constructed $d_j,S_j$ from the child coordinates into each child, replacing the preliminary functions there by
$$
 d=d_j,\qquad S=(j-1)J+\alpha^{-1} S_j.
$$
Here $J=\alpha^{-1}(4BW)$. The traces thus agree exactly, and the transverse function agrees on collars. The coordinate changes are rigid motions. Therefore parts 1 and 2 hold with uniform constants: no factor multiplies the derivatives of $d_j$. There are finitely many pieces at any finite initial size, so $d$ is $C^{1,1}$, $S$ is Lipschitz and the minimum gradient magnitude of $d$ is strictly positive on this rectangle, though it may depend on the size.

Let $R_i=R^{4^{-i}}$ denote the half-widths down the tree, where $R$ now denotes the top size. All boxes at level $i$ have the same dimensions. The last size lies in $[R_0^{1/4},R_0)$. Over the nonterminal levels we have
$$
 \sum_i R_i^{-1/8}\le\sum_{j\ge0}R_0^{-4^j/8}<\infty,\qquad
 \prod_i\alpha_i\ge c_0>0,
$$
uniformly in the initial size. Use (4) with $R_0$ large enough that the loss at any one step is at most $1/2$.

The energy per area in (3) is bounded at terminal boxes by a constant depending only on $R_0$. At a nonterminal step it is at most
$$
 C R_i^{10}e^{-R_i^{1/8}}+\alpha_i^{-1}\max_j
 \frac{\int_{Q_j}w(d_j)|\nabla d_j|\,|\nabla S_j|^2}{|Q_j|}.
$$
Indeed (9) controls the first part, while differentiating the affine rescaling of $S_j$ costs $\alpha_i^{-2}$ in the square and the area fraction gives back $\alpha_i$. The errors sum uniformly since $x^{10}e^{-x^{1/8}}=O(x^{-1/8})$ at infinity, and all products of inverse fractions are bounded. This proves the first half of (3).

For the other half, the terminal boxes together have area at least $c_0 N$. On them $f\ge c_1>0$ by their explicit affine profile: one can take $c_1=R_0^{-1/2}e^{-2\sqrt{1+R_0}}$. Under normalized area measure restricted to the union of the terminal boxes, $S$ is uniform on $[0,N]$. Indeed it is uniform on the local interval at the bottom, and each parent divides its interval into $n$ equal subintervals, assigning one to each child. Their terminal areas are identical. Induction gives the assertion. Thus the integral is at least $c_1 c_0 N/2$, proving the rectangle lemma and the theorem.

\newpage

## 6. Reading the fold

![](fold.pdf){width=96%}

Panel A shows the field before child replacement. On the dashed join, the two clamped coordinates agree at the top ($S=J$). Near the bottom they disagree, but there $|d|$ is large. On the next join the roles of top and bottom reverse. Panel B shows how to replace a child such as $Q_1$: the direction of its long coordinate now runs up the page. The trace on each of its four edges is unchanged. The picture indicates traversal direction, not a strictly positive speed for $S$ on every arc.

### Scope and checks

The sign and factor $1/2$ in (1) can also be checked in the flat case $d=y$. Then $F=i w(y)$, $u=e^{i\pi/4}\sqrt{w(y)}$ and $2\partial_z u=(w'/2w)\bar u$. The nonflat case uses the same spinor formula, with no expansion in curvature. The lower gradient bound is required separately on each finite construction, not uniformly as $\lambda\to0$. In particular the phase lift is taken on the **whole** rectangle after all replacements; no independently chosen child phases have to match.

The argument uses only bounded measurable mass. If desired, one can use smooth compactly supported potentials of the same order: first ask for residual at most $\lambda/2$, then mollify the bounded potential by a nonnegative compactly supported approximate identity. For the fixed trial the additional residual tends to zero by bounded convergence at Lebesgue points. The cost does not increase by Jensen's inequality.

## Sources

1. X. Zhang and Z. Cui, [PC-90276 proposal #2687](https://github.com/OpenRSI-Foundation/physics-commons/issues/2687), [fixed prior materials](https://github.com/DelicateNorman/pc-open-questions-20261216/tree/f713df07831af86134eb675735f89abd5e70b2f5/massbelt), especially radial.md, geometry.md and edge.md.
2. X. Zhang and Z. Cui, [PC-90276 solution #2727](https://github.com/OpenRSI-Foundation/physics-commons/issues/2727), [fixed proof](https://github.com/DelicateNorman/pc-90276/blob/12c421d2fd1f0434b716cade519c099483418af6/submission/proof.md), (1) and §§2–4.
3. D. Gontier and H. Van Den Bosch, [The Keller problem for the lowest positive eigenvalue of Dirac operators with Lorentz scalar potentials](https://arxiv.org/pdf/2610.36240v1), Proposition 2.1, Theorem 1.2 and §5.2.
