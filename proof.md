# Angular density limits on fast flavor growth

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)

19 December 2026 UTC. Equal problem proposers. New question and partial results for review.

**Question.** How much can a bound on angular intensity slow the fastest collisionless neutrino flavor instability when the two signed sectors have identical nonzero fluxes? More precisely, does
$$
                   \lim_{M\to\infty}\sqrt M
                     \left(\frac{\sqrt3}{2}-\Gamma_{1/2}(M)\right)             \tag{1}
$$
exist, and if so what is its value? Here $M$ bounds each sector's density relative to uniform probability on the sphere. The optimization allows **all real three-dimensional wavevectors**. The flux factor of each sector is $1/2$.

**Results proposed for review.** With the conventions on page 2 we obtain
$$
 0<\liminf\sqrt M\,(\sqrt3/2-\Gamma_{1/2}(M))
 \le\limsup\sqrt M\,(\sqrt3/2-\Gamma_{1/2}(M))
 \le -\frac{169}{135}+\frac{1825\sqrt3}{1296}<\frac65.                       \tag{2}
$$
The numerical value $1.18718574\ldots$ of this upper estimate is a trial coefficient. We have neither proved optimality nor proved the existence of the limit.

The cost comes from two requirements on near-optimal waves. The real wavevector must be large enough to separate counterpropagating responses. Yet a significant fraction of a sector must fit into a small angular region where the streaming frequency is tuned. A density cap bounds the available mass in that region. The argument keeps both transverse components and allows measures that overlap.

**A contrast.** We also obtain a sharp result at zero common flux:
$$
 \sup_{\text{uncapped at } |k|=K}\gamma=\sqrt{\frac K{K+2}},\qquad
 1-\Gamma_0(M)\sim\frac{3^{2/3}}{2} M^{-2/3}.                                \tag{3}
$$
Thus the loss exponent changes. The zero-flux problem can exploit a whole latitude. At nonzero flux, near equality forces at least one sector to concentrate near two antipodal points. All statements concern linear temporal normal modes, not nonlinear saturation or the duration of a physical instability.

![Both signs of $v_3$ share the core projections shown at left; the small compensating caps near $v_1=\pm1$ are off scale. Right: direct quadrature for the trial family only.](patches.png){width=96%}

\newpage

## 1. Setup and normalization

Use the local frozen, collisionless fast limit, with the frequency and wavevector shifts of [1, (2.3)–(2.5)]. Each grouped sector has mass one and we put the interaction scale equal to one. Let $P,N$ be nonnegative probability measures on $S^2$, both of mean $a=f e_3$, $f=0$ or $1/2$. Thus $G=P-N$ has vanishing total and first moments. Write $d\sigma=d\Omega/(4\pi)$, and define $\Gamma_f(M)$ as the supremum of $\gamma=\operatorname{Im}\omega>0$ under
$$
  P,N\le M\sigma,\qquad k\in\mathbb R^3,\qquad
  (k\cdot v-\omega)S(v)=\int(1-v\cdot w)S(w)\,dG(w).                         \tag{4}
$$
Require a nonzero solution on the two measures and use supremum zero if there is no growth. In uncapped statements allow arbitrary probability measures with those means. This is a bound on the angular number distribution, not a universal occupancy law.

Put $J=\operatorname{diag}(1,-1,-1,-1)$, $U(v)=(1,v)^t$ and
$$
 p=\int US\,dP,\quad n=\int US\,dN,\quad
 q=p-n,\quad m=(p+n)/2,\quad \omega=x+i\gamma.
$$
The letter $n$ here denotes a four-vector. Write $r=(r_0,\mathbf r)$ for any four-vector. A growing solution extends continuously as
$$
 S(v)=\frac{q_0-v\cdot\mathbf q}{k\cdot v-\omega},\qquad
 \det\left(I-\int\frac{UU^tJ}{k\cdot v-\omega}\,dG(v)\right)=0.                \tag{5}
$$
A null vector gives a solution by the same formula. At $k=0$, the signed moment matrix has only its spatial block, real symmetric, so growth is impossible. Set $K=|k|>0$, $e=k/K$, $u=e\cdot v$, $z=\omega/K$.

Multiplying (4) by $\overline S$ and integrating separately, the imaginary parts of $p^*Jq$ and $n^*Jq$ coincide. Hence we can normalize both squared norms of $S$ to one, giving
$$
 \operatorname{Im}(p^*Jn)=\operatorname{Im}(q^*Jm)=\gamma,\qquad
 K\int u|S|^2\,dG=q^*Jq.                                                      \tag{6}
$$
The second identity uses the real parts. Define $F(r)=r_0-a\cdot\mathbf r$, $r_e=e\cdot\mathbf r$. Integrating (4) without the test function gives
$$
                    q_e=zq_0,\qquad m_e=zm_0+F(q)/K.                         \tag{7}
$$

\newpage

## 2. Near equality in the moment estimate

Write $s=1-f^2,\ c=\sqrt s$ and
$$
 H=\begin{pmatrix}1&-a^t\\-a&I_3\end{pmatrix},\qquad
 \|r\|_H^2=s|r_0|^2+|\mathbf r-a r_0|^2 .
$$
Cauchy–Schwarz on the centered variables gives $\|p\|_H,\|n\|_H\le c$. The self-adjoint Euclidean matrix $T=cH^{-1/2}JH^{-1/2}$ squares to the identity on time and the flux axis, and acts by $-c$ on the orthogonal spatial plane. Thus
$$
 |p^*Jn|\le c^{-1}\|p\|_H\|n\|_H\le c .
$$
This recovers the equal-mean estimate of [1, Theorem 1]. The same calculation for arbitrary test functions gives norm at most $c$ for the cross operator $C_N:L^2(N)\to L^2(P)$ with kernel $1-v\cdot w$ and its adjoint $C_P$.

Write $\delta=c-\gamma$ and consider sequences with $\delta\to0$. All constants below may depend on the fixed $f$. With $\hat p=H^{1/2}p/c$, and likewise for $n$, we have $\operatorname{Im}(\hat p^*T\hat n)=1-\delta/c$. In particular
$$
 s-\|p\|_H^2,\ s-\|n\|_H^2=O(\delta),\qquad
 \hat p+iT\hat n,\ \hat n-iT\hat p=O(\sqrt\delta).
$$
These follow by expanding squares and using the two norm bounds. Also $1-|T\hat p|^2,1-|T\hat n|^2=O(\delta)$. For $f>0$ this makes the spatial components perpendicular to $a$ of both moments $O(\sqrt\delta)$. Returning to physical moments gives
$$
 m=\frac{i}{2c}JHq+O(\sqrt\delta),\qquad
 \|C_N S-icS\|_{L^2(P)}+\|C_P S+icS\|_{L^2(N)}=O(\sqrt\delta).                 \tag{8}
$$
For the first formula use $m=(ic/2)H^{-1}Jq+O(\sqrt\delta)$ and $sH^{-1}J=JH$ on the time-axis block (everywhere if $f=0$). The second follows from (6) and the cross norms. In particular along these sequences $|q|$ stays bounded above and away from zero, and $S$ is uniformly bounded by (5).

\newpage

## 3. A directional inequality

This step uses the angular weights $1\pm u$, related to the scalar moment disks in [2]. It does not require axial symmetry. Write $b=e\cdot a$, $v_T=v-ue$, and similarly for other spatial vectors. For sign $\epsilon=\pm1$, apply centered Cauchy–Schwarz to $S$ and $v_T/(1+\epsilon u)$ with measure $(1+\epsilon u)dP$. Its mass is $1+\epsilon b$, and the unnormalized second moment of the latter vector is at most $1-\epsilon b$ since $|v_T|^2=1-u^2$. A pole where the weight vanishes makes no contribution. Subtracting the means gives
$$
 \frac{s|p_0+\epsilon p_e|^2}{1+\epsilon b}
 +(1+\epsilon b)\left|\mathbf p_T-\frac{a_T(p_0+\epsilon p_e)}{1+\epsilon b}\right|^2
 \le s\int(1+\epsilon u)|S|^2\,dP .
$$
The left side expands to $\|p\|_H^2+\epsilon(2\operatorname{Re}\bar p_e F(p)-b p^*Jp)$. Use the plus sign for $P$ and minus for $N$. Let $D_P,D_N\ge0$ denote right minus left respectively. Add, divide by two, and use (6)–(7):
$$
\begin{aligned}
 s={}&\|m\|_H^2+\tfrac14\|q\|_H^2+\tfrac12(D_P+D_N)\\
 &+\operatorname{Re}\left[\bar z\left(\bar m_0 F(q)+\bar q_0 F(m)\right)-b m^*Jq\right]
 +\frac{|F(q)|^2-s q^*Jq/2}{K}.
\end{aligned}                                                                  \tag{9}
$$
For later use, the first two terms alone are $(\|p\|_H^2+\|n\|_H^2)/2=s-O(\delta)$.

**Zero-flux defects.** When $a=0$, write $A=p_0+p_e,\ B=\mathbf p_T$. For densities (no pole atoms) one has
$$
 D_P\ge\int(1+u)\left|S-A-\frac{v_T\cdot B}{1+u}\right|^2dP .               \tag{10}
$$
Indeed expansion leaves a nonnegative remainder $|B|^2-\int |v_T\cdot B|^2/(1+u)\,dP$. The analogous inequality for $N$ uses $n_0-n_e$, $\mathbf n_T$ and $1-u$. No reality assumption on the polarization was used.

\newpage

## 4. Where near-extremizers must live

We record a concentration argument for $f=1/2$. It applies also at $f=0$ if at least one limiting spatial moment is nonzero, with a possibly different axis. Pass to subsequences on which the moments converge. Use the word *varying* for a sector whose variance $1-|p_0|^2$ (or $1-|n_0|^2$) has positive limit.

At $f=1/2$ at least one sector is varying. Otherwise the centered moments both tend to zero and $|p^*Jn|\to s<c$. In a varying sector put $B=\mathbf p-a p_0$, $V=1-|p_0|^2$, relabeling the moment if necessary. Regression gives the exact identity
$$
     \int\left|v-a-B\frac{\overline{S-p_0}}{V}\right|^2dP
                  =s-\frac{|B|^2}{V}=O(\delta).
$$
By section 2, $B$ is within $O(\sqrt\delta)$ of the complex span of $d=e_3$. For $f=0$ use the top real eigenvector $d$ of $\int vv^t\,dP$ instead: the estimate $|B|^2\le V\lambda_{\max}$ by scalar Cauchy–Schwarz and trace one force $1-\lambda_{\max}=O(\delta)$. In this case $d$ may vary with the sequence. Each perpendicular component of $B$ is then $O(\sqrt\delta)$ as well. Equations (8) or the relations for $\hat p,\hat n$ give the same axis for both varying sectors at zero flux.

Thus the mean squared distance from the nearer of $\pm d$ is $O(\delta)$, by $2(1-|v\cdot d|)\le2(1-(v\cdot d)^2)$. The masses near the two signs tend to $(1\pm f)/2$. A second regression gives an affine approximation
$$
 U_P(v)=p_0+s^{-1}B_d\,(v-a)\cdot d,\qquad
                   \int |S-U_P|^2dP=O(\delta),                             \tag{11}
$$
where $B_d=d\cdot B$. Indeed the axial variance of velocity is at most $s$ and $sV-|d\cdot B|^2=O(\delta)$. In a sector that is not varying, $S$ tends in mean square to a nonzero constant, by definition.

\newpage

## 5. The finite wavevector cost at nonzero flux

For the sequences in section 4, at each pole at least one **varying** sector has nonzero limiting amplitude, after extracting subsequences for the two values of (11). To see this, the cross relations (8) say that on a varying sector the limiting pole amplitudes are fixed by the cross field from the other sector. If the other sector is not varying, that field tends to a nonzero constant times $1-a\cdot v$, nonzero at both poles. If both vary, the limiting cross field at either pole is twice the mass at the opposite pole times the opposite amplitude in the other sector, since the same-pole kernel vanishes. Thus simultaneous zero amplitudes at a pole would force all four to vanish. This contradicts normalization.

**No finite saturation.** If $k$ stayed bounded as $\gamma\to c$, so would $x$ by (5) and normalization. Pass to weak limits of the measures and take limits of the wave parameters. The functions (5) converge uniformly and give an equality mode. If both sectors vary, both limiting measures have the same two atoms and masses: $G=0$, impossible. Otherwise suppose $S$ on $P$ is a nonzero constant $A$ in the limit. At equality, (4) and (8) imply
$$
 (k\cdot v-x)S=C_P S\quad(P),\qquad
 (k\cdot v-x)S=-C_N S\quad(N).
$$
On $P$, $k\cdot v-x=1-a\cdot v>0$. On $N$, $S=iA(1-a\cdot v)/c$, and so $k\cdot v-x$ is strictly negative at both poles by the opposite-pole kernel. This contradicts the same mean streaming frequency. Interchanging the roles reverses the signs. Consequently $K\to\infty$.

At either sign, take the varying sector with active amplitude there. Its normalized mode satisfies $\| (u-x/K)S\|_2=O(1/K)$ by (5). On the nearer hemisphere replace $u$ by $\pm e\cdot d$ with $L^2$ error $O(\sqrt\delta)$ using concentration and boundedness of $S$. Since that hemisphere carries nonvanishing squared norm, it follows that
$$
                |e\cdot d|+|x|/K=O(\sqrt\delta+K^{-1}).                     \tag{12}
$$
These arguments also apply to the zero-mean varying case in section 4.

\newpage

## 6. Two necessary bounds on the deficit

Return to $f=1/2$. We first claim $\delta\gtrsim 1/K$ along any sequence approaching the ceiling. Otherwise take a subsequence with $\delta=o(1/K)$. By (8),
$$
 \bar m_0 F(q)+\bar q_0 F(m)
   =\frac{i}{2c}\left(s|q_0|^2-|F(q)|^2\right)+O(\sqrt\delta),\qquad
 \operatorname{Re}(m^*Jq)=O(\sqrt\delta).
$$
Here $F(JHq)=s q_0$ and $q^*Hq$ is real. By (12), the error terms after multiplication by $\bar z,b$ are $o(1/K)$. The entire second line of (9) is then
$$
                 \frac{|F(q)|^2+s|\mathbf q|^2}{2K}+o(1/K).
$$
The numerator stays bounded below since $q$ stays away from zero. The first line of (9) is at least $s-O(\delta)$, a contradiction.

**Angular area cost.** In a varying sector, say $P$, choose an active hemisphere. On a subset of mass bounded below we have all three properties
$$
 |v-d'|\le C\sqrt\delta,\quad |S-U_P|\le C\sqrt\delta,\quad
                          |U_P|\ge C^{-1},
$$
where $d'$ is the chosen sign of $d$. This follows from (11) and the squared distance estimate by Chebyshev with a large fixed $C$. Using (5) and the last two bounds gives
$$
 \left|Ku-x-\operatorname{Re}\frac{q_0-v\cdot\mathbf q}{U_P(v)}\right|
                                  \le C'\sqrt\delta .
$$
Throughout the small cap the quotient changes by $O(\sqrt\delta)$, by the uniform affine coefficient bounds and nonzero limiting value. Therefore this subset is in a strip of $u$-width $O(\sqrt\delta/K)$. Since $e\cdot d'\to0$ by (12), each latitude in the cap has radius bounded below, with permitted azimuthal length $O(\sqrt\delta)$. Its intersection with the strip has normalized area $O(\delta/K)$ by the product area formula. The same argument works with $N$.

The density bound requires $\delta\gtrsim K/M$. Together the estimates yield $\delta\gtrsim M^{-1/2}$. Formally, if the liminf in (2) were zero, choose near-supremizing modes with $\sqrt M\,\delta\to0$; the preceding subsequence argument gives a contradiction. This reasoning requires no uniform choice of axis for all optimizers.

\newpage

## 7. A family with half flux

Let $\varepsilon=M^{-1/2}$, $K=r/\varepsilon$, $k=K e_1$, and set
$$
        f=1/2,\quad c=\sqrt3/2,\quad
        A=3/4,\quad B=10/3,\quad r=5/3.
$$
Use two rectangular patches in the transverse projection. For independent uniform variables $X,Y$ on $[-1,1]$, put
$$
 v_1=c/K+A\varepsilon^{3/2}X,\quad
 v_2=B\varepsilon^{1/2}Y,\quad
 v_3=\pm Z,\quad Z=\sqrt{1-v_1^2-v_2^2}.
$$
Use a compensating cap, uniform in solid angle on $-1\le v_1\le-1+2/M$. Assign the cap and the two patches respective masses
$$
 w=\frac{c/K}{1-1/M+c/K},\qquad
           p_\pm=\tfrac12(1-w\pm f/EZ).
$$
This is $P$. Reflect just $v_1$ to get $N$. Each mean is exactly $f e_3$. For large $M$ the three pieces per sector are disjoint and have positive masses. The cap has density $Mw$ relative to $\sigma$, and the projected patches have densities $\pi M p_\pm Z/(AB)$, below $M$ since $p_+\to3/4$ and $AB>3\pi/4$.

**Root calculation.** Set $\omega=i(c-L\varepsilon)$ for bounded real $L$. In (5) reflection of $v_1$ makes entries with precisely one index 1 purely imaginary, the others real. The determinant is real. Reflection symmetry of $v_2$ separates its block. The cap contributes $O(\varepsilon^2)$ because its mass and its inverse streaming denominator are both $O(\varepsilon)$. Entries coupling index 1 to indices $0,3$ are $O(\varepsilon)$ and therefore affect the determinant only at order $\varepsilon^2$. Its own diagonal entry is $1+O(\varepsilon^2)$, and the index 2 diagonal is $1+O(\varepsilon)$.

It remains to compute the block on time and the flux axis. In this block the two reflected denominators combine into
$$
 \frac{2t}{t^2+(c-L\varepsilon)^2},\qquad t=K v_1=c+rA\sqrt{\varepsilon}X.
$$
Its expectation is $R=c^{-1}+\varepsilon(L/c^2-r^2 A^2/(6c^3))+o(\varepsilon)$: the second derivative in $t$ at $t=\gamma=c$ is $-1/c^3$. Since $Z=1+O(\varepsilon)$, replacing this factor by its mean inside averages with $Z$ or $Z^2$ costs $O(\varepsilon^{3/2})$.

\newpage

## 8. Trial coefficient and a zero-mean identity

With $w=(c/r)\varepsilon+O(\varepsilon^2)$ and $EZ^2=1-B^2\varepsilon/3+O(\varepsilon^2)$, the time-axis block is
$$
 I_2-R\begin{pmatrix}1-c\varepsilon/r&f\\
                  f&1-(c/r+B^2/3)\varepsilon\end{pmatrix}
                  \operatorname{diag}(1,-1)+o(\varepsilon).
$$
Its zeroth-order determinant vanishes. Expanding gives, for the full determinant,
$$
  \frac{2\varepsilon}{c}(L_{\rm trial}-L)+o(\varepsilon),\qquad
  L_{\rm trial}=\frac1r+\frac{r^2 A^2+(1-c) B^2}{6c}
               =-\frac{169}{135}+\frac{1825\sqrt3}{1296}.
$$
The expansions are uniform on compact $L$-intervals by the lower bound on $\gamma$. Taking opposite sides arbitrarily close to $L_{\rm trial}$ gives a growing root by the intermediate value theorem. This proves (2). We do not identify these examples as optimizers.

**Zero mean, fixed wavevector.** Now $a=0$. Set $D=\sqrt{1+2/K}/2$, $h=\operatorname{Re}z$, and $l=m-iD Jq$. In (9) use $2D\operatorname{Im}(q^*Jm)=2D\gamma$ to complete the square:
$$
 1=2D\gamma+\tfrac12(D_P+D_N)+|l|^2+2h\operatorname{Re}(\bar l_0q_0).
$$
By (7), $l_e=z l_0+C q_0$, where $C=1/K+2iDz$. Minimizing over $l_0$ and dropping $|{\bf l}_T|^2$ bounds the last two terms from below by
$$
 |q_0|^2\left(\frac{|C-hz|^2}{1+|z|^2}-h^2\right)
   = |q_0|^2\,\frac{(1-2D\gamma)^2}{K^2(1+|z|^2)}\ge0.
$$
Hence $\gamma\le g_K=\sqrt{K/(K+2)}$, with
$$
                  1-\gamma/g_K\ge (D_P+D_N)/2.                               \tag{13}
$$
No angular symmetry is needed. To attain the bound let $P$ have mass $1/(1+\rho)$ uniform around $u=\rho=1/(K+2)$ and the remaining mass at $u=-1$; reflect to get $N$. In the next section the scalar equation gives $\gamma^2=2K\rho(1-\rho)-K^2\rho^2=g_K^2$.

\newpage

## 9. Zero flux with bounded density

For the axial constructions just used, $P$ is uniform in azimuth conditional on $u$, and $N$ reflects $u$. Write $\omega=i\gamma$. For $q=(1,z e)$, the time equation in (5) is
$$
             1=\int \frac{2(1-u^2)Ku}{(Ku)^2+\gamma^2}\,dP .                 \tag{14}
$$
Indeed replace $1-zu$ by $1-u^2$ in the numerator: the integral of the difference after division is $\int u\,dG/K=0$. The spatial equation follows by symmetry and $\int (u-z)S\,dG=0$. This verifies the atomic construction on page 9.

Let $K=rM^{2/3}$ for fixed $r>0$. Put density $M$ on two bands and zero elsewhere. One band is $[-1,-1+2w/M]$ in $u$, the other has center $1/K$ and half-width $(1-w)/M$. For zero mean use the small root $w$ of
$$
                       (1-w)/K=w(1-w/M).
$$
It lies in $(0,1)$ and is $1/K+O(K^{-2})$ for large $M$. Set $\gamma=1-LM^{-2/3}$. The first band contributes $o(M^{-2/3})$ to (14). On the main band $Ku$ is uniform about 1 with half-width $K(1-w)/M$. Taylor expansion as in section 7 gives the right side of (14) as
$$
             1+M^{-2/3}(L-1/r-r^2/6)+o(M^{-2/3}).
$$
Taking $r=3^{1/3}$ and bracketing the root proves the attainable side of (3).

**Converse.** Take any sequence of growing modes with $\delta=1-\gamma=O(M^{-2/3})$. By (13), $K\gtrsim M^{2/3}$. If a sector were varying along a subsequence, the argument of sections 4–6 would give $\delta\gtrsim K/M$ from the angular area alone. For clarity, at $f=0$ the two limiting spatial moments are related by a nonzero phase by (8); thus either both sectors vary or neither does. In the varying case (12) holds for the common, possibly moving axis and the proof using (11) is unchanged. This contradicts $\delta=O(M^{-2/3})$.

Consequently $\mathbf p,\mathbf n\to0$. Pass to a subsequence with $q_0\to Q$. From (8) and the limiting norms,
$$
 |Q|^2=2,\qquad p_0\to(1+i)Q/2,\qquad n_0\to(-1+i)Q/2.
$$
Hence $S$ converges in mean square to these respective constants. Equation (7) gives $z\to0$, and (5) gives $Ku-x\to1$ in $P$-probability and $Ku-x\to-1$ in $N$-probability.

\newpage

## 10. A sharp strip estimate

For $P$ choose an interval $|t-1|\le \xi_M$ in the variable $t=Ku-x$, with $\xi_M\downarrow0$ sufficiently slowly that its mass tends to one. Here $u=o(1)$ uniformly. For each azimuth $\varphi$ consider the residual from (10),
$$
  h(t,\varphi)=\frac{q_0-v\cdot\mathbf q}{t-i\gamma}
                  -p_0-p_e-\frac{v_T\cdot\mathbf p_T}{1+u}.
$$
As $\partial_t v=O(1/K)$ near the equator, uniformly on this strip
$$
                  \partial_t h=-Q/(1-i)^2+o(1).
$$
Projecting onto the limiting complex direction gives a real function with slope at least $1/\sqrt2-o(1)$. In the coordinates $dt\,d\varphi/(2\pi)$ the probability density is bounded by $M/(2K)$. If a given slice has mass $m_\varphi$ on this interval, its integral of $|h|^2$ is therefore at least
$$
               (1/2-o(1))\frac{K^2}{3M^2}m_\varphi^3.
$$
Indeed the projected image density is bounded by $M/(2K)$ divided by the minimum slope. A real density bounded by $B$ of mass $m$ has second moment at least $m^3/(12B^2)$, by filling the interval centered at zero first. This argument allows the center of the residual to vary with azimuth.

Jensen's inequality over azimuth and (10), with $1+u=1+o(1)$, yield $D_P\ge (1-o(1))K^2/(6M^2)$. The $N$ calculation at $t=-1$ has the same slope magnitude and gives the same bound for $D_N$. In particular $K=O(M^{2/3})$ by (13). We conclude
$$
  1-\gamma\ \ge\ 1-g_K+(1-o(1))g_K\,\frac{K^2}{6M^2}
         \ \ge\ \left(3^{2/3}/2-o(1)\right)M^{-2/3}.
$$
Here $1-g_K\sim1/K$, and minimizing $1/r+r^2/6$ gives the claimed constant. This proves (3); near-optimal sequences attaining this coefficient must have $K/M^{2/3}\to 3^{1/3}$. The nonzero-flux problem lacks the full latitude available for this one-dimensional filling argument.

\newpage

## 11. Reproduction, limitations and sources

**Checks.** The proof of (2) and (3) is analytic. For finite illustrations, `witness.py` checks the half-flux construction by interval quadrature. Reflection in $v_2$ decouples that direction, so it suffices to bracket a zero of the determinant on indices $0,1,3$. With $X$ fixed on a patch, put $u=1-v_1^2$ and $h=B\sqrt\varepsilon$. The conditional mean of $Z$ used in the one-dimensional integrals is
$$
             \frac12\left(\sqrt{u-h^2}+\frac{u}{h}\arcsin(h/\sqrt u)\right).
$$
The cap conditional mean of $v_3$ is zero and its second moment is $u/2$. For a matrix entry containing an odd power of $v_1$ the mirrored kernel factor is $2i\gamma/(K^2v_1^2+\gamma^2)$, and for even powers it is $2Kv_1/(K^2v_1^2+\gamma^2)$. The determinant is real by conjugation with a diagonal sign flip.

The reference output certifies opposite signs for six values of $M$ between $4^6$ and $4^{20}$. A second implementation uses full sphere directions, recovers the three mixture masses by solving the constraints, and finds roots by direct numerical quadrature of the full determinant. Separate checks use symbolic algebra and finite-beam eigenvectors. None of the finite tests gives an upper bound on optimal growth over all densities.

**Relation to the literature.** The uncapped grouped supremum $c$ follows from [1]. Our argument uses its mean and fluctuation idea and the directional weights in the axial response test of [2]. The extra constraint here is a common finite bound on the two input densities, with the full angular optimization retained. The signed background can vanish for some admissible inputs; our bounds on the supremum do not promise growth for any particular transport state.

**References**

[1] M. Sujan Islam et al., [Closure-Free Bounds on Fast Neutrino Flavor Growth over Three-Dimensional Wavevectors: Applications to Neutron-Star Mergers](https://arxiv.org/abs/2612.22528v1), 14 December 2026. Equations (2.3)–(2.6), Theorem 1, Appendix A and Supplement S1.

[2] J. Tsuzurugi, [Which Fast Neutrino Flavor Instabilities Are Compatible with Angular Transport Moments?](https://doi.org/10.5281/zenodo.24767429), author preprint, version 16, 3 December 2026. Sections II–IV and Appendices A and B.

[3] D. F. G. Fiorillo and G. G. Raffelt, [Theory of neutrino fast flavor evolution. Part I. Linear response theory and stability conditions](https://arxiv.org/abs/2406.06708v3), especially sections 2 and 3.
