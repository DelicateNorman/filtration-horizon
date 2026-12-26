# How far do two thermometers reach?

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)  
*Velocity filtration. Proposed inverse problem and results for review.*

## 1. A pressure prediction from a temperature ratio

In a static, collisionless, isotropic model let $y\ge0$ denote a potential-energy increase, in base thermal units. A particle of kinetic energy $E$ at that level samples the base distribution at $E+y$. Assume the base is a positive mixture of Maxwellians. Use a probability measure $\mu$ of inverse temperatures $\beta>0$, weighted by **base pressure**, with
$$
 \int\beta\,d\mu=1,\qquad \int\beta^{5/2}\,d\mu<\infty .
$$
Set $p=5/2$ and define
$$
 f_y(E)=\frac1{\Gamma(p)}\int \beta^p e^{-\beta(E+y)}d\mu(\beta),
 \qquad
 M_j(y)=\int\beta^j e^{-\beta y}d\mu(\beta).
$$
The velocity-space density is written as a function of kinetic energy; the three-dimensional density of states is not included in $f_y$. Normalized pressure and density are $P=M_0$ and $M_1$. In particular $P(0)=-P'(0)=1$.

Consider two ideal temperature readings
$$
 T_{\rm kin}=P/M_1,\qquad T_{\rm rad}=M_{3/2}/M_{5/2}.
$$
We observe only their ratio $R=T_{\rm kin}/T_{\rm rad}$ throughout $0\le y\le1$. If the ratio is almost constant, how far up the potential can one extrapolate pressure?

This model omits pitch-angle selection, magnetic mirroring, finite optical depth and variation of the free-free Gaunt factor. It asks about local measurements at known potential levels. The kinetic reading is an energy moment, not a claim of exact thermometry from a particular spectral line.

\newpage

## 2. A critical distance problem

For $\mu_*(d\beta)=e^{-\beta}d\beta$ one has
$$
 f_y(E)=\tfrac52(1+y+E)^{-7/2},\quad
 P_*(y)=(1+y)^{-1},\quad R_*(y)=5/2 .
$$
This is the $\kappa=5/2$ profile in the mean-energy convention. Let $0<\epsilon<1/2$, $L=\log(1/\epsilon)$ and define
$$
 \Delta_\epsilon(y)=
 \sup_\mu |(1+y)P(y)-1|,
 \qquad
 \sup_{0\le x\le 1}|R(x)-5/2|\le\epsilon , \tag{1}
$$
where the supremum runs over the measures of Section 1 subject to the indicated constraint. The measure may depend on $\epsilon$.

**Question.** Does $\Delta_\epsilon(\log(1/\epsilon))$ have a limit as $\epsilon\downarrow0$? Determine its value if it exists.

**Results for review.** The logarithmic distance in this question is critical:
$$
 \begin{aligned}
 \sup_{0\le y\le Y_\epsilon}\Delta_\epsilon(y)&\to0
        &&\text{for every }Y_\epsilon=o(L),\quad Y_\epsilon\ge0,\\
 0<\liminf_{\epsilon\downarrow0}\Delta_\epsilon(L)
 &\le\limsup_{\epsilon\downarrow0}\Delta_\epsilon(L)<\infty .
 \end{aligned}
$$
In particular, exact agreement on the unit interval uniquely determines the reference distribution. This does not give stable relative pressure prediction all the way to $L$.

At $\epsilon=10^{-7}$ we also give a six-temperature mixture passing the ratio test everywhere on the unit interval for which $P(L)/P_*(L)$ is only about $0.3500$. This is a single finite example, not the reason for the positive asymptotic lower bound.

\newpage

## 3. Why these two readings?

With Boltzmann's constant absorbed into temperature, integrating one Maxwellian at a time gives
$$
 \int_0^\infty E^{3/2} f_y(E)\,dE=P(y),
 \quad
 \tfrac32\int_0^\infty E^{1/2} f_y(E)\,dE=M_1(y).
$$
Their ratio is two thirds of mean kinetic energy. For the ideal low-frequency free-free source-function reading the common-factor approximation gives the ratio of the integrated energy profile to its boundary value:
$$
 \frac{\int_0^\infty f_y(E)\,dE}{f_y(0)}
  =\frac{M_{3/2}(y)}{M_{5/2}(y)} .
$$
Equivalently, the density contribution of a pressure element is proportional to $\beta e^{-\beta y}d\mu$. Weight this by $\beta^{1/2}$ for emissivity and by $\beta^{3/2}$ for absorption. Both readings return $1/\beta$ for one component. For the power-law reference the ratio agrees with the $\kappa$ source-function relation in [1, Eq. (48)] and [2, Eq. (5)].

Write $A=M_{3/2}$. Then
$$
 R=\frac{P(-A')}{(-P')A}
   =\frac{d\log A}{d\log P}.
$$
The data would be easier to interpret if $P$ itself were observed. Instead we will use both this slope and the integral relation
$$
 P(y)=\frac1{\Gamma(p)}\int_y^\infty (z-y)^{p-1}[-A'(z)]\,dz . \tag{2}
$$
This follows directly from the positive Laplace representation. All moments used are continuous at zero by assumption. On the positive axis they are analytic. Pressure decreases strictly to zero since the mixture has no mass at inverse temperature zero.

\newpage

## 4. Uniform initial control

Let $a(y)=M_1(y)/P(y)$ and use the tilted probability $e^{-\beta y}d\mu/P(y)$. Write $B=A/P$ for its moment of order $3/2$. Jensen and monotonicity of moment norms imply
$$
 a\le B^{2/3},\qquad B^{2/3}\le R a,
$$
since the moment of order $5/2$ is $R a B$. In particular
$$
 1\le A(0)\le3^{3/2},\qquad M_{5/2}(0)\le 3^{5/2}.
$$
Define the analytic diagnostic residual
$$
 F=P M_{5/2}-p M_1 A .
$$
It is bounded by an absolute constant in the right half-plane and by $K\epsilon$ on $[0,1]$. Here and below $K$ denotes constants independent of the particular feasible measure.

Put $q=1/P$, $U=A/P^p$, so $q'=a q$. The moment bounds give
$$
 U^{2/3}/R\le q'\le U^{2/3},\qquad
 (\log U)'=-(R-p)q'/q . \tag{3}
$$
In these formulas lower and upper bounds on $U$ and $R$ would give two-sided linear growth for $q$. We will propagate such bounds using smallness of $F$, without assuming any a priori tail decay rate for $P$.

On $[0,1]$ Jensen gives $P(y)\ge e^{-y}$. Thus (3) gives $|\log(U(y)/U(0))|\le\epsilon$ there. On $[0,2]$ all positive moments in the denominator of $R$ are bounded uniformly below: choose a fixed large cutoff $b$ so $\int_{\beta>b}\beta\,d\mu\le1/4$ using $M_{5/2}(0)$; at least half of the first moment lies in $[1/4,b]$. This observation will give control just beyond the observed interval.

\newpage

## 5. A continuation estimate with the right weight

For $Y\ge2$ suppose provisionally that $P(x)\le K_0/(1+x)$ for $0\le x\le Y$, where $K_0$ is fixed. We claim
$$
 |F(Y)|\le K Y^{-9/2} e^{-cL/Y}, \tag{4}
$$
with $c>0$ and constants depending at most on $K_0$. For complex $z$ with $x=\Re z$ in $[0,3Y]$, splitting off the factor $e^{-\beta x/3}$ and using Section 4 for $x\le1$ gives
$$
 |M_j(z)|\le K(1+x)^{-1-j},\qquad j=0,1,3/2,5/2 .
$$
Thus $|F(z)|\le K(1+x)^{-9/2}$. To use this without loss near the imaginary axis consider the domain
$$
 |z|<3Y,\qquad \Re w(z)>0,\qquad
 w(z)=z+z^2/(12Y).
$$
There $x>0$ and $|z|^2<12Yx+2x^2\le18Yx$. Consequently
$$
 H(z)=F(z)(1+z)^9/(K_1Y^{9/2})
$$
has modulus at most one, with $K_1$ chosen sufficiently large. On the slit $w(z)\in[1/4,1/2]$, which lies on the observed real interval by the formula for the imaginary part of $w$, its modulus is at most $\epsilon$ after increasing $K_1$.

The factor $(1+z)^9$ is useful here. If one continued only an unweighted bound on $F$, dividing by the two small moments in $R$ at the prediction level could lose a power of $Y$. We give a direct barrier for $H$ on this curved domain.

\newpage

## 6. The slit barrier

Use the harmonic function off the slit
$$
 b(z)=\int_{1/4}^{1/2}
 \left(\log\left|\frac{w+t}{w-t}\right|-
                 \frac{2t\Re w}{4Y^2}\right)\,dt .
$$
It vanishes for $\Re w=0$. On $|z|=3Y$ one has $|w|\ge 9Y/4$, hence $|w-t|\ge 2Y$. The inequality
$$
 \log\left|\frac{w+t}{w-t}\right|
 =\tfrac12\log\left(1+\frac{4t\Re w}{|w-t|^2}\right)
 \le\frac{2t\Re w}{|w-t|^2}
$$
shows $b\le0$ there. On the slit $b$ is continuous and bounded above by an absolute $B>0$, since the logarithmic singularity is integrable, including at the ends. On the real segment $1\le x\le Y$, $1\le w(x)\le13Y/12$. The logarithm is at least $2t/w(x)$, so $b(x)\ge c_1/Y$.

Apply the maximum principle to $\log |H|+L b/B$. All boundary upper limits are nonpositive. Evaluation at $Y$ proves (4). Taking $Y=2$ with a trivial provisional bound and evaluating throughout $[1,2]$ also gives $|F(x)|\le K e^{-c_2 L}$ on that interval. Section 4 supplies the denominator bounds there. Since $P\ge e^{-x}$, integrating (3) then gives
$$
 \sup_{[0,2]}\left(|R-p|+
   |\log(U/U(0))|\right)\le K e^{-c_3 L}
$$
for some $c_3>0$. This proof is a direct application of analytic continuation to the nonlinear residual, not an invocation of a fixed-distance theorem for pressure data.

\newpage

## 7. Extending the pressure bounds

Continue from the base while
$$
 |R-p|\le1/2,\qquad
 |\log(U/U(0))|\le1 .
$$
For small enough $\epsilon$ these hold strictly up through 2. Throughout such an interval (3) bounds $q'$ above and below by absolute positive constants. Hence
$$
 q\asymp 1+y,\qquad M_1=q'/q^2,\qquad
 A=U q^{-p},\qquad M_1 A\asymp (1+y)^{-9/2}.
$$
The provisional estimate in Section 5 is therefore available with one fixed $K_0$ at every point $y\ge2$ of the interval. Dividing (4) gives
$$
 |R(y)-p|\le K e^{-cL/y}.
$$
Integrating the last identity of (3) yields
$$
 |\log(U(y)/U(0))|
 \le K e^{-c_3L}+K\int_{L/y}^\infty e^{-cv}\frac{dv}{v}.
$$
Choose a sufficiently small fixed $b\in(0,1)$ so both right sides are strictly below the stopping tolerances for $2\le y\le bL$ when $L$ is sufficiently large. Continuity precludes a first exit there.

We have proved, uniformly over the allowed measures,
$$
 q(y)\asymp1+y,\qquad q'(y)\asymp1
                 \quad(0\le y\le bL). \tag{5}
$$
Both stopping errors in fact tend to zero uniformly up to any $Y=o(L)$. Pressure is decreasing, so $P(L)\le P(bL)\le K/L$. This proves the finite limsup in Section 2.

The estimates so far only keep pressure within fixed factors of the reference. To identify its relative value we must relate the two moments again; otherwise an unknown integration constant in $U$ could persist.

\newpage

## 8. Pressure as the independent variable

Write $y(q)$ for the inverse of $q(y)=1/P(y)$ and put
$$
 Q=q(bL),\quad
 d=(U(0)/\Gamma(p))^{2/3},\qquad
 w(q)=q'(y(q))/d .
$$
Both $d$ and $w$ are bounded above and below by positive constants on the ranges under consideration. Differentiate (2) to obtain
$$
 -P'(y)=\frac1{\Gamma(3/2)}\int_y^\infty
             (z-y)^{1/2}[-A'(z)]\,dz .
$$
For $1\le q<Q$ split this at $bL$ and use $z=y(qv)$ on the first part. Then $z-y(q)=(q/d)\int_1^v w(qr)^{-1}dr$ and
$-dA=R(z)U(z)(qv)^{-p}dv/v$. Substitution gives
$$
 w(q)=\frac{15}4\int_1^{Q/q}
 v^{-7/2}\rho(qv)
 \left(\int_1^v\frac{dr}{w(qr)}\right)^{1/2}dv+\mathcal T(q) , \tag{6}
$$
where $\rho(qv)=R(z)U(z)/(p U(0))$ with $z=y(qv)$. By Hölder's inequality, the tail has
$$
 0\le\mathcal T(q)\le
 K q^2 A(bL)^{2/3}P(y(q))^{1/3}
 \le K(q/Q)^{5/3}.
$$
Indeed the mass of $-A'(z)dz$ beyond $bL$ is $A(bL)$, and its $3/2$ moment about $y(q)$ is at most $\Gamma(p)P(y(q))$.

The power $1/2$ on the inner integral of (6) provides a strict contraction of logarithmic oscillations. The kernel is normalized since $(15/4)\int_1^\infty v^{-7/2}\sqrt{v-1}\,dv=1$.

\newpage

## 9. Stability and exact identification

Let $m$ and $M$ be the infimum and supremum of all subsequential limits of $w(q)$ as $\epsilon\to0$, the measure ranges over the feasible class and $1\le q=o(L)$. By (5), $0<m\le M<\infty$. Along any such sequence and for fixed $v>1$, all the values $w(qr)$ for $1\le r\le v$ are eventually in $[m-o(1),M+o(1)]$. Otherwise one could choose a violating sequence of $r$ and extract another limit. Also $\rho(qv)\to1$ since $y(qv)=o(L)$.

In (6) the tail tends to zero, $Q/q\to\infty$, and the integrand extended by zero is bounded by a constant times $v^{-7/2}\sqrt{v-1}$. The normalization and the preceding bounds imply
$$
 m\ge M^{-1/2},\qquad M\le m^{-1/2}.
$$
It follows that $m=M=1$. At $q=1$ we have $w(1)=1/d$ by the mean constraint. Thus $d\to1$, and (5) gives $q'(y)\to1$ uniformly on every $[0,Y_\epsilon]$ with $Y_\epsilon=o(L)$. Integration from zero proves the first assertion in Section 2.

If the diagnostic ratio is exactly $5/2$ throughout the observed interval, take the same measure for arbitrarily small tolerances. At each fixed potential we get $P(y)=1/(1+y)$. Uniqueness of Laplace transforms gives the exponential law for $\mu$ and the reference energy profile. This is uniqueness within the class in Section 1.

We now build distinct positive mixtures for noisy data. The challenge is to keep the **ratio** exponentially accurate, even though the individual transforms may have far larger errors.

\newpage

## 10. A positive family with a flat transform defect

For $s>0$ seek a real function $m$ satisfying
$$
 \tfrac12\le m(x)\le\tfrac32,\qquad m(x)\to m_\infty>0,
 \qquad F_0(s)=\int_0^\infty e^{-sx}m(x)\,dx ,
$$
and the nonlinear identity
$$
 B_0(s):=\int_0^\infty x^{3/2} e^{-sx}m(x)\,dx
    =\Gamma(p)F_0(s)^p+\eta s^{-3}e^{-1/s} \tag{7}
$$
for a small nonzero real $\eta$. These are auxiliary transforms, not yet normalized pressures. The last term is smaller than every power at the origin.

Use the Bessel function of the first kind and set
$$
 H(x)=x^{-1/2}J_2(2\sqrt x).
$$
Then $H(0)=H(\infty)=0$ by continuous limits, and $H'\in L^1(0,\infty)$. Indeed $H(x)=\sqrt x/2+O(x^{3/2})$ at zero by the series. The large-argument bounds for $J_2,J'_2$ are $O(z^{-1/2})$ for positive argument $z\to\infty$, so $H'=O(x^{-5/4})$ there. See [5].

The needed inverse is elementary:
$$
 x^{3/2}H(x)=\sum_{j=0}^\infty\frac{(-1)^j x^{j+2}}{j!(j+2)!},
 \qquad
 \int_0^\infty e^{-sx}x^{3/2}H(x)\,dx=s^{-3}e^{-1/s}.
$$
Termwise integration is justified even with absolute values for each $s>0$. We will use an inverse-function argument to implement this signed forcing with a strictly positive $m$.

\newpage

## 11. A convolution equation

Work in real $L^1(0,\infty)$, with additive convolution on the half-line. For $\|b\|_1<1/2$ define
$$
 m(x)=1+\int_0^x b(t)\,dt,\qquad
 N(b)=\sum_{j\ge1}\binom{p}{j} b^{*j}.
$$
The series is analytic by the convolution norm bound, with derivative $p$ times the identity at zero. For the ordinary Laplace transform (hat),
$$
 F_0(s)=\frac{1+\widehat b(s)}s,\qquad
 1+\widehat {N(b)}(s)=(1+\widehat b(s))^p .
$$
Thus (7) follows if
$$
 m(x)=1+\int_0^x(1-t/x)^{p-1} N(b)(t)\,dt+\eta H(x) . \tag{8}
$$
Indeed multiply by $x^{p-1}$ and take the Laplace transform. In particular no fractional power of a signed measure is needed.

Differentiating (8) gives
$$
 b-J N(b)=\eta H',\qquad
 (J f)(x)=\tfrac32\int_0^1 r\sqrt{1-r}\,f(rx)\,dr .
$$
This linear operator has $L^1$ norm at most one by a change of variables. The differentiation can equivalently be verified by integrating $J f$ from zero to $x$ and switching the integrals: the resulting kernel is $(1-t/x)^{3/2}$. Hence a solution of the derivative equation recovers (8) with the correct constant.

It remains to show that $I-pJ$ is invertible. The norm estimate alone does not suffice since $p>1$.

\newpage

## 12. Invertibility in log coordinates

Under the isometry $f(x)\mapsto e^u f(e^u)$ from the half-line to $L^1(\mathbb R)$, $J$ becomes convolution with
$$
 K(t)=\tfrac32 e^{-t}\sqrt{1-e^{-t}}\,\mathbf1_{t>0}.
$$
It has mass one. With Fourier convention $e^{-i\xi t}$, its transform has strictly negative imaginary part for $\xi>0$. To see this write $\sqrt{1-r}=1-\sum_{j\ge1}c_j r^j$ with $c_j>0$ and $\sum c_j=1$. Then
$$
 -\Im\widehat K(\xi)=\tfrac32 \xi\left[
 \frac1{1+\xi^2}-\sum_{j\ge1}\frac{c_j}{(1+j)^2+\xi^2}
 \right]>0.
$$
The series is absolutely integrable before transformation. Negative frequencies follow by conjugation, and at zero $1-p\widehat K(0)=1-p\ne0$.

By the unitized $L^1(\mathbb R)$ Wiener lemma, $\delta_0-pK$ is convolution-invertible there. In detail, a character of the complex unitization either kills the $L^1$ ideal or restricts to a nonzero character $\chi$ there. In the latter case, applying $\chi$ to translations of one $f$ with $\chi(f)\ne0$ gives a continuous bounded group character after division by $\chi(f)$. The quotient is independent of $f$ by translating either factor in a convolution. It is therefore $e^{-i\xi t}$ for some real $\xi$. Integrating translations against an arbitrary $g\in L^1$ yields $\chi(g)=\widehat g(\xi)$. No character vanishes on the proposed element, proving invertibility by the standard character criterion for unital commutative Banach algebras. The inverse is real by uniqueness.

The Banach inverse function theorem now gives a solution $b$ of norm below $1/2$ for every sufficiently small real $\eta$. This proves (7) with the required bounds. For $\eta\ne0$ the resulting $m$ cannot be constant because $m(0)=1$.

\newpage

## 13. Converting the family into pressure profiles

Fix such a nonzero $\eta$. For a large dilation $l$ give an auxiliary inverse temperature $x$ density proportional to $e^{-x}m(l x)$ on $(0,\infty)$. Its mean is
$$
 d_l=-\frac{F_0'(1/l)}{l F_0(1/l)}\ \longrightarrow\ 1
$$
by dominated convergence in $x$. Use $\beta=x/d_l$ for the actual mixture. It has mean one and every positive moment finite. With $s=(1+y/d_l)/l$,
$$
 P_l(y)=\frac{F_0(s)}{F_0(1/l)},\qquad
 A_l(y)=\frac{B_0(s)}{(l d_l)^{3/2} F_0(1/l)} .
$$
The ratio is the logarithmic derivative of $B_0$ with respect to $F_0$, because both prefactors are constant in $y$.

Write $B_0=\Gamma(p)F_0^p(1+u)$. By the two-sided bounds on $m$, $F_0\asymp s^{-1}$ and $-F'_0\asymp s^{-2}$. Equation (7) gives
$$
 |u|\le K s^{-1/2}e^{-1/s},\qquad
 |u'|\le K s^{-5/2} e^{-1/s}\qquad(0<s<1).
$$
Consequently for small $s$
$$
 |R_l-p|=\left|\frac{F_0}{F_0'}\frac{u'}{1+u}\right|
 \le K s^{-3/2}e^{-1/s}.
$$
For any fixed $a>2$ set $l=aL$. Uniformly on $0\le y\le1$ we have $1/s\ge (a/2+o(1))L$. This beats the polynomial prefactor, giving $|R_l-p|\le e^{-L}=\epsilon$ for all sufficiently small $\epsilon$.

\newpage

## 14. A nonvanishing discrepancy

At the critical level $y=L$ the argument $s$ tends to $1/a$ instead of zero. Since $F_0(1/l)/l\to m_\infty$ by dominated convergence,
$$
 (1+L)P_l(L)\ \longrightarrow\ \frac{F_0(1/a)}{a m_\infty}.
$$
For some fixed $a>2$ this differs from one. Otherwise $sF_0(s)=m_\infty$ throughout $(0,1/2)$, hence on the whole positive axis by analyticity. Uniqueness of Laplace transforms and continuity force $m$ to be constant, contradicting Section 12. Choose one such $a$ once and for all. The profiles of Section 13 are feasible for every sufficiently small tolerance, proving the positive liminf in Section 2.

The same argument at $y=\lambda L$ for any fixed $\lambda>0$ gives possible limit ratios
$$
 \frac{(\lambda/a) F_0(\lambda/a)}{m_\infty}\qquad(a>2),
$$
at least one different from one. The finite upper bound at this level also follows from Section 7, using (5) below $bL$ and monotonicity above it. In particular uniform recovery over $[0,Y_\epsilon]$ holds **if and only if** $Y_\epsilon=o(L)$: otherwise some subsequence includes $[0,\lambda L]$ for fixed positive $\lambda$.

These constructed profiles need not be extremal. The proof uses a local inverse theorem around a nearly constant mixing density before applying the exponential cutoff, and a nonsharp continuation bound on the upper side. Neither identifies the largest attainable discrepancy at a fixed fraction of $L$. Also, the normalization changes with $L$, so taking an arbitrary fixed profile and sending the tolerance to zero would miss the obstruction.

\newpage

## 15. A finite, independently checkable mixture

Set $\epsilon=10^{-7}$. The decimal seeds for the six components are below. Normalize the second column of numbers to sum to one, then divide all inverse temperatures by their mean under the normalized weights. The seeds are interpreted as **exact decimals** before these operations.

$$
\begin{array}{c|ll}
 &\text{inverse temperature}&\text{pressure weight}\\\hline
 1&0.1812613271911207&0.3796723185845022\\
 2&0.9088678067583507&0.4038872616788455\\
 3&2.207639251333033&0.17737550655462528\\
 4&4.191193321745072&0.03613709940475181\\
 5&7.114522273964289&0.0028768588500679717\\
 6&11.65314942313249&0.00005095492720724114
\end{array}
$$

The certificate in **mixture.py** gives
$$
 \sup_{[0,1]}|R-p|<5.48\cdot10^{-8},
 \qquad 0.34997<(1+L)P(L)<0.34998 .
$$
Thus $\Delta_{10^{-7}}(7\log10)>0.65002$. No asymptotic claim rests on this number.

For normalized pairs $(\beta_i,w_i)$ the residual of Section 4 is the sum of 36 terms
$$
 w_iw_j\,\beta_j^{3/2}(\beta_j-p\beta_i)
             \exp[-(\beta_i+\beta_j)y].
$$
The signs matter. Expanding before taking absolute values preserves the cancellation across the terms. The weights were found by numerical fitting at selected points; that fitting is not needed to verify the example.

\newpage

## 16. Interval and transform checks

Use 256 equal cells of radius $r=1/512$ with centers $t$. For a cell write
$F(t+h)=\sum_i a_i e^{-b_i h}$ using the signed terms of Section 15, absorbing the central exponential in $a_i$. For $|h|\le r$ we have
$$
 |F(t+h)|\le
 \sum_{k=0}^7 \left|\sum_i a_i b_i^k\right|\frac{r^k}{k!}
 +\sum_i |a_i|\frac{(b_i r)^8}{8!}e^{b_i r}.
$$
Divide by $M_1(t+r)A(t+r)$ using monotonicity. The code uses rational normalization and 220-bit Arb balls. Its largest cell bound is about $5.47668\cdot10^{-8}$. At zero alone the absolute error exceeds $5\cdot10^{-8}$, a negative control on overoptimistic tolerances.

The independent program **moments.py** integrates the velocity profile in energy coordinates at $0,1/2,1,7\log 10$. It compares the pressure and the diagnostic ratio against evaluation by tilted inverse-temperature moments, obtaining for example
$$
 R(1/2)\simeq 2.50000001221714,\qquad
 (1+7\log10)P(7\log10)\simeq0.34997644884314 .
$$
It also numerically integrates the Bessel forcing transform of Section 10 and checks the multiplier of Section 12 by comparison with the beta integral at four nonzero frequencies. These tests do not replace the identities or the inverse theorem.

Only the six-component finite example invokes a numerical certificate. The analytic lower construction is existential: its small radius of invertibility need not cover the numerical tolerance in Section 15. Conversely the finite example alone has no implication for the limit in (1).

\newpage

## 17. Background, scope and sources

[1] G. D. Fleishman and A. A. Kuznetsov, [Theory of gyroresonance and free-free emissions from non-Maxwellian quasi-steady-state electron distributions](https://arxiv.org/abs/1312.2111), [ApJ 781, 77](https://doi.org/10.1088/0004-637X/781/2/77), especially the free-free source function in Eq. (48).

[2] V. Edmonds, [The Diagnostic Disagreement and the Closure Failure of the Quiet-Sun Corona Are the Same Relative Entropy](https://arxiv.org/abs/2604.23752v2), Sections 2 and 6. The paper asks about physical generation of a tail. Our question instead assumes a stationary mixture and asks how predictable pressure remains from ideal ratio readings.

[3] L. Barbieri, L. Casetti, A. Verdini and S. Landi, [Temperature inversion in a gravitationally bound plasma: Case of the solar corona](https://arxiv.org/abs/2309.15772v2), for the velocity-filtration setting. We prescribe the potential cost as a coordinate. We do not infer the potential profile, impose a self-consistent field or include a loss cone.

[4] H. J. Brown and Y. Grabovsky, [On feasibility of extrapolation of completely monotone functions](https://arxiv.org/abs/2401.15178v2), particularly the direct function comparison in Section 2. Here the observations constrain a nonlinear combination of moments and the extrapolation point moves with the error tolerance.

[5] NIST Digital Library of Mathematical Functions, [§10.2](https://dlmf.nist.gov/10.2) and [§10.17](https://dlmf.nist.gov/10.17), for Bessel series and the large-argument estimates.

We found no determination of the critical relative error in (1) in the sources checked. This is a report of a limited search, not a priority claim. The model concerns identifiability with a particular pair of ideal local diagnostics; it makes no inference that a particular observed corona has the reference distribution.
