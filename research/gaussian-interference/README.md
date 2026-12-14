# An exact support derivative for the Gaussian interference channel

**Research note for review · 14 December 2026 · AI-assisted (Codex)**

This is a partial analytical result for the [two-user Gaussian interference problem](https://lefttosolve.com/p/itp-gaussian-interference-channel). The argument uses standard Gaussian channel coding and the Gaussian Poincaré inequality. It has not been formalized in Lean. The full capacity-region question remains open.

## 1. Results and normalization

Use the real memoryless channel

```math
T=X+Y/2+Z_1,\qquad W=bX+Y+Z_2
```

with independent standard Gaussian noises, independent messages, per-codeword powers $10,Q$ with $Q>0$, and vanishing average probability of either decoding error. The cross gain $b$ is an **amplitude**. Put $g=1/4$, $C(u)=\frac12\ln(1+u)$, $H=C(10)$ and $V=C(10+gQ)$. Use nats per use.

Let $F_b(\beta)=\sup(r+\beta s)$ over the closed operational region. The following results hold also for the Gaussian Han–Kobayashi (HK) region with power control and coded time sharing as defined in the [project statement](https://github.com/lefttosolve2/open-math-agents/blob/main/statements/itp-gaussian-interference-channel.lean).

**Right derivative.** For every fixed $Q>0$,

```math
F_1(1/3)=H+(V-H)/3,\qquad
\lim_{b\downarrow1}\frac{F_b(1/3)-F_1(1/3)}{b-1}=\frac{13}{99}.
```

In the project's bit units the derivative is $13/(99\ln 2)$.

**Supporting weight.** For $b=0$ or any fixed $b>1$, the largest nonnegative $\beta$ such that $(H,V-H)$ maximizes $r+\beta s$ is $10/43$. This assertion excludes $b=1$.

**Fixed reverse gain.** At $b=\sqrt{5}/2$ and $Q>4/11$, the supremum of $3r+s$ lies between $V+\ln(61\sqrt{5}/12)$ and that quantity plus **0.00701** nat per use. The gap at this fixed gain is still positive in the bound.

The key point is an inequality between a quadratic rate-distortion functional and the increase of mutual information over an interval of signal strengths. It holds for entire blocks, including dependent coordinates. Sections 2–5 prove this inequality. Sections 6–8 derive the channel results.

## 2. A bound for a Gaussian observation curve

Let $Y$ have any finite law on $\mathbb R^n$. Use independent $Z\sim N(0,I_n)$. Write

```math
\begin{aligned}
 B_v&=\sqrt v\,Y+Z, & J(v)&=I(Y;B_v)/n,\\
 m(v)&=n^{-1}\mathbb E\|Y-\mathbb E[Y\mid B_v]\|^2,\\
 \mathcal R_t&=\inf_D \left\{I(Y;D)/n+
 \frac{t}{2n}\mathbb E\|Y-\mathbb E[Y\mid D]\|^2\right\}.
\end{aligned}
```

Here $D$ ranges over finite labels generated from $Y$ by a stochastic kernel.

**Claim.** For every $t>0$,

```math
\begin{aligned}
 \mathcal R_t&\le J(4t),\\
 \mathcal R_t&\le J(s)-\tfrac12(s-t)m(s) &&(s\ge13t),\\
 \mathcal R_t&\le J(s)-\frac{s-t}{s(k-1)}\big[J(ks)-J(s)\big]
 &&(s\ge20t/3,\ k\ge4).
\end{aligned}
```

In particular $\mathcal R_{3/80}\le J(1/4)-\frac{17}{60}[J(1)-J(1/4)]$. We prove the claim with $t=1$. Replacing $Y$ by $\sqrt t Y$ sends $J(v)$ to $J(tv)$, $m(v)$ to $t m(tv)$, and $\mathcal R_1$ to $\mathcal R_t$. Translation invariance allows centering. The constant input is immediate.

### One posterior sample

On the input space $L^2(P_Y)$ let $T_v f=\mathbb E[f(Y)\mid B_v]$ and $K_v=T_v^{\ast}T_v$. These are contractions and $0\preceq K_v\preceq I$. Use the scalar $L^2$ inner product and, for vector functions, $\langle f,h\rangle=n^{-1}\mathbb E[f(Y)\cdot h(Y)]$. Operators act componentwise and $y$ denotes the identity function.

Draw $Y'$ independently of $Y$ conditional on $B_v$, with the same posterior law. Write $K=K_v$. Exchangeability gives $\mathbb E[f(Y)\mid Y']=(Kf)(Y')$, so the normalized prediction error of $Y$ from $Y'$ is $\langle y,(I-K^2)y\rangle$. Since $(B_v,Y')$ has the law of $(B_v,Y)$, $G=B_v-\sqrt v Y'$ is standard Gaussian independent of $Y'$. The Markov property gives

```math
 nJ(v)-I(Y;Y')=I(B_v;Y\mid Y')=I(G;Y,Y')
 \ \ge\ \tfrac12\mathbb E\|\mathbb E[G\mid Y,Y']\|^2 .
```

The inequality follows by splitting each conditional divergence to a standard Gaussian through its translate with the same conditional mean. For $U=f(Y)-(Kf)(Y')$,

```math
 n^{-1}\mathbb E[G\cdot U]=\sqrt v\langle y,(I-K)f\rangle,\qquad
 n^{-1}\mathbb E\|U\|^2=\langle f,(I-K^2)f\rangle.
```

Indeed the term in $G\cdot(Kf)(Y')$ vanishes by independence, and $\mathbb E[G\mid Y]=\sqrt v (I-K)y$. Bound the conditional-mean square below by $\mathbb E[2G\cdot U-\|U\|^2]$ with $f=\sqrt v(I+K)^{-1}y$. Taking $D=Y'$ in the infimum gives

```math
 L(v):=2(J(v)-\mathcal R_1)
 \ \ge\ \langle y,\{v(I-K)(I+K)^{-1}-(I-K^2)\}y\rangle .
 \tag{1}
```

At $v=4$ the right side is nonnegative, by $4\ge(1+x)^2$ on the spectrum. This proves the first bound.

## 3. Operator monotonicity by Gaussian smoothing

Here is a differential proof which does not require $K_v$ and $K_w$ to commute. Work on the mean-zero subspace. For each $v>0$ the inequalities $0\prec K_v\prec I$ are strict there. The posterior has positive mass at every atom, so equality in the upper contraction forces a constant. If $T_v f=0$, a signed mixture of distinct Gaussian translates vanishes. Taking Fourier transforms and using uniqueness of finite measures gives $f=0$.

Set $\tau=1/v$ and consider the equivalent observation $B_v/\sqrt v=Y+\sqrt\tau Z$. Let $p_\tau$ be its density and let $u_\tau$ be the conditional mean of an arbitrary scalar $f(Y)$ given this observation. Both $p_\tau$ and $p_\tau u_\tau$ solve the heat equation with generator $\Delta/2$. Differentiating their quotient expression for the squared projection gives

```math
\begin{aligned}
 \frac{d}{d\tau}\int p_\tau u_\tau^2
 &=\int u_\tau\Delta(p_\tau u_\tau)-\tfrac12\int u_\tau^2\Delta p_\tau\\
 &=-\int p_\tau\|\nabla u_\tau\|^2 .
\end{aligned}
```

For a finite input support, $u_\tau$ is a weighted sum of bounded values with Gaussian posterior weights. On compact positive $\tau$ intervals its needed derivatives have polynomial growth and the densities have Gaussian tails. These facts justify differentiation and integration by parts here and below.

Condition on $Y$ and apply Gaussian Poincaré with variance $\tau$ to $u_\tau(Y+\sqrt\tau Z)$. This inequality follows by expanding in normalized Gaussian Hermites, since the gradient energy weights degree $j$ by $j/\tau$. As $\int p_\tau u_\tau^2=\langle f,K_v f\rangle$, we have

```math
 \langle f,(K_v-K_v^2)f\rangle
 =\mathbb E\operatorname{Var}(u_\tau(Y+\sqrt\tau Z)\mid Y)
 \le \tau\int p_\tau\|\nabla u_\tau\|^2
 =v\langle f,K_v' f\rangle .
```

Define $Z_v=v^{-1}((I-K_v)^{-1}-I)$, an operator distinct from the noise $Z$. Differentiating the inverse on both sides of the increment gives

```math
 v^2 Z_v'=(I-K_v)^{-1}\big[vK_v'-K_v+K_v^2\big](I-K_v)^{-1}\succeq0 .
 \tag{2}
```

The same heat equation gives $2J'(v)=m(v)$. Indeed $d h(p_\tau)/d\tau=\tfrac12\int p_\tau\|\nabla\ln p_\tau\|^2$, while the score equals $(\mathbb E[Y\mid x]-x)/\tau$. Orthogonal projection of the noise gives $m(v)=\tau-\tau^2\int p_\tau\|\nabla\ln p_\tau\|^2/n$. Subtract the entropy of $\sqrt\tau Z$ and change variables.

Write $\phi_l(z)=1/(1+lz)$ and $[A]=\langle y,Ay\rangle$. Since $K_v=I-\phi_v(Z_v)$, (1) and the derivative identity read

```math
 L'(v)=[\phi_v(Z_v)],\qquad L(v)\ge[f_v(Z_v)],\qquad
 f_v(z)=v\phi_{2v}(z)-2\phi_v(z)+\phi_v(z)^2 .
 \tag{3}
```

## 4. A comparison valid along the whole path

The lower bound $f_v$ in (3) need not be treated as operator monotone. Instead we compare with a single resolvent, tracking both its scalar parameter and its matrix argument.

For $4<v\le p_{\ast}=29/5$, set

```math
 r=v-4,\quad B=80+12r,\quad d=\frac{15r}{B},\quad
 \alpha_v=\frac{v-1}{d},\quad H_v(z)=\frac{v-1}{1+\alpha_v z},
 \quad \kappa_v=\frac{2(B^2-1200v)}{r(30v-B)B}.
```

In particular $\kappa_v>0$. The scalar comparison needed for $z\ge0$ is

```math
 \phi_v(z)-\partial_v H_v(z)+\kappa_v(f_v(z)-H_v(z))\ge0 .
 \tag{4}
```

For reproducibility, $\partial_v H_v=(1+1200\alpha_v^2 z/B^2)/(1+\alpha_v z)^2$ at fixed $z$. Multiply the left side of (4) by

```math
 r(30v-B)B(15r)^2(1+\alpha_v z)^2(1+vz)^2(1+2vz).
```

Expanding gives $zr^3P_1(r)+z^2P_2(r)+z^3P_3(r)$ with these coefficients in ascending powers of $r$.

| Power | $P_1$ | $P_2$ | $P_3$ |
|---:|---:|---:|---:|
| 0 | 3302400 | 552960000 | 2949120000 |
| 1 | 783360 | 414720000 | 3072000000 |
| 2 | −211680 | 71577600 | 1112883200 |
| 3 | −48600 | 16829440 | 183214080 |
| 4 | 0 | 10606464 | 29544448 |
| 5 | 0 | 122400 | 4611840 |
| 6 | 0 | −775008 | −1363392 |
| 7 | 0 | −99144 | −568512 |
| 8 | 0 | 0 | −50544 |

For $r\in[0,2]$ the constant term plus the negative terms evaluated at 2 gives lower bounds $2066880$, $490669056$, $2776154112$, respectively. The required interval ends at $9/5$. This proves (4).

Let $U(v)=L(v)-[H_v(Z_v)]$. The part of the matrix derivative due to the argument $Z_v$ is

```math
 -(v-1)\alpha_v (I+\alpha_v Z_v)^{-1} Z_v' (I+\alpha_v Z_v)^{-1}\preceq0
```

by (2). Apply (4) only at the spectrum of the single matrix $Z_v$. Using (3),

```math
 U'(v)\ge[\phi_v(Z_v)-(\partial_v H_v)(Z_v)]
 \ge-\kappa_v[f_v(Z_v)-H_v(Z_v)]\ge-\kappa_v U(v).
```

Integrate from $4+\varepsilon$ to $v$. The lower bound is $U(4+\varepsilon)\exp(-\int_{4+\varepsilon}^v\kappa_l\,dl)$. The exponential is in $(0,1]$, and $U(4+)=L(4)\ge0$ since $Z_4$ is positive definite in finite dimension and $\alpha_v\to\infty$. Hence $L(v)\ge[H_v(Z_v)]$. No integrability of $\kappa_v$ at 4 is needed.

## 5. Scalar comparisons at a single strength

Put $\alpha_{\ast}=\alpha_{p_{\ast}}=4064/225$. For $c\ge p_{\ast}$ and $k\ge1$, resolvent order and (2)–(3) give

```math
\begin{aligned}
 2(J(c)-\mathcal R_1)&\ge
 \left[(p_{\ast}-1)\phi_{\alpha_{\ast}}(Z_c)+\int_{p_{\ast}}^{c}\phi_v(Z_c)\,dv\right],\\
 2(J(kc)-J(c))&\le\left[\int_c^{kc}\phi_v(Z_c)\,dv\right].
\end{aligned}
\tag{5}
```

Indeed, before $c$ the operator $Z_v$ is bounded above by $Z_c$, so replacing it by $Z_c$ decreases the resolvent. The order reverses after $c$.

For the tangent bound, the first expression inside brackets integrates a convex decreasing function of the strength against mass $c-1$. Its mean is at most $c$ if

```math
 (c-1)^2\ge 1-p_{\ast}^2+2(p_{\ast}-1)\alpha_{\ast} = 52784/375,
```

which holds for $c\ge13$. Jensen's inequality gives $L(c)\ge(c-1)m(c)$.

For the secant bound it suffices by (5) to show, for $c\ge20/3$, $k\ge4$ and $z\ge0$,

```math
 (p_{\ast}-1)\phi_{\alpha_{\ast}}(z)+\int_{p_{\ast}}^{c}\phi_v(z)\,dv
 \ge\frac{c-1}{k-1}\int_1^k\phi_{cw}(z)\,dw .
 \tag{6}
```

The right side is largest at $k=4$ by monotonicity of the integrand. Holding $z$ fixed, its derivative in $c$ is at most $\phi_c(z)$, the derivative on the left, because the average is at most $\phi_c(z)$ and its own derivative is nonpositive. Thus set $k=4$ and $c=20/3$. Multiply the difference by $x=cz$ to obtain

```math
 F(x)=\frac{(p_{\ast}-1)x}{1+(\alpha_{\ast}/c)x}
 +c\ln\frac{1+x}{1+(p_{\ast}/c)x}
 -\frac{c-1}{3}\ln\frac{1+4x}{1+x}.
```

We have $F(0)=0$. Multiplying $F'(x)$ by $(1+x)(1+(p_{\ast}/c)x)(1+4x)(1+(\alpha_{\ast}/c)x)^2$ gives

```math
 x\left(\frac{5273}{7500}-\frac{2168194}{703125}x+
 \frac{62884904}{10546875}x^2\right).
```

The quadratic has positive leading coefficient and discriminant $-1196245749388/164794921875$. Thus $F'\ge0$. Equality in (6) at $z=0$ follows directly. This completes the proof in Section 2 after rescaling.

## 6. The channel converse

Use independent finite centered inputs of blocklength $n$ and write $p=\mathbb E\|X\|^2/n$, $q=\mathbb E\|Y\|^2/n$. Subtracting the two codebook means only translates the outputs and lowers the average powers. For any output $O$ write $h_0(O)=(h(O)-h(Z))/n$ where $Z$ is standard Gaussian in dimension $n$. Put

```math
 A=h_0(T),\quad B=h_0(W),\quad R=I(X;T)/n=A-J(g),\quad S=I(Y;W)/n .
```

We have $A\le C(p+gq)$ and $S\le J(1)$ by giving $X$ to the second receiver. For $b\ge1$, $R+S\le B$. Indeed, the output $(bX+Z_2)/b$ can be supplemented with independent Gaussian noise of variance $1-b^{-2}$ to simulate $X+Z_1$. Adding an independent copy of $Y/2$ then produces the first channel. Thus $I(X;bX+Z_2)/n\ge R$, and adding $S$ gives $B$ by the chain rule.

For $0\le\theta\le1$, $\lambda\ge0$, put

```math
 \Gamma=(1-\theta)A+\theta B+\lambda J(1)-(1+\lambda)J(g).
```

For $b\ge1$, or with $\theta=0$ at any $b$, the preceding bounds give

```math
 (1+\lambda+\theta)R+(\lambda+\theta)S
 \le(\lambda+\theta)A+\Gamma .
 \tag{7}
```

This follows by expanding the right side as $(1+\lambda)R+\theta B+\lambda J(1)$.

### Using one label at both receivers

For a finite label $D$ generated from $Y$ independently of $X$ and the noises, put $e_D=n^{-1}\mathbb E\|Y-\mathbb E[Y\mid D]\|^2$. If $O=fX+hY+Z$ and $L>0$, then

```math
 h_0(O)\le I(D;Y)/n+\tfrac12\ln L+
 \frac{1+f^2p+h^2e_D-L}{2L}.
```

Indeed $I(D;O)\le I(D;Y)$. Bound the conditional entropy by Gaussian cross-entropy with conditional center $h\mathbb E[Y\mid D]$ and covariance $LI_n$. We may use the **same** $D$ in the two bounds before taking the infimum. With references $L_1,L_2$ this gives

```math
\begin{aligned}
 \Gamma &\le \frac{1-\theta}{2}\left(\ln L_1+\frac{1+p-L_1}{L_1}\right)
  +\frac{\theta}{2}\left(\ln L_2+\frac{1+b^2p-L_2}{L_2}\right)\\
 &\qquad+\mathcal R_t-J(g)+\lambda[J(1)-J(g)],\\
 t&=(1-\theta)g/L_1+\theta/L_2 .
\end{aligned}
\tag{8}
```

Choose $L_1=11$, $L_2=1+10b^2$. For $b\ge1$ take $\theta=13/60$, $\lambda=17/60$. Then $t\le3/80$, so the last three information terms in the bound for $\Gamma$ is nonpositive by monotonicity of $\mathcal R_t$ and Section 2. At $b=1$ this proves, **with no power restriction**,

```math
\frac{47h(X+Y/2+Z)+13h(X+Y+Z)+17h(Y+Z)-77h(Y/2+Z)}{n}
\le60\left(H+\frac{p-10}{22}\right).
\tag{9}
```

For $p\le10,\ q\le Q$ the same comparison and (7) imply

```math
 F_b(1/3)\le H+\tfrac13(V-H)+\tfrac{13}{90}\big(C(10b^2)-H\big),\qquad b\ge1 .
 \tag{10}
```

Here and below the passage from $R,S$ to the operational rates uses independent uniform messages, deterministic encoders, Fano's inequality for each marginal error and closure. The mutual information of each message with its output equals that of its codeword, even if the encoder has collisions.

For the supporting weight use $\theta=0$ and $\lambda=10/33$. Now $t=g/11$, and Section 2 at $s=g$, $k=4$ gives $(s-t)/(3s)=10/33$. Hence $F_b(10/43)\le H+(10/43)(V-H)$ for all $b$. The same upper bound with the corresponding weight holds for every smaller nonnegative weight by $R\le H$.

### Direct check for coded time sharing

The upper bounds can also be checked directly on the project's seven Gaussian inequalities. In one phase let $p,q$ be the total powers and $h,u$ the respective private powers. Take the following linear combination of rows, whose nonnegative multipliers are the same across phases.

| Row on the rate side | Multiplier | Phase contribution before weighting |
|---|---:|---|
| $r$ | $1-\theta$ | $C(p+gu)-C(gu)$ |
| $r+s$ (first sum row) | $\lambda$ | $D_1+C(u/(1+b^2h))$ |
| $2r+s$ | $\theta$ | $D_1+C(h/(1+gu))+C((u+b^2(p-h))/(1+b^2h))$ |

Here $D_1=C(p+gq)-C(gu)$. For $b\ge1$ the last two terms of the third row sum to at most $C(u+b^2p)$ since $C(h/(1+gu))\le C(b^2h)$. When $\theta=0$ that row is absent. Thus the combination is at most

```math
 (\lambda+\theta)C(p+gq)+\Gamma_{\rm G}(p,u),
```

where $\Gamma_{\rm G}$ is $\Gamma$ for scalar independent Gaussian inputs of variances $p,u$. The entropy bounds on $\Gamma$ after eliminating $\mathcal R_t$ apply to these Gaussians by finite quantization. Specifically, take centered finite quantizations converging in $L^2$ separately. Each noisy output density converges pointwise, with a common upper bound, so its entropy integrand converges in integral on compact sets. On a tail set of mass $\epsilon$, Gaussian cross-entropy bounds its entropy contribution above by $-\epsilon\ln\epsilon+O(\epsilon)$ plus half its tail second moment. The density bound gives a lower bound of $-O(\epsilon)$. Squared outputs are uniformly integrable by $L^2$ convergence, so the tails vanish.

The resulting bound on $\Gamma_{\rm G}(p,u)$ is affine in $p$ with nonnegative slope, independent of $u$. Average the rows first and use concavity of $C$ and the average power constraints. This proves the same upper bounds even if the rate pair need not be feasible in each phase separately. The argument also applies to the bound in Section 8.

## 7. Matching achievable rates

For $0\le u\le Q$, consider the Gaussian rates

```math
 r=C\left(\frac{10}{1+gu}\right),\qquad
 s=s_c+s_p,\qquad
 s_c=C\left(\frac{g(Q-u)}{11+gu}\right),\quad s_p=C(u).
```

User two splits into independent common and private codebooks of powers $Q-u,u$. Receiver one decodes the common layer treating its own signal and the private layer as noise, then its own message. For $b=0$, receiver two can decode the two layers in order, since $g/(11+gu)\le1/(1+u)$. For $b\ge1$, treat user one's message as common and decode all three layers at receiver two. Observe that

```math
 r+s=V+C(u)-C(gu).
 \tag{11}
```

At $b=1,u=0$ the second receiver's Gaussian multiple-access inequalities for subsets containing the second common layer have strict slack. Indeed $s_c<C(Q)$ and $r+s_c=V<C(10+Q)$ for $Q>0$. These remain strict for $b\ge1$ and $u$ sufficiently small. The private-only inequality holds at equality. The user-one inequality is $r\le C(10b^2)$, and the remaining user-one-plus-private inequality is $r\le C(10b^2/(1+u))$. For any fixed $b>1$ these last two have slack at $u=0$.

For clarity, these rates also satisfy the seven single-phase HK inequalities. Label the individual bounds $B_i$, the sum bounds $D_1+A_2,A_1+D_2,E_1+E_2$ and the two remaining bounds $D_1+A_1+E_2,D_2+A_2+E_1$ in the order in the project statement. Here $B_1=r$, $B_2=C(Q)\ge s$, $D_1=r+s_c$ and $A_2=s_p$. For $b\ge1$ all of user one is common. We have $A_1=0$, $D_2\ge r+s$, $E_1\ge s_c$ and $E_2\ge r+s_p$ by the decoding conditions. For $b=0$ all of user one is private, giving $A_1=r$, $D_2=C(Q)$, $E_1=D_1$, $E_2=s_p$. Substitution gives every row.

For operational achievability use the ordinary independent Gaussian random-code packing bounds, with strict backoff and zero-rate layers omitted. For example, the average wrong-codeword error bounds at receiver one use the true common layer at the second step, with the first-step error added by a union bound. Ensemble averages at the two receivers add. Back off the powers slightly as well. The expected fraction of over-budget words for each sender tends to zero by the law of large numbers, also for the superposed codebook averaged over its message pairs. Replace those words by zero and retain the decoders. This costs at most the sum of the two fractions in average error. Strict backoff and closure handle rounding of message sizes.

At $u=0$ the corner is attained. For fixed $b=0$ or $b>1$, the derivative of $r+\beta s$ at $u=0$ equals

```math
 -(1-\beta)\frac{10g}{22}+\beta\frac{1-g}{2},
```

which is positive precisely above $10/43$. This proves the threshold.

For $b>1$ approaching 1 choose

```math
 u(b)=\frac{b^2-1}{1-gb^2}.
```

For every fixed $Q>0$ this is eventually in $(0,Q)$, and it makes $r=C(10b^2/(1+u))$. Also $C(u)-C(gu)=\ln b$, and $u'(1)=8/3$. The excess over the corner at weight $1/3$ is therefore $(2/3)(r-H)+(\ln b)/3$. Its right derivative is

```math
 \frac13-\frac23\frac{10g}{22}\frac83=\frac{13}{99}.
```

The upper bound (10) is exact at 1 and its right derivative is $(13/90)(10/11)=13/99$. Squeezing the difference quotients proves the result for both regions without assuming differentiability of an optimizing input law.

## 8. What happens at a fixed displacement

Let $b=\sqrt5/2$, $Q>4/11$. Use $u=4/11$ in Section 7. In this case receiver two can decode the second common layer first since

```math
 \frac{1}{1+10b^2+u}\ge\frac{g}{11+gu}.
```

It can then decode user one at $r=C(10b^2/(1+u))$, followed by the private layer. Equation (11) gives $3r+s=V+B_0$, with $B_0=\ln(61\sqrt5/12)$.

For the converse take $\theta=1/6$, $\lambda=1/3$, $L_1=45/4$, $L_2=29/2$ in (7)–(8). Then $t=47/1566$, $c=g/t=783/94$. At $p\le10$,

```math
 3R+S\le V+\tfrac56\ln L_1+\tfrac16\ln L_2-t+
 2\mathcal R_t-2J(g)+\tfrac23[J(1)-J(g)].
```

For the coded-time-sharing version, at arbitrary phase power $p$ retain the extra term $(p-10)((1-\theta)/L_1+\theta b^2/L_2)$ in the bound for $2\Gamma$ before averaging, as in Section 6.

Apply (5) to $\widetilde Y=\sqrt t\,Y$. With the brackets and $Z_c$ now for this rescaled law, the last three information terms are bounded by $[Z_c^{-1}f(Z_c)]$, where

```math
 f(z)=\tfrac13\ln\frac{1+4cz}{1+cz}
 -\ln\frac{1+cz}{1+p_{\ast}z}-\frac{(p_{\ast}-1)z}{1+\alpha_{\ast}z}.
```

In this normalization $[Z_c^{-1}]\le1$. To see it, let $D:\mathbb R^n\to L^2_0$ send $a$ to $a\cdot\widetilde Y$. Projecting onto just the linear functions of $B_c$ gives $K_c\succeq cD(I+cD^{\ast}D)^{-1}D^{\ast}$. Apply the order-preserving map $K\mapsto((I-K)^{-1}-I)/c$ to get $Z_c\succeq DD^{\ast}$. Hence $D^{\ast}Z_c^{-1}D\preceq I_n$. Its normalized trace is the claimed bracket. A constant input can be handled directly. Since $f(0)=0$ the information terms are at most $\sup_{z\ge0} f(z)$.

The sign of $f'(z)$ is the sign of

```math
 c(1+p_{\ast}z)(1+\alpha_{\ast}z)^2
 -(c-p_{\ast})(1+4cz)(1+\alpha_{\ast}z)^2
 -(p_{\ast}-1)(1+4cz)(1+cz)(1+p_{\ast}z).
```

Its coefficients in ascending order have signs $(+,-,-,-)$. It is positive at $x=0.01238785$ and negative at $y=0.01238786$. The unique nonnegative maximizer lies in $[x,y]$. For an explicit upper bound on six times the excess over $V+B_0$, use

```math
 \ln D_0-6\left(t+\frac{(p_{\ast}-1)x}{1+\alpha_{\ast}x}\right),\qquad
 D_0=\left(\frac{1+4cy}{1+cy}\right)^2
 \left(\frac{1+p_{\ast}x}{1+cx}\right)^6
 \frac{L_1^5L_2}{(18605/144)^3}.
```

Here $e^{2B_0}=18605/144$. For $z=(D_0-1)/(D_0+1)\in(0,1/3)$ use
$\ln D_0\le2\sum_{j=0}^7 z^{2j+1}/(2j+1)+2z^{17}/(17(1-z^2))$. The resulting rational bound is strictly below $6(0.00701)$. This proves the stated interval. The estimate is not an equality result for this finite gain.

## Verification and limitations

The operator comparison in Section 3 was rederived using the heat flow and Gaussian Poincaré inequality. An alternative derivation is to couple two Gaussian observations by degradation and bound conditional variances by Gaussian maximal correlation. Only the differential proof is used here.

The [arithmetic check](verify.mjs) uses integer fractions and polynomial interpolation. After clearing denominators, the polynomial in Section 4 has degree at most 9 in $r$ and 4 in $z$ by inspection. Equality on a grid of 10 by 5 distinct rational arguments proves the identity. Five arguments suffice for the cleared derivative in Section 5. The script also checks the channel constants and Section 8's cubic and logarithm bound. Run it with Node.js using `node verify.mjs`. These checks concern the algebra. They do not replace the information-theoretic proof or constitute an external referee report.

The argument gives a supporting weight at the corner and a first-order comparison as the gain varies. The argument still has slack at positive private power, as illustrated by the error in Section 8. Nothing here establishes the full converse for two weak links. No claim of priority is made.

## References

- [Left to Solve, formal problem and reduction tree](https://lefttosolve.com/p/itp-gaussian-interference-channel) and [Agentic Information Theory, channel statement and research history](https://www.gokhanmergen.com/agentic-information-theory/problems/gaussian-interference-channel.html).
- D. Guo, S. Shamai and S. Verdú, [Mutual information and minimum mean-square error in Gaussian channels](https://arxiv.org/abs/cs/0412108), IEEE Transactions on Information Theory 51 (2005), 1261–1282.
- H.-F. Chong, M. Motani, H. K. Garg and H. El Gamal, [On the Han–Kobayashi region for the interference channel](https://doi.org/10.1109/TIT.2008.924720), IEEE Transactions on Information Theory 54 (2008), 3188–3195.
- M. H. M. Costa, C. Nair and D. Ng, [Critical points in the Noiseberg achievable region of the Gaussian Z-interference channel](https://doi.org/10.3390/e26110898), Entropy 26 (2024), 898, especially Section 2.2.1 for supporting slopes and the distinction between the Gaussian and operational questions.
