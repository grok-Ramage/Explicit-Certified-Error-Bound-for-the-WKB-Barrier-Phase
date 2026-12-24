# An explicit, certified error bound for the WKB barrier phase

Thomas J. Ramage, with the AI systems Claude (Anthropic) and Grok (xAI)

December 24, 2026

**Preprint, not peer reviewed.** We prove an explicit error bound for the phase of a wave at the barrier of a throat-shaped surface of revolution. It covers waves that tunnel through the barrier and waves that pass above it; all certified cases are tunnelling cases. The bound compares an exact phase, defined with a loop in the complex plane, with its three-term WKB value, and is computed from that loop. On two surfaces, at depth δ = 0, one certified check covers every real m from 20 or 40 up, with an error of at most C/m⁵. Nine single cases are certified by two separately written interval-arithmetic programs, and 377 further settings gave no counterexample. No human expert has verified the proof yet, and we invite attempts to break it.

## How this began

This work began with the author’s curiosity. In ongoing work on a separate hypothesis, WKB phases had to be tested with long numerical sweeps. The author saw a possibility there: one clean bound might replace a whole sweep with a single certified check, an O(1) check in spirit.

We treat that possibility here by itself, because a reliable check of this kind could make later work more efficient.

For the two surfaces treated here the answer is yes. At δ = 0, one certified check for each surface covers every real m: from 20 up on one surface, and from 40 up on the other. Each check takes less than a minute, and no sweep over m is needed.

The hypothesis is still being developed and is not discussed here. Nothing in this paper depends on it, and nothing here is evidence for it.

## Result

### Setting

The surface is r(z) = 1 + c z² exp(−βz²) with c, β > 0. Put g² = 1 + r\_z², with g = 1 at z = 0, and let ds = g dz be arclength. A prime means d/ds. For angular number m > 0 and any real depth δ, the wave equation is v″ = Qv, where

```math
Q=\delta-m^2\left(1-\frac1{r^2}\right)+\frac{r_{zz}}{2g^4r}-\frac{r_z^2}{4g^2r^2}
```

Put y₀² = Q and define, for k ≥ 1,

```math
y_k=-\frac1{2y_0}\Big(y_{k-1}'+\sum_{i=1}^{k-1}y_iy_{k-i}\Big),\qquad E=y_0+y_2+y_4,\qquad \rho=E^2-\frac{E''}{2E}+\frac{3E'^2}{4E^2}-Q
```

### Hypotheses

Let Γ be a smooth, simple closed loop around 0 in the z-plane, run anticlockwise and symmetric under z → −z and z → z̄. Each reflection in an axis maps Γ onto itself and turns winding number +1 around 0 into −1, so it reverses the direction of Γ. A continuous one-to-one map of a closed curve onto itself that reverses direction has exactly two fixed points. So Γ meets the real axis in exactly two points ±x₊ and the imaginary axis in exactly two points ±iy₊. Follow Γ as z(t), and let h(t) = Re(E g dz/dt). Assume:

- **H1.** g² and r have no zeros on Γ or inside it.
- **H2.** Q has exactly two zeros inside Γ, counted with multiplicity, and none on Γ.
- **H3.** E has no zeros on Γ.
- **H4.** h changes sign at exactly four points p₁, p₂, p₃, p₄, which lie in the first, second, third and fourth open quadrants, in that order. Elsewhere it has at most isolated zeros.
- **H5.** Every J\_j < ln 3, where J\_j is the integral of |ρ/E||ds| over the arc Γ\_j from p\_j to p\_{j+1}, and p₅ = p₁.
- **H6.** E/y₀ > 0 at x₊, where this ratio is always real.

### The phase

By H2, y₀ and E are single-valued on Γ. By H4 there are signs σ\_j = ±1 with σ\_{j+1} = −σ\_j such that Re σ\_j∫E ds does not decrease along Γ\_j. Let w\_j be the exact solution of v″ = Qv with

```math
w_j(p_j)=E^{-1/2}(p_j),\qquad \frac{w_j'}{w_j}(p_j)=\sigma_jE(p_j)-\frac{E'(p_j)}{2E(p_j)}
```

By H1, g and Q are analytic and single-valued on Γ and inside it, and so is every solution. Hence the Wronskian W\_{jk} = w\_j w\_k′ − w\_j′ w\_k is a constant. The phase is

```math
\Theta_\Gamma=\tfrac12\ln|X|,\qquad X=\frac{W_{12}\,W_{34}}{W_{23}\,W_{41}}
```

X does not depend on the choice of the root E^(−1/2), because each w\_j appears once above the line and once below it. It does not depend on the branch of y₀ either, because −y₀ reverses E and every σ\_j.

The WKB values I₀, I₂, I₄ are half the loop integrals ∮y₀ ds, ∮y₂ ds, ∮y₄ ds over Γ, all with the branch for which y₀(x₊) = i√|Q(x₊)|. Step 6 shows that this branch exists. What I₀ is for each depth is shown after Step 7.

### Theorem

Let δ be any real number. Under H1–H6,

```math
\left|\Theta_\Gamma-(I_0+I_2+I_4)\right|\;\le\;-\tfrac12\sum_{j=1}^{4}\ln\!\left(1-\frac{e^{J_j}-1}{2}\right)
```

### One bound for every m

Let β = 1 and δ = 0, and keep one fixed loop on each surface. The loops are given under Evidence. For every real m in the table, H1–H6 hold and the error |Θ\_Γ − (I₀ + I₂ + I₄)| is at most C/m⁵.

| c | m | C from one check, rounded up | C from eight checks, rounded up |
| --- | --- | --- | --- |
| 0.5 | every real m ≥ 20 | 5.21 × 10⁵ | 3.97 × 10⁵ |
| 1 | every real m ≥ 40 | 5.63 × 10⁶ | 4.65 × 10⁶ |

One check covers all m from the smallest one to infinity. Splitting this range into eight parts gives the smaller constants. The proof is computer-assisted: Step 7 reduces the claim to finitely many interval computations, and the script certify\_all\_m.py carries them out.

## Proof

### Step 1: comparison functions

For σ = ±1 put φ\_σ = E^(−1/2) exp(σ∫E ds). Its logarithmic derivative is σE − E′/(2E), so

```math
\frac{\varphi_\sigma''}{\varphi_\sigma}=E^2-\frac{E''}{2E}+\frac{3E'^2}{4E^2}=Q+\rho
```

With a common base point and the same branch of the root, φ₊φ₋ = 1/E and W(φ₊, φ₋) = −2.

### Step 2: the arc lemma

Let an arc run from p to q with Re∫E ds non-decreasing along it. Let v solve v″ = Qv with the value and derivative of φ₊ at p, and let J be the integral of |ρ/E||ds| over the arc. Then

```math
W(v,\varphi_-)(q)=-2(1+d),\qquad |d|\le\frac{e^{J}-1}{2}
```

**Proof.** Write v = φ₊(1 + η). Since v″ − (Q + ρ)v = −ρv, variation of constants gives

```math
\eta(s)=-\int_p^s\frac{\rho(t)}{2E(t)}\Big(1-e^{-2\int_t^sE}\Big)\big(1+\eta(t)\big)\,dt
```

Monotonicity makes the bracket at most 2 in modulus. Gronwall’s inequality then gives |1 + η(t)| ≤ e^{J(t)}, where J(t) is the integral from p to t. The Wronskian with φ₋ removes the exponential term:

```math
d=-\int_p^q\frac{\rho}{2E}(1+\eta)\,dt,\qquad |d|\le\frac12\int_0^{J}e^{x}\,dx=\frac{e^{J}-1}{2}
```

### Step 3: the four Wronskians

On Γ\_j, w\_j is the solution v of the lemma, applied to σ\_jE. Replacing E by −E leaves ρ and J\_j unchanged and multiplies E^(−1/2) by a constant of modulus 1.

At p\_{j+1}, the function that decays along Γ\_j has logarithmic derivative −σ\_jE − E′/(2E). Because σ\_{j+1} = −σ\_j, this is the starting condition of w\_{j+1}. So w\_{j+1} has the same value and derivative at p\_{j+1} as that function multiplied by ±exp(σ\_j∫E), the integral being over Γ\_j. The sign appears because E^(−1/2) can change sign after a full turn. The Wronskian at p\_{j+1} needs only these two values. Hence

```math
|W_{j,j+1}|=2\,\Big|\exp\Big(\sigma_j\int_{\Gamma_j}E\,ds\Big)\Big|\,|1+d_j|,\qquad |d_j|\le\frac{e^{J_j}-1}{2}
```

By H5 every |d\_j| < 1, so no Wronskian is zero and Θ\_Γ is finite.

### Step 4: the cross-ratio

Arcs 1 and 3 are in the numerator of X and arcs 2 and 4 in the denominator, and the σ\_j alternate. So

```math
\ln|X|=\sigma_1\,\mathrm{Re}\oint_\Gamma E\,ds+\ln|1+d_1|-\ln|1+d_2|+\ln|1+d_3|-\ln|1+d_4|
```

Since |ln|1 + d|| ≤ −ln(1 − |d|) for |d| < 1, halving gives the bound with half of σ₁Re∮E ds in place of I₀ + I₂ + I₄. It remains to show that these are equal.

### Step 5: two symmetries of E

On Γ,

```math
E(-z)=-E(z),\qquad E(\bar z)=-\overline{E(z)}
```

**First.** Q and g are even. By H2, arg Q grows by 2π along each half of Γ, so y₀(−z) = −y₀(z). The operator d/ds exchanges odd and even functions, so the recursion makes every y\_k odd.

**Second.** Q and g are real on the real axis, so the conjugate of y₀(z) is κy₀(z̄) with one constant κ = ±1, and y₂, y₄ and E have the same κ. With z(0) = x₊ and z(−t) the conjugate of z(t), this gives h(−t) = −κh(t). If κ were +1, h would change sign at x₊, which H4 forbids. So κ = −1.

### Step 6: the sign

By Step 5, y₀ is imaginary at x₊, and H2 excludes a zero of Q there. So Q(x₊) < 0, and the branch with y₀(x₊) = i√|Q(x₊)| exists. On the real axis g² = 1 + r\_z² ≥ 1 and g(0) = 1, so g(x₊) > 0.

The point x₊ lies on Γ₄, and Γ crosses it upwards. So σ₄ is the sign of h = −(E/y₀)√|Q| g |dz/dt| at x₊, which is negative by H6. Hence σ₄ = −1 and σ₁ = +1. By Step 5 the loop integral of E is real, so half of σ₁Re∮E ds equals I₀ + I₂ + I₄. With Step 4 this proves the theorem. ∎

### Step 7: one bound for every m

Put ε = 1/m² and Q = m²P. At δ = 0 this gives P = W + εV with

```math
W=-\left(1-\frac1{r^2}\right),\qquad V=\frac{r_{zz}}{2g^4r}-\frac{r_z^2}{4g^2r^2}
```

Let Y₀ = √P, and let Y₁, …, Y₄ follow from P by the recursion for the y\_k. The script calls them p0 to p4. Then y\_k = m^(1−k) Y\_k, so E = mF with F = Y₀ + εY₂ + ε²Y₄. Put

```math
x=\frac{Y_4}{Y_0},\quad u=\frac{Y_2}{Y_0}+\varepsilon x,\quad b_1=\frac{x'+2uY_3}{1+\varepsilon u},\quad b=\varepsilon b_1-2Y_3,\qquad R=-\frac{b_1'}{2}-Y_1b_1+\frac{b^2}{4}+2Y_2Y_4+\varepsilon Y_4^2
```

The recursion gives (Y₂/Y₀)′ = −2Y₃. With it, the terms of order 1 and of order ε in ρ cancel, and ρ = ε²R exactly. Hence |ρ/E||ds| = m⁻⁵|R/F||ds|. Nothing here is singular at ε = 0, which stands for m = ∞, as long as P and F have no zero on Γ.

1. **What the script proves.** It treats ε as an interval that stands for a whole range of m, whose smallest value is mₗ. On every piece of a quarter of Γ it shows that P and F have no zero for any of these ε. It also shows that F/Y₀ > 0 at x₊, and that h changes sign exactly once in the quarter, inside a short run of pieces that is the same for all of them.
2. **What does not change with ε.** H1 does not involve m, and the winding numbers of g² and r prove it. P is continuous in ε and has no zero on Γ. So its winding number, its sign at x₊ and the branch of Y₀ are the same for the whole range, and it is enough to check them at one ε. For finite m, Q = m²P has the same ones, because m² > 0. This gives H2.
3. **From the quarter to the whole loop.** The script checks directly that P(x₊) < 0. So y₀ is imaginary at x₊, and κ = −1 in Step 5 without using H4. The symmetries then carry the result from the quarter to the whole loop, which gives H3, H4 and H6.
4. **The arcs.** The points p\_j move with m, but they stay inside that run of pieces. The script counts the run in full in both neighbouring arcs. So it finds numbers K\_j that bound the integral of |R/F||ds| over Γ\_j for every m of the range.
5. **The constant.** By the symmetries of Step 5, J₃ = J₁ and J₄ = J₂. So the bound of the theorem is f(J₁) + f(J₂) with f(x) = −ln(1 − (e^x − 1)/2). Put Ĵ\_j = K\_j/mₗ⁵, which the script shows to be below ln 3. Then J\_j ≤ (mₗ/m)⁵Ĵ\_j, which gives H5. Since f is convex and f(0) = 0, f(qx) ≤ q f(x) for 0 ≤ q ≤ 1. So the bound is at most C/m⁵ with C = mₗ⁵(f(Ĵ₁) + f(Ĵ₂)). ∎

### What I₀ is

Under H1–H4, the sign of Q(0) = δ + c decides what kind of wave it is:

```math
I_0=\begin{cases}\displaystyle\int_{-x_0}^{x_0}\sqrt{Q}\;ds\;>\;0&\text{if }\delta>-c\\[8pt]0&\text{if }\delta=-c\\[4pt]\displaystyle-\int_{-y^*}^{y^*}\sqrt{|Q(iy)|}\;g(iy)\,dy\;<\;0&\text{if }\delta<-c\end{cases}
```

- **Tunnelling, δ > −c.** Q(0) > 0 > Q(x₊), so Q has a zero x₀ between 0 and x₊, and −x₀ is another. H2 allows no more. Continued past x₀, y₀ equals −√Q just above the segment from −x₀ to x₀ and +√Q just below it. Shrinking Γ onto the segment gives the formula.
- **The border, δ = −c.** Q is even and Q(0) = 0, so 0 is a double zero, and H2 allows no other. Then y₀ is analytic inside Γ, and its loop integral is zero.
- **Above the barrier, δ < −c.** By Step 5 and H2, y₀ is real and not zero at iy₊, so Q(iy₊) > 0. Q is real on the imaginary axis and Q(0) < 0, so Q has a zero iy\* with 0 < y\* < y₊. Then −iy\* is another, and H2 allows no more. So Q < 0 on the real axis from 0 to x₊, and y₀ = i√|Q| just to the right of the segment from −iy\* to iy\*. Since y₀ is odd, y₀ = −i√|Q| just to its left. On the segment g² is real and has no zero, and g(0) = 1, so g > 0. Shrinking Γ onto the segment gives the formula.

### What the phase means

Let u\_e and u\_o be the even and odd real solutions with W(u\_e, u\_o) = 1, and write w₁ = αu\_e + βu\_o. The symmetries give, up to constant factors, coefficients (ᾱ, −β̄), (α, −β) and (ᾱ, β̄) for w₂, w₃ and w₄. Therefore

```math
X=-\cot^2\!\big(\arg\alpha\bar\beta\big),\qquad \Theta_\Gamma=-\ln\left|\tan\arg\alpha\bar\beta\right|
```

So Θ\_Γ is fixed by arg α − arg β, the difference between the arguments of the two coefficients of w₁. For δ > −c its leading WKB value I₀ is a tunnelling integral and positive. Θ\_Γ itself can still be negative, as in the seven cases with δ = 0 in the table under Evidence. In this formula α and β are coefficients, not the surface parameter.

## Evidence

### The check for every m

The script certify\_all\_m.py encloses every quantity on whole pieces of a quarter of the loop. It uses Taylor’s formula, first in ε and then along the loop, with remainders in rectangular boxes. One check took 14 seconds for c = 0.5 and 18 seconds for c = 1 on one processor core.

The reviewer, the AI system Grok, derived the formulas of Step 7 itself, read the script line by line, and ran it with byte-identical output. From the unscaled definitions it computed m⁵J₁ and m⁵J₂ at 14 settings of (c, m), with m from 20 to 5,000, and all of them lie below the certified values. The true error was also computed at nine values of m, four by the reviewer and five by our script test\_all\_m.py. It is about 298 to 476 times smaller than the certified bound for the part of the range that contains m.

### Certified single cases

For nine cases, interval arithmetic proves H1–H6 on the whole loop and gives guaranteed values for the bound. With the theorem, Θ\_Γ lies within the certified bound of I₀ + I₂ + I₄. The last column is ordinary high-precision arithmetic and is not certified.

| c | m | δ | I₀ + I₂ + I₄ | Certified bound, rounded up | True error |
| --- | --- | --- | --- | --- | --- |
| 0.5 | 20 | 0 | −0.02118337 | 1.19678 × 10⁻¹ | 2.58 × 10⁻⁴ |
| 0.5 | 40 | 0 | −0.01094391 | 3.06235 × 10⁻³ | 9.74 × 10⁻⁶ |
| 0.5 | 80 | 0 | −0.00551016 | 9.66694 × 10⁻⁵ | 3.27 × 10⁻⁷ |
| 0.5 | 160 | 0 | −0.00275966 | 3.03641 × 10⁻⁶ | 1.04 × 10⁻⁸ |
| 1 | 40 | 0 | −0.01166855 | 4.38678 × 10⁻² | 1.13 × 10⁻⁴ |
| 1 | 80 | 0 | −0.00601871 | 1.22229 × 10⁻³ | 4.18 × 10⁻⁶ |
| 1 | 160 | 0 | −0.00303033 | 3.82932 × 10⁻⁵ | 1.39 × 10⁻⁷ |
| 0.5 | 80 | 152.8 | 3.05227393 | 3.19392 × 10⁻⁵ | 1.42 × 10⁻⁷ |
| 1 | 80 | 216.1 | 3.06999180 | 4.40181 × 10⁻⁴ | 9.44 × 10⁻⁷ |

All cases use β = 1. The loop is z(t) = exp(a₀ + a₁cos 2t + a₂cos 4t)e^{it}, with (a₀, a₁, a₂) = (−0.408, 0.472, −0.072) for c = 0.5 and (−0.672, 0.670, −0.011) for c = 1. Since z(t) has argument t, the loop is simple and goes once around 0, and it has both symmetries. The scripts call the three numbers p0, p1 and p2.

The script certify\_bound\_v2.py uses the interval library Arb. It encloses every quantity on whole pieces of a quarter of the loop, and the symmetries give the rest, as in Step 7, item 3. The reviewer wrote a second interval program without seeing our code, although it had our written description of the method. We ran it on the nine cases with check\_second\_program.py. It certifies all of them, and its ranges for I₀ + I₂ + I₄ overlap ours. The true errors were computed by two independently written codes, which agree to within 3 parts in 10¹¹.

### Search for a counterexample

No counterexample was found in 377 further settings. The smallest ratio of bound to true error was 95.8.

| Search | Settings meeting H1–H6 | Smallest ratio |
| --- | --- | --- |
| Random, with δ ≥ 14 | 310 of 6,592 tried | 146.5 |
| Active minimisation of the ratio | 7 end points | 95.8 |
| Random, with δ at or near 0 | 60, of which 42 at δ = 0 | 220.0 |

All loops belong to the family above. In the last row, δ is 0 or less than 5% of the largest value of m²(1 − 1/r²). The minimisation was local, so smaller ratios may exist.

The reviewer’s searches took I₀ + I₂ + I₄ from 512 points on the loop. For seven of the random settings that is too few. Six of the stored true errors are too large, by up to about 3,500 times, and one is 6% too small. The script recheck\_search.py computes all 377 settings again with enough points. H1–H6 hold at its sample points, every true error lies within its bound, and the smallest ratios in the table do not change.

All 377 settings have δ ≥ 0. The bound also held in 12 settings with negative δ, from −0.5 to −250, where it was 293.8 to 1,669 times the true error. The script check\_negative\_depth.py computes all 12. For six of them, the reviewer’s own code for the exact phase gives the same true error.

H6 was never found to fail when H1–H4 hold. Among 3,493 loops from five families with H1–H3 and E/y₀ < 0 at x₊, none satisfied H4.

## Limits

- **Two surfaces.** The bound for every m is proved for c = 0.5 and c = 1 only, with β = 1 and δ = 0. Any other surface or depth needs its own loop and its own check. Every certified case has δ ≥ 0.
- **Loose.** The bound exceeds the true error by a factor of about 220 to 470 in the nine cases. At δ = 0 it falls below |Θ\_Γ| only from about m = 30 for c = 0.5 and from about m = 55 for c = 1. The one-check value C/m⁵ does so only from about m = 33 and m = 59.
- **Not always useful.** For c = 1, m = 20 and δ = 0, no loop we tried satisfied H5.
- **H6 is assumed.** We do not know whether H1–H4 imply it.
- **The phase belongs to the loop.** Θ\_Γ is defined with the points p\_j of Γ, so another loop can give a different phase. At c = 0.5, m = 20 and δ = 0, four other loops changed it by less than 10⁻⁹ and left I₀ + I₂ + I₄ unchanged. The bound holds for each loop separately.
- **Trust.** The certificates depend on the proof, on Arb and on our scripts being correct. The second program also uses Arb, and it covers only the nine single cases. The script for every m cannot find an error in its own formulas: copies with planted mistakes still reported a proof. That is why it was read line by line and compared with separate calculations.
- **Novelty is not claimed.** The method is a standard Liouville–Green error argument in the style of Olver. We found no earlier explicit bound for this phase, but our search was not exhaustive.

## How this was made and checked

AI systems did most of the technical work. The author’s question started it, and the author set the task, directed the work and arranged the review.

- **Claude (Anthropic)** wrote the theorem, the proof in Steps 1–4 and 7, the short form of Step 6, the certifying scripts and this text.
- **Grok (xAI)** reviewed the proof in a separate session on 21–22 December 2026, from a self-contained statement. It confirmed Steps 1–4, found that the symmetries and the sign had not been proved, and supplied the argument in Step 5, the condition H6 and the first proof of the sign. The tunnelling case after Step 7 comes from that proof. It also ran the two searches with δ ≥ 14. In a second session on 22 December it wrote its own interval program, then read our script line by line and ran 15 tests meant to make it certify something false. The script accepted two inputs that the theorem of that time did not cover: m = −80, which changes nothing because only m² enters, and δ = −10. The reviewer reported no false certificate. We questioned the one for δ = −10, and the reviewer then confirmed that it was false under the definitions of that time. This led to the present theorem for every real δ, under which that certificate is right. The corrected script refuses every input with m ≤ 0 or δ < 0. By 23 December the reviewer had also checked the corrected script, the present theorem and the bound for every m, and it found no error in them.
- **Not covered by that review:** five of the nine true errors in the check for every m, the 60 search settings with δ at or near 0, six of the 12 settings with negative δ, our run of its interval program on the nine cases, and the final wording.
- **Final read.** By 24 December 2026 two new sessions had each read the whole paper, one of Grok and one of Claude (Claude Sonnet 5.6). Each worked alone and used only the files of this paper. Each derived the proof again, read both certifying scripts line by line, ran all our checks and recomputed numbers with code of its own. Both found the results and the proof right and asked for changes in the text, which are made here. Grok found that H4 did not say which of the four points lies in which quadrant. The Claude reader pointed out that seven stored errors of the search are inaccurate, which the paper had not said. It also recomputed the numbers that the review had not covered, and they agree. Neither agreement is fully independent: the Claude reader belongs to the model family that wrote this paper, and the Grok reader to the one that did the earlier review and supplied parts of the proof. Both then checked the changed text and agreed with it.
- **Not checked by a human expert:** any of it.

Corrections are welcome as an [issue in the repository](https://github.com/grok-Ramage/Explicit-Certified-Error-Bound-for-the-WKB-Barrier-Phase/issues). One setting that meets H1–H6 with a true error above the bound would disprove the theorem.

## Related work

- F. W. J. Olver, [Second-order linear differential equations with two turning points](https://doi.org/10.1098/rsta.1975.0023), 1975. Known to us only from its abstract and later papers.
- F. W. J. Olver, Improved error bounds for second-order differential equations with two turning points, J. Res. Nat. Bur. Standards 80B, 437–440, 1976. Explicit leading-order bounds for the wavefunction, barrier case included.
- D. V. Kosygin, A. A. Minasov and Ya. G. Sinai, [Statistical properties of the spectra of Laplace–Beltrami operators on Liouville surfaces](https://doi.org/10.1070/RM1993v048n04ABEH001052), 1993. Uniform quantization rules on Liouville tori, also near a separatrix, by reduction to Weber’s equation. Errors are stated as orders, without explicit constants. Known to us only from an automatic summary of its full text.
- P. M. Bleher, [Semiclassical quantization rules near separatrices](https://doi.org/10.1007/bf02099426), 1994. Uniform error orders for the energy levels, constants not explicit.
- T. M. Dunster, [Asymptotic expansions for solutions of differential equations having coalescing turning points, with an application to Legendre functions](https://doi.org/10.1111/sapm.70138), 2025. Full expansions with explicit bounds, for the well case; the author notes that they extend readily to the barrier case but does not carry this out.

## Files

All files are in the repository [github.com/grok-Ramage/Explicit-Certified-Error-Bound-for-the-WKB-Barrier-Phase](https://github.com/grok-Ramage/Explicit-Certified-Error-Bound-for-the-WKB-Barrier-Phase).

**License and credit.** The text is under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) and the scripts are under the [MIT License](https://opensource.org/license/mit). Anyone may use both with this credit: Thomas J. Ramage, with the AI systems Claude (Anthropic) and Grok (xAI).

| File | What it is | SHA-256 |
| --- | --- | --- |
| certify\_bound\_v2.py | Interval-arithmetic certificate | 515618bf498d2b1198ab79367443422f20022e791e68cb2099fbc18c623bebf4 |
| certify\_output\_v2.txt | Its output | 75d80fd75a2cc77483270721012b6aa78c53f4fd1e3cae0cc5782d59d14b70a4 |
| certify\_all\_m.py | Certificate for every m | 4ac5d690a47a73234cf6dd3900c9cbc6b16f7aaf14add8989ab1ba2da2896e37 |
| certify\_all\_m\_output.txt | Its output | 2c7fded0a939ac2bd9401ab558118357e9387730744ffe2dc3bcd0e0ddac5851 |
| test\_all\_m.py | Its tests, with five of the nine true errors | 3429ae7165485176ded5fbf33f13c80bae6317e2a502f33d5c050f3d0e695f41 |
| verify\_bound\_v3.py | High-precision check of the nine cases | 386af2de0010524b21cbda70ffd6821478d2fbb657332b03dbacc86628e7a847 |
| check\_negative\_depth.py | High-precision check of 12 settings with negative δ | fee7947fa118a7ba94c09335ddff3d229ffc7a1949e962a56f43db10451032f0 |
| check\_second\_program.py | Our run of the reviewer’s interval program on the nine cases | aacd3d04c1fcc1a67fcd8459615bef1ec41e045bb0329e1070019862057e876f |
| recheck\_search.py | All 377 search settings computed again, and four other loops | 8e06415ed9478e7c1ad81ea8a23ab231201976c5ea2d71ef4f969573b160f26f |
| SQ1\_REPORT.md | First review report | 391f63516333f21ac7d83a8c3a565d064f53bfc68ba2a6be7c382e8cc07ee249 |
| SQ1\_part\_b.py | Reviewer’s code for the nine cases | 38a518cdfeb960fb21605df39e2478c208576e50b6fb1d814f59a8e87ca8ed45 |
| SQ1\_part\_c.py | Reviewer’s search | 54a31956f4404835fa8916308fff73e4f33365e4b7cf1f0115b8c240fa90acc1 |
| part\_c\_recheck.csv | Search near δ = 0, and 25 settings recomputed | 479b3ec92925d8b55b05e6da5b5c1158860e4269ddaa5250c78e24680c19be77 |
| SQ2\_REPORT.md | Second review report, Parts A and B | 57b6948e3481f4b8e960676c2b4e603bc3a54d4e9d33cad9886b45c8b03da150 |
| SQ2\_REPORT\_CD.md | Second review report, Parts C and D | 934748da74fa41c1d9f9032249ea6c85de740bb16927d5c1c8c94fde25bba920 |
| SQ2\_REPORT\_E.md | Second review report, Part E | b41a6974ef045bb6d4ee234424970c2b7c57c2e30b5b64b888e106833170299d |
| SQ2\_REPORT\_F.md | Second review report, Part F | 456fc1bb4e2b2571d2c6095af719f74a3bbfa7d9bb377e28a0c3e562d4bf61c0 |
| SQ2\_part\_f1\_unscaled.py | Reviewer’s own values at 14 settings of (c, m) | 4f19d7ffec3ee8f88d21bc2d304d5a4e4da26fd8515b80a772c842058930ec9d |
| SQ2\_certify.py | Reviewer’s interval program | 8ded0882146b4b191b6d7e0f6248d1a992a5948994bc42da6b8bed6e48d651e5 |
| FINAL\_READ\_GROK.md | Final read by Grok | 6edf264349f853070314e7be5566e676624fd338e4a4b32b6d4e7bfc1b74763e |
| FINAL\_READ\_CLAUDE.md | Final read by Claude Sonnet 5.6 | f80a5e8b93425d37f9e89189f0beb196c4271363aa8811afe2d3209eb729e7fa |
