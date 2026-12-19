# Four Haar bases lose uniform stability

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
Equal problem proposers. Partial results for review, 19 December 2026 UTC.

## 1. The question and the finite-dimensional obstruction

Liehr, Omer, Pineau and Taylor [1, p. 3] ask whether three or four unitary settings can determine pure states stably. On $H=L^2([0,1];\mathbb C)$ we seek the least $m$ for which some fixed surjective unitaries $U_1,\ldots,U_m$ and some finite $C$ give
$$
 \inf_{|\omega|=1}\|x-\omega y\|_2
 \le C\max_j\|\,|U_jx|-|U_jy|\,\|_2
 \qquad (x,y\in H). \tag{1}
$$
There is no restriction on the wave functions. The norm on the right measures differences of square roots of outcome densities. One may set $U_1=I$ by a common right multiplication. Paper [1] proves $3\le m_{\min}\le5$. It passes from five independent random bases in growing dimension to a system on a nonatomic space. We give an obstruction to lowering the count by this route.

**Theorem A.** Let $U_1,\ldots,U_4$ be independent Haar unitary matrices in complex dimension $n$. Then
$$
 D_n=\min_{\substack{x\perp y\\\|x\|_2=\|y\|_2=1}}
      \max_{1\le j\le4}\|\,|U_jx|-|U_jy|\,\|_2
     \longrightarrow 0 \quad\text{in probability}.
$$
More precisely, for every fixed positive integer $R$ and every $\epsilon>0$,
$$
 \Pr\left\{D_n\le \sqrt{\frac{1}{1+4R/3}}+\epsilon\right\}\to1 . \tag{2}
$$
Thus four random bases, though generically injective in each fixed dimension [2], do not provide a dimension-independent stability constant with probability bounded away from zero. This is a statement about typical finite systems, not a lower bound of five in (1). We also give an infinite-dimensional necessary condition in §12.

\newpage

# 2. Strategy: cancel one pair of amplitudes at a time

Write two candidate states as the two columns of a matrix. Use ordinary Euclidean norm on inputs, and whenever comparing output coordinates with scalar laws, multiply the output matrix by $\sqrt n$. The natural norm on such scaled columns is
$$
                 \|f\|_{(n)}^2=n^{-1}\sum_{i=1}^n |f_i|^2.
$$
We build orthogonal unit inputs by first allowing their common norm to grow and then normalizing.

Start with two orthonormal directions. At each round introduce **two new orthonormal input directions per setting**, orthogonal also to every direction previously introduced. Add one to each candidate with coefficient $1/\sqrt3$. The choice of the pair for setting $j$ serves two purposes:

- At $j$ it approximately brings the two amplitudes to equality coordinate by coordinate.
- At each of the three other settings it supplies fresh asymptotic complex Gaussian noise of variance $1/3$ per candidate. The sum of three such inputs has variance one, ready for the next round.

All four corrections in a round target the previous round's outputs. A correction does not try to remove the other three contributions of the current round. In the ideal scalar law, the amplitude mismatch after a round thus has bounded second moment, while each input has squared norm $1+4R/3$ after $R$ rounds.

The delicate points are to keep a correction orthogonal to everything already used and to pay at most $1/3$ in squared norm per column for canceling variance one. The scalar construction in §§3–5 makes the price exactly $1/3$, including harmless extra noise to bring it up to that level. Sections 6–9 couple it to adaptive queries of four **fixed** random matrices. We never require uniform approximation over a growing number of rounds.

The number three in the price is specific to the complex problem. Two complex numbers with equal modulus have three real degrees of freedom. The calculation below gives a global bound, including where both fields start at zero.

\newpage

# 3. The two-number projection

A standard complex Gaussian has independent real and imaginary parts of variance $1/2$. Let $g,h$ be two independent such variables. For $r\ge0$ put $X=r+g,\ Y=r+h$, $L(r)=\mathbb E|X|$. Define
$$
 P=\frac{|X|+|Y|}{2}\frac{X}{|X|},\qquad
 Q=\frac{|X|+|Y|}{2}\frac{Y}{|Y|}.
$$
Null events can be resolved by using phase one. This is the closest equal-modulus pair. Write
$$
 m=\mathbb E P,\quad B=\mathbb E(P\bar g),\quad
 E=\mathbb E|P|^2,\quad V=E-m^2.
$$
The first two are real by conjugation. All are continuous in $r$ by dominated convergence locally, with identical statistics for the other component. Independence and symmetry give
$$
 m=\frac{r+L L'}{2},\qquad E=\frac{1+r^2+L^2}{2},
       \qquad B=E-rm . \tag{3}
$$
Here $L'=\mathbb E\operatorname{Re}(X/|X|)$ by the Lipschitz bound on radial increments. For the third identity use $P\bar X+Q\bar Y=|P|^2+|Q|^2$. The even convex function $L$ is increasing on $[0,\infty)$ in the non-strict sense, so $m\ge r/2$ and $m(0)=0$.

**Key inequality.** The real Gaussian Poincaré inequality gives $\operatorname{Var}|X|\le1/2$, since the Euclidean gradient of the distance has norm one a.e. and the coordinate variances are $1/2$. For completeness, in normalized Hermites for standard real coordinates the variance sums squared coefficients in degrees at least one, whereas the expected squared gradient weights those same squares by total degree. Rescaling gives the factor $1/2$; the distance function follows by smooth approximation or the Gaussian Sobolev inequality in this variance form. Thus $L^2\ge r^2+1/2$ and
$$
 2B-V=(r-m)^2+(1+L^2-r^2)/2\ge3/4 . \tag{4}
$$

\newpage

# 4. Matching a prescribed incoming pair

Cauchy–Schwarz gives $B^2\le V$ by centering. Combining with (4),
$$
 1/2\le B\le3/2,\qquad
 V\le2B-3/4\le(4/3)B^2. \tag{5}
$$
The last step is a square with equality at $B=3/4$.

Given a radius $A\ge0$, choose $r\ge0$ so that $m(r)/B(r)=A$. This ratio is continuous, starts at zero and is at least $r/3$. Use the first hitting point, a Borel choice by taking the running maximum. Define
$$
 k=1/B,\quad
 c^2=\frac{A^2+4/3}{k^2 E}-1,\quad c\ge0 .
$$
Indeed $k^2 E=A^2+V/B^2\in[A^2+1,A^2+4/3]$ by (5). Thus $0\le c\le 1/\sqrt3$. With an independent random sign $\eta$ of mean zero, let
$$
                 (D_1,D_2)=k(1+c\eta)(P,Q).
$$
This common random rescaling preserves equality of moduli. Directly,
$$
 \mathbb E D_1=A,\quad \mathbb E(D_1\bar g)=1,\quad
 \mathbb E|D_1|^2=A^2+4/3 .
$$
The same holds with $D_2,h$. Hence
$$
 R_1=D_1-A-g,\quad R_2=D_2-A-h
$$
are centered, uncorrelated with their respective innovations, and have second moment $1/3$. We do **not** assume the other cross moments vanish yet.

These formulas have at most linear growth in $A+|g|+|h|+1$, since $r\le3A$, $k\le2$ and $c$ is bounded. Thus iterating a fixed number of times from zero causes no moment problems. In particular the later concentration argument can use eighth moments.

\newpage

# 5. Why the cross moments vanish

At one setting suppose the last equalized pair is $(a_1,a_2)$ with common modulus $A$ and law invariant under independent phase rotations of its two entries. This includes the initial zero pair. Use a fresh standard complex Gaussian pair $(Z_1,Z_2)$ independent of this setting's earlier variables, and a fresh independent sign. Set $\xi_i=a_i/A$ when $A>0$ and $\xi_i=1$ otherwise. Apply §4 with
$$
                  (g,h)=(\bar\xi_1 Z_1,\bar\xi_2 Z_2).
$$
The next equalized pair is $a'_i=\xi_i D_i$ and the corrections are
$$
               W_i=a'_i-a_i-Z_i=\xi_i R_i .
$$

Conditional on the past, each $W_i$ has mean zero, second moment $1/3$ and zero inner product with $Z_i$. The joint law of the old pair, the innovations, the new pair and the corrections is invariant under rotating the two channels independently. At a zero old pair this follows directly from $r=0$ and the phase equivariance of the two-number projection. Otherwise it follows by rotating the old pair and the fresh Gaussians together. In particular
$$
 \mathbb E W_1\overline{W_2}=0,\qquad
 \mathbb E W_i\overline{Z_j}=0\quad(i\ne j).
$$
The new equalized pair again satisfies the invariance hypothesis.

**Separate incoming columns.** Except in the first round, the pair $Z$ is the sum of three independent standard Gaussian pairs divided by $\sqrt3$. Each individual pair is its regression $Z/\sqrt3$ plus a Gaussian remainder independent of $Z$ and of all local history and the fresh sign. Therefore each correction is orthogonal in complex $L^2$ to **every** incoming column. It is also orthogonal to all earlier local columns by its conditional mean. For the first round take $Z$ to be the starting pair itself.

Thus $(\sqrt3 W_1,\sqrt3 W_2)$ can be appended to the prior local columns as an orthonormal pair in the scalar probability model. Nothing here requires independence of the correction from the innovation that it corrects.

\newpage

# 6. Ideal arrays for four settings

Fix $R$. There will be $2+8R$ input directions. List a starting pair, then for each round a pair assigned to each $j=1,2,3,4$ in that order. At each setting form scaled ideal image columns as follows. Generate rows independently with the same law.

1. At each setting take an independent starting standard complex Gaussian pair.
2. For a pair assigned to $j$, its images at the other three settings are fresh standard Gaussian pairs, all independent of one another, the starting arrays and earlier raw Gaussian draws. At $j$, its ideal images are $\sqrt3 W$ from §5. For round one the innovation is the starting pair. For any later round it is the sum divided by $\sqrt3$ of the three off-setting pairs that arrived there in the preceding round.
3. The signs for a given setting are independent fair signs, independent of all its own starting and incoming raw Gaussians. For later use choose these signs from the **first starting Gaussian at the next setting cyclically** in the same row. Use successive binary digits of its phase divided by $2\pi$ modulo one. The dyadic exceptional set has probability zero. This choice correlates different settings but does not change any of the local laws.

At a given setting, the ideal list in each row is an orthonormal system of random variables. Section 5 covers previously used columns, including the three incoming pairs from the preceding round. Off-setting pairs generated earlier in the **current** round are not used in the current correction and are independent of it in that setting. Fresh off-setting columns have zero means. This proves the assertion inductively.

**Empirical notation.** In the rest of the proof write $F\simeq G$ for arrays whose corresponding columns differ in $\|\cdot\|_{(n)}$ by quantities tending to zero. For every fixed number of columns, the empirical Gram matrices of the ideal lists tend to identity almost surely. Indeed each entry is an average of iid terms with finite fourth moment, and the centered average has fourth moment $O(n^{-2})$ by expansion. Apply Markov and Borel–Cantelli. This reasoning also applies to any fixed finite collection of scalar products or squared errors below with these moments. It needs no independence between dimensions.

\newpage

# 7. Revealing the four unitaries

We realize the ideal lists to $o(1)$ in empirical norm using four independent Haar matrices. For each dimension it suffices to construct one coupling with the correct marginal law. We give the sampling rules explicitly.

Suppose the images of a common orthonormal input list have been exposed under all four matrices. Conditional on the history, each unknown restriction is a Haar isometry between the two orthogonal complements, independently for the four settings. These are the elementary ways we extend the list:

- For a prescribed new orthonormal input pair, the image at any setting is a uniform orthonormal pair in that output complement. Generate it by projecting iid standard Gaussian columns off the known image span and applying ordered Gram–Schmidt with positive normalization. Use the **raw** Gaussian columns as the corresponding ideal draws.
- If instead an orthonormal **output** pair is specified in the complement at setting $j$, choose its preimage as a uniform orthonormal pair in the common input complement. Then sample its other three images as in the first rule.

These rules follow from left and right Haar invariance: upon fixing images of an orthonormal list, the stabilizers act transitively on the remaining completions, with the unique invariant probability law. The inverse rule uses the same fact for the adjoint. The specifications can depend on the exposed history. Any Gaussian auxiliaries kept by the procedure are drawn when sampling the indicated columns, leaving the remaining completions independent conditional on this enlarged history. Fresh raw arrays are drawn as needed, never used before their step. Completing the unexposed restrictions at the end therefore gives the product Haar law.

For the start take $x_0=n^{-1/2}(1,\ldots,1)$. Expose its four images by the single-column rule. Choose $y_0$ by projecting $U_1x_0$ off $x_0$ and normalizing; the zero event has probability zero. Then reveal its four images using fresh Gaussian columns. The resulting scaled starting images are equivalent to the ideal ones: Gram–Schmidt on columns with empirical Gram tending to identity changes them by $o(1)$ in empirical norm after scaling. Also $\sqrt n\,y_0\simeq\sqrt n\, U_1 x_0$ since the projection onto $x_0$ tends to zero (the first raw column has asymptotically zero empirical mean).

\newpage

# 8. The adaptive step and the near-collision

Before a pair for $j$ is exposed, its ideal images at $j$ are already known from previous rounds and the starting arrays. Project these two columns off the known image span at $j$, orthonormalize and use the inverse rule of §7. At the other settings use the fresh off-setting Gaussian draws from §6 in the forward rule. If a projection ever fails to have full rank, choose an arbitrary measurable orthonormal pair in the required complement. For $n\ge2+8R$ there is space.

To check the coupling inductively, let $K$ contain previous actual scaled image columns at the setting in question and let $Z$ be the ideal pair to append. By §6 and induction,
$$
 K^*K/n=I,\qquad K^*Z/n\to0,\qquad Z^*Z/n\to I .
$$
Indeed $K$ is equivalent to its ideal list, and Cauchy–Schwarz absorbs the difference. Projection subtracts $K(K^*Z/n)$ of vanishing empirical norm. The remaining Gram tends to identity, so the exceptional rule is eventually unused and the actual scaled image pair is equivalent to $Z$. This works in either direction of exposure. Finitely many applications prove the coupling for the whole list.

**Take the input sum.** Let $F_0=(x_0,y_0)$, and let $F_{q,j}$ be the new pair of unit input columns for round $q$ and setting $j$. Write
$$
        F=F_0+\frac1{\sqrt3}\sum_{q=1}^R\sum_{j=1}^4 F_{q,j}.
$$
Then $F^*F=(1+4R/3)I_2$ exactly. At each setting the scaled image of $F$ is equivalent to the ideal sum. By the recursion that sum is the last equalized pair plus three last-round off-setting pairs divided by $\sqrt3$. Call the latter sum $Z$. Its two entries are independent standard Gaussians per row. Since the equalized moduli match, the amplitude difference is pointwise at most $|Z_1|+|Z_2|$.

We sharpen this last estimate next to obtain (2).

\newpage

# 9. Finishing the random-matrix bound

At each setting the last three off-setting pairs are independent of the local equalized pair. Conditional on that pair, with common modulus $A$, the two resulting moduli are independent copies of $|A+g|$. The variance estimate of §3 gives
$$
 \mathbb E\left(\left.|\,|a'_1+Z_1|-|a'_2+Z_2|\,|^2\ \right|\ a'\right)
       =2\operatorname{Var}(|A+g|)\le1 .
$$
The empirical squared difference has limsup at most one by §6. Since taking modulus is 1-Lipschitz, the same norm bound holds for the actual scaled outputs. Return to ordinary Euclidean norms and divide both columns by $\sqrt{1+4R/3}$. This proves (2), and letting $R$ grow **after** taking the dimension limit proves Theorem A.

In fact for each fixed $R,\epsilon$ the failure probabilities in (2) are summable. To see this take the product of the constructed couplings over dimensions. We proved eventual success almost surely, and the events that $D_n$ exceeds the threshold in (2) are independent across dimensions under this product choice. Use the second Borel–Cantelli lemma. The probabilities are determined by the separate marginal laws, so the first Borel–Cantelli lemma gives almost sure convergence $D_n\to0$ in any coupling across dimensions, using countably many thresholds.

**Check on the count.** The four assignments per round have distinct roles. One corrects the local amplitudes; three send variance $1/3$ each into that setting. With five settings this same rule would receive variance $4/3$ instead of one. Rescaling each successive round to accommodate it would also rescale the error in the last round. This argument gives no instability conclusion for five, in agreement with [1].

The near-collisions were found using extra Gaussian variables in the sampling construction. A lower bound on $D_n$ would have to hold for every orthogonal pair, so that extra randomness is harmless. For the infinite-dimensional application we need to remove even that dependence. We do so by approximating the input columns using expressions in just one fixed starting vector.

\newpage

# 10. Obstruction visible in a one-vector limit

Use the expressions of [1, Appendix F]: start from $\mathbf1$ in empirical norm, allow rational complex linear combinations, $U_j,U_j^*$, conjugation and modulus. A norm limit here means a probability space with four unitaries on its complex $L^2$ such that all these expression norms are the limits of the corresponding finite norms along a subsequence. This usage does not require convergence of the unitaries in operator norm.

**Theorem B.** Almost surely for a sequence of four independent Haar matrices per dimension, every such subsequential realization fails (1). Independence between dimensions is unnecessary.

**Expression approximation.** Say a sequence of columns is approximable if for every positive rational tolerance there is a fixed expression with asymptotic limsup empirical error at most that tolerance in the coupling. We use deterministic expressions and almost sure bounds. This class is closed under fixed complex linear combinations of bounded sequences (approximate the coefficients by rationals) and applying the four unitaries and their adjoints.

Suppose a finite group of ideal columns is approximable. A fixed Borel function of their entries with finite eighth moment in the row law is also approximable. Indeed, on their joint finite-dimensional distribution, continuous functions of compact support are dense in $L^2$. One can approximate those by bounded real lattice expressions separately on real and imaginary parts. On a large box use the lattice Stone–Weierstrass theorem with constants and coordinate projections, then clip the result to a fixed bound so the tails cost arbitrarily little. Real and imaginary parts, maxima, minima and clipping can all be formed by the allowed operations up to rational approximation. These approximants are globally Lipschitz.

Apply such an approximant first to the exact ideal columns. The empirical square error tends almost surely to its expectation by the fourth-moment argument of §6. Then replace the columns by approximating expressions with sufficiently small tolerance for the chosen Lipschitz constant. This order is essential: phase extraction, binary digits and first hitting times need not themselves be Lipschitz.

\newpage

# 11. Transfer of the witnesses

Both scaled starting columns are approximable by §7: the first is $\mathbf1$ and the second is equivalent to $U_1\mathbf1$. Their ideal images are approximable too. Proceed by rounds. The ideal correction at each setting is a Borel function of the starting columns in the output spaces and of the previously arrived ideal columns there. This includes the extra signs, extracted from starting data at a different setting. The function has the needed moments by §4. Thus it is approximable by §10. Its normalized ideal image $\sqrt3 W$ is equivalent to the actual scaled image for the new assigned pair. Applying the corresponding adjoint approximates the new scaled **input** columns; applying each remaining unitary then approximates the off-setting ideal images. This proves the induction without any access to an external random seed in the expressions.

For fixed $R$ the normalized scaled sum in §8 therefore has approximating expressions $X,Y$, to any fixed error $\delta>0$ per column in limsup. For this deterministic choice we have almost surely
$$
 \begin{aligned}
 \liminf_n d_{(n)}(X,Y)&\ge\sqrt2-2\delta,\\
 \limsup_n\max_j \|\,|U_jX|-|U_jY|\,\|_{(n)}
       &\le (1+4R/3)^{-1/2}+2\delta ,
 \end{aligned}
$$
where $d_{(n)}$ minimizes empirical distance over global phase. Both inequalities use only triangle inequalities. These are now statements about the matrices alone. As in §9 take product couplings over dimensions, apply both Borel–Cantelli lemmas with arbitrary positive rational slack, then intersect the probability-one conclusions for integer $R$ and a sequence $\delta\downarrow0$.

Expression norms determine both displayed distances: the second directly, the first via polarization and $d(X,Y)^2=\|X\|^2+\|Y\|^2-2|\langle X,Y\rangle|$. Thus every indicated norm limit contains pairs with arbitrarily small output distance and input distance bounded away from zero. This proves Theorem B. It concerns typical sequences, not specially selected rare realizations or unrelated unitaries on an infinite space.

\newpage

# 12. A necessary condition for arbitrary settings

On the unit interval say a nonempty group of settings **concentrates** if there are unit vectors $a_k$ and measurable $E_{j,k}$ for each group member, with
$$
 |E_{j,k}|\to0,\qquad
 \|\mathbf1_{E_{j,k}^c}U_j a_k\|_2\to0 .
$$
A singleton always concentrates by surjectivity.

**Proposition C.** If the settings split into two nonempty groups each of which concentrates, (1) fails. In particular no pair inside a successful triple may concentrate, and no division of a successful quartet into two pairs can have both pairs concentrating.

Fix $\epsilon>0$ and an integer $N$. For group one choose $N$ unit vectors $a_i$ whose images at each group member are supported up to norm $\epsilon$ on sets disjoint in $i$ (different sets at different settings). Indeed, first demand leakage below $\epsilon/2$. Choose each new set so small that each earlier image has norm there below $\epsilon/(2N)$, by absolute continuity. Delete all later sets from each earlier one; the triangle inequality gives the assertion. Do the same for $N$ unit vectors $b_l$ for group two.

For $j$ in group one, average $\int\min(|U_j a_i|^2,|U_j b_l|^2)$ over $i,l$. Off the disjoint sets the cost is at most $\epsilon^2$, and on them it is at most $1/N$ by disjointness. Interchange roles for group two. Hence some pair $a,b$ has the sum of these overlaps at most $m(\epsilon^2+1/N)$. Send this to zero. In each setting $\int|U_j a||U_j b|\to0$ by Cauchy–Schwarz on the minimum and maximum, so $\langle a,b\rangle\to0$. The inputs $(a\pm b)/\sqrt2$ have quotient distance tending to $\sqrt2$, whereas all output differences tend to zero by the pointwise bound
$$
             \big||z+w|-|z-w|\big|\le2\min(|z|,|w|).
$$
This proves the proposition independently of the random-matrix analysis.

\newpage

# 13. Even one unrestricted extra setting cannot stabilize finitely many quadratures

The concentration test transfers to $L^2(\mathbb R,dx)$ by using any equivalent probability measure $d\nu=w\,dx$, $w>0$ a.e. Output amplitudes are then divided by $\sqrt w$, preserving all output distances and leakage norms. Shrinking sets for the test are measured in $\nu$, not necessarily in Lebesgue measure.

Take any nonempty finite family of quadratures $Q_\theta=X\cos\theta+P\sin\theta$ with $P=-i\,d/dx$ and $X$ multiplication by $x$. Choose $q,p\in\mathbb R$ so that none of the finitely many coefficients $q\cos\theta+p\sin\theta$ vanish. Apply the displacements
$$
             (D_k f)(x)=e^{ikpx} f(x-kq)
$$
to one fixed unit Schwartz vector. Then
$$
 D_k^*Q_\theta D_k= Q_\theta + k(q\cos\theta+p\sin\theta) I .
$$
This follows first on the common Schwartz core and then for the self-adjoint operators. The outcome distributions therefore translate to infinity in every one of those settings. Intervals about their translated origins of radius $\sqrt k$ have $\nu$-measure tending to zero and capture probability tending to one. This group concentrates. An arbitrary one additional unitary supplies the other group. Proposition C proves failure of (1), even if the combined data determine every state uniquely. A common right unitary on the inputs does not affect the conclusion.

For example, a triple containing position and momentum always fails the uniform estimate. So does any quartet containing three quadratures in a common input representation. This does not settle (1) with unrestricted settings: the proposed unitaries need not be generated by linear canonical transformations. It also says nothing about exact ambiguity or a stability constant restricted to a fixed energy ball.

\newpage

# 14. Numerical checks and references

![](rounds.png){width=100%}

Left: distances for the constructed orthogonal pair, not the true minimum. The dashed curve is the large-dimension bound of (2) at each fixed round, not a claim for finite $n$. Right: largest two-column Frobenius discrepancy across settings between actual and ideal sums, in matching normalized units. Each line uses one seeded experiment. The scripts are diagnostics; the proofs do not use simulation estimates.

The phase retrieval literature distinguishes stability on subspaces [3] from full-space unitary measurements [1]. The exact ambiguities in [4] concern quadratures alone. For comparison, [5,6] study instability of real phase retrieval with random rows; here each complex unitary has correlated rows.

1. L. Liehr, D. Omer, B. Pineau and M. A. Taylor, [Informational completeness for pure quantum states: minimality and stability](https://arxiv.org/abs/2612.01251v1) (1 December 2026). [Definition 2](https://arxiv.org/pdf/2612.01251v1#page=2), [Theorem 2 and the explicit open question, left column](https://arxiv.org/pdf/2612.01251v1#page=3), [Propositions 4–6](https://arxiv.org/pdf/2612.01251v1#page=5), Appendices D–G.
2. D. Mondragon and V. Voroninski, [Determination of all pure quantum states from a minimal number of observables](https://arxiv.org/abs/1306.1214v2) (2015 version), [Theorem 2.1](https://arxiv.org/pdf/1306.1214v2#page=5).
3. D. Freeman, T. Oikhberg, B. Pineau and M. A. Taylor, [Stable phase retrieval in function spaces](https://doi.org/10.1007/s00208-023-02758-9), Math. Ann. (2024), [preprint §3.2](https://arxiv.org/abs/2210.05114v1).
4. X. Fang and S. Hou, [The Pauli Problem for Finitely Many Quadratures](https://arxiv.org/abs/2612.01046v1) (1 December 2026), Theorem 1.1 and §1.3.
5. C. E. Häggblom, [Gaussian Critical-Threshold Instability in Real Phase Retrieval](https://arxiv.org/abs/2609.28198v1) (2026).
6. S. Wen, C. E. Häggblom and X. Yang, [Universality of smallest singular values of random row submatrices and phase retrieval problems](https://arxiv.org/abs/2611.06736v1) (2026), §1.2.
