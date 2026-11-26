# Sharp distance bounds for ordered probability vectors

**Research note · 26 November 2026.** [中文短稿 PDF](note-zh.pdf) · [可编辑的中文全文](note-zh.html) · [Numerical verification](verify.py)

How much larger can the distance from a starting point to an intermediate point be than the distance from the same start to the end of a monotone path? This question arises in picture fuzzy sets. A profile records four proportions: positive, neutral, negative, and refusal. Inclusion makes the first two nondecreasing and the third nonincreasing. The last proportion balances the total at one.

For three ordered profiles $A\preceq B\preceq C$ with $A\ne C$, let $K_p$ be the largest value of $\lVert B-A\rVert_p/\lVert C-A\rVert_p$. The same constant bounds the length of the final segment relative to the endpoint distance.

## The exact answer

For $1\le p<\infty$,
$$K_p^p=\max\left\{\frac{1+2^{p-1}}{2},\frac{2}{1+3^{1-p}}\right\}.$$

The second expression is larger for $1<p<2$ and the first for $p>2$. They agree at $p=1,2$. In particular $K_1=1$, $K_2=\sqrt{3/2}$, and $K_\infty=2$. The following interior example attains both the Euclidean and maximum-distance bounds.

| Profile | Positive | Neutral | Negative | Refusal |
| --- | ---: | ---: | ---: | ---: |
| A | 20% | 20% | 30% | 30% |
| B | 30% | 30% | 30% | 10% |
| C | 30% | 30% | 20% | 20% |

The maximum coordinate change relative to A is 20 percentage points at B and 10 at C. The Euclidean distances in percentage points are $\sqrt{600}$ and $\sqrt{400}$. For $1<p<2$, the other extremizer starts by decreasing the negative coordinate by $3h$, then increases both the positive and neutral coordinates by $h$; any sufficiently small $h>0$ works from an interior starting point.

## General theorem and proof

Allow $m\ge1$ coordinates to increase, $n\ge1$ coordinates to decrease and one residual coordinate to balance the total. For finite $p\ge1$, put
$$H_{m,n}(p)=\frac{1+m^{1-p}}{m^{1-p}+(n+1)^{1-p}}.$$
Then $K_p^p=\max\{H_{m,n}(p),H_{n,m}(p)\}$. At $p=\infty$ the answer is $\max\{\min(m,n+1),\min(n,m+1)\}$. At $p=2$ the expression simplifies to $K_2^2=(m+1)(n+1)/(m+n+1)$.

**Proof.** Record a directed displacement by nonnegative vectors $x=(u,v)$ of increases and decreases. Put $S=\sum u_i$ and $T=\sum v_j$. Its actual length satisfies
$$F_p(x)^p=\sum u_i^p+\sum v_j^p+|S-T|^p.$$
The short and full displacements are $0\le x\le y$ coordinatewise. Every such pair can be scaled down and placed at the barycenter so that all three profiles lie in the simplex interior.

Suppose $S\ge T$ and $x\ne0$. Write $U=\sum u_i^p$, and use primes for the coordinates of $y$. The nonnegative entries $v_j$ together with $S-T$ sum to $S$, hence $F_p(x)^p\le U+S^p$. The $n$ entries $v'_j$ together with $|S'-T'|$ sum to at least $S'\ge S$. Convexity gives
$$F_p(y)^p\ge U+(n+1)^{1-p}S^p,\qquad U\ge m^{1-p}S^p.$$
The ratio of the two bounds decreases weakly with $U/S^p$, so the powered distance ratio is at most $H_{m,n}(p)$. For $T\ge S$ interchange the groups. To attain the first bound take every $u_i=1/m$, every $v_j=0$, leave the $u_i$ unchanged in $y$, and set each $v'_j=1/(n+1)$. Interchanging the groups attains the second bound. The same two witnesses are independent of $p$, so taking $p\to\infty$ gives the stated endpoint by finite-dimensional norm convergence. The two expressions for the four-coordinate case exchange dominance at $p=2$: with $t=p-1$, their difference has the sign of $2^t+(2/3)^t+3^{-t}-3$, which is strictly convex and vanishes at $t=0,1$. ∎

## Can rescaling the residual restore monotonicity?

In the four-coordinate case, multiply the residual difference by $\lambda\ge0$ **before** taking the norm. The following conditions are necessary and sufficient for all ordered triples.

| Norm | Permissible residual scale |
| --- | --- |
| $p=1$ | $0\le\lambda\le1$ |
| $1<p<\infty$ | $\lambda=0$ |
| $p=\infty$ | $0\le\lambda\le1/2$ |

For $p=1$, increasing any of the three independent displacement magnitudes by $h$ raises their sum by $h$ and can lower the residual term by at most $\lambda h$. The path from $(1,0,0)$ to $(1,0,h)$ gives necessity. Along the same path for $1<p<\infty$, the powered length is $1+h^p+\lambda^p(1-h)^p$ near $h=0$. Its right derivative at zero is $-p\lambda^p$. For $p=\infty$, the residual magnitude $|u+v-w|$ is at most $2\max(u,v,w)$. The displacements $(1,1,0)\le(1,1,1)$ show the threshold $1/2$ is sharp.

## Prior work and scope

- Guiwu Wei (2017), [Some Cosine Similarity Measures for Picture Fuzzy Sets and Their Applications to Strategic Decision Making](https://informatica.vu.lt/journal/INFORMATICA/article/858/read), equation (19) and Proposition 1(4). For a one-element universe, the similarity in equation (19) is a strictly decreasing transform of the four-coordinate maximum distance. The example above reverses the claimed ordering for that measure.
- Yonghong Shen (2026), [Dynamic Picture Fuzzy Sets and Its Applications](https://doi.org/10.1007/s12559-026-10656-w), Remarks 5–6 and Examples 3–4. These give prior qualitative counterexamples for finite $p>1$ and for $p=\infty$. Example 4 has maximum-distance ratio $0.5/0.4=1.25$.
- The result investigated here is the **sharp quantitative bound**, its dependence on dimension and exponent, and the exact residual scaling thresholds. A targeted public literature search on 26 November 2026 covered picture fuzzy inclusion, refusal membership, Minkowski and Chebyshev distances, and normality constants of ordered cones. It did not locate these exact general formulas. Priority remains open to equivalent formulations elsewhere.

## Reproduce the checks

Run `python verify.py` with Python 3. The script enumerates all comparable three-coordinate nonnegative integer displacements with entries at most six, checks both extremal families in other dimensions, and verifies the displayed percentage example with integer arithmetic. The global upper bounds are proved above.

This research draft and the verification program were prepared by OpenAI Codex. They have not undergone peer review.
