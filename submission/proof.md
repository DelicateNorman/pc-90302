# A finite-copy converse for W to GHZ distillation

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
Physics Commons PC-90302 / Partial solution / 18 December 2026

## 1. Main result

Put $|W\rangle=(|100\rangle+|010\rangle+|001\rangle)/\sqrt3$
and $|\Gamma_{q,D}\rangle=D^{-1/2}\sum_{j=1}^D|j\rangle^{\otimes q}$.
We use base two and the **squared** fidelity $F$, the expectation
of the target projector on the full output. In Problem [1] one
takes $q=3$, $D=2^m$ and requires vanishing trace norm error
under trace-preserving LOCC.

**Theorem 1.** For any trace-preserving separable channel
on $n$ copies of $W$ with target $\Gamma_{3,D}$,
$$
                           F\le \min(1,3^{n/2}/D).             \tag{1}
$$
In particular for LOCC the rate is at most
$\tfrac12\log 3=0.792481\ldots$, with exponentially vanishing
fidelity above it. If $m=\lfloor nR\rfloor$ then $F\le
2^{1-n(R-\frac12\log 3)}$. The trace norm error is at least
$2(1-F)$ by the two-outcome test of the target projector.
For a probabilistic protocol the same bound applies to the
product of success probability and conditional fidelity by
completing it with an arbitrary product output upon failure.

The **asymptotic LOCC ceiling** already follows by combining
Ishihara, Roga and Takeoka [2] with Zhu, Chen and Hayashi
[3, Eq. (37)]. We spell this out in §2: the regularized
entanglement quantity in [1] need not be left as an interval.

Our argument for (1) uses a weighted version of the product
comparison in Shekhar and Elkouss [4, Lemma 8.1]. We optimize
that comparison over all local densities, even those coupling
the copies. Sections 4–6 give extensions to general single
excitations, coherent type classes and Dicke states. No
regularization is needed for the fidelity inequality.

We do **not** establish attainability of the upper bound.
The known simultaneous distillation and fusion rate [5,
Example 11] is approximately $0.643272$. Thus the exact rate
in the question remains open here.

\newpage

## 2. Resolving the marginal term

Let $h$ denote binary entropy and put
$\rho=\operatorname{Tr}_A |W\rangle\langle W|
=|00\rangle\langle00|/3+2|\Psi^+\rangle\langle\Psi^+|/3$,
where $\Psi^+=(|01\rangle+|10\rangle)/\sqrt2$.
The three-group partition in [2, Theorem 1 and Eq. (S55)]
bounds the rate by $h(1/3)-E_R^\infty(\rho)/2$.
Here $E_R^\infty$ denotes the regularized relative entropy
of entanglement, with separability across the remaining two
parties. Equation (37) of [3] for multiplicities $(2,1)$
gives
$$
 E_R^\infty(\rho)=-\log(4/9)-h(1/3)=\log 3-4/3.
$$
As $h(1/3)=\log3-2/3$, the resulting upper bound is
$\tfrac12\log3$. By comparison, the other partitions in [2]
give $h(1/3)$.

**Independent check.** Here is a short direct calculation.
On the ordered eigenvectors $00,\Psi^+,11,\Psi^-$ with
$\Psi^-=(|01\rangle-|10\rangle)/\sqrt2$, let
$$
 \sigma=\operatorname{diag}(4/9,4/9,1/9,0),\qquad
 A=\operatorname{diag}(3/4,3/2,0,0).
$$
The separable comparator of [1] is $\sigma$: average the
identical product of $\sqrt{2/3}|0\rangle+e^{it}|1\rangle/\sqrt3$
with itself over $t$ uniform modulo $2\pi$. Then
$D(\rho\|\sigma)=\log3-4/3$ and $A\sigma=\rho$.

For a unit product $u\otimes v$, its expectation of $A$ is
$$
 \tfrac34(|u_0v_0|^2+|u_0 v_1+u_1 v_0|^2)\le1.
$$
Indeed putting $x=|u_0|^2$, the matrix in $v$ before multiplying
by $3/4$ has diagonal $(1,x)$ and off-diagonal modulus
$\sqrt{x(1-x)}$. Subtracting it from $4I/3$ leaves nonnegative
diagonal and determinant $(x-2/3)^2$.

The same product bound holds for $A^{\otimes n}$, with
arbitrary vectors within each party. To induct, split each
party's vector into first-bit slices. By positivity and
Cauchy–Schwarz the cross terms on the remaining copies are
bounded by the product of the four slice norms, using the
induction hypothesis. Since $A$ is entrywise nonnegative in
the computational basis, it suffices to apply the one-copy
bound to the two vectors of slice norms. Compare [3, Theorem 5].

\newpage

Measure $\rho^{\otimes n}$ and an arbitrary separable state
$\omega$ in the common tensor eigenbasis of $A$ and $\rho$.
For the resulting laws $p,r$ and eigenvalues $a_j$ of
$A^{\otimes n}$, data processing and the log-sum inequality
give
$$
 D(\rho^{\otimes n}\|\omega)\ge D(p\|r)
   \ge\sum_j p_j\log a_j-\log\sum_j r_j a_j
   \ge n(\log3-4/3).
$$
Only positive $a_j$ occur on the support of $p$; a zero
denominator there makes the divergence infinite. The last
step uses the product bound and convexity. Taking
$\sigma^{\otimes n}$ gives equality.

## 3. A weighted comparison

For any unit vector $\psi$ on $q\ge2$ parties and any local
full-rank density matrices $\omega_i$ (one can work on local
supports), put
$$
 C_\omega(\psi)=
   \sup_{v_i\ne0}\frac{|\langle\bigotimes_i v_i|\psi\rangle|^2}
                        {\prod_i\langle v_i|\omega_i|v_i\rangle},
 \qquad C_*(\psi)=\inf_\omega C_\omega(\psi).
$$
Equivalently $C_\omega$ is the squared product overlap of
the unnormalized filtered tensor
$(\bigotimes_i\omega_i^{-1/2})\psi$, maximized over unit
local vectors.

**Lemma 2.** For any trace-preserving separable channel with
target $\Gamma_{q,D}$,
$$
                       F\le C_*(\psi)^{1/(q-1)}/D .           \tag{2}
$$
Here separability means that the Kraus operators can be taken
in product form $K_z=\bigotimes_i K_{iz}$. In particular
this covers LOCC, and the inequality also passes to limits.

**Proof.** Adapt [4, Eqs. (114)–(122)] by replacing the local
maximally mixed states. For a branch set
$$
 p_z=\|K_z\psi\|^2,\quad r_z=\operatorname{Tr}K_z
             (\bigotimes_i\omega_i)K_z^*,\quad
 b_j=\langle j|^{\otimes q} K_z\psi,\quad
 t_{ij}=\langle j|K_{iz}\omega_i K_{iz}^*|j\rangle .
$$
Then $|b_j|^2\le C_\omega\prod_i t_{ij}$, including zero
rows. Hence
$$
     (\sum_j|b_j|^{2/q})^q\le C_\omega\prod_i\sum_j t_{ij}
                  =C_\omega r_z,\qquad
     \sum_j |b_j|^2\le p_z .
$$

\newpage

Hölder interpolation gives
$$
  |\sum_j b_j|^2
 \le (\sum_j|b_j|^{2/q})^{q/(q-1)}
                        (\sum_j|b_j|^2)^{(q-2)/(q-1)}
 \le (C_\omega r_z)^{1/(q-1)}p_z^{(q-2)/(q-1)} .
$$
For $q=2$ omit the last factor. Divide by $D$ and sum over
branches. Hölder and $\sum_z r_z=\sum_z p_z=1$ give (2)
after taking the infimum. This step needs no assumption that
the same branch is good for the input and the comparison.


**Proof of Theorem 1.** Use $\omega_i=\operatorname{diag}
(2/3,1/3)^{\otimes n}$ at all three parties. Filtering
multiplies each one-copy amplitude by $\sqrt{27/4}$.
The maximum squared product overlap of $W^{\otimes n}$ is
$(4/9)^n$ by [3, Proposition 12]; we also prove the needed
norm directly in §4. Thus $C_\omega=3^n$.

Conversely let the three parties use the same unit vector
$$
           v=\bigotimes_{k=1}^n
                 (|0\rangle+e^{it_k}|1\rangle)/\sqrt2 ,
$$
with independent uniform phases $t_k$. For every realization
the numerator of the ratio defining $C_\omega$ is $(3/8)^n$.
But $\mathbb E |v\rangle\langle v|=I/2^n$. For arbitrary
local densities, even coupling all copies, some realization
has $\tfrac13\sum_i\langle v|\omega_i|v\rangle\le2^{-n}$.
The product in the denominator is then at most $2^{-3n}$.
This proves
$$
                            C_*(W^{\otimes n})=3^n.
$$
Now use (2). This optimality concerns the comparison constant;
it does not assert equality of the optimal fidelity with (1).

In particular the local weighting matters. The uniform local
density in [4, Lemma 8.1] would give $(32/9)^n$ in place of
$3^n$. One must not replace the product overlap on grouped
copies by an unproved multiplicativity rule for general states.

\newpage

## 4. Weighted single excitations

For positive probabilities $p=(p_1,\ldots,p_q)$, let
$|W_p\rangle=\sum_i\sqrt{p_i}|e_i\rangle$ where $e_i$ is
the string with its only one at $i$. Phases can be absorbed
locally. Write $s=\sum_i\sqrt{p_i}$ and $r_i=\sqrt{p_i}/s$.

**Proposition 3.** $C_*(W_p^{\otimes n})=s^{2n}$. An optimizer
is the tensor power of $\omega_i=\operatorname{diag}(1-r_i,r_i)$
at party $i$. The result also holds for products of different
$W_p$ on the same parties, multiplying their constants.
Zero probabilities can be handled on local supports by fixing
the corresponding bit to zero.

The key scalar inequality for $r$ in the probability simplex
and nonnegative functions $f_i$ on $\{0,1\}$ is
$$
 \mathbb E\prod_i f_i(X_i)
        \le\prod_i\big(\mathbb E f_i(X_i)^2\big)^{1/2},       \tag{3}
$$
where $X=e_j$ with probability $r_j$. We give a proof to
track the exponent two, which is also needed for types.

For any probability vector $t$,
$$
 \sum_i D_{\rm bin}(t_i\|r_i)\le2D(t\|r),                    \tag{4}
$$
where $D_{\rm bin}$ compares Bernoulli laws. Indeed, for
interior $r$ the right minus left is convex on the simplex:
at interior $u$ the Hessian on $\sum_i x_i=0$ is, up to a
positive factor,
$$
            \sum_i x_i^2\left(\frac1{u_i}-\frac1{1-u_i}\right).
$$
If $u_i\le1/2$ throughout, this is nonnegative. Otherwise,
say $u_1>1/2$. For $i>1$ the coefficient is at least
$(2u_1-1)/(u_1u_i)$ because $u_i\le1-u_1$. Using
$\sum_{i>1} x_i^2/u_i\ge x_1^2/(1-u_1)$ proves the claim.
The difference vanishes with zero tangential derivative
at $t=r$, proving (4), including the boundary by continuity
on the support.

For positive $f_i$, the log of the left side of (3) equals
$$
       \max_t\big\{\sum_i\mathbb E_{\mathrm{Ber}(t_i)}
                     \log f_i-D(t\|r)\big\}.
$$
This finite Gibbs identity follows by normalizing the tilted
weights and using nonnegativity of relative entropy. Use (4)
and the same identity separately for $f_i^2$ to get (3).
Continuity includes zero function values and degenerate $r$.

\newpage

**Proof of Proposition 3.** The absolute value of the one-copy
overlap is at most $s$ times the left side of (3), taking
$f_i$ to be absolute local vector entries. The chosen densities
give exactly the squared factors on the right in the
denominator of the comparison. The same inequality holds for
functions on strings of independent trials: condition on the
first trial, apply induction to the remaining ones and apply
(3) to the resulting conditional norms. This proves the upper
bound even for arbitrary local vectors across all copies.
The reverse follows as in §3 using common flat phases:
the one-copy squared numerator is $s^2/2^q$ and the local
average density is $I/2$. A fixed bit needs only a
one-dimensional factor.

## 5. Coherent type classes

Let $\mathcal T_k$ consist of ordered partitions
$(S_1,\ldots,S_q)$ of $[n]$ into sets of sizes $k_i$,
$\sum_i k_i=n$. Define
$$
  M_k=\frac{n!}{\prod_i k_i!},\qquad
  |T_k\rangle=M_k^{-1/2}\sum_{\mathcal T_k}
                      |S_1\rangle\cdots |S_q\rangle .
$$
Each party uses its subset basis. This is exactly the
normalized type component of $W_p^{\otimes n}$.

**Proposition 4.** $C_*(T_k)=M_k$, also multiplicatively on
products of such types.

For the upper bound, take the normalized identity on each
subset space. Under the uniform law of $\mathcal T_k$,
$$
             \mathbb E\prod_i f_i(S_i)
                   \le\prod_i(\mathbb E f_i(S_i)^2)^{1/2}     \tag{5}
$$
for nonnegative functions. Indeed reveal the owner of $n$,
distributed with probabilities $k_i/n$. Given this owner,
apply induction on $n$ to the partition of the remaining
elements (start with empty sets). The $i$th conditional norm
depends on the owner only through whether $i$ owns $n$, since
the remaining subset is uniform at the required size. Thus
(3) applies to the conditional norms. This proves (5).
It includes the permutation inequality for all $k_i=1$
of Carlen, Loss and Lieb [6, Theorem 1.1]. Our use is to
control the overlap on general type components.
Equation (5) bounds the squared numerator by $M_k$ times
the comparison denominator.

\newpage

For the reverse use at each party the flat unit vector on
its subset space with phase $\exp(i\sum_{a\in S_i}t_a)$ at
$S_i$. Independent uniform phases $t_a$ give the normalized
identity on each local space on average. The squared numerator
is $M_k/\prod_i\binom n{k_i}$ since the sets partition $[n]$.
Apply the arithmetic-geometric mean argument to the numbers
$\binom n{k_i}\langle v_i|\omega_i|v_i\rangle$. The proof for
products repeats the conditional norm argument and takes
independent phases for different factors. This proves
Proposition 4.

**Theorem 5.** For $W_p$ and target dimension $D_n$ with
$\log D_n/n\to R$, every sequence of trace-preserving
separable channels satisfies
$$
 \liminf_n -\frac1n\log F_n
   \ \ge\ \min_t\left\{D(t\|p)+
               \left[R-\frac{H(t)}{q-1}\right]_+\right\}.     \tag{6}
$$
Here $t$ ranges over probability vectors, $H$ is Shannon
entropy and $[x]_+=\max(0,x)$. In particular there is an
exponential strong converse above $H(p)/(q-1)$.

**Proof.** Write $P_k=M_k\prod_i p_i^{k_i}$. The input is
the superposition $\sum_k\sqrt{P_k}\,T_k$, not the associated
mixture. For any channel the square root of the target overlap
is the seminorm obtained by applying the square root of the
pulled-back target effect to the input vector. Thus (2) and
Proposition 4 give
$$
 \sqrt{F_n}\le
 \sum_k \sqrt{P_k}\min\{1,M_k^{1/(2(q-1))}/\sqrt{D_n}\}.       \tag{7}
$$

Local embeddings of the type spaces are isometries, so
restricting inputs preserves separability and trace preservation.
With $t=k/n$ we have $M_k\le2^{nH(t)}$ by the multinomial
theorem, and $P_k\le2^{-nD(t\|p)}$. There are at most
$(n+1)^q$ summands. Substitution and squaring give (6);
the positive part is Lipschitz in the rate. For $R>H(p)/(q-1)$
the objective is positive on the compact simplex on the
support of $p$, since zero divergence would force $t=p$.

\newpage

For every grouping $\mathcal P$ into $b\ge2$ blocks, (6)
holds with $p$ replaced by the block masses $p_{\mathcal P}$
and $q$ by $b$. Indeed the normalized excitation within a
block and its vacuum give an orthonormal encoding of its bit;
a zero-mass block stays in the vacuum. The shared GHZ target
within each block can be decoded locally, only increasing the
overlap if extra registers are traced out. Consequently the
rate is at most
$$
          \min_{\mathcal P}\frac{H(p_{\mathcal P})}
                                     {|\mathcal P|-1}.         \tag{8}
$$
For three parties these are the three ordinary cut bounds and
the full entropy divided by two. For $p=(1/2,1/4,1/4)$
the latter is $3/4$, strictly below the weakest cut entropy
$h(1/4)$ and the one-copy comparison rate
$\log(1+1/\sqrt2)$ from Proposition 3.

## 6. Other Dicke states and scope

Let $|\psi\rangle$ be the uniform superposition over all distinct
permutations of a fixed string of length $q$ on $d$ symbols,
with positive multiplicities $a_j$ and $M=q!/\prod_j a_j!$.
Then
$$
                   C_*(\psi^{\otimes n})=M^n.                 \tag{9}
$$
Indeed [3, Proposition 12, Eq. (36)] gives the maximum squared
product overlap $(M\prod_j(a_j/q)^{a_j})^n$ on grouped
copies. Using local diagonal densities with entries $a_j/q$
per copy divides it by $(\prod_j(a_j/q)^{a_j})^n$.
Conversely take a common flat vector with independent phases
per symbol and copy. Every term has the same phase, giving
squared numerator $M^n/d^{qn}$ and average local density
$I/d^n$. The argument of §3 proves (9).

Thus (2) gives $F\le M^{n/(q-1)}/D$. This is not always
the best cut bound. The estimates are converses only. They
do not rule out exact stochastic conversions at higher rates
with exponentially small probability, nor do they determine
the optimal error exponent in general.

\newpage

## References

1. Q. Qian, [Physics Commons PC-90302, proposal #2891](https://github.com/OpenRSI-Foundation/physics-commons/issues/2891) and [calibration script](https://github.com/QingyunQian/OpenProblemHunter/blob/557423a80cca2b86f4279f4dc23a2f07e9f89365/proposals/w-to-ghz-locc-distillation-rate/verify.py).

2. M. Ishihara, W. Roga and M. Takeoka, [Fundamental limits of multipartite entanglement and common key distribution in quantum networks](https://arxiv.org/pdf/2611.38674v1), Theorem 1 and Eq. (S55).

3. H. Zhu, L. Chen and M. Hayashi, [Additivity and non-additivity of multipartite entanglement measures](https://arxiv.org/pdf/1002.2511v5), Theorem 5, Proposition 12 and Eqs. (36)–(37).

4. S. Shekhar and D. Elkouss, [An Entanglement Monotone for GHZ Distillation](https://arxiv.org/pdf/2611.37558v1), Lemma 8.1 and Eqs. (114)–(122).

5. J. A. Smolin, F. Verstraete and A. Winter, [Entanglement of assistance and multipartite state distillation](https://arxiv.org/pdf/quant-ph/0505038v1), Example 11.

6. E. Carlen, M. Loss and E. H. Lieb, [An inequality of Hadamard type for permanents](https://arxiv.org/pdf/math/0508096v1), Theorem 1.1.
