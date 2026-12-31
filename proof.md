# Two extremal rates in one fermionic marginal fiber

SecretRenko · v0.1 · [Status and references](README.md)

## 1. Statement

All logs are base two unless written ln. Take $4L$ electrons and $4L$ ordered orthonormal spatial orbitals with two spin modes each. Each consecutive group of four orbitals has a two-dimensional subspace $V$ with single occupancy and total spin zero. For any sequence $3\le k=k_L=o(L)$ let $\mathcal F_L$ consist of normalized pure states with exactly the full fermionic $k$-particle density matrix of $2^{-L}I_{V^{\otimes L}}$ embedded in the fixed-number space. Use increasing mode subsets as indices and trace $\binom{4L}{k}$. Contraction fixes all lower orders.

Independently in every block choose $12|34,13|24$ or $14|23$, keeping site 1 on the left. Write $Y_x$ for the spin coefficient matrix on cut $x$. Let $r$ be the least matrix rank within Frobenius distance $\epsilon$ of $Y_x$. For $f=L^{-1}\log\max(1,r)$ define

$$
A_L=\min_{\psi\in\mathcal F_L}\max_x f(\psi,x),\qquad
B_L=\max_{\psi\in\mathcal F_L}\min_x f(\psi,x).
$$

The approximate matrix can depend on the cut. For $\epsilon=L^{-1/4}$ or any fixed $0<\epsilon<1$ the claimed limits are

$$
A_L\to a=4/3,\qquad B_L\to c=1+\tfrac12\log 3 .
$$

Both witnesses can be real. For a second problem take real states, $\epsilon=L^{-1/4}$, $0\le s<6$, $q=\lfloor sL\rfloor$, and minimize the rank of $Z$ subject to

$$
Y_x=Z+G+E,\qquad Z\in 2^{-6L}\mathbb Z,\quad G\in 2^{-q}\mathbb Z,\quad \|E\|_F\le\epsilon .
$$

The lattices act entrywise. Use a real singlet/triplet basis on each side of each pair split. For each ordinary limit $C=a,c$ respectively, the corresponding arithmetic limit equals $C$ if $s\le C/2$ and zero otherwise. The positive branches hold in arbitrary real orthogonal bases on the two sides. The zero branches use the specified basis.

All existence assertions concern sufficiently large $L$ and count every auxiliary block.

## 2. Reduction to a sequential experiment

The nonnegative operator

$$
K=\sum_i(n_i-1)^2+\sum_b\left(\sum_{i\in b}\mathbf S_i\right)^2
$$

has at most two-body terms and vanishes on the reference support. Thus every admissible state belongs to its kernel $V^{\otimes L}$. In this space, RDM entries changing the occupied spatial subset vanish. The remaining entries are spin density matrix entries up to fixed ordering signs, since each spatial site contains exactly one electron. Likewise mode reordering for a cut gives a fixed sign. Independent block rotations act trivially on the code space. Twirling a block with just one observed spin factors that spin out as $I/2$. Consequently it suffices to make every set of up to $t=\max(4,\lfloor k/2\rfloor)$ logical blocks maximally mixed. At most that many observed blocks can contribute two or more sites.

Write $[ij]$ for the normalized antisymmetric spin pair. The real vectors $d_i=[12][34],[13][42],[14][23]$ in order $i=0,1,2$ have pairwise inner product $-1/2$ by expansion. For split $i$, complete $d_i$ by a real orthogonal unit vector. The latter couples two triplets to spin zero, with three equal Schmidt weights by rotation invariance. The two sectors are orthogonal on both sides. Thus in the corresponding logical product basis the coefficient $c_x(z)$ for a binary string of weight $J$ gives

$$
\lambda=|c_x(z)|^2/3^J\quad\text{with multiplicity }3^J .
$$

These are the squared singular values. The amplitude matrix is diagonal up to a fixed signed permutation in coupled coordinates. The ordinary rank retains the least number of weights with mass at least $1-\epsilon^2$ by singular value truncation.

Choose each direction uniformly, measure its logical basis and split each triplet outcome uniformly into three labels. Conditional on the cut, the string probabilities are the weights above. Given past outcomes the next block has some logical density matrix. Its singlet probabilities satisfy $2p_i-1=r\cos(\phi+2\pi i/3)$ for $0\le r\le1$ by the Bloch representation. The conditional information per step excluding the uniform direction has mean at least

$$
\frac13\sum_i[h_2(p_i)+(1-p_i)\log 3]\ge \tfrac23 h_2(1/4)+\tfrac12\log 3=a .
$$

Indeed the expansion of $1-h_2((1+u)/2)$ has positive coefficients $1/[(\ln2)2j(2j-1)]$ on $u^{2j}$ for $j\ge1$ and converges at the endpoints. Each even cosine power has nonnegative Fourier coefficients, and averaging the three shifts deletes frequencies not divisible by three. All averaged even moments are maximized at $r=1,\phi=0$. Also $\sum_i p_i=3/2$.

## 3. Universal bounds including the lower endpoint

Let $X_i$ be minus the log of the sampled conditional probability given the past and current direction. Then $\sum X_i=-\log\lambda$. Center each increment given the past before drawing the current direction. The resulting martingale sum $M$ has second moment of order $L$ and fourth moment $O(L^2)$. Here are details. Conditional moments through order four are bounded uniformly since $w|\log w|^j$ extends continuously to zero. Conditional variance is uniformly positive by compactness. Zero variance would require all positive outcomes across all directions to have the same probability. For any direction this requires $p_i$ equal to 1, 0 or 1/4, with respective outcome probabilities 1, 1/3 or 1/4. The directions would all have to be of the same type, contradicting their sum. Variances add. Expanding the fourth power after one centered increment removes the linear term in that increment and bounds the expected increase by a constant times $1+\mathbb E M_{i-1}^2$.

Chebyshev therefore gives $\Pr[-\log\lambda<(a-\delta)L]=o(1)$ for fixed $\delta>0$. Averaged over cuts, the mass retained by any $2^{(a-2\delta)L}$ outcomes per cut is at most this probability plus $2^{-\delta L}$. This proves the ordinary lower bound for $A_L$.

For the arithmetic endpoint we need more. Moment interpolation gives $\mathbb E|M|\ge(\mathbb E M^2)^{3/2}/(\mathbb E M^4)^{1/2}=\Omega(\sqrt L)$. Its positive part has half this expectation. Splitting at a small constant times $\sqrt L$ and using Cauchy–Schwarz on the upper part gives $\Pr[M\ge d\sqrt L]\ge\eta$ for fixed $d,\eta>0$. Hence some cut has at least $\eta$ mass on weights at most $2^{-aL-d\sqrt L}$. Any vanishing-error approximation on that cut requires log rank at least $aL+\Omega(\sqrt L)$.

Conversely the conditional probability of a triplet averaged over directions is always $1/2$. Thus $J$ has binomial law with parameters $L,1/2$ in the joint experiment. The fourth central moment is $(3L^2-2L)/16$. Some cut discards mass $O(1/L)$ on removing $J>L/2+L^{3/4}$. The retained count is at most $2^L3^{L/2+L^{3/4}}$. This proves the ordinary upper bound for $B_L$ with error slack.

## 4. A real state with a uniform upper bound over cuts

Put $D=\lceil t\log(3eL/t)+\log(L+1)+5\rceil=o(L)$, $B=16D$, $m=L-B$. We use $\sum_{j=0}^t\binom Lj3^j<2^D$, from $\binom Lj\le(eL/j)^j$ and monotonicity of $(3eL/j)^j$ on this range.

Take $m$ columns sampled independently in a ternary space of dimension $d=\lceil D/\log 3\rceil$. The probability of any nontrivial dependence on at most $t$ columns is bounded by $3^{-d}\sum_{j=1}^t\binom mj2^j<1$. Fix good columns. Dotting them with each row vector gives $M=3^d\le3\cdot2^D$ words $w_i$ whose uniform distribution is independent uniform on any $t$ positions.

We need real orthonormal labels $g_i$ on the last $B$ logical blocks such that for $|S|\le t$,

$$
\operatorname{Tr}_{S^c}|g_i\rangle\langle g_j|=\delta_{ij}I_S/2^{|S|}.
$$

Choose $M$ binary strings $u_i$ of length $B$ at pairwise distance greater than $t$ by greedy packing, since $M\sum_{j\le t}\binom Bj<2^B$. For a random symmetric binary matrix $H$ with zero diagonal and independent fair upper entries set

$$
g_i(y)=2^{-B/2}(-1)^{u_i\cdot y+\sum_{j<k}H_{jk}y_jy_k}.
$$

Character orthogonality gives orthonormality. A Pauli string $X^a Z^b$ has nonzero matrix element only if $u_i+u_j=b+Ha$ by summing over $y$. For a nonidentity string supported on at most $t$ sites, distance rules this out if $a=0$. Otherwise $Ha$ is uniform on $a^\perp$ over the binary field. Indeed edges incident to one index with $a_r=1$ suffice to prescribe all other coordinates. The union bound for failure is at most $M^2 2^{1-B}\sum_{j=1}^t\binom Bj3^j<1$. Expanding in Paulis proves the label property.

Now take

$$
\psi_{\rm lo}=M^{-1/2}\sum_i\left(\bigotimes_{b=1}^m d_{w_i(b)}\right)\otimes g_i .
$$

Labels ensure normalization and eliminate cross terms on every small subset, including subsets meeting the labels. Uniform words give the remaining maximally mixed marginals because $\sum_i |d_i\rangle\langle d_i|/3=I/2$.

For each cut the number of mismatches on data blocks has mean $2m/3$ and variance $2m/9$ over rows. Remove rows above $2m/3+m^{3/4}$, without renormalizing. Orthogonality bounds squared error by $2/(9\sqrt m)$, strictly below $L^{-1/2}$ with constant relative slack for large $L$. Matched blocks have rank one and mismatched blocks rank four. Total rank is at most $M4^B4^{2m/3+m^{3/4}}=2^{aL+o(L)}$. This proves attainability for $A_L$.

## 5. A real state with a uniform lower bound over cuts

Take a binary linear code $C$ of length $L$ spanned by the all-ones vector and $D$ random rows. Both $C$ and its dual can have minimum distance greater than $t$. The chance of a low-weight combination involving a random row is at most $2^{D+1-L}\sum_{j=0}^t\binom Lj$. The chance of a nonzero low-weight dual word is at most $2^{-D}\sum_{j=1}^t\binom Lj$. Their sum is below one for large $L$.

In a real orthonormal logical basis take the conjugate states $(|0\rangle\pm i|1\rangle)/\sqrt2$. Let $Y_w$ be their product selected by a codeword. Give complementary words a common independent fair sign per pair and set

$$
\psi_{\rm hi}=|C|^{-1/2}\sum_{w\in C}\sigma_{[w]}Y_w .
$$

This is real and normalized. Distance eliminates off-diagonal terms on at most $t$ sites. Dual distance makes the projected code surjective there, giving uniform marginals.

Every real logical product basis vector from the three splits has overlap magnitude $2^{-L/2}$ with each $Y_w$. After pairing complements, the sum of squares of real sign coefficients is at most $2^{1-L}$. The Rademacher tail bound gives probability at most $2e^{-4L}$ for squared amplitude exceeding $16L\,2^{-L}$. A union bound over $6^L$ vectors fixes one sign choice valid everywhere.

For each cut the triplet bits are four-wise independent fair bits by the exact marginals. Thus $J-L/2$ has variance $L/4$ and fourth moment $(3L^2-2L)/16$. For fixed $\delta>0$, all but $o(1)$ mass has $J\ge L/2-\delta L$. Each weight there is at most $16L\,2^{-L}3^{-L/2+\delta L}$. Retaining any fixed positive mass gives the lower rate $c$ by taking $\delta$ arbitrarily small. For vanishing error the positive-part argument of Section 3 gives constant mass with $J\ge L/2+d'\sqrt L$ for some $d'>0$. The same weight bound then gives log rank at least $cL+\Omega(\sqrt L)$ uniformly. This proves attainability for $B_L$ and its endpoint estimate.

## 6. Dyadic grids and equality at the thresholds

Put $k'=\operatorname{rank}(Y_x-E)$ and $r=\operatorname{rank}Z$. If $r\le k'$, expand a nonzero minor of order $k'$ of $Z+G$ by columns. Every nonzero term uses at most $r$ columns of $Z$, so the minor is a nonzero multiple of $2^{-qk'-(6L-q)r}$. The arithmetic-geometric mean inequality applied to squared singular values bounds its magnitude by $[(1+\epsilon)/\sqrt{k'}]^{k'}$. Therefore

$$
r\ge k'\frac{\tfrac12\log k'-q-\log(1+\epsilon)}{6L-q}.
$$

When $r>k'$ the necessary rank bound already holds. For the lower extremum use the cut in Section 3 for each state. For the upper extremum use every cut of Section 5. In either case $\log k'\ge CL+\Omega(\sqrt L)$, so for $s\le C/2$ at most a factor of order $\sqrt L$ is lost. All these lower bounds survive real orthogonal changes of basis on the two sides.

For upper bounds take the truncations in Sections 4 and 3 respectively. They leave slack in the error budget. Factor the truncated matrix by splitting its singular values equally between two factors. Their operator norms are bounded. Round each factor to grid $2^{-3L}$. Each has at most $4^L$ rows and columns, so Frobenius rounding errors are $O(2^{-L})$. Their product has the required fine grid with no rank increase and exponentially small added error. Set $G=0$.

Finally in coupled coordinates both truncations remain diagonal up to signed permutation, since even a sum of retained rows lies in the logical space. The number of nonzero entries is at most $2^{CL+o(L)}$. For $s>C/2$, rounding these entries directly to the free grid costs at most $2^{(C/2-s)L+o(L)}$ in Frobenius norm. Take $Z=0$. This completes the two threshold claims.
