# A common random threshold for graph-state pairability with unequal edge probabilities

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)  
Equal contributions. Physics Commons PC-90328. December 2026.

## 1. Results

Use labelled vertex-minors. A graph is $t$-universal if it produces every graph on every prescribed set of $t$ vertices by local complementations and deletions. In particular, at $t=2k$ it produces all labelled matchings, so its graph state is $k$-pairable by single-qubit Cliffords and Pauli measurements. No routing vertices are permanently reserved.

Write $\lambda=\log_2 3$, $b=\binom t2$ and use base-two logarithms. Consider a random graph on $n=\Theta(t^2)$ vertices, with independent edges of **arbitrary, possibly different** probabilities in $[\eta,1-\eta]$, $0<\eta\le1/2$. All asymptotics are as $t\to\infty$.

**Theorem 1 (production).** If $\eta^2t\to\infty$, an absolute $C$ suffices for $t$-universality with failure probability $2^{-\Omega(\eta^2t^2)}$ when
$$
 n\ \ge\ t+\frac b\lambda+C\left(t^{3/2}
       +\frac{t}{\eta^2}\log(2+\eta^2 t)\right). \tag{1}
$$
For each fixed $\eta>0$ the following smaller size suffices with failure probability $2^{-\Omega(t^{3/2}\log t)}$:
$$
 n\ \ge\ t+\frac b\lambda+\sqrt{2/\lambda}\ t^{3/2}
                      +C_\eta t\log t. \tag{2}
$$

**Theorem 2 (obstruction).** Suppose $\eta t/\log t\to\infty$ and $t\ge(\sqrt{2\lambda}+\epsilon)\sqrt n$ for fixed $\epsilon>0$. Even **one** specified graph on **one** prescribed $t$-set is attainable with probability at most $2^{-\Omega(\eta t^2)}$. This includes adaptive Clifford and Pauli protocols for a fixed matching.

Thus whenever $\eta n^{1/4}\to\infty$, the leading threshold for both properties is $t\sim\sqrt{2\lambda n}$. More precisely use either fixed fractional slack and the nearest integer (even for matching). For pairability the size threshold is $n\sim(2/\lambda)k^2$. These are statements about the random ensemble, **not** lower bounds on optimized graphs. Whether specially designed one-qubit resources need only quasi-linear size is open.

**Comparison.** Titov [1] obtains this leading threshold for fair coins; [2] reduces the all-target overhead by square blocks. Our matching-specific second term [3] uses fair edges. Ascoli et al. [4] introduced the threshold conjecture, and Chao and Xu [5] obtain an order $\eta\sqrt n$ guarantee for identically distributed edges in a wider sparsity range. We use [1]'s core and amplification, and the quadratic-character perspective of [5]. We prove a conditional estimate for two biased Gram matrices together and a separate fixed-target obstruction not relying on uniform stabilizers.

\newpage

## 2. Gram characters with side information

All linear algebra is binary. Write $[D]$ for the strict upper triangle. Below, biased bits are independent with biases in the indicated interval; here bias means the probability of one. We use two elementary estimates.

**Spreading.** If a linear map has rank $h$, then on a vector of biased bits plus any fixed translate its output has weight at least $\eta h/2$ except with probability $2^{-\Omega(\eta h)}$. To see this, select $h$ independent output rows. For any subset of $j$ of them, the probability that all vanish is at most $(1-\eta)^j$, by conditioning on the inputs outside a pivot set of $j$ columns. Hence for $Z$ the number of zeroes among the $h$ rows, $\mathbb E(1+x)^Z\le (1+(1-\eta)x)^h$ for $x\ge0$, by expansion. The usual binomial Chernoff bound follows. Equivalently $\mathbb E\,2^{-(h-Z)}\le(1-\eta/2)^h$.

**Quadratic signs.** A quadratic polynomial of polar rank $H$ has absolute sign expectation at most $4\cdot 2^{-c\eta^2 H}$ for an absolute $c>0$, uniformly in all affine terms. Here the polar matrix is that of $f(x+y)+f(x)+f(y)+f(0)$. This is related to [5, Lemma 2.1]. For a direct proof reveal a random set of coordinates to be fair with independent probabilities $2\eta$; the remaining independent bits have suitably adjusted biases. This gives the original law (all fair if $\eta=1/2$). Couple this set to contain two independent Bernoulli-$\eta$ sets, since their union has inclusion probability $2\eta-\eta^2$. Among $H$ independent rows the first set selects at least $\eta H/2$ except with probability $e^{-\eta H/8}$. Choose independent columns on these rows; the second set retains at least $\eta^2 H/4$ except with additional probability $e^{-\eta^2 H/16}$. Therefore the principal restriction to the fair set has at least that rank except on those events. Conditional on all other data, the squared sign average over the fair bits is bounded by the fraction of shifts in the polar radical, by averaging over a pair of inputs with uniform difference. This proves the claim.

**Lemma 1 (two Gram strings).** Let $X$ have $t$ independent columns of biased bits and let $T_1,T_2$ be symmetric forms of the appropriate size. Suppose each nonzero coefficient combination of them has rank at least $h$. Record arbitrary fixed linear images of each column, with at most $2t$ bits per column; let $V$ collect them. Put $Z=([X^\top T_1X],[X^\top T_2 X])$. If $\eta^2 h\ge C_0t$ for a sufficiently large absolute $C_0$, then
$$
 \mathbb E_V \max_z\left|2^{2b}\Pr(Z=z\mid V)-1\right|
                  \le 2^{-c_0\eta^2 h} \tag{3}
$$
for some absolute $c_0>0$. The same holds with a single form and $b$ in place of $2b$. The maximum is inside the average: we make no claim about every rare conditioning value.

\newpage

## 3. Proof of Lemma 1

An off-diagonal character is indexed by two alternating $t$-square matrices $K_1,K_2$, one bit above the diagonal per coefficient. Its exponent is
$$
 f(X)=\sum_{\nu=1}^2\sum_{i<j}(K_\nu)_{ij}\, X_i^\top T_\nu X_j.
$$
Let $r$ be the codimension of the common radical of the $K_\nu$, equivalently the rank of their vertical stack. We consider $r>0$. Choose $r$ coordinate vectors spanning a complement of that radical, with index set $J$. The principal restrictions $K'_\nu$ there have zero common radical: a vector in the complement orthogonal to that complement under both forms is orthogonal to the entire space.

After fixing the columns outside $J$, the polar matrix on the remaining inputs is
$$
               K'_1\otimes T_1+K'_2\otimes T_2 .
$$
Its rank is at least $\lceil r/2\rceil h$. Here is the triangular argument. Scan row indices greedily, taking a new index whenever one of its two individual rows enlarges the span of **all individual rows** taken so far. Once the span is full we have taken at least $\lceil r/2\rceil$ indices, since the union of the row spaces spans the $r$ coordinates. At each step choose a column vector annihilating the preceding rows but not the new row that enlarged the span. Compress on the left to the selected block rows and on the right by the chosen column vectors tensored with identity. Above the diagonal all blocks are zero. Each diagonal block is a nonzero combination of the $T_\nu$, of rank at least $h$. Taking a nonsingular $h$-minor in each diagonal block proves the rank bound. A full product $rh$ is not required.

Condition again on all columns outside $J$. For any fixed value of $V_J$, the indicator specifying it has a Walsh expansion of coefficient absolute sum at most one, by expanding each linear bit constraint. Multiplying by this indicator adds only affine phases term by term. Thus the quadratic bound in §2 gives
$$
 |\mathbb E[(-1)^f{\bf1}_{V_J=v}\mid X_{J^c}]|
 \le 4\cdot 2^{-c\eta^2 rh/2}.
$$
Sum over at most $2^{2tr}$ values, then average over $X_{J^c}$. Since that conditioning includes $V_{J^c}$, conditional Jensen bounds $\mathbb E_V|\mathbb E[(-1)^f\mid V]|$ by the same sum. This is where we pay only for the $r$ selected columns rather than all $t$.

The number of character pairs at this rank is at most $2^{3tr}$ by factoring the stacked $2t$ by $t$ matrix through dimension $r$. Fourier inversion and the triangle inequality bound the left of (3) by
$$
                 4\sum_{r=1}^t 2^{5tr-c\eta^2 rh/2}.
$$
This gives (3) with room in the constants. For one form ignore the second coefficient matrix; the same proof applies.

\newpage

## 4. A usable core with dense lifts

Fix a prescribed terminal set of size $t$. Partition the other vertices, without looking at edges, into an $m$-vertex core and $R$ fresh blocks of $t$ vertices, discarding any surplus. Our choices will have $m\sim b/\lambda$. Write the adjacency on terminals and core as
$$
                   \begin{pmatrix}A&B^\top\\B&C\end{pmatrix}.
$$
A core word in $\{*,0,1\}^m$ deletes the stars and changes the active diagonal by the bits shown. When the active matrix is invertible call the word usable, and let $P_a$ be its inverse extended by zeros. We use [1, §1]:
$$
 [A+B^\top P_a B]\ \text{is attainable},\qquad
 \operatorname{rank}(P_a+P_{a'})=\operatorname{dist}(a,a'). \tag{4}
$$
Indeed diagonal bits are virtual. A diagonal-one Schur pivot is a local complementation and deletion off the diagonal. With zero diagonal an edge gives a swap pivot by three alternating local complementations followed by deletion: exterior incidence vectors $v,w$ contribute the squares of $v,v+w,w$, summing to the two cross products. The invertible remainder permits iteration, even with additional vertices left untouched. For the rank identity, in the kernel write $P_a x=P_{a'}x=y$. The common output is free on equal active letters and zero elsewhere, by comparing the two active equations. It determines $x$ on the union, with the common stars free in $x$.

Let $D=\lceil K_0t/\eta^2\rceil$ for an absolute constant $K_0$ larger than $C_0$ and sufficiently large below. Then $D=o(m)$. Greedily pack ternary words of weight (active size) at least $m/2$ at mutual distance at least $3D$. We retain at least
$$
      2^{\lambda m-O(D\log(m/D))}
$$
words: the eligible fraction tends to one by the binomial tail, and balls have size at most $(2em/(3D))^{3D}$ by bounding the generating polynomial $(1+2z)^m$ at $z=3D/(2m)$.

For any of these fixed words of weight $l$, nullity $j$ requires an invertible principal pivot of order $l-j$ and a zero remaining Schur complement. Coordinate vectors forming a basis modulo the radical give such a pivot. For each proposed pivot the $\binom j2$ remaining edges are still independent when all other entries are fixed. Therefore the probability is at most
$$
             \binom lj(1-\eta)^{\binom j2}. \tag{5}
$$
Union over all words and $j>D$ gives at most $2^{-\Omega(t^2)}$, since $\eta D^2\ge K_0^2 t^2$ and $m\le t^2$ eventually. Given $C$ outside that event, change at most $D$ active sites per word to stars by choosing such a pivot deterministically. We have distinct usable words separated by $D$, with rank at least $m/3$. The fraction of ordered distinct pairs at distance below $m/4$ is $2^{-\Omega(m)}$, by the ball bound $2^m2^{m/4}$ divided by the number of retained words.

\newpage

## 5. A square fresh block

Expose $B$ next. For any repaired word and $y\ne0$, $P_a B y$ has weight at least $\eta m/8$ except with probability $2^{-\Omega(\eta m)}$, by exposing one column of $B$ last and using spreading. For pairs at distance at least $m/4$, the same is true for
$$
                   P_a B y+P_{a'}B y',\qquad(y,y')\ne(0,0).
$$
Indeed choose a column with nonzero coefficient pair; its multiplier has rank at least $m/4$ by (4). Union over the at most $2^{2t}$ coefficient pairs costs little because $\eta m\gg t$. Markov's inequality applied to the fractions of bad words and bad long pairs gives the following, except with probability $2^{-\Omega(\eta m)}$. Discard a $2^{-\Omega(\eta m)}$ fraction of words so that the single-word property always holds. Among the remaining $K$ words all but a $2^{-\Omega(\eta m)}$ fraction of ordered distinct pairs are long and satisfy the pair property. The earlier logarithmic size bound for $K$ remains valid.

Fix any such good core including $B,A$. A fresh block has new incidence columns $X=\binom{X_S}{X_E}$ to terminals and core and internal adjacency $D_0$. For each word put
$$
 H_a=A+B^\top P_aB,\qquad V_a=X_S+B^\top P_aX_E,\qquad
 D_a=D_0+X_E^\top P_aX_E+\operatorname{diag}(d_a)
$$
where $d_a$ are independent uniform strings across words, choosing legal diagonal switches. For a fixed labelled target $J$, count a hit when $V_a,D_a$ are invertible and $[H_a+V_aD_a^{-1}V_a^\top]=J$. By (4) twice this is attainable after deleting all other blocks.

Compare first to an ideal law with $V_a,D_a$ independent uniform square and symmetric matrices, respectively. For fixed invertible $V_a$, the conditional hit probability is between $2^{-b-t}$ and $2^{-b}$. Indeed, on nonsingular symmetric matrices the map $D\mapsto V_a D^{-1}V_a^\top$ is bijective. Each graph has at least one nonsingular completion because the multilinear determinant in its diagonal bits contains their full product with coefficient one. There are at most $2^t$ completions. A uniform square coupling is invertible with probability $\prod_{i=1}^t(1-2^{-i})>1/4$ (multiply the first two factors and bound the rest by one minus their geometric tail). Denote the ideal hit mean by $p_a$; thus
$$
                        2^{-b-t}/4\le p_a\le 2^{-b}. \tag{6}
$$

Under the real law, $V_a$ has pointwise relative error $2^{-\Omega(\eta^2m)}$ from uniform. Each nontrivial character in one column has at least $\eta m/8$ contributing core bits, hence bias at most $(1-2\eta)^{\eta m/8}$. Sum at most $2^t$ biases and multiply over the $t$ independent columns. The pair version for nonexceptional pairs uses $2^{2t}$ characters, with the same conclusion since $\eta^2m\gg t$.

\newpage

## 6. Conditional variance and amplification

To compare $D_a,D_{a'}$ given the couplings, fix even the fresh internal graph $D_0$; its edges need not be fair. Use (3) for $0_t\oplus P_a$ and $0_t\oplus P_{a'}$, with the two couplings as side information. Adding the fixed off-diagonals of $D_0$ just translates, and the switches supply independent fair diagonals even after all the conditioning. The averaged relative error for the symmetric matrices is at most $2^{-\Omega(\eta^2 m)}$ for a single word or nonexceptional pair, and at most $2^{-\Omega(\eta^2D)}$ for any other distinct pair.

At each conditioning value multiply the maximum relative error there by the ideal conditional hit probability. The latter is always at most $2^{-b}$ for one hit or $2^{-2b}$ for two, even for a singular coupling where it vanishes. Average this bound and then use the comparison of coupling laws in §5 where applicable. With $I_a$ the hit indicator this yields
$$
 \begin{aligned}
 \mathbb EI_a&=p_a(1\pm 2^{-\Omega(\eta^2m)}),\\
 \mathbb E I_a I_{a'}&\le p_a p_{a'}(1+2^{-\Omega(\eta^2m)})
                        &&\text{for nonexceptional pairs},\\
 \mathbb E I_a I_{a'}&\le 2\cdot2^{-2b} &&\text{for all distinct pairs}.
 \end{aligned}
$$
The first two lines absorb the factor at most $16\cdot2^{2t}$ from (6), since $\eta^2m/t\to\infty$. In the last line we do not need any regularity of the joint coupling.

For $Y=\sum I_a$ the variance over squared mean, hence also the conditional probability of no hit, is bounded by
$$
              8\cdot 2^{b+t}/K + 2^{-\Omega(\eta^2m)}. \tag{7}
$$
Indeed charge identical words to the reciprocal mean, use the relative estimate on ordinary pairs and absorb the $O(2^{2t})$ loss on the exceptional fraction.

For (1) take $m=\lceil b/\lambda+C_1(t^{3/2}+D\log(2+\eta^2t))\rceil$, $R=\lceil C_2\max(\sqrt t,\eta^{-2})\rceil$. This gives $m\sim b/\lambda$, $\log(m/D)=O(\log(2+\eta^2t))$, so with $C_1$ large (7) is at most $2^{-\Omega(\min(t^{3/2},\eta^2t^2))}$. The fresh blocks are independent given the core. Choose $C_2$ large so that failure on all blocks costs at most $2^{-t^2}$. The total $t+m+Rt$ fits (1). Union over $2^b$ targets, charge a bad core once per terminal set and union over at most $n^t$ sets. Since $\eta m\gg t\log t$, this gives the stated probability. Graph failure forces failure for all switch coins.

For (2) take $a=(2\lambda)^{-1/2}$, $m=\lceil b/\lambda+a t^{3/2}+C'_\eta t\log t\rceil$, $R=\lceil a\sqrt t\rceil$. As in [2], for $C'_\eta$ large (7) is at most $2^{-\lambda a t^{3/2}-t\log t}$. Now $\lambda a^2=1/2$ pays for all targets and $a t^{3/2}\log t$ absorbs the terminal-set count. This proves Theorem 1.

\newpage

## 7. A necessary test that includes singular measurement words

For the converse fix the terminal set and a target. In binary symplectic coordinates a graph state up to signs is the Lagrangian $z=Gx$. Local Cliffords act independently by one of six invertible two-square matrices per site. Thus there are at most $6^t$ possible acceptable terminal Lagrangians $F$. This includes a matching target up to local Clifford Bell frames. Take any nonzero branch of a successful adaptive protocol. Operations on distinct sites commute once the branch is fixed. Local Cliffords at discarded sites can be absorbed into the axes of the Pauli measurements; signs of outcomes change no subspace. A vertex-minor protocol also has this form [1,6,7]. For a fixed branch, intersect the initial stabilizer with the requirement that the measured pairs lie on the indicated Pauli lines and project onto terminals. This gives the terminal Lagrangian: for the direct sum $M$ of the measured lines, the commuting space in the initial Lagrangian $L$ has dimension $t+\dim(L\cap M)$ and projection kills exactly $L\cap M$.

Delete $Z$ measurements (the stars, where $x_i=0$). For active vertices the constraints are $z_i=w_i x_i$ for the bits of the word. Add those bits on the active diagonal. Let the resulting active matrix have rank $l$ and nullity $r$. Choose a nonsingular principal pivot of order $l$ as in §4, leaving $r$ residual vertices. **Enumerate** the choices, rather than conditioning on the rank. For a proposed pivot, expose just that principal matrix and require it invertible. With $P$ its inverse, the Schur matrix on terminals and residual sites is
$$
 \begin{pmatrix}H&Y^\top\\ Y&0\end{pmatrix}
       =A'+B'^\top P B'. \tag{8}
$$
Here $A'$ is the original block there, including the residual diagonal bits; $B'$ consists of the independent pivot-to-outside edges. The zero residual square is a necessary event, not yet conditioned on. In particular its off-diagonal alone costs at most $(1-\eta)^{\binom r2}$ after fixing $B'$.

Solving the active equations gives
$$
       F=\{(x,Hx+Y^\top v):Yx=0,\ v\in\mathbb F_2^r\}.
$$
Let $U$ be a basis matrix of the $x$ projection of the fixed $F$, with $s$ columns and $s$ identity rows (use a systematic basis). Necessarily $s\ge t-r$, $YU=0$ and $U^\top H U$ is prescribed: pair each basis vector with the second coordinate of a fixed lift of each other vector to $F$. Choose the first $t-s$ residual coordinate vectors alongside these $s$ basis columns, giving a $(t+r)$ by $t$ matrix $W$ with $t$ identity rows. Then the off-diagonal of the compression of (8) by $W$ is prescribed entirely by $F$. This works also at $s=0$ and $s=t$.

\newpage

## 8. Two estimates for biased columns

In (8) condition also on the columns of $B'$ outside the chosen identity rows of $W$. Then $X=B'W$ consists of $t$ independent $l$-columns of independent biased bits with fixed shifts. The off-diagonal of $W^\top A'W$ contains a fresh independent edge per pair: each edge between the chosen identity rows contributes to exactly its own pair. Fix all other entries of $A'$. We can therefore charge at most $(1-\eta)^b$ for the necessary test, by exposing $X$ first. Alternatively fix all of $A'$ and require
$$
                       [X^\top P X]=\text{prescribed string}. \tag{9}
$$
We need estimates on (9) for arbitrary invertible symmetric $P$, all shifts and all strings. Assume $\eta t/\log t\to\infty$.

**Dense combinations.** For a group of $h$ columns with $\eta h$ sufficiently large use a binary linear code on their indices of minimum weight $d_0=\lceil2/\eta\rceil$ and dimension $h-o(h)$ if $\eta h\to\infty$. Indeed, a random parity map with $\lceil\log_2\sum_{i<d_0}\binom hi\rceil+1$ rows avoids every nonzero forbidden word with positive probability. The row count is $o(h)$ by the binomial bound. Each fixed nonzero code combination has independent coordinates with maximum atom at most $(1+e^{-4})/2$, by multiplying sign expectations. Applying $P$ and adding any fixed vector preserves the maximum point mass. Since a ball of radius $l/10$ has size at most $2^{0.48l}$ by the binary entropy bound, the resulting vector has weight below $l/10$ with probability at most $2^{-0.4l}$.

Conversely, $j$ independent functionals on a new column, whose every nonzero combination has weight at least $l/10$, take any prescribed values with probability at most
$$
                 2^{-j}+\exp(-\eta l/5), \tag{10}
$$
by Fourier inversion on $j$ bits.

**Large pivot estimate.** Uniformly for $l\ge\delta t^2$ with any fixed $\delta>0$, the probability in (9) is at most $2^{-b+o(t^2)}$. Split columns into consecutive groups of $h=\lfloor\sqrt{t/\eta}\rfloor$ and ignore a final short group. Thus $h=o(t)$, $\eta h\to\infty$. On each group take the same code of dimension $k=h-o(h)$. Keep the functionals given by $P$ times the code combinations of previously accepted groups. Accept a new group if adjoining its functionals preserves weight at least $l/10$ for every nonzero formal combination. Conditional on any past, rejection costs at most $2^{t-0.4l}$, by union over new combinations including earlier shifts. Earlier-only combinations are already good.

\newpage

For a prescribed pattern of accepted and rejected groups, charge each rejection that probability, dropping its bit tests. At an accepted group after $g$ acceptances, ignore the acceptance requirement itself when bounding the probability of the required pairings. Each of its $h$ columns must pair as prescribed with $gk$ preceding functionals. By (10) this costs at most $2^{-hgk+h}$ since $\eta l\gg t$. This bounds the joint step probability given any history realizing the preceding pattern. If there are $H_0=\lfloor t/h\rfloor$ groups of which $z$ are rejected, the negative log cost is at least
$$
 hk\binom{H_0-z}{2}-t+z(0.4l-t).
$$
The difference from the all-accepted pairing count is at most $zhkH_0\le zht$, absorbed by the rejection cost. Since $hk\binom{H_0}{2}=b-o(t^2)$ and there are at most $2^{H_0}$ patterns, the large pivot estimate follows.

**Intermediate pivot estimate.** Suppose $t\le l\le\delta t^2$, $\delta$ a sufficiently small fixed constant. Write $f=\log_2(e t^2/l)$, choose a large absolute constant $A_0$, and form $J=\lceil A_0 f\rceil$ groups of $h=\lfloor t/(2J)\rfloor$ columns each. Leave at least $t/2$ other columns for independent tests. Since $\eta h\to\infty$ uniformly, each group has a code of dimension at least $h/2$. Take a subcode of dimension
$$
                    j=\left\lfloor\min(h/2,\eta l/10)\right\rfloor .
$$
A group fails to furnish $j$ functionals of minimum weight $l/10$ with probability at most $2^{j-0.4l}\le2^{-0.3l}$. The groups are independent. If one succeeds, choose the first such group using only their columns. Each test column must meet its $j$ prescribed pairings, costing at most $2^{-j+1}$ by (10). We have proved
$$
      \Pr(\text{(9)})\le 2^{-0.3lJ}+2^{-(j-1)t/2}. \tag{11}
$$
For any fixed $M_0$ this is at most $2^{-M_0 lf}$ by choosing first $A_0$ large enough, then $\delta$ small enough. Indeed $t\eta/f\to\infty$ and $t^2/(l f^2)$ is uniformly arbitrarily large for sufficiently small $\delta$, by $x\log^2(e/x)\to0$. These comparisons also absorb floors and the factor two. All choices are independent of the specific pivot and target.

\newpage

## 9. Counting all branches

We now prove Theorem 2. The gap assumption implies $\lambda n\le b-\Omega_\epsilon(t^2)$ and $n\le t^2$ eventually. For fixed $l,r$, the number of words with distinguished pivot, including the terminal frame, is at most
$$
      6^t\binom{n-t}{l+r}4^{l+r}.
$$
For each active vertex record its diagonal bit and pivot membership. The tests from §§7–8 are necessary for a **specified** choice. All probability estimates use unconditioned edges except those explicitly exposed, without conditioning on the selection of a maximal pivot.

1. **Many residuals.** If $r\ge r_0=\lceil 10t/\sqrt\eta\rceil$, sum the residual-square bound over at most $6^t5^{n-t}$ choices. This costs $2^{-\Omega(t^2)}$. Here $r_0=o(t^2)$.
2. **Small pivot or residuals dominating the pivot.** If $l<t$ or $r\ge l$, the log count for fixed sizes is $O((t+r)\log t)$. Use the smaller of $(1-\eta)^b$ and $(1-\eta)^{\binom r2}$; it is $2^{-\Omega(\eta(t+r)^2)}$. This absorbs the count since $\eta t/\log t\to\infty$.
3. **Intermediate pivot with $r<l$.** For $t\le l\le\delta t^2$ the log count is at most $C_3 lf$ with an absolute $C_3$, by the binomial bound, since $l\le l+r\le2l$. Take $M_0>2C_3+2$ in (11). Both (11) and $(1-\eta)^b$ bound the same event. Their geometric mean is also an upper bound; it pays for the count and retains $2^{-\Omega(\eta t^2)}$. No independence between these two tests is used.
4. **Large pivot.** When $l\ge\delta t^2$ and $r<r_0$, count the $3^{n-t}$ words first, then mark the residual coordinates in at most $\sum_{i\le r_0}\binom ni=2^{o(t^2)}$ ways. This distinction avoids spending another constant times $t^2$ bits on pivot choices. The large pivot estimate gives total cost at most
$$
                   2^{\lambda(n-t)+t\log 6+o(t^2)-b}
                                  =2^{-\Omega_\epsilon(t^2)}.
$$

Summing over polynomially many sizes preserves the claimed exponent. This completes both theorems. In particular a random graph with biased but independent edges cannot support even one prescribed matching with high probability above the threshold in Theorem 2. The conclusion is distributional and gives no comparable estimate for a designer allowed to correlate the edges.

\newpage

## 10. Independent checks and limitations

The argument is asymptotic and uses no numerical conjecture. The accompanying Python programs test separate steps over the binary field.

* **Two characters.** We computed the rank after passing to a coordinate complement in 418,068 cases with two alternating coefficient matrices and two symmetric multipliers. The triangular lower bound held throughout. A stronger product bound $rh$ failed in 21,672 cases. For example, in order three take the alternating single edges $12,13$ and as multipliers take the identity of order two and $\left(\begin{smallmatrix}1&1\\1&0\end{smallmatrix}\right)$. The common radical is zero and $h=2$, but the block rank is four. We also recovered all 64 conditioning numerators in a biased affine test from a Fourier calculation on only two of the three columns.
* **Singular words.** In 34,560 cases direct enumeration of the stabilizer projection agreed exactly with (8) and the forced compressed entries of §7. The examples include residual dimension $r=2$ with $t-s=0,1,2$. Replacing the inequality $t-s\le r$ by equality would be incorrect.
* **Grouping.** We checked exponential moments and Fourier bounds on 8,001 independent row pairs with nonidentical bit probabilities. A countertest shows why one must control the minimum weight over the whole nonzero span. We also verified the rejection accounting on 16,382 patterns of groups and counted marked words independently through 11 sites.

We do not claim a practical size cutoff, an efficient algorithm to find measurements, a sharp window for the biased model, or a resolution of the quasi-linear construction question.

## References

1. D. Titov, [The counting constant for random vertex-minor universality](https://github.com/DTitovAI/physics-commons-research/blob/2ce5058163e6f9bc9a1af47c5f07e2f858170b07/pc-90328-random-universality/proof.md), [PC-90328, submission 3282](https://github.com/OpenRSI-Foundation/physics-commons/issues/3282). See also the [character comparison](https://github.com/DTitovAI/physics-commons-research/blob/2ce5058163e6f9bc9a1af47c5f07e2f858170b07/pc-90328-random-universality/review.md).
2. X. Zhang and Z. Cui, [review 3328](https://github.com/OpenRSI-Foundation/physics-commons/issues/3328), square fresh blocks in the fair model.
3. X. Zhang and Z. Cui, [The linear term in random graph-state pairability](https://github.com/DelicateNorman/pc-90328-window/blob/9d115f8807d28c1045f2ba592bd8da21f9acf149/submission/proof.md), [submission 3305](https://github.com/OpenRSI-Foundation/physics-commons/issues/3305).
4. R. Ascoli, B. Frederickson, S. Frederickson, C. McFarland and L. Post, [Almost all graphs are vertex-minor universal](https://arxiv.org/abs/2602.09049v2), Theorem 1.1 and Conjecture 5.3.
5. T.-W. Chao and Z. Xu, [Vertex-minor universality of a random graph](https://arxiv.org/abs/2603.13600v3), Theorem 1.3 and Lemma 2.1.
6. M. Cautrès et al., [Vertex-minor universal graphs for generating entangled quantum subsystems](https://arxiv.org/abs/2402.06260).
7. N. Claudet, M. Mhalla and S. Perdrix, [Small k-pairable states](https://arxiv.org/abs/2309.09956), particularly Proposition 5. See the [problem statement](https://github.com/OpenRSI-Foundation/physics-commons/issues/3035) for the one-qubit formulation.

**AI assistance.** OpenAI Codex (gpt-6.3-astra xhigh) for research, mathematical analysis, verification and writing. Both listed contributors provided supervision and computing resources equally.
