# PC-000664 · Energy resolution and diagonal eigenstate thermalization

A local measurement can distinguish an entire large subspace from the surrounding shell even when its energy uncertainty vanishes. The distinction between a spectral interval and a single energy is essential: the subspace constructed here need not be invariant under the Hamiltonian.

## Theorem 1 · Exponential-rank every-momentum narrow-band nonthermal subspace

Let $N=L^d$, site dimension $q\ge2$, $H=\sum_x h_x$ with translates of one fixed finite-support Hermitian density, centered by subtracting the infinite-temperature mean. Write $\tau=q^{-N}\operatorname{Tr}$, $J=\|h\|$. Exclude scalar Hamiltonians (including telescoping sums). Let $I=[-N^{3/4},N^{3/4}]$. Energies and widths below are **total**, not per site.

On the periodic torus $\Lambda=(\mathbb Z/L\mathbb Z)^d$, let $T_z$ permute tensor factors by translation and $P_k=N^{-1}\sum_z e^{-ik\cdot z}T_z$ for $k\in(2\pi/L)\Lambda$. With $S=\mathbf1_I(H)$, write $\mu_I(A)=\operatorname{Tr}(PA)/\operatorname{Tr}P$ for either $P=S$ or $P=P_k S$. In particular this is not the mean in the narrower interval. All logarithms are natural. Norms without subscripts are operator norms.

**Statement.** For any $0<\eta<\log q$, there are a fixed positive local observable $A=D_0^2$ (defined in step 4), constants $a,C>0$ and a fixed integer $s$ such that for all sufficiently large multiples of $s$ and **every** translation momentum $k$, some interval $W_k\subset I$ of length $C/L$ has a subspace $V_k\subseteq\operatorname{ran}(P_k\mathbf1_{W_k}(H))$ of dimension at least $\exp[(\log q-\eta)N]$ on which

$$\langle A\rangle_\psi-\mu_I(A)\ge a\quad(\psi\in V_k,\ \|\psi\|=1).$$

Here $\mu_I$ is either shell trace above. The interval may depend on momentum and need not be centered at zero. In particular every such vector has energy variance at most $C^2/(4L^2)$ by the midpoint bound. The local support and gap depend on $\eta$; the fraction of the shell need not be large. We make no assertion after arbitrary further symmetry resolution.

### Proof

**1. A high-entropy modulated state.** Expand $h$ in tensor products of a Hermitian one-site basis orthonormal for normalized trace, containing the identity. Combine coefficients of strings equivalent under translation. For large tori, each nonempty finite string has a free translation orbit and the orbit sums are mutually orthogonal. Indeed, a stabilizer must map one occupied site into the pattern, so has a bounded lift; its order is bounded by the support size, impossible for a nonzero bounded lift as $L$ grows. Matching two patterns likewise requires one of finitely many bounded shifts. Product orthogonality then gives squared tracial norm $N$ for each orbit sum. Some combined coefficient $b$ is nonzero; choose its representative $F$ with sign giving $b>0$. Put $D=\|F\|$. Choose $s$ so large that copies at $y\in s\mathbb Z_L^d$ are disjoint and no $h_x$ meets two. Write $c_x=\cos(2\pi x_1/L)$ and set

$$\rho=q^{-N}\prod_y(1+u c_y F_y),\qquad 0<uD<1.$$

This normalized positive product over independent clusters satisfies $\|\rho\|\le q^{-N}e^{\gamma N}$ with $\gamma=s^{-d}\log(1+uD)<\min(\eta,\tfrac12\log q)$ by decreasing $u$. By orthogonality, $\langle h_x\rangle= u\sum_y c_y\tau(h_x F_y)$, where $\sum_x\tau(h_xF_y)=b$. Thus $\langle H\rangle=0$ and $\langle H^2\rangle=O(N)$ since only bounded-distance covariances survive. Replacing all $c_y$ by $\pm1$ yields energy densities $\pm ub/s^d$, so zero is interior (packing the same grid away from a seam also works for general $L$).

For $L/s\ge3$, the grid means of $c_y$ and $c_y^2$ are zero and $1/2$ by summing roots of unity. Let $M=N^{-1}\sum_x c_x h_x$. Since each contributing $x$ lies within bounded distance of $y$, $c_x=c_y+O(1/L)$ and

$$\langle M\rangle=ub/(2s^d)+O(1/L)=m+O(1/L),\quad m>0.$$

Let $B$ be the uniform translation average of $M^2$. For a translated $M$, the same calculation gives $m\cos(2\pi z_1/L)+O(1/L)$ uniformly in the shift $z$. Positivity of variance then gives $\langle B\rangle\ge m^2/2-o(1)$. Also $0\le B\le J^2$. Antisymmetrizing gives $[H,M]=(2N)^{-1}\sum_{x,y}(c_y-c_x)[h_x,h_y]$. Only $O(N)$ overlapping pairs occur, with differences $O(1/L)$, hence $\|[H,B]\|\le K/L$ for fixed $K$.

**2. Projection costs only a polynomial.** For nonidentity translation $T_z$ its site permutation has at most $N/2$ cycles. For an elementary product $R=\otimes_i R_i$, contracting indices around cycles gives $|\tau(T_z R)|\le q^{-N/2}\prod_i\|R_i\|$. Here $F$ is itself a tensor product, so expanding $\rho$ costs at most $e^{\gamma N}$ in this bound. Each of $1,H^2,B$ has a product expansion with polynomial total norm cost. Thus for each such $O$, $|\operatorname{Tr}(\rho T_z O)|$ is exponentially small. These costs refer to sums of products of site norms, not just operator norms: if the density expansion costs $S_h$, multiplication costs at most the product of costs, so $H^2$ costs at most $N^2 S_h^2$ and $B$ at most $S_h^2$. The momentum projector $P_k$ is the character-weighted translation average. Thus $\operatorname{Tr}(P_k\rho)=N^{-1}+O(e^{-(\log(q)/2-\gamma)N})$. Since these $O$ commute with translations, the state $\sigma=P_k\rho P_k/\operatorname{Tr}(P_k\rho)$ preserves their expectations up to exponentially small errors, uniformly in $k$, and $\|\sigma\|\le 2N q^{-N}e^{\gamma N}$.

The same argument at $u=0$ shows that each momentum has dimension $(1+o(1))q^N/N$, second energy moment $O(N)$ and the tracial expectation of any fixed local observable up to $o(1)$ (use cyclicity of trace). Chebyshev discards $O(N^{-1/2})$ of that sector outside $I$, so $\mu_I(A)=\tau(A)+o(1)$, also true without projection. Likewise $\sigma$ has weight $1-O(N^{-1/2})$ in the half-sized shell.

**3. Compact energy filters.** Set $w=C/L$, $f(t)=\sqrt2\cos(\pi t)$ on $[-1/2,1/2]$, zero elsewhere, $F_r=w^{-1/2}f((H-r)/w)$. Then $\int F_r^2dr=1$. The channel $\Phi(B)=\int F_r B F_r dr$ averages $e^{itH/w}B e^{-itH/w}$ with density $|\widehat f(t)|^2$ for the unitary angular-frequency Fourier transform: compare the overlap of shifted profiles entry by entry. Explicitly, for $\widehat f(t)=(2\pi)^{-1/2}\int e^{-itx} f(x)\,dx$ and $v=(E-F)/w$, the multiplier is

$$g(v)=\int f(x)f(x-v)\,dx=\int |\widehat f(t)|^2 e^{itv}\,dt.$$

Integrating the cosine product over the common support gives $(1-|v|)\cos(\pi|v|)+\sin(\pi|v|)/\pi$ for $|v|\le1$, zero otherwise. The profile vanishes at both endpoints, so its weak derivative has no boundary masses. Plancherel gives second moment $\|f'\|_2^2=\pi^2$. Integrating the time derivative and using Cauchy–Schwarz gives

$$\|\Phi(B)-B\|\le \pi\|[H,B]\|/w\le\pi K/C.$$

Choose $C$ making this at most $m^2/16$. Write $Q_r=P_k1_{[r-w/2,r+w/2]}(H)$ and $R_r$ for the spectral projector of $Q_r B Q_r$ above $m^2/8$ on its range. Intervals not contained in $I$ contribute $o(1)$ to $\int\operatorname{Tr}(F_r\sigma F_r B)dr$ by the half-shell estimate and $B\le J^2$. Indeed any energy touched by such an interval has magnitude at least $N^{3/4}-w$, and integrating $F_r^2$ over those centers is bounded by the half-shell complement. On contained intervals the contribution below threshold is at most $m^2/8$ in total. Consequently

$$m^2/4\le J^2\int_{W_r\subset I}\operatorname{Tr}(F_r\sigma F_r R_r)dr
\le J^2 |I|\,(2/w)\|\sigma\|\sup_{W_r\subset I}\operatorname{rank}R_r$$

for large $L$, where $W_r=[r-w/2,r+w/2]$. Here $0\le F_r\sigma F_r\le(2/w)\|\sigma\|Q_r$; the retained expectation is at least $(1/2-1/16-1/8)m^2-o(1)$. No commutation with $R_r$ is required. The maximum exists since only finitely many spectral projections occur, and is at least

$$\frac{m^2w}{16J^2 |I| N}\exp[(\log q-\gamma)N].$$

The rank bound follows since $\gamma<\eta$ and all other losses are polynomial. Take $V_k=\operatorname{ran}R_r$ at a maximizing interval.

**4. A fixed local test.** For a fixed cube $U$ of side $\ell$, set $D_x=|U|^{-1}\sum_{v\in U}h_{x+v}$ and $A=D_0^2$. Disjoint centered terms have zero tracial covariance so $\tau(A)=O(\ell^{-d})$; fix $\ell$ making this below $m^2/64$. Replacing $h_x$ by $D_x$ in any translate of $M$ changes its norm by at most $O(J\ell/L)$ in the sense of norm of the difference, by shifting the cosine weights. For any vector, Cauchy–Schwarz bounds the squared norm of the resulting weighted sum acting on it by $N^{-1}\sum_x\|D_x\psi\|^2$. Thus $B\le N^{-1}\sum_x D_x^2+o(1)1$. In a momentum vector every summand has the same expectation. This proves the claim with $a=m^2/16$. ∎

## Corollary 2 · Spectral inertia, commutator primitives and time averaging

On the momentum shell $P_kS$ compress $H$ and $X=A-\mu_I(A)\mathbf1$ and put $\mathcal D X=\sum_E P_E X P_E$ using whole exact-energy projections there. In the selected window write $Q=Q_r$. Either some unit energy eigenvector in $Q$ has absolute discrepancy at least $a/2$, or

$$Q(X-\mathcal D X)Q\quad\text{has at least }\exp[(\log q-\eta)N]\text{ eigenvalues }\ge a/2.$$

Indeed the maximum absolute diagonal deviation over **all** eigenvectors in the window equals $\|Q\mathcal D X Q\|$ by the Hermitian variational principle. If this is below $a/2$, the displayed operator has quadratic form at least $a/2$ throughout the unit sphere of $V_k$. Apply min–max. Its matrix entries can be nonzero only at $0<|E_m-E_n|\le C/L$; the eigenvalue count is not a count of large entries. The first alternative along an unbounded sequence violates strong diagonal ETH. If strong diagonal ETH applies instead, the second alternative becomes mandatory.

On the shell one has the attained identity

$$\inf_{Y=Y^*}\|X-i[H,Y]\|=\|\mathcal D X\|.$$

Indeed pinching kills commutators and is contractive (each block is a compression). Set $Y_{EF}=X_{EF}/(i(E-F))$ for distinct energies and zero on entire equal-energy blocks. Interchanging the blocks and taking adjoints gives a Hermitian solution with residual exactly $\mathcal D X$. There is no locality guarantee.

**Application of Dymarsky–Liu.** In *Canonical Universality* (arXiv:1702.07722, supplement Eq. (33), equivalently Eq. (32)), the descendant inequality is $|x|\le2\Delta E\|Y\|$ for the expectation of $i[H,Y]$ in a band of **half-width** $\Delta E$. Indeed subtracting the midpoint from $H$ bounds the compressed commutator by $2\Delta E\|Y\|$. This general inequality is theirs. The input here is Theorem 1's guaranteed fixed-local-test deviation in every momentum at full width $2\Delta E=C/L$. If $\|X-i[H,Y]\|\le\epsilon<a$, evaluating in any unit vector of $V_k$ gives

$$a-\epsilon\le |x|\le(C/L)\|Y\|,\qquad \|Y\|\ge(a-\epsilon)L/C.$$

In particular Eq. (33) gives $\|Y\|\ge aL/(2C)$ for residual at most $a/2$. Existence of such a primitive is not asserted; this consequence needs only one deviating vector.

For $X_T=T^{-1}\int_0^T e^{itH}Xe^{-itH}\,dt$, the same midpoint estimate on the derivative gives $\|Q(X_T-X)Q\|\le CT\|X\|/(2L)$. Hence $\|X_T\|\ge a-o(1)$ for $T=o(L)$. This excludes uniform operator-norm decay by these averages, not decay of trace correlations or equilibration for typical initial states.

## Theorem 3 · Weak and strong diagonal ETH separate on a symmetric qubit ring

In the zero-momentum reflection-even shell, for each fixed Hermitian local test and tolerance, the fraction of exceptional vectors tends to zero in every orthonormal energy eigenbasis. Nevertheless an exact eigenvector has discrepancy tending to one for $Z_0$.

On a qubit ring take the symmetric nearest-neighbor bond (juxtaposition denotes tensor product)

$$h=XX+YY+2ZZ+XZ+ZX-XI-IX-ZI-IZ.$$

It is traceless, adjacent bonds do not commute, and $h|00\rangle=0$ by cancellation. In computational order its matrix is

$$\begin{pmatrix}0&0&0&0\\0&-2&2&-2\\0&2&-2&-2\\0&-2&-2&4\end{pmatrix},\qquad \|[h_0,h_1]\|_F^2=704.$$

The all-zero product is a momentum-zero, reflection-even eigenstate at zero with $\langle Z_0\rangle=1$. Both signs of bulk energy are attained variationally: all down gives density 4 and alternating up/down gives $-2$ for even rings (one defect changes total energy by a bounded amount on odd rings). Orthogonality of Pauli strings gives $\tau(H^2)=16L$ for $L\ge 3$. Step 2 implies a momentum-zero shell of rank $(1-o(1))2^L/L$ and $\mu_I(Z_0)=o(1)$. Further projecting onto even reflection changes the leading dimension by a factor $1/2$ and preserves these estimates: each reflected translation has at most two fixed sites and all other cycles have length two. Hence the limiting discrepancy is one even there. This is an embedding-style example, not a new scar mechanism. The coupling matrix has eigenvalues $1,(3\pm\sqrt5)/2$ and the field is nonzero; this places it in the full-rank anisotropic field case of the symmetric-chain classification 2411.02162. No classification result is needed for the discrepancy.

In any orthonormal momentum-zero shell basis, $\langle Z_0\rangle=\langle \bar Z\rangle$ with $\bar Z=L^{-1}\sum_i Z_i$. Jensen applied to $\exp(t L\bar Z)$ and summing over the basis bounds the count with $\langle Z_0\rangle\ge\epsilon$ by $2^L e^{-tL\epsilon}(\cosh t)^L$ for $t>0$. Taking $t=\epsilon$ and repeating for the other tail gives fraction $O(L e^{-L\epsilon^2/2})$. More generally every fixed centered local test has tracial spatial-average second moment $O(1/L)$, also in the momentum sector by the cycle estimate. Squared basis expectations are bounded by expectations of that square and restriction to the shell loses a factor $1+o(1)$. Thus weak ETH holds for every fixed test there, while strong ETH fails. No claim of uniqueness of the scar is needed.

More explicitly, for a centered test $O$ write $\bar O=L^{-1}\sum_j O_j$. Translation makes its expectation equal to that of $O$ in each basis vector. Only $O(L)$ pairs survive in $\tau(\bar O^2)$; the cycle estimate also applies to its product expansion and reflected translations. Restriction to the shell increases the second moment by at most the inverse retained fraction by positivity. Thus the basis mean square of the expectations is $O(1/L)$, and subtracting their mean can only reduce it. Markov gives the weak statement. The exponential $Z_0$ estimate above uses $|\langle Z_0\rangle|\ge\epsilon$ and $\log\cosh t\le t^2/2$; for deviations from the shell mean replace the threshold by $\epsilon-|\mu_I(Z_0)|$ when positive. The scar discrepancy is $1-\mu_I(Z_0)\to1$. ∎
