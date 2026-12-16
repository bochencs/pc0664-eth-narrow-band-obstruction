# PC-000664 · Narrow energy bands and diagonal eigenstate thermalization

How much can a fixed local measurement vary among states with almost the same energy? Even after fixing momentum, a band of total width $C/L$ can contain exponentially many independent directions in which the measurement differs from its surrounding shell mean. **Every superposition within the constructed subspace** has this property. The subspace need not contain an energy eigenvector.

## Results

The [proof](PROOF.md) uses centered energies, $N=L^d$ sites of dimension $q$, and the outer shell $I=[-N^{3/4},N^{3/4}]$.

1. **Theorem 1.** For every nonscalar fixed finite-range translation-invariant Hamiltonian and every $0<\eta<\log q$, choose one local square $A=D_0^2$, constants $a,C>0$ and spacing $s$. For all sufficiently large multiples of $s$, each momentum has a possibly different interval inside $I$ of width $C/L$ supporting a subspace of dimension at least $\exp[(\log q-\eta)N]$. Its unit vectors exceed the outer shell mean of $A$ by at least $a$. The mean may be full or momentum resolved.
2. **Corollary 2.** Either an exact energy block deviates by at least $a/2$, or the strictly unequal-energy part in that window has at least the same exponential count of eigenvalues above or equal to $a/2$. Applying Dymarsky–Liu's descendant bound (supplement Eq. (33)) gives $\|Y\|\ge(a-\epsilon)L/C$ for commutator residual $\epsilon<a$. Sublinear-time operator-norm averaging cannot remove the deviation.
3. **Theorem 3.** On an explicit noncommuting symmetric qubit ring, every fixed local test obeys weak diagonal ETH in the zero-momentum reflection-even shell, but a product eigenstate has limiting $Z_0$ discrepancy one.

Neither optimal width nor priority is asserted. The results do not establish strong diagonal ETH in a positive non-integrable example. That problem and Lean formalization remain open here.

## Relation to earlier work

Identifiers below refer to arXiv. The comparison concerns the type of control obtained, not a claim that the cited works require the same hypotheses.

- **Dymarsky–Liu, *Canonical Universality* (1702.07722).** Extremizing over a band is already a compression eigenvalue problem there. The supplement's Eq. (33) expresses the descendant inequality in inverse form. Our additional input is the guaranteed every-momentum deviation and its multiplicity, not the general inequality. We neither fix a common band center nor compare with each band's own mean.
- **Dymarsky (1804.08626)** relates transport, energy modulations and extremal frequency-band matrices to limits on independent random entries. A cosine mode of an observable is distinct from projecting states onto each translation character. Our square interval compressions require no diffusion assumption. **Dymarsky, *Mechanism of slow equilibration of isolated quantum systems* (1806.04187)** links extremal deviations to time averages and macroscopic inhomogeneities. A bound on the top eigenvalue alone does not count how many eigenvalues stay positive above a threshold.
- **Vikram (2503.07729)** uses normalized squared error in Eq. (8). Theorems 5.2–5.3 address time averaging and almost all members of arbitrary bases; Proposition 5.4 includes purity and dimension factors for smaller shells. These estimates allow exceptional directions. A subspace of exactly the guaranteed order would occupy only order $N e^{-\eta N}$ of an outer momentum shell; our lower bound is not an upper bound on that fraction.
- **Biroli–Kollath–Läuchli (0907.3731)** discuss rare states and their quench weights. **Mori (1609.09776)** bounds weak-ETH tails by large deviations. **Kuwahara–Saito (1905.01886)** distinguish clustering implications at low energies and in the bulk; **1906.10872** treats Gaussian concentration and ensemble equivalence. **De Palma–Marvian–Trevisan–Lloyd (2009.04469)** develop quantum Wasserstein distance of order one and concentration. Small trace tails do not exclude a single exact scar or provide lower ranks in each momentum.
- **Shiraishi–Mori (1702.08227)** embed exceptional eigenstates. Our example uses that mechanism: $h=PhP$ for $P=1-|00\rangle\langle00|$. **Alhambra–Anshu–Wilming (1911.05637)** obtain special eigenstates under revival assumptions; slow change need not give a revival. **Sanatani–Chiba–Shiraishi (2411.02162)** classify symmetric nearest-neighbor qubit chains by local charges. The coupling here has three distinct nonzero eigenvalues and a nonzero field, but the discrepancy proof uses neither a charge classification nor spacing statistics.
- **Capizzi–Wang–Xu, Mazza and Poletti (2405.16975)** connect hydrodynamic decay to low-frequency ETH structure. **Wang–Mishra–Yang, Delacrétaz and Pappalardi (2505.06869)** analyze multipoint correlations through nonlinear hydrodynamics. Statistical correlations differ from worst-case spectral inertia.
- **Morettini–Capizzi–Fagotti and Mazza (2405.02158)** study energy filtering and emerging nonlocal correlations. **Yang–Cirac–Bañuls (2607.06847)** obtain thermal proximity for filtered states under Floquet ETH and discuss a Hamiltonian mapping. A conditional result for a preparation procedure is not unconditional control over all vectors in a band.

## Offline reproduction

Use Python with SymPy, NumPy and SciPy installed. Tested with Python 3.13.13, SymPy 1.14.0, NumPy 2.5.5 and SciPy 1.18.1. SymPy's optional FLINT backend speeds up the integer polynomials. From this directory, with assertions enabled:

```sh
python -B certify_eth.py
shasum -a 256 -c SHA256SUMS
```

The script writes sorted `results/certificate.json` and prints `ALL CHECKS PASSED`. Run times and final floating-point digits may vary across numerical libraries. The checksum manifest covers all other files, not itself.

- **Filter.** Symbolic integration gives the normalization, derivative norm squared and autocorrelation. Independent quadrature compares seven shifts against the Fourier integral out to $R=2048\pi$. The truncated second moment is not $\pi^2$: from $|\widehat f(t)|^2=4\pi\cos^2(t/2)/(t^2-\pi^2)^2$ the missing tail is at most $8\pi/[R(1-\pi^2/R^2)^2]$.
- **Duality.** Sixty exact rational-complex examples use orthogonal reflections within energy blocks and an extremal commuting rank-one witness. Another sixty numerical trials rotate the Hamiltonian by random complex unitaries. Both include scalar, degenerate and small-gap spectra. The numerical maximum is printed; the certificate records the tested tolerance.
- **Spectra.** For each length 3 through 10, `characteristic_factors` gives exact integer coefficient lists in descending powers. The roots of their product, with multiplicities, are the complete ring spectrum. Signed orbit sums split reflection and, for even sizes, the commuting half-turn. The script checks the integer action on each basis and total dimension. Separately, ordinary cyclic and dihedral orbit sums give integer restrictions for `zero` and `even_zero`. Since all roots are real, Descartes sign variations after shifting count exterior roots exactly. Two rational radii bracketing the shell edge give the same count.
- **Cross-checks.** Full numerical diagonalization with translation and reflection projection checks the orbit calculations. Shell means and scar discrepancies are rounded numerical values; the scar energy, symmetries and second moments are exact. The filter norm check uses a cosine mode and illustrative width $6/L$, not the theorem's choice of $C$. Spacing ratios use the full even zero-momentum block after removing the vacuum, not just the shell. They do not establish chaos. No finite calculation proves the asymptotic rank.
