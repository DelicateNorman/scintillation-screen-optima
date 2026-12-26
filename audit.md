# Audit and limits

## Relation to prior work

Cordes and Rickett (1998), Section 3.3, explicitly discuss the independent exponential delay modes and half-width of the product of Lorentzians, drawing on earlier work by Williamson. Lambert and Rickett (1999), Section 4.3, compare geometric and wave approaches to square-law scattering. Turner, arXiv:2605.26229v2, discusses measurements using cyclic spectroscopy. We checked those sources and searched for results concerning Gaussian multiple screens, delay-bandwidth products, the spectrum of the exponential covariance kernel and optimal screen locations. I did not find a solution of the finite placement problem or an earlier explicit statement of the same uniqueness question. The search was limited.

The delay is only geometric. The model uses two independent isotropic transverse components, an observer and a point source, and the squared characteristic function convention for the normalized frequency correlation. We compare an exact positive half-width to the mean delay. A fitted exponential pulse decay, fitted Lorentzian bandwidth and more general turbulent scattering spectra need separate analysis. The arbitrary weights are normalized contributions to the mean. No prior is imposed on screen strengths.

## Proof checks

1. Integrating each kick's constant slopes on every successive segment gives the same covariance matrix as the exponential kernel construction. A single site gives root one. At two sites with positive weights the root is above one, so an optimizer with cap at least two is never a single site.
2. The operator norm bound is asserted at optima and on segments joining optima at their common root. It would fail for some other trial configurations. Its use in the gap derivative and the convexity argument was checked with this restriction.
3. In the position derivative both row and column move. The average slope at an atom includes both one-sided contributions. The second-order Green identity uses a source of strength two, and the imaginary derivative jump has the sign needed for the common gap slopes. Reflection alone is a consequence of the theorem. It was not imposed in the numerical search coordinates.
4. At small width the endpoint weights tend to one half and the interior weights vanish linearly. At large width each gap diverges. The implicit-function arguments are local for each fixed N. They provide no uniform threshold in N.
5. The signed-measure norm identity uses the mixed derivative of exp(−2|x−y|), with a diagonal contribution of 4. Compactness and local strict convexity yield a two-sided approximation rate at fixed width. The constants can deteriorate with the width.
6. A separate review checked the Green function, both limiting systems, the signed-measure argument and the four-screen proof. A high-precision calculation directly from the four-dimensional determinant gave a≈0.28806308975183415, y≈0.39362401109941270, t≈1.42604244759868621. The sign proof in the checker is exact and independent of that estimate.

## Certificate conventions

The rectangle uses outer weight a and exponential coordinate y=exp(−2x) for first gap x. The JSON values mass and position define the rational trial center. They are not asserted to be the exact optimizer. Low and high bracket the optimal root. All four values are decimal strings with exactly 15 places. The verification uses the reflection theorem to reduce the original four-site problem. The algebraic tests alone would only certify the reflected family.

A full disproof of uniqueness needs distinct global solutions after sorting sites and merging coincidences. Repeated local convergence, a near-tie in the bandwidth, or uniqueness of the unrestricted optimizer does not establish uniqueness at a finite cap.
