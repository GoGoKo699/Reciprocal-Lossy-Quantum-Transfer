# From amplitude damping to optimal transfer

[Milestone map](milestones.md) · [Scientific model](../science/model.md) · [Exact optimum](../science/exact-optimum.md)

Imagine storing an unknown qubit as vacuum and one excitation at the left end of a chain. Each interior site can lose its excitation to a bath. You can turn the nearest-neighbor couplings up and down while respecting a cap on each bond. How much of the qubit can reach the right end, and which pulse schedules approach the best possible transfer?

## Reading anchor

John Preskill’s *Quantum Information*, Chapter 3, provides the channel and open-system foundations. Start with the operator-sum representation and amplitude damping. The sections on complete positivity and dilation explain the role of a reference system. The master-equation sections explain how the local loss rates enter the dynamics. The later sections of this tutorial derive the additional current and control ideas for a chain. [Preskill, Chapter 3, October 2018 version](https://www.preskill.caltech.edu/ph219/chap3_15.pdf)

| Concept | Preskill’s notes | Use in the chain |
| --- | --- | --- |
| Operator-sum representation | [§3.2.1](https://www.preskill.caltech.edu/ph219/chap3_15.pdf#page=11) | Track the reduced channel after discarding the environment and the other sites. |
| Complete positivity and dilation | [§3.2.6](https://www.preskill.caltech.edu/ph219/chap3_15.pdf#page=18) · [§3.3.2](https://www.preskill.caltech.edu/ph219/chap3_15.pdf#page=22) | Extend the channel to inputs entangled with a reference. |
| Amplitude damping | [§3.4.3](https://www.preskill.caltech.edu/ph219/chap3_15.pdf#page=31) | Replace the textbook survival $`1-p`$ by the arrival probability $`\eta`$. |
| Markovian evolution and the Liouvillian | [§§3.5.1–2](https://www.preskill.caltech.edu/ph219/chap3_15.pdf#page=34) | Take a separate vacuum loss operator on each interior site. |

## The qubit sees amplitude damping

Suppose a single excitation starts at site $`0`$. Write $`t_R`$ for its complex transfer amplitude at the receiver at the specified time, with $`\eta=|t_R|^2`$. Under excitation-number-conserving exchange and vacuum loss, the vacuum input stays vacuum. The excited input produces a receiver excitation with amplitude $`t_R`$ and an orthogonal environment record whenever the excitation is elsewhere or has entered a bath. Therefore the receiver channel has two Kraus operators, where $`|0\rangle`$ and $`|1\rangle`$ now label the states of an endpoint qubit.

```math
K_0=|0\rangle\langle 0|+t_R |1\rangle\langle 1|,
\qquad
K_1=\sqrt{1-\eta} |0\rangle\langle 1|.
```

The measurable arrival probability for an excited input is $`\eta`$. A vacuum–excitation coherence is multiplied by a complex factor of magnitude $`\sqrt{\eta}`$. A known output phase can be accounted for when interpreting that coherence. This operator-sum description specifies the channel on any input, including one entangled with a reference. [Model](../science/model.md)

## The current bound

Let the protected endpoints be sites $`0`$ and $`m+1`$, with lossy sites $`1`$ through $`m`$ in between. The jump at interior site $`i`$ sends an excitation there to the vacuum at population rate $`\gamma_i`$. Restrict the density matrix to its one-excitation block. Jumps leave this block, so it evolves from a pure excited input as an unnormalized outer product $`a(t)a(t)^\dagger`$. Its amplitude vector satisfies

```math
\dot a=-iH(t)a-\tfrac{1}{2}\Gamma a,
\qquad
\Gamma=\mathrm{diag}(0,\gamma_1,\ldots,\gamma_m,0).
```

The diagonal term contributes $`-\gamma_i |a_i|^2`$ to the population derivative. The norm removed from this vector is vacuum probability, and each $`p_i=|a_i|^2`$ is the actual population of site $`i`$ for the excited input. This description uses unobserved loss throughout. [Model](../science/model.md)

With $`j_i`$ defined as current from site $`i`$ to site $`i+1`$, the population equation and hopping cap give

```math
\dot p_i=j_{i-1}-j_i-\gamma_i p_i,
\qquad
|j_i|\le 2J_i\sqrt{p_i p_{i+1}}.
```

Here $`\gamma_i=0`$ at the endpoints, and external boundary currents are zero. Diagonal controls can affect the phases in the current but preserve its cap. Summing the population equation to the right of an internal cut removes all currents on that side. The net probability crossing the cut over the experiment then accounts for arrival, all downstream loss and any population still in the downstream interior.

Write $`I_i=\int p_i(t) dt`$ for a site’s total exposure. Time-integrated Cauchy–Schwarz gives $`|\int j_i dt|\le 2J_i\sqrt{I_i I_{i+1}}`$. For $`\eta>0`$, set $`x_i=I_i/\eta`$, the exposure per unit of arrival probability. Dropping residual interior occupation gives the following necessary inequalities for internal bonds.

```math
1+\sum_{j=i+1}^{m}\gamma_j x_j
\le 2J_i\sqrt{x_i x_{i+1}}.
```

The left side is the flux required for one delivered unit plus downstream loss. The geometric mean on the right describes how effectively the two occupied sites can carry that flux. The optimization minimizes $`A=1+\sum_i\gamma_i x_i`$ over these inequalities and $`x_i\ge 0`$. Each inequality is a rotated second-order cone constraint. Conservation of population and loss bounds the yield by $`1/A_\star`$, where $`A_\star`$ is the minimum. [Exact optimum](../science/exact-optimum.md)

## Work through a five-site chain

Take three interior sites, with hopping caps and population loss rates all equal to one in the chosen units. The two internal cuts give

```math
1+x_2+x_3\le2\sqrt{x_1x_2},
\qquad
1+x_3\le2\sqrt{x_2x_3}.
```

At the first cut, $`2\sqrt{x_1x_2}\le x_1+x_2`$ gives $`x_1-x_3\ge 1`$. At the second, $`2\sqrt{x_2x_3}\le x_2/2+2x_3`$ gives $`x_2+2x_3\ge 2`$. Adding shows that $`x_1+x_2+x_3\ge 3`$. The profile $`(4/3,4/3,1/3)`$ saturates both inequalities, so $`A_\star=4`$.

The construction below makes 25% the supremum of arrival probability in this model. At that limiting yield, an input with equal vacuum and excitation amplitudes gives receiver excited-state population $`1/8`$ and off-diagonal magnitude $`1/4`$. These numbers distinguish the response of a qubit from the survival of a definite excitation. [Benchmarks](../science/benchmarks.md)

## Turn the optimal profile into pulses

For a feasible profile $`x`$, define $`f_i`$ as the required flux across bond $`i`$. Then $`f_m=1`$ at the receiver bond, $`f_0=A`$ at the source bond and $`f_{i-1}-f_i=\gamma_i x_i`$ at each interior site. During transfer, choose the bulk populations to be $`x_i`$ times a small common factor $`\varepsilon^2`$, with successive amplitudes in phase quadrature. The constant interior hopping $`f_i/(2\sqrt{x_i x_{i+1}})`$ then supplies the current $`\varepsilon^2 f_i`$ and obeys the bond cap by construction.

At the endpoints, prescribe the products of the hopping and endpoint amplitude that are needed to keep the injection and extraction currents constant. The source population decreases and the receiver population increases linearly. A small prepared receiver seed and a source population floor keep those prescribed couplings finite. The preparation uses the same allowed nearest-neighbor control and counts against the elapsed time. Taking $`\varepsilon`$ smaller trades lower preparation and residual costs for a longer transfer. The output approaches $`1/A_\star`$. [Exact optimum](../science/exact-optimum.md)

A finite protocol cannot exactly achieve the supremum when the chain has two or more lossy interior sites. Equality would force a tight cut to saturate Cauchy–Schwarz, which fixes the ratio of the two adjacent occupations throughout transfer. A fixed ratio bounds the influx by a constant times the downstream population itself. That side starts empty, so a positive arrival cannot result under the equality conditions. [Exact optimum](../science/exact-optimum.md)

## Approach the optimum faster at fixed length

The constant-current drive needs margins at both ends of its transfer interval. A smooth envelope that vanishes at its beginning and end can do better. With the optimal interior hoppings held fixed, the bulk responds as a stable linear system. Its state equals a multiple of the instantaneous stationary profile plus a convolution of the envelope derivative with the decaying interior propagator.

The leading error in integrated flux cancels because the envelope returns to zero. A normalized sine envelope on a transfer interval of length $`T`$ has derivative norm of order $`T^{-1}`$ in the time-integrated square norm, so the remaining integrated error is of order $`T^{-2}`$. The endpoint seeds and margins can be charged at the same order while obeying the fixed hopping caps for sufficiently large $`T`$. This gives an achievable $`O(T^{-2})`$ gap on a fixed chain. The constants can depend on the chain, and the estimate does not specify an optimal waveform at every finite time. [Finite-duration pulses](../science/finite-duration.md)

When two adjacent cuts have positive dual weights in an optimum certificate, their current defects control the population shared by those cuts. The ideal currents would exactly balance the loss on that site. Any build-up comes from deviations whose time integral is at most a constant times the square root of the yield gap. A fixed amount of integrated occupation is needed to carry near-optimal yield, so the gap is at least a constant times $`T^{-2}`$. This condition holds whenever the number of lossy sites is odd and at least three. [Finite-duration converse](../science/finite-duration.md#matching-lower-bound-from-two-adjacent-cuts)

A chain of four unit-loss sites can behave differently. When its central hopping cap reaches $`J_{\text{c}}=\sqrt{5}/2`$, the stationary middle cut is tight with zero dual weight. A forward and backward bound on the middle amplitude difference gives a fourth-order deadline law, and an envelope whose second derivative enters the two priced cuts attains it. With strict central slack, the two priced pairs can stay internally balanced during exponential ramps. [Link threshold](../science/link-threshold.md)

## Let length and deadline grow together

For a uniform chain with interior population loss rate $`\gamma`$ and hopping cap $`J`$, assign each lossy site an exponentially increasing weight with distance. Give an endpoint the same weight as its adjacent interior site so its coupling drops out of the weighted balance. For exponent $`2\alpha`$ per site, the increase due to flow is at most $`4J\sinh(\alpha)`$ times the weighted bulk population. Loss subtracts $`\gamma`$ times that population. Balancing the two terms gives $`\alpha_\star=\mathrm{asinh}(\gamma/(4J))`$ and an upper bound on arrival with exponent $`2\alpha_\star`$ per lossy site.

For a short deadline, a steeper weight imposes a stronger decay rate because the excitation has less time to accumulate weighted population. The optimum tilt changes at the time per site $`\tau_\star=1/(2J\cosh(\alpha_\star))`$. To reach the exponent, briefly load the first interior site, propagate with uniform couplings and unload the last interior site into the protected receiver. The open-chain propagator has a small early-arrival amplitude. Choosing when to unload balances that tail against the time spent exposed to dissipation. The loading and unloading times contribute a bounded overhead at fixed $`\gamma`$ and $`J`$. The result specifies the leading exponential rate for a deadline proportional to length, with no requirement that absolute arrival probability be large. [Linear-time attenuation](../science/linear-time.md)

## Read the results together

On a fixed chain with known losses and caps, the program gives the best possible yield across all finite durations. The shaped drive gives a way to approach it as elapsed time grows. When the uniform chain length grows with the deadline, the exponent describes how much arrival probability remains on a logarithmic scale. The exact finite-chain value, the fixed-chain approach rate and the long-chain exponent each use a different order of parameters. [Exact optimum](../science/exact-optimum.md) · [Finite-duration pulses](../science/finite-duration.md) · [Linear-time attenuation](../science/linear-time.md)
