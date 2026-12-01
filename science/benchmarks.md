# Finite checks and benchmarks

## An exact five-site calculation

Use units with $`J=1`$. Set every hopping cap and each of the three loss rates to one. The two internal constraints reduce to

```math
1+x_2+x_3\le 2\sqrt{x_1x_2},\qquad
1+x_3\le 2\sqrt{x_2x_3}.
```

Use $`2\sqrt{x_1x_2}\le x_1+x_2`$ and $`2\sqrt{x_2x_3}\le x_2/2+2x_3`$. These give $`x_1-x_3\ge1`$ and $`x_2+2x_3\ge2`$. Adding them gives $`x_1+x_2+x_3\ge3`$. The profile $`(4/3,4/3,1/3)`$ obeys both constraints with equality and gives $`\eta_{*}=1/4`$. The two internal hopping strengths both equal their caps. The cone multipliers are one and two, giving a [matching finite-time gap](finite-duration.md).

The result agrees with the upper bound obtained for an [augmented NMR model](../references/related-work.md). It is sharp within the independent bounded controls and two protected endpoint modes of this project. The two-loss-site formula gives about $`0.382`$ under the same bulk rates, a looser bound for the five-site chain.

## Numerical checks

The [exact-profile verifier](../verification/exact_profile.py) solves the finite program numerically, builds weak seeds using bounded source pulses, and integrates the prescribed time-dependent Hamiltonian and decay. Durations include preparation. The following values are from the stationary-profile pulse family.

| Bulk loss rates in units of $`J`$ | Program yield | Realized yield | Elapsed time in units of $`J^{-1}`$ |
| --- | ---: | ---: | ---: |
| $`(1,1)`$ | $`0.381966`$ | $`0.381247`$ | $`1695.20`$ |
| $`(1,1,1)`$ | $`0.250000`$ | $`0.248897`$ | $`1107.21`$ |
| $`(0.5,1.3,0.8)`$ | $`0.279358`$ | $`0.278517`$ | $`1239.67`$ |

The first two optimum values also follow analytically. The third is a numerical estimate. The constant-profile protocol makes the finite optimum transparent and gives a simple reproducible control. The smooth-drive protocol has a smaller asymptotic fixed-chain gap.

## A sequential exchange baseline

Consider protocols activating one bond at a time in source-to-receiver order, with one use of each bond. For a bond joining equally lossy sites, arbitrary diagonal controls and a hopping cap $`J`$ bound the transfer probability at duration $`t\le\pi/(2J)`$ by $`e^{-\gamma t}\sin^2(Jt)`$. Indeed, the loss factors out of the two-site propagator, and the current bound implies that the arcsine of the receiving amplitude grows at most at rate $`J`$. At longer durations the factor $`e^{-\gamma t}`$ alone is enough. The optimum of the two bounds is attained by resonant constant exchange at

```math
t_{\rm opt}=J^{-1}\arctan(2J/\gamma),\qquad
\beta=\frac{\exp[-(\gamma/J)\arctan(2J/\gamma)]}{1+(\gamma/(2J))^2}.
```

A one-pass chain of $`m`$ lossy sites has $`m-1`$ such hops. Giving both endpoint hops unit efficiency still bounds the arrival by $`\beta^{m-1}`$. For the five-site sample this is about $`0.06991`$. The stationary-profile pulses give $`0.23235`$ at elapsed time about $`65.54/J`$. This comparison fixes the hardware and lets both protocols choose their duration. It demonstrates a yield advantage over the stated one-pass class when extra time is available.
