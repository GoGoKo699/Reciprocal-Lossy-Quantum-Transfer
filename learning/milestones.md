# Learning milestones

[Tutorial](tutorial.md) · [Scientific model](../science/model.md) · [Exact optimum](../science/exact-optimum.md)

The first twelve milestones build the channel and current model from local quantum dynamics. The remaining eighteen follow the research argument from one cut through the exact finite-chain optimum, the pulse construction and the length–time tradeoff.

The educational anchor is John Preskill’s *Quantum Information*, Chapter 3, updated October 2018. The tutorial bridges those foundations to the chain-specific proofs. [Preskill, Chapter 3](https://www.preskill.caltech.edu/ph219/chap3_15.pdf)

## Background and preliminaries

### M01 · What is transferred between the endpoints?

Identify the source and receiver qubits with their vacuum and single-site excitation states. Express arrival probability as the receiver’s excited-state population for an excited input. [Model](../science/model.md)

### M02 · Why does tracing out the chain give a channel?

Starting from M01, account for the other sites and baths in the channel environment. Use the operator-sum representation to connect joint evolution and the reduced output. [Preskill §3.2.1](https://www.preskill.caltech.edu/ph219/chap3_15.pdf#page=11) · [Model](../science/model.md)

### M03 · How does excitation loss affect a superposition?

Starting from M02, distinguish the receiver population factor $`\eta`$ from the coherence factor $`\sqrt{\eta}`$. Translate the textbook decay probability $`p`$ to $`\eta=1-p`$ and include the phase of the transfer amplitude. [Preskill §3.4.3](https://www.preskill.caltech.edu/ph219/chap3_15.pdf#page=31) · [Model](../science/model.md)

### M04 · What if the input qubit has a reference?

Use M02–M03 to explain how equality of the channel on input matrix units determines its action on an entangled input. Connect this to complete positivity and Stinespring dilation. [Preskill §3.2.6](https://www.preskill.caltech.edu/ph219/chap3_15.pdf#page=18) · [Preskill §3.3.2](https://www.preskill.caltech.edu/ph219/chap3_15.pdf#page=22) · [Model](../science/model.md)

### M05 · What does memoryless vacuum loss assume?

Starting from M02, identify the bath approximation behind a time-local generator. Distinguish independent excitation removal from phase noise and bath-mediated transfer. [Preskill §§3.5.1–2](https://www.preskill.caltech.edu/ph219/chap3_15.pdf#page=34) · [Model](../science/model.md)

### M06 · Which states can the chain visit?

Combine M01 and M05 to explain why number-conserving exchange preserves the one-excitation sector and why every loss event takes it to vacuum. This reduction keeps all physical outcomes in the model. [Model](../science/model.md)

### M07 · Why does the amplitude equation contain half the loss rate?

Use M05–M06 to derive the contribution $`-\gamma_i/2`$ to the amplitude derivative from the Lindblad anticommutator. Squaring the amplitude recovers the population loss rate $`\gamma_i`$. [Preskill §3.5.2](https://www.preskill.caltech.edu/ph219/chap3_15.pdf#page=35) · [Model](../science/model.md)

### M08 · How does a decaying vector represent an unconditional probability?

Combine M06–M07 to recognize its outer product as the one-excitation block of the full state. The missing norm is vacuum probability for the excited input. [Model](../science/model.md)

### M09 · What sets the largest current across a bond?

Use M08 to express bond current through the relative phase and the populations of its two sites. Explain why a hopping cap $`J_i`$ bounds its magnitude by twice $`J_i`$ times the geometric mean of those populations. [Model](../science/model.md)

### M10 · How do site energies enter the transfer problem?

Use M09 to separate diagonal phase evolution from direct redistribution of population. Explain why arbitrary site energies can change the currents through phases while leaving the bound on each current in force. [Model](../science/model.md)

### M11 · Where does the initial excitation probability go?

Combine M07–M10 to derive the continuity equation at one site, then sum it along the chain. The remaining site populations and the accumulated vacuum loss account for the entire initial probability. [Model](../science/model.md)

### M12 · What resources define a fair comparison?

Synthesize M01–M11 into the control task. Specify the protected endpoints, supplied loss rates, reciprocal nearest-neighbor couplings, per-bond magnitude caps and elapsed time. Distinguish yield, waveform control and duration as separate resources. [Model](../science/model.md) · [Benchmarks](../science/benchmarks.md)

## Narrative and innovation

### M13 · How much net probability crosses an internal cut?

Sum the continuity equation from M11 across the receiver side of the cut. Interpret integrated current as arrival plus downstream loss and any excitation that remains downstream at the deadline. [Exact optimum](../science/exact-optimum.md)

### M14 · What does a cut imply about exposure on adjacent sites?

Combine M09 and M13 with time-integrated Cauchy–Schwarz. Understand why a cut carrying positive net probability imposes a geometric-mean constraint on adjacent occupation times even when instantaneous flow reverses. [Exact optimum](../science/exact-optimum.md)

### M15 · Why divide the exposures by arrival probability?

Use M13–M14 to express every cutting constraint in units of one delivered excitation. Explain why dropping residual downstream population retains a valid lower bound on the current required. [Exact optimum](../science/exact-optimum.md)

### M16 · Why is the resulting program convex?

Use M15 to identify an affine required flux on each cut and a geometric-mean upper bound on the flux. Relate each constraint to a rotated second-order cone on two adjacent exposures. [Exact optimum](../science/exact-optimum.md)

### M17 · How does minimizing exposure bound the best yield?

Combine M12 and M15–M16 to convert loss per delivered excitation into a minimum required input. Explain why the reciprocal of that minimum bounds all admissible transfer protocols. [Exact optimum](../science/exact-optimum.md)

### M18 · How can the bound be certified by hand?

Apply M14–M17 to three equally lossy interior sites with equal unit hopping caps. Use two geometric-mean inequalities to certify total normalized exposure at least three and a feasible profile to attain that value in the program. [Benchmarks](../science/benchmarks.md)

### M19 · How does a feasible exposure profile specify currents?

Starting from M15–M17, view the normalized exposures as relative stationary populations. Use current differences to supply the local drains while delivering a prescribed output flux. [Exact optimum](../science/exact-optimum.md)

### M20 · Can real coherent hops carry that current profile?

Use M09 and M19 to place successive amplitudes in phase quadrature. Show that the hopping required by each interior current respects that bond’s cap. [Exact optimum](../science/exact-optimum.md)

### M21 · What drives a stationary bulk between evolving endpoints?

Combine M19–M20 to understand control through endpoint coupling–amplitude products. Interpret the linear changes in the two endpoint populations during transfer and the small population margins that keep the endpoint couplings bounded. [Exact optimum](../science/exact-optimum.md)

### M22 · How can the small starting profile be prepared?

Use M12 and M21 to see why the preparation stage belongs to the same controlled experiment. Explain how the first variation of the downstream state gives local controllability of small seed amplitudes with a bounded source pulse. [Exact optimum](../science/exact-optimum.md)

### M23 · Why is the exact optimum a supremum?

Combine M14 and M19–M22. For the constructive direction, use a smaller seed and a longer drive to approach the optimum. For the obstruction, connect equality in Cauchy–Schwarz at a tight cut to an unchanging population ratio that cannot start the downstream transfer from zero. [Exact optimum](../science/exact-optimum.md)

### M24 · How does the bulk respond to a smooth pulse envelope?

Starting from M19–M22, interpret the interior as a stable linear system. Compare its instantaneous stationary profile with the convolution term that tracks the time derivative of the envelope. [Finite-duration pulses](../science/finite-duration.md)

### M25 · When is the quadratic approach to the optimum sharp?

Use M24 to explain how the first-order correction cancels in the flux integral for an envelope vanishing at both ends. Then follow the converse from two adjacent positively weighted cuts through the bound on growth of their shared site's population. In the four-lossy-site example, explain how the center can be tight with zero dual weight and how the two priced cuts then penalize the second derivative of the drive envelope. [Finite-duration pulses](../science/finite-duration.md) · [Link threshold](../science/link-threshold.md)

### M26 · What does a reproducible finite-chain example demonstrate?

Connect M18 and M21–M25 to numerical checks of the five-site experiment. Compare simulated arrival with the analytic supremum, charge elapsed time and identify which couplings define each comparison. Relate this example to the odd-length interior chains where the duration bound is sharp. [Benchmarks](../science/benchmarks.md) · [Finite-duration pulses](../science/finite-duration.md)

### M27 · How does exponential weighting bound arrival over distance?

Apply M09–M11 to a homogeneous chain with exponentially increasing site weights. Understand why making the weights equal across the protected end bonds isolates the balance of lossy bulk occupation and coherent flow. [Linear-time attenuation](../science/linear-time.md)

### M28 · How does a linear deadline change the attenuation exponent?

Use M27 to relate the choice of exponential weight to elapsed time per site. Identify the threshold where allowing a longer deadline stops improving the leading exponent. [Linear-time attenuation](../science/linear-time.md)

### M29 · Which explicit pulse sequence reaches that exponent?

Combine M12 and M28 to follow load, uniform propagation and unload on a long homogeneous array. Relate the early arrival tail of the open-chain propagator to the loss paid during propagation. [Linear-time attenuation](../science/linear-time.md)

### M30 · Which control question does each result answer?

Synthesize M17–M29. Use the cone program for the optimum on a fixed heterogeneous chain, the shaped pulses for its approach with time and the uniform-chain exponent for length scaling at a linear deadline. Identify which assumptions and limiting operations each statement uses. Compare the three charged deadlines for a fixed gap below, at, and above the central hopping threshold. [Link threshold](../science/link-threshold.md) · [Exact optimum](../science/exact-optimum.md) · [Finite-duration pulses](../science/finite-duration.md) · [Linear-time attenuation](../science/linear-time.md)
