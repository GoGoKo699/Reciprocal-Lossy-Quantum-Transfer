# Reciprocal Lossy Quantum Transfer

**How much quantum information can two protected endpoints exchange through a chain of lossy sites?**

Each nearest-neighbor hopping has a fixed magnitude cap. The bulk sites have known local loss rates, and only the source and receiver are protected. For each finite chain, a convex program gives the exact supremum of the arrival probability over all bounded time-dependent controls. Resonant pulses approach that value with the same hopping caps.

## Results

- **Exact finite-chain yield.** Integrate the probability current across each lossy bond. The resulting second-order cone program uses one exposure variable per bulk site and supports unequal losses and hopping caps. A weak, stationary bulk profile with time-dependent endpoint exchange approaches the bound. [Theorem and pulses](science/exact-optimum.md)
- **Finite-duration convergence.** A smooth envelope gives a yield gap of order $`T^{-2}`$ or smaller at fixed chain length. A matching bound holds when two neighboring internal cuts have positive optimal dual multipliers, including all odd bulk lengths and all uniform chains with at least three lossy sites. [Finite-duration analysis](science/finite-duration.md)
- **A threshold in the required deadline.** On a chain of four unit-loss interior sites, increasing the cap of the central hopping changes the finite-time gap from $`\Theta(T^{-2})`$ to $`\Theta(T^{-4})`$ at $`J_{\text{c}}=\sqrt{5}/2`$, then to exponential decay above that cap. The proof and pulses charge preparation under fixed endpoint hopping caps. [Link threshold](science/link-threshold.md)
- **Sharp loss rate with distance.** In a uniform chain with bulk population loss $`\gamma`$ and hopping cap $`J`$, the optimized yield has logarithmic attenuation $`2\mathrm{asinh}(\gamma/(4J))`$ per lossy site. A load–propagate–receive protocol reaches that exponent in time linear in length. The full exponent is known for each fixed linear deadline. [Distance and time](science/linear-time.md)

The receiver implements a qubit amplitude-damping channel on the vacuum–excitation encoding, up to a known phase. The arrival probability is the channel's excited-state survival. All preparation, transfer and waiting time counts. [Model and channel](science/model.md)

## Five-site benchmark

Three lossy sites with $`\gamma=J`$ have optimal arrival probability $`1/4`$. The value agrees with an earlier ceiling for an augmented NMR control model. Here it is approached using only bounded reciprocal hoppings and two protected endpoints. Smooth overlapping pulses approach the optimum with a sharp quadratic inverse-time gap. [Exact calculation and baselines](science/benchmarks.md) · [Prior work](references/related-work.md)

## Learn the project

The educational anchor is **John Preskill's *Quantum Information* lecture notes, chapter 3**. Follow the [tutorial](learning/tutorial.md) from amplitude damping to the cut-current program and pulse designs. The [30-milestone map](learning/milestones.md) connects the same ideas to the scientific proofs. The [LLM reading guide](llms.txt) locates the authoritative sources for specific questions.

## Reproduce the checks

    python3 -m pip install -r verification/requirements.txt
    python3 verification/exact_profile.py
    python3 verification/finite_duration.py
    python3 verification/linear_deadline.py
    python3 verification/link_threshold.py

The scripts check the cone optimum and its pulse realization, the smooth-drive convergence, the central-link threshold, and the open-chain propagator and attenuation law. The analytic arguments cover arbitrary admissible controls within the stated model.

## Purpose and contact

This repository serves as a record of the work and a guide for the author's self-directed learning. For discussion or potential collaboration, please contact Ruge Lin at [gogoko699@gmail.com](mailto:gogoko699@gmail.com).
