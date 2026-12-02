# Exact yield for a finite chain

Let $`\eta_{*}`$ be the supremum of the receiver arrival probability over finite elapsed times in the [transfer model](model.md). Introduce $`x_i`$ for the integrated population per unit arriving excitation at lossy site $`i`$. The following convex program determines $`\eta_{*}`$ exactly.

```math
A_{*}=\min_{x_i\ge0}\left(1+\sum_{i=1}^m\gamma_i x_i\right).
```

The constraints are

```math
1+\sum_{j=i+1}^{m}\gamma_j x_j\le 2J_i\sqrt{x_ix_{i+1}},
\qquad 1\le i\le m-1.
```

The resulting arrival supremum is $`\eta_{*}=1/A_{*}`$.

The constraints are rotated second-order cones. Feasibility can be seen by choosing $`x_m>0`$ and setting each $`x_i`$ backwards to saturate its own constraint. Every feasible point is strictly positive, and the positive loss rates bound every objective sublevel set. The optimum is attained in the program. The physical yield is a supremum approached by longer controls.

## The cut-current bound

For any admissible protocol of duration $`T`$, write $`I_i=\int_0^T p_i(t) dt`$ and $`\eta=p_{m+1}(T)`$. Integrating the continuity equation to the right of an internal bond gives

```math
\int_0^T j_i(t) dt=
\eta+\sum_{j=i+1}^m\bigl(p_j(T)+\gamma_j I_j\bigr)
\le 2J_i\sqrt{I_i I_{i+1}}.
```

The inequality bounds the instantaneous current and then applies Cauchy–Schwarz in time. It allows current reversals, detuning and control phases. For $`\eta>0`$, dropping the residual bulk occupancies gives feasibility of $`x_i=I_i/\eta`$. Integrating the total loss yields $`1\ge\eta+\sum_i\gamma_i I_i`$, so $`\eta\le A_{*}^{-1}`$. The bound holds trivially for zero arrival.

At least one internal cone is active at an optimum, since scaling every $`x_i`$ down slightly would otherwise preserve feasibility and lower the objective. If a finite-time nonzero protocol attained $`\eta_{*}`$, the exposure vector would be optimal and Cauchy–Schwarz would have to be tight on an active bond. The two occupations would then be proportional almost everywhere. The derivative of total population downstream of that bond is at most a constant times the downstream population because the bond current is at most $`2J_i\sqrt{p_i p_{i+1}}`$. This population starts at zero and can never grow under the resulting differential inequality. Hence every finite-time protocol has strictly smaller yield.

There is an equivalent integrated Gram formulation. An internal constraint is the positivity of a $`2\times2`$ block with diagonal $`x_i,x_{i+1}`$ and off-diagonal equal to the demanded flux divided by $`2J_i`$. These blocks admit a global positive semidefinite completion. Choose real vectors of squared norms $`x_i`$ consecutively, giving the next vector the required projection onto the previous one and a new orthogonal component with the remaining norm. This connects the program to [earlier integrated-Gram methods](../references/related-work.md).

## Stationary bulk and bounded endpoint pulses

Fix a feasible $`x`$ and write $`f_i=1+\sum_{j=i+1}^m\gamma_j x_j`$ for $`0\le i\le m`$. The incoming and outgoing currents in units of the desired receiver flow are $`f_0=A`$ and $`f_m=1`$. In the real gauge $`a_i=(-i)^i b_i`$, use the internal couplings

```math
g_i=\frac{f_i}{2\sqrt{x_i x_{i+1}}},\qquad 1\le i\le m-1.
```

They obey their caps by feasibility. For a small parameter $`\epsilon>0`$, put $`b_i=\epsilon\sqrt{x_i}`$ for $`1\le i\le m`$ during transfer. The required endpoint couplings are

```math
g_0(t)=\frac{\epsilon f_0}{2\sqrt{x_1} b_0(t)},\qquad
g_m(t)=\frac{\epsilon}{2\sqrt{x_m} b_{m+1}(t)}.
```

The source population decreases at rate $`\epsilon^2 f_0`$ and the receiver population increases at rate $`\epsilon^2`$. Each bulk site stays constant since $`f_{i-1}-f_i=\gamma_i x_i`$. These relations specify both endpoint pulses in advance. Start the receiver at a positive amplitude at least $`\epsilon/(2J_m\sqrt{x_m})`$, and stop with source amplitude at least $`\epsilon f_0/(2J_0\sqrt{x_1})`$. The two endpoint caps then hold for the entire transfer.

### Preparation within the same caps

The weak bulk profile and receiver seed must be created from the localized input. During a fixed preparation interval, hold all downstream bonds fixed and positive. Use the source hopping as the signed real control $`u(t)`$. The first variation of the downstream amplitudes about $`u=0`$ is

```math
u\ \longmapsto\ \int_0^{T_{\rm p}}e^{B_{\rm d}(T_{\rm p}-s)}e_1 u(s) ds ,
```

where $`B_{\rm d}`$ is the real tridiagonal generator on sites $`1,\ldots,m+1`$, including their decay. Its subdiagonal entries are nonzero. In the Krylov sequence $`e_1,B_{\rm d}e_1,\ldots,B_{\rm d}^{m}e_1`$, each successive vector has a nonzero new last entry and all entries further downstream are zero. The sequence spans the downstream space. If a vector annihilated the image of the first variation, analyticity would make it annihilate all of those Krylov vectors. Thus the first variation is onto. Choose finitely many smooth pulse shapes whose images are a basis. The inverse function theorem gives signed source pulse coefficients of order $`\epsilon`$ that set the downstream amplitudes exactly, including the receiver seed, for any sufficiently small $`\epsilon`$.

The preparation fits the source cap and costs finite fixed time, with source population $`1-O(\epsilon^2)`$ at its end. The transfer stage spends this population down to a floor of order $`\epsilon^2`$. The receiver acquires a fraction $`1/A`$ of the spent population, so its yield approaches $`1/A`$ with error $`O(\epsilon^2)`$ and duration $`O(\epsilon^{-2})`$ for the fixed chain. This establishes achievability at the program optimum. The [finite-duration construction](finite-duration.md) improves the fixed-chain gap using a smooth drive.

The [central-link threshold](link-threshold.md) uses two copies of the two-site optimum to distinguish three finite-deadline regimes in a chain of four lossy sites.

## Two lossy sites

For $`m=2`$, put $`\kappa=\gamma_1\gamma_2/(4J_1^2)`$. Optimizing over $`s=\gamma_2 x_2`$ reduces the cost to $`1+2\kappa+\kappa/s+(1+\kappa)s`$. Hence

```math
\eta_{*}=\bigl(\sqrt{1+\kappa}-\sqrt{\kappa}\bigr)^2.
```

For equal losses this is the squared-amplitude result of [Yuan et al.](https://doi.org/10.1103/PhysRevA.85.033417). The program also resolves chains with more intermediates, for which the two-site value only provides a bound. See the [five-site calculation](benchmarks.md).
