# Finite-duration transfer with fixed internal hoppings

For each fixed chain with at least two strictly lossy sites, let `η* = 1/A` be the optimum yield over unbounded time from the convex program. There are open-loop pulses of total duration at most `T + T_prep` with arrival probability at least `η* − C/T²` for all sufficiently large `T`. The constants may depend on every rate and cap. The internal hoppings in the main pulse are the same optimal static hoppings used in the stationary construction. All end-bond pulses obey their caps for sufficiently large `T`. The result includes preparation, and its time bound is at fixed chain length.

## Forced response of a static bulk

Choose an optimal feasible exposure vector `x`. Write `v_i = √x_i`, `A = 1 + Σ_i γ_i x_i`, and set

```text
f_i = 1 + Σ_{j>i} γ_j x_j
g_i = f_i / (2 v_i v_{i+1})      (1 ≤ i < m)
α = A / (2 v_1),  β = 1 / (2 v_m).
```

In the real hopping gauge, the bulk generator `B` has diagonal `−γ_i/2`, lower diagonal `g_i`, and upper diagonal `−g_i`. The stationary balance of the optimal bulk gives

```text
B v + α e_1 − β e_m = 0.
```

For `0 ≤ t ≤ T`, choose `h(t) = T^(−1/2) sin(πt/T)`. Its squared integral is `1/2`, and its Lipschitz constant is `L = π T^(−3/2)`. Solve once for the real vector `y` with

```text
y'(t) = B y(t) + (α e_1 − β e_m) h(t),   y(0) = 0.
```

The physical bulk amplitudes will be `λ y(t)`, where `λ` is a scalar. This prescribes the positive end-bond drive products `g_0 a_0 = λ α h` and `g_m a_R = λ β h`. With `κ = min_i γ_i/2`, dissipativity gives `||exp(Bs)||_2 ≤ exp(−κs)` for `s ≥ 0`. Integration by parts in the forced response yields

```text
y(t) = v h(t) − ∫_0^t exp(Bs) v h'(t−s) ds,
||y(t) − v h(t)||_2 ≤ (||v||_2 / κ) L.
```

The pointwise deviation is first order in the derivative, while the integrated deviation is of second order. Extend `h` by zero outside the pulse. The extension belongs to the Sobolev space `H¹`. For any `s ≥ 0`,

```text
|∫_R h(t) h'(t−s) dt|
 = |∫_R [h(t) − h(t−s)] h'(t−s) dt|
 ≤ s ||h'||_2².
```

The equality uses the vanishing boundary term from the integral of `h h'`. The inequality follows by expressing the difference as an integral over translations of `h'`. Integrating against the contraction bound for `exp(Bs)` gives

```text
||∫_0^T h(t) y(t) dt − v/2||_2
 ≤ (||v||_2 / κ²) ||h'||_2²
 = (||v||_2 / κ²) π²/(2T²).
```

Define `D = 2α ∫ h y_1` and `N = 2β ∫ h y_m`. The estimates imply `D = A/2 + O(T⁻²)` and `N = 1/2 + O(T⁻²)`, so `N/D = 1/A + O(T⁻²)`.

## Initial and final reserves

Prepare exactly zero bulk amplitudes and receiver amplitude `√K/T` using the fixed-time local controllability construction of the stationary pulse. The final source population of that preparation is `P_src = 1 − O(T⁻²)` because the downstream amplitudes and the signed source pulses are order `1/T` throughout the preparation. The preparation obeys the source cap for all sufficiently large `T`. The other bonds are fixed during preparation. Its duration `T_prep` is independent of `T`.

Use `λ² = (P_src − K/T²)/D`. For any fixed `K>0`, `λ² → 2/A` as `T → ∞`. The squared end amplitudes during the main stage are prescribed by the exact flux equations

```text
P_0(t) = K/T² + 2 λ² α ∫_t^T h(s) y_1(s) ds
P_R(t) = K/T² + 2 λ² β ∫_0^t h(s) y_m(s) ds.
```

For each endpoint index `i = 1,m`, define `c = ||v||_2 / κ`. Where `h y_i < 0`, the pointwise bound implies `h ≤ c L/v_i` and `|y_i| ≤ c L`. Over the full pulse, the magnitude of the negative integral is at most `T c² L²/v_i = O(T⁻²)`. Choose `K` to exceed twice this bound expressed in units of `T⁻²`, including the factors `2λ²α` or `2λ²β`. For example, since `λ² ≤ 4/A` for large `T`, it suffices to choose

```text
K > (16 π² c²/A) max(α/v_1, β/v_m).
```

Then `P_0(t), P_R(t) ≥ K/(2T²)`. The endpoint amplitudes can be taken as their positive square roots. The controls are computed in advance by division,

```text
g_0(t) = λ α h(t) / √P_0(t)
g_m(t) = λ β h(t) / √P_R(t).
```

The positive reserves make this definition finite throughout. Taking a time derivative of the square roots verifies the real endpoint amplitude equations. The bulk equations hold by construction. At the final time one may switch off all hoppings while the receiver holds its population.

## Endpoint caps and yield

For `i=1,m`, consider a time with `h(t) ≥ 4 c L/v_i`. The past window for the receiver and the future window for the source, each of length `h(t)/(2L)`, fit inside the pulse because `h` vanishes at both ends. Throughout the chosen window, `h(s) ≥ h(t)/2` and `y_i(s) ≥ v_i h(t)/4`. After allowing for the negative integral already charged to the reserve, each relevant endpoint population satisfies

```text
P(t) ≥ K/(2T²) + C_i h(t)^3/L
```

with a strictly positive `T`-independent `C_i`, since `λ²` is bounded away from zero. Consequently

```text
sup_{u≥0} u² / [K/(2T²) + C_i u³/L] = O(T^(−1/3)).
```

At times with `h(t)<4cL/v_i`, the reserve alone bounds `h(t)²/P(t) = O(T⁻¹)`. Both end-bond controls are thus `O(T^(−1/6))` uniformly over the pulse, enough for any fixed positive endpoint caps. Internal caps follow from feasibility of `x`.

The receiver's final probability is

```text
P_R(T) = K/T² + (P_src − K/T²) N/D = η* + O(T⁻²).
```

The unrestricted-time converse makes `η* − P_R(T)` nonnegative. This gives an upper bound on the gap achieved by this pulse family. The constants do not give a duration uniform in the number of lossy sites. The following converse gives the sharp fixed-chain rate under a dual condition.

## Matching lower bound from two adjacent cuts

Suppose an optimal profile `x` has nonzero dual multipliers on two adjacent internal bonds `i,i+1`. Then the optimal finite-time gap is `Θ(T⁻²)` as `T → ∞`, allowing arbitrary complex time-dependent hopping and diagonal controls. This condition holds for every odd number `m ≥ 3` of strictly lossy sites and for uniform chains with `m ≥ 3`.

Write `w_i ≥ 0` for the Lagrange multipliers of the constraints

```text
1 + Σ_{j>i} γ_j x_j − 2J_i √(x_i x_{i+1}) ≤ 0.
```

Slater's condition holds because one can choose `x_i` recursively from right to left with positive strict slack. Every feasible coordinate is strictly positive. The optimality conditions are therefore differentiable in a neighborhood of the optimum. Multiplying the stationarity equations by `x_j`, summing, and using complementary slackness gives

```text
Σ_i w_i = Σ_j γ_j x_j = A−1.
```

For any admissible control and time `T`, let `p_j(t)` be the populations, `I_j = ∫_0^T p_j(t) dt`, `η = p_R(T)`, and `j_i(t)` be the signed instantaneous current from `i` to `i+1`. The right-of-cut conservation law on an internal bond is

```text
∫_0^T j_i(t) dt = η + Σ_{j>i} [γ_j I_j + p_j(T)],
```

where these sums run only over bulk sites. Define the density

```text
ℓ_i(t) = J_i [√(x_{i+1}/x_i) p_i(t) + √(x_i/x_{i+1}) p_{i+1}(t)].
```

Multiplying the stationarity equations by `I_j` and summing yields

```text
Σ_j γ_j I_j + Σ_i w_i Σ_{j>i} γ_j I_j = Σ_i w_i ∫_0^T ℓ_i(t) dt.
```

Substitute the right-of-cut identity and use total loss conservation `1 = p_0(T) + η + Σ_j [p_j(T) + γ_j I_j]`. This gives the exact defect identity

```text
δ = 1 − Aη
  = p_0(T) + Σ_j p_j(T)
    + Σ_i w_i [∫_0^T (ℓ_i(t) − j_i(t)) dt + Σ_{j>i} p_j(T)].
```

All terms are nonnegative. In particular, for any `i` with `w_i>0`, the current defect has integral bounded by `δ/w_i`. Complementary slackness gives `f_i = 2J_i√(x_i x_{i+1})`. Set `q_j = p_j/x_j`. The instantaneous hopping cap implies

```text
ℓ_i = (f_i/2)(q_i+q_{i+1}),
ℓ_i − j_i ≥ (f_i/2)(√q_i−√q_{i+1})².
```

Since `∫_0^T p_j ≤ 1/γ_j`, Cauchy–Schwarz applied to the square-root difference and sum gives `∫_0^T |q_i−q_{i+1}| ≤ C_i√δ`. The preceding identities imply

```text
∫_0^T |j_i(t) − f_i q_{i+1}(t)| dt ≤ δ/w_i + (f_i/2) C_i √δ.
```

The same estimate holds using the left site of a supported cut. For adjacent supported cuts, both currents can therefore be approximated using their common site's `q_{i+1}`. The equation

```text
p'_{i+1} = j_i − j_{i+1} − γ_{i+1} p_{i+1}
```

cancels their leading terms exactly because `f_i−f_{i+1}=γ_{i+1}x_{i+1}`. For `0≤δ≤1`, we obtain `∫_0^T |p'_{i+1}| ≤ C√δ`. The site starts empty, so `p_{i+1}(t)≤C√δ` for the entire pulse. However, the net transmitted flux through bond `i` satisfies

```text
η ≤ ∫_0^T j_i(t) dt ≤ 2J_i √(I_i I_{i+1}).
```

With `I_i≤1/γ_i`, this gives `I_{i+1} ≥ γ_i η²/(4J_i²)`. For `η ≥ η*/2`, the lower bound is positive and independent of `T`. The upper bound `I_{i+1}≤ TC√δ` now gives `η*−η = δ/A ≥ c/T²`. The case `η<η*/2` has a constant gap, so it satisfies the same bound after decreasing `c` for large `T`.

To see why odd `m` suffices, note that stationarity at coordinate `j` has the form

```text
γ_j (1 + Σ_{k<j} w_k)
 = Σ_{k incident to j} w_k J_k √(x_other/x_j).
```

The left-hand side is strictly positive. The positively supported internal bonds must therefore cover every bulk site. If none are adjacent, each supported bond covers a disjoint pair of bulk sites, which is impossible when `m` is odd. For the uniform five-site example with `x=(4,4,1)/3`, direct stationarity gives `w_1=1` and `w_2=2`.

For even uniform chains with `m ≥ 4`, suppose the supported bonds were disjoint. They would form the unique perfect matching of the path, consisting of odd bonds. Removing all the even constraints leaves the same convex optimum, because their zero multipliers leave the optimality conditions intact. The relaxed problem breaks into consecutive dimers counted from the right. For each dimer, fix the required downstream flux `C`. Its contribution to the minimized incoming flux is the two-site result scaled by `C`. Recursively from the right, every dimer must be optimized because each earlier dimer's incoming flux increases strictly with its downstream flux.

For unit downstream flux, let `u,v` be the left and right exposures in one uniform dimer. Its constraint is `1+γv≤2J√(uv)`. Set `d=√(4J²+γ²)`. Substituting the tight constraint into the objective and minimizing over `v` gives

```text
v = 1/d,  u = A_pair/d,  A_pair = (d+γ)/(d−γ).
```

The incoming flux of a dimer with downstream flux `C` is `A_pair C`. Two neighboring dimers therefore have exposure vectors `C A_pair (u,v)` on the left and `C(u,v)` on the right. Their connecting bond requires flux `C A_pair`. Its maximum permitted flux at these exposures is `2J C√(A_pair vu)=2J C u`, a fraction `2J/d<1` of the requirement. This contradicts feasibility of the original even constraint and proves the claim. For a chain of four lossy sites with equal losses and equal outer internal caps, the [central-link threshold](link-threshold.md) resolves two further regimes when the positive multipliers occupy disjoint pairs.

## Reproduce the shaped pulse

Run `python3 verification/finite_duration.py` from the repository root. The script solves the forced response, computes the end pulses in advance, and independently integrates the original finite-chain dynamics. It also checks sampled pulse peaks and the pulse caps at integration points. The analytic bound above establishes cap feasibility for sufficiently large durations. The simulation uses fixed unit bond caps.

| Losses | Elapsed time | Receiver probability | Exact supremum |
| --- | ---: | ---: | ---: |
| `(1,1,1)` | 64 | 0.2466562570 | 0.2500000000 |
| `(1,1,1)` | 484 | 0.2499456430 | 0.2500000000 |
| `(0.5,1.3,0.8)` | 64 | 0.2738692864 | 0.2793575062 |
| `(0.5,1.3,0.8)` | 484 | 0.2792640979 | 0.2793575062 |
