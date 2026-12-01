# Survival at a linear transfer deadline

Consider a chain with source $`0`$, receiver $`m+1`$, and $`m`$ identical intermediate sites. Each intermediate site has excitation loss rate $`\gamma>0`$ into vacuum, and both endpoints are lossless. The cap on each interior hopping is $`J>0`$. The endpoint hopping caps are fixed positive constants independent of $`m`$. Let $`\eta_m(T)`$ be the supremum of the receiver arrival probability by time $`T`$ over the allowed Hamiltonian controls.

Define

```math
\alpha_0=\mathrm{asinh}\left(\frac{\gamma}{4J}\right),
\qquad
\tau_{*} = \frac{1}{2J\cosh\alpha_0}.
```

For every fixed $`\tau>0`$, the optimal attenuation exponent

```math
I(\tau)=\lim_{m\to\infty}-\frac{1}{m}\log\eta_m(\tau m)
```

equals $`2\alpha_0`$ for $`\tau\geq\tau_{*}`$. For $`0<\tau<\tau_{*}`$ it equals

```math
I(\tau)=2(\alpha_\tau-\tanh\alpha_\tau)+\gamma\tau,
\qquad \alpha_\tau=\mathrm{arcosh}\left(\frac{1}{2J\tau}\right).
```

Two endpoint pulses and one interval of uniform bulk evolution attain this exponent. At or beyond $`\tau_{*}`$ their yield is of order $`m^{-1}e^{-2m\alpha_0}`$. The elapsed time includes both endpoint pulses. The rate $`\tau_{*}`$ is strictly below $`1/(2J)`$ when $`\gamma>0`$. The protocol uses the exponentially small arrival probability ahead of the lossless ballistic front.

## Bound for arbitrary controls

Let $`p_i(t)`$ be the unnormalized occupation of site $`i`$ in the single-excitation sector. Jumps remove the excitation. The current $`j_i`$ from $`i`$ to $`i+1`$ satisfies $`|j_i|\le 2J\sqrt{p_ip_{i+1}}`$ on the interior bonds. This bound permits arbitrary hopping phases and on-site terms.

For $`\alpha\ge 0`$, take weights $`w_i=e^{2\alpha(i-1)}`$ for $`1\le i\le m`$, with $`w_0=w_1=1`$ and $`w_{m+1}=w_m`$. Set $`W=\sum_{i=0}^{m+1}w_ip_i`$ and $`q_i=\sqrt{w_ip_i}`$. The endpoint currents cancel from $`\dot W`$ because their adjacent weights are equal. The interior currents contribute at most $`4J\sinh\alpha\sum_{i=1}^{m-1}q_iq_{i+1}`$. As $`\sum_{i=1}^{m-1}q_iq_{i+1}\le\sum_{i=1}^m q_i^2`$,

```math
\dot W\le (4J\sinh\alpha-\gamma)\sum_{i=1}^m q_i^2
\le \bigl[4J\sinh\alpha-\gamma\bigr]_{+}W.
```

The source initial condition gives $`W(0)=1`$. Therefore for every allowed control and terminal time,

```math
p_{m+1}(T)\le
\exp\left[-2\alpha(m-1)+T\bigl[4J\sinh\alpha-\gamma\bigr]_{+}\right].
```

At $`T=\tau m`$, maximize the exponent lower bound
$`2\alpha-\tau[4J\sinh\alpha-\gamma]_{+}`$ over $`\alpha\ge 0`$. On $`[0,\alpha_0]`$ it increases linearly. Above $`\alpha_0`$ its derivative is $`2-4J\tau\cosh\alpha`$ and decreases. The optimum is $`\alpha_\tau`$ when $`\tau<\tau_{*}`$ and $`\alpha_0`$ otherwise. The same choice $`\alpha=\alpha_0`$ bounds the unrestricted-time yield by $`e^{-2\alpha_0(m-1)}`$.

## Load, propagate and receive

Choose a fixed nonzero load pulse on the bond from $`0`$ to $`1`$, with all other hoppings off. Use a fixed nonzero receive pulse on the bond from $`m`$ to $`m+1`$ at the end, with all other hoppings off. Short positive pulse durations $`t_{\rm in}`$ and $`t_{\rm out}`$ suffice to give nonzero transfer amplitudes $`b_{\rm in}`$ and $`b_{\rm out}`$ despite loss. Each isolated bond's off-diagonal propagator element starts with the nonzero first-order term $`-iJ_{\rm end}t`$ at its chosen pulse strength $`J_{\rm end}>0`$. These durations and amplitudes are independent of $`m`$.

Between the pulses, disconnect both endpoints. Set every interior hopping to $`J`$ for time $`t`$. Write $`d=t_{\rm in}+t_{\rm out}`$. The arrival probability is

```math
|b_{\rm in}b_{\rm out}|^2 e^{-\gamma t}
\left|\langle m|e^{-iJt A_m}|1\rangle\right|^2,
```

where $`A_m`$ is the adjacency matrix of the open path on $`m`$ sites. The uniform loss commutes with the bulk Hamiltonian, which gives the scalar factor $`e^{-\gamma t}`$. Population left at the source has no contribution to this receiver amplitude.

To meet the deadline, choose $`\sigma=\min(\tau,\tau_{*})`$, $`t=\sigma m-d`$, and $`\alpha=\mathrm{arcosh}(1/(2J\sigma))`$. This duration is positive for sufficiently large $`m`$. When $`\tau>\sigma`$, turn off all hoppings for the remaining time. Arrival population is unchanged while the receiver is isolated.

### Open-chain propagator

For $`L=m+1`$ and $`z=2Jt`$, the free kernel on the infinite path is $`K_r(z)=(-i)^r J_r(z)`$ with $`K_{-r}=K_r`$, where $`J_r`$ is the Bessel function of the first kind. Antisymmetric extension across sites $`0`$ and $`L`$ gives the open-path kernel

```math
\langle m|e^{-iJt A_m}|1\rangle
=\sum_{k\in\mathbb Z}\bigl(K_{L-2+2kL}(z)-K_{L+2kL}(z)\bigr).
```

The image sum satisfies the path evolution with zero boundary values and the correct interior initial condition. Its terms with $`k=0,-1`$ add to

```math
(-i)^{L-2}\bigl[J_{L-2}(z)+2J_L(z)+J_{L+2}(z)\bigr].
```

All remaining Bessel orders in absolute value are at least $`3L-2`$. Here $`z=L\mathrm{sech}\alpha+c`$, where $`c=-2J(\sigma+d)`$ is fixed as $`L`$ grows. For each fixed integer $`j`$,

```math
J_{L+j}\bigl(L\mathrm{sech}\alpha+c\bigr)
=
\frac{e^{-L(\alpha-\tanh\alpha)-j\alpha+c\sinh\alpha}}
{\sqrt{2\pi L\tanh\alpha}}(1+o(1)).
```

This is the fixed-offset form of the Debye expansion. It also follows from the coefficient integral for $`\exp[(z/2)(v-v^{-1})]`$ on $`v=e^{\alpha+iu}`$, $`-\pi\le u\le\pi`$. The real part of the exponent is $`z\sinh\alpha\cos u-(L+j)\alpha`$. The imaginary part is $`z\cosh\alpha\sin u-(L+j)u`$. With $`u=x/\sqrt{L}`$ the residual imaginary part tends to zero, and the real part after subtracting its maximum tends to $`-\tfrac{1}{2}\tanh\alpha x^2`$. The real part also gives a Gaussian integrable bound using $`1-\cos u\ge 2u^2/\pi^2`$ on the integration interval. The same contour bounds every order $`r\ge 0`$ by $`|J_r(z)|\le e^{-r\alpha+z\sinh\alpha}`$. The indicated image tail is thus bounded by a geometric series and is exponentially smaller than the leading terms.

The coefficient $`e^{2\alpha}+2+e^{-2\alpha}=4\cosh^2\alpha`$ keeps the leading terms from canceling. Combining with the bulk loss, the yield is

```math
\frac{C}{m}e^{-m[2(\alpha-\tanh\alpha)+\gamma\sigma]}(1+o(1))
```

for a constant $`C>0`$ depending on the fixed parameters and chosen pulses. When $`\sigma=\tau_{*}`$, $`\gamma\tau_{*}=2\tanh\alpha_0`$, giving the exponent $`2\alpha_0`$.

## Numerical check

For $`J=0.9`$, $`\gamma=0.8`$, and endpoint hopping strengths $`1.1`$ and $`0.8`$, apply the load and receive pulses for $`0.17`$ and $`0.23`$ time units. The predicted threshold is $`\tau_{*}=0.5423261445`$. The script compares the image sum with dense evolution for $`m=9,16`$. It evaluates the larger chains in the log domain, where the yields themselves can underflow.

| $`\tau/\tau_{*}`$ | $`m`$ | Predicted exponent | $`-\log(\eta_{\rm pulse})/m`$ | Scaled yield $`m\eta_{\rm pulse}e^{m I(\tau)}`$ | Predicted $`C`$ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.5 | 400 | 1.1607042762 | 1.1955023895 | 0.0003605857 | 0.0003614609 |
| 1 | 1600 | 0.4408654420 | 0.4485081690 | 0.0078236483 | 0.0082101963 |
| 2 | 1600 | 0.4408654420 | 0.4485081690 | 0.0078236483 | 0.0082101963 |

Here $`I(\tau)`$ is the exponent in the theorem. Run [the numerical verification](../verification/linear_deadline.py) with `python verification/linear_deadline.py`.

## Sources

- The Bessel asymptotic is the large-order Debye expansion. [NIST DLMF, Eq. 10.19.3](https://dlmf.nist.gov/10.19.E3)
- Stepanenko, Chernova and Gorlach study minimum-time unitary transfer at maximal fidelity with a global sum-of-squares coupling budget. Here independent bond caps and bulk loss give a deadline law for the small arrival probability. [Phys. Rev. Lett. 135, 010803 (2025)](https://doi.org/10.1103/mxrq-7rl4)
- Yuan, Koch, Salamon and Tannor give a finite-time analysis for two consecutive lossy intermediate states with unbounded endpoint controls. They give length-monotonic bounds for larger chains. [Phys. Rev. A 85, 033417 (2012), Sections III–IV](https://doi.org/10.1103/PhysRevA.85.033417)
