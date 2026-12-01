# Transfer model and channel

There are $`m+2`$ sites, numbered $`0,\ldots,m+1`$, with $`m\ge 2`$. Site $`0`$ holds the input and site $`m+1`$ is the receiver. The other sites have independent population decay rates $`\gamma_i>0`$ to vacuum. The endpoints are lossless. All sites except the source start in vacuum.

## Hamiltonian and resources

The vacuum has zero Hamiltonian and the one-excitation block is

```math
H(t)=\sum_{i=0}^{m+1} h_i(t)|i\rangle\langle i|
+\sum_{i=0}^{m}\bigl(g_i(t)|i+1\rangle\langle i|+
\overline{g_i(t)}|i\rangle\langle i+1|\bigr).
```

Here $`h_i(t)`$ is real and the hopping on bond $`i`$ obeys $`|g_i(t)|\le J_i`$ for a fixed $`J_i>0`$. The transitions across a bond are Hermitian conjugates. A real signed exchange is sufficient for the constructions. The bounds allow complex exchange and arbitrary locally integrable diagonal control. We use units with $`\hbar=1`$.

Each loss operator is $`\sqrt{\gamma_i}|\mathrm{vac}\rangle\langle i|`$ with $`\gamma_0=\gamma_{m+1}=0`$. Loss is present during all pulses and waits. The controls are open loop and use the known rates and caps. The method requires no observation of the loss environment, fresh excitations, independent lossless storage on interior sites, or interactions beyond nearest neighbors.

## Excitation and current

For input $`|0\rangle`$ in the one-excitation block, the surviving amplitude $`a`$ and the density operator are

```math
\dot a=\bigl(-iH(t)-\mathrm{diag}(\gamma)/2\bigr)a,\qquad
\rho(t)=|a(t)\rangle\langle a(t)|+
\bigl(1-\langle a(t)|a(t)\rangle\bigr)|\mathrm{vac}\rangle\langle\mathrm{vac}|.
```

The evolution within the excitation block follows from the anticommutator in the master equation. Its lost trace appears in the vacuum block through the jump terms. With $`p_i=|a_i|^2`$ and $`j_i=2\mathrm{Im}(\overline{a_{i+1}}g_i a_i)`$, the continuity equation is

```math
\dot p_i=j_{i-1}-j_i-\gamma_i p_i,\qquad
|j_i|\le 2J_i\sqrt{p_i p_{i+1}}.
```

The outer currents are zero. This sign convention makes $`j_i>0`$ correspond to transfer toward the receiver. The populations are unconditional, so time integrals count exposure even when a run ends in vacuum.

## Receiver channel

Encode an input qubit in the vacuum and one-excitation states of the source. Tracing out the rest of the array and the environment leaves qubit amplitude damping at the receiver, up to a known output phase. If $`a_{m+1}(T)=e^{i\phi}\sqrt{\eta}`$, one Kraus representation is

```math
K_0=|0\rangle\langle0|+e^{i\phi}\sqrt{\eta} |1\rangle\langle1|,
\qquad
K_1=\sqrt{1-\eta} |0\rangle\langle1|.
```

Here $`|0\rangle,|1\rangle`$ denote the logical vacuum and excitation of a single endpoint. The vacuum-input environment state is orthogonal to the discarded state accompanying a failed excitation transfer. This gives the Kraus form on coherences as well as on the populations, including inputs entangled with an untouched reference. The quantity $`\eta=|a_{m+1}(T)|^2`$ is the arrival probability for the excited input.

For a deadline $`T`$, one may stop exchanging and leave any excitation already in the protected receiver until readout. Maximizing over protocols that finish by $`T`$ therefore gives the same yield as maximizing over protocols evaluated at $`T`$. We count the entire elapsed time from the initial localized input.
