# A link threshold for the transfer deadline

Consider the [reciprocal chain](model.md) with four lossy interior sites, unit population loss at each, and unit caps on the internal bonds $`1`$ and $`3`$. Let $`J_{\text{c}}>0`$ be the cap on bond $`2`$, which connects the two lossy pairs. Both protected endpoint hopping caps are fixed and positive. Write $`\eta(T)`$ for the optimal arrival probability by elapsed time $`T`$ and $`\eta_*`$ for its unrestricted-time supremum.

Let $`d=\sqrt{5}`$, $`P=(d+1)/(d-1)`$, and $`J_* = d/2`$. For each fixed choice of caps, the gap $`\eta_*-\eta(T)`$ has the following orders as $`T`$ grows.

| Central cap | Gap to the unrestricted-time optimum |
| --- | --- |
| $`J_{\text{c}}\lt J_*`$ | $`\Theta(T^{-2})`$ |
| $`J_{\text{c}}=J_*`$ | $`\Theta(T^{-4})`$ |
| $`J_{\text{c}}>J_*`$ | Between $`c_1 e^{-C_1 T}`$ and $`C_2 e^{-c_2 T}`$, with positive constants |

At and above the threshold, $`\eta_*=P^{-2}`$. A deadline sufficient to attain a prescribed small absolute gap $`\epsilon`$ therefore scales as $`\epsilon^{-1/2}`$, $`\epsilon^{-1/4}`$, or $`\log(1/\epsilon)`$, respectively. These limits take the central cap fixed before the deadline grows.

## How the threshold arises

Let $`x_i`$ denote occupation time per unit arrival and set $`f_i=1+\sum_{j>i}x_j`$ for $`0\le i\le4`$. Dropping the center cone from the [exposure program](exact-optimum.md) gives two serial copies of the two-site problem. For one pair, unit outgoing flux gives the unique minimizer $`(P/d,1/d)`$ and incoming flux $`P`$. By homogeneity, each additional pair multiplies the incoming flux by $`P`$. The unique optimum of this relaxation is
```math
x=(P^2,P,P,1)/d,\qquad f_0=P^2,\quad f_2=P,\quad f_4=1.
```
At this point the central constraint is $`P\le2J_{\text{c}}P/d`$, with equality when $`J_{\text{c}}=J_*`$. The outer two cuts have positive multipliers and the center multiplier can be chosen zero. This same certificate works at equality.

Below the threshold, every positive dual support must contain two adjacent cuts. Indeed, stationarity of the cone objective forces the supported bonds to cover all bulk sites, so the only support without adjacent cuts consists of bonds $`1`$ and $`3`$. If that were a dual support, dropping the center constraint would preserve optimality, forcing the unique relaxed profile, which is infeasible below the threshold. The [adjacent-cut theorem](finite-duration.md#matching-lower-bound-from-two-adjacent-cuts) now gives the quadratic lower bound, and the existing shaped-pulse construction gives the upper bound.

## At the threshold, any drive needs a fourth-order gap

Use $`x=x_2=x_3=P/d`$ when referring to the two central occupations. Let $`u_i=\sqrt{p_i/x_i}`$. At equality each internal cap allows current magnitude at most $`f_i u_i u_{i+1}`$. Write
```math
j_i=f_i r_i u_i u_{i+1},\qquad -1\le r_i\le1.
```
Choose $`r_i=0`$ when either amplitude vanishes. The amplitude magnitudes are absolutely continuous and have zero derivative almost everywhere on their zero sets. This convention therefore gives the differentiated population balances almost everywhere, including the zero sets.

For a protocol with arrival $`\eta`$, put $`\delta=1-P^2\eta`$. The [dual defect identity](finite-duration.md#matching-lower-bound-from-two-adjacent-cuts), using just the two positive outer multipliers, gives
```math
\lVert r_1u_1-u_2\rVert_{L^2(0,T)}
+\lVert r_3u_4-u_3\rVert_{L^2(0,T)}
\le C\sqrt{\delta}.
```
For example, $`(r_1u_1-u_2)^2\le u_1^2+u_2^2-2r_1u_1u_2`$, and the right-hand side is the integrand of the first cut defect times $`2/f_1`$. The residual occupations also satisfy $`p_2(T)+p_3(T)\le \delta`$.

Set $`b=u_2-u_3`$. The central balances and $`f_1-f_2=f_2-f_3=x`$ give
```math
2x b'
=f_1(r_1u_1-u_2)+f_3(r_3u_4-u_3)+f_2(1-r_2)(u_2+u_3).
```
The last term is nonnegative. Integrating the resulting lower bound on $`b'`$ forward from $`b(0)=0`$ and backward from $`|b(T)|\le C\sqrt{\delta}`$ bounds $`|b(t)|\le C\sqrt{T\delta}`$ for $`T\ge1`$. The third site's own balance then implies
```math
2x u_3'\le f_2 b+f_3(u_3-r_3u_4).
```
Starting from $`u_3(0)=0`$, the preceding bounds yield $`\lVert u_3\rVert_\infty\le C T^{3/2}\sqrt{\delta}`$ and $`\int_0^T p_3(t)\,dt\le C T^4\delta`$. But the net current across the center is at least $`\eta`$, and Cauchy–Schwarz with $`\int_0^T p_2(t)\,dt\le1`$ gives $`\int_0^T p_3(t)\,dt\ge \eta^2/(4J_*^2)`$. If $`\eta\ge \eta_*/2`$, this forces $`\delta\ge c/T^4`$. The same bound after adjustment of the constant is immediate for $`\eta\lt\eta_*/2`$. The argument permits arbitrary complex hoppings, reversals of the currents, and diagonal controls.

## A shaped pulse attains the fourth-order gap

Drive the three internal bonds at their real positive caps in the real hopping gauge. In the pulse prescription below the four normalized amplitudes are positive, so $`j_i=f_i u_i u_{i+1}`$. Put $`a=x/f_2`$ and temporarily omit an overall amplitude scale. From one real envelope $`u`$, prescribe
```math
\begin{aligned}
u_2&=u+a u', & u_3&=u-a u',\\
u_1&=u_2+2xa u''/f_1, &
u_4&=u_3+2xa u''/f_3.
\end{aligned}
```
Substitution verifies the two middle amplitude equations exactly. The outer pair defects are $`(f_1/2)(u_1-u_2)^2`$ and $`(f_3/2)(u_3-u_4)^2`$.

Use $`u(t)=S^{-1/2}\sin^2(\pi t/S)`$ on $`t_0\le t\le S-t_0`$, where $`t_0`$ is a sufficiently large fixed time. The leading term dominates every derivative correction there, since $`|u^{(j)}/u|\le C_j/t_0^j`$ for $`1\le j\le3`$. Throughout the pulse, all $`u_i`$ are positive and comparable to $`u`$, and $`|u_i'|\le C u/t_0`$. The boundary amplitude squares are $`O(S^{-5})`$ and the integrated squared curvature is $`O(S^{-4})`$.

Here and in the following construction, define the source and receiving fluxes $`j_0,j_4`$ from the prescribed bulk profiles by their outer population balances:
```math
j_0=p_1'+p_1+j_1,\qquad j_4=j_3-p_4-p_4'.
```
In this construction the two unscaled fluxes are positive and lie between constant multiples of $`u^2`$. To see this, first replace all $`u_i`$ by $`u`$ and keep only the loss and internal current terms. That gives $`f_0u^2`$ and $`f_4u^2`$. The remaining terms are uniformly $`O(u^2/t_0)`$.

The preparation and delivery use the same finite cap on each endpoint. Choose an unscaled initial receiver population and final source reserve each equal to a fixed sufficiently large multiple of $`S^{-5}t_0^5`$. Multiply all prescribed amplitudes including the receiver seed by $`\lambda>0`$, and all reserves and currents by $`\lambda^2`$. Use the [fixed-time local preparation](exact-optimum.md#preparation-within-the-same-caps) to set the bulk and receiver seed from the localized source. The downstream amplitudes and source-control coefficients are $`O(\lambda S^{-5/2})`$ at fixed $`t_0`$. By norm balance the source population after preparation is $`1-O(\lambda^2S^{-5})`$. The source drain in the main pulse is $`\lambda^2\int j_0`$, where the unscaled integral lies between positive constants. Choose $`\lambda`$ so that source population after preparation equals the drain plus the final reserve. Such a $`\lambda`$ bounded above and below exists by continuity, using the source population estimate uniformly for $`\lambda`$ in a fixed bounded interval. The final receiver population follows from its initial reserve and the accumulated receiver flux.

The required endpoint hopping is the endpoint flux divided by twice the product of the adjacent amplitudes. The square of either hopping is at most $`C u^2`$ divided by the corresponding unscaled endpoint population. During the rising half of the envelope $`u^2`$ is comparable to $`S^{-5}t^4`$. The receiver population contains a reserve at least $`c S^{-5}t_0^5`$ and accumulates at least $`c S^{-5}\int_{t_0}^t s^4\,ds`$. The ratio is at most $`C/t_0`$. For the falling half, the receiver has already accumulated a positive constant and the ratio is $`O(S^{-1})`$. The source bound follows by reversing time and applying the same estimates to its remaining drain plus the final reserve. Taking $`t_0`$ large once ensures both positive endpoint caps for all sufficiently large $`S`$. The positive amplitudes and the population balances verify the full real amplitude dynamics.

The main pulse contributes $`O(S^{-4})`$ to the positive cut defects by the envelope curvature bound. The preparation has constant duration, with squared downstream amplitudes $`O(S^{-5})`$, and contributes $`O(S^{-5})`$. The terminal bulk and source residuals are also $`O(S^{-5})`$. The same exact dual defect identity proves $`\eta_*-\eta=O(S^{-4})`$. Elapsed time is $`S-2t_0`$ plus the fixed preparation time, so this is the claimed deadline order.

## Above the threshold, the gap is exponential

There is now enough slack at the center to balance the amplitudes exactly within each priced pair. Set $`u_1^2=u_2^2=q_L`$ and $`u_3^2=u_4^2=q_R`$, keeping the two outer internal hoppings at their caps. For a main-pulse duration $`S`$, take $`q_L(t)=e^{-\alpha|t-S/2|}`$ with $`\alpha>0`$ small, and solve the positive linear response
```math
q_R+a q_R'=q_L-a q_L',\qquad q_R(0)=q_L(0).
```
The two central balances now agree on $`j_2=f_2(q_L-aq_L')=f_2(q_R+aq_R')`$. Choose $`\alpha<1/a`$. By scalar comparison,
```math
\frac{1-a\alpha}{1+a\alpha}\le \frac{q_R}{q_L}\le
\frac{1+a\alpha}{1-a\alpha}.
```
For example, the lower comparison function is the lower ratio times $`q_L`$. Applying $`1+a\,d/dt`$ to it gives at most $`(1-a\alpha)q_L\le q_L-aq_L'`$; the upper comparison is analogous. The response equation gives $`|q_R'|\le C\alpha q_R`$. These bounds hold across the envelope maximum by absolute continuity. Hence $`j_2/(f_2\sqrt{q_Lq_R})=1+O(\alpha)`$, and the strict central slack $`J_{\text{c}}/J_*>1`$ accommodates the current for small fixed $`\alpha`$.

The other two fluxes are $`j_0=f_0q_L+x_1q_L'`$ and $`j_4=q_R-x_4q_R'`$, positive and comparable to their respective pair populations. Use receiver seed $`Kq_R(0)`$, final source reserve $`Kq_L(S)`$, and one common population scale, fixed by preparation and normalization as above. The unscaled total source drain lies between positive constants at fixed $`\alpha`$ as $`S`$ grows. A sufficiently large fixed $`K`$ and small fixed $`\alpha`$ ensure $`j_4\ge K q_R'`$ and $`j_0\ge -K q_L'`$. Thus the receiver population is at least $`Kq_R(t)`$ and the source population at least $`Kq_L(t)`$ throughout. The endpoint hopping squares are $`O(1/K)`$, so both caps are satisfied by first choosing $`K`$, then $`\alpha`$. The only contributions to the defect are from preparation and terminal residuals, all $`O(e^{-\alpha S/2})`$. The main pulse has exactly zero defect on both priced cuts.

For the converse, on any positively priced cut $`i`$ the defect bounds $`\int_0^T (u_i-u_{i+1})^2\,dt\le C\delta`$. Let $`W`$ be the instantaneous total downstream population. The cap on that cut and $`u_{i+1}^2\le W/x_{i+1}`$ give
```math
W'\le j_i\le C W+C(u_i-u_{i+1})^2.
```
Since $`W(0)=0`$, Grönwall's inequality gives $`\eta\le W(T)\le C e^{CT}\delta`$. This yields the exponential lower bound for protocols with yield at least $`\eta_*/2`$. Below that yield the gap is bounded away from zero.

The positive multipliers identify which local departures from the optimal stationary profile consume yield. At the threshold the zero-price center still enforces a one-sided bound on the central amplitude difference. The pulse transports that difference through the first derivative of the envelope, leaving the second derivative as the priced deviation that controls the yield.

## Reproduce the finite experiment

Run `python3 verification/link_threshold.py` from the repository root. The script checks the cone profile on each side of the threshold, constructs finite four-site bulk drives, charges preparation from the localized source and integrates the full six-site dynamics under the computed endpoint hops. The finite examples verify the displayed trajectories and caps. The asymptotic bounds use the arguments above.
