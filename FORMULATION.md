# Mathematical model and exact solution

## System

A gravity-fed buffer reservoir shifts run-of-river generation in time.
Water goes directly to the turbine in NORMAL, to storage in FILL, and from both
river and storage to the turbine in DISCHARGE. No electricity is purchased for
filling. The model is a stylised scheduling benchmark, not a hydraulic design.

Every 15-minute interval has duration $\Delta t=0.25$ h, $\tau=900$ s. The
inflow $Q_t$ is in m³/s, the day-ahead price $\lambda_t$ in €/MWh,
and the usable reservoir capacity $C$ in m³.

### Two-nozzle Pelton model

![Pelton efficiency and electrical power](results/power_flow_curve.png)

Let $x=Q/Q_{max}$ and $r(x)$ be the turbine efficiency divided by its peak value.

```math
H_{net}=234.43047(1-0.05x^2), \qquad \eta_T=0.90r(x),\qquad \eta_G=0.97.
```

```math
P(Q)=10^{-6}\rho g Q H_{net}\eta_T\eta_G\quad[\mathrm{MW}].
```

Density and gravity are 1000 kg/m³ and 9.81 m/s². Gross head, rated head loss, constant generator efficiency and design flow are illustrative assumptions. Design flow is 4.25 m³/s. Gross head is calibrated to give 8.025 MW at this flow. Inverting the same curve gives a discharge target of 4.05502 m³/s at 7.75 MW.

**Source.** European Small Hydropower Association (2004), [Guide on How to Develop a Small Hydropower Plant, chapter 6](https://www.rescoop.eu/uploads/rescoop/downloads/Part_2_ESHA_Guide_on_how_to_develop_a_small_hydropower_plant.pdf#page=32). Figure 6.30 provides the relative shape for two nozzles. Table 6.7 gives the multi-nozzle peak efficiency of 0.90. The following rounded values approximate the magenta curve by eye. They have limited graphical precision.

| Flow (% of design) | 5 | 10 | 15 | 20 | 25 | 30 | 35 | 40 | 45 |
|---|---|---|---|---|---|---|---|---|---|
| Relative efficiency (%) | 65 | 78 | 88 | 92 | 95 | 97 | 98.3 | 98.8 | 99 |
| Flow (% of design) | 48 | 52 | 60 | 70 | 80 | 90 | 95 | 100 | |
| Relative efficiency (%) | 98.7 | 95.3 | 97.2 | 98.9 | 99.8 | 100 | 99.8 | 99 | |

Linear interpolation joins knots. A straight bridge from 48% to 52% smooths a branch change near half load to keep power invertible. Below 5% the model extends linearly to zero efficiency at zero flow. These are numerical assumptions. In the historical base case, 3 intervals in 2024 and 27 in 2025 fall below 5% of design flow. No minimum stable load or explicit nozzle switching is modelled.

The implementation samples 1,001 equally spaced flows, checks strict monotonicity and interpolates power in both directions. Normal power is $P_t^N=P(\min(Q_t,Q_{max}))$ and discharge power is $P^D=P(Q_D)$. The solver uses these precomputed powers.

### Three operating modes

- NORMAL: turbine takes the available river flow up to its limit;
  the reservoir inventory stays fixed, and excess water spills.
- FILL: plant remains off during each entire interval; fill until full with
  inflow, spilling the excess on the last interval. Once started, it cannot pause.
- DISCHARGE: fixed total turbine flow $Q_D$, combining river and storage.
  Continue until empty; do not pause to arbitrage another price peak.
  A new discharge starts only when river flow is below $Q_D$.
  If the river alone meets the target in an active discharge, storage withdrawal
  is temporarily zero. The final interval can contain a fraction of discharge
  and a remainder of normal generation.

The offered water per fill interval is $a_t=\tau Q_t$. The requested reservoir
withdrawal per discharge interval is $d_t=\tau\max(0,Q_D-Q_t)$.
If $c_t$ indicates FILL, $f_t\in[0,1]$ is the share of the interval spent
discharging, and $A_t$ is actual stored water,

```math
V_{t+1}=V_t+A_t-f_td_t,\quad 0\le V_t\le C,\quad V_0=V_T=0.
```

$A_t=\min(a_t,C-V_t)$ in FILL and zero otherwise. Filling and discharging
are mutually exclusive. Average power is

```math
\bar P_t=(1-c_t-f_t)P_t^N+f_tP^D.
```

Spill is tracked as incoming river volume plus released storage minus turbine
volume and newly stored water. Both the reservoir and system water balances
are checked. No independent economic IDLE mode is available.

## Revenue objective

Maximise gross annual electricity-market revenue relative to the common no-storage
reference:

```math
\max\sum_{t=0}^{T-1}\lambda_t\Delta t(\bar P_t-P_t^N).
```

## Dynamic programming solution

For $C=0$, the model uses NORMAL throughout and earns zero incremental revenue. For $C>0$, the following recurrence applies.

Because FILL and DISCHARGE must be complete, their finish boundaries are
determined solely by start time and cumulative available water. At the decision
boundaries there are only two inventory states: EMPTY and FULL. Intermediate
volumes occur inside the compulsory cycle edges, not at a decision point.

Define $F(t)$ as the first boundary at which cumulative fill water since $t$
reaches $C$, and $D(t)$ as the first boundary for cumulative deficit water
to reach $C$. Both are found by binary search in prefix sums. The last
discharge interval uses only the fraction needed to empty the reservoir.

```math
\phi_t=\frac{C-\sum_{k=t}^{D(t)-2} d_k}{d_{D(t)-1}}.
```

The denominator is positive at the first crossing. A sum with no terms equals zero.

Let $B_t=\lambda_t P_t^N\Delta t$ and
$G_t=\lambda_t(P^D-P_t^N)\Delta t$. The arc rewards are

```math
L_F(t)=-\sum_{k=t}^{F(t)-1} B_k,
```

```math
L_D(t)=\sum_{k=t}^{D(t)-2}G_k+\phi_t G_{D(t)-1}.
```

### Bellman recurrences

At each boundary, the operator can continue normal generation for one interval or begin a feasible transition.

```math
J_E(t)=\max\left[J_E(t+1),L_F(t)+J_F(F(t))\right].
```

```math
J_F(t)=\max\left[J_F(t+1),L_D(t)+J_E(D(t))\right].
```

The notation $J_F$ refers to the FULL state, not the FILL action.
Infeasible edges are omitted. Terminal values are $J_E(T)=0$ and
$J_F(T)=-\infty$. The path starts in EMPTY at $t=0$. All edges advance
time, so the graph is a DAG; backward induction considers every feasible
first action and proves exactness under these fixed operating rules.
Floating-point cumulative sums are used with a small numerical tolerance.
Complexity is $O(T\log T)$ with binary searches and $O(T)$ memory. The annual
solution is not a rolling horizon, and not an unrestricted MILP.

## Capacity-value analysis

For capacities $C_i\in\{0,12000,24000,36000\}$, let $R_i$ be annual gross
revenue. For each additional chamber, $i=1,2,3$, the three reported metrics are

```math
U_i=R_i-R_0,\qquad M_i=R_i-R_{i-1},\qquad m_i=\frac{M_i}{12{,}000}.
```

Here $U_i$ is total added revenue, $M_i$ is the increment from the latest chamber and $m_i$ is that increment per cubic metre.
Diminishing positive marginal values are an empirical observation for the
two study years, not a constraint. Since complete-cycle feasible
sets need not be nested, increasing capacity does not universally guarantee
higher revenue under this particular policy. CAPEX and OPEX are not included.

## Data and sensitivity

The historical study uses supplied HEnEx DAM clearing prices for market years
2024 and 2025, aligned on a continuous UTC axis with Brussels delivery-year
boundaries. Hourly prices are repeated across quarter hours where applicable.
Accepted no-storage 15-minute power readings are rescaled by a constant factor before applying the inverse Pelton curve. This preserves relative power and timestamps, not the original water volume. The inferred flow is a turbine-flow proxy. Spill, outages and curtailment cannot be inferred independently. The input filter retains only previously validated power records. Recorded zeros, upstream interpolations, ambiguous plateaus, out-of-range values and other rejected records are treated as gaps and processed anew. Sixteen 2025 readings exceed the new curve after scaling and are excluded from direct inversion. The full optimisation requires authorised scaled power and price files. With no inputs, the notebook checks and aggregates the historical monthly results.

The seasonal scenario interpolates only short gaps (up to 2 h, with matching
endpoints within 30%); otherwise it uses the median of observed neighbouring
samples within +/-7 days, then month or overall fallback. The zero-flow
sensitivity sets missing intervals to zero without implying physically dry
river conditions. The same imputed inflow and prices are used in each capacity
comparison, without deleting intervals.

## Limitations

Perfect foresight is an idealised upper bound on scheduling value under this
policy. No pumping, detailed turbine controls, start costs,
hydraulic transients, head variation with reservoir level, spill constraints,
environmental flows, outages during dispatch, CAPEX, or real-time uncertainty
are represented. The illustrative P(Q) has flow-dependent head/efficiency,
not a measured manufacturer's characteristic. An actual sizing decision
requires site-specific constraints and investment-cost analysis.
