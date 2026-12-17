# Steady-State Thermal-Node Modelling — Principles

A reference distilled from a PCB-on-thermally-isolated-island model. It captures
the physical model, the control-state logic, and — most importantly — the
principles for representing discrete-state controllers (protection throttle,
bang-bang heater, temperature-switched heat pipe) in a **steady-state parameter
sweep** where there is no time history. These principles are tool-agnostic.

---

## 1. Physical model: a series resistance stack

The system is reduced to two thermal nodes and a linear resistance stack. The
same heat flow passes through both resistances, so they are in series:

```
PCB  --R_pi-->  island  --R_ia-->  ambient
```

- `T_island = T_amb + P_total · R_ia`
- `T_pcb    = T_amb + P_total · (R_ia + R_pi) = T_island + P_total · R_pi`

Everything is steady state — no transient, no time constant. Each ambient point
is solved independently.

Key consequences of linearity, used repeatedly:

- **`T_pcb − T_island = P · R_pi` is independent of `R_ia`.** The PCB always sits
  a fixed offset above the island for a given power, whatever the heat pipe does.
- **Superposition / averaging holds** (see §4): the time-average of a linear
  system's response equals its response to the time-average input.

`R_pi` is a thin conduction gap (`gap / (k · area)`). `R_ia` is a parallel
combination of paths — a main path plus fixed parasitic leakage paths
(`1/R_ia = Σ 1/R_i`).

---

## 2. Control lives on one sensor; the environment is only swept

A single principle removes most ambiguity: **all sensing and control reference
one node (here the PCB); ambient is only the independent sweep variable.** Nothing
in the model reads or reacts to ambient directly. This keeps the control logic
honest and avoids coupling decisions to a quantity the hardware can't measure.

Discrete operating states:

- **Electronics power**: a small set of fixed levels (`base`, `reduced`, `full`).
- **Heater**: additive power, mutually exclusive with full power (never on while
  the electronics run at power).
- **Protection**: throttles `full → reduced` when full power would push the
  sensed node past its limit.

State values are fixed inputs, refined per-part later. "Flag, don't guess" — where
the operating point is genuinely undetermined, mark the region rather than assert
a value (see §6).

---

## 3. Hysteresis in a steady-state sweep → represent as a band

A hysteretic switch is history-dependent, but a steady-state sweep has no history.
The resolution is to classify each point by which discrete states are
**self-consistent**, returning a *band* (lo, hi) rather than a single value where
the answer is not unique. For a two-state switch with thresholds `ON`/`OFF` (or
`OPEN`/`CLOSE`) driven by the node temperature:

Compute the equilibrium temperature each state *would* settle at, then test
whether that state sustains itself under the hysteresis rule:

- **Only state A consistent** → single value at A's equilibrium.
- **Only state B consistent** → single value at B's equilibrium.
- **Both consistent** → *bistable*; result depends on history. Report the band
  spanning both equilibria.
- **Neither consistent** → the switch *cycles* and the node **regulates within
  the threshold band**. Report `[lower_threshold, upper_threshold]`.

**Critical subtlety (regulation clamp):** in the cycling case, clamp to the
*thresholds*, not to the two runaway equilibria. Each state heads toward its own
equilibrium, but the switch flips at the threshold *before* the node ever gets
there, so the physically reached range is the narrow threshold band, not the wide
span of equilibria. Clamping to the equilibria over-states the excursion.

This same pattern describes a variable-conductance heat pipe (two resistances,
switched on island temperature) — where the "regulation" case is exactly the VCHP
holding its node near setpoint across a wide ambient range, the reason the device
exists. It also describes a bang-bang heater on the PCB.

---

## 4. Duty-cycle modulation → instantaneous band + averaged line

When a controller modulates between two discrete states to hold a setpoint, two
distinct quantities must be shown, because they answer different design questions:

- **Instantaneous** value is a *band* between the two discrete states (the
  hardware is always in one or the other). Size supplies, drivers, and ripple to
  the **band edges**.
- **Duty-cycle average** is a single line, equal to whatever holds the setpoint.
  Use the **average** for anything thermally averaged (junction temperature,
  reliability).

For a linear system the average is exact, not approximate:
`mean_temp = T_amb + P_avg · R`, because averaging a linear ODE's periodic steady
state gives the response to the mean input. So the hold-setpoint power is

```
P_avg = (T_setpoint − T_amb) / R_tot     (clamped to [P_low, P_high])
```

This tapers linearly across the modulation window: high power at one edge, low at
the other. A ceiling controller (protection) and a floor controller (heater)
produce the same shape — power falls as ambient rises through the window — just at
opposite ends of the sweep.

---

## 5. Corner-matching: single threshold vs hysteresis band

A subtle but important consistency rule when overlaying the instantaneous band and
the averaged line:

- **Single-threshold controller** (e.g. protection at one limit): the band edges
  and the average-line clamp corners reference the *same* value, so they coincide
  automatically. A simple `clip(P_hold, low, high)` is correct.
- **Hysteresis-band controller** (e.g. heater with distinct `ON`/`OFF`): the two
  corners reference *different* thresholds — the cold corner is set by the high
  power reaching `OFF`, the warm corner by the low power reaching `ON`. **No single
  setpoint hits both corners.** Interpolate the average between the *explicit band
  edges* instead of clipping against a midpoint:

```
edge_cold = OFF_threshold − P_high · R_tot     # high power just reaches OFF
edge_warm = ON_threshold  − P_low  · R_tot     # low power just reaches ON
P_avg = interp(T_amb, [edge_cold, edge_warm], [P_high, P_low])   # clamps outside
```

Deriving the edges from the *same* parameters the solver uses for the band keeps
the line and the fill locked together as parameters change. (Side effect worth
noting: the effective held temperature drifts from `OFF` at one edge to `ON` at
the other — correct bang-bang behaviour, not an artifact.)

---

## 6. Undetermined and out-of-spec regions are marked, not asserted

Two distinct region types recur and should be visually distinguished:

- **Not-guaranteed (modulation) region**: where the controller modulates between
  two states and the exact operating point depends on duty, mark the area (e.g.
  hatched) between the two bounding curves rather than drawing a single line
  through it. Example: between the reduced-power curve and the limit, when full
  would exceed the limit but reduced holds under it.
- **Over-limit / cannot-hold region**: beyond the **lift-off point** — where even
  the minimum-power curve crosses the limit — the setpoint can no longer be held.
  Mark the area between the limit and the achieved curve with a distinct (heavier)
  hatch. The lift-off point is simply where the minimum-power curve crosses the
  limit; the two regions meet there at zero height.

Design margin reads directly off the lift-off point: lowering `R_ia` (or the
heat-pipe conducting resistance) pushes it toward higher ambient.

---

## 7. Envelope and reference conventions

- **Operating envelope** = element-wise min/max across all scenarios, so it stays
  correct even where curves cross. Cap the fill at the limit (`min(env_hi, limit)`
  with a `where=(env_lo ≤ limit)` guard so it closes off cleanly once the whole
  band is over-limit) — the bounding *lines* can still show genuine excursions
  above the cap.
- **Design-point check**: report the resistance the stack needs to land a chosen
  power at the limit at a chosen ambient (`R_tot = (limit − T_amb) / P`), so the
  gap between target and actual is explicit.
- **Bands as fills, averages/representatives as lines** — keep instantaneous
  ranges and duty-averages visually separated.
- Fixed axis limits for stable framing across parameter sweeps; keep dense
  legends/annotations off the plot area.

---

## 8. Regime separation (a validity caveat)

The analytic per-mechanism reductions above assume each switching mechanism is
resolved with the others' states fixed. This is valid **only while the mechanisms
are separated in ambient** (heater at the cold end, heat-pipe switch at mid-range,
protection at the hot end). If setpoints are pushed together — e.g. the heater
band moved up near the heat-pipe setpoint — the mechanisms interact and the
decoupled treatment must be rechecked (or replaced with a coupled fixed-point /
relaxation solve). Always re-verify separation after retuning thresholds.

---

## Portable checklist

1. Reduce to a linear resistance stack; exploit `ΔT = P·R` and linear averaging.
2. Put all control on measurable nodes; make the environment an input only.
3. For any hysteretic switch, return a **band**; clamp regulation to the
   **thresholds**, not the equilibria.
4. Show discrete-state modulation as an **instantaneous band** plus a
   **duty-average line**.
5. Match band/line corners: single threshold → clip; hysteresis band →
   interpolate between explicit edges.
6. **Mark** undetermined and over-limit regions; don't assert a single value.
7. Cap envelopes at limits but let bounding lines show real excursions.
8. Check regime separation before trusting the decoupled solution.
