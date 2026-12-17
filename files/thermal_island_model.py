"""
Steady-state thermal model: PCB on a thermally-isolated aluminium island.

Heat path (series stack, same heat flows through both):

    PCB  --R_pi-->  island  --R_ia-->  ambient

    R_pi : PCB-to-island resistance  (thin conduction gap, stagnant air)
    R_ia : island-to-ambient resistance (parallel paths). The main path is a
           variable-conductance heat pipe (VCHP) that SWITCHES between a low
           and a high resistance on the island temperature; the rest are
           fixed parasitic leakage paths.

    T_island = T_amb  + P_total * R_ia
    T_pcb    = T_amb  + P_total * (R_ia + R_pi)   = T_island + P_total * R_pi

CONTROL / SENSING
    All electronics sensing/control is on the PCB. Ambient is only the swept
    environmental input. Electronics dissipation is base / reduced / full;
    running FULL is throttled to REDUCED if it would push the PCB past
    PCB_LIMIT. A heater (idle only) adds power with hysteresis when the PCB
    is cold. The heater is NEVER on while the electronics run at power.

VCHP (island-temperature switched, conduct-when-hot, with hysteresis)
    island above VCHP_T_OPEN  -> R_LOW  (conducting, sheds heat)
    island below VCHP_T_CLOSE -> R_HIGH (blocking)
    In between, the state holds (hysteresis). Where neither static state is
    self-consistent the pipe cycles and the island REGULATES within
    [VCHP_T_CLOSE, VCHP_T_OPEN] - the classic VCHP setpoint plateau. Where
    both static states are consistent the result is history-dependent and is
    reported as a band spanning the two.

Everything is steady state - no time dependence, no transient.
"""

import numpy as np
import matplotlib.pyplot as plt

# ===========================================================================
#  PARAMETERS - edit these
# ===========================================================================

# --- 1. Ambient sweep (degC) ----------------------------------------------
T_AMB_MIN   = -55.0
T_AMB_MAX   =  70.0     # operational ceiling (marker); sweep auto-extends
T_AMB_STEP  =   1.0
T_MARK_AMBIENT = [-55.0, 55.0, 70.0]  # vertical reference lines (ambient)
T_MARK_HORIZ   = -55.0                # horizontal reference line (temperature)

# --- 2. Power states (W, all fixed) ---------------------------------------
P_BASE      =  2.0      # idle / base electronics load
P_FULL      = 32.4      # full electronics dissipation
P_REDUCED   = 11.6      # throttled electronics dissipation (hot protection)
P_HEATER    = 17.2      # heater contribution when active (adds on top)

# --- 3. Control thresholds (PCB sensor, degC) -----------------------------
PCB_LIMIT   = 85.0      # max allowed PCB temp; FULL -> REDUCED above this
HEATER_ON   = 14.0      # heater switches ON  below this PCB temp
HEATER_OFF  = 16.0      # heater switches OFF above this PCB temp  (> HEATER_ON)

# --- 4. PCB-to-island resistance : thin conduction gap --------------------
#        R_pi = gap / (k * area)
GAP_THICKNESS = 20e-6       # m      stagnant-air gap (20 micron default)
K_AIR         = 0.026       # W/m.K  air conductivity
CONTACT_AREA  = 2.0e-3      # m^2    PCB-to-island contact footprint  <-- set

# --- 5. Island-to-ambient resistances -------------------------------------
#   Fixed parasitic leakage paths (K/W), combined in parallel:
ISLAND_TO_AMBIENT_PATHS = [
    20.0,   # mounting-foot leakage
    30.0,   # connector / cable leakage
]
#   Variable-conductance (VCHP) main path, switched on ISLAND temperature
#   with a small hysteresis band (conduct when hot):
VCHP_R_LOW   = 0.5      # K/W  conducting state (island hot)
VCHP_R_HIGH  = 1.5      # K/W  blocking  state (island cold)
VCHP_T_OPEN  = 52.0     # island temp above which it switches to R_LOW
VCHP_T_CLOSE = 48.0     # island temp below which it switches to R_HIGH

# --- 6. Plot options ------------------------------------------------------
SHOW_ISLAND      = True   # also draw island temperatures (faint)
SHOW_CONST_POWER = True   # draw constant-power reference curves (VCHP-aware)
SHOW_POWER       = True   # add a right-hand axis with total power (W)
SHOW_VCHP_BAND   = True   # mark the VCHP island setpoint band
SAVE_PNG         = True   # write thermal_model.png next to the script

# fixed axis limits (set either to None for autoscale)
X_LIM = (-55.0, 85.0)     # ambient-axis limits (degC)
Y_LIM = (-60.0, 110.0)    # temperature-axis limits (degC)

# ===========================================================================
#  DERIVED RESISTANCES
# ===========================================================================
assert HEATER_OFF > HEATER_ON, "HEATER_OFF must be above HEATER_ON"
assert VCHP_T_OPEN > VCHP_T_CLOSE, "VCHP_T_OPEN must be above VCHP_T_CLOSE"

R_pi    = GAP_THICKNESS / (K_AIR * CONTACT_AREA)                        # K/W
R_fixed = 1.0 / np.sum(1.0 / np.array(ISLAND_TO_AMBIENT_PATHS, float))  # K/W

# island-to-ambient with the VCHP in each state (VCHP in parallel with fixed)
R_ia_low  = 1.0 / (1.0 / VCHP_R_LOW  + 1.0 / R_fixed)   # conducting
R_ia_high = 1.0 / (1.0 / VCHP_R_HIGH + 1.0 / R_fixed)   # blocking

R_tot_low  = R_pi + R_ia_low     # PCB->ambient, VCHP conducting
R_tot_high = R_pi + R_ia_high    # PCB->ambient, VCHP blocking


# ===========================================================================
#  SOLVER  (steady state)
# ===========================================================================
def vchp_island(t_amb, P):
    """Island-temperature band for a fixed total power P, resolving the VCHP
    switch with hysteresis. Returns (isl_lo, isl_hi); lo == hi unless the
    result is a regulation or bistable band."""
    isl_low  = t_amb + P * R_ia_low     # if conducting (cooler island)
    isl_high = t_amb + P * R_ia_high    # if blocking   (hotter island)

    low_ok  = isl_low  >= VCHP_T_CLOSE  # conducting self-sustains
    high_ok = isl_high <= VCHP_T_OPEN   # blocking   self-sustains

    if low_ok and not high_ok:
        return isl_low, isl_low
    if high_ok and not low_ok:
        return isl_high, isl_high
    if low_ok and high_ok:                       # bistable (history-dependent)
        return isl_low, isl_high
    return VCHP_T_CLOSE, VCHP_T_OPEN              # regulation: island pinned


def pcb_for_power(t_amb, P):
    """Representative (upper-edge) PCB temperature at fixed power P."""
    _, ih = vchp_island(t_amb, P)
    return ih + P * R_pi


def scenario(t_amb, mode):
    """Steady-state (pcb_lo, pcb_hi, isl_lo, isl_hi, p_lo, p_hi) at one ambient.

    mode = 'active' : electronics FULL, throttled to REDUCED by protection;
                      heater locked out.
    mode = 'idle'   : base load, heater free to cycle (hysteresis on PCB).
    Bands (lo != hi) appear inside the VCHP regulation/bistable zone and
    inside the heater hysteresis band.
    """
    if mode == 'active':
        P = P_FULL
        il, ih = vchp_island(t_amb, P)
        if ih + P * R_pi > PCB_LIMIT:               # protection: throttle to reduced
            P = P_REDUCED
            il, ih = vchp_island(t_amb, P)
        return il + P * R_pi, ih + P * R_pi, il, ih, P, P

    # --- idle ---
    il0, ih0 = vchp_island(t_amb, P_BASE)
    if ih0 + P_BASE * R_pi >= HEATER_ON:            # warm enough, heater off
        return (il0 + P_BASE * R_pi, ih0 + P_BASE * R_pi, il0, ih0,
                P_BASE, P_BASE)

    Pon = P_BASE + P_HEATER
    il1, ih1 = vchp_island(t_amb, Pon)
    if ih1 + Pon * R_pi <= HEATER_OFF:              # heater on continuously
        return (il1 + Pon * R_pi, ih1 + Pon * R_pi, il1, ih1, Pon, Pon)

    # heater cycling: PCB pinned in [HEATER_ON, HEATER_OFF]; power/island band
    isl_lo = min(il0, il1)
    isl_hi = max(ih0, ih1)
    return HEATER_ON, HEATER_OFF, isl_lo, isl_hi, P_BASE, Pon


# ===========================================================================
#  SWEEP
# ===========================================================================
# extend the sweep to where the idle (base-load) PCB reaches the limit; in
# that hot regime the VCHP is conducting, so use the low-resistance stack
T_AMB_PCB85_IDLE = PCB_LIMIT - P_BASE * R_tot_low
T_AMB_END = max(T_AMB_MAX, np.ceil(T_AMB_PCB85_IDLE))
T_amb = np.arange(T_AMB_MIN, T_AMB_END + 0.5 * T_AMB_STEP, T_AMB_STEP)

act = np.array([scenario(t, 'active') for t in T_amb], float)
idl = np.array([scenario(t, 'idle')   for t in T_amb], float)

act_pcb_lo, act_pcb_hi, act_isl_lo, act_isl_hi, act_p_lo, act_p_hi = act.T
idl_pcb_lo, idl_pcb_hi, idl_isl_lo, idl_isl_hi, idl_p_lo, idl_p_hi = idl.T

# overall operating envelope
env_lo = np.minimum(act_pcb_lo, idl_pcb_lo)
env_hi = np.maximum(act_pcb_hi, idl_pcb_hi)

# constant-power reference curves (VCHP-aware)
T_pcb_full    = np.array([pcb_for_power(t, P_FULL)    for t in T_amb])
T_pcb_reduced = np.array([pcb_for_power(t, P_REDUCED) for t in T_amb])
T_pcb_base    = np.array([pcb_for_power(t, P_BASE)    for t in T_amb])


# ===========================================================================
#  DIAGNOSTICS
# ===========================================================================
def amb_at_limit(power):
    """Ambient at which a constant power puts the PCB at PCB_LIMIT (VCHP hot)."""
    return PCB_LIMIT - power * R_tot_low

print("=" * 62)
print("THERMAL STACK  (VCHP: low = conducting, high = blocking)")
print(f"  R_pi                     = {R_pi:6.3f} K/W")
print(f"  R_ia   (low / high)      = {R_ia_low:6.3f} / {R_ia_high:6.3f} K/W")
print(f"  R_tot  (low / high)      = {R_tot_low:6.3f} / {R_tot_high:6.3f} K/W")
print(f"  VCHP switch (island)     = {VCHP_T_CLOSE:.0f} .. {VCHP_T_OPEN:.0f} C")
print("-" * 62)
print("AMBIENT AT WHICH PCB REACHES 85 C (VCHP conducting)")
print(f"  full   ({P_FULL:4.1f} W) -> {amb_at_limit(P_FULL):6.1f} C ambient")
print(f"  reduced({P_REDUCED:4.1f} W) -> {amb_at_limit(P_REDUCED):6.1f} C ambient")
print(f"  base   ({P_BASE:4.1f} W) -> {amb_at_limit(P_BASE):6.1f} C ambient")
print("-" * 62)
print("HEATER (hysteresis on PCB sensor)")
print(f"  ON below {HEATER_ON:.1f} C , OFF above {HEATER_OFF:.1f} C")
print("-" * 62)
print("DESIGN-POINT CHECK (full power, VCHP conducting)")
print(f"  PCB at 55 C ambient = {pcb_for_power(55.0, P_FULL):6.1f} C"
      f"   (target 85 C -> need R_tot = {(85 - 55) / P_FULL:.3f} K/W)")
print("=" * 62)


# ===========================================================================
#  PLOT
# ===========================================================================
fig, ax = plt.subplots(figsize=(9, 6))

# overall operating envelope, capped at the PCB limit
env_hi_cap = np.minimum(env_hi, PCB_LIMIT)
ax.fill_between(T_amb, env_lo, env_hi_cap, where=(env_lo <= PCB_LIMIT),
                color='tab:orange', alpha=0.12, label='Operating envelope')

# power-modulation zone: full would exceed the limit but reduced stays under
# it, so the unit self-modulates full<->reduced and the PCB can sit anywhere
# between the reduced-power curve and the limit -> not guaranteed
mod_mask = (T_pcb_full > PCB_LIMIT) & (T_pcb_reduced <= PCB_LIMIT)
ax.fill_between(T_amb, T_pcb_reduced, PCB_LIMIT, where=mod_mask,
                facecolor='tab:red', alpha=0.10, hatch='////',
                edgecolor='tab:red', linewidth=0.0,
                label='not guaranteed (power modulation)')

# over-limit zone: even reduced power cannot hold the PCB under the limit,
# from the lift-off point (reduced curve crosses PCB_LIMIT) rightward
over_mask = T_pcb_reduced > PCB_LIMIT
ax.fill_between(T_amb, PCB_LIMIT, T_pcb_reduced, where=over_mask,
                facecolor='tab:red', alpha=0.22, hatch='xxx',
                edgecolor='darkred', linewidth=0.0,
                label='over limit')

# idle heater-hysteresis band (active has no heater, so no band)
ax.fill_between(T_amb, idl_pcb_lo, idl_pcb_hi, color='tab:blue', alpha=0.18)

# scenario representative traces (upper edge of each band)
ax.plot(T_amb, act_pcb_hi, color='tab:red',  lw=2.2,
        label='PCB - active (full->reduced protected)')
ax.plot(T_amb, idl_pcb_hi, color='tab:blue', lw=2.2,
        label='PCB - idle (base + heater when cold)')

# constant-power references
if SHOW_CONST_POWER:
    ax.plot(T_amb, T_pcb_full,    color='0.5', lw=1, ls='--', label=f'const {P_FULL:.1f} W')
    ax.plot(T_amb, T_pcb_reduced, color='0.5', lw=1, ls=':',  label=f'const {P_REDUCED:.1f} W')
    ax.plot(T_amb, T_pcb_base,    color='0.5', lw=1, ls='-.', label=f'const {P_BASE:.1f} W')

# island temperatures (faint) - these show the VCHP setpoint plateau
if SHOW_ISLAND:
    ax.plot(T_amb, act_isl_hi, color='tab:red',  lw=1, alpha=0.4,
            label='island - active')
    ax.plot(T_amb, idl_isl_hi, color='tab:blue', lw=1, alpha=0.4,
            label='island - idle')

# reference lines
ax.axhline(PCB_LIMIT,  color='red',  lw=1, ls='--', alpha=0.7)
ax.axhline(HEATER_ON,  color='blue', lw=1, ls=':',  alpha=0.7)
ax.axhline(HEATER_OFF, color='blue', lw=1, ls=':',  alpha=0.7)
ax.text(T_AMB_MIN, PCB_LIMIT + 1,  f'  PCB limit {PCB_LIMIT:.0f} C', color='red', fontsize=8)
ax.text(T_AMB_MIN, HEATER_OFF + 1, f'  heater band {HEATER_ON:.0f}..{HEATER_OFF:.0f} C',
        color='blue', fontsize=8)

# VCHP island setpoint band
if SHOW_VCHP_BAND:
    ax.axhspan(VCHP_T_CLOSE, VCHP_T_OPEN, color='tab:green', alpha=0.08)
    ax.axhline(VCHP_T_OPEN,  color='tab:green', lw=0.8, ls=(0, (3, 3)), alpha=0.7)
    ax.axhline(VCHP_T_CLOSE, color='tab:green', lw=0.8, ls=(0, (3, 3)), alpha=0.7)
    ax.text(T_amb[-1], VCHP_T_OPEN + 0.5,
            f'VCHP island {VCHP_T_CLOSE:.0f}..{VCHP_T_OPEN:.0f} C  ',
            color='tab:green', fontsize=7, ha='right', va='bottom')

# vertical ambient reference lines
xtrans = ax.get_xaxis_transform()      # x in data coords, y in axes fraction
for tx in T_MARK_AMBIENT:
    ax.axvline(tx, color='0.4', lw=0.8, ls=(0, (4, 3)), alpha=0.6)
    ax.text(tx, 0.99, f' {tx:.0f} C', transform=xtrans, rotation=90,
            va='top', ha='left', fontsize=7, color='0.35')

# horizontal temperature reference line (-55)
ax.axhline(T_MARK_HORIZ, color='0.4', lw=0.8, ls=(0, (4, 3)), alpha=0.6)
ax.text(T_amb[0], T_MARK_HORIZ + 1.5, f'  {T_MARK_HORIZ:.0f} C ref',
        ha='left', va='bottom', fontsize=7, color='0.35')

# resistance / power summary strip (placed below the chart, figure coords)
summary = (
    f"R_pi = {R_pi:.3f}     R_ia = {R_ia_low:.3f} / {R_ia_high:.3f}     "
    f"R_tot = {R_tot_low:.3f} / {R_tot_high:.3f}   K/W  (VCHP low / high)\n"
    f"P:  base {P_BASE:.1f}    full {P_FULL:.1f}    reduced {P_REDUCED:.1f}    "
    f"heater {P_HEATER:.1f}   W        VCHP island {VCHP_T_CLOSE:.0f} .. {VCHP_T_OPEN:.0f} C"
)
fig.text(0.5, 0.015, summary, ha='center', va='bottom', family='monospace',
         fontsize=7,
         bbox=dict(boxstyle='round', facecolor='white', alpha=1.0, edgecolor='0.7'))

ax.set_xlabel('Ambient temperature (C)')
ax.set_ylabel('Temperature (C)')
ax.set_title('PCB / island steady-state temperature vs ambient')
ax.grid(True, alpha=0.3)
if X_LIM is not None:
    ax.set_xlim(*X_LIM)
if Y_LIM is not None:
    ax.set_ylim(*Y_LIM)

# right-hand axis: total power (electronics + heater), stepped
if SHOW_POWER:
    ax2 = ax.twinx()

    # --- active power: modulates full<->reduced to hold the PCB ceiling.
    # instantaneously a band; the duty-average is the diagonal between the
    # band edges (full where full hits the limit, reduced where reduced does).
    T_act_full_edge = PCB_LIMIT - P_FULL    * R_tot_low   # full  reaches limit
    T_act_red_edge  = PCB_LIMIT - P_REDUCED * R_tot_low   # reduced reaches limit
    P_active_avg = np.interp(T_amb, [T_act_full_edge, T_act_red_edge],
                             [P_FULL, P_REDUCED])
    ax2.fill_between(T_amb, P_REDUCED, P_FULL, where=mod_mask,
                     facecolor='tab:green', alpha=0.10, hatch='////',
                     edgecolor='tab:green', linewidth=0.0)
    ax2.plot(T_amb, P_active_avg, color='tab:green', lw=1.6, ls='--',
             label='power - active (avg)')

    # --- idle power: heater modulates base<->base+heater to hold the PCB
    # floor. The heater has a hysteresis band, so the two corners reference
    # different thresholds - full heater reaching HEATER_OFF at the cold edge,
    # base load reaching HEATER_ON at the warm edge (VCHP blocking, R_tot_high).
    # Interpolate between those edges so the average matches the band corners.
    T_idle_cold_edge = HEATER_OFF - (P_BASE + P_HEATER) * R_tot_high
    T_idle_warm_edge = HEATER_ON  -  P_BASE             * R_tot_high
    P_idle_avg = np.interp(T_amb, [T_idle_cold_edge, T_idle_warm_edge],
                           [P_BASE + P_HEATER, P_BASE])
    heat_mask = idl_p_lo != idl_p_hi          # heater cycling window
    ax2.fill_between(T_amb, P_BASE, P_BASE + P_HEATER, where=heat_mask,
                     facecolor='tab:purple', alpha=0.10, hatch='\\\\\\\\',
                     edgecolor='tab:purple', linewidth=0.0)
    ax2.plot(T_amb, P_idle_avg, color='tab:purple', lw=1.6, ls='--',
             label='power - idle (avg)')

    ax2.set_ylabel('Total power (W)')
    ax2.set_ylim(0, (P_FULL + P_HEATER) * 1.15)

# combined legend across both axes
handles, labels = ax.get_legend_handles_labels()
if SHOW_POWER:
    h2, l2 = ax2.get_legend_handles_labels()
    handles, labels = handles + h2, labels + l2
leg = ax.legend(handles, labels, loc='upper center', bbox_to_anchor=(0.5, -0.09),
                ncol=4, fontsize=7)
leg.get_frame().set_facecolor('white')
leg.get_frame().set_alpha(1.0)

fig.subplots_adjust(left=0.08, right=0.90, top=0.93, bottom=0.30)

if SAVE_PNG:
    fig.savefig('thermal_model.png', dpi=150, bbox_inches='tight')

plt.show()
