import numpy as np
import tabulate as tb
import matplotlib.pyplot as plt

#params
MTOW = 19.2 *1000#kg
EW = 8.6 *1000 #kg
payload = 7.7 *1000 #kg
Cruise_speed = 0.9 #mach
Max_speed = 2.0 #mach

#User input for speed and mode
speed = input('At which speed are we flying? Type "cruise" or "max": ').lower()
print(speed)
mode = input('Do you want dry or wet mode?: ').lower()
print(mode)

def Mach_number(speed):
    if speed == 'cruise':
        M = Cruise_speed
    elif speed == 'max':
        M = Max_speed
    return M

combat_radius = 550 #km
ferry_range = 4200 #km
ceiling = 15.2*1000 #m
cruise_alt = 11*1000 #m
ambient_temp = 216 #K #static
ambient_pressure = 0.22631e5 #Pa #static
ISA_temp = 288.15 #K
ISA_pressure = 101325 #Pa


#Engine Specs @ 11km
#Afterburning turbofan
length = 4.851 #m
diameter = 1.181 #m
dry_weight = 1696 #kg

#Axial compressor w 3 fans and 10 compressor stages
BPR = 0.36
Corrected_mdot = 110 #kg/s
LPC_p_ratio = 3
OPR = 32
TIT = 1700 #K
afterburner_temp = 2200 #k (wet mode)

Inlet_p_ratio = 0.98 #subsonic
def Inlet_p_ratio_ss(M):
    inlet_p_ratio_ss = 1- 0.075*(M-1)**1.35
    return inlet_p_ratio_ss #supersonic

Comp_is_efficiency = 0.85
Turbine_is_efficiency = 0.87
Mech_efficiency = 0.99
Main_comb_efficiency = 0.99
AB_comb_efficiency = 0.97
Comb_chamber_pr = 0.95
AB_p_ratio_dry = 0.97
AB_p_ratio_wet = 0.94
Nozzle_efficiency_dry = 0.98
Nozzle_efficiency_wet = 0.96
CP_air = 1000
kappa_air = 1.4
CP_gas = 1150
kappa_gas = 1.33
fuel_caloric_value = 43e6 #J
R_air = CP_air*((kappa_air-1)/kappa_air) #J/kgK
R_gas = CP_gas*((kappa_gas-1)/kappa_gas) #J/kgK

#Inlet stage 2
def inlet(M, ambient_t, ambient_p):
    total_ambient_pressure = ambient_p * (1 + (kappa_air-1)/2 * M**2)**(kappa_air/(kappa_air-1))
    total_ambient_temperature = ambient_t * (1 + (kappa_air-1)/2 * M**2)
    if M < 1:
        p2 = Inlet_p_ratio * total_ambient_pressure
    else:
        p2 = Inlet_p_ratio_ss(M)*total_ambient_pressure
    T2 = total_ambient_temperature
    mdot_inlet = (Corrected_mdot * p2/ISA_pressure)/np.sqrt(T2/ISA_temp)
    return p2, T2, mdot_inlet

#LPC, stage 21
def LPC(p2, T2, mdot_inlet):
    p21 = p2*LPC_p_ratio
    T21 = T2*(1 + 1/Comp_is_efficiency*((LPC_p_ratio)**((kappa_air-1)/kappa_air)-1))
    bypass_m = mdot_inlet*(BPR/(1 + BPR))
    core_m = mdot_inlet - bypass_m
    return p21, T21, bypass_m, core_m

#HPC, stage 3, post flow separation
def HPC(p21, T21):
    p3 = p21*(OPR/LPC_p_ratio)
    T3 = T21*(1 + 1/Comp_is_efficiency*((OPR/LPC_p_ratio)**((kappa_air-1)/kappa_air)-1))
    return p3, T3

#CC, stage 41,
def CC(p3, T3, core_m):
    fuel_mass_flow = (core_m*CP_gas*(TIT- T3)/(Main_comb_efficiency*fuel_caloric_value))
    gas_mass_flow = fuel_mass_flow + core_m
    p41 = p3 * Comb_chamber_pr
    T41 = TIT
    return p41, T41, gas_mass_flow, fuel_mass_flow

#HPT, station 44
def HPT(p41, T41, gas_mass_flow, core_m, T3, T21):
    HPC_work = core_m*CP_air*(T3-T21)
    T44 = T41 - (HPC_work/(Mech_efficiency*CP_gas*gas_mass_flow))
    p44 = p41*(((T44/T41)+Turbine_is_efficiency -1)*1/Turbine_is_efficiency)**(kappa_gas/(kappa_gas-1))
    return p44, T44

#LPT, station 5
def LPT(p44, T44, gas_mass_flow, mdot_inlet, T21, T2):
    LPC_work = mdot_inlet*CP_air*(T21-T2)
    T5 = T44 - (LPC_work/(Mech_efficiency*CP_gas*gas_mass_flow))
    p5 = p44*(((T5/T44)+Turbine_is_efficiency -1)*1/Turbine_is_efficiency)**(kappa_gas/(kappa_gas-1))
    return p5, T5

#Mixing of the flows, stage 64
def mixer(p21, T21, bypass_m, p5, T5, gas_mass_flow):
    mass_flow_64 = bypass_m + gas_mass_flow
    p64 = (p21*bypass_m+p5*gas_mass_flow)/(mass_flow_64)
    #Temperature after mixing using conservation of enthalpy
    CP_64 = (bypass_m*CP_air+gas_mass_flow*CP_gas)/(mass_flow_64)
    T64 = (bypass_m*CP_air*T21+gas_mass_flow*CP_gas*T5)/(mass_flow_64*CP_64)
    return p64, T64, mass_flow_64, CP_64

#Dry mode (AB OFF)
#def DryMode_duct(p64):
  #  p7 = AB_p_ratio_dry*p64
   # return p7

#Duct function Test
def duct(p64, T64, mass_flow_64, mode):
    if mode == 'dry':
       p7 = AB_p_ratio_dry * p64
       T7 = T64
       gas_mass_flow_AB = mass_flow_64
       fuel_mass_flow_AB = 0
    elif mode == 'wet':
       fuel_mass_flow_AB = (mass_flow_64 * CP_gas * (afterburner_temp - T64) / (AB_comb_efficiency * fuel_caloric_value))
       gas_mass_flow_AB = fuel_mass_flow_AB + mass_flow_64
       p7 = p64 * AB_p_ratio_wet
       T7 = afterburner_temp
    return gas_mass_flow_AB, p7,T7, fuel_mass_flow_AB

#Nozzle is convergent only!!

def nozzle(p7, T7, gas_mass_flow_AB, mode):
    if mode == 'dry':
        Nozzle_eff = Nozzle_efficiency_dry
    elif mode == 'wet':
        Nozzle_eff = Nozzle_efficiency_wet
    crit_p_ratio = 1 / (1 - (kappa_gas - 1) / (Nozzle_eff * (kappa_gas + 1))) ** (kappa_gas / (kappa_gas - 1))
    if p7 / ambient_pressure > crit_p_ratio:
        # Flow is choked
        p8 = p7/crit_p_ratio
        T8 = T7/((kappa_gas+1)/2)
        mass_flow_nozzle = gas_mass_flow_AB
    else:
        # Flow is unchoked
        p8 = ambient_pressure
        T8 = T7*(1-Nozzle_eff*(1-((ambient_pressure/p7)**((kappa_gas-1)/kappa_gas))))
        mass_flow_nozzle = gas_mass_flow_AB
    return Nozzle_eff, crit_p_ratio, mass_flow_nozzle, p8, T8

def thrust (p8, T8, mass_flow_nozzle):
    rho8 = p8/(R_gas*T8)
    v8 = np.sqrt(kappa_gas * R_gas * T8)
    A8 = mass_flow_nozzle/(rho8*v8)
    v_inf = M*np.sqrt(kappa_air*R_air*ambient_temp)
    Fm = mass_flow_nozzle*(v8-v_inf)
    Fp = A8*(p8-ambient_pressure)
    Ft = Fm + Fp
    vj = (Ft/mass_flow_nozzle) + v_inf
    return rho8, v8, A8, v_inf, Fm, Fp, Ft, vj

def run_case(M, mode):
    p2, T2, mdot_inlet = inlet(M, ambient_temp, ambient_pressure)
    p21, T21, bypass_m, core_m = LPC(p2, T2, mdot_inlet)
    p3, T3 = HPC(p21, T21)
    p41, T41, gas_mass_flow, fuel_mass_flow = CC(p3, T3, core_m)
    p44, T44 = HPT(p41, T41, gas_mass_flow, core_m, T3, T21)
    p5, T5 = LPT(p44, T44, gas_mass_flow, mdot_inlet, T21, T2)
    p64, T64, mass_flow_64, CP_64 = mixer(p21, T21, bypass_m, p5, T5, gas_mass_flow)
    gas_mass_flow_AB, p7, T7, fuel_mass_flow_AB = duct(p64, T64, mass_flow_64, mode)
    Nozzle_eff, crit_p_ratio, mass_flow_nozzle, p8, T8 = nozzle(p7, T7, gas_mass_flow_AB, mode)
    T = [ambient_temp, T2, T21, T3, T41, T44, T5, T64, T7, T8]
    p = [ambient_pressure, p2, p21, p3, p41, p44, p5, p64, p7, p8]
    return T, p

N = 100   # points per process

def process(T_start, T_end, p_start, p_end, s_start, cp, R):
    # points between two stations: T and p change gradually along the process
    f = np.linspace(0, 1, N)
    T = T_start*(T_end/T_start)**f
    p = p_start*(p_end/p_start)**f
    S = s_start + cp*np.log(T/T_start) - R*np.log(p/p_start)
    return S, T

def ideal_cycle(M, mode):
    # ideal Brayton: no losses, isentropic compression/expansion, only air properties
    k = (kappa_air-1)/kappa_air
    T0, p0 = ambient_temp, ambient_pressure
    T2 = T0*(1 + (kappa_air-1)/2*M**2)
    p2 = p0*(T2/T0)**(1/k)
    T21, p21 = T2*LPC_p_ratio**k, p2*LPC_p_ratio
    T3, p3 = T2*OPR**k, p2*OPR
    T4, p4 = TIT, p3
    # turbines drive HPC (core flow) and fan (core + bypass flow)
    T5 = T4 - ((T3-T21) + (1+BPR)*(T21-T2))
    p5 = p4*(T5/T4)**(1/k)
    if mode == 'wet':
        T7, p7 = afterburner_temp, p5
    else:
        T7, p7 = T5, p5
    T8, p8 = T7*(p0/p7)**k, p0
    T = [T0, T2, T21, T3, T4, T5, T7, T8, T0]
    p = [p0, p2, p21, p3, p4, p5, p7, p8, p0]
    names = ['0', '2', '21', '3', '4', '5', '7', '8', '0']
    if mode == 'dry':   # no afterburner: station 7 is the same point as 5
        del T[6], p[6], names[6]
    return T, p, names

M = Mach_number(speed)
p2, T2, mdot_inlet = inlet(M, ambient_temp, ambient_pressure)
p21, T21, bypass_m, core_m = LPC(p2, T2, mdot_inlet)
p3, T3 = HPC(p21, T21)
p41, T41, gas_mass_flow, fuel_mass_flow = CC(p3, T3, core_m)
p44, T44 = HPT(p41, T41, gas_mass_flow, core_m, T3, T21)
p5, T5 = LPT(p44, T44, gas_mass_flow, mdot_inlet, T21, T2)
p64, T64, mass_flow_64, CP_64 = mixer(p21, T21, bypass_m, p5, T5, gas_mass_flow)
gas_mass_flow_AB, p7,T7, fuel_mass_flow_AB = duct(p64, T64, mass_flow_64, mode)
Nozzle_eff, crit_p_ratio, mass_flow_nozzle, p8, T8 = nozzle(p7, T7, gas_mass_flow_AB, mode)
rho8, v8, A8, v_inf, Fm, Fp, Ft, v_j = thrust(p8, T8, mass_flow_nozzle)


table = [['inlet (2)','bypass (13)', 'LPC (21)', 'HPC (3)', 'CC (41)', 'HPT (44)', 'LPT (5)', 'mixer (64)', 'duct (7)', 'Nozzle (8, static)'], ['p [bar]'] + [p/1e5 for p in [p2, p21, p21, p3, p41, p44, p5, p64, p7, p8]], ['T [K]', T2,T21, T21, T3, T41, T44, T5, T64, T7, T8], ['Mass flow [kg/s]',mdot_inlet ,bypass_m, core_m, core_m, gas_mass_flow, gas_mass_flow , gas_mass_flow, mass_flow_64, gas_mass_flow_AB, mass_flow_nozzle]]
print('For a F100 engine operating at', speed,'speed in',mode,'mode the properties of p, T and mdot are given in the table below')
print(tb.tabulate(table, headers='firstrow', tablefmt='fancy_grid', floatfmt='.2f'))
#print('For a F100 engine operating at', speed,'speed in',mode,'mode the thrust produced is',Ft,'N')
print('For a F100 engine operating at', speed,'speed in',mode,'mode the thrust for a choked nozzle is given in the table below')
thrust_table = [['', 'Thrust [kN]'], ['Momentum thrust', Fm/1000], ['Pressure thrust', Fp/1000], ['Total F', Ft/1000]]
print(tb.tabulate(thrust_table, headers='firstrow', tablefmt='fancy_grid', floatfmt='.2f'))

processes = ['0 → 2, inlet', '2 → 21, fan', '21 → 3, HPC', '3 → 41, combustion',
             '41 → 44, HPT', '44 → 5, LPT', '5 → 64, mixing', '64 → 7, afterburner/duct', '7 → 8, nozzle']
cases = [(Cruise_speed, 'dry', 'Dry mode, M = 0.9'), (Cruise_speed, 'wet', 'Wet mode, M = 0.9'), (Max_speed, 'wet', 'Wet mode, M = 2.0')]

plt.figure(figsize=(18, 6))
for k in range(len(cases)):
    M_case, mode_case, name = cases[k]
    T, p = run_case(M_case, mode_case)
    plt.subplot(1, 3, k+1)
    s_start = 0
    for i in range(len(processes)):
        if i < 3:     # inlet, fan, HPC: air
            cp, R = CP_air, R_air
        else:         # from combustion chamber on: gas
            cp, R = CP_gas, R_gas
        S, Tline = process(T[i], T[i+1], p[i], p[i+1], s_start, cp, R)
        plt.plot(S, Tline, label=processes[i])
        s_start = S[-1]
        # ideal Brayton cycle
    T_id, p_id, names = ideal_cycle(M_case, mode_case)
    s_id = 0
    for i in range(len(T_id) - 1):
        S, Tline = process(T_id[i], T_id[i + 1], p_id[i], p_id[i + 1], s_id, CP_air, R_air)
        if i == 0:
            plt.plot(S, Tline, color='black', label='ideal Brayton cycle')
        else:
            plt.plot(S, Tline, color='black')
        plt.plot(S[0], Tline[0], 'o', color='black')
        plt.annotate(names[i], (S[0], Tline[0]), textcoords='offset points', xytext=(-15, 5), fontsize=9)
        s_id = S[-1]
    plt.title('F100 T-s Graph, ' + name)
    plt.xlabel('s (J/kgK)')
    plt.ylabel('Temperature (K)')
    plt.grid(True)
    plt.legend(loc='upper center', bbox_to_anchor=(0.5, -0.12), ncol=3, fontsize=8)

plt.tight_layout()
plt.show()

def efficiencies(T3, T41, T64, T7, p7, core_m, mass_flow_64, mass_flow_nozzle,
                 fuel_mass_flow, fuel_mass_flow_AB, Ft, v_inf):

    T_g = T7
    T8s = T7*(ambient_pressure/p7)**((kappa_gas-1)/kappa_gas)    # T8'

    mdot_f = fuel_mass_flow + fuel_mass_flow_AB
    mdot_cp_dT = core_m*CP_gas*(T41 - T3) + mass_flow_64*CP_gas*(T7 - T64)   # AB term is 0 in dry mode
    P_gg = mass_flow_nozzle*CP_gas*(T_g - T8s)
    dKE = 0.5*mass_flow_nozzle*(v_j**2 - v_inf**2)
    P_thrust = mass_flow_nozzle*(v_j - v_inf)*v_inf

    eta_comb = mdot_cp_dT/(mdot_f*fuel_caloric_value)
    eta_thdy = P_gg/mdot_cp_dT
    eta_jet = dKE/P_gg
    eta_prop = P_thrust/dKE
    eta_thermal = dKE/(mdot_f*fuel_caloric_value)
    eta_total = P_thrust/(mdot_f*fuel_caloric_value)

    assert np.isclose(eta_comb*eta_thdy*eta_jet*eta_prop, eta_total)
    return v_j, eta_comb, eta_thdy, eta_jet, eta_prop, eta_thermal, eta_total

v_j, eta_comb, eta_thdy, eta_jet, eta_prop, eta_thermal, eta_total = efficiencies(
    T3, T41, T64, T7, p7, core_m, mass_flow_64, mass_flow_nozzle,
    fuel_mass_flow, fuel_mass_flow_AB, Ft, v_inf)

eff_table = [['Efficiency', 'Value [-]'],
             ['Combustion', eta_comb],
             ['Thermodynamic', eta_thdy],
             ['Jet generator', eta_jet],
             ['Propulsive', eta_prop],
             ['Thermal', eta_thermal],
             ['Total', eta_total],
             ['Effective jet velocity [m/s]', v_j]]
print('For a F100 engine operating at', speed, 'speed in', mode, 'mode the efficiencies are given in the table below')
print(tb.tabulate(eff_table, headers='firstrow', tablefmt='fancy_grid', floatfmt='.2f'))

#Sankey diagram of the power flow for the selected case
def sankey(ax, eta_comb, eta_thdy, eta_jet, eta_prop, title):
    P = [100.0]
    for e in (eta_comb, eta_thdy, eta_jet, eta_prop):
        P.append(P[-1]*e)                        # chemical, heat, gas, jet, thrust power [%]
    L = [P[i] - P[i+1] for i in range(4)]        # losses [%]
    stages = ['CHEMICAL POWER', 'HEAT', 'GAS POWER', 'PROPULSIVE JET POWER', 'THRUST POWER']
    loss_names = ['incomplete\ncombustion', 'heat', 'heat', 'kin. energy']
    eff_names = ['Combustion\nEfficiency', 'Thermodynamic\nEfficiency',
                 'Jet Generation\nEfficiency', 'Propulsive\nEfficiency']

    Hb = 22.0                                    # box height
    xb0, xb1 = -140.0, 104.0                     # box left and right edge
    r = 8.0                                      # inner bend radius of the loss branches
    x_e = 128.0                                  # loss bands end here, arrowheads start
    pink, dark, blue = '#f4d5d8', '#a8323e', '#4a7ebb'

    # vertical layout: the gap below each box grows with the loss that leaves in it
    y_top, y_bot = [0.0], [-Hb]
    for i in range(4):
        y_top.append(y_bot[i] - max(L[i] + 24.0, 26.0))
        y_bot.append(y_top[i+1] - Hb)

    def draw(path):
        xs, ys = zip(*path)
        ax.plot(xs, ys, color=dark, lw=1.2, zorder=2)                       # outline
        ax.fill(xs, ys, facecolor=pink, edgecolor=dark, linewidth=0,
                hatch='.....', zorder=1)                                    # hatched flow

    # flow entering from above the first box
    y0 = y_top[0] + 12.0
    draw([(0, y_bot[0]), (0, y0), (P[0], y0), (P[0], y_bot[0])])

    # one polygon per stage: main column plus the branch that leaves to the right
    loss_mid = []
    for i in range(4):
        ys = y_bot[i] - 4.0                      # bend starts here
        cx = P[i] + r                            # bend center
        y_hi, y_lo = ys - r, ys - r - L[i]       # top and bottom edge of the horizontal band
        hw = min(4.0 + 0.06*L[i], 7.0)           # arrowhead overhang
        hl = 14.0 + 0.1*L[i]                     # arrowhead length
        th = np.linspace(np.pi, 1.5*np.pi, 30)
        inner = [(cx + r*np.cos(t), ys + r*np.sin(t)) for t in th]
        outer = [(cx + (r + L[i])*np.cos(t), ys + (r + L[i])*np.sin(t)) for t in th[::-1]]
        y_mid = (y_hi + y_lo)/2
        path = ([(P[i], y_bot[i])] + inner +
                [(x_e, y_hi), (x_e, y_hi + hw), (x_e + hl, y_mid), (x_e, y_lo - hw), (x_e, y_lo)] +
                outer + [(P[i+1], y_bot[i+1])])
        xs, ys_ = zip(*path)
        ax.plot(xs, ys_, color=dark, lw=1.2, zorder=2)
        ax.plot([0, 0], [y_bot[i], y_bot[i+1]], color=dark, lw=1.2, zorder=2)   # left edge
        ax.fill(list(xs) + [0, 0], list(ys_) + [y_bot[i+1], y_bot[i]],
                facecolor=pink, edgecolor=dark, linewidth=0, hatch='.....', zorder=1)
        ax.text(x_e + hl + 6, y_mid, f'{loss_names[i]}\n{L[i]:.1f} %',
                ha='left', va='center', fontsize=20, linespacing=1.4, zorder=4)
        loss_mid.append(y_mid)

    # thrust power arrow leaving downward
    yb, sh, hw2, hl2 = y_bot[4], 12.0, 10.0, 18.0
    draw([(P[4], yb), (P[4], yb - sh), (P[4] + hw2, yb - sh), (P[4]/2, yb - sh - hl2),
          (-hw2, yb - sh), (0, yb - sh), (0, yb)])

    # stage boxes with name (left) and power (right)
    for k in range(5):
        ax.add_patch(plt.Rectangle((xb0, y_bot[k]), xb1 - xb0, Hb, facecolor='white',
                                   edgecolor='black', lw=1.3, zorder=3))
        ax.text(xb0 + 6, y_bot[k] + Hb/2, stages[k], ha='left', va='center', fontsize=20, zorder=4)
        ax.text(P[k] - 3, y_bot[k] + Hb/2, f'{P[k]:.1f} %', ha='right', va='center',
                fontsize=20, zorder=4)

    # left brackets with efficiency names
    xl = xb0 - 6
    for i in range(4):
        ya, yb2 = y_bot[i] + Hb/2, y_bot[i+1] + Hb/2
        ym = (ya + yb2)/2
        ax.plot([xl + 3, xl, xl, xl + 3], [ya, ya, yb2, yb2], color=blue, lw=2)
        ax.plot([xl, xl - 4], [ym, ym], color=blue, lw=2)
        ax.text(xl - 7, ym, eff_names[i], ha='right', va='center', style='italic', fontsize=20,
                bbox=dict(boxstyle='square,pad=0.5', facecolor='white', edgecolor='gray'))

    # right brackets: thermal and total efficiency
    def rbracket(x, y1, y2, text):
        ym = (y1 + y2)/2
        ax.plot([x - 3, x, x, x - 3], [y1, y1, y2, y2], color=blue, lw=2)
        ax.plot([x, x + 4], [ym, ym], color=blue, lw=2)
        ax.text(x + 9, ym, text, rotation=270, ha='center', va='center', fontsize=20)
    rbracket(215, loss_mid[0] + 16, loss_mid[2] - 16, 'Thermal Efficiency')
    rbracket(240, loss_mid[0] + 16, loss_mid[3] - 16, 'Total Efficiency')

    ax.set_xlim(-225, 256)
    ax.set_ylim(y_bot[4] - sh - hl2 - 6, y0 + 8)
    ax.set_aspect('equal')
    ax.axis('off')
    #ax.set_title(title, fontsize=13)

fig_s, ax_s = plt.subplots(figsize=(13, 9))
sankey(ax_s, eta_comb, eta_thdy, eta_jet, eta_prop,
       'F100 efficiency Sankey Diagram at, ' + speed + ', ' + mode + ' mode')
plt.tight_layout()
fig_s.savefig('sankey_' + speed + '_' + mode + '.png', dpi=200)   # uncomment to save
plt.show()