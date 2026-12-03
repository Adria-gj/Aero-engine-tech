import numpy as np

# Parameters F-16C

MTOW = 19.2e3
EW = 8.6e3
PL = 7.7e3
M_cruise = 0.9
M_Max = 2.0
R_combat = 550e3
Ferry_Range = 4200e3
Ceiling = 15.2e3
h_cruise = 11e3

#Engine General Characteristics 

L_Eng = 4.851
D_Eng = 1.181
W_Eng_dry = 1696 

Bypass = 0.36
m_dot_corr = 110
LPC_PR = 3
OPR = 32
TIT = 1700
T_Afterburner = 2200

Inlet_p_ratio = 0.98
SS_inlet_p_ratio = 1.0 - 0.075 * (M_Max - 1) ** 1.35
Compressor_i_eff = 0.85
Turbine_i_eff = 0.87
Mech_eff = 0.99
Main_comb_eff = 0.99
AB_comb_eff = 0.97
Comb_cham_p_ratio = 0.95
AB_p_ratio_dry = 0.97
AB_p_ratio_wet = 0.94
Nozzle_eff_dry = 0.98
Nozzle_eff_wet = 0.96

#Gas Properties

CP_air = 1000
kappa_air = 1.4
CP_gas = 1150
kappa_gas = 1.33
Fuel_CV = 43e6

#Atmospheric properties

T_ref = 288.15
p_ref = 101325
T_amb = 216.0
p_amb = 22631

def total_p_calc(M, Ambient_p):
    p_amb_tot = Ambient_p * (1 + (kappa_air-1)/2 * M**2) ** (kappa_air/kappa_air-1)
    return p_amb_tot

def total_t_calc(M, Ambient_t):
    t_amb_tot = Ambient_t * (1 + (kappa_air-1)/2 * M**2)
    return t_amb_tot

def inlet_p_calc(M, Ambient_p):
    if M < 1:
        inlet_p_tot = Inlet_p_ratio * total_p_calc(M, Ambient_p)
    else:
        inlet_p_tot = SS_inlet_p_ratio * total_p_calc(M, Ambient_p)
    return inlet_p_tot

def inlet_t_calc(M, Ambient_t):
    inlet_t_tot = total_t_calc(M, Ambient_t)
    return inlet_t_tot

def calc_inlet_m_dot(M, Ambient_p, Ambient_t):
    m_dot = m_dot_corr * (inlet_p_calc(M, Ambient_p)/p_ref)/(np.sqrt(inlet_t_calc(M, Ambient_t)/T_ref))
    return m_dot

# Post LPC, i.e. station 21

def LPC_p_calc (M, Ambient_p):
    p_21 = inlet_p_calc(M, Ambient_p) * LPC_PR
    return p_21

def LPC_T_calc (M, Ambient_t):
    T_21 = inlet_t_calc(M, Ambient_t) * (1 + 1/Compressor_i_eff * (LPC_PR ** ((kappa_air-1)/kappa_air) - 1))
    return T_21

# Bypass Stage, stations 25 and 13

def BP_F_calc(M, Ambient_p, Ambient_t):
    BP_F = calc_inlet_m_dot(M, Ambient_p, Ambient_t) * Bypass/(1+Bypass)
    return BP_F

def Core_F_calc(M, Ambient_p, Ambient_t):
    Core_F = calc_inlet_m_dot(M, Ambient_p, Ambient_t) - BP_F_calc(M, Ambient_p, Ambient_t) 
    return Core_F

# Post HPC, station 3

def HPC_p_calc (M, Ambient_p):
    p_21 = LPC_p_calc(M, Ambient_p) * OPR/LPC_PR
    return p_21

def HPC_T_calc (M, Ambient_t):
    T_21 = LPC_T_calc(M, Ambient_t) * (1 + 1/Compressor_i_eff * ((OPR/LPC_PR) ** ((kappa_air-1)/kappa_air) - 1))
    return T_21

# Post Combustion Chamber, station 41, T_41 = TIT = 1700K

def Fuel_m_dot_calc(M, Ambient_p, Ambient_t):
    Fuel_m_dot = Core_F_calc(M, Ambient_p, Ambient_t) * CP_gas * (TIT - HPC_T_calc(M, Ambient_t))/(Main_comb_eff * Fuel_CV)
    return Fuel_m_dot

def Core_m_dot_calc(M, Ambient_p, Ambient_t):
    Core_m_dot = Fuel_m_dot_calc(M, Ambient_p, Ambient_t) + Core_F_calc(M, Ambient_p, Ambient_t)
    return Core_m_dot

def CC_p_calc(M, Ambient_p):
    CC_p = Comb_cham_p_ratio * HPC_p_calc(M, Ambient_p)
    return CC_p

print(Core_F_calc(M_cruise, p_amb, T_amb))
print(Core_m_dot_calc(M_cruise, p_amb, T_amb))
print(calc_inlet_m_dot(M_cruise, p_amb, T_amb))