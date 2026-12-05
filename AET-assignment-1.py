import numpy as np
#params
MTOW = 19.2 *1000#kg
EW = 8.6 *1000 #kg
payload = 7.7 *1000 #kg
Cruise_speed = 0.9 #mach
Max_speed = 2.0 #mach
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
def Mixer(p21, T21, bypass_m, p5, T5, gas_mass_flow):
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
mode = input('Do you want dry or wet mode?: ').lower()
print(mode)
def Duct(p64, T64, mass_flow_64, afterburner_temp, AB_comb_efficiency, fuel_caloric_value, AB_p_ratio_wet):
   if mode == 'dry':
       p7 = AB_p_ratio_dry * p64
       T7 = T64
   if mode == 'wet':
       fuel_mass_flow_AB = (mass_flow_64 * CP_gas * (afterburner_temp - T64) / (AB_comb_efficiency * fuel_caloric_value))
       gas_mass_flow_AB = fuel_mass_flow_AB + mass_flow_64
       p7 = p64 * AB_p_ratio_wet
       T7 = afterburner_temp
   else:
       print()


#Nozzle is convergent only!!



#Cruise, dry mode
M = Cruise_speed
p2, T2, mdot_inlet = inlet(M, ambient_temp, ambient_pressure)
p21, T21, bypass_m, core_m = LPC(p2, T2, mdot_inlet)
p3, T3 = HPC(p21, T21)
p41, T41, gas_mass_flow, fuel_mass_flow = CC(p3, T3, core_m)
p44, T44 = HPT(p41, T41, gas_mass_flow, core_m, T3, T21)
p5, T5 = LPT(p44, T44, gas_mass_flow, mdot_inlet, T21, T2)
p64, T64, mass_flow_64, CP_64 = Mixer(p21, T21, bypass_m, p5, T5, gas_mass_flow)
p7 = DryMode_duct(p64)

print("LPC Temperature (@Cruise speed) =",T21,"K")
print("Mixed Pressure (@Cruise speed) =",p64,"Pa")