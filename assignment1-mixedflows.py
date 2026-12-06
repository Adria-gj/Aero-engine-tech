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
R = 287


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

#Inlet stage 1
def total_ambient_p(M, ambient_p):
    total_ambient_pressure = ambient_p * (1 + (kappa_air-1)/2 * M**2)**(kappa_air/(kappa_air-1))
    return total_ambient_pressure

def total_ambient_t(M, ambient_t):
    total_ambient_temperature = ambient_t * (1 + (kappa_air-1)/2 * M**2)
    return total_ambient_temperature


def inlet_pressure_calc(M, ambient_p):
    if M < 1:
        inlet_pressure = Inlet_p_ratio * total_ambient_p(M, ambient_p)
    else:
        inlet_pressure = Inlet_p_ratio_ss(M)*total_ambient_p(M, ambient_p)
    return inlet_pressure

def inlet_temp_calc(M, ambient_t):
    inlet_temperature = total_ambient_t(M, ambient_t)
    return inlet_temperature

def inlet_mass_flow(M, ambient_t, ambient_p):
    mdot_inlet = (Corrected_mdot * inlet_pressure_calc(M, ambient_p)/ISA_pressure)/np.sqrt(inlet_temp_calc(M, ambient_t)/ISA_temp)
    return mdot_inlet

#LPC, stage 21
def LPC_pressure(M, ambient_p):
    p21 = inlet_pressure_calc(M, ambient_p)*LPC_p_ratio
    return p21

def LPC_temperature(M, ambient_t):
    t21 = inlet_temp_calc(M, ambient_t)*(1 + 1/Comp_is_efficiency*((LPC_p_ratio)**((kappa_air-1)/kappa_air)-1))
    return t21
print("LPC Temperature (@Cruise speed) =",LPC_temperature(Cruise_speed, ambient_temp),"K")

def bypass_mass_flow(M, ambient_t, ambient_p):
    bypass_m = inlet_mass_flow(M, ambient_t, ambient_p)*(BPR/(1 + BPR))
    return bypass_m

#HPC, stage 3, post flow separation
def HPC_pressure(M, ambient_p):
    p3 = LPC_pressure(M, ambient_p)*(OPR/LPC_p_ratio)
    return p3

def HPC_temperature(M, ambient_t):
    t3 = LPC_temperature(M, ambient_t)*(1 + 1/Comp_is_efficiency*((OPR/LPC_p_ratio)**((kappa_air-1)/kappa_air)-1))
    return t3

def Core_mass_flow(M, ambient_t, ambient_p):
    core_m = inlet_mass_flow(M, ambient_t, ambient_p) - bypass_mass_flow(M, ambient_t, ambient_p)
    return core_m

#CC, stage 41,
def CC_mass_flow(M, ambient_t, ambient_p):
    fuel_mass_flow = (Core_mass_flow(M, ambient_t, ambient_p)*CP_gas*(TIT- HPC_temperature(M, ambient_t))/(Main_comb_efficiency*fuel_caloric_value))
    gas_mass_flow = fuel_mass_flow + Core_mass_flow(M, ambient_t, ambient_p)
    return gas_mass_flow

def CC_pressure(M, ambient_p):
    p41 = HPC_pressure(M, ambient_p) * Comb_chamber_pr
    return p41

#print(CC_mass_flow(Cruise_speed, ambient_temp, ambient_pressure))
#print(Core_mass_flow(Cruise_speed, ambient_temp, ambient_pressure))
#print(inlet_mass_flow(Cruise_speed, ambient_temp, ambient_pressure))
#print(inlet_pressure_calc(Cruise_speed, ambient_pressure))
#print(inlet_temp_calc(Cruise_speed, ambient_temp))

#HPT, station 44
def  HPC_work_done(M, ambient_t, ambient_p):
    HPC_work = Core_mass_flow(M, ambient_t, ambient_p)*CP_air*(HPC_temperature(M, ambient_t)-LPC_temperature(M, ambient_t))
    return HPC_work

def HPT_temperature(M, ambient_t, ambient_p):
    t44 =TIT - (HPC_work_done(M, ambient_t, ambient_p)/(Mech_efficiency*CP_gas*CC_mass_flow(M, ambient_t, ambient_p)))
    return t44
#print(HPT_temperature(Cruise_speed, ambient_temp, ambient_pressure))

def HPT_pressure(M, ambient_t, ambient_p):
    p44 = CC_pressure(M, ambient_p)*(((HPT_temperature(M, ambient_t, ambient_p)/TIT)+Turbine_is_efficiency -1)*1/Turbine_is_efficiency)**(kappa_gas/(kappa_gas-1))
    return p44
#print(HPT_pressure(Cruise_speed, ambient_temp, ambient_pressure))

#LPT, station 5
def  LPC_work_done(M, ambient_t, ambient_p):
    LPC_work = inlet_mass_flow(M, ambient_t, ambient_p)*CP_air*(LPC_temperature(M, ambient_t)-inlet_temp_calc(M, ambient_t))
    return LPC_work
#print(LPC_work_done(Cruise_speed, ambient_temp, ambient_pressure))

def LPT_temperature(M, ambient_t, ambient_p):
    t5 = HPT_temperature(M, ambient_t, ambient_p) - (LPC_work_done(M, ambient_t, ambient_p)/(Mech_efficiency*CP_gas*CC_mass_flow(M, ambient_t, ambient_p)))
    return t5

def LPT_pressure(M, ambient_t, ambient_p):
    p5 = HPT_pressure(M, ambient_t, ambient_p)*(((LPT_temperature(M, ambient_t, ambient_p)/HPT_temperature(M, ambient_t, ambient_p))+Turbine_is_efficiency -1)*1/Turbine_is_efficiency)**(kappa_gas/(kappa_gas-1))
    return p5
#print(LPT_pressure(Cruise_speed, ambient_temp, ambient_pressure))

#Mixing of the flows, stage 64
def Mixed_pressure(M, ambient_t, ambient_p):
    p64 = (LPC_pressure(M, ambient_p)*bypass_mass_flow(M, ambient_t, ambient_p)+LPT_pressure(M, ambient_t, ambient_p)*CC_mass_flow(M, ambient_t, ambient_p))/(bypass_mass_flow(M, ambient_t, ambient_p)+CC_mass_flow(M, ambient_t, ambient_p))
    return p64
print("Mixed Pressure (@Cruise speed) =",Mixed_pressure(Cruise_speed, ambient_temp, ambient_pressure),"Pa")

def Mixed_mass_flow(M, ambient_t, ambient_p):
    mass_flow_64 = bypass_mass_flow(M, ambient_t, ambient_p) + CC_mass_flow(M, ambient_t, ambient_p)
    return mass_flow_64

#Temperature after mixing using conservation of enthalpy
def Mixed_temp(M, ambient_t, ambient_p):
    cp_mix = (bypass_mass_flow(M,ambient_t,ambient_p)*CP_air+CC_mass_flow(M,ambient_t,ambient_p)*CP_gas)/(Mixed_mass_flow(M, ambient_t, ambient_p))
    t64 = (bypass_mass_flow(M,ambient_t,ambient_p)*CP_air*LPC_temperature(M, ambient_t)+CC_mass_flow(M, ambient_t, ambient_p)*CP_gas*LPT_temperature(M, ambient_t, ambient_p))/(Mixed_mass_flow(M, ambient_t, ambient_p)*cp_mix)
    kappa_mix = cp_mix/(cp_mix - R)
    return (t64, cp_mix, kappa_mix)
print(Mixed_temp(Cruise_speed, ambient_temp, ambient_pressure))

#Dry mode (AB OFF)
def DryMode_duct_pressure(M, ambient_t, ambient_p):
    p7 = AB_p_ratio_dry*Mixed_pressure(M, ambient_t, ambient_p)
    return p7
#In dry mode, AB temperature and mass flow = that of mixing stage

def Critical_pressure_ratio_dry(M, ambient_t, ambient_p):
    crit_ratio_dry = (1- 1/Nozzle_efficiency_dry*((Mixed_temp(M, ambient_t, ambient_p)[2]-1)/(Mixed_temp(M, ambient_t, ambient_p)[2]+1)))**(-Mixed_temp(M, ambient_t, ambient_p)[2]/(Mixed_temp(M, ambient_t, ambient_p)[2]-1))
    if DryMode_duct_pressure(Cruise_speed, ambient_temp, ambient_pressure)/ambient_pressure > crit_ratio_dry:
        pass #print("choked")
    else:
        pass #print("not choked")
    #print(crit_ratio_dry, DryMode_duct_pressure(Cruise_speed, ambient_temp, ambient_pressure)/ambient_pressure)
    return crit_ratio_dry
#print(Critical_pressure_ratio_dry())
#Choked nozzle at both cruise and max speed in the dry case, so choked nozzle calculations now for both speeds
def dry_nozzle_conditions(M, ambient_t, ambient_p):
    dry_nozzle_temp = Mixed_temp(M, ambient_t, ambient_p)[0]*(2/(Mixed_temp(M, ambient_t, ambient_p)[2] +1))
    dry_nozzle_pressure = DryMode_duct_pressure(M, ambient_t, ambient_p)/Critical_pressure_ratio_dry(M, ambient_t, ambient_p)
    dry_nozzle_mass_flow = Mixed_mass_flow(M, ambient_t, ambient_p)
    return (dry_nozzle_temp, dry_nozzle_pressure, dry_nozzle_mass_flow)

def dry_thrust(M, ambient_t, ambient_p):
    v_8 = np.sqrt(Mixed_temp(M, ambient_t, ambient_p)[2]*R*dry_nozzle_conditions(M, ambient_t, ambient_p)[0])
    rho_8 = dry_nozzle_conditions(M, ambient_t, ambient_p)[1]/(R*dry_nozzle_conditions(M, ambient_t, ambient_p)[0])
    A_8 = Mixed_mass_flow(M, ambient_t, ambient_p)/(rho_8*v_8)
    v_ambient = M*np.sqrt(kappa_air*R*ambient_t)
    thrust_dry = Mixed_mass_flow(M, ambient_t, ambient_p) * (v_8 - v_ambient) + A_8*(dry_nozzle_conditions(M, ambient_t, ambient_p)[1] - ambient_p)
    return thrust_dry



#Wet mode (AB ON)
def wet_afterburner_mass_flow(M, ambient_t, ambient_p):
    AB_fuel_mass_flow = (Mixed_mass_flow(M, ambient_t, ambient_p)*Mixed_temp(M, ambient_t, ambient_p)[1]*(afterburner_temp- Mixed_temp(M, ambient_t, ambient_p)[0])/(AB_comb_efficiency*fuel_caloric_value))
    AB_mass_flow = AB_fuel_mass_flow + Mixed_mass_flow(M, ambient_t, ambient_p)
    return AB_mass_flow

def wet_afterburner_pressure(M, ambient_t, ambient_p):
    AB_p = Mixed_pressure(M, ambient_t, ambient_p)*AB_p_ratio_wet
    return AB_p

def Critical_pressure_ratio_wet():
    crit_pressure_wet = (1- 1/Nozzle_efficiency_wet*((kappa_gas-1)/(kappa_gas+1)))**(-kappa_gas/(kappa_gas-1))
    return crit_pressure_wet

def wet_nozzle_conditions(M, ambient_t, ambient_p):
    wet_nozzle_temp = afterburner_temp*(2/(kappa_gas +1))
    wet_nozzle_pressure = wet_afterburner_pressure(M, ambient_t, ambient_p)/Critical_pressure_ratio_wet()
    wet_nozzle_mass_flow = wet_afterburner_mass_flow(M, ambient_t, ambient_p)
    return (wet_nozzle_temp, wet_nozzle_pressure, wet_nozzle_mass_flow)

print(dry_thrust(Cruise_speed, ambient_temp, ambient_pressure))
print(wet_nozzle_conditions(Cruise_speed, ambient_temp, ambient_pressure))
print(Mixed_mass_flow(Cruise_speed, ambient_temp, ambient_pressure))
