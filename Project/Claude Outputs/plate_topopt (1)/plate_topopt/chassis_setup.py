"""
chassis_setup.py  -  The chassis values used by every script. Report link: Section 3.1 and 3.2.
Change values here only, and use the same values in ANSYS.
"""
SETUP = dict(L=0.200, t=0.003, n=80, pad=0.030, center=(0.100, 0.035), support=0.010,
             E=60e9, nu=0.3,
             thrusts=((10, 10, 10, 10),       # case 1: full thrust on all motors [N]
                      (10, 5, 5, 5)),         # case 2: one motor full, others half [N]
             weights=(0.5, 0.5))
RHO_CF = 1600.0               # assumed carbon fiber density [kg/m^3], for mass only

# Solid-start symmetric frame. Share the maneuver weight among all four motors.
SYMMETRIC_SETUP = dict(SETUP, support=0.015,
                       thrusts=((10, 10, 10, 10), (10, 5, 5, 5), (5, 10, 5, 5),
                                (5, 5, 10, 5), (5, 5, 5, 10)),
                       weights=(0.5, 0.125, 0.125, 0.125, 0.125))
