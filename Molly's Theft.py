import math
def Brownian():
    N = 1000
    T = 373
    m = 28.96e-3/6.02e23
    M = 10*m
    r = 0.16
    R = 10*r
    a = 7*R
    C = 1
    kB = 1.38e-23
    v = math.sqrt(3*kB*T/m)
    V = math.sqrt(3*kB*T/M)
    Kn = 15
    tmax = 200
    v = v/1000
    V = V/1000
    dt = 0.01*Kn*r/v

