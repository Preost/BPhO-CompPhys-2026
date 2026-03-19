import math
import random
import numpy as np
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

    stopstop = 0
    while stopstop==0:
        X = 0.5*a
        Y = 0.5*a
        theta = math.pi * random.uniform(0, 6.283185307179586)
        Vx = V * math.cos(theta)
        Vy = V * math.sin(theta)
        x = np.zeros(N)
        y = np.zeros(N)
        for n in range (1, N):
            d = 0
            while d < (r+R):
                x[n] = r + random.uniform(0,1) * (a-2*r)
                y[n] = r + random.uniform(0,1) * (a-2*r)
        for n in range(1, N):
            print('hi')
Brownian()