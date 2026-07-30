# Brownian Motion
'''Consider N small particles of mass m and radius r moving randomly,
some of which collide with a large particle of mass M and radius R. 
Use a random walk to model the smaller particles, and conservation 
of momentum to model collisions with the larger particle. 
Animate the subsequent motion of the system.'''
# EXTENSION Dr French mentioned adding microscope focus blur (ie make particles not on a plane translucent/smaller?) as a cool idea.

import sys
import numpy as np
import matplotlib.pyplot as plt
import random

r = 0.01
m = 1
n = int(sys.argv[1]) if len(sys.argv) > 1 else 200
dt = 0.1
Dt = 0.3
R = 1 #FIXME Calibrate to drawing r = 0.25, s=100
C = float(sys.argv[2]) if len(sys.argv) > 2 else 1
M = int(sys.argv[3]) if len(sys.argv) > 3 else 100
size = 10

fig = plt.figure(num='Task 2 — Brownian Motion Simulation in 2D')
ax = fig.add_subplot(adjustable="box")
plt.get_current_fig_manager().window.resizable(False, False) #blocking window resizing becuase scaling of large particle breaks down
fig.suptitle(f'Brownian Motion n={n}')

particles = np.array([[random.uniform(0,10),random.uniform(0,10), random.uniform(-1,1), random.uniform(-1,1)] for i in range (0,n)])
b = [size/2,size/2,0,0]
pathx = []
pathy = []

t=0
while True: #t < 10:
    ax.clear()
    for p in particles:
        # if np.round(t + random.uniform(-0.5,0.5),1) % Dt == 0: #NOTE repeatedly randomising velocities just adds visual noise
        #     p[2] = random.uniform(-1,1)
        #     p[3] = random.uniform(-1,1)
        if (p[0] > size and p[2] > 0) or (p[0] < 0 and p[2] < 0):
            p[2] *= -C
        if (p[1] > size and p[3] > 0) or (p[1] < 0 and p[3] < 0):
            p[3] *= -C
        sepvec= np.array([p[0]-b[0],p[1]-b[1]])
        relv = np.array([p[2]-b[2],p[3]-b[3]])
        if np.linalg.norm(sepvec) < R and np.dot(relv, sepvec) < 0:
            up = np.array([p[2],p[3]])
            ub = np.array([b[2],b[3]])
            loc = sepvec / np.linalg.norm(sepvec)
            rel = np.dot(relv,loc)
            V = (M*ub + m*up)/(M+m)
            b[2],b[3] = ub + ((1 + C) * m / (M + m)) * rel * loc
            p[2],p[3] = up - ((1 + C) * M / (M + m)) * rel * loc
        p[0] += p[2] * dt
        p[1] += p[3] * dt
    if (b[0] > (size-R) and b[2] > 0) or (b[0] < R and b[2] < 0):
        b[2] *= -C
    if (b[1] > (size-R) and b[3] > 0) or (b[1] < R and b[3] < 0):
        b[3] *= -C
    b[0] += b[2] * dt
    b[1] += b[3] * dt
    pathx.append(b[0])
    pathy.append(b[1])
    # points = ax.get_window_extent().width * fig.dpi / 72 #attempt at making large particle scale - for some reason doesn't seem to scale linearly
    # print(points) #1572.083333 
    ax.scatter(particles[...,0], particles[...,1], s=1)
    ax.scatter(b[0],b[1],s = 2000, facecolors = 'none', edgecolors = 'red' )
    ax.plot(pathx, pathy, color = 'red')
    ax.set_xlim(0,size)
    ax.set_ylim(0,size)
    ax.set_aspect('equal')
    t +=dt
    plt.pause(0.005)
