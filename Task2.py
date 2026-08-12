# Brownian Motion
'''Consider N small ps of mass m and radius r moving randomly,
some of which collide with a large particle of mass M and radius R. 
Use a random walk to model the smaller ps, and conservation 
of momentum to model collisions with the larger particle. 
Animate the subsequent motion of the system.'''
# EXTENSION Dr French mentioned adding microscope focus blur (ie make ps not on a plane translucent/smaller?) as a cool idea.

import sys
import numpy as np
import matplotlib.pyplot as plt
import random
from numba import njit

m = 1 # mass of small ps
n = int(sys.argv[1]) if len(sys.argv) > 1 else 200 # Number of small ps
dt = 0.05 #time interval
R = 1 #Radius of hitbox
bigsize = 2500 * R ** 2.2  #pyplot scales really strangely - a factor of ^2.2 seems to work best
C = float(sys.argv[2]) if len(sys.argv) > 2 else 1 #coeff of restitution
M = int(sys.argv[3]) if len(sys.argv) > 3 else 20 #mass of big particle
size = 10 #size of area

ps = np.array([[random.uniform(0,10),random.uniform(0,10), random.uniform(-1,1), random.uniform(-1,1)] for i in range (0,n)])
b = np.array([size/2,size/2,0,0])
pathx = []
pathy = []

fig = plt.figure(num='Task 2 — Brownian Motion Simulation in 2D', figsize = [5,5])
ax = fig.add_subplot(adjustable="box")
plt.get_current_fig_manager().window.resizable(False, False) #blocking window resizing becuase scaling of large particle breaks down
fig.suptitle(f'Brownian Motion n={n}, M/m = {M/m}, R = {R}, e = {C}')
ax.set_xlim(0, size)
ax.set_ylim(0, size)
ax.set_aspect('equal')
smalls_scatter = ax.scatter(ps[:, 0], ps[:, 1], s=1)
big_scatter = ax.scatter([b[0]], [b[1]], s=bigsize, facecolors='none', edgecolors='red')
trace, = ax.plot([], [], color='red')

@njit
def collide(ps, b, R, C, M, m):
    R2 = R*R
    for i in range(len(ps)):
        dx, dy, rvx, rvy = ps[i] - b
        dist2 = (dx*dx + dy*dy)
        if dist2 < R2 and rvx*dx + rvy*dy < 0:
            dist = dist2**0.5
            nx = dx/dist
            ny = dy/dist
            rel = rvx*nx + rvy*ny
            common = ((1+C)/(M+m))*rel
            b[2] += common*m*nx
            b[3] += common*m*ny
            ps[i,2] -= common*M*nx
            ps[i,3] -= common*M*ny

while True:
    hit_x = ((ps[:, 0] > size) & (ps[:, 2] > 0)) | ((ps[:, 0] < 0) & (ps[:, 2] < 0)) #don't like having to use maths operators rahter than and/or but it works on arrays
    ps[hit_x, 2] *= -C
    hit_y = ((ps[:, 1] > size) & (ps[:, 3] > 0)) | ((ps[:, 1] < 0) & (ps[:, 3] < 0))
    ps[hit_y, 3] *= -C
    if (b[0] > (size-R) and b[2] > 0) or (b[0] < R and b[2] < 0):
        b[2] *= -C
    if (b[1] > (size-R) and b[3] > 0) or (b[1] < R and b[3] < 0):
        b[3] *= -C
    collide(ps, b, R, C, M, m)
    ps[:, 0] += ps[:, 2] * dt
    ps[:, 1] += ps[:, 3] * dt
    b[0] += b[2] * dt
    b[1] += b[3] * dt
    pathx.append(b[0])
    pathy.append(b[1])
    smalls_scatter.set_offsets(ps[:, :2])
    big_scatter.set_offsets([[b[0], b[1]]])
    trace.set_data(pathx, pathy)
    plt.pause(0.01)
