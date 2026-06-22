# Brownian Motion aka THE DREADED ANIMATION (DUUUN DUUUN DUUUUUUUUUN)
'''Consider N small particles of mass m and radius r moving randomly,
some of which collide with a large particle of mass M and radius R. 
Use a random walk to model the smaller particles, and conservation 
of momentum to model collisions with the larger particle. 
Animate the subsequent motion of the system.'''
# Dr French mentioned adding microscope focus blur (ie make particles not on a plane translucent/smaller?) as a cool idea.

# make an animation in python https://pythonnumericalmethods.studentorg.berkeley.edu/notebooks/chapter12.04-Animations-and-Movies.html
# https://matplotlib.org/3.1.0/api/_as_gen/matplotlib.animation.FuncAnimation.html
# https://scipython.com/blog/a-simple-two-dimensional-brownian-motion-animation/

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.animation as manimation
import random
import math

<<<<<<< HEAD
r = 0.01
m = 1
n = 1000
dt = 0.1
Dt = 0.3
R = 0.25 #TODO Calibrate to drawing
C = 1
M = 50

fig = plt.figure()
ax = fig.add_subplot()

particles = np.array([[random.uniform(0,10),random.uniform(0,10), random.uniform(-1,1), random.uniform(-1,1)] for i in range (0,n)])
# for p in particles:
    # if  (4 < p[0] and p[0] < 6) or (4 < p[1] and p[1] < 6): 
        # p[0],p[1] = 1,1
b = [5,5,0,0]
pathx = []
pathy = []

t=0
while True: #t < 10:
    ax.clear()
    # b[0] += b[2] *dt
    # b[1] += b[3] *dt
    for p in particles:
        if np.round(t + random.uniform(-0.5,0.5),1) % Dt == 0:
            p[2] = random.uniform(-1,1)
            p[3] = random.uniform(-1,1)
        sep = ((p[0]-b[0])**2 + (p[1]-b[1])**2)**0.5 
        if p[0] > 10 or p[0] < 0:
            p[2] *= -C
        if p[1] > 10 or p[1] < 0:
            p[3] *= -C
        if sep < R:
            Vx = (M*b[2] + m*p[2])/(M+m)
            Vy = (M*b[3] + m*p[3])/(M+m)
            p[2] = C*(Vx-p[2]) + Vx 
            p[3] = C*(Vy-p[3]) + Vy 
            b[2] = C*(Vx-b[2]) + Vx  
            b[3] = C*(Vy-b[3]) + Vy    
        p[0] += p[2] * dt
        p[1] += p[3] * dt
    b[0] += b[2] * dt
    b[1] += b[3] * dt
    pathx.append(b[0])
    pathy.append(b[1])
    ax.scatter(particles[...,0], particles[...,1], s=1)
    ax.scatter(b[0],b[1],s = 100, facecolors = 'none', edgecolors = 'red' )
    ax.plot(pathx, pathy, color = 'red')
    ax.set_xlim(0,10)
    ax.set_ylim(0,10)
    t +=dt
    plt.pause(0.01)

# ax.scatter(particles[...,0], particles[...,1])
# plt.show()

"""
print(smalls)
def collision_check(a,b):
    if round(a[0][0],2) == round(b[0][0],2):
        return round(a[0][1],2) == round(b[0][1],2)
    return False

def smallcoll(a,b): 
    parr = a[0] - b[0]
    vb = 0.5


def tick():
    return 0
    """
=======
>>>>>>> refs/remotes/origin/main
