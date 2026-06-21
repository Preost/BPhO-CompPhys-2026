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

r = 0.01
m = 1
n = 5
#R = 0.05
#M = 100

rd = random.random
            #pos x y              vel x y
smalls = [[np.array([rd(),rd()]),np.array([rd(),rd()])] for i in range(1,n)]
#big = [[.5,.5],[0,0]]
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
