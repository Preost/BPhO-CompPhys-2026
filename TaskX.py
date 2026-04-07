# TASK #10. Hydrogenic orbitals. 
'''Plot 2D slices and 3D visualizations of the probability density mod-phi-squared
for an electron in a hydrogenic atom, given n, l, m, quantum numbers.
Use the provided solutions to the Schrödinger Equation as a recipe 
(i.e. no need to derive).'''

# inspiration if stuck https://github.com/ssebastianmag/hydrogen-wavefunctions

import matplotlib.pyplot as plt
from dataclasses import dataclass
from math import sin, pi

@dataclass
class Atom:
    name : str,
    Z : int = 6,
    A : int = 12,
    n : int = 4,
    l : int = 2,
    m : int = 2,


def Omega(theta,psi,l,m):
    if m < 0:


def psi(r,theta,phi, n, l, m):
    R = 
