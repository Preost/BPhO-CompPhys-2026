# TASK #8. Quantum cryptography.
'''Create a visual calculator of the classical and quantum mismatch
probabilities for the detection of polarized entangled photons.'''

#visual calculator? as in sth interactive? or just a visualisation? -R
import math 
import random

#theta = float(input("Enter angle theta (deg): ")) * math.pi/180
#phi = float(input("Enter angle phi (deg):")) * math.pi/180
theta = -math.pi/6
phi = math.pi/6


def launch(theta, phi):
    c_mismatch = 1-(math.cos(theta)*math.cos(phi))**2 - (math.sin(theta)*math.sin(phi))**2
    q_mismatch = math.sin(phi-theta)**2
    result = random.choices(['match', 'mismatch'], weights=[1-q_mismatch, q_mismatch])[0]
    return result

match = 0
mismatch  = 0
for x in range(0,1000000):
    result = launch(theta, phi)
    if result == 'match':
        match +=1
    else:
        mismatch +=1
print(match, mismatch)