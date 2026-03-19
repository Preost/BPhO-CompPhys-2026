#TASK #5. Hydrogen emission spectrum and Bohr’s model of a hydrogenic atom.
'''Create a graph of photon energy vs wavelength for photon emissions from
hydrogen atoms due to transitions between electron energy levels.'''
import math
import matplotlib.pyplot as plt

e0 =  8.854e-12
h = 6.63e-34
c = 299792458
me = 9.1093837e-31
e = 1.60e-19
Rh = 10973731.568157
fig, ax = plt.subplots()

w_data = []
E_data = []
for m in range (1, 6):
    m_w_data = []
    m_E_data = []
    n = m+1
    for n in range(m+1,50):
        #w = (8*e0**2 * h**3 * c)/(me * e**4) * (m**-2 - n**-2)**-1
        w = Rh**-1 *(m**-2 - n**-2)**-1
        w_data.append(w)
        m_w_data.append(w)
        En = (me * e**4)/(8*e0**2 * h**2) * (1/n**2)
        En = En/e
        #E = 13.6/(n**2)
        E_data.append(En)
        m_E_data.append(En)
    for i in range(len(m_E_data)-1,-1,-1):      # added this to do drops in electron energy rather than electron energy
        m_E_data[i] = m_E_data[0] - m_E_data[i] 
    ax.scatter(m_w_data, m_E_data, marker = "x")

for w in w_data:
    ax.axvline(x=w, linestyle = '--', linewidth = 0.5)

plt.show()
