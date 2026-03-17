# Photoelectric effect
'''Plot photoelectron stopping voltage vs frequency 
(or in-vacuum wavelength) of incident photons for various metals.'''
#  EXTENSION: Create an animated/interactive app like the PhET demo.
import matplotlib.pyplot as plt
h = 6.62607015e-34
e = 1.602176620898e-19

fig = plt.figure()
ax = fig.add_subplot() 

def stopping(W):
    f_data = []
    v_data = []
    f = 0
    while f < 2.5:
        f_data.append(f*(10**15))
        v = h*f*(10**15)/e - W
        v_data.append(v)
        f += 0.01
    print(f_data, v_data)
    ax.plot(f_data, v_data, label = f'{W}eV')

stopping(4.7)
ax.legend()
ax.grid()
ax.set_xlim(left = 0)
plt.show()