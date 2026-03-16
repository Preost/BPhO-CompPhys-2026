
import matplotlib.pyplot as plt
from math import exp

h = 6.63*10**-34
kB= 1.38*10**-23
c=3*10**8
compound = (h*c/(kB))



def spectrum(T, range):
    l, B = [], []
    for i in range:
        x = compound/(i*10**-9*T)
        if x > 100:
            val = 0
        else:
            val = (2*h*c**2)/((i*10**-9)**5) * 1/(exp(x) - 1)
        l.append(i)
        B.append(val)
    plt.plot(l,B)

spectrum(1000, list(range(250,30000,100)))


plt.grid()
plt.show()