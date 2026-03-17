# Photoelectric effect
'''Plot photoelectron stopping voltage vs frequency 
(or in-vacuum wavelength) of incident photons for various metals.'''
#  EXTENSION: Create an animated/interactive app like the PhET demo.
import matplotlib.pyplot as plt
from matplotlib.widgets import CheckButtons
h = 6.62607015e-34
e = 1.602176620898e-19

# Source of extra work functions: http://hyperphysics.phy-astr.gsu.edu/hbase/Tables/photoelec.html
metals = {#"Al":4.08, "Be": 5.0, "Cd": 4.07, "Ca": 2.9, "C": 4.81, "Cs": 2.1, "Co": 5.0, "Cu": 4.7, "Au": 5.1, "Fe": 4.5, "Pb": 4.14, "Mg": 3.68, "Hg": 4.5, "Ni": 5.01, "K": 2.29, "Pt": 6.35, "Se": 5.11, "U": 3.6, "Zn": 4.3
          "Ag":4.3, # EXTENSION: make elements selectable to reduce visual overload
          "Al":4.3,
          "Au":5.1,
          "Cu":4.7,
          "Sn":4.4,
          "Pb":4.3,
          "W":4.5,
          "Ni":4.6,
          "Na":2.4}
fig = plt.figure()
ax = fig.add_subplot() 
ax.set_title('Photoelectron Stopping Voltage vs Photon Frequency')
ax.set_xlabel('Photon Frequency / Hz')
ax.set_ylabel('Photoelectron Stopping Voltage / V')

lines = {}
ext_lines = {}
def stopping(metal):
    f_data = []
    v_data = []
    ext_f_data = []
    ext_v_data = []
    for f in range(1,250):
        v = h*f*1e13/e - metals[metal]
        if f*1e13 > (metals[metal]*e/h): #equivalent to if v>0
            f_data.append(f*1e13)
            v_data.append(v)
        else: 
            ext_f_data.append(f*1e13)
            ext_v_data.append(v)
    p1 = ax.plot(f_data, v_data, label = f'{metal}: {metals[metal]}eV')
    p2 = ax.plot(ext_f_data, ext_v_data, ls = '--', color = p1[0].get_color())
    lines[metal] = p1
    ext_lines[metal] = p2

for i in metals:
    print(i)
    stopping(i)
def callback(metal):
    ln1 = lines[metal]
    ln1.set_visible(not ln1.get_visible())
    ln2 = ext_lines[metal]
    ln2.set_visible(not ln2.get_visible())
    ln1.figure.canvas.draw_idle()
    ln2.figure.canvas.draw_idle()

check = CheckButtons(ax=ax, labels = metals.keys(), actives = [l.get_visible() for l in lines.values()])
check.on_clicked(callback)

"""
for metal in metals:
    stopping(metal)
    """
ax.legend()
ax.grid()
ax.set_xlim(left = 0)

plt.show()
