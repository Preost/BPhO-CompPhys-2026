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
          "Ag":4.3, # DONE: make elements selectable to reduce visual overload
          "Al":4.3,
          "Au":5.1,
          "Cu":4.7,
          "Sn":4.4,
          "Pb":4.3,
          "W":4.5,
          "Ni":4.6,
          "Na":2.4}

fig, ax = plt.subplots()
ax.set_title('Photoelectron Stopping Voltage vs Photon Frequency')
ax.set_xlabel('Photon Frequency / Hz')
ax.set_ylabel('Photoelectron Stopping Voltage / V')

def stopping(metal):
    f_data = []
    v_data = []
    ext_f_data = []
    ext_v_data = []
    max_i = -1
    for f in range(1,250):
        v = h*f*1e13/e - metals[metal]
        if f*1e13 > (metals[metal]*e/h): #equivalent to if v>0
            f_data.append(f*1e13)
            v_data.append(v)
        else: 
            """
            f_data.append(f*1e13)
            v_data.append(v)
            max_i = len(f_data)-1
            """
            ext_f_data.append(f*1e13)
            ext_v_data.append(v)
    #p = ax.plot(f_data, v_data, label = f'{metal}: {metals[metal]}eV')
    #ax.plot(ext_f_data, ext_v_data, ls = '--', color = p[0].get_color())
    (line1, ) = ax.plot(f_data, v_data , '-', label = f'{metal}: {metals[metal]}eV')#,ext_f_data, ext_v_data, '--')
    (line2, ) = ax.plot(ext_f_data, ext_v_data, '--', color = line1.get_color())
    #line1.set_label(f'{metal}: {metals[metal]}eV')
    return line1, line2
    
"""
stopping('Cu')
stopping('Au')
#ax.legend()
"""
lines = [stopping(metal) for metal in metals]
leg = ax.legend(fancybox = True)

map_legend_to_ax = {}  

pickradius = 5

for legend_line, ax_line in zip(leg.get_lines(), lines):
    legend_line.set_picker(pickradius)
    map_legend_to_ax[legend_line] = ax_line

def on_pick(event):
    legend_line = event.artist
    if legend_line not in map_legend_to_ax:
        return
    ax_line = map_legend_to_ax[legend_line]
    visible0 = not ax_line[0].get_visible()
    ax_line[0].set_visible(visible0)
    visible1 = not ax_line[1].get_visible()
    ax_line[1].set_visible(visible0)
    legend_line.set_alpha(1.0 if visible0 else 0.2)
    fig.canvas.draw()

fig.canvas.mpl_connect('pick_event', on_pick)    

ax.grid()
ax.set_xlim([0,2.5e15])

plt.show()
