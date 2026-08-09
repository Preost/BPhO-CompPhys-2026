# Photoelectric effect
'''Plot photoelectron stopping voltage vs frequency 
(or in-vacuum wavelength) of incident photons for various metals.'''
#  EXTENSION: Animate some photoelectrons being accelerated

from numpy import linspace
import matplotlib.pyplot as plt
import matplotlib.image as img
from matplotlib.widgets import CheckButtons
from constants import h, e

fig, ax = plt.subplots(num='Task 4 — Photoelectric Effect', figsize = (8,5), layout="constrained")
ax.set_title('Photoelectron Stopping Voltage vs Photon Frequency')
ax.set_xlabel('Photon Frequency / Hz')
ax.set_ylabel('Photoelectron Stopping Voltage / V')

# Visible Light Spectrum -------------------------

spectrum = img.imread("spectrum.png")
ax.imshow(spectrum, extent = [3e8/700e-9, 3e8/400e-9, -10, 10], aspect = 'auto', alpha = 0.1)

# Stopping Voltage -------------------------------

# NOTE Source of extra work functions: http://hyperphysics.phy-astr.gsu.edu/hbase/Tables/photoelec.html
metals = {"Al":4.08, "Be": 5.0, "Cd": 4.07, "Ca": 2.9, "C": 4.81, "Cs": 2.1, "Co": 5.0, "Cu": 4.7, "Au": 5.1, "Fe": 4.5, "Pb": 4.14, "Mg": 3.68, "Hg": 4.5, "Ni": 5.01, "K": 2.29, "Pt": 6.35, "Se": 5.11, "U": 3.6, "Zn": 4.3}
# metals = {"Ag":4.3, "Au":5.1, "Cu":4.7, "Sn":4.4, "Pb":4.3, "W":4.5, "Ni":4.6, "Na":2.4} # NOTE for reference these ones from the powerpoint - nb Ag, Al and Pb clash

def stopping(metal):
    f_data, V_data = [], []
    ext_f_data, ext_V_data = [], []
    for f in linspace(0, 2.5e15, 400):
        V = h*f/e - metals[metal]
        if V>0:
            f_data.append(f)
            V_data.append(V)
        else: 
            ext_f_data.append(f)
            ext_V_data.append(V)
    (line1, ) = ax.plot(f_data, V_data , '-', label = f'{metal}: {metals[metal]}eV', visible = True)
    (line2, ) = ax.plot(ext_f_data, ext_V_data, '--', color = line1.get_color(), visible = True) 
    return line1, line2
    
lines = [stopping(metal) for metal in metals]
ax.grid()
ax.set_xlim([0, 2.5e15])
ax.set_ylim([-6, 6])

# Interactive Legend -----------------------------

leg = fig.legend(fancybox = True, title="Click line to hide", loc="outside center right")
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

plt.show()
