# Textual Terminal/Browser App
# Use this to navigate the other tasks via TUI or GUI.
#  - TUI : run python app.py
#  - GUI : run textual serve app.py (n.b requires installing textual-dev and setting up PATH)

from textual.app import App, ComposeResult
from textual.containers import Vertical, VerticalScroll, Horizontal
from textual.widgets import Header, Static, Input, Button
import subprocess
import sys

PAGES = [
    {
        "title": "BPhO Computational Challenge",
        "subtitle": "Introduction",
        "description": "With this TUI you can easily navigate between our submissions for the tasks set, set various variables, and run the programs. If you'd rather not use a terminal you can also access this app by running `textual serve app.py` and opening http://localhost:8000 in your web browser, or by running browserstart.bat on Windows.\n\nYou can also change the theme by clicking the circle in the top left hand corner or pressing ctrl-p.\n\nWhere values are left blank, the script will run with default values, shown in square brackets. An example is below.\n\nThank you for considering us.",
        "notes": "",
        "script": "",
        "fields": ["example"],
        "descriptors": ["Example Variable [42]"],
        "default_values": ["42"],
    },
    {
        "title": "Task 1",
        "subtitle": "Random Walk in 2D or 3D",
        "description": "Plots several random walks in 2 or 3 dimensions, stepping a fixed length in a random direction each time.",
        "notes": "",
        "script": "Task1.py",
        "fields": ["Dimensions", "Number_of_Walks", "Number_of_Steps"],
        "descriptors": ["Dimensions (2 or 3) [3]", "Number of Walks [10]", "Number of Steps [1000]"], 
        "default_values": ["3", "10", "1000"],
    },
    {
        "title": "Task 2",
        "subtitle": "Brownian Motion Simulation in 2D",
        "description": "Animates the movement of a large particle colliding with many smaller particles.",
        "notes": "This task took a surprising amount of time to get the collision physics to work properly. We thought we'd solved it but then noticed that some particles were 'getting stuck' oscillating to and fro on the box edges or on the circumference of our large particle. Eventually we solved this by tightening the cases which cause collisions to occur to include velocity. \n\nA sign error resulted in very oblique collisions bouncing back on themselves rather than deflecting, which took some time to notice (at the time we had random impulses on all the small particles) and then hunt down - but we found it eventually. \n\nWe also experimented with making collisions not perfectly elastic, which does exactly what you'd expect - kinetic energy leaves the system over time.",
        "script": "Task2.py",
        "fields": ["number_of_small_particles","coefficient_of_restitution","rel_mass_of_big_particle"],
        "descriptors": ["Number of Small Particles [200]","Coefficient of Restitution [1]","Relative Mass of Big Particle [100]"],
        "default_values": ["200", "1", "100"],
    },
    {
        "title": "Task 3",
        "subtitle": "Blackbody Radiation and Einstein's model of Molar Heat Capacity",
        "description": "Plots graphs for the Planck model of blackbody radiation (spectral radiance against wavelength for several temperatures), and Einstein's model of molar heat capacity (molar heat capacity against temperature for several elements).",
        "notes": "",
        "script": "Task3.py",
        "fields": [],
    },
    {
        "title": "Task 4",
        "subtitle": "Photoelectric Effect",
        "description": "Plots stopping voltage against photon frequency for several elements with known work functions",
        "notes": "Work functions for elements sourced from http://hyperphysics.phy-astr.gsu.edu/hbase/Tables/photoelec.html. n.b if you click on the legend line for an element you can hide it on the main graph to reduce visual noise.",
        "script": "Task4.py",
        "fields": [],
    },
    {
        "title": "Task 5",
        "subtitle": "Hydrogen emission spectrum and Bohr’s model of a hydrogenic atom",
        "description": "Plots photon energy vs wavelength for photon emissions from hydrogen atoms due to transitions between electron energy levels.",
        "notes": "",
        "script": "Task5.py",
        "fields": [],
    },
    {
        "title": "Task 6",
        "subtitle": "Electron Diffraction",
        "description": "Models the diffraction rings for electrons being diffracted through a sheet of graphite.",
        "notes": "Accounts for two gap-sizes: 0.123nm and 0.213nm. Also attempts a degree of realism by varying colours. Slide the voltage slider on the left of the pyplot window to experiment.",
        "script": "Task6.py",
        "fields": [],
    },
    {
        "title": "Task 7",
        "subtitle": "Particle-in-a-box solution to the Schrödinger Equation",
        "description": "Plots energy vs quantum number, and probability density vs displacement, for a quantum particle in a box.",
        "notes": "",
        "script": "Task7.py",
        "fields": [],
    },
    {
        "title": "Task 8",
        "subtitle": "Visualising Quantum Mismatches",
        "description": "Provides a slightly DIY interface which lets you vary theta and phi, visually see how they compare, and read off the associated quantum and classical mismatch probabilities",
        "notes": "",
        "script": "Task8.py",
        "fields": [],
    },
    {
        "title": "Task 9",
        "subtitle": "Compton Scattering",
        "description": "Plots the following for several photon energies against photon scattering angle theta:\n - fractional wavelength shift delta-lambda/lambda,\n - electron recoil speed v\n - electron recoil angle phi",
        "notes": "",
        "script": "Task9.py",
        "fields": [],
    },
    {
        "title": "Task 10.1",
        "subtitle": "Hydrogenic Orbitals (1D)",
        "description": "Plots the probability density for an electron against radius, for values of theta and phi set with sliders. N.B although the values do change, the shape stays the same - showing that the angular and radial components are independent.",
        "notes": "The angle definitions here match those scipy uses: phi is the azimuthal angle, and theta is the elevation.",
        "script": "TaskX1D.py",
        "fields": ["n","l","m"],
        "descriptors": ["n [3]","l [2]","m [1]"],
        "default_values": ["3","2","1"],
    },
    {
        "title": "Task 10.2",
        "subtitle": "Hydrogenic Orbitals (2D)",
        "description": "Shows an XY-plane for quantum numbels n, l, m",
        "notes": "",
        "script": "TaskX2D.py",
        "fields": ["n","l","m"],
        "descriptors": ["n [3]","l [2]","m [1]"], #TODO add size/pixelwidth calls
        "default_values": ["3","2","1"],
    },   
    {
        "title": "Task 10.3",
        "subtitle": "Hydrogenic Orbitals (3D)",
        "description": "Shows a 3D voxel-like plot for quantum numbels n, l, m", #TODO add signed/unsigned
        "notes": "",
        "script": "TaskX3D.py",
        "fields": ["n","l","m"],
        "descriptors": ["n [3]","l [2]","m [1]"], #TODO add size/pixelwidth calls
        "default_values": ["3","2","1"],
    },
    {
        "title": "EXTENSION TASK",
        "subtitle": "Molecular Orbitals for H2, BH3, H20, and CH4",
        "description": "Enter a message.",
        "notes": "Enter a message.",
        "script": "MOs.py",
        "fields": ["Message"],
        "descriptors": [],
        "default_values": [],
    },
    {
        "title": "placeholder",
        "subtitle": "Runs placeholder.py",
        "description": "Enter a message.",
        "notes": "Enter a message.",
        "script": "placeholder.py",
        "fields": ["Message"],
        "descriptors": [],
        "default_values": [],
    },
]

class Demo(App):
    DEFAULT_CSS = """
    #header {height:3; dock:top; align-vertical:middle}
    #marginned {margin: 0 10}
    #button_bar {height:3; dock:bottom; align-horizontal:center}
    Input {margin: 1 16; align-horizontal:center;}
    """

    page = int(sys.argv[1]) if len(sys.argv) > 1 else 0
    def compose(self) -> ComposeResult:
        p = PAGES[self.page]
        self.title = p["title"]
        self.sub_title = p["subtitle"] + f" (Page {self.page}/{len(PAGES)-1})"
        yield Header(id="header")
        # with Vertical(id="marginned"):
        with VerticalScroll(id="marginned"):
            yield Static("\n")
            yield Static(p["description"])
            yield Static("\n")
            yield Static(p["notes"])
            if len(p["fields"]) != 0:
                yield Static("\n")
                for field,descriptor in zip(p["fields"],p["descriptors"]):
                    yield Input(placeholder=descriptor, id=field)
                yield Static("\n")
        with Horizontal(id="button_bar"):
            if self.page != 0:
                yield Button("Previous", id="prev")
                yield Button("Run", id="run")
            yield Button("Next", id="next")

    def on_button_pressed(self, event: Button.Pressed):
        match event.button.id:
            case "run":
                p = PAGES[self.page]
                args=[]
                if len(p["fields"]) != 0:
                    for field,default in zip(p["fields"],p["default_values"]):
                        arg = self.query_one(f"#{field}", Input).value 
                        args.append(arg if arg != "" else default)
                subprocess.Popen([sys.executable, p["script"], *args])
            case "next":
                self.page = (self.page + 1) % len(PAGES)
                self.refresh(recompose=True)
            case "prev":
                self.page = (self.page - 1) % len(PAGES)
                self.refresh(recompose=True)

Demo().run()
