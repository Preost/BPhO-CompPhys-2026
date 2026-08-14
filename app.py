# Extension: Terminal/Browser App using the Textual library
# Use this to navigate the other tasks via TUI or GUI.
#  - TUI : python app.py
#  - GUI : textual serve app.py (n.b requires installing textual-serve and setting up PATH)

from textual.app import App, ComposeResult
from textual.containers import Vertical, VerticalScroll, Horizontal, Center
from textual.widgets import Header, Static, Input, Button, RichLog, Label, RadioSet
from textual.events import Print
from textual import work
import subprocess
import sys

PAGES = [
    {
        "title": "BPhO Computational Challenge",
        "subtitle": "Introduction",
        "script": "",
        "description": "With this TUI you can easily navigate between our submissions for the tasks set, set various variables, and run the programs. If you'd rather not use a terminal you can also access this app by running `textual serve app.py` and opening http://localhost:8000 in your web browser, or by running browserstart.bat on Windows.\n\nYou can also change the theme by clicking the circle in the top left hand corner or pressing ctrl-p.\n\nWhere values are left blank, the script will run with default values, shown in square brackets. An example is below.\n\nThank you for considering us.",
        "notes": "",
        "fields": ["example"],
        "descriptors": ["Example Variable"],
        "default_values": ["42"],
    },
    {
        "title": "Task 1",
        "subtitle": "Random Walk in 2D or 3D",
        "script": "Task1.py",
        "description": "Plots several random walks in 2 or 3 dimensions, stepping a fixed or random length in a random direction each time.",
        "notes": "Has X markers at the end of each random walk, and a dot to mark the origin. Also allows you to step through the random walk step by step.",
        "fields": ["Dimensions", "Number_of_Walks", "Number_of_Steps", "Step_Length", "Randomise"],
        "descriptors": ["Dimensions (2 or 3)", "Number of Walks", "Number of Steps","Step Length (max if randomised)", "Randomise Step Length (y/N)"],
        "default_values": ["3","10","1000","1","n"],
    },
    {
        "title": "Task 2",
        "subtitle": "Brownian Motion Simulation in 2D",
        "script": "Task2.py",
        "description": "Animates the movement of a large particle colliding with many smaller particles.",
        "notes": "This task took a surprising amount of time to get the collision physics to work properly. We thought we'd solved it but then noticed that some particles were 'getting stuck' oscillating to and fro on the box edges or on the circumference of our large particle. Eventually we solved this by tightening the cases which cause collisions to occur to include velocity. \n\nA sign error resulted in very oblique collisions bouncing back on themselves rather than deflecting, which took some time to notice (at the time we had random impulses on all the small particles) and then hunt down - but we found it eventually. \n\nWe also experimented with making collisions not perfectly elastic, which does exactly what you'd expect - kinetic energy leaves the system over time.",
        "fields": ["number_of_small_particles","coefficient_of_restitution","rel_mass_of_big_particle"],
        "descriptors": ["Number of Small Particles","Coefficient of Restitution","Relative Mass of Big Particle","Ticks per Frame"],
        "default_values": ["200", "1", "100","5"],
    },
    {
        "title": "Task 3",
        "script": "Task3.py",
        "subtitle": "Blackbody Radiation and Einstein's model of Molar Heat Capacity",
        "description": "Plots graphs for the Planck model of blackbody radiation (spectral radiance against wavelength for several temperatures), and Einstein's model of molar heat capacity (molar heat capacity against temperature for several elements).",
        "notes": "",
        "fields": [],
    },
    {
        "title": "Task 4",
        "subtitle": "Photoelectric Effect",
        "script": "Task4.py",
        "description": "Plots stopping voltage against photon frequency for several elements with known work functions",
        "notes": "Work functions for elements sourced from http://hyperphysics.phy-astr.gsu.edu/hbase/Tables/photoelec.html. n.b if you click on the legend line for an element you can hide it on the main graph to reduce visual noise.",
        "fields": [],
    },
    {
        "title": "Task 5",
        "subtitle": "Hydrogen emission spectrum and Bohr’s model of a hydrogenic atom",
        "script": "Task5.py",
        "description": "Plots photon energy vs wavelength for photon emissions from hydrogen atoms due to transitions between electron energy levels.",
        "notes": "",
        "fields": [],
    },
    {
        "title": "Task 6",
        "subtitle": "Electron Diffraction",
        "script": "Task6.py",
        "description": "Models the diffraction rings for electrons being diffracted through a sheet of graphite.",
        "notes": "Accounts for two gap-sizes: 0.123nm and 0.213nm. Also attempts a degree of realism by varying colours. Slide the voltage slider on the left of the pyplot window to experiment.",
        "fields": [],
    },
    {
        "title": "Task 7",
        "subtitle": "Particle-in-a-box solution to the Schrödinger Equation",
        "script": "Task7.py",
        "description": "Plots energy vs quantum number, and probability density vs displacement, for a quantum particle in a box.",
        "notes": "",
        "fields": [],
    },
    {
        "title": "Task 8",
        "subtitle": "Visualising Quantum Mismatches",
        "script": "Task8.py",
        "description": "Provides a slightly DIY interface which lets you vary theta and phi, visually see how they compare, and read off the associated quantum and classical mismatch probabilities",
        "notes": "",
        "fields": [],
    },
    {
        "title": "Task 9",
        "subtitle": "Compton Scattering",
        "script": "Task9.py",
        "description": "Plots the following for several photon energies against photon scattering angle theta:\n - fractional wavelength shift delta-lambda/lambda,\n - electron recoil speed v\n - electron recoil angle phi",
        "notes": "",
        "fields": [],
    },
    {
        "title": "Task 10.1",
        "subtitle": "Hydrogenic Orbitals (1D)",
        "script": "TaskX1D.py",
        "description": "Plots the probability density for an electron against radius, for values of theta and phi set with sliders. N.B although the values do change, the shape stays the same - showing that the angular and radial components are independent.",
        "notes": "The angle definitions here match those scipy uses: phi is the azimuthal angle, and theta is the elevation.",
        "fields": ["n","l","m"],
        "descriptors": ["n","l","m"],
        "default_values": ["3","2","1"],
    },
    {
        "title": "Task 10.2",
        "subtitle": "Hydrogenic Orbitals (2D)",
        "fields": ["n","l","m"],
        "description": "Shows an XY-plane for quantum numbels n, l, m",
        "notes": "",
        "script": "TaskX2D.py",
        "descriptors": ["n","l","m"],
        "default_values": ["3","2","1"],
    },   
    {
        "title": "Task 10.3",
        "subtitle": "Hydrogenic Orbitals (3D)",
        "script": "TaskX3D.py",
        "description": "Shows a 3D voxel-like plot for quantum numbels n, l, m",
        "notes": "",
        "fields": ["n","l","m"],
        "descriptors": ["n","l","m"],
        "default_values": ["3","2","1"],
    },
    {
        "title": "Extension Task",
        "subtitle": "Molecular Orbitals",
        "script": "MOs.py",
        "description": "Shows 3D isosurface plots of the molecular orbitals of basic molecules",
        "notes": "More information about these plots is available in our paper. Please note: some orbitals can take up to a minute to calculate and render - we have timestamps for different stages and functions so you know what's going on. The MO coefficients are calculated by us, but the energy values are taken from PyQInt. Available molecules are: Hydrogen (H2), Borane (BH3), Water (H2O), Methane (CH4), Ammonia (NH3). Our program accepts either formulae or molecule names.",
        "fields": ["mol", "MO"],
        "descriptors": ["Molecule (name or formula)", "Molecular Orbital"],
        "default_values": ["H2", "1"]
    }
]

class Console(RichLog):
    def on_print(self, event: Print) -> None:
        self.display = True

        if event.stderr:
            self.write(f"[red]{event.text}[/]")
        else:
            self.write(event.text)

class BPhO(App):
    DEFAULT_CSS = """
    #header {height:3; dock:top; align-vertical:middle}
    #container {width: 70%; height: auto}
    #button_bar {height:3; dock:bottom; align-horizontal:center}
    VerticalScroll {align: center top;}
    Center {align: center top;}
    Console {margin:0 4; height: auto; border: round $surface-lighten-2; background: $surface-darken-1; color: $text; padding: 0 1; dock:bottom}
    Input {margin: 0 4; align-horizontal:center;}
    """

    page = int(sys.argv[1]) if len(sys.argv) > 1 else 0
    def compose(self) -> ComposeResult:
        p = PAGES[self.page]
        self.title = p["title"]
        self.sub_title = p["subtitle"] + f" (Page {self.page}/{len(PAGES)-1})"
        yield Header(id="header")
        with VerticalScroll():
            with Center(id="container"):
                yield Static("\n")
                yield Static(p["description"])
                yield Static("\n")
                yield Static(p["notes"])
                if len(p["fields"]) != 0:
                    yield Static("\n")
                    for field, descriptor, default in zip(p["fields"],p["descriptors"],p["default_values"]):
                        yield Input(placeholder=descriptor + f" [{default}]", id=field)
                    yield Static("\n")
                yield Console()
        with Horizontal(id="button_bar"):
            if self.page != 0:
                yield Button("Previous", id="prev")
                yield Button("Run", id="run")
            if self.page != len(PAGES)-1:
                yield Button("Next", id="next")
            else:
                yield Button("Back to Start", id="next")

    def write_to_console(self, text):
        console = self.query_one(Console)
        console.write(text)
    
    @work(thread=True)
    def run_page(self):
        p = PAGES[self.page]
        args = []
        for field, default in zip(p["fields"], p["default_values"]):
            value = self.query_one(f"#{field}", Input).value
            args.append(value if value != "" else default)
        process = subprocess.Popen([sys.executable, "-u", p["script"], *args], 
                                   stdout=subprocess.PIPE,
                                   stderr=subprocess.STDOUT,
                                   text=True)
        for line in process.stdout:
            self.call_from_thread(self.write_to_console, line.strip())
        process.wait()
        if process.returncode != 0:
            self.call_from_thread(self.write_to_console, f"Script failed (exit code {process.returncode})")

    def on_button_pressed(self, event: Button.Pressed):
        match event.button.id:
            case "run":
                self.run_page()
            case "next":
                self.page = (self.page + 1) % len(PAGES)
                self.refresh(recompose=True)
            case "prev":
                self.page = (self.page - 1) % len(PAGES)
                self.refresh(recompose=True)

BPhO().run()
