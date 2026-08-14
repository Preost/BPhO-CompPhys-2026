# BPhO-CompPhys-2026
This repo contains a collection of scripts we wrote as part of our submission to the BPhO Computational Challenge 2026. In addition the repo hosts our paper, and the scripts are showcased as part of a youtube video (unlisted while the competition runs). 

As well as entries for the 10 core tasks (Task1.py through to TaskX3D.py), we have produced the following:
 - Molecular orbitals (MOs.py)
 - A paper describing how we produced MOs, covering the matrix maths and what we did to make it run in a reasonable amount of time.
 - A cross-platform interface (terminal or browser on windows, mac, or linux)

### What's what:
 - paper.pdf is our paper, written in LaTeX.
 - browserstart.bat is a batch script which runs textual serve and opens the correct port (http://localhost:8000) in your default browser for the app to render on.
 - app.py is the main app code
 - like app.py, the other python files solve the tasks in their names.

### Requirements for running this:
 - Python
 - numpy
 - scipy
 - matplotlib
 - pyvista
 - pyqint (for molecular orbitals)
 - textual, textual-dev, and textual-serve (for the graphical interface)
n.b if you want to use textual in your browser rather than in a terminal emulator, you will need to ensure your PATH variable is set up correctly so you can run "textual serve" - you should be shown which directory to add when you install it.

