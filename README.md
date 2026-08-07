# Numerical simulation of a partial differential equation

Discretising and solving a PDE with finite difference methods, then checking that the numerical
solution is actually right.

Course project in numerical analysis, ESILV.

## Work done

**Analysis.** Identify the equation and its physical meaning, state the boundary and initial
conditions, and work out the stability constraints before writing any code.

**Two finite difference schemes** implemented in Python, with space and time discretised and the
stability condition of each scheme checked against the step sizes used.

**Simulation.** Both schemes run and the solution is plotted across space and time, which makes
the difference in their behaviour visible rather than just tabulated.

**Validation** with the method of manufactured solutions: pick a solution, derive the source
term that produces it, run the scheme, and measure how the error shrinks as the grid refines.
That gives an observed order of convergence to compare against the theoretical one.

## Files

- `notebookEDP.ipynb`: analysis, implementation and plots
- `pj.py`: the numerical schemes
- `nb.pdf`: notebook exported with all output
- `Projet_EDP_v2[1].docx`: written report
- `Consigne-Projet.pdf`: assignment brief

## Stack

Python, NumPy, Matplotlib, Jupyter
