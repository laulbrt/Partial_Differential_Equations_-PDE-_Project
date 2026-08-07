# Allen-Cahn equation: explicit and semi-implicit schemes

Numerical resolution of the Allen-Cahn equation, a nonlinear parabolic PDE that models how phases
separate in an alloy, using two finite difference schemes with different stability properties.

Course project in numerical analysis, ESILV.

## The equation

```
du/dt - eps * laplacian(u) + f(u) = 0    on Omega x (0, T)
u(x, 0) = u0(x)
u(x, t) = 0                              on the boundary
```

with `f(u) = u^3 - u`, the derivative of the double well potential `F(u) = (1/4)(u^2 - 1)^2`.

The potential has two minima at u = 1 and u = -1, so the system is pulled towards one phase or
the other. The `eps * laplacian(u)` term does the opposite, smoothing things out spatially. The
width of the interface between the two phases is set by eps, which is why the whole problem gets
stiff when eps is small.

Test case: eps = 0.01, domain of length 1, final time 0.1, 100 space points, 1000 time steps,
initial condition `u0(x) = sin(pi x)` with homogeneous Dirichlet boundaries.

## Scheme 1: fully explicit

Forward difference in time, centred second difference in space, everything evaluated at step n:

```
u[i]^(n+1) = u[i]^n + dt * ( eps * (u[i+1]^n - 2u[i]^n + u[i-1]^n) / dx^2 - f(u[i]^n) )
```

Trivial to code and no system to solve, but the stability condition is `dt <= dx^2 / (2 eps)`.
On a fine grid that forces very small time steps regardless of how fast the solution actually
changes.

## Scheme 2: semi-implicit

The diffusion term is taken implicitly at step n+1 while the nonlinear term stays explicit at
step n. That keeps the system linear, so no Newton iteration is needed:

```
-alpha u[i-1]^(n+1) + (1 + 2 alpha) u[i]^(n+1) - alpha u[i+1]^(n+1) = u[i]^n - dt f(u[i]^n)
```

with `alpha = eps dt / dx^2`. In matrix form this is `A u^(n+1) = b` with A tridiagonal, built
with `scipy.sparse.diags` and solved with `spsolve` at each step.

Much more stable, so larger time steps are usable, at the cost of one linear solve per step and
more code.

## Results

| Scheme | max | min | L2 norm |
|---|---|---|---|
| Explicit | 0.9918 | 0.0000 | 7.1431 |
| Semi-implicit | 0.9879 | 0.0000 | 6.7847 |

Both converge towards the same profile, with the solution pushed towards the stable phase in the
interior while the Dirichlet condition pins the boundaries at zero. The small gap between the two
L2 norms comes from the implicit treatment of diffusion, which damps slightly more than the
explicit scheme over the same number of steps.

## Running it

```bash
pip install numpy matplotlib scipy
jupyter notebook notebookEDP.ipynb
```

## Files

- `notebookEDP.ipynb`: both schemes, the comparison and the plots
- `nb.pdf`: notebook exported with output
- `Projet_EDP_v2[1].docx`: report with the full derivation of both schemes
- `Consigne-Projet.pdf`: assignment brief
