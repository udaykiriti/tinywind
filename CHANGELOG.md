# tinywind changelog

A 2D wind tunnel in the terminal. Build with `make`; test with `make test`.

## 1. First version

- Lattice Boltzmann solver (D2Q9, central moments) with OpenMP, at most 4 threads by default.
- Built-in cylinder, plate and NACA 0012 airfoil, or a text file where `#` is solid.
- Live truecolor view of speed or vorticity with Reynolds number, step, drag and lift.
- `--steps N --image out.ppm` for runs without a terminal.
- Physics, command-line and pseudo-terminal tests.
