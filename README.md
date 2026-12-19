# tinywind

A 2D wind tunnel in the terminal, written in modern Fortran. Draw a shape in a
text file, or pick a built-in one, and watch the air flow around it, with live
drag and lift.

## Quick start

You need a Fortran compiler with OpenMP and `make`: package `gcc-fortran` on
openSUSE, `gfortran` on Debian and Ubuntu. The live view needs Linux and a
truecolor terminal; `python3` is needed only for the tests.

```sh
make
build/tinywind                                # cylinder, Re 200
build/tinywind airfoil --angle 12 --re 1000 --view vorticity
build/tinywind shapes/car.txt --size 40
build/tinywind plate --steps 20000 --image plate.ppm   # no live view
```

The makefile compiles for the machine it runs on. For a binary to copy
elsewhere, use `make FFLAGS=-O3`.

## Drawing a shape

`#` is solid and everything else is air, up to 500 columns by 500 rows:

```
          ##########
        ##############
      ##################
 ############################
##############################
##############################
    ####              ####
```

One column is one cell wide and one row is two cells high, so the shape keeps the
proportions you see in a terminal. `--size N` scales it to N cells high. Use
spaces, not tabs: a tab counts as one column. Closed hollows are filled in.

## Options

| Option | Meaning |
|---|---|
| `SHAPE` | `cylinder` (default), `plate`, `airfoil` (NACA 0012) or a file |
| `--re N` | Reynolds number, 1 to 10000, default 200 |
| `--angle DEG` | angle of attack, nose up; default 10 for the airfoil, 90 (broadside) for the plate, 0 for a file |
| `--size N` | reference length in cells: diameter, plate length, chord, or drawing height |
| `--grid WxH` | tunnel size in cells, default 480x192 |
| `--view NAME` | `speed` (default) or `vorticity` |
| `--threads N` | default is at most 4, or fewer if `OMP_NUM_THREADS` says so |
| `--steps N` | run N steps without the live view and print the coefficients |
| `--image FILE` | with `--steps`, save the last state as a PPM image |

The Reynolds number and the drag and lift coefficients (Cd, Cl) use the reference
length and the inflow speed. The live view shows the values of the moment; a
`--steps` run also prints the mean over its second half.

Keys: `q` or Ctrl+C quit, space pauses, `v` switches the view, `r` restarts.

## How it works

The solver is a lattice Boltzmann method on the D2Q9 grid. Collisions relax the
second-order central moments with the viscosity and set all others to
equilibrium, which stays stable at much lower viscosity than the plain BGK model.
Solids use halfway bounce-back, and the force on them is the momentum the bounced
particles hand over. Air enters on the left at a set speed and leaves on the right
at a set pressure, behind a strip of extra viscosity that calms the eddies. The
side walls are frictionless. If the numbers leave the range the method can handle,
the program stops and says so.

## Accuracy

Measured with `make test` and `make test-long`:

- A decaying shear wave and a decaying flow between two walls, 40 cells wide,
  match the exact solution within 0.4 % of the peak speed.
- Results are identical with 1 and 4 threads.
- Cylinder at Re 100, compared with the usual values for open air, a Strouhal
  number of about 0.164 and Cd of about 1.34:

  | Cells per diameter | Grid | Blockage | Strouhal | Cd |
  |---|---|---|---|---|
  | 16 | 320x160 | 10 % | 0.178 (+8 %) | 1.60 (+20 %) |
  | 20 | 800x160 | 12.5 % | 0.180 (+10 %) | 1.62 (+21 %) |
  | 20 | 800x400 | 5 % | 0.168 (+2 %) | 1.48 (+10 %) |
  | 20 | 800x640 | 3.1 % | 0.167 (+2 %) | 1.47 (+10 %) |
  | 30 | 900x600 | 5 % | 0.170 (+4 %) | 1.45 (+8 %) |

  Drag always comes out high. Part of that is the tunnel and part is the staircase
  edge: on the 5 % tunnel, 40 cells per diameter (a separate run) gave 1.42 (+6 %),
  while 12 cells gave 1.53 (+14 %) even with 2 % blockage.

Plates, airfoils and drawn shapes have not been compared with published data.

## Limits

- Two-dimensional flow only. Real air turns three-dimensional behind a cylinder
  above a Reynolds number of about 190, so higher settings are for looking at, not
  for design numbers. There is no turbulence model.
- The tunnel matters: side walls and a near inflow raise the drag above its value
  in open air, and the default cylinder fills 12.5 % of the height. A `--steps` run
  prints the blockage. Use a larger `--grid` with the same `--size` to reduce it.
- Curved and tilted edges are staircases. Small shapes are rough, and the trailing
  edge of the airfoil is thinner than a cell.
- Below a Reynolds number of about 20 the stream is slowed down to keep the
  viscosity in range, so the flow takes many more steps to settle.
- The start is abrupt, and weak sound waves between the side walls take some
  thousands of steps to fade. Ignore the first coefficients.

## Tests

`make test` takes well under a minute, `make test-long` runs the cylinder study
(about ten minutes with 4 threads), and `make test-checked` repeats the quick tests with
run-time checks and floating-point traps.

MIT license, see LICENSE.
