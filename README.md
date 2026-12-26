# 2D Fluid Flow Simulator

A lid-driven cavity simulation written in Fortran, using the lattice Boltzmann method (D2Q9, BGK collision). I built it to learn Fortran.

The fluid sits in a closed square box. The top wall (the lid) slides to the right and drags the fluid with it, which sets up a swirling vortex.

![Velocity field of the lid-driven cavity](docs/Screenshot%20from%202026-12-26%2000-40-37.png)

## Requirements

- `gfortran`
- `gnuplot` (only for plotting)

## Build and run

```bash
gfortran -Wall stream.f90 -o stream
./stream
```

This runs 5000 time steps and writes the final velocity field to `velocity.dat`, one fluid cell per line:

```
i  j  ux  uy
```

## Plot

Start `gnuplot` in the project folder, then:

```
set size ratio -1
plot 'velocity.dat' every 3:3 using 1:2:($3*40):($4*40) with vectors
```

`every 3:3` thins out the arrows, and `40` scales their length so they are visible.

## Settings

All of these are in `stream.f90`:

| Setting | Value | Where |
|---|---|---|
| Grid size (`nx`, `ny`) | 64 × 64, including the walls | module parameters |
| Relaxation time (`tau`) | 1.0 | `collide` |
| Lid velocity | 0.1 | call to `lid` in the main program |
| Time steps | 5000 | `total_steps` in the main program |

All values are in lattice units.

## How it works

Each cell holds nine values, one for each direction a particle can move (including staying still). Every time step:

1. **Stream:** each value moves to the neighbouring cell in its direction.
2. **Walls:** cells on the left, right and bottom edges send values back the way they came (bounce-back). The top edge does the same and adds the push from the moving lid.
3. **Collide:** every other cell relaxes towards local equilibrium.

## Other files

`heat.f90` is a 1D heat equation solver, written as a warm-up exercise:

```bash
gfortran heat.f90 -o heat
./heat
```

## Possible next steps

- Set the Reynolds number through `tau` and compare the result with Ghia, Ghia and Shin (1982).
