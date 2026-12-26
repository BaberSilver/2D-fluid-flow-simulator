# 2D Fluid Flow Simulator

A 2D fluid flow simulator written in Fortran, using the lattice Boltzmann method (D2Q9, BGK collision). I built it to learn Fortran.

It runs two classic test cases:

- **Flow past a cylinder** ([cylinder.f90](cylinder.f90)): vortices peel off alternately behind a disc, forming a von Kármán vortex street.
- **Lid-driven cavity** ([stream.f90](stream.f90)): a sliding lid stirs the fluid in a closed square box.

Both simulations share the lattice Boltzmann code in [lbm.f90](lbm.f90). It must come first in the build commands, because the programs use its module.

## Flow past a cylinder

![Animation of vortex shedding behind a cylinder at Re = 100](docs/vortex.gif)

At `Re = 100` the wake is unsteady and sheds vortices. The animation shows the flow speed from step 10100 to step 20000 on the 400 × 200 grid.

The still pictures below come from an earlier, narrower 400 × 100 grid. At `Re = 100` the vortex street is visible:

![Speed of the flow past a cylinder at Re = 100, showing a vortex street](docs/cylinder_re100.png)

At `Re = 32` the wake stays straight and steady:

![Speed of the flow past a cylinder at Re = 32, showing a steady wake](docs/cylinder_re32.png)

### Result

At `Re = U D / nu = 100`, for two channel heights:

| Quantity | 400 × 200 grid (current code) | 400 × 100 grid |
|---|---|---|
| Disc diameter as a share of channel height | about 1/10 | about 1/5 |
| Shedding period, `T` (time steps) | 1150 | 1022 |
| Strouhal number, `St = D / (U T)` | 0.174 | 0.196 |

Published values for a cylinder in open flow at this `Re` are about 0.16 to 0.17. Doubling the channel height brought `St` much closer to that range, which suggests that the narrow channel was squeezing the flow past the disc and speeding up the shedding.

### Run it

```bash
mkdir -p frames
gfortran -O3 lbm.f90 cylinder.f90 -o cylinder
./cylinder
```

The `frames/` folder must exist before the run. The program saves 100 snapshots there, about 600 MB in total.

This runs 20000 time steps, which takes several minutes. While running, it prints each peak it finds in the sideways velocity behind the disc, then the average period and the Strouhal number.

To run the collision step on several threads with OpenMP:

```bash
gfortran -O3 -fopenmp lbm.f90 cylinder.f90 -o cylinder
OMP_NUM_THREADS=2 ./cylinder
```

Only the collision step runs in parallel. On my 2-core laptop it gave no clear speed-up.

### Plot the speed

Start `gnuplot` in the project folder, then:

```
set size ratio -1
plot 'velocity.dat' using 1:2:(sqrt($3**2+$4**2)) with image
```

### Make the animation

After a run, turn the snapshots into images and then into a video:

```bash
gnuplot animate.gp
ffmpeg -framerate 20 -i frames/img_%03d.png -pix_fmt yuv420p docs/vortex.mp4
ffmpeg -i docs/vortex.mp4 -vf scale=800:-1 docs/vortex.gif
```

## Lid-driven cavity

The top wall slides to the right and drags the fluid with it, which sets up a swirling vortex.

At `Re = 37`:

![Velocity field of the lid-driven cavity at Re = 37](docs/cavity_re37.png)

At `Re = 100`:

![Velocity field of the lid-driven cavity at Re = 100](docs/cavity_re100.png)

### Result

At `Re = 100`, along the vertical centre line, compared with Ghia, Ghia and Shin (1982):

| Strongest return flow | This code | Ghia et al. |
|---|---|---|
| Horizontal velocity | -0.0205 | about -0.021 |
| Height (grid row `j`) | 30 | about 30 |

This compares one point of the profile, not the whole of it.

### Run it

```bash
gfortran -O3 lbm.f90 stream.f90 -o stream
./stream
```

This runs 10000 time steps.

### Plot the velocity arrows

```
set size ratio -1
plot 'velocity.dat' every 3:3 using 1:2:($3*40):($4*40) with vectors
```

`every 3:3` thins out the arrows, and `40` scales their length so they are visible.

## Requirements

- `gfortran`
- `gnuplot` (only for plotting)
- `ffmpeg` (only for the animation)

## Output files

Both programs write the final velocity field to `velocity.dat`, so each run overwrites the last. Each line holds one cell, with a blank line between rows:

```
i  j  ux  uy
```

The cylinder writes every cell, with zero velocity inside the disc. The cavity writes the fluid cells only. The cylinder's snapshots, `frames/velocity_NNNNN.dat`, use the same format, where `NNNNN` is the time step.

## Settings

All values are in lattice units.

| Setting | Cylinder | Cavity |
|---|---|---|
| Grid (`nx` × `ny`) | 400 × 200 | 64 × 64, including the walls |
| Relaxation time (`tau`) | 0.56 | 0.686 |
| Driving velocity | 0.1 (inflow) | 0.1 (lid) |
| Time steps | 20000 | 10000 |

The cylinder has its centre at (104, 100) and a radius of 10. `D = 20` is used in the calculations.

## How it works

Each cell holds nine values, one for each direction a particle can move (including staying still). Every time step:

1. **Stream:** each value moves to the neighbouring cell in its direction.
2. **Walls:** solid cells send values back the way they came (bounce-back).
3. **Collide:** every fluid cell relaxes towards local equilibrium.

The two cases differ at the boundaries:

- **Cylinder:** the left column is reset to a steady inflow each step, the right column copies its neighbour (outflow), and the top and bottom wrap around. A small patch of fluid behind the disc starts with a sideways velocity, to break the symmetry and start the shedding.
- **Cavity:** all four edges are walls, and the top one adds the push from the moving lid.

## Warm-up exercise

[heat.f90](heat.f90) is a 1D heat equation solver:

```bash
gfortran heat.f90 -o heat
./heat
```
