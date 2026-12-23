# Dark matter halos in equilibrium: cusps and cores

This page explains how to build an isolated spherical halo with DICED that keeps its initial density profile, whether it has a central cusp or a core. Everything here is on the `eddington` branch.

## Density profile

`model 21` is the Zhao (α, β, γ) profile:

$$\rho(r) = \frac{\rho_s}{(r/r_s)^{\gamma}\,\left[1 + (r/r_s)^{\alpha}\right]^{(\beta-\gamma)/\alpha}}$$

- γ is the inner slope: 0 is a core, 1 is a cusp.
- β is the outer slope.
- α sets how sharp the transition between the two is.

NFW is (1, 3, 1). The core used below is (1, 3, 0). A smooth cut at radius `cut` keeps the total mass finite.

## Velocities

DICE computes the velocity dispersion from the Jeans equation and draws velocities from a Gaussian with that dispersion. The true velocity distribution of a halo is not Gaussian, so the halo is not in equilibrium and its profile changes ([Kazantzidis et al. 2004](https://arxiv.org/abs/astro-ph/0309517)).

DICED computes the isotropic distribution function from the density and the potential, using Eddington's formula,

$$f(E) = \frac{1}{\sqrt{8}\,\pi^2} \int_0^{E} \frac{d^2\rho}{d\psi^2}\,\frac{d\psi}{\sqrt{E-\psi}}$$

and draws the velocities from it. This is an equilibrium of the spherical halo. It is the default for spherical dark matter and stellar components with `jeans_dim 1`.

## Install

Requirements: a C compiler, CMake, GSL and FFTW3.

```bash
git clone -b eddington https://github.com/luturonunca/DICED.git
cd DICED && mkdir build && cd build
cmake .. -DCMAKE_C_FLAGS=-fcommon -DENABLE_THREADS=ON
make
```

`-fcommon` is needed with GCC 10 or later.

## Build a cusp and a core

```bash
cd ../example
../build/bin/dice dice_dm_cusp.config    # (1,3,1)
../build/bin/dice dice_dm_core.config    # (1,3,0)
```

Each command writes a Gadget-2 file with 10⁵ particles. Both halos have M200 = 10¹¹ M☉ and concentration 10. The two parameter files differ only in `gamma_struct1`. The relevant lines are:

```
model1            21      # Zhao profile
alpha_struct1     1.0
beta_struct1      3.0
gamma_struct1     0.0     # 1.0 for the cusp
concentration1    10.0
radius_nfw1       -1.0    # M200 is the mass of this profile inside R200
cut1              200.0   # density cut [kpc]
sigma_cut1        0.2     # width of the cut, relative to cut1
eddington1        1       # 1: f(E) (default), 0: Gaussian
```

The number at the end of each name is the component number.

## Test

![Density profiles of a cusp and a core at 0 and 1 Gyr](dark_matter_halos.png)

Halos of 10⁶ particles were built twice, with the same positions and either f(E) or Gaussian velocities. The particles were then moved for 1 Gyr in the fixed potential of their own halo. Top: density at the start and after 1 Gyr for f(E). Bottom: density after 1 Gyr relative to the start. Error bars are counting noise.

- **f(E):** beyond 1 kpc, both profiles stay within 5% of the start, consistent with the noise.
- **Gaussian, core:** the density drops by 20 to 27% between 1 and 2 kpc and rises by up to 8% at 10 to 30 kpc.
- **Gaussian, cusp:** the density changes by up to 5% between 1 and 50 kpc, and drops by 8% at 50 to 80 kpc.

This tests the velocities only. It is not an N-body run: the potential does not respond, and there is no softening or two-body relaxation. In a simulation, expect the profile to change below the force resolution.

## When f(E) does not exist

Not every profile has an isotropic equilibrium. If f(E) is negative at some energy, DICED stops and says where:

- **Near the cut** (low binding energy): the cut is too sharp. Raise `sigma_cut`. The core above fails with DICE's default of 0.05 and works with 0.2.
- **In the centre** (high binding energy): the transition is too sharp for such a shallow centre. Lower α or raise γ.

With the settings above, these (α, β, γ) work: (1,3,0), (1,3,0.5), (1,3,1), (1,3,1.5), (1,4,1), (1.5,3,0.5), (2,3,0), (2,3,1) and (2,4,0). (4,3,0) fails in the centre.

If f(E) is positive but decreases with binding energy somewhere, DICED writes the file and prints a warning: the halo is in equilibrium, but it may be unstable ([Dattathri et al. 2025](https://arxiv.org/abs/2505.23905)).

## Run it in RAMSES

Compile with the DICE patch (`patch/init/dice`) and add to the namelist:

```
&INIT_PARAMS
filetype='dice'
initfile(1)='.'
/
&DICE_PARAMS
ic_file='dice_dm_core.g2'
ic_format='Gadget2'
ic_center=0.0,0.0,0.0
/
```

## References

- DICE: [Perret et al. 2014](https://arxiv.org/abs/1307.7130), [ASCL 1607.002](https://ascl.net/1607.002). Please cite it if you use DICED.
- The f(E) sampling is ported from nbopy: [Errani & Peñarrubia 2020](https://arxiv.org/abs/1906.01642).
