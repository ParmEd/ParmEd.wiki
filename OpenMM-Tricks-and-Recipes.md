#### Table of Contents
* [Fixing atomic positions](#fixing-atomic-positions)
    * [Positional restraints](#positional-restraints)
    * [Particle constraints](#particle-constraints)
* [Simulating at Constant Pressure](#simulating-at-constant-pressure)
    * [Isotropic pressure coupling](#isotropic-pressure-coupling)
    * [Anisotropic pressure coupling](#anisotropic-pressure-coupling)
* [Restarting long simulations](#restarting-long-simulations)
    * [Using Checkpoint Files](#using-checkpoint-files)
        * [Creating checkpoints](#creating-checkpoints)
        * [Using checkpoints](#using-checkpoints)
    * [Using Restart Files](#using-restart-files)
        * [Restarts in AMBER](#restarts-in-amber)

***

This page is dedicated to sharing quick little tricks and recipes that people have figured out and implemented using OpenMM.  Please feel free to add new recipes or improve existing ones.  You are free to copy and reproduce any information you find here (and must be OK with others doing that to any material that you add).

The recipes here typically start from one of the example scripts described [here for CHARMM files](http://parmed.github.io/ParmEd/html/omm_charmm.html) or [here for AMBER files](http://parmed.github.io.ParmEd/html/omm_amber.html) and they should be written for people familiar with these examples.

# Fixing atomic positions

It's frequently advantageous (and sometimes necessary) to fix your system in space while relaxing the starting configuration to remove bad contacts and steric clashes.  Some systems are also very sensitive to the solvent and ion atmosphere in the first few solvation shells, so you often have to prevent the structure from moving too far from its original configuration before this distribution has stabilized.

To this end, you often want to fix atom positions of the entire system except the solvent or perhaps just the heavy atoms or backbone atoms.  There are two ways of doing this, both presented in different sections below.  The first way is to impose a quadratic restraint on the position of each atom to a fixed reference structure.  The second is to constrain each particle so that it cannot move at all.

I (Jason) prefer restraints, since then the protein is held quite rigid but is still permitted to resolve severe clashes.

## Positional restraints

This is done in OpenMM by using a `CustomExternalForce` object and adding it to the `System` object following the call to `createSystem`.

The following chunk of Python code can be inserted into the sample OpenMM scripts [shown here](http://parmed.github.io.ParmEd/examples/amber/index.html) following the call to `createSystem` and will implement positional restraints on all atoms named CA, C, or N (protein backbone).  Note in this example, we assume that `parm` is the `Structure` instance instantiated at the beginning of the script.

```Python
force = mm.CustomExternalForce("k*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
force.addGlobalParameter("k", 5.0*kilocalories_per_mole/angstroms**2)
force.addPerParticleParameter("x0")
force.addPerParticleParameter("y0")
force.addPerParticleParameter("z0")
for i, atom_crd in enumerate(parm.positions):
    if parm.atoms[i].name in ('CA', 'C', 'N'):
        force.addParticle(i, atom_crd.value_in_unit(u.nanometers))
system.addForce(force)
```

## Particle constraints

OpenMM adopts the convention that any particle with a mass of 0 will be constrained (virtual sites or lone pairs are updated with respect to their frame each time step, but particles with a mass of 0 are not).  One complication this approach introduces is that the density is reported as the total mass divided by the volume if `density=True` is requested in the `StateDataReporter` classes.  If you set a bunch of particles to have a mass of 0, the mass used in the density calculation will be wrong.  As a result, `StateDataReporter` classes take an argument `systemMass` to allow you to pass the correct mass.  Therefore, before we set the masses to 0 we should compute the total system mass so we can use it as an argument to the `StateDataReporter` if so desired.

The following example code should be inserted after the call to `createSystem` in the given examples.  In this case, we will constrain all atoms that are _not_ solvent (and I will assume that we have only added sodium and chloride ions).  This code chunk assumes you are using AMBER files and that the `Structure` subclass has been instantiated with the name `parm`.

```Python
# First compute the system mass
total_mass = sum(parm.parm_data['MASS']) * u.dalton
for i, atom in enumerate(parm.atoms):
    if atom.residue.name in ('WAT', 'HOH'):
        continue # Skip these atoms
    if atom.name in ('Cl-', 'Na+'):
        continue
    system.setParticleMass(i, 0*u.dalton)
```

```Python
sim.reporters.append(
        StateDataReporter(sys.stdout, 100, step=True, potentialEnergy=True,
                          kineticEnergy=True, temperature=True,
                          volume=True, density=True, systemMass=total_mass)
)
```

Note, an example of atom selections using atom names was given in the previous section and can be applied to particle constraints if desired.

# Simulating at Constant Pressure

You often want to run a simulation in which the pressure is kept constant (which means the volume is allowed to fluctuate).  This is required in most workflows at least in the beginning in order to arrive at a stable, correct density.

OpenMM never computes the virial which is necessary to compute a pressure tensor by the Clausius virial theorem.  As such, barostats that rely on the virial cannot be implemented (such as the Berendsen barostat, Langevin piston, etc.).  OpenMM _does_ have a Monte Carlo barostat, which uses trial volume changes and a Metropolis-based acceptance criteria to allow volume fluctuations.  This barostat does not require the virial, yet still rigorously samples from the NpT ensemble.  A more complete description of this barostat can be found in Allen & Tildesley, chapter 4 section 5.

The following sections will describe how to apply an appropriate barostat for your simulations.

## Isotropic pressure coupling

This approach is commonly used for isotropic systems (such as a free protein or nucleic acid in solution).  The most common _an_isotropic system is one with a lipid membrane (see below).

To add an isotropic-scaling barostat starting from one of the examples using Amber or CHARMM files, the following piece of code can be added _after_ the call to `createSystem` (and assumes `simtk.openmm` was imported as `mm`, as is the case in all of the example scripts):

```Python
barostat = mm.MonteCarloBarostat(1.0*u.bar, 300.0*u.kelvin, 25)
system.addForce(barostat)
```

This code sample sets the barostat to attempt volume changes every 25 steps. The temperature is used in the Monte Carlo exchange probability calculation, but the barostat does *NOT* act as a thermostat.  If you use a barostat, you _must_ also use some type of temperature control like the `LangevinIntegrator` or `AndersenThermostat`.  The target temperature given to the integrator or thermostat should match the temperature you gave to the barostat, but none of this is explicitly checked by OpenMM.

## Anisotropic pressure coupling

Please familiarize yourself with the isotropic pressure scaling section above.  All that is presented here is the new code sample.

When your system is anisotropic -- like a solid surface or a lipid bilayer -- you need to use anisotropic pressure scaling instead of isotropic pressure scaling.  The code sample for an anisotropic barostat is shown below:

```Python
barostat = mm.AniosotropicMonteCarloBarostat(
                    1.0*u.bar, 300.0*u.kelvin, scaleX=True,
                    scaleY=True, scaleZ=True, frequency=25
)
system.addForce(barostat)
```

There are extra arguments that specify whether the volume is allowed to change in each dimension.  The other arguments are the same as those for `MonteCarloBarostat`

# Restarting long simulations

Very often we want to run a simulation that is too long to run in a single process.  In this case, we would like a mechanism that would allow us to _save_ our current progress so we can restart from the same conformation in another program.

There are two ways of performing this feat in general:

1. Checkpoints
2. Restart files

While they can sometimes accomplish the same thing, checkpoints and restart files are fundamentally different. Which one you should use depends on what you want to do.

Checkpoints are basically snapshots of your _entire_ current simulation as-is, including the context state parameters (e.g., temperature and pressure), particle positions and velocities, platform, precision model, etc.  In general, you cannot use a checkpoint generated by one version of OpenMM with another version of OpenMM.  In fact, you cannot even use a checkpoint generated by one _platform_ with a simulation you want to run on another platform.

Restart files, on the other hand, are just files with the particle positions, velocities, and periodic box vectors that can be used to supply the initial conditions for a new MD simulation.  They do not require a specific version of software, nor do they depend on which platform they were created.  While they are more portable and less error-prone, they also do not store as much information.

Checkpoint files are as close as you can come to a _true_ restart such that the trajectory generated by 2 simulations is truly equal to a trajectory that would have been generated by 1 simulation.  However, because OpenMM is not deterministic and any system with 3 or more particles governed by classical mechanics are chaotic, there is little practical difference between a calculation broken up with checkpoints and those broken up with restart files.  The following sections show how you can use checkpoint files or restart files to break up long simulations into smaller "chunks."

## Using Checkpoint Files

There are two things to know about using checkpoint files: creating them and loading them.

### Creating checkpoints

At the end of a simulation you wish to continue, you have to create a checkpoint file.  Use the explicit solvent example from either [the CHARMM examples](http://parmed.github.io/ParmEd/html/omm_charmm.html) or [the AMBER examples](http://parmed.github.io/ParmEd/html/omm_amber.html). At the bottom of the script, you would add the following lines:

```Python
with open('my_checkpoint.chk', 'wb') as f:
    f.write(sim.context.createCheckpoint())
```

This is it!  Your new file `my_checkpoint.chk` now contains an OpenMM checkpoint.  It is a binary blob of data, though, so don't try to read it with a text editor.

### Using checkpoints

Now let's use `my_checkpoint.chk` in a new simulation.  Let's start with your favorite example from the [AMBER](http://parmed.github.io/ParmEd/html/omm_amber.html) or [CHARMM](http://parmed.github.io/ParmEd/html/omm_charmm.html) example pages.

We'll start with the CHARMM example in explicit solvent:

```Python
#!/usr/bin/env python
from __future__ import division, print_function

import sys

# OpenMM Imports
import simtk.unit as u
import simtk.openmm as mm
import simtk.openmm.app as app

# ParmEd Imports
from parmed.charmm import CharmmPsfFile, CharmmCrdFile
from parmed.charmm.parameters import CharmmParameterSet
from parmed.openmm.reporters import StateDataReporter

# Load the CHARMM files
print('Loading CHARMM files...')
params = CharmmParameterSet('toppar/par_all36_prot.prm',
                            'toppar/toppar_water_ions.str')
ala2_solv = CharmmPsfFile('ala2_charmmgui.psf')
ala2_crds = CharmmCrdFile('ala2_charmmgui.crd')

# Create the OpenMM system
print('Creating OpenMM System')
system = ala2_solv.createSystem(params, nonbondedMethod=app.PME,
                                nonbondedCutoff=12.0*u.angstroms,
                                constraints=app.HBonds,
                                switchDistance=10.0*u.angstroms,
)

# Create the integrator to do Langevin dynamics
integrator = mm.LangevinIntegrator(
                        300*u.kelvin,       # Temperature of heat bath
                        1.0/u.picoseconds,  # Friction coefficient
                        2.0*u.femtoseconds, # Time step
)

# Define the platform to use; CUDA, OpenCL, CPU, or Reference. Or do not specify
# the platform to use the default (fastest) platform
platform = mm.Platform.getPlatformByName('CUDA')
prop = dict(CudaPrecision='mixed') # Use mixed single/double precision

# Create the Simulation object
sim = app.Simulation(ala2_solv.topology, system, integrator, platform, prop)

# Set the particle positions
sim.context.setPositions(ala2_crds.positions)

# Load the checkpoint
with open('my_checkpoint.chk', 'rb') as f:
    sim.context.loadCheckpoint(f.read())

# Set up the reporters to report energies and coordinates every 100 steps
sim.reporters.append(
        StateDataReporter(sys.stdout, 100, step=True, potentialEnergy=True,
                          kineticEnergy=True, temperature=True,
                          volume=True, density=True)
)
sim.reporters.append(app.DCDReporter('ala2_solv.dcd', 100))

# Run dynamics
print('Running dynamics')
sim.step(10000)
```

Most of this script is the same as the original example.  A few marked differences: we no longer have to figure out the box dimensions -- that is stored in the checkpoint!  Note that you still have to set the positions in the context (otherwise the integrator will throw an error).  Just be sure to load the checkpoint _after_ you set the positions.  Finally, notice that we have gotten rid of our minimization step.

And that's all!

## Using Restart Files

Restart files should be familiar to Amber and CHARMM users.  For Amber users, restart files use the same format as input coordinate files.  CHARMM users, on the other hand, have a _different_ format for their restart files which more resembles the checkpoint files described above.

The OpenMM functionality in ParmEd supports reading both CHARMM and Amber-style restart files, but can only _write_ using the Amber formats (NetCDF or ASCII).  I developed a simple OpenMM-based format for CHARMM users.  The following sections will demonstrate restart file use for Amber and CHARMM simulations.

### Restarts in AMBER

Amber users should be familiar with their simulations in _sander_ or _pmemd_ writing out restart files periodically throughout a simulation.  You can use the ``RestartReporter`` in the ``parmed.openmm.reporters`` module.  To add a `RestartReporter`, the following lines may be added to one of the Amber examples (don't forget to import ``RestartReporter`` from `parmed.openmm.reporters` at the top of the script!):

```Python
restrt = RestartReporter('my_restart.rst7', 10000, parm.ptr('natom'), uses_pbc=True)
sim.reporters.append(restrt)
```

In this example we assume that periodic boundary conditions are used (if your simulation uses implicit solvent, make sure you change `uses_pbc` accordingly).  We then add this to the list of reporters for our `Simulation` object. (You can also add the `netcdf=True` command to write a full-double precision restart file in the NetCDF format -- these files can be read natively by `AmberParm` and the format is automatically detected).

Another little trick: if the report interval (10000 in the example above) is not a multiple of the number of MD steps you are doing, you can add the following code at the end of your program to ensure that a restart file is written out with the final positions and velocities (this is why we assigned the `RestartReporter` to a variable before adding it to the `Simulation`!).

```Python
state = sim.context.getState(getPositions=True, getVelocities=True, enforcePeriodicBox=True)
restrt.report(sim, state)
```

Note on the above: `enforcePeriodicBox` should be set to `False` if you are not using periodic boundary conditions.

To _use_ a restart file, just use the restart file name you generated in the `AmberParm` declaration at the top of the script and make sure you add the line

```Python
sim.context.setVelocities(parm.velocities[0] * u.angstrom/u.picosecond)
```

at the same time you set the positions as well.  Note that if your system has periodic boundary conditions, you should also set the box vectors from those in the restart file. You can do that like so:

```Python
sim.context.setPeriodicBoxVectors(*parm.box_vectors)
```