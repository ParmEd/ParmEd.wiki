#### Table of Contents
* [Fixing atomic positions](#fixing-atomic-positions)
    * [Positional restraints](#positional-restraints)
    * [Particle constraints](#particle-constraints)
* [First compute the system mass](#first-compute-the-system-mass)
* [First compute the system mass](#first-compute-the-system-mass)
* [Simulating at Constant Pressure](#simulating-at-constant-pressure)
    * [Isotropic pressure coupling](#isotropic-pressure-coupling)
    * [Anisotropic pressure coupling](#anisotropic-pressure-coupling)

***

This page is dedicated to sharing quick little tricks and recipes that people have figured out and implemented using OpenMM.  Please feel free to add new recipes or improve existing ones.  You are free to copy and reproduce any information you find here (and must be OK with others doing that to any material that you add).

The recipes here typically start from one of the example scripts described [here for CHARMM files](http://swails.github.io/ParmEd/examples/charmm/index.html) or [here for AMBER files](http://swails.github.io.ParmEd/examples/amber/index.html) and they should be written for people familiar with these examples.

# Fixing atomic positions

It's frequently advantageous (and sometimes necessary) to fix your system in space while relaxing the starting configuration to remove bad contacts and steric clashes.  Some systems are also very sensitive to the solvent and ion atmosphere in the first few solvation shells, so you often have to prevent the structure from moving too far from its original configuration before this distribution has stabilized.

To this end, you often want to fix atom positions of the entire system except the solvent or perhaps just the heavy atoms or backbone atoms.  There are two ways of doing this, both presented in different sections below.  The first way is to impose a quadratic restraint on the position of each atom to a fixed reference structure.  The second is to constrain each particle so that it cannot move at all.

I (Jason) prefer restraints, since then the protein is held quite rigid but is still permitted to resolve severe clashes.

## Positional restraints

This is done in OpenMM by using a `CustomExternalForce` object and adding it to the `System` object following the call to `createSystem`.

The following chunk of Python code can be inserted into the sample Amber scripts [shown here](http://swails.github.io.ParmEd/examples/amber/index.html) following the call to `createSystem` and will implement positional restraints on all atoms named CA, C, or N (protein backbone).  Note in this example, we assume that `parm` is the `AmberParm` instance instantiated at the beginning of the script.

```Python
force = mm.CustomExternalForce("k*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
force.addGlobalParameter("k", 5.0)
force.addPerParticleParameter("x0")
force.addPerParticleParameter("y0")
force.addPerParticleParameter("z0")
for i, atom_crd in enumerate(parm.positions):
    if parm.atom_list[i].atname in ('CA', 'C', 'N'):
        force.addParticle(i, atom_crd.value_in_unit(u.nanometers))
system.addForce(force)
```

For CHARMM systems, detecting the atom name is slightly different, and the `parm` object (instantiated from `CharmmPsfFile`) does not contain positions -- you must have used a separate object like `CharmmCrdFile`, `CharmmRstFile`, or `PDBFile` to load coordinates.  This example assumes that file was assigned to the variable name `coords` and `simtk.openmm` is imported as `mm` (as is true in all of the example scripts).

```Python
force = mm.CustomExternalForce("k*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
force.addGlobalParameter("k", 5.0)
force.addPerParticleParameter("x0")
force.addPerParticleParameter("y0")
force.addPerParticleParameter("z0")
for i, atom_crd in enumerate(coords.positions):
    if parm.atom_list[i].name in ('CA', 'C', 'N'):
        force.addParticle(i, atom_crd.value_in_unit(u.nanometers))
system.addForce(force)
```

An example showing atom selection based on residue names is given in the next section and can be applied to the above code samples if desired.

## Particle constraints

OpenMM adopts the convention that any particle with a mass of 0 will be constrained (virtual sites or lone pairs are updated with respect to their frame each time step, but particles with a mass of 0 are not).  One complication this approach introduces is that the density is reported as the total mass divided by the volume if `density=True` is requested in the `StateDataReporter` classes.  If you set a bunch of particles to have a mass of 0, this mass will be wrong.  As a result, `StateDataReporter` classes take an argument `systemMass` to allow you to pass the correct mass.  Therefore, before we set the masses to 0 we should compute the total system mass so we can use it as an argument to the `StateDataReporter` if so desired.

The following example code should be inserted after the call to `createSystem` in the given examples.  In this case, we will constrain all atoms that are _not_ solvent (and I will assume that we have only added sodium and chloride ions).  This code chunk assumes you are using AMBER files and that the `AmberParm` class has been instantiated with the name `parm`.

```Python
# First compute the system mass
total_mass = sum(parm.parm_data['MASS']) * u.dalton
for i, atom in enumerate(parm.atom_list):
    if atom.residue.resname in ('WAT', 'HOH'):
        continue # Skip these atoms
    if atom.atname in ('Cl-', 'Na+'):
        continue
    system.setParticleMass(i, 0*u.dalton)
```

For CHARMM files (where `parm` was instantiated via `CharmmPsfFile`), the code would look like this:

```Python
# First compute the system mass
total_mass = sum([a.mass for a in parm.atom_list]) * u.dalton
for i, atom in enumerate(parm.atom_list):
    if atom.residue.resname in ('WAT', 'HOH'):
        continue # Skip these atoms
    if atom.name in ('SOD', 'CLA'):
        continue
    system.setParticleMass(i, 0*u.dalton)
```

At the end of your script where you start adding reporters, if you request the density be added the code should look something like this (where `AmberStateDataReporter` may be `AKMAStateDataReporter` or just `StateDataReporter`, depending on what reporter you're using and how you imported it):

```Python
sim.reporters.append(
        AmberStateDataReporter(sys.stdout, 100, step=True, potentialEnergy=True,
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
