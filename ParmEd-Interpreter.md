#### Table of Contents
* [Why ParmEd?](#why-parmed?)
* [Using ParmEd](#using-parmed)
    * [Using _parmed_](#using-_parmed_)
    * [Using _xparmed_](#using-_xparmed_)
* [Adjusting van der Waals interactions](#adjusting-van-der-waals-interactions)
* [Setting up for Hamiltonian Replica Exchange Simulations](#setting-up-for-hamiltonian-replica-exchange-simulations)
* [Changing Parameters](#changing-parameters)
    * [Changing Bonds](#changing-bonds)
    * [Changing Angles](#changing-angles)
    * [Changing Dihedrals](#changing-dihedrals)
        * [`addDihedral`](#adddihedral)
* [Changing Implicit Solvent Radii](#changing-implicit-solvent-radii)
* [Generating Stripped Topologies](#generating-stripped-topologies)
* [ParmEd Extensions and Scripts](#parmed-extensions-and-scripts)

***

There are two versions of ParmEd: (1) _parmed_ which provides a text-based environment that operates very similarly to _cpptraj_ and (2) _xparmed_ which is a Tkinter-based GUI version to give a (hopefully) intuitive and point-and-click interface to ParmEd functionality.

#  Why ParmEd?

Topology files are very complex objects, and there's very little 'locality' in the prmtop.  That is, adding a bond is _not_ as easy as just modifying the BOND sections -- you need to adjust the appropriate POINTER variables, the exclusion list, etc.  Amber did not have any programs that allowed you to directly modify topology files.  For instance, if you wanted to change the default implicit solvent radii (`set default PBradii` in LEaP), you actually had to create a whole new topology file using LEaP.

ParmEd addresses this -- it modifies topology files directly, and exposes the data so that you can interact with prmtop files while it takes care of many of the details (like updating pointers, etc.).  The design principle of ParmEd was to get out of your way as much as possible -- you can modify the topology files in ways that are impossible otherwise (except by hand, and I do _not_ suggest that).

While this program gives you a ton of flexibility with topology files, that flexibility comes with a cost.  That is, ParmEd will not prevent you from creating a completely ridiculous and stupid topology file that actually produces (meaningless) numbers.  It is important to know what ParmEd is _actually_ doing so you don't assume it's doing more than it is.

# Using ParmEd

## Using _parmed_

This is the graphical, _cpptraj_-like interface to the ParmEd functionality.  Like _cpptraj_, _parmed_ can be run using the syntax:

```
parmed [<prmtop>] [<script>]
```

If you do not supply a `script` with ParmEd commands, it will read your commands from standard input, just like ptraj.

If you want help at any point, just use the `help [<action>]` command.  If you do not provide an `action`, you get a detailed overview of all available commands.  If you do provide an `action`, you will get a detailed overview of how to use that particular action and what it does.  Shown below is an example:

```
bash$ ./parmed -n
Reading input from STDIN...
> help

Documented commands (type help <topic>):
========================================
EOF               changeLJPair        help         printDetails    setMolecules
HMassRepartition  changeLJSingleType  interpolate  printDihedrals  setOverwrite
OpenMM            changeProtState     listParms    printFlags      shell       
add12_6_4         changeRadii         lmod         printInfo       source      
addAtomicNumber   checkValidity       loadRestrt   printLJMatrix   strip       
addDihedral       combineMolecules    ls           printLJTypes    summary     
addExclusions     defineSolvent       minimize     printPointers   tiMerge     
addLJType         deleteBond          netCharge    quit            writeFrcmod 
addPDB            deleteDihedral      outparm      scale           writeOFF    
cd                deletePDB           parm         scee          
chamber           energy              parmout      scnb          
change            fixTopology         printAngles  setAngle      
changeLJ14Pair    go                  printBonds   setBond       

> help addLJType
addLJType <mask> [radius <new_radius>] [epsilon <new_epsilon>]
          [radius_14 <new_radius14>] [epsilon_14 <new_epsilon14>] [parm <idx>|<name>]

    Turns given mask into a new LJ atom type. It uses the radius and Rmin from
    the first atom type in <mask> if new_radius or new_epsilon aren't provided
    
>
```

You can output a topology file at any time using `outparm prmtop_name`.  There is also a `parmout prmtop_name` command that will execute after every command is read in or when you type `go` (it will _not_ execute if you type `quit`).  My suggestion is to just use `outparm` to print out prmtops when you intend to.  The AmberTools manual has a detailed section about all of the available actions and what they do (and how to use them), so that is a good reference as well.

All command names are case-insensitive (but all arguments provided to these commands are case _sensitive_)

## Using _xparmed_

The GUI version of ParmEd is a simple GUI that just provides every action as a button.  To run it, use the command:

```
xparmed [<prmtop>]
```

Note that _xparmed_ will not take a script.  If you do not provide a _prmtop_, you will get a file selection box to pick one.  If you do provide a _prmtop_, it will automatically be loaded.

After you've loaded a prmtop, you'll get a window that looks like the following:

![xParmEd Window](http://jswails.wdfiles.com/local--files/parmed/xparmed_window.png)

A couple notes about using _xparmed_:

1. There is no `setOverwrite` command, since the file dialogs automatically ask you if you want to overwrite a file.
2. It cannot be scripted -- for scripting purposes use _parmed_

# Adjusting van der Waals interactions

One of the places that ParmEd gives you flexibility that doesn't exist elsewhere is in VDW parameter manipulation.  Thomas Steinbrecher has provided a very helpful document about the VDW equation and how Amber and LEaP implement it.  It is available at <http://ambermd.org/vdwequation.pdf>.

Because Github's markdown syntax makes showing equations difficult, you are referred to my Wikidot page for this reference: <http://jswails.wikidot.com/parmed#toc4>

# Setting up for Hamiltonian Replica Exchange Simulations

ParmEd is also helpful for setting up for H-REMD simulations in many instances.  For instance, if you're looking at a deprotonation event, or disappearing a particular atom, you can create a series of topology files in which the partial charges and VDW parameters for a particular atom (or set of atoms) change according to some alchemical parameter.

To change the charges, use the command

```
change charge <mask> <charge>
```

This will change the charge of every atom in `mask` to `charge`

You can also slowly disappear the VDW radius if desired by creating a new type with a shallower well and shorter distance using ``addLJType <radius> <epsilon>``.

# Changing Parameters

ParmEd gives users the flexibility to directly manipulate internal potential parameters (e.g., bond, angle, and dihedral parameters).

## Changing Bonds

Bonds can be created or changed using `setBond`.  If the bond does not exist, it will be created with the given force constant and equilibrium distance.  If it does exist, the force constant and equilibrium distance will be changed.  Only the bond specified will be changed -- it will _not_ change the bond type of bonds that share the same type.  It will create a new bond type if necessary for that bond.

Note: If you _add_ a bond using `setBond`, it will NOT add any angle or dihedral parameters for the angles/dihedrals that may have been created by your bond.  You will have to add those yourself if you want them.  The exclusion list is automatically updated so these atoms will be excluded from interacting with each other in non-bonded interactions.

## Changing Angles

Angles can be created or changed using `setAngle`.  If the angle does not exist, it will be created with the given force constant and equilibrium angle.  If it does exist, the force constant and equilibrium angle will be changed.  Only the angle specified will be changed -- it will _not_ change the angle type of angles that share the same type.  It will create a new angle type if necessary for that angle.


Note: If you _add_ an angle using `setAngle`, it will NOT add any bond or dihedral parameters for the bonds/dihedrals that may have been created by your angle.  You will have to add those yourself if you want them.  The exclusion list is automatically updated so these atoms will be excluded from interacting with each other in non-bonded interactions.

## Changing Dihedrals

Changing dihedrals is more difficult than changing bonds and angles, since dihedrals can be composed of multiple Fourier terms.  As a result, "changing" an existing dihedral is ambiguous (do you change one term? all of them? get rid of all and replace it with your new term(s)?)

As a result, there is no `setDihedral` like there is a `setAngle` and `setBond`.  There are 2 other commands instead, which you will have to combine in order to effect a _change_ in a given dihedral parameter:

### `addDihedral`

This adds a dihedral.  You can add an improper dihedral, or any number of terms to a multiterm dihedral.

When adding a multiterm dihedral, make sure the _last_ term in that dihedral is a `normal` type (the rest must be `multiterm`).  This affects how the 1-4 nonbonded interactions are calculated.  They are calculated only for `normal`-type dihedrals -- since you don't want to calculate them multiple times for a dihedral that has multiple terms (so it's only calculated for the 'last' term).  Note, if you are adding a dihedral to a ring system, check to see if the 1-4 interactions should be calculated.  If not, make this a `multiterm` dihedral.  If you are unsure, _don't use this function_-- let LEaP do it.

Note, you also have to supply a 1-4 EEL scaling factor (SCEE) and 1-4 VDW scaling factor (SCNB).  This is the value by which the EEL and VDW interactions between the 2 ends of a dihedral are divided.  By default, SCEE=1.2 for Amber force fields (1.0 for GLYCAM) and SCNB=2.0 for Amber force fields (1.0 for GLYCAM).

###`deleteDihedral`

This will remove all dihedral terms between the specified atoms.

# Changing Implicit Solvent Radii

Finally!  If you're doing MM/PBSA analysis or something, or you just want to switch GB models, and you need a new set of implicit solvent radii for it, you don't have to go through LEaP anymore!  You can change it directly using `changeRadii <radius_set>` where `radius_set` is any of the radius sets you can set in LEaP (e.g., `mbondi`, `mbondi2`, `amber6`, `mbondi3`, and `bondi`)

# Generating Stripped Topologies

You can strip a set of atoms from your topology files as well.  It will print out a new topology file with all of the remaining parameters (although they will be reordered, so "diffing" a stripped topology with the original won't provide helpful output).

You can strip atoms that are involved in bonds with atoms that aren't stripped -- those bonds will simply be deleted (same with Angles and Dihedrals).  Use the `strip` command to access this functionality.

# ParmEd Extensions and Scripts

I have tried to make ParmEd easily extendable and more useful in three ways:

1.  I have exposed a ParmEd API in Python so you can write your own Python scripts and use the ParmEd machinery that is already present.
2.  `parmed` has a built-in Python interpreter so you can perform tasks that ParmEd does not explicitly support. **WARNING:** Make sure you trust the source of any script you try to run with the `-e` flag, since it can run arbitrary code. Better would be to understand what it is doing at every line so you can be confident it will not cause problems.
3.  There is a `source` command that will load a ParmEd script and execute every command inside it. This is useful for creating "actions" that can be performed as a combination of existing actions.