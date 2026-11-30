# RBB-NA
Rigid Base Biasing for Nucleic Acids

RBB-NA computes the rigid base parameters of double-stranded DNA and RNA (buckle, propeller, opening, shear, stretch, stagger, tilt, roll, twist, shift, slide, rise) as PLUMED collective variables. They can be analysed during a simulation, or afterwards with `plumed driver`, and biased with any PLUMED bias.

It provides two actions: `RBBNA`, which computes the parameters with their derivatives and is needed for biasing, and `RBBNANODER`, a lighter version for analysis only.

The full documentation is the [user guide](docs/user-guide.md), also available as a PDF: [RBB_NA_User_Instructions.pdf](RBB_NA_User_Instructions.pdf).

## Installation

Copy the sources into the PLUMED source tree, then build and install PLUMED as usual:

```
./install -p=/path/to/plumed
```

This copies `rbbNA.cpp`, `rbbNAnoder.cpp` and `rbbNAInput.h` into `src/colvar`. Tested with PLUMED 2.9.2.

## Quick start

```
MOLINFO STRUCTURE=reference.pdb                    # same atoms and order as the simulation
dx: RBBNA STRAND1=A1-A12 STRAND2=B13-B24 FITTED    # a duplex, both strands 5'->3'
bias: RESTRAINT ARG=dx.roll5 KAPPA=500 AT=0.1      # restrain the roll of step 5
PRINT ARG=dx.roll5,dx.twist5 FILE=colvar STRIDE=100
```

Bases are selected by residue and their atoms are found by name, so DNA and RNA in any force field work the same way. A single pair or step is selected with `PAIR` or `STEP`. Modified bases work without `FITTED`. The input of earlier versions (atom numbers with `BASEn`/`ENDS`) is still accepted. See the user guide for all of this.

## Examples

The `examples` directory has four GROMACS examples on the Drew-Dickerson dodecamer (start with `examples/StartHere.txt`), and an analysis of yeast tRNA-Phe with modified bases (`examples/tRNA_Analysis`).

## Citation

Voorspoels, A., Vreede, J., and Carlon, E. (2023) Rigid base biasing in molecular dynamics enables enhanced sampling of DNA conformations. *J. Chem. Theory Comput.* 19, 902-909.

```bibtex
@article{voorspoels2023rigid,
  title={Rigid base biasing in molecular dynamics enables enhanced sampling of DNA conformations},
  author={Voorspoels, Aderik and Vreede, Jocelyne and Carlon, Enrico},
  journal={Journal of Chemical Theory and Computation},
  volume={19},
  number={3},
  pages={902--909},
  year={2023}
}
```
