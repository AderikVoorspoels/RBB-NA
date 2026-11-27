# RBB-NA
Rigid-Base-Biassing-for-Nucleic-Acids

RBB-NA is a tool for the real time analysis and control of Rigid Base parameters during simulation
It is developped to work during Gromacs simulation as a part of plumed

Instalation is in priciple as straight forward as copying the source code of RBB-NA to the colvar folder of your plumed instalation
and subsequently recompiling and installing plumed

The code comes in two forms: RBB-NA and RBB-NAnoder the first being the main version which can both analyze and control nucleic acids in real time
while the second is a lighter version that has only the ability to analyze in real time. 

Some Examples are included to illustrate the used syntax. Note that these might require some computation time (depening on the hardware).

## Selecting the bases

The preferred input selects bases by residue. It needs a `MOLINFO` structure with the atom order of the simulation, for example `gmx editconf -f em.tpr -o reference.pdb`. Atoms are then found by name, so the input does not depend on the force field's atom order, and base types are read from the residue names (DNA and RNA).

```
MOLINFO STRUCTURE=reference.pdb
bp: RBBNA PAIR=A5,B20 FITTED                       # a base pair: base on strand I, its partner
st: RBBNA STEP=A5,B20,A6,B19 FITTED                # a step: base 1, partner, base 2 (next on the strand of base 1), partner
dx: RBBNA STRAND1=A1-A12 STRAND2=B13-B24 FITTED    # a duplex, both strands 5'->3'
```

Residues are written as `5`, `A5` or `A_5` (chain A, residue 5). In `STRAND1`/`STRAND2`, base i of strand I pairs with base N+1-i of strand II.

Without `FITTED`, the frame of every base is built from its C1', N9/N1 and C4/C2 atoms, looked up by name. This is the route for modified bases: a residue with an N9 atom is treated as a purine, and `BASEATOMSn=residue,name1,name2,name3` gives other atoms for one base, e.g. `BASEATOMS1=A5,C1',N9,C8`.

The original input (`BASE1`..`BASE4` with `TYPE1`..`TYPE4`, or `ENDS` with `SEQUENCE` and `RNA`) still works. It selects atoms by serial number and finds the remaining base atoms by fixed offsets from C1', which assumes the AMBER/GROMACS atom order. When a `MOLINFO` is present, those atoms are checked against their expected names and a warning is printed if they don't match.

Installing copies `rbbNA.cpp`, `rbbNAnoder.cpp` and `rbbNAInput.h` into `src/colvar` of the PLUMED source (see `install`).
