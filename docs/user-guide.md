# Introduction

RBB-NA (Rigid Base Biasing for Nucleic Acids) computes the rigid base parameters of double-stranded DNA and RNA as PLUMED collective variables [1]. These are the six base pair parameters (buckle, propeller, opening, shear, stretch, stagger) and the six base pair step parameters (tilt, roll, twist, shift, slide, rise) [2]. They are computed on the fly during a simulation, or afterwards on a trajectory with `plumed driver`. With their derivatives, the parameters can be biased with any PLUMED bias, for example to restrain or pull a single roll angle.

The calculation reimplements the Curves+ algorithm [3], with optional McLachlan fitting of ideal base geometries [4], inside PLUMED [5]. It has been used with GROMACS [6]. The method is described in [1]; please cite it, together with the other references that apply to your work.

RBB-NA provides two actions:

- `RBBNA` computes the parameters and their derivatives. Use it whenever a parameter is biased.
- `RBBNANODER` computes only the parameters. It is faster and meant for analysis. Its parameters cannot be biased.

Both take the same input.

# Installation

RBB-NA is compiled into PLUMED. It has been tested with PLUMED 2.9.2.

1. Get the PLUMED source code and the RBB-NA repository.
2. Copy the RBB-NA sources into PLUMED. From the RBB-NA directory:

   ```
   ./install -p=/path/to/plumed
   ```

   This copies `rbbNA.cpp`, `rbbNAnoder.cpp` and `rbbNAInput.h` into `src/colvar` of the PLUMED source. All three files are needed. Adding `-i=/install/prefix` also configures, builds and installs PLUMED with that prefix.
3. Configure, build and install PLUMED as usual (if not done by the script), and patch your MD engine as described in the PLUMED documentation.

To check the installation, run `plumed manual --action RBBNA`.

# Rigid base parameters

![The rigid base parameters. Top two rows: base pair parameters, translations $d$ and rotations $\omega$. Bottom two rows: base pair step parameters, translations $D$ and rotations $\Omega$.](figures/rigid_base_parameters.png)

Every base is treated as a rigid body with its own reference frame. The relative position and orientation of the two bases of a pair give the six base pair parameters. The relative position and orientation of two consecutive base pairs give the six base pair step parameters:

| | translations (nm) | rotations (rad) |
|---|---|---|
| base pair | shear, stretch, stagger ($d_1, d_2, d_3$) | buckle, propeller, opening ($\omega_1, \omega_2, \omega_3$) |
| base pair step | shift, slide, rise ($D_1, D_2, D_3$) | tilt, roll, twist ($\Omega_1, \Omega_2, \Omega_3$) |

Translations are in nm and rotations in radians (PLUMED's default units).

**Base frames.** The frame of a base is built from three atoms: C1', the glycosidic nitrogen (N9 in purines, N1 in pyrimidines) and the ring atom next to it (C4 in purines, C2 in pyrimidines). These atoms fix the base plane, the frame axes and a reference point on the base. The frames of strand II bases are turned over, so that the frames of paired bases point the same way.

**Pair and step parameters.** The rotation that takes one frame to the other is written as a rotation vector (axis times angle). The rotation parameters are its components in the mid-frame, the frame halfway between the two. The translation parameters are the components, in the same mid-frame, of the vector between the reference points. The base pair frames are the mid-frames of the pairs; the step parameters are computed from consecutive base pair frames in the same way. The signs follow the Curves+ convention [3, 7], with the base on strand I as the first base of each pair.

**FITTED.** With `FITTED`, the ideal geometry of the base is fitted to all its ring atoms [4] and the three frame atoms are taken from the fitted base. This removes most of the noise from the fast in-plane vibrations of the ring. Fitting needs the standard base geometries, so it only works for A, C, G, T and U. Without `FITTED`, the frame comes directly from the three atoms; this works for any base, including modified ones.

The choice also matters for biasing. The forces of a bias are spread over the atoms that define the frame of each base, treated as a rigid body: all ring atoms with `FITTED`, only the three frame atoms without.

# Selecting the bases

## The reference structure

Bases are selected by residue. RBB-NA looks up their atoms by name in a structure given with PLUMED's `MOLINFO` action. This structure must have the same atoms, in the same order, as the simulation. With GROMACS, write it from the run input file:

```
gmx editconf -f topol.tpr -o reference.pdb
```

The structure must also have real coordinates (see [Modified bases](#modified-and-non-canonical-bases)). Residues are written in `MOLINFO` style:

| syntax | meaning |
|---|---|
| `5` | residue 5, in whichever chain has it (an error if more than one does) |
| `A5`, `A_5` | residue 5 of chain A (use the underscore for chain names that end in a digit) |
| `A1-A12` | residues 1 to 12 of chain A (`STRAND1` and `STRAND2` only) |

## Pair, step and sequence input

```
MOLINFO STRUCTURE=reference.pdb
bp: RBBNA PAIR=A5,B20 FITTED
st: RBBNA STEP=A5,B20,A6,B19 FITTED
dx: RBBNA STRAND1=A1-A12 STRAND2=B13-B24 FITTED
```

- `PAIR=I,II` gives one base pair: the base on strand I and its partner on strand II.
- `STEP=I1,II1,I2,II2` gives one base pair step: a base on strand I, its partner, the next base on strand I (towards 3'), and its partner.
- `STRAND1` and `STRAND2` give a duplex of N base pairs. Both strands are given 5' to 3', as a range and/or a comma-separated list. The first base of `STRAND1` pairs with the last base of `STRAND2`, the second with the second to last, and so on. The two strands must have the same length.

![Strands, pairs and steps of the Drew-Dickerson dodecamer (PDB 1BNA, residues numbered as by GROMACS pdb2gmx). With `STRAND1=1-12 STRAND2=13-24`, pair 0 is C1-G24 and step 0 is the step from pair 0 to pair 1.](figures/strands.png)

## Base types and RNA

Base types are read from the residue names. Recognised names are the AMBER/CHARMM-style names `DA`, `DC`, `DG`, `DT` (DNA) and `A`, `C`, `G`, `U`, `RA`, `RC`, `RG`, `RU` (RNA), with the terminal variants (`DA5`, `DA3`, `DAN`, `A5`, ...), and `ADE`, `CYT`, `GUA`, `THY`, `URA`. RNA therefore needs no extra keyword. The old `RNA` flag is only used by the legacy input. Any other residue name is a modified or non-canonical base, which can only be used without `FITTED`.

The atom name C1\* (older PDB files) is accepted for C1'.

## Modified and non-canonical bases

Without `FITTED`, RBB-NA needs only the three frame atoms of each base. For a residue it does not recognise, it decides from the atom names: a residue with an N9 atom is treated as a purine (C1', N9, C4), any other as a pyrimidine (C1', N1, C2). This works for most modified bases, such as 5-methylcytidine or N6-methyladenosine.

For other bases, give the three atoms by hand with `BASEATOMSn`:

```
ac: RBBNANODER STRAND1=A27-A31 STRAND2=A39-A43 BASEATOMS1=A39,C1',C5,C4
```

`BASEATOMSn=residue,atom1,atom2,atom3` (n = 1, 2, ...) names C1', the atom bonded to C1' (the glycosidic atom), and the ring atom next to it that takes the place of C4 in purines or C2 in pyrimidines.

The atom names alone do not guarantee a correct frame. Pseudouridine (PSU) is uridine bonded to the sugar through C5 instead of N1. It still has an atom called N1, but that atom is not bonded to C1'. RBB-NA therefore checks, on the `MOLINFO` structure, that the three frame atoms are bonded in a chain (C1' to atom 2, atom 2 to atom 3, both 1.2-1.8 Å). If they are not, it stops with an error naming the residue and the distances. For atoms given with `BASEATOMS`, it only prints a warning. This check is the reason the `MOLINFO` structure needs real coordinates.

For pseudouridine the correct atoms are C1', C5 and C4. The [tRNA example](#examples) shows this.

# Output

The components are named after the parameters. In pair and step mode they have no index:

| input | components |
|---|---|
| `PAIR` | `bp.buckle`, `bp.propeller`, `bp.opening`, `bp.shear`, `bp.stretch`, `bp.stagger` |
| `STEP` | `st.tilt`, `st.roll`, `st.twist`, `st.shift`, `st.slide`, `st.rise` |
| `STRAND1`/`STRAND2` | `dx.buckle0` ... `dx.stagger0`, ..., up to index N-1 (pairs); `dx.tilt0` ... `dx.rise0`, ..., up to index N-2 (steps) |

In sequence mode, pairs are numbered from 0 along `STRAND1`, and step j is the step from pair j to pair j+1 (see the figure above). A duplex of N base pairs has 12N-6 components. In the dodecamer example, `dx.roll5` is the roll of the A6-T7 step and `dx.propeller3` is the propeller of the G4-C21 pair.

The components can be used by any PLUMED action that takes collective variables:

```
PRINT ARG=dx.tilt5,dx.roll5,dx.twist5 STRIDE=100 FILE=colvar
```

The log lists, for every base, its residue, the type read from the residue name, and the atom serial numbers used. Check it when setting up a new system.

Periodic boundary conditions are handled by making the selected atoms whole, in the order they are listed in the log. `NOPBC` switches this off.

# Biasing

Since the parameters are ordinary collective variables, all of PLUMED's biases can be used. The derivatives are only available from `RBBNA`. A harmonic restraint on one step tilt:

```
dx: RBBNA STRAND1=A1-A12 STRAND2=B13-B24 FITTED
bias: RESTRAINT ARG=dx.tilt5 KAPPA=1000 AT=0.1
```

`AT` is in the units of the parameter (rad or nm). `KAPPA` is then in kJ/mol/rad² or kJ/mol/nm², and the restraint adds the potential

$$ V = \frac{\kappa}{2}\,(\Omega_1 - 0.1\ \mathrm{rad})^2 , \qquad \kappa = 1000\ \mathrm{kJ/mol/rad^2} . $$

Several restraints can be given in one line or in separate lines:

```
bias: RESTRAINT ARG=dx.tilt0,dx.roll3 KAPPA=1000,500 AT=0.1,-0.3
```

To pull a parameter, use `MOVINGRESTRAINT`, or, as in the examples, a series of short runs with a `RESTRAINT` at increasing `AT`. For everything else, see the PLUMED documentation [5].

Only the parameters of the bases selected by an action can be biased, and only through that action. It is good practice to keep a separate `RBBNANODER` over the whole duplex for monitoring, as the examples do.

# Examples

The `examples` directory contains:

| directory | what it shows |
|---|---|
| `TiltPulling` | pulling the tilt of the central A6-T7 step (`STRAND1`/`STRAND2`, `RESTRAINT` at increasing `AT`) |
| `StepMode` | holding the rise of one step (`STEP`) |
| `PairMode` | pulling the propeller of one pair (`PAIR`) |
| `StretchHolding` | holding the stretch of one pair (`STRAND1`/`STRAND2`) |
| `tRNA_Analysis` | analysis of RNA with modified bases: yeast tRNA-Phe (PDB 1EHZ), including pseudouridine |

The four DNA examples simulate the Drew-Dickerson dodecamer with GROMACS. Start with `examples/StartHere.txt`, which prepares the solvated and equilibrated system and the `reference.pdb` for `MOLINFO`. Each example script keeps its old atom-number input as a comment.

The tRNA example needs no simulation:

```
cd examples/tRNA_Analysis
plumed driver --plumed plumed.dat --mf_pdb 1ehz_trna.pdb
```

See its `README.md`.

# Legacy input

The input of earlier versions still works. It selects atoms by serial number instead of residue:

```
bp:  RBBNA BASE1=167 BASE2=578 TYPE1=A TYPE2=T FITTED
st:  RBBNA BASE1=167 BASE2=578 BASE3=199 BASE4=546 TYPE1=A TYPE2=T TYPE3=T TYPE4=A FITTED
dx:  RBBNA ENDS=9,356,388,735 SEQUENCE=CGCGAATTCGCG FITTED
bp3: RBBNA BASE1=167,169,182 BASE2=578,580,592
```

- With `FITTED`, `BASEn` is the C1' atom of each base and `TYPEn` its type (A, C, G, T or U).
- `ENDS` gives the C1' atoms of the first and last base of strand I, then of strand II (each 5' to 3'). `SEQUENCE` is the sequence of strand I. Add `RNA` for RNA, so that A pairs with U.
- Without `FITTED`, `BASEn` gives the three frame atoms of each base: C1', N9/N1, C4/C2.

With `FITTED`, the other atoms of every base are found at fixed offsets from C1', and in sequence mode the next residue is found at a fixed distance. This assumes the AMBER/GROMACS atom order and residue lengths. With any other order, the wrong atoms are used without an error. If a `MOLINFO` action is present, RBB-NA checks the atoms it picked against their expected names and warns about any mismatch.

To move to the new input, find the residues of the C1' atoms you used. For example, in the dodecamer as prepared in `StartHere.txt`:

| legacy | residue input |
|---|---|
| `BASE1=167 BASE2=578 TYPE1=A TYPE2=T FITTED` | `PAIR=6,19 FITTED` |
| `BASE1=167 BASE2=578 BASE3=199 BASE4=546 TYPE1=A TYPE2=T TYPE3=T TYPE4=A FITTED` | `STEP=6,19,7,18 FITTED` |
| `ENDS=167,199,546,578 SEQUENCE=AT FITTED` | `STRAND1=6-7 STRAND2=18-19 FITTED` |
| `ENDS=9,356,388,735 SEQUENCE=CGCGAATTCGCG FITTED` | `STRAND1=1-12 STRAND2=13-24 FITTED` |

# Troubleshooting

- `PAIR, STEP and STRAND1/STRAND2 need a MOLINFO action before this one`

  Add a `MOLINFO STRUCTURE=...` line before the RBB-NA action.

- `residue ... not found in the MOLINFO structure` or `residue ... is found in chains A and B`

  Check the residue numbering of the `MOLINFO` structure. If several chains have the residue number, give the chain, e.g. `A5`.

- `atom ... not found in residue ...`

  The residue lacks an atom with the expected name. For a modified base, give its frame atoms with `BASEATOMSn`.

- `residue ... is not a standard nucleotide, so it cannot be fitted`

  A residue name that is not recognised was used with `FITTED`. Leave out `FITTED`, or rename the residue if it is a standard base under another name.

- `frame atoms ... are not bonded in a chain`

  The default frame atoms of a modified base do not form its frame (e.g. pseudouridine), or the `MOLINFO` structure has no real coordinates. See [Modified bases](#modified-and-non-canonical-bases).

- `STRAND1 has ... residues but STRAND2 has ...`

  Every base of strand I needs a partner on strand II. Unpaired or bulged bases must be left out of both strands, for example by splitting the duplex into separate actions.

- Warning: `... atoms picked by the legacy input do not have the expected names`

  The legacy input found other atoms than intended, because the structure does not follow the AMBER/GROMACS atom order. Switch to the residue input.

# References

1. Voorspoels, A., Vreede, J., and Carlon, E. (2023) Rigid base biasing in molecular dynamics enables enhanced sampling of DNA conformations. *J. Chem. Theory Comput.* 19, 902-909. Preprint: arXiv:2208.10286.
2. Olson, W. K., Gorin, A. A., Lu, X.-J., Hock, L. M., and Zhurkin, V. B. (1998) DNA sequence-dependent deformability deduced from protein-DNA crystal complexes. *Proc. Natl. Acad. Sci. USA* 95, 11163-11168.
3. Lavery, R., Moakher, M., Maddocks, J. H., Petkeviciute, D., and Zakrzewska, K. (2009) Conformational analysis of nucleic acids revisited: Curves+. *Nucleic Acids Res.* 37, 5917-5929.
4. McLachlan, A. D. (1979) Gene duplications in the structural evolution of chymotrypsin. *J. Mol. Biol.* 128, 49-79.
5. The PLUMED consortium (2019) Promoting transparency and reproducibility in enhanced molecular simulations. *Nat. Methods* 16, 670-673. Documentation: <https://www.plumed.org/doc>.
6. Abraham, M. J., Murtola, T., Schulz, R., Páll, S., Smith, J. C., Hess, B., and Lindahl, E. (2015) GROMACS: High performance molecular simulations through multi-level parallelism from laptops to supercomputers. *SoftwareX* 1-2, 19-25.
7. Olson, W. K., et al. (2001) A standard reference frame for the description of nucleic acid base-pair geometry. *J. Mol. Biol.* 313, 229-237.
