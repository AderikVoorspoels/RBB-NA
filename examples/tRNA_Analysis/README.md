# tRNA analysis: RNA and modified bases

This example computes the rigid base parameters of the three helical stems of yeast tRNA-Phe from its crystal structure (PDB 1EHZ). It needs no simulation: `plumed driver` reads the structure as a single frame. It shows

- RNA input: base types are read from the residue names, no `RNA` flag needed;
- `FITTED` on a stem with only standard bases (the acceptor stem, including the G4·U69 wobble pair);
- modified bases without fitting: 5-methylcytidine (5MC40, 5MC49) is found by name, pseudouridine (PSU39) needs its frame atoms given with `BASEATOMS`.

The example is analysis only (`RBBNANODER`). Simulating this tRNA would need force field parameters for its modified nucleotides.

## Running

```
plumed driver --plumed plumed.dat --mf_pdb 1ehz_trna.pdb
```

This writes `colvar`, which should match `reference_colvar.dat`. Rotational parameters are in radians and translational parameters in nm.

## Files

- `1ehz_trna.pdb`: PDB entry 1EHZ with waters and ions removed and atoms renumbered from 1. It is also the `MOLINFO` structure.
- `plumed.dat`: the input, one `RBBNANODER` per stem.
- `reference_colvar.dat`: the expected output.

## Pseudouridine

Pseudouridine (Ψ) is uridine attached to the sugar through C5 instead of N1. It still has an atom called N1, but that atom is not bonded to C1'. Without `BASEATOMS`, the default frame atoms (C1', N1, C2) would give a wrong frame. RBB-NA checks on the `MOLINFO` structure that the three frame atoms are bonded in a chain and stops with an error:

```
residue A_39 (PSU): frame atoms C1',N1,C2 are not bonded in a chain: C1'-N1 is 3.77 A ...
```

The correct atoms are C1', the glycosidic atom C5, and C4: C4 carries the O4 carbonyl and takes the place of C2 in uridine (Ψ is uridine turned over about its N3–C6 axis). This gives

```
ac: RBBNANODER STRAND1=A27-A31 STRAND2=A39-A43 BASEATOMS1=A39,C1',C5,C4
```

The same applies to any base whose atom names do not follow the standard purine/pyrimidine pattern. The three atoms are C1', the atom bonded to C1', and the ring atom next to it that takes the place of C4 (purines) or C2 (pyrimidines).

## What to look for

- The stems are A-form: slide around −0.15 nm, roll around 0.15 rad (8°), twist around 0.55 rad (32°), rise around 0.33 nm.
- The G4·U69 wobble pair (`acc.*3`) has a shear of about −0.25 nm, as expected for a G·U wobble with G on strand I.
- The A31·Ψ39 pair (`ac.*4`) has a large shear (0.41 nm) and opening (0.23 rad). In this structure A31 N1 is 4.8 Å from Ψ39 N3, so the pair is not Watson–Crick hydrogen bonded; the values describe the real geometry.
