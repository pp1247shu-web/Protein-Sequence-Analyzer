# Bioinformatics Concepts Behind the Protein Sequence Analyzer

This document explains, in beginner-friendly language, the biology and
chemistry that the Protein Sequence Analyzer is built on.

## 1. What is a protein sequence?

A protein is a chain of building blocks called **amino acids**, linked
together end-to-end by **peptide bonds**. There are 20 amino acids that
appear in nearly all living organisms, called the "standard" or
"proteinogenic" amino acids. Each one is represented by a single
uppercase letter for convenience, for example:

| Letter | Name        | Letter | Name          |
|--------|-------------|--------|---------------|
| A      | Alanine     | M      | Methionine    |
| R      | Arginine    | F      | Phenylalanine |
| N      | Asparagine  | P      | Proline       |
| D      | Aspartate   | S      | Serine        |
| C      | Cysteine    | T      | Threonine     |
| E      | Glutamate   | W      | Tryptophan    |
| Q      | Glutamine   | Y      | Tyrosine      |
| G      | Glycine     | V      | Valine        |
| H      | Histidine   | I      | Isoleucine    |
| L      | Leucine     | K      | Lysine        |

A sequence such as `MKTAYIAKQR` simply lists these letters in the order
the amino acids appear in the chain, read from the protein's "N-terminus"
(start) to its "C-terminus" (end).

## 2. Why sequence validation matters

Real experimental or database-derived protein sequences should only
ever contain these 20 letters. If a sequence contains anything else
(numbers, punctuation, spaces, or letters like B, J, O, U, X, Z which
are not standard single-letter codes), it usually means:

- The data was corrupted or copied incorrectly.
- The file format was misread (e.g. a DNA/RNA file was mistaken for a
  protein file).
- Placeholder/ambiguity codes were used (e.g. "X" for an unknown
  residue, "B" for Asx) that require special handling before analysis.

Running biochemical calculations - like molecular weight - on invalid
data would silently produce meaningless or misleading results. That is
why the analyzer validates the sequence **before** doing any analysis
and refuses to proceed if invalid characters are found, explaining
exactly what was wrong and why.

## 3. Amino acid classification

Each amino acid's side chain (also called the "R-group") gives it
distinct chemical behavior. The analyzer groups amino acids using the
classifications below. Note that a single amino acid can belong to
more than one group, since these are different, sometimes overlapping,
ways of describing a residue's chemistry.

### Hydrophobic vs. Hydrophilic

- **Hydrophobic** ("water-fearing") amino acids tend to avoid contact
  with water and cluster inside a folded protein's core:
  `A, V, L, I, P, F, M, W, G, C`
- **Hydrophilic** ("water-loving") amino acids interact well with
  water and are commonly found on a protein's surface:
  `S, T, N, Q, Y, D, E, K, R, H`

### Polar vs. Non-polar

This is a closely related but distinct classification based on
whether a side chain has an uneven distribution of electrical charge:

- **Non-polar** side chains: `G, A, V, L, I, P, F, M, W`
- **Polar** side chains (includes charged and uncharged-but-polar
  residues): `S, T, C, Y, N, Q, D, E, K, R, H`

### Aromatic

Amino acids whose side chain contains a ring-shaped structure of
carbon atoms (a "benzene-like" ring), which allows them to absorb UV
light and participate in special stacking interactions:
`F (Phenylalanine), W (Tryptophan), Y (Tyrosine)`

### Acidic (negatively charged)

Side chains that carry a negative charge at normal physiological pH:
`D (Aspartate), E (Glutamate)`

### Basic (positively charged)

Side chains that carry a positive charge at normal physiological pH:
`K (Lysine), R (Arginine), H (Histidine)`

> **Note:** Different textbooks draw these category boundaries
> slightly differently (for example, some classify Glycine or
> Cysteine differently, or omit Histidine from "basic" due to its
> weaker charge at physiological pH). This project uses one widely
> taught, internally consistent scheme so results are reproducible;
> the exact sets are defined at the top of `main.py` and can be
> adjusted for coursework that uses a different convention.

## 4. Molecular weight calculation

Every amino acid has a **residue weight** - the mass it contributes
once it is joined into a chain. This is slightly less than the mass of
the free amino acid, because forming each peptide bond releases one
water molecule (H2O, ~18.02 Da).

The formula used by this project is:

```
Molecular Weight = (sum of residue weights of every amino acid in the
                     sequence) + 18.02  (for the two free chain ends)
```

For example, a two-residue peptide "AG" (Alanine-Glycine) would be
calculated as:

```
Alanine residue weight   =  71.08 Da
Glycine residue weight   =  57.05 Da
Sum of residues          = 128.13 Da
+ One water molecule     =  18.02 Da
--------------------------------------
Approximate Total Weight = 146.15 Da
```

This is the same general approach used by real bioinformatics tools
(such as ExPASy's ProtParam), though production tools use more precise
monoisotopic or average masses and may account for post-translational
modifications, which are beyond the scope of this beginner project.

## 5. Frequency analysis

Counting how often each amino acid appears (and what percentage of the
total sequence it represents) is a simple but genuinely useful first
step in protein analysis. For example:

- A sequence unusually rich in Cysteine (C) may form many disulfide
  bonds and fold into a very rigid structure.
- A sequence rich in charged residues (D, E, K, R) may be very soluble
  in water.
- A sequence rich in hydrophobic residues may indicate a membrane
  protein.

## 6. Time complexity notes

All core functions in this project operate in **O(n)** time, where
`n` is the length of the protein sequence:

- `validate_sequence()` - one pass to build the set of invalid characters.
- `count_amino_acids()` - one pass to tally each residue.
- `calculate_percentages()` - one pass over the (at most 20) counted
  amino acids, so effectively O(1) relative to sequence length.
- `calculate_molecular_weight()` - one pass, summing a weight per residue.
- `classify_amino_acids()` - a small constant number of O(n) passes
  (one per category), so still O(n) overall.

This means the analyzer scales linearly and comfortably handles
sequences from short peptides up to full-length proteins of several
thousand residues.
