#!/usr/bin/env python3
"""Protein Sequence Analyzer.

A command-line tool that validates a protein sequence and produces a
detailed biochemical analysis report using only the Python Standard
Library.

Bioinformatics background
--------------------------
Proteins are chains of amino acid "residues" linked by peptide bonds.
There are 20 standard amino acids, each represented by a single-letter
IUPAC code (e.g. "A" = Alanine, "G" = Glycine). Each amino acid has a
distinct side chain that gives it specific chemical properties such as
polarity, charge, and hydrophobicity. Analyzing the composition of a
protein sequence gives early clues about its structure, stability, and
possible biological function.

Author: Protein Sequence Analyzer Project
License: MIT
"""

from __future__ import annotations

import sys
from typing import Dict, List, Tuple

# --------------------------------------------------------------------------
# CONSTANTS: Reference biochemical data for the 20 standard amino acids
# --------------------------------------------------------------------------

# The 20 standard amino acid single-letter codes.
STANDARD_AMINO_ACIDS: str = "ARNDCEQGHILKMFPSTWYV"

# Full names of each amino acid, keyed by single-letter code.
AMINO_ACID_NAMES: Dict[str, str] = {
    "A": "Alanine",
    "R": "Arginine",
    "N": "Asparagine",
    "D": "Aspartate",
    "C": "Cysteine",
    "E": "Glutamate",
    "Q": "Glutamine",
    "G": "Glycine",
    "H": "Histidine",
    "I": "Isoleucine",
    "L": "Leucine",
    "K": "Lysine",
    "M": "Methionine",
    "F": "Phenylalanine",
    "P": "Proline",
    "S": "Serine",
    "T": "Threonine",
    "W": "Tryptophan",
    "Y": "Tyrosine",
    "V": "Valine",
}

# Average residue molecular weights (Daltons). These are the masses of
# each amino acid AFTER a water molecule has been removed to form the
# peptide bond (i.e. the mass it contributes once inside a chain).
# Source: standard average isotopic masses used in protein chemistry.
RESIDUE_WEIGHTS: Dict[str, float] = {
    "G": 57.05,
    "A": 71.08,
    "S": 87.08,
    "P": 97.12,
    "V": 99.13,
    "T": 101.10,
    "C": 103.14,
    "L": 113.16,
    "I": 113.16,
    "N": 114.10,
    "D": 115.09,
    "Q": 128.13,
    "K": 128.17,
    "E": 129.12,
    "M": 131.19,
    "H": 137.14,
    "F": 147.18,
    "R": 156.19,
    "Y": 163.18,
    "W": 186.21,
}

# One water molecule (H2O) is added back to the sum of residue weights
# to account for the free amino (-NH2) and carboxyl (-COOH) ends of the
# finished protein chain.
WATER_MOLECULAR_WEIGHT: float = 18.02

# --------------------------------------------------------------------------
# Biochemical classification sets.
# A single amino acid can appear in more than one set (e.g. Tyrosine is
# both hydrophilic and aromatic). This mirrors real biochemistry, where
# classification depends on which property you are looking at.
# --------------------------------------------------------------------------

HYDROPHOBIC_AMINO_ACIDS: set = {"A", "V", "L", "I", "P", "F", "M", "W", "G", "C"}
HYDROPHILIC_AMINO_ACIDS: set = {"S", "T", "N", "Q", "Y", "D", "E", "K", "R", "H"}

NON_POLAR_AMINO_ACIDS: set = {"G", "A", "V", "L", "I", "P", "F", "M", "W"}
POLAR_AMINO_ACIDS: set = {"S", "T", "C", "Y", "N", "Q", "D", "E", "K", "R", "H"}

AROMATIC_AMINO_ACIDS: set = {"F", "W", "Y"}
ACIDIC_AMINO_ACIDS: set = {"D", "E"}
BASIC_AMINO_ACIDS: set = {"K", "R", "H"}


# --------------------------------------------------------------------------
# CORE FUNCTIONS
# --------------------------------------------------------------------------


def validate_sequence(sequence: str) -> Tuple[bool, List[str]]:
    """Validate that a protein sequence contains only standard amino acids.

    Args:
        sequence: The raw protein sequence string entered by the user.

    Returns:
        A tuple of (is_valid, invalid_characters) where is_valid is True
        only if every character belongs to the 20 standard amino acids,
        and invalid_characters is a sorted list of unique offending
        characters (empty if the sequence is valid).
    """
    cleaned_sequence = sequence.strip().upper()

    invalid_characters = sorted(
        {char for char in cleaned_sequence if char not in STANDARD_AMINO_ACIDS}
    )

    is_valid = len(invalid_characters) == 0 and len(cleaned_sequence) > 0
    return is_valid, invalid_characters


def count_amino_acids(sequence: str) -> Dict[str, int]:
    """Count the occurrences of each amino acid in the sequence.

    Args:
        sequence: A validated, uppercase protein sequence.

    Returns:
        A dictionary mapping each amino acid letter present in the
        sequence to how many times it occurs.
    """
    counts: Dict[str, int] = {}
    for residue in sequence:
        counts[residue] = counts.get(residue, 0) + 1
    return counts


def calculate_percentages(counts: Dict[str, int], total_length: int) -> Dict[str, float]:
    """Calculate the percentage composition of each amino acid.

    Args:
        counts: Amino acid counts as produced by count_amino_acids().
        total_length: Total number of residues in the sequence.

    Returns:
        A dictionary mapping each amino acid letter to its percentage
        of the total sequence, rounded to two decimal places.
    """
    if total_length == 0:
        return {}

    percentages = {
        residue: round((count / total_length) * 100, 2)
        for residue, count in counts.items()
    }
    return percentages


def calculate_molecular_weight(sequence: str) -> float:
    """Calculate the approximate molecular weight of the protein.

    The weight is estimated by summing the residue weight of every
    amino acid in the chain, then adding the weight of a single water
    molecule to account for the free ends of the polypeptide.

    Args:
        sequence: A validated, uppercase protein sequence.

    Returns:
        The approximate molecular weight in Daltons (Da), rounded to
        two decimal places.
    """
    total_weight = sum(RESIDUE_WEIGHTS[residue] for residue in sequence)
    total_weight += WATER_MOLECULAR_WEIGHT
    return round(total_weight, 2)


def classify_amino_acids(sequence: str) -> Dict[str, int]:
    """Classify the sequence's residues into standard biochemical groups.

    Args:
        sequence: A validated, uppercase protein sequence.

    Returns:
        A dictionary summarizing how many residues fall into each of
        the following categories: hydrophobic, hydrophilic, polar,
        non_polar, aromatic, acidic, and basic.
    """
    classification = {
        "hydrophobic": sum(1 for r in sequence if r in HYDROPHOBIC_AMINO_ACIDS),
        "hydrophilic": sum(1 for r in sequence if r in HYDROPHILIC_AMINO_ACIDS),
        "polar": sum(1 for r in sequence if r in POLAR_AMINO_ACIDS),
        "non_polar": sum(1 for r in sequence if r in NON_POLAR_AMINO_ACIDS),
        "aromatic": sum(1 for r in sequence if r in AROMATIC_AMINO_ACIDS),
        "acidic": sum(1 for r in sequence if r in ACIDIC_AMINO_ACIDS),
        "basic": sum(1 for r in sequence if r in BASIC_AMINO_ACIDS),
    }
    return classification


def generate_summary(counts: Dict[str, int]) -> Dict[str, str]:
    """Determine the most and least frequent amino acids in the sequence.

    Args:
        counts: Amino acid counts as produced by count_amino_acids().

    Returns:
        A dictionary with "most_frequent" and "least_frequent" keys,
        each holding a human-readable "Letter (Name): count" string.
        Ties are broken alphabetically for deterministic output.
    """
    if not counts:
        return {"most_frequent": "N/A", "least_frequent": "N/A"}

    most_common_residue = min(
        counts, key=lambda residue: (-counts[residue], residue)
    )
    least_common_residue = min(
        counts, key=lambda residue: (counts[residue], residue)
    )

    most_frequent = (
        f"{most_common_residue} ({AMINO_ACID_NAMES[most_common_residue]}): "
        f"{counts[most_common_residue]}"
    )
    least_frequent = (
        f"{least_common_residue} ({AMINO_ACID_NAMES[least_common_residue]}): "
        f"{counts[least_common_residue]}"
    )

    return {"most_frequent": most_frequent, "least_frequent": least_frequent}


def generate_report(sequence: str) -> str:
    """Build the full, formatted terminal report for a valid sequence.

    Args:
        sequence: A validated, uppercase protein sequence.

    Returns:
        A multi-line string containing the complete analysis report,
        ready to be printed to the terminal.
    """
    length = len(sequence)
    counts = count_amino_acids(sequence)
    percentages = calculate_percentages(counts, length)
    molecular_weight = calculate_molecular_weight(sequence)
    classification = classify_amino_acids(sequence)
    summary = generate_summary(counts)

    lines: List[str] = []
    lines.append("=" * 60)
    lines.append("PROTEIN SEQUENCE ANALYSIS REPORT".center(60))
    lines.append("=" * 60)

    lines.append(f"\nSequence: {sequence}")
    lines.append(f"Protein Length: {length} amino acids")
    lines.append(f"Approximate Molecular Weight: {molecular_weight} Da")

    lines.append("\n--- Amino Acid Composition ---")
    for residue in sorted(counts):
        name = AMINO_ACID_NAMES[residue]
        lines.append(
            f"{residue} ({name:<13}): {counts[residue]:>3} "
            f"({percentages[residue]:>5.2f}%)"
        )

    lines.append("\n--- Biochemical Classification ---")
    lines.append(f"Hydrophobic Amino Acids : {classification['hydrophobic']}")
    lines.append(f"Hydrophilic Amino Acids : {classification['hydrophilic']}")
    lines.append(f"Polar Amino Acids       : {classification['polar']}")
    lines.append(f"Non-polar Amino Acids   : {classification['non_polar']}")
    lines.append(f"Aromatic Amino Acids    : {classification['aromatic']}")
    lines.append(f"Acidic Amino Acids      : {classification['acidic']}")
    lines.append(f"Basic Amino Acids       : {classification['basic']}")

    lines.append("\n--- Frequency Summary ---")
    lines.append(f"Most Frequent Amino Acid  : {summary['most_frequent']}")
    lines.append(f"Least Frequent Amino Acid : {summary['least_frequent']}")

    lines.append("\n" + "=" * 60)
    lines.append("END OF REPORT".center(60))
    lines.append("=" * 60)

    return "\n".join(lines)


def display_invalid_sequence_error(invalid_characters: List[str]) -> None:
    """Print a clear, beginner-friendly error message for invalid input.

    Args:
        invalid_characters: The list of characters that are not among
            the 20 standard amino acid codes.
    """
    print("\n" + "!" * 60)
    print("ERROR: INVALID PROTEIN SEQUENCE".center(60))
    print("!" * 60)
    print(
        "\nThe sequence you entered contains character(s) that do not "
        "represent any of the 20 standard amino acids."
    )
    print(f"\nInvalid character(s) found: {', '.join(invalid_characters)}")
    print(
        "\nWhy this matters: Protein sequences must be built only from "
        "the 20 standard amino acids (A, R, N, D, C, E, Q, G, H, I, L, "
        "K, M, F, P, S, T, W, Y, V). Numbers, symbols, spaces (within "
        "the sequence), lowercase typos merged with other issues, or "
        "letters such as B, J, O, U, X, Z are not valid single-letter "
        "amino acid codes and would make any biological analysis "
        "meaningless."
    )
    print("!" * 60 + "\n")


def main() -> None:
    """Run the Protein Sequence Analyzer as an interactive CLI program."""
    print("=" * 60)
    print("WELCOME TO THE PROTEIN SEQUENCE ANALYZER".center(60))
    print("=" * 60)
    print(
        "\nEnter a protein sequence using the standard single-letter "
        "amino acid codes (e.g. MKTAYIAKQR)."
    )

    try:
        raw_sequence = input("\nEnter protein sequence: ")
    except (EOFError, KeyboardInterrupt):
        print("\n\nNo input received. Exiting Protein Sequence Analyzer.")
        sys.exit(0)

    sequence = raw_sequence.strip().upper()
    is_valid, invalid_characters = validate_sequence(sequence)

    if not sequence:
        print("\nError: No sequence was entered. Please provide a protein sequence.")
        sys.exit(1)

    if not is_valid:
        display_invalid_sequence_error(invalid_characters)
        sys.exit(1)

    report = generate_report(sequence)
    print("\n" + report)


if __name__ == "__main__":
    main()
