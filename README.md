# 🧬 Protein Sequence Analyzer

A professional, dependency-free command-line tool for validating and
analyzing protein sequences, built entirely with the Python Standard
Library.

![Python Version](https://img.shields.io/badge/python-3.10%2B-blue)
![License](https://img.shields.io/badge/license-MIT-green)
![Dependencies](https://img.shields.io/badge/dependencies-none-brightgreen)

---

## 📖 Project Description

**Protein Sequence Analyzer** is a beginner-to-intermediate friendly
Bioinformatics project that takes a raw protein sequence, validates it
against the 20 standard amino acids, and produces a detailed
biochemical analysis report directly in the terminal.

It was built to demonstrate clean, modular Python engineering practices
applied to a real bioinformatics problem, without relying on any
third-party libraries such as Biopython — every calculation is
implemented from first principles.

## 🧪 Bioinformatics Background

Proteins are chains of amino acids linked by peptide bonds. There are
20 standard amino acids, each with a unique single-letter code (e.g.
`M` for Methionine) and distinct chemical properties such as
hydrophobicity, polarity, and charge. Studying the composition of a
protein sequence is one of the very first steps in understanding a
protein's likely structure, stability, and function.

A deeper explanation of every biological/chemical concept used in this
project (amino acid classification, molecular weight calculation,
validation, and more) is available in
[`docs/bioinformatics_concepts.md`](docs/bioinformatics_concepts.md).

## ✨ Features

- ✅ Validates that a sequence contains only the 20 standard amino acids
- ✅ Clear, descriptive error messages listing every invalid character found
- ✅ Protein length calculation
- ✅ Amino acid counts and percentage composition
- ✅ Approximate molecular weight (in Daltons)
- ✅ Hydrophobic / hydrophilic residue counts
- ✅ Polar / non-polar residue counts
- ✅ Aromatic, acidic, and basic residue counts
- ✅ Most and least frequent amino acid detection
- ✅ Clean, professional terminal report
- ✅ 100% Python Standard Library — zero external dependencies
- ✅ Fully unit tested

## 🛠️ Technologies Used

- **Language:** Python 3.10+
- **Libraries:** Python Standard Library only (`sys`, `typing`, `unittest`)
- **Testing:** `unittest` (built-in)

## 📁 Folder Structure

```
Protein-Sequence-Analyzer/
│
├── main.py                       # Application entry point & core logic
├── README.md                     # Project documentation (this file)
├── LICENSE                       # MIT License
├── requirements.txt              # Dependency notes (none required)
├── .gitignore                    # Files/folders excluded from Git
├── sample_sequences.txt          # Example valid & invalid sequences
│
├── docs/
│   └── bioinformatics_concepts.md   # Deep dive into the biology/chemistry
│
├── tests/
│   └── test_main.py              # Unit tests for all core functions
│
└── screenshots/
    └── (add terminal screenshots here)
```

## 💻 Installation

1. **Clone the repository**

   ```bash
   git clone https://github.com/<your-username>/Protein-Sequence-Analyzer.git
   cd Protein-Sequence-Analyzer
   ```

2. **(Optional) Create a virtual environment**

   ```bash
   python3 -m venv venv
   source venv/bin/activate   # On Windows: venv\Scripts\activate
   ```

3. **Install dependencies**

   There are none! This project uses only the Python Standard Library.
   See [`requirements.txt`](requirements.txt) for details.

## ✅ Requirements

- Python **3.10 or newer**
- No internet connection or external packages required

## ▶️ How to Run

From the project's root directory, run:

```bash
python3 main.py
```

You will be prompted to enter a protein sequence:

```
Enter protein sequence: MKTAYIAKQR
```

The full analysis report will then be printed directly to your
terminal.

### Running the tests

```bash
python3 -m unittest discover -s tests -v
```

## 📝 Example Input

```
Enter protein sequence: MKTAYIAKQRWFYCDEHPST
```

## 📊 Example Output

```
============================================================
              PROTEIN SEQUENCE ANALYSIS REPORT
============================================================

Sequence: MKTAYIAKQRWFYCDEHPST
Protein Length: 20 amino acids
Approximate Molecular Weight: 2475.83 Da

--- Amino Acid Composition ---
A (Alanine      ):   2 (10.00%)
C (Cysteine     ):   1 ( 5.00%)
D (Aspartate    ):   1 ( 5.00%)
E (Glutamate    ):   1 ( 5.00%)
F (Phenylalanine):   1 ( 5.00%)
H (Histidine    ):   1 ( 5.00%)
I (Isoleucine   ):   1 ( 5.00%)
K (Lysine       ):   2 (10.00%)
M (Methionine   ):   1 ( 5.00%)
P (Proline      ):   1 ( 5.00%)
Q (Glutamine    ):   1 ( 5.00%)
R (Arginine     ):   1 ( 5.00%)
S (Serine       ):   1 ( 5.00%)
T (Threonine    ):   2 (10.00%)
W (Tryptophan   ):   1 ( 5.00%)
Y (Tyrosine     ):   2 (10.00%)

--- Biochemical Classification ---
Hydrophobic Amino Acids : 8
Hydrophilic Amino Acids : 12
Polar Amino Acids       : 13
Non-polar Amino Acids   : 7
Aromatic Amino Acids    : 4
Acidic Amino Acids      : 2
Basic Amino Acids       : 4

--- Frequency Summary ---
Most Frequent Amino Acid  : A (Alanine): 2
Least Frequent Amino Acid : C (Cysteine): 1

============================================================
                       END OF REPORT
============================================================
```

### Example of invalid input handling

```
Enter protein sequence: MKTBJOUXZR

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
              ERROR: INVALID PROTEIN SEQUENCE
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

The sequence you entered contains character(s) that do not
represent any of the 20 standard amino acids.

Invalid character(s) found: B, J, O, U, X, Z

Why this matters: Protein sequences must be built only from
the 20 standard amino acids (A, R, N, D, C, E, Q, G, H, I, L,
K, M, F, P, S, T, W, Y, V) ...
```

## 📸 Screenshots

> Add terminal screenshots of the program running here.

```
screenshots/
├── valid_sequence_output.png
└── invalid_sequence_error.png
```

## 🚀 Future Improvements

- Add support for reading sequences directly from FASTA files
- Add an isoelectric point (pI) calculator
- Add secondary structure prediction (simple heuristic-based)
- Add GRAVY (Grand Average of Hydropathy) score calculation
- Export analysis reports to CSV/JSON/PDF
- Build a simple web interface (Flask) on top of the existing logic
- Add support for analyzing multiple sequences in a batch from a file
- Add command-line arguments (argparse) for non-interactive usage

## 🎓 Learning Outcomes

Building this project reinforces:

- Writing clean, modular, well-documented Python functions
- Applying `typing` type hints and Google-style docstrings
- Designing clear validation and error-handling flows
- Translating real-world biology/chemistry rules into code
- Writing meaningful unit tests with `unittest`
- Structuring a project for professional GitHub presentation
- Working confidently using only the Python Standard Library

## 👤 Author

**Protein Sequence Analyzer** — created as a portfolio-ready
Bioinformatics + Python project.

Feel free to fork, extend, and use this project as a learning resource
or as a foundation for more advanced bioinformatics tools.

## 📄 License

This project is licensed under the [MIT License](LICENSE) — you are
free to use, modify, and distribute it with attribution.
