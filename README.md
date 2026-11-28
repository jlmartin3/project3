# COP3530 Project 3

## Overview

This project compares molecular similarity using two algorithms:

- Summary Graph Features (Euclidean Distance)
- Weisfeiler–Lehman (WL) Graph Kernel

Molecules are converted from SMILES strings into graphs, where atoms are nodes and bonds are edges.

## Files

- `utils.h` – SMILES parser and graph construction
- `similarity.h` – Similarity algorithms
- `search.h` – Molecule search and ranking
- `tests/` – Correctness tests and runtime benchmarks

## Testing

```bash
g++ -std=c++14 -I src tests/test_similarity.cpp -o /tmp/test_similarity
/tmp/test_similarity

g++ -std=c++14 -I src tests/test_search.cpp -o /tmp/test_search
/tmp/test_search
```

## Dataset

Source: https://coconut.naturalproducts.net/download

The benchmark uses 100,000 unique SMILES strings from the COCONUT November 2026 dataset, stored in `data/molecules.txt`, one SMILES string per line. The dataset is not included in the repository.

## Benchmark

```bash
g++ -std=c++14 -O2 -I src tests/benchmark_real.cpp -o /tmp/benchmark_real
/tmp/benchmark_real
```

### Average Runtime (100,000 molecules)

- Feature extraction: 8.38 seconds
- Summary Graph search: 84.61 ms
- WL Kernel search: 550.32 ms

Summary Graph was approximately 6.5 times faster than WL.

## Limitations

- The SMILES parser does not fully represent all chemical properties.
- Summary Graph may not distinguish different molecular structures.
- WL uses three refinement iterations.
- Search runtimes exclude preprocessing.
- Chemical similarity accuracy has not been independently validated.