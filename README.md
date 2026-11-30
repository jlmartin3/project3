# SMILES Similarity Search

A molecular similarity search application for the COP3530 Project 3a
final project. The application accepts a user-provided SMILES string,
represents molecules as graphs, and searches a COCONUT natural-products
compound database using two graph-based similarity approaches:

1.  **Graph Summary Feature Vectors** --- compares graph-level summary
    features using Euclidean distance.
2.  **Weisfeiler--Lehman (WL) Graph Kernel** --- iteratively updates
    node labels based on neighboring labels and compares the resulting
    label-count vectors.

The core functionality is implemented in C++. The browser interface uses
HTML and JavaScript directly.

## Project structure

``` text
Project3/
├── data/
│   ├── coconut_csv_lite-11-2026.csv
│   ├── coconut_csv_lite-11-2026.zip
│   ├── coconut_db.jsonl
│   ├── coconut_smiles.csv
│   └── fetch_coconut_data.sh
├── src/
│   ├── build_db.cpp
│   ├── main.cpp
│   ├── search.h
│   ├── similarity.h
│   └── utils.h
├── build_db
├── engine.js
├── similarity_search.html
├── similarity_search_viewer.js
├── README.md
└── Proposal.pdf
```

## Requirements

-   A C++ compiler with C++14 support (such as `g++`)
-   Python 3, for running a local HTTP server
-   A modern web browser

Run the commands below from the project root directory (`Project3/`).

## 1. Download the dataset

Make the download script executable and run it:

``` bash
chmod +x data/fetch_coconut_data.sh
./data/fetch_coconut_data.sh
```

The project uses the COCONUT natural-products dataset.

## 2. Build the compound database

Compile the database-building program:

``` bash
g++ -O3 -std=c++14 -Isrc src/build_db.cpp -o build_db
```

Run it with the SMILES CSV as input, the JSONL database as output, and
an optional row limit:

``` bash
./build_db data/coconut_smiles.csv data/coconut_db.jsonl 5000
```

The final argument controls how many rows are processed. The full
dataset contains approximately **738,793 rows**. Using the full dataset
can produce a JSONL database several gigabytes in size; the example
command processes only 5,000 rows.

If you want to process the full dataset, omit the row limit only if the
database builder supports that usage, or use the full row count:

``` bash
./build_db data/coconut_smiles.csv data/coconut_db.jsonl 738793
```

## 3. Run the web application locally

Start a local HTTP server from the project root:

``` bash
python3 -m http.server 8000
```

Open the application in your browser:

<http://localhost:8000/similarity_search.html>

Keep the terminal running while using the application. To stop the
server, press `Ctrl+C`.

## 4. Build and run the standalone SMILES parser (optional)

The standalone C++ program can be compiled separately:

``` bash
g++ -std=c++14 -Isrc src/main.cpp -o project3.out
```

Run it and provide the input through standard input:

``` bash
./project3.out << 'EOF'
2
C=C(\C)CCC=C(C)C
(C(=O)O)CCC(=O)N1C
EOF
```

## Team responsibilities

-   **Tracy Yin --- Algorithm Engineer**
    -   Implements the Graph Summary Feature Vector and
        Weisfeiler--Lehman algorithms.
    -   Provides functionality for returning results and analyzes
        algorithm performance.
-   **James Martin --- Data Engineer and UX Engineer**
    -   Acquires and prepares the compound data and implements
        SMILES-to-graph conversion.
    -   Develops and tests the browser interface, including user input
        and the presentation of search results.



