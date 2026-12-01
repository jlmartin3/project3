# SMILES Similarity Search

A molecular similarity search application for the COP3530 Project 3a final project. The application accepts a user-provided SMILES string, represents molecules as graphs, and searches a COCONUT natural-products compound database using two graph-based similarity approaches:

1. **Graph Summary Feature Vectors** — compares graph-level summary features using Euclidean distance.
2. **Weisfeiler–Lehman (WL) Graph Kernel** — iteratively updates node labels based on neighboring labels and compares the resulting label-count vectors.

The core functionality is implemented in C++. The browser interface uses HTML and JavaScript directly.

## Project structure

```text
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
├── build_db                 # Generated executable (name varies by OS)
├── engine.js
├── index.html
├── similarity_search.js
├── README.md
└── Proposal.pdf
```

## Requirements

All platforms need:
- A C++ compiler that supports **C++14**
- Python 3
- A modern web browser

Run project commands from the project root directory (`Project3/`).

## Setup by operating system

### Windows (recommended: WSL 2)

Using WSL 2 gives you a Linux environment on Windows and lets you follow the Linux commands in this README.

1. Install WSL 2 and Ubuntu using Microsoft's [WSL installation guide](https://learn.microsoft.com/windows/wsl/install).
2. Open the Ubuntu app and navigate to the project directory. If the project is stored on the Windows drive, it will usually be available under `/mnt/c/Users/<your-user>/...`.
3. Install the compiler and Python:

   ```bash
   sudo apt update
   sudo apt install build-essential python3
   ```

4. Continue with the Linux instructions below.

### Windows (native build with MSYS2)

To compile natively instead of using WSL:

1. Install [MSYS2](https://www.msys2.org/).
2. Open the **MSYS2 UCRT64** terminal and install GCC:

   ```bash
   pacman -Syu
   pacman -S --needed mingw-w64-ucrt-x86_64-gcc
   ```

3. Install Python 3 for Windows from [python.org](https://www.python.org/downloads/) and make sure it is available on PATH.
4. Run the Windows/MSYS2 commands below in the UCRT64 terminal.

The dataset download script is a Bash script. Run it using WSL or Git Bash (with the script's required download utilities installed); it cannot be run directly in PowerShell.

### macOS

Install Apple's command-line developer tools (including Clang):

```bash
xcode-select --install
```

Install Python 3 if needed, for example from [python.org](https://www.python.org/downloads/macos/).

### Linux (Ubuntu/Debian)

Install the compiler toolchain and Python 3:

```bash
sudo apt update
sudo apt install build-essential python3
```

On other Linux distributions, install `g++` and Python 3 using your distribution's package manager.

## 1. Download the dataset

The repository includes `data/fetch_coconut_data.sh`, a Bash script.

On **macOS and Linux**, run:

```bash
chmod +x data/fetch_coconut_data.sh
./data/fetch_coconut_data.sh
```

On **Windows**, run the script from WSL (recommended) or Git Bash. PowerShell does not run `.sh` scripts natively.

If the required CSV files are already present in `data/`, you can skip this step.

## 2. Build the compound database

The database builder reads the SMILES CSV and writes a JSON Lines (`.jsonl`) database. The final argument specifies the maximum number of rows to process.

### Linux

```bash
g++ -O3 -std=c++14 -Isrc src/build_db.cpp -o build_db
./build_db data/coconut_smiles.csv data/coconut_db.jsonl 5000
```

### macOS

```bash
clang++ -O3 -std=c++14 -Isrc src/build_db.cpp -o build_db
./build_db data/coconut_smiles.csv data/coconut_db.jsonl 5000
```

### Windows (MSYS2 UCRT64)

```bash
g++ -O3 -std=c++14 -Isrc src/build_db.cpp -o build_db.exe
./build_db.exe data/coconut_smiles.csv data/coconut_db.jsonl 5000
```

### Windows (PowerShell with a native GCC installation)

```powershell
g++ -O3 -std=c++14 -Isrc src/build_db.cpp -o build_db.exe
.\build_db.exe data/coconut_smiles.csv data/coconut_db.jsonl 5000
```

The example processes 5,000 rows for a quick test. The full dataset contains approximately **738,793 rows**. Processing all rows can create a JSONL database several gigabytes in size.

To process the full dataset, replace `5000` with `738793`. For example:

```bash
./build_db data/coconut_smiles.csv data/coconut_db.jsonl 738793
```

On Windows PowerShell, use `.\build_db.exe` instead of `./build_db`.

## 3. Run the web application locally

Start the server from the project root directory (the directory containing `index.html`). Keep the terminal open while using the application.

### macOS and Linux

```bash
python3 -m http.server 8000
```

### Windows (PowerShell)

```powershell
py -3 -m http.server 8000
```

If `py` is unavailable, try `python -m http.server 8000`.

### Windows (WSL or MSYS2)

```bash
python3 -m http.server 8000
```

Open the application in your browser:

<http://localhost:8000/index.html>

Stop the server by returning to the terminal and pressing `Ctrl+C`.

## 4. Build and run the standalone SMILES parser (optional)

The standalone parser can be compiled separately from the web application.

### Linux

```bash
g++ -O3 -std=c++14 -Isrc src/main.cpp -o parser
./parser
```

### macOS

```bash
clang++ -O3 -std=c++14 -Isrc src/main.cpp -o parser
./parser
```

### Windows (MSYS2 UCRT64)

```bash
g++ -O3 -std=c++14 -Isrc src/main.cpp -o parser.exe
./parser.exe
```

### Windows (PowerShell)

```powershell
g++ -O3 -std=c++14 -Isrc src/main.cpp -o parser.exe
.\parser.exe
```

When the program starts, enter the number of SMILES strings followed by one SMILES string per line. Example input:

```text
2
C=C(\C)CCC=C(C)C
(C(=O)O)CCC(=O)N1C
```

You can also pipe the example input into the program.

On macOS, Linux, WSL, or MSYS2:

```bash
./parser << 'EOF'
2
C=C(\C)CCC=C(C)C
(C(=O)O)CCC(=O)N1C
EOF
```

In Windows PowerShell:

```powershell
"2`nC=C(\C)CCC=C(C)C`n(C(=O)O)CCC(=O)N1C" | .\parser.exe
```

## Troubleshooting

- **`g++` or `clang++` is not recognized / command not found:** Install the compiler for your operating system and reopen the terminal so its PATH is refreshed.
- **`python3`, `python`, or `py` is not recognized:** Install Python 3 and ensure it is available on PATH. On Windows, `py -3` is commonly available with the standard Python installer.
- **The browser cannot load the database or JavaScript files:** Start the HTTP server from the project root and confirm that the required database file exists in `data/`.
- **The download script will not run in PowerShell:** It is a Bash script. Run it from WSL or Git Bash instead.
- **The full database takes a long time or uses substantial disk space:** Test with 5,000 rows before processing all 738,793 rows.

## Team responsibilities

- **Tracy Yin — Algorithm Engineer**
  - Implements the Graph Summary Feature Vector and Weisfeiler–Lehman algorithms.
  - Provides functionality for returning results and analyzes algorithm performance.
- **James Martin — Data Engineer and UX Engineer**
  - Acquires and prepares the compound data and implements SMILES-to-graph conversion.
  - Develops and tests the browser interface, including user input and the presentation of search results.
