#include "search.h"
#include <iostream>
#include <fstream>
#include <chrono>

int main() {
    std::ifstream file("data/molecules.txt");

    if (!file.is_open()) {
        std::cerr << "Cannot open dataset\n";
        return 1;
    }

    std::vector<Molecule> database;
    std::string smiles;

    int limit = 100000;

    database.reserve(limit);

    auto start = std::chrono::steady_clock::now();

    while (database.size() < limit &&
           std::getline(file, smiles)) {

        if (smiles.empty()) continue;

        database.push_back(createMolecule(smiles));
    }

    auto end = std::chrono::steady_clock::now();

    std::cout << "Database size: "
              << database.size() << std::endl;

    std::cout << "Feature extraction: "
              << std::chrono::duration<double, std::milli>(
                  end - start).count()
              << " ms\n";

    if (database.empty()) return 1;

    Molecule query = database[0];

    start = std::chrono::steady_clock::now();

    auto summaryResults =
        searchMolecules(query, database, false, 10);

    end = std::chrono::steady_clock::now();

    std::cout << "Summary Graph runtime: "
              << std::chrono::duration<double, std::milli>(
                  end - start).count()
              << " ms\n";

    start = std::chrono::steady_clock::now();

    auto wlResults =
        searchMolecules(query, database, true, 10);

    end = std::chrono::steady_clock::now();

    std::cout << "WL runtime: "
              << std::chrono::duration<double, std::milli>(
                  end - start).count()
              << " ms\n";

    return 0;
}