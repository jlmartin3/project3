#include "search.h"
#include <iostream>
#include <chrono>

int main() {
    Molecule query = createMolecule("CCO");

    std::vector<std::string> samples = {
        "CCO",
        "CCN",
        "CCCC",
        "CC(C)C",
        "CC(=O)O",
        "C1CCCCC1",
        "c1ccccc1",
        "CCOC",
        "CCCO",
        "CCCN"
    };

    std::vector<Molecule> database;

    int databaseSize = 100000;

    auto start = std::chrono::steady_clock::now();

    for (int i = 0; i < databaseSize; i++) {
        database.push_back(
            createMolecule(samples[i % samples.size()])
        );
    }

    auto end = std::chrono::steady_clock::now();

    std::cout << "Database size: "
              << database.size() << std::endl;

    std::cout << "Feature extraction: "
              << std::chrono::duration<double, std::milli>(
                  end - start).count()
              << " ms\n";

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