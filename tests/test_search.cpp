#include "search.h"
#include <iostream>

int main() {
    Molecule query = createMolecule("CCO");

    std::vector<Molecule> database = {
        createMolecule("CCN"),
        createMolecule("CCCC"),
        createMolecule("OCC"),
        createMolecule("CCO"),
        createMolecule("CC"),
        createMolecule("CC(C)C")
    };

    std::cout << "Summary Graph Results:\n";

    auto summaryResults =
        searchMolecules(query, database, false, 3);

    for (const auto& result : summaryResults) {
        std::cout << result.smiles << ": "
                  << result.score << std::endl;
    }

    std::cout << "\nWL Results:\n";

    auto wlResults =
        searchMolecules(query, database, true, 3);

    for (const auto& result : wlResults) {
        std::cout << result.smiles << ": "
                  << result.score << std::endl;
    }

    return 0;
}