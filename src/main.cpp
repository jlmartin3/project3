#include "utils.h"
#include <iomanip>
#include <iostream>
#include <map>
#include <string>
#include <vector>

/*
    James Martin
    11/2/2026
    COP3530

    Project 3: SMILES Similarity
*/

struct ParsedMolecule {
    int index;
    std::string smiles;
    std::vector<float> wl_vector;
};

static void PrintWLVector(const std::vector<float>& vec) {
    std::cout << "[";
    for (size_t i = 0; i < vec.size(); ++i) {
        if (i > 0) {
            std::cout << ", ";
        }
        std::cout << std::fixed << std::setprecision(4) << vec[i];
    }
    std::cout << "]\n";
}

int main() {
    const size_t wl_dim = 32;

    std::string smiles;
    int no_of_lines = 0;

    if (!(std::cin >> no_of_lines) || no_of_lines < 0) {
        return 0;
    }

    std::vector<ParsedMolecule> molecules;
    molecules.reserve(static_cast<size_t>(no_of_lines));

    for (int i = 0; i < no_of_lines; ++i) {
        if (!(std::cin >> smiles)) {
            break;
        }

        std::cout << "---------------------------------------------------------------------\n";
        std::cout << "Input: " << i << "\n";
        std::cout << "SMILES string: " << smiles << "\n";

        std::map<int, std::string> NodesMap;
        std::vector<std::pair<int, int>> Edges;
        std::map<int, int> ringOpenMap;

        int startIndex = 0;
        ExtractEdges(smiles, NodesMap, Edges, startIndex, ringOpenMap);

        std::cout << "Nodes:\n";
        for (size_t node_id = 1; node_id <= NodesMap.size(); ++node_id) {
            std::cout << node_id << ": " << NodesMap[static_cast<int>(node_id)] << "\n";
        }

        std::cout << "\nEdges:\n";
        for (const auto& edge : Edges) {
            std::cout << edge.first << " -- " << edge.second << "\n";
        }

        std::vector<std::vector<int>> TestMatrix = ConvertToAdjacencyMatrix(NodesMap, Edges);

        std::cout << "\nAdjacency Matrix:\n";
        PrintAdjacencyMatrix(NodesMap, TestMatrix);

        std::vector<float> wl_vec = ComputeWLFeatureVector(NodesMap, TestMatrix, wl_dim, true);
        std::cout << "\nWL Vector (dim=" << wl_dim << ", 3 hops):\n";
        PrintWLVector(wl_vec);

        molecules.push_back({i, smiles, std::move(wl_vec)});
    }

    if (molecules.size() >= 2) {
        std::cout << "---------------------------------------------------------------------\n";
        std::cout << "Pairwise Cosine Similarities:\n";
        for (size_t i = 0; i < molecules.size(); ++i) {
            for (size_t j = i + 1; j < molecules.size(); ++j) {
                double sim = CosineSimilarity(molecules[i].wl_vector, molecules[j].wl_vector);
                std::cout << "Input " << molecules[i].index << " (" << molecules[i].smiles << ")"
                          << " <-> Input " << molecules[j].index << " (" << molecules[j].smiles << ")"
                          << ": " << std::fixed << std::setprecision(4) << sim << "\n";
            }
        }
    }

    return 0;
}

