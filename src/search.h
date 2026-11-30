#ifndef SEARCH_H
#define SEARCH_H

#include "similarity.h"
#include <algorithm>

struct Molecule {
    std::string smiles;
    SummaryFeatures summary;
    std::map<std::string, int> wl;
};

struct SearchResult {
    std::string smiles;
    double score;
};

Molecule createMolecule(const std::string& smiles) {
    std::map<int, std::string> nodes;
    std::vector<std::pair<int, int>> edges;
    std::map<int, int> rings;

    int index = 0;

    ExtractEdges(smiles, nodes, edges, index, rings);

    auto matrix = ConvertToAdjacencyMatrix(nodes, edges);

    Molecule molecule;

    molecule.smiles = smiles;
    molecule.summary = extractSummaryFeatures(nodes, matrix);
    molecule.wl = wlFeatures(nodes, matrix);

    return molecule;
}

std::vector<SearchResult> searchMolecules(
    const Molecule& query,
    const std::vector<Molecule>& database,
    bool useWL,
    int topK = 10) {

    std::vector<SearchResult> results;

    for (const auto& molecule : database) {

        double score;

        if (useWL) {
            score = wlFeatureSimilarity(
                query.wl, molecule.wl);
        } else {
            score = summaryFeatureDistance(
                query.summary, molecule.summary);
        }

        results.push_back({molecule.smiles, score});
    }

    std::sort(results.begin(), results.end(),
        [useWL](const SearchResult& a,
                const SearchResult& b) {

            if (useWL) {
                return a.score > b.score;
            }

            return a.score < b.score;
        });

    if (topK <= 0) {
        return {};
    }

    if (results.size() > static_cast<size_t>(topK)) {
        results.resize(topK);
    }

    return results;
}

#endif
