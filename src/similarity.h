#ifndef SIMILARITY_H
#define SIMILARITY_H

#include <vector>
#include <map>
#include <string>
#include <cmath>
#include <set>
#include "utils.h"

std::map<std::string, int> countAtoms(
    const std::map<int, std::string>& nodes) {

    std::map<std::string, int> counts;

    for (const auto& node : nodes) {
        counts[node.second]++;
    }

    return counts;
}

double averageBonds(
    const std::vector<std::vector<int>>& matrix) {

    int n = matrix.size() - 1;

    if (n <= 0) return 0.0;

    double total = 0;

    for (int i = 1; i <= n; i++) {
        for (int j = 1; j <= n; j++) {
            total += matrix[i][j];
        }
    }

    return total / n;
}

int countEdges(
    const std::vector<std::vector<int>>& matrix) {

    int n = matrix.size() - 1;
    int edges = 0;

    for (int i = 1; i <= n; i++) {
        for (int j = i + 1; j <= n; j++) {
            if (matrix[i][j] > 0) {
                edges++;
            }
        }
    }

    return edges;
}

double clusteringCoefficient(
    const std::vector<std::vector<int>>& matrix) {

    int n = matrix.size() - 1;
    if (n <= 0) return 0.0;

    double total = 0.0;

    for (int i = 1; i <= n; i++) {
        std::vector<int> neighbors;

        for (int j = 1; j <= n; j++) {
            if (i != j && matrix[i][j] > 0) {
                neighbors.push_back(j);
            }
        }

        int k = neighbors.size();

        if (k < 2) continue;

        int connections = 0;

        for (int a = 0; a < k; a++) {
            for (int b = a + 1; b < k; b++) {
                if (matrix[neighbors[a]][neighbors[b]] > 0) {
                    connections++;
                }
            }
        }

        total += 2.0 * connections / (k * (k - 1));
    }

    return total / n;
}

double averageDegreeCentrality(
    const std::vector<std::vector<int>>& matrix) {

    int n = matrix.size() - 1;

    if (n <= 1) return 0.0;

    return 2.0 * countEdges(matrix) / (n * (n - 1.0));
}

double summaryGraphDistance(
    const std::map<int, std::string>& nodes1,
    const std::vector<std::vector<int>>& matrix1,
    const std::map<int, std::string>& nodes2,
    const std::vector<std::vector<int>>& matrix2) {

    auto counts1 = countAtoms(nodes1);
    auto counts2 = countAtoms(nodes2);

    std::set<std::string> elements;

    for (const auto& atom : counts1) {
        elements.insert(atom.first);
    }

    for (const auto& atom : counts2) {
        elements.insert(atom.first);
    }

    double sum = 0.0;

    for (const auto& element : elements) {
        double diff = counts1[element] - counts2[element];
        sum += diff * diff;
    }

    double bondDiff =
        averageBonds(matrix1) - averageBonds(matrix2);

    sum += bondDiff * bondDiff;

    double nodeDiff =
    static_cast<double>(nodes1.size()) -
    static_cast<double>(nodes2.size());

    double edgeDiff =
        countEdges(matrix1) - countEdges(matrix2);

    double clusteringDiff =
        clusteringCoefficient(matrix1) -
        clusteringCoefficient(matrix2);

    double centralityDiff =
        averageDegreeCentrality(matrix1) -
        averageDegreeCentrality(matrix2);

    double connectionDiff1 = nodes1.empty() ? 0.0 :
        2.0 * countEdges(matrix1) / nodes1.size();

    double connectionDiff2 = nodes2.empty() ? 0.0 :
        2.0 * countEdges(matrix2) / nodes2.size();

    double connectionDiff = connectionDiff1 - connectionDiff2;

    sum += nodeDiff * nodeDiff;
    sum += edgeDiff * edgeDiff;
    sum += clusteringDiff * clusteringDiff;
    sum += centralityDiff * centralityDiff;
    sum += connectionDiff * connectionDiff;

    return std::sqrt(sum);
}



std::map<std::string, int> wlFeatures(
    const std::map<int, std::string>& nodes,
    const std::vector<std::vector<int>>& matrix,
    int iterations = 3) {

    std::map<int, std::string> labels = nodes;
    std::map<std::string, int> features;

    for (const auto& node : labels) {
        features[node.second]++;
    }

    for (int h = 0; h < iterations; h++) {

        std::map<int, std::string> newLabels;

        for (const auto& node : labels) {

            int id = node.first;
            std::vector<std::string> neighbors;

            for (const auto& other : labels) {
                int j = other.first;

                if (matrix[id][j] > 0) {
                    neighbors.push_back(
                        std::to_string(matrix[id][j]) +
                        ":" + other.second
                    );
                }
            }

            std::sort(neighbors.begin(), neighbors.end());

            std::string newLabel = node.second + "[";

            for (const auto& neighbor : neighbors) {
                newLabel += neighbor + ",";
            }

            newLabel += "]";

            newLabels[id] = newLabel;
            features[newLabel]++;
        }

        labels = newLabels;
    }

    return features;
}

double wlSimilarity(
    const std::map<int, std::string>& nodes1,
    const std::vector<std::vector<int>>& matrix1,
    const std::map<int, std::string>& nodes2,
    const std::vector<std::vector<int>>& matrix2,
    int iterations = 3) {

    auto features1 = wlFeatures(nodes1, matrix1, iterations);
    auto features2 = wlFeatures(nodes2, matrix2, iterations);

    double dot = 0.0;
    double norm1 = 0.0;
    double norm2 = 0.0;

    for (const auto& feature : features1) {
        double count = feature.second;
        dot += count * features2[feature.first];
        norm1 += count * count;
    }

    for (const auto& feature : features2) {
        double count = feature.second;
        norm2 += count * count;
    }

    if (norm1 == 0 || norm2 == 0) {
        return 0.0;
    }

    return dot / std::sqrt(norm1 * norm2);
}

#endif