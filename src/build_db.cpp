#include "search.h"
#include <cctype>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

static std::string EscapeJson(const std::string& s) {
    std::string out;
    out.reserve(s.size() + 8);
    for (char c : s) {
        switch (c) {
            case '"':  out += "\\\""; break;
            case '\\': out += "\\\\"; break;
            case '\n': out += "\\n";  break;
            case '\r': out += "\\r";  break;
            case '\t': out += "\\t";  break;
            default:   out += c;       break;
        }
    }
    return out;
}

static std::string Trim(const std::string& s) {
    size_t start = 0;
    while (start < s.size() && std::isspace(static_cast<unsigned char>(s[start]))) {
        start++;
    }
    size_t end = s.size();
    while (end > start && std::isspace(static_cast<unsigned char>(s[end - 1]))) {
        end--;
    }
    return s.substr(start, end - start);
}

// Parses a single CSV line respecting double quotes
static std::vector<std::string> ParseCsvLine(const std::string& line) {
    std::vector<std::string> fields;
    std::string current;
    bool inQuotes = false;

    for (size_t i = 0; i < line.size(); i++) {
        char c = line[i];
        if (inQuotes) {
            if (c == '"') {
                if (i + 1 < line.size() && line[i + 1] == '"') {
                    current += '"';
                    i++;
                } else {
                    inQuotes = false;
                }
            } else {
                current += c;
            }
        } else { 
            if (c == '"') {
                inQuotes = true;
            } else if (c == ',') {
                fields.push_back(current);
                current.clear();
            } else {
                current += c;
            }
        }
    }
    fields.push_back(current);
    return fields;
}

int main(int argc, char** argv) {
    std::string inputCsv = (argc > 1) ? argv[1] : "coconut_smiles.csv";
    std::string outputJsonl = (argc > 2) ? argv[2] : "coconut_100k.jsonl";
    size_t maxRows = (argc > 3) ? static_cast<size_t>(std::stoull(argv[3])) : 100000;

    std::ifstream in(inputCsv);
    if (!in.is_open()) {
        std::cerr << "Failed to open input CSV: " << inputCsv << "\n";
        return 1;
    }

    std::ofstream out(outputJsonl);
    if (!out.is_open()) {
        std::cerr << "Failed to open output JSONL: " << outputJsonl << "\n";
        return 1;
    }

    std::string line;
    int idCol = 0;
    int smilesCol = 1;
    bool headerParsed = false;
    size_t written = 0;

    while (std::getline(in, line) && written < maxRows) {
        if (!line.empty() && line.back() == '\r') {
            line.pop_back();
        }
        if (Trim(line).empty()) continue;

        auto cols = ParseCsvLine(line);

        if (!headerParsed) {
            headerParsed = true;
            int foundId = -1;
            int foundSmiles = -1;
            for (size_t i = 0; i < cols.size(); i++) {
                std::string colName = Trim(cols[i]);
                if (colName == "identifier" || colName == "id") foundId = static_cast<int>(i);
                if (colName == "canonical_smiles" || colName == "smiles") foundSmiles = static_cast<int>(i);
            }
            if (foundId != -1 && foundSmiles != -1) {
                idCol = foundId;
                smilesCol = foundSmiles;
                continue; // skip header row
            }
        }

        if (static_cast<int>(cols.size()) <= std::max(idCol, smilesCol)) continue;

        std::string identifier = Trim(cols[idCol]);
        std::string smiles = Trim(cols[smilesCol]);
        if (smiles.empty()) continue;

        Molecule mol = createMolecule(smiles);

        out << "{\"id\":\"" << EscapeJson(identifier) << "\""
            << ",\"smiles\":\"" << EscapeJson(mol.smiles) << "\""
            << ",\"wl\":{";

        bool firstWl = true;
        for (const auto& kv : mol.wl) {
            if (!firstWl) out << ",";
            firstWl = false;
            out << "\"" << EscapeJson(kv.first) << "\":" << kv.second;
        }

        out << "},\"summary\":{"
            << "\"atomCounts\":{";

        bool firstAtom = true;
        for (const auto& kv : mol.summary.atomCounts) {
            if (!firstAtom) out << ",";
            firstAtom = false;
            out << "\"" << EscapeJson(kv.first) << "\":" << kv.second;
        }

        out << "},\"nodes\":" << mol.summary.nodes
            << ",\"edges\":" << mol.summary.edges
            << ",\"avgBonds\":" << mol.summary.avgBonds
            << ",\"clustering\":" << mol.summary.clustering
            << ",\"centrality\":" << mol.summary.centrality
            << ",\"avgConnections\":" << mol.summary.avgConnections
            << "}}\n";

        written++;
        if (written % 20000 == 0) {
            std::cout << "Processed " << written << " / " << maxRows << " rows...\n";
        }
    }

    std::cout << "Done. Wrote " << written << " rows to " << outputJsonl << "\n";
    return 0;
}
