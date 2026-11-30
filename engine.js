/**
 * Parses a SMILES string into a 1-indexed atom Map (id -> element)
 * and a 1-indexed adjacency matrix (bond order, symmetric).
 */
export function smilesToGraph(smiles) {
  const nodes = new Map();
  const edges = [];
  const rings = new Map();
  const state = { i: 0, currentIndex: 0 };

  extractEdges(smiles, nodes, edges, state, rings);
  const matrix = convertToAdjacencyMatrix(nodes, edges);
  return { nodes, matrix };
}

export function countAtoms(nodes) {
  const counts = {};
  for (const element of nodes.values()) {
    counts[element] = (counts[element] ?? 0) + 1;
  }
  return counts;
}

export function countEdges(matrix) {
  const n = Math.max(0, matrix.length - 1);
  let edges = 0;
  for (let i = 1; i <= n; i++) {
    const row = matrix[i] ?? [];
    for (let j = i + 1; j <= n; j++) {
      if ((row[j] ?? 0) > 0) {
        edges++;
      }
    }
  }
  return edges;
}

export function averageBonds(matrix) {
  const n = Math.max(0, matrix.length - 1);
  if (n <= 0) return 0.0;

  let total = 0;
  for (let i = 1; i <= n; i++) {
    const row = matrix[i] ?? [];
    for (let j = 1; j <= n; j++) {
      total += row[j] ?? 0;
    }
  }
  return total / n;
}

export function clusteringCoefficient(matrix) {
  const n = Math.max(0, matrix.length - 1);
  if (n <= 0) return 0.0;

  let total = 0.0;
  for (let i = 1; i <= n; i++) {
    const rowI = matrix[i] ?? [];
    const neighbors = [];

    for (let j = 1; j <= n; j++) {
      if (i !== j && (rowI[j] ?? 0) > 0) {
        neighbors.push(j);
      }
    }

    const k = neighbors.length;
    if (k < 2) continue;

    let connections = 0;
    for (let a = 0; a < k; a++) {
      const rowA = matrix[neighbors[a]] ?? [];
      for (let b = a + 1; b < k; b++) {
        if ((rowA[neighbors[b]] ?? 0) > 0) {
          connections++;
        }
      }
    }

    total += (2.0 * connections) / (k * (k - 1));
  }

  return total / n;
}

export function extractSummaryFeatures(nodes, matrix) {
  const atomCounts = countAtoms(nodes);
  const nodeCount = nodes.size;
  const edgeCount = countEdges(matrix);
  const avgBonds = averageBonds(matrix);
  const clustering = clusteringCoefficient(matrix);
  const centrality =
    nodeCount > 1 ? (2.0 * edgeCount) / (nodeCount * (nodeCount - 1)) : 0.0;
  const avgConnections =
    nodeCount > 0 ? (2.0 * edgeCount) / nodeCount : 0.0;

  return {
    atomCounts,
    nodes: nodeCount,
    edges: edgeCount,
    avgBonds,
    clustering,
    centrality,
    avgConnections,
  };
}

export function summaryFeatureDistance(a, b) {
  const atomsA = a?.atomCounts ?? {};
  const atomsB = b?.atomCounts ?? {};
  const elements = new Set([...Object.keys(atomsA), ...Object.keys(atomsB)]);

  let sumSq = 0.0;
  for (const element of elements) {
    const c1 = atomsA[element] ?? 0;
    const c2 = atomsB[element] ?? 0;
    const diff = c1 - c2;
    sumSq += diff * diff;
  }

  const scalarDiffs = [
    (a?.nodes ?? 0) - (b?.nodes ?? 0),
    (a?.edges ?? 0) - (b?.edges ?? 0),
    (a?.avgBonds ?? 0) - (b?.avgBonds ?? 0),
    (a?.clustering ?? 0) - (b?.clustering ?? 0),
    (a?.centrality ?? 0) - (b?.centrality ?? 0),
    (a?.avgConnections ?? 0) - (b?.avgConnections ?? 0),
  ];

  for (const diff of scalarDiffs) {
    sumSq += diff * diff;
  }

  return Math.sqrt(sumSq);
}

/**
 * Computes exact WL subtree label counts across `iterations` hops.
 * Returns a Map<string, number> matching std::map<std::string, int> in similarity.h.
 */
export function computeWLFeatureMap(nodes, matrix, iterations = 3) {
  const features = new Map();
  if (!nodes || nodes.size === 0 || !Array.isArray(matrix)) {
    return features;
  }

  let labels = new Map();
  for (const [id, element] of nodes.entries()) {
    const label = element ?? "C";
    labels.set(id, label);
    features.set(label, (features.get(label) ?? 0) + 1);
  }

  const ids = Array.from(labels.keys());

  for (let h = 0; h < iterations; h++) {
    const nextLabels = new Map();

    for (const id of ids) {
      const currentLabel = labels.get(id) ?? "C";
      const row = matrix[id] ?? [];
      const neighbors = [];

      for (const otherId of ids) {
        const bondOrder = row[otherId] ?? 0;
        if (bondOrder > 0) {
          neighbors.push(`${bondOrder}:${labels.get(otherId) ?? "C"}`);
        }
      }

      // Match C++ std::sort lexicographical string order
      neighbors.sort((x, y) => (x < y ? -1 : x > y ? 1 : 0));

      let newLabel = `${currentLabel}[`;
      for (const nb of neighbors) {
        newLabel += `${nb},`;
      }
      newLabel += "]";

      nextLabels.set(id, newLabel);
      features.set(newLabel, (features.get(newLabel) ?? 0) + 1);
    }

    labels = nextLabels;
  }

  return features;
}

/**
 * Accepts either a Map<string, number> or a plain object { [key]: count }.
 */
function getCount(container, key) {
  if (!container) return 0;
  if (container instanceof Map) return container.get(key) ?? 0;
  return Object.prototype.hasOwnProperty.call(container, key) ? container[key] : 0;
}

function* entriesOf(container) {
  if (!container) return;
  if (container instanceof Map) {
    yield* container.entries();
  } else {
    for (const [k, v] of Object.entries(container)) {
      yield [k, v];
    }
  }
}

export function wlFeatureMapSimilarity(features1, features2) {
  let dot = 0.0;
  let norm1 = 0.0;
  let norm2 = 0.0;

  for (const [key, rawCount1] of entriesOf(features1)) {
    const c1 = Number(rawCount1) || 0;
    norm1 += c1 * c1;
    const c2 = Number(getCount(features2, key)) || 0;
    if (c2 !== 0) {
      dot += c1 * c2;
    }
  }

  for (const [, rawCount2] of entriesOf(features2)) {
    const c2 = Number(rawCount2) || 0;
    norm2 += c2 * c2;
  }

  if (norm1 === 0 || norm2 === 0) {
    return 0.0;
  }

  return dot / Math.sqrt(norm1 * norm2);
}

export function createMoleculeFromSmiles(smiles, iterations = 3) {
  const { nodes, matrix } = smilesToGraph(smiles);
  return {
    smiles,
    summary: extractSummaryFeatures(nodes, matrix),
    wl: computeWLFeatureMap(nodes, matrix, iterations),
  };
}

/**
 * Ranks molecules against a query molecule using either:
 * - useWL = true:  WL subtree cosine similarity (higher is more similar)
 * - useWL = false: Summary feature Euclidean distance (lower is more similar)
 */
export function searchMolecules(query, database, { useWL = true, topK = 10 } = {}) {
  if (!Array.isArray(database) || topK <= 0) {
    return [];
  }

  const scored = database.map((mol) => {
    const score = useWL
      ? wlFeatureMapSimilarity(query.wl, mol.wl)
      : summaryFeatureDistance(query.summary, mol.summary);

    return {
      id: mol.id,
      smiles: mol.smiles,
      score,
    };
  });

  scored.sort((a, b) => (useWL ? b.score - a.score : a.score - b.score));
  return scored.slice(0, topK).map((item, idx) => ({
    ...item,
    rank: idx + 1,
  }));
}

export function findMatchingParenthesis(smiles, openPos) {
  let j = openPos + 1;
  let depth = 1;
  while (j < smiles.length && depth > 0) {
    if (smiles[j] === "(") depth++;
    else if (smiles[j] === ")") depth--;
    if (depth > 0) j++;
  }
  return j;
}

export function extractElementFromBracket(content) {
  let idx = 0;
  while (idx < content.length && !/[A-Z]/.test(content[idx])) {
    idx++;
  }
  if (idx >= content.length) return "C";

  let elem = content[idx];
  if (idx + 1 < content.length && /[a-z]/.test(content[idx + 1])) {
    elem += content[idx + 1];
  }
  return elem;
}

export function parseNextAtom(smiles, state) {
  const ch = smiles[state.i];

  if (ch === "C" && state.i + 1 < smiles.length && smiles[state.i + 1] === "l") {
    state.i++;
    return "Cl";
  }
  if (ch === "B" && state.i + 1 < smiles.length && smiles[state.i + 1] === "r") {
    state.i++;
    return "Br";
  }

  if ("CcOoNnFIPSs".includes(ch)) {
    return ch;
  }
  return "";
}

function processRingClosures(smiles, state, newNode, ringOpenMap, edges) {
  while (state.i + 1 < smiles.length && /[0-9]/.test(smiles[state.i + 1])) {
    state.i++;
    const ringNum = Number(smiles[state.i]);

    if (!ringOpenMap.has(ringNum)) {
      ringOpenMap.set(ringNum, newNode);
    } else {
      const startNode = ringOpenMap.get(ringNum);
      edges.push([startNode, newNode]);
      ringOpenMap.delete(ringNum);
    }
  }
}

export function extractEdges(smiles, nodesMap, edges, state, ringOpenMap) {
  let prevNode = state.currentIndex;
  let pendingDoubleBond = false;
  let pendingTripleBond = false;

  for (let i = 0; i < smiles.length; i++) {
    const ch = smiles[i];

    if (ch === "=") {
      pendingDoubleBond = true;
      continue;
    }
    if (ch === "#") {
      pendingTripleBond = true;
      continue;
    }
    if (ch === ".") {
      prevNode = 0;
      continue;
    }

    if (ch === "(") {
      const j = findMatchingParenthesis(smiles, i);
      const sub = smiles.slice(i + 1, j);
      const branchState = { i: 0, currentIndex: prevNode };
      extractEdges(sub, nodesMap, edges, branchState, ringOpenMap);
      i = j;
    } else if (ch === "[") {
      let j = i + 1;
      while (j < smiles.length && smiles[j] !== "]") {
        j++;
      }

      if (j < smiles.length) {
        const bracketContent = smiles.slice(i + 1, j);
        const atomStr = extractElementFromBracket(bracketContent);

        if (atomStr) {
          const newNode = nodesMap.size + 1;
          nodesMap.set(newNode, atomStr);

          if (prevNode !== 0) {
            edges.push([prevNode, newNode]);
            if (pendingDoubleBond) {
              edges.push([prevNode, newNode]);
              pendingDoubleBond = false;
            }
            if (pendingTripleBond) {
              edges.push([prevNode, newNode]);
              edges.push([prevNode, newNode]);
              pendingTripleBond = false;
            }
          }
          prevNode = newNode;
          state.currentIndex = newNode;

          const closeState = { i: j };
          processRingClosures(smiles, closeState, newNode, ringOpenMap, edges);
          i = closeState.i;
        } else {
          i = j;
        }
      }
    } else {
      const atomState = { i, currentIndex: prevNode };
      const atomStr = parseNextAtom(smiles, atomState);
      i = atomState.i;

      if (atomStr) {
        const normalizedAtom =
          atomStr.length === 1 && /[a-z]/.test(atomStr)
            ? atomStr.toUpperCase()
            : atomStr;

        const newNode = nodesMap.size + 1;
        nodesMap.set(newNode, normalizedAtom);

        if (prevNode !== 0) {
          edges.push([prevNode, newNode]);
          if (pendingDoubleBond) {
            edges.push([prevNode, newNode]);
            pendingDoubleBond = false;
          }
          if (pendingTripleBond) {
            edges.push([prevNode, newNode]);
            edges.push([prevNode, newNode]);
            pendingTripleBond = false;
          }
        }
        prevNode = newNode;
        state.currentIndex = newNode;

        const closeState = { i };
        processRingClosures(smiles, closeState, newNode, ringOpenMap, edges);
        i = closeState.i;
      }
    }
  }
}

export function convertToAdjacencyMatrix(nodesMap, edges) {
  const n = nodesMap.size;
  const adj = Array.from({ length: n + 1 }, () => new Int32Array(n + 1));

  for (const [u, v] of edges) {
    if (u >= 1 && u <= n && v >= 1 && v <= n) {
      adj[u][v]++;
      adj[v][u]++;
    }
  }
  return adj;
}

const FNV_OFFSET = 14695981039346656037n;
const FNV_PRIME = 1099511628211n;
const MASK_64 = 0xffffffffffffffffn;
const encoder = new TextEncoder();

export function fnv1aHash64(str) {
  let hash = FNV_OFFSET;
  const bytes = encoder.encode(str);
  for (let i = 0; i < bytes.length; i++) {
    hash ^= BigInt(bytes[i]);
    hash = (hash * FNV_PRIME) & MASK_64;
  }
  return hash;
}

export function normalizeL2(vec) {
  let normSq = 0;
  for (let i = 0; i < vec.length; i++) {
    normSq += vec[i] * vec[i];
  }
  if (normSq <= 0) return;
  const invNorm = 1 / Math.sqrt(normSq);
  for (let i = 0; i < vec.length; i++) {
    vec[i] *= invNorm;
  }
}

export function computeWLFeatureVector(nodesMap, adjMatrix, dim = 64, l2Normalize = true) {
  const numIterations = 3;
  const effectiveDim = dim <= 0 ? 1 : dim;
  const vec = new Float32Array(effectiveDim);

  const n = nodesMap.size;
  if (n <= 0 || adjMatrix.length < n + 1) {
    return vec;
  }

  const dimBig = BigInt(effectiveDim);
  let labels = new Array(n + 1).fill("");

  for (let u = 1; u <= n; u++) {
    const baseLabel = nodesMap.get(u) ?? "C";
    labels[u] = baseLabel;

    const bucket = Number(fnv1aHash64(`h0:${baseLabel}`) % dimBig);
    vec[bucket] += 1.0;
  }

  for (let iter = 1; iter <= numIterations; iter++) {
    const nextLabels = new Array(n + 1).fill("");

    for (let u = 1; u <= n; u++) {
      const neighbors = [];
      for (let v = 1; v <= n; v++) {
        if (u === v || v >= adjMatrix[u].length) continue;
        const bondOrder = adjMatrix[u][v];
        if (bondOrder > 0) {
          neighbors.push(`${bondOrder}:${labels[v]}`);
        }
      }

      neighbors.sort();
      const signature = `h${iter}|${labels[u]}|[${neighbors.join(",")}]`;
      const h = fnv1aHash64(signature);

      nextLabels[u] = h.toString();
      const bucket = Number(h % dimBig);
      vec[bucket] += 1.0;
    }

    labels = nextLabels;
  }

  if (l2Normalize) {
    normalizeL2(vec);
  }
  return vec;
}

export function smilesToWLVector(smiles, dim = 64, l2Normalize = true) {
  const nodesMap = new Map();
  const edges = [];
  const ringOpenMap = new Map();
  const state = { i: 0, currentIndex: 0 };

  extractEdges(smiles, nodesMap, edges, state, ringOpenMap);
  const adj = convertToAdjacencyMatrix(nodesMap, edges);
  return computeWLFeatureVector(nodesMap, adj, dim, l2Normalize);
}
