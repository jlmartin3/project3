import {
  extractEdges,
  convertToAdjacencyMatrix,
  smilesToWLVector,
  createMoleculeFromSmiles,
  searchMolecules,
} from "./engine.js";

const ELEMENT_COLORS = {
  C: { fill: "#334155", stroke: "#0f172a", text: "#ffffff" },
  O: { fill: "#dc2626", stroke: "#991b1b", text: "#ffffff" },
  N: { fill: "#2563eb", stroke: "#1d4ed8", text: "#ffffff" },
  S: { fill: "#eab308", stroke: "#a16207", text: "#0f172a" },
  P: { fill: "#ea580c", stroke: "#9a3412", text: "#ffffff" },
  F: { fill: "#16a34a", stroke: "#166534", text: "#ffffff" },
  Cl: { fill: "#15803d", stroke: "#14532d", text: "#ffffff" },
  Br: { fill: "#991b1b", stroke: "#7f1d1d", text: "#ffffff" },
  I: { fill: "#6b21a8", stroke: "#581c87", text: "#ffffff" },
};

const DEFAULT_COLOR = { fill: "#64748b", stroke: "#334155", text: "#ffffff" };

export function parseSmilesGraph(smiles) {
  const nodesMap = new Map();
  const edges = [];
  const ringOpenMap = new Map();
  const state = { i: 0, currentIndex: 0 };

  extractEdges(smiles, nodesMap, edges, state, ringOpenMap);
  const adjMatrix = convertToAdjacencyMatrix(nodesMap, edges);

  const n = nodesMap.size;
  const bondEdges = [];
  for (let u = 1; u <= n; u++) {
    for (let v = u + 1; v <= n; v++) {
      const order = adjMatrix[u]?.[v] ?? 0;
      if (order > 0) {
        bondEdges.push({ source: u, target: v, order });
      }
    }
  }

  const nodes = [];
  for (let id = 1; id <= n; id++) {
    nodes.push({
      id,
      element: nodesMap.get(id) ?? "C",
      x: 0,
      y: 0,
      vx: 0,
      vy: 0,
    });
  }

  return { nodes, edges: bondEdges, rawEdges: edges, adjMatrix, nodesMap };
}

export function getWLVectorDetails(smiles, dim = 64, l2Normalize = true, decimals = 6) {
  const raw = smilesToWLVector(smiles, dim, l2Normalize);
  const vector = Array.from(raw);
  const nonZero = [];

  for (let i = 0; i < vector.length; i++) {
    if (vector[i] > 0) {
      nonZero.push({ index: i, value: vector[i] });
    }
  }

  const formattedArray = `[${vector.map((v) => v.toFixed(decimals)).join(", ")}]`;
  const formattedNonZero =
    nonZero.map((entry) => `[${entry.index}]: ${entry.value.toFixed(decimals)}`).join("\n") ||
    "(all zeros)";

  return {
    dim: vector.length,
    vector,
    nonZeroCount: nonZero.length,
    formattedArray,
    formattedNonZero,
  };
}

/**
 * Streams a JSONL file where each line has:
 * { id, smiles, wl: { ... }, summary: { ... } }
 * and calls onProgress({ rowsLoaded, bytesRead }) periodically.
 */
export async function loadCoconutDataset(url = "./coconut_100k.jsonl", onProgress = null) {
  const response = await fetch(url);
  if (!response.ok) {
    throw new Error(`Failed to fetch ${url}: ${response.status} ${response.statusText}`);
  }

  const entries = [];
  let bytesRead = 0;

  const pushRow = (line) => {
    const trimmed = line.trim();
    if (!trimmed) return;
    const obj = JSON.parse(trimmed);
    if (obj && (obj.wl || obj.summary)) {
      entries.push({
        id: obj.id ?? `row_${entries.length}`,
        smiles: obj.smiles ?? "",
        wl: obj.wl ?? {},
        summary: obj.summary ?? null,
      });
    }
  };

  if (!response.body) {
    const text = await response.text();
    bytesRead = text.length;
    for (const line of text.split("\n")) {
      pushRow(line);
    }
    if (onProgress) onProgress({ rowsLoaded: entries.length, bytesRead });
    return { entries };
  }

  const reader = response.body.getReader();
  const decoder = new TextDecoder();
  let buffer = "";
  let lastReportCount = 0;

  while (true) {
    const { done, value } = await reader.read();
    if (done) break;

    bytesRead += value.byteLength;
    buffer += decoder.decode(value, { stream: true });

    let newlineIdx;
    while ((newlineIdx = buffer.indexOf("\n")) !== -1) {
      const line = buffer.slice(0, newlineIdx);
      buffer = buffer.slice(newlineIdx + 1);
      pushRow(line);
    }

    if (onProgress && entries.length - lastReportCount >= 5000) {
      lastReportCount = entries.length;
      onProgress({ rowsLoaded: entries.length, bytesRead });
    }
  }

  buffer += decoder.decode();
  if (buffer.trim()) {
    pushRow(buffer);
  }

  if (onProgress) {
    onProgress({ rowsLoaded: entries.length, bytesRead });
  }

  return { entries };
}

/**
 * Builds the query molecule from SMILES and returns top K matches
 * using either WL cosine similarity (useWL = true) or
 * summary Euclidean distance (useWL = false).
 */
export function runSimilaritySearch(smiles, entries, { useWL = true, topK = 100, iterations = 3 } = {}) {
  const query = createMoleculeFromSmiles(smiles, iterations);
  const matches = searchMolecules(query, entries, { useWL, topK });
  return { query, matches };
}

export class SmilesGraphViewer {
  constructor(canvas, options = {}) {
    this.canvas = canvas;
    this.ctx = canvas.getContext("2d");
    this.baseNodeRadius = options.nodeRadius ?? 18;
    this.onSelectNode = options.onSelectNode ?? null;

    this.nodes = [];
    this.edges = [];
    this.draggingNode = null;
    this.hoveredNode = null;
    this.animFrameId = null;

    // Camera pan & zoom (in CSS pixel space)
    this.viewWidth = canvas.clientWidth || canvas.width || 540;
    this.viewHeight = canvas.clientHeight || canvas.height || 340;
    this.dpr = window.devicePixelRatio || 1;
    this.panX = 0;
    this.panY = 0;
    this.zoom = 1;
    this.isPanning = false;
    this.panStart = { x: 0, y: 0 };

    this._resizeObserver = null;
    this.resize(false);
    this._bindEvents();
    this._observeResize();
  }

  _getEffectiveRadius() {
    if (this.nodes.length > 45) return Math.max(11, this.baseNodeRadius * 0.65);
    if (this.nodes.length > 25) return Math.max(13, this.baseNodeRadius * 0.8);
    return this.baseNodeRadius;
  }

  resize(redraw = true) {
    const rect = this.canvas.getBoundingClientRect();
    const cssW = Math.max(120, Math.round(rect.width || this.canvas.clientWidth || 540));
    const cssH = Math.max(120, Math.round(rect.height || this.canvas.clientHeight || 340));
    const dpr = window.devicePixelRatio || 1;

    const targetW = Math.round(cssW * dpr);
    const targetH = Math.round(cssH * dpr);

    if (
      this.canvas.width !== targetW ||
      this.canvas.height !== targetH ||
      this.dpr !== dpr
    ) {
      this.canvas.width = targetW;
      this.canvas.height = targetH;
      this.dpr = dpr;
      this.viewWidth = cssW;
      this.viewHeight = cssH;
      if (redraw) {
        this._render();
      }
    }
  }

  _observeResize() {
    if (typeof ResizeObserver !== "undefined") {
      this._resizeObserver = new ResizeObserver(() => {
        this.resize(true);
      });
      this._resizeObserver.observe(this.canvas);
    }
  }

  resetView() {
    this.panX = 0;
    this.panY = 0;
    this.zoom = 1;
    this._render();
  }

  _getLayoutBounds() {
    // Expand the logical space nodes can spread across
    const boxW = Math.max(this.viewWidth * 1.6, 950);
    const boxH = Math.max(this.viewHeight * 1.6, 850);
    return { boxW, boxH };
  }

  setGraph(nodes, edges) {
    this.resize(false);
    this.panX = 0;
    this.panY = 0;
    this.zoom = 1;

    const { boxW, boxH } = this._getLayoutBounds();
    const cx = boxW / 2;
    const cy = boxH / 2;
    const spreadX = boxW * 20;
    const spreadY = boxH * 20;

    this.nodes = nodes.map((node, idx) => {
      const angle = (2 * Math.PI * idx) / Math.max(nodes.length, 1);
      const jitter = ((idx % 7) - 3) * 6;
      return {
        ...node,
        x: cx + Math.cos(angle) * spreadX + jitter,
        y: cy + Math.sin(angle) * spreadY - jitter,
        vx: 0,
        vy: 0,
      };
    });

    this.edges = edges.map((e) => ({ ...e }));
    this.draggingNode = null;
    this.hoveredNode = null;

    const steps = this.nodes.length > 40 ? 260 : 160;
    this._startSimulation(steps);
  }

  _startSimulation(steps = 120) {
    if (this.animFrameId) {
      cancelAnimationFrame(this.animFrameId);
    }

    let remaining = steps;
    const tick = () => {
      if (remaining > 0) {
        this._stepLayout();
        remaining--;
      }
      this._render();
      if (remaining > 0 || this.draggingNode) {
        this.animFrameId = requestAnimationFrame(tick);
      } else {
        this.animFrameId = null;
      }
    };
    this.animFrameId = requestAnimationFrame(tick);
  }

  _stepLayout() {
    const n = this.nodes.length;
    if (n === 0) return;
    const { boxW, boxH } = this._getLayoutBounds();

    const cx = boxW / 2;
    const cy = boxH / 2;

    // Scale layout spacing slightly with molecule size so large graphs spread out
    const sizeFactor = n > 20 ? Math.min(1.85, 1 + (n - 20) * 0.014) : 1;
    const repulsion = 5200 * sizeFactor;
    const springLength = 78 * Math.min(1.5, 1 + Math.max(0, n - 20) * 0.008);
    const springK = 0.042;
    const centerGravity = n > 35 ? 0.0035 : 0.01;
    const damping = 0.8;

    for (let i = 0; i < n; i++) {
      for (let j = i + 1; j < n; j++) {
        const a = this.nodes[i];
        const b = this.nodes[j];
        let dx = b.x - a.x;
        let dy = b.y - a.y;
        let distSq = dx * dx + dy * dy;
        if (distSq < 4) distSq = 4;
        const dist = Math.sqrt(distSq);
        const force = Math.min(45, repulsion / distSq);
        const fx = (dx / dist) * force;
        const fy = (dy / dist) * force;

        if (a !== this.draggingNode) {
          a.vx -= fx;
          a.vy -= fy;
        }
        if (b !== this.draggingNode) {
          b.vx += fx;
          b.vy += fy;
        }
      }
    }

    const byId = new Map(this.nodes.map((nd) => [nd.id, nd]));
    for (const edge of this.edges) {
      const a = byId.get(edge.source);
      const b = byId.get(edge.target);
      if (!a || !b) continue;

      const dx = b.x - a.x;
      const dy = b.y - a.y;
      const dist = Math.max(Math.hypot(dx, dy), 0.001);
      const displacement = dist - springLength;
      const force = springK * displacement;
      const fx = (dx / dist) * force;
      const fy = (dy / dist) * force;

      if (a !== this.draggingNode) {
        a.vx += fx;
        a.vy += fy;
      }
      if (b !== this.draggingNode) {
        b.vx -= fx;
        b.vy -= fy;
      }
    }

    const pad = this._getEffectiveRadius() + 5;
    for (const node of this.nodes) {
      if (node === this.draggingNode) {
        node.vx = 0;
        node.vy = 0;
        continue;
      }
      node.vx = (node.vx + (cx - node.x) * centerGravity) * damping;
      node.vy = (node.vy + (cy - node.y) * centerGravity) * damping;
      node.x = Math.max(pad, Math.min(boxW - pad, node.x + node.vx));
      node.y = Math.max(pad, Math.min(boxH - pad, node.y + node.vy));
    }
  }

  _drawBond(a, b, order, radius) {
    const ctx = this.ctx;
    const dx = b.x - a.x;
    const dy = b.y - a.y;
    const len = Math.hypot(dx, dy) || 1;
    const nx = -dy / len;
    const ny = dx / len;

    const spacing = Math.max(4, radius * 0.3);
    const offsets =
      order === 1 ? [0] : order === 2 ? [-spacing / 2, spacing / 2] : [-spacing, 0, spacing];

    ctx.save();
    ctx.strokeStyle = "#475569";
    ctx.lineWidth = 2;

    for (const off of offsets) {
      ctx.beginPath();
      ctx.moveTo(a.x + nx * off, a.y + ny * off);
      ctx.lineTo(b.x + nx * off, b.y + ny * off);
      ctx.stroke();
    }
    ctx.restore();
  }

  _render() {
    const ctx = this.ctx;
    const width = this.viewWidth;
    const height = this.viewHeight;

    ctx.save();
    ctx.scale(this.dpr, this.dpr);
    ctx.clearRect(0, 0, width, height);

    ctx.strokeStyle = "#f1f5f9";
    ctx.lineWidth = 1;
    for (let x = 0; x < width; x += 32) {
      ctx.beginPath();
      ctx.moveTo(x, 0);
      ctx.lineTo(x, height);
      ctx.stroke();
    }
    for (let y = 0; y < height; y += 32) {
      ctx.beginPath();
      ctx.moveTo(0, y);
      ctx.lineTo(width, y);
      ctx.stroke();
    }

    if (this.nodes.length === 0) {
      ctx.fillStyle = "#64748b";
      ctx.font = "14px system-ui, sans-serif";
      ctx.textAlign = "center";
      ctx.fillText("Enter a SMILES string and click Search.", width / 2, height / 2);
      ctx.restore();
      return;
    }

    const { boxW, boxH } = this._getLayoutBounds();
    const baseScale = Math.min(this.viewWidth / boxW, this.viewHeight / boxH);
    const offsetX = (this.viewWidth - boxW * baseScale) / 2;
    const offsetY = (this.viewHeight - boxH * baseScale) / 2;

    // Apply pan & zoom around center
    ctx.translate(this.viewWidth / 2 + this.panX, this.viewHeight / 2 + this.panY);
    ctx.scale(this.zoom, this.zoom);
    ctx.translate(-this.viewWidth / 2, -this.viewHeight / 2);
    ctx.translate(offsetX, offsetY);
    ctx.scale(baseScale, baseScale);

    const radius = this._getEffectiveRadius();
    const showIdLabels = this.nodes.length <= 35 || this.zoom >= 1.15;
    const byId = new Map(this.nodes.map((nd) => [nd.id, nd]));

    for (const edge of this.edges) {
      const a = byId.get(edge.source);
      const b = byId.get(edge.target);
      if (a && b) {
        this._drawBond(a, b, edge.order, radius);
      }
    }

    for (const node of this.nodes) {
      const palette = ELEMENT_COLORS[node.element] ?? DEFAULT_COLOR;
      const isHovered = this.hoveredNode && this.hoveredNode.id === node.id;

      ctx.beginPath();
      ctx.arc(node.x, node.y, radius + (isHovered ? 2.5 : 0), 0, Math.PI * 2);
      ctx.fillStyle = palette.fill;
      ctx.fill();
      ctx.lineWidth = isHovered ? 3 : 1.8;
      ctx.strokeStyle = isHovered ? "#0f172a" : palette.stroke;
      ctx.stroke();

      ctx.fillStyle = palette.text;
      ctx.font = `bold ${Math.max(10, Math.round(radius * 0.68))}px system-ui, sans-serif`;
      ctx.textAlign = "center";
      ctx.textBaseline = "middle";
      ctx.fillText(node.element, node.x, node.y - 0.5);

      if (showIdLabels || isHovered) {
        ctx.fillStyle = "#334155";
        ctx.font = "10px monospace";
        ctx.fillText(`#${node.id}`, node.x, node.y - radius - 6);
      }
    }

    ctx.restore();
  }

  _clientToWorld(clientX, clientY) {
    const rect = this.canvas.getBoundingClientRect();
    const sx = clientX - rect.left;
    const sy = clientY - rect.top;
    const cx = this.viewWidth / 2;
    const cy = this.viewHeight / 2;

    // Reverse zoom & pan around canvas center
    const unzoomedX = (sx - cx - this.panX) / this.zoom + cx;
    const unzoomedY = (sy - cy - this.panY) / this.zoom + cy;

    // Reverse baseScale & offset into { boxW, boxH } coordinates
    const { boxW, boxH } = this._getLayoutBounds();
    const baseScale = Math.min(this.viewWidth / boxW, this.viewHeight / boxH) || 1;
    const offsetX = (this.viewWidth - boxW * baseScale) / 2;
    const offsetY = (this.viewHeight - boxH * baseScale) / 2;

    return {
      wx: (unzoomedX - offsetX) / baseScale,
      wy: (unzoomedY - offsetY) / baseScale,
      sx,
      sy,
    };
  }

  _getNodeAt(clientX, clientY) {
    const { wx, wy } = this._clientToWorld(clientX, clientY);
    const hitR = this._getEffectiveRadius() + 4;

    for (let i = this.nodes.length - 1; i >= 0; i--) {
      const nd = this.nodes[i];
      const dx = wx - nd.x;
      const dy = wy - nd.y;
      if (dx * dx + dy * dy <= hitR * hitR) {
        return nd;
      }
    }
    return null;
  }

  _bindEvents() {
    this.canvas.addEventListener("mousedown", (e) => {
      const hit = this._getNodeAt(e.clientX, e.clientY);
      if (hit) {
        this.draggingNode = hit;
        if (this.onSelectNode) this.onSelectNode(hit);
        this._startSimulation(70);
      } else {
        this.isPanning = true;
        this.panStart = { x: e.clientX - this.panX, y: e.clientY - this.panY };
        this.canvas.style.cursor = "grabbing";
      }
    });

    this.canvas.addEventListener(
      "wheel",
      (e) => {
        e.preventDefault();
        const factor = e.deltaY < 0 ? 1.12 : 0.89;
        this.zoom = Math.max(0.35, Math.min(4.0, this.zoom * factor));
        this._render();
      },
      { passive: false }
    );

    this.canvas.addEventListener("dblclick", () => {
      this.resetView();
    });

    window.addEventListener("mousemove", (e) => {
      if (this.draggingNode) {
        const { wx, wy } = this._clientToWorld(e.clientX, e.clientY);
        this.draggingNode.x = wx;
        this.draggingNode.y = wy;
        this._render();
        return;
      }

      if (this.isPanning) {
        this.panX = e.clientX - this.panStart.x;
        this.panY = e.clientY - this.panStart.y;
        this._render();
        return;
      }

      const hit = this._getNodeAt(e.clientX, e.clientY);
      if (hit !== this.hoveredNode) {
        this.hoveredNode = hit;
        this.canvas.style.cursor = hit ? "grab" : "default";
        this._render();
      }
    });

    window.addEventListener("mouseup", () => {
      if (this.draggingNode) {
        this.draggingNode = null;
        this._startSimulation(70);
      }
      if (this.isPanning) {
        this.isPanning = false;
        this.canvas.style.cursor = this.hoveredNode ? "grab" : "default";
      }
    });
  }
}

export function renderSmilesIntoViewer(viewer, smiles) {
  const { nodes, edges } = parseSmilesGraph(smiles);
  viewer.setGraph(nodes, edges);
  return { nodeCount: nodes.length, edgeCount: edges.length };
}
