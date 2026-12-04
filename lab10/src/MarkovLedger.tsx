import React, { useMemo, useState } from "react";
import "./markov-ledger.css";

export type Base = "A" | "C" | "G" | "T";
export type Matrix4x4 = Record<Base, Record<Base, number>>;
export type ZeroPolicy = "floor" | "pseudocount" | "strict";

export interface SelectedTransition {
  from: Base;
  to: Base;
}

export interface TransitionStep {
  step: number;
  from: Base;
  to: Base;
  dinucleotide: string;
  p: number;
  b: number;
  score: number;
  runningScore: number;
}

export interface WindowScore {
  index: number;
  start: number;
  end: number;
  sequence: string;
  totalScore: number;
  steps: TransitionStep[];
}

export interface AnalysisResult {
  s0: string;
  s1: string;
  target: string;
  windowSize: number;
  zeroPolicy: ZeroPolicy;
  countsObserved: Matrix4x4;
  countsExpected: Matrix4x4;
  probObserved: Matrix4x4;
  probExpected: Matrix4x4;
  llm: Matrix4x4;
  windows: WindowScore[];
  bestWindowIndex: number;
}

const BASES: readonly Base[] = ["A", "C", "G", "T"];

const DEFAULT_S0 = "ACGTATCGATTCGATATCATACACGTAT";
const DEFAULT_S1 = "ACGTAATCCTATCTTACTATTCTACTCAGTCCC";
const DEFAULT_TARGET = "AGTCAATGGCTAAGCTAAGCCATTA";
const DEFAULT_WINDOW_SIZE = 11;

const NODE_COORDS: Record<Base, { x: number; y: number }> = {
  A: { x: 115, y: 65 },
  T: { x: 265, y: 65 },
  G: { x: 115, y: 195 },
  C: { x: 265, y: 195 },
};

function createZeroMatrix(): Matrix4x4 {
  return {
    A: { A: 0, C: 0, G: 0, T: 0 },
    C: { A: 0, C: 0, G: 0, T: 0 },
    G: { A: 0, C: 0, G: 0, T: 0 },
    T: { A: 0, C: 0, G: 0, T: 0 },
  };
}

function isBase(ch: string): ch is Base {
  return ch === "A" || ch === "C" || ch === "G" || ch === "T";
}

function cleanSequence(raw: string): string {
  return raw.toUpperCase().replace(/[^ACGT]/g, "");
}

function validateSequence(raw: string, label: string): string | null {
  const cleaned = cleanSequence(raw);
  if (cleaned.length < 2) {
    return `${label} must contain at least 2 valid bases (A, C, G, T).`;
  }
  return null;
}

export function countTransitions(seq: string): Matrix4x4 {
  const counts = createZeroMatrix();
  for (let i = 0; i < seq.length - 1; i++) {
    const f = seq[i];
    const t = seq[i + 1];
    if (isBase(f) && isBase(t)) {
      counts[f][t] += 1;
    }
  }
  return counts;
}

export function normalizeTransitions(
  counts: Matrix4x4,
  policy: ZeroPolicy
): Matrix4x4 {
  const probs = createZeroMatrix();
  const add = policy === "pseudocount" ? 1 : 0;

  for (const f of BASES) {
    let rowTotal = 0;
    for (const t of BASES) {
      rowTotal += counts[f][t] + add;
    }
    for (const t of BASES) {
      probs[f][t] = rowTotal > 0 ? (counts[f][t] + add) / rowTotal : 0;
    }
  }
  return probs;
}

export function computeLLM(
  probObserved: Matrix4x4,
  probExpected: Matrix4x4,
  policy: ZeroPolicy
): Matrix4x4 {
  const llm = createZeroMatrix();
  const eps = 1e-6;

  for (const f of BASES) {
    for (const t of BASES) {
      const p = probObserved[f][t];
      const b = probExpected[f][t];

      if (policy === "strict") {
        if (p <= 0) {
          llm[f][t] = -Infinity;
        } else if (b <= 0) {
          llm[f][t] = Infinity;
        } else {
          llm[f][t] = Math.log2(p / b);
        }
      } else {
        const pSafe = p > 0 ? p : eps;
        const bSafe = b > 0 ? b : eps;
        llm[f][t] = Math.log2(pSafe / bSafe);
      }
    }
  }
  return llm;
}

export function scoreSlidingWindows(
  target: string,
  windowSize: number,
  probObserved: Matrix4x4,
  probExpected: Matrix4x4,
  llm: Matrix4x4
): { windows: WindowScore[]; bestWindowIndex: number } {
  const windows: WindowScore[] = [];
  const effectiveW = Math.max(2, Math.min(windowSize, target.length));

  for (let start = 0; start + effectiveW <= target.length; start++) {
    const end = start + effectiveW;
    const sub = target.slice(start, end);
    const steps: TransitionStep[] = [];
    let running = 0;

    for (let k = 0; k < sub.length - 1; k++) {
      const from = sub[k];
      const to = sub[k + 1];
      if (!isBase(from) || !isBase(to)) continue;

      const rawScore = llm[from][to];
      const stepScore = Number.isFinite(rawScore) ? rawScore : rawScore > 0 ? 10 : -10;
      running += stepScore;

      steps.push({
        step: k + 1,
        from,
        to,
        dinucleotide: `${from}${to}`,
        p: probObserved[from][to],
        b: probExpected[from][to],
        score: stepScore,
        runningScore: running,
      });
    }

    windows.push({
      index: start,
      start: start + 1,
      end,
      sequence: sub,
      totalScore: running,
      steps,
    });
  }

  let bestWindowIndex = 0;
  for (let i = 1; i < windows.length; i++) {
    if (windows[i].totalScore > windows[bestWindowIndex].totalScore) {
      bestWindowIndex = i;
    }
  }

  return { windows, bestWindowIndex };
}

export function runMarkovAnalysis(
  rawS0: string,
  rawS1: string,
  rawTarget: string,
  windowSize: number,
  zeroPolicy: ZeroPolicy
): AnalysisResult {
  const s0 = cleanSequence(rawS0);
  const s1 = cleanSequence(rawS1);
  const target = cleanSequence(rawTarget);

  const countsObserved = countTransitions(s0);
  const countsExpected = countTransitions(s1);
  const probObserved = normalizeTransitions(countsObserved, zeroPolicy);
  const probExpected = normalizeTransitions(countsExpected, zeroPolicy);
  const llm = computeLLM(probObserved, probExpected, zeroPolicy);
  const { windows, bestWindowIndex } = scoreSlidingWindows(
    target,
    windowSize,
    probObserved,
    probExpected,
    llm
  );

  return {
    s0,
    s1,
    target,
    windowSize,
    zeroPolicy,
    countsObserved,
    countsExpected,
    probObserved,
    probExpected,
    llm,
    windows,
    bestWindowIndex,
  };
}

function formatScore(val: number): string {
  if (!Number.isFinite(val)) return val > 0 ? "+∞" : "-∞";
  const sign = val > 0 ? "+" : "";
  return `${sign}${val.toFixed(2)}`;
}

function getEdgePath(from: Base, to: Base): { d: string; labelX: number; labelY: number } {
  const a = NODE_COORDS[from];
  const b = NODE_COORDS[to];
  const r = 22;

  if (from === to) {
    const dx = from === "A" || from === "G" ? -34 : 34;
    const dy = from === "A" || from === "T" ? -28 : 28;
    return {
      d: `M ${a.x + dx * 0.45} ${a.y + dy * 0.45} C ${a.x + dx * 1.4} ${a.y + dy * 1.2}, ${a.x + dx * 1.2} ${a.y + dy * 1.5}, ${a.x + dx * 0.3} ${a.y + dy * 0.65}`,
      labelX: a.x + dx * 1.15,
      labelY: a.y + dy * 1.15,
    };
  }

  const vx = b.x - a.x;
  const vy = b.y - a.y;
  const len = Math.hypot(vx, vy) || 1;
  const ux = vx / len;
  const uy = vy / len;
  const nx = -uy;
  const ny = ux;

  const startX = a.x + ux * r + nx * 6;
  const startY = a.y + uy * r + ny * 6;
  const endX = b.x - ux * r + nx * 6;
  const endY = b.y - uy * r + ny * 6;

  const midX = (startX + endX) / 2 + nx * 16;
  const midY = (startY + endY) / 2 + ny * 16;

  return {
    d: `M ${startX.toFixed(1)} ${startY.toFixed(1)} Q ${midX.toFixed(1)} ${midY.toFixed(1)} ${endX.toFixed(1)} ${endY.toFixed(1)}`,
    labelX: (startX + midX + endX) / 3 + nx * 5,
    labelY: (startY + midY + endY) / 3 + ny * 5,
  };
}

interface AutomatonCardProps {
  title: string;
  subtitle: string;
  matrix: Matrix4x4;
  selected: SelectedTransition | null;
  hovered: SelectedTransition | null;
  onHover: (t: SelectedTransition | null) => void;
  onSelect: (t: SelectedTransition) => void;
}

const AutomatonCard: React.FC<AutomatonCardProps> = ({
  title,
  subtitle,
  matrix,
  selected,
  hovered,
  onHover,
  onSelect,
}) => {
  const active = hovered ?? selected;

  const isActiveEdge = (f: Base, t: Base): boolean =>
    active?.from === f && active?.to === t;

  const isActiveNode = (b: Base): boolean =>
    active?.from === b || active?.to === b;

  return (
    <div className="automaton-card">
      <h4>
        <span>{title}</span>
        <span className="note">{subtitle}</span>
      </h4>
      <svg className="automaton-svg" viewBox="0 0 380 260" role="img" aria-label={title}>
        <defs>
          <marker
            id={`arrow-${title.replace(/\W+/g, "")}`}
            markerWidth="7"
            markerHeight="7"
            refX="5"
            refY="3.5"
            orient="auto"
          >
            <polygon points="0 0, 7 3.5, 0 7" fill="var(--muted)" />
          </marker>
          <marker
            id={`arrow-active-${title.replace(/\W+/g, "")}`}
            markerWidth="7"
            markerHeight="7"
            refX="5"
            refY="3.5"
            orient="auto"
          >
            <polygon points="0 0, 7 3.5, 0 7" fill="var(--accent)" />
          </marker>
        </defs>

        {BASES.map((f) =>
          BASES.map((t) => {
            const prob = matrix[f][t];
            if (prob <= 0) return null;
            const { d, labelX, labelY } = getEdgePath(f, t);
            const highlighted = isActiveEdge(f, t);
            const dimmed = Boolean(active && !highlighted);
            const strokeW = 1.1 + prob * 3.4;
            const markerId = highlighted
              ? `url(#arrow-active-${title.replace(/\W+/g, "")})`
              : `url(#arrow-${title.replace(/\W+/g, "")})`;

            return (
              <g
                key={`${f}->${t}`}
                onMouseEnter={() => onHover({ from: f, to: t })}
                onMouseLeave={() => onHover(null)}
                onClick={() => onSelect({ from: f, to: t })}
              >
                <path
                  d={d}
                  className={`edge-path ${highlighted ? "active" : ""} ${dimmed ? "dim" : ""}`}
                  strokeWidth={highlighted ? strokeW + 1 : strokeW}
                  markerEnd={markerId}
                />
                <text
                  x={labelX}
                  y={labelY}
                  textAnchor="middle"
                  className={`edge-label ${highlighted ? "active" : ""}`}
                  opacity={dimmed ? 0.35 : 1}
                >
                  {prob.toFixed(2)}
                </text>
              </g>
            );
          })
        )}

        {BASES.map((b) => {
          const coords = NODE_COORDS[b];
          return (
            <g key={b}>
              <circle
                cx={coords.x}
                cy={coords.y}
                r={22}
                className={`node-circle ${isActiveNode(b) ? "active" : ""}`}
              />
              <text x={coords.x} y={coords.y} className="node-label">
                {b}
              </text>
            </g>
          );
        })}
      </svg>
    </div>
  );
};

interface MatrixTableProps {
  title: string;
  caption: string;
  matrix: Matrix4x4;
  mode: "count" | "prob" | "llm";
  showRowTotals?: boolean;
  selected: SelectedTransition | null;
  hovered: SelectedTransition | null;
  onHover: (t: SelectedTransition | null) => void;
  onSelect: (t: SelectedTransition) => void;
}

const MatrixTable: React.FC<MatrixTableProps> = ({
  title,
  caption,
  matrix,
  mode,
  showRowTotals = false,
  selected,
  hovered,
  onHover,
  onSelect,
}) => {
  const active = hovered ?? selected;

  const formatCell = (val: number): string => {
    if (mode === "count") return String(Math.round(val));
    if (mode === "prob") return val.toFixed(2);
    return formatScore(val);
  };

  const cellClass = (f: Base, t: Base, val: number): string => {
    const classes = ["interactive-cell"];
    if (active?.from === f && active?.to === t) classes.push("selected");
    if (mode === "llm") {
      if (val > 0.25) classes.push("pos");
      else if (val < -0.25) classes.push("neg");
    }
    return classes.join(" ");
  };

  return (
    <div className="table-wrap">
      <h3>{title}</h3>
      <table>
        <thead>
          <tr>
            <th className="base">From \ To</th>
            {BASES.map((t) => (
              <th key={t}>{t}</th>
            ))}
            {showRowTotals && <th>Row Sum</th>}
          </tr>
        </thead>
        <tbody>
          {BASES.map((f) => {
            const rowSum = BASES.reduce((acc, t) => acc + matrix[f][t], 0);
            return (
              <tr key={f}>
                <td className="base">{f}</td>
                {BASES.map((t) => (
                  <td
                    key={t}
                    className={cellClass(f, t, matrix[f][t])}
                    onMouseEnter={() => onHover({ from: f, to: t })}
                    onMouseLeave={() => onHover(null)}
                    onClick={() => onSelect({ from: f, to: t })}
                    title={`Transition ${f} → ${t}`}
                  >
                    {formatCell(matrix[f][t])}
                  </td>
                ))}
                {showRowTotals && (
                  <td>{mode === "count" ? rowSum : rowSum.toFixed(2)}</td>
                )}
              </tr>
            );
          })}
        </tbody>
        <caption>{caption}</caption>
      </table>
    </div>
  );
};

export const MarkovLedger: React.FC = () => {
  const [theme, setTheme] = useState<"auto" | "light" | "dark">("auto");
  const [s0Input, setS0Input] = useState<string>(DEFAULT_S0);
  const [s1Input, setS1Input] = useState<string>(DEFAULT_S1);
  const [targetInput, setTargetInput] = useState<string>(DEFAULT_TARGET);
  const [windowSizeInput, setWindowSizeInput] = useState<number>(DEFAULT_WINDOW_SIZE);
  const [zeroPolicy, setZeroPolicy] = useState<ZeroPolicy>("floor");
  const [errorMsg, setErrorMsg] = useState<string>("");

  const [applied, setApplied] = useState<AnalysisResult>(() =>
    runMarkovAnalysis(
      DEFAULT_S0,
      DEFAULT_S1,
      DEFAULT_TARGET,
      DEFAULT_WINDOW_SIZE,
      "floor"
    )
  );

  const [hoveredTransition, setHoveredTransition] = useState<SelectedTransition | null>(null);
  const [selectedTransition, setSelectedTransition] = useState<SelectedTransition | null>({
    from: "A",
    to: "C",
  });

  const [hoveredWindowIdx, setHoveredWindowIdx] = useState<number | null>(null);
  const [tooltipPos, setTooltipPos] = useState<{ x: number; y: number }>({ x: 0, y: 0 });
  const [openWindows, setOpenWindows] = useState<Record<number, boolean>>({ 0: true });

  const toggleTheme = () => {
    const next = theme === "dark" ? "light" : "dark";
    setTheme(next);
    document.documentElement.setAttribute("data-theme", next);
  };

  const handleCalculate = (e?: React.FormEvent) => {
    if (e) e.preventDefault();
    const err0 = validateSequence(s0Input, "Observed sequence (s0)");
    const err1 = validateSequence(s1Input, "Expected sequence (s1)");
    const errT = validateSequence(targetInput, "Target sequence (S)");
    const combinedErr = err0 || err1 || errT || "";

    if (combinedErr) {
      setErrorMsg(combinedErr);
      return;
    }

    const cleanedTarget = cleanSequence(targetInput);
    const clampedW = Math.max(2, Math.min(Number(windowSizeInput) || 11, cleanedTarget.length));

    setErrorMsg("");
    setWindowSizeInput(clampedW);
    setApplied(
      runMarkovAnalysis(s0Input, s1Input, targetInput, clampedW, zeroPolicy)
    );
  };

  const handleResetDefaults = () => {
    setS0Input(DEFAULT_S0);
    setS1Input(DEFAULT_S1);
    setTargetInput(DEFAULT_TARGET);
    setWindowSizeInput(DEFAULT_WINDOW_SIZE);
    setZeroPolicy("floor");
    setErrorMsg("");
    setApplied(
      runMarkovAnalysis(
        DEFAULT_S0,
        DEFAULT_S1,
        DEFAULT_TARGET,
        DEFAULT_WINDOW_SIZE,
        "floor"
      )
    );
  };

  const activeTransition = hoveredTransition ?? selectedTransition;

  const chartMetrics = useMemo(() => {
    const scores = applied.windows.map((w) => w.totalScore);
    const maxAbs = Math.max(1, ...scores.map((s) => Math.abs(s)));
    const pad = maxAbs * 0.18;
    const minY = -(maxAbs + pad);
    const maxY = maxAbs + pad;
    return { minY, maxY };
  }, [applied.windows]);

  const bestWindow = applied.windows[applied.bestWindowIndex];

  const svgWidth = 860;
  const svgHeight = 250;
  const margin = { top: 20, right: 24, bottom: 42, left: 56 };
  const plotW = svgWidth - margin.left - margin.right;
  const plotH = svgHeight - margin.top - margin.bottom;

  const yToPx = (val: number): number => {
    const ratio = (val - chartMetrics.minY) / (chartMetrics.maxY - chartMetrics.minY || 1);
    return margin.top + plotH - ratio * plotH;
  };

  const zeroY = yToPx(0);

  return (
    <div className="page">
      <header className="masthead">
        <div className="dateline">
          <span>Bioinformatics Dispatch · Lab Edition</span>
          <span>First-Order Markov &amp; Log-Likelihood Ledger</span>
          <button type="button" className="theme-btn" onClick={toggleTheme}>
            Toggle Ink / Paper
          </button>
        </div>
        <h1 className="nameplate">The Markov Ledger</h1>
        <p className="tagline">
          Dinucleotide Transition Automata, Observed vs. Expected Matrices &amp; Sliding-Window LLM Scores
        </p>
      </header>

      <section>
        <p className="kicker">Methodology Shift</p>
        <h2>From Position Columns to Adjacent Base Transitions</h2>
        <p className="deck">
          Tracking how nucleotide <em>f</em> transitions to nucleotide <em>t</em> across observed and background sequences.
        </p>
        <div className="two-col">
          <p className="lede">
            Unlike the previous motif lab that scored bases independently at each column position, first-order
            Markov transition analysis captures local dinucleotide dependencies (<em>f</em> → <em>t</em>) along a
            sequence. We count transitions separately for the observed sequence <code>s0</code> (Matrix{" "}
            <code>p</code>) and expected/background sequence <code>s1</code> (Matrix <code>b</code>).
          </p>
          <p>
            For each transition pair (<em>f</em>, <em>t</em>), the Log-Likelihood Matrix compares observed and
            expected transition probabilities on a base-2 logarithmic scale. Hovering or clicking any cell or
            diagram edge synchronizes selection across all views below.
          </p>
        </div>
        <div className="formula">
          LLM(f, t) = log2( p(f → t) / b(f → t) ) &nbsp;&nbsp;|&nbsp;&nbsp; Window Score = Σ LLM(S[k], S[k+1])
        </div>
      </section>

      <section>
        <p className="kicker">Sequence Inputs</p>
        <h2>Configure Sequences &amp; Scoring Parameters</h2>
        <form onSubmit={handleCalculate}>
          <label htmlFor="s0-input">Observed Sequence (s0 → Matrix p)</label>
          <textarea
            id="s0-input"
            value={s0Input}
            onChange={(e) => setS0Input(e.target.value)}
          />

          <label htmlFor="s1-input">Expected / Background Sequence (s1 → Matrix b)</label>
          <textarea
            id="s1-input"
            value={s1Input}
            onChange={(e) => setS1Input(e.target.value)}
          />

          <label htmlFor="target-input">Target Sequence (S) for Sliding Window</label>
          <input
            id="target-input"
            type="text"
            value={targetInput}
            onChange={(e) => setTargetInput(e.target.value)}
          />

          <div className="controls-grid">
            <div>
              <label htmlFor="window-size">Sliding Window Size (W)</label>
              <input
                id="window-size"
                type="number"
                min={2}
                max={100}
                value={windowSizeInput}
                onChange={(e) => setWindowSizeInput(Number(e.target.value))}
              />
            </div>

            <div>
              <label htmlFor="zero-policy">Zero-Probability Handling</label>
              <select
                id="zero-policy"
                value={zeroPolicy}
                onChange={(e) => setZeroPolicy(e.target.value as ZeroPolicy)}
              >
                <option value="floor">Zero-Safe Floor (ε = 1e-6)</option>
                <option value="pseudocount">Laplace Pseudocount (+1 per cell)</option>
                <option value="strict">Strict Raw (±∞ on zero ratio)</option>
              </select>
            </div>
          </div>

          <div className="btn-row">
            <button type="submit">Compute Matrices &amp; Windows</button>
            <button type="button" className="secondary" onClick={handleResetDefaults}>
              Reset Slide Defaults
            </button>
            {activeTransition && (
              <span className="note">
                Focused transition: <strong>{activeTransition.from} → {activeTransition.to}</strong> · p ={" "}
                {applied.probObserved[activeTransition.from][activeTransition.to].toFixed(2)} · b ={" "}
                {applied.probExpected[activeTransition.from][activeTransition.to].toFixed(2)} · LLM ={" "}
                {formatScore(applied.llm[activeTransition.from][activeTransition.to])}
              </span>
            )}
          </div>
          {errorMsg && <div className="error">{errorMsg}</div>}
        </form>
      </section>

      <section>
        <p className="kicker">State Automata</p>
        <h2>4-Base Markov Transition Diagrams</h2>
        <p className="note">
          Edge thickness scales with transition probability. Click any arrow to lock its highlight across the
          matrices; click again or hover another edge to inspect.
        </p>
        <div className="automata-grid">
          <AutomatonCard
            title="Observed (Matrix p)"
            subtitle={`s0 (${applied.s0.length} bp)`}
            matrix={applied.probObserved}
            selected={selectedTransition}
            hovered={hoveredTransition}
            onHover={setHoveredTransition}
            onSelect={(t) =>
              setSelectedTransition((prev) =>
                prev && prev.from === t.from && prev.to === t.to ? null : t
              )
            }
          />
          <AutomatonCard
            title="Expected (Matrix b)"
            subtitle={`s1 (${applied.s1.length} bp)`}
            matrix={applied.probExpected}
            selected={selectedTransition}
            hovered={hoveredTransition}
            onHover={setHoveredTransition}
            onSelect={(t) =>
              setSelectedTransition((prev) =>
                prev && prev.from === t.from && prev.to === t.to ? null : t
              )
            }
          />
        </div>
      </section>

      <section>
        <p className="kicker">Transition &amp; Log-Likelihood Tables</p>
        <h2>Counts, Probabilities &amp; LLM Matrix</h2>
        <div className="controls-grid">
          <MatrixTable
            title="Observed Counts — counts(D+)"
            caption="Adjacent dinucleotide counts from sequence s0."
            matrix={applied.countsObserved}
            mode="count"
            showRowTotals
            selected={selectedTransition}
            hovered={hoveredTransition}
            onHover={setHoveredTransition}
            onSelect={(t) => setSelectedTransition(t)}
          />
          <MatrixTable
            title="Expected Counts — counts(D-)"
            caption="Adjacent dinucleotide counts from sequence s1."
            matrix={applied.countsExpected}
            mode="count"
            showRowTotals
            selected={selectedTransition}
            hovered={hoveredTransition}
            onHover={setHoveredTransition}
            onSelect={(t) => setSelectedTransition(t)}
          />
        </div>

        <div className="controls-grid">
          <MatrixTable
            title="Matrix p (Observed Transition Probabilities)"
            caption="Row-normalized transition probabilities from s0."
            matrix={applied.probObserved}
            mode="prob"
            showRowTotals
            selected={selectedTransition}
            hovered={hoveredTransition}
            onHover={setHoveredTransition}
            onSelect={(t) => setSelectedTransition(t)}
          />
          <MatrixTable
            title="Matrix b (Expected Transition Probabilities)"
            caption="Row-normalized transition probabilities from s1."
            matrix={applied.probExpected}
            mode="prob"
            showRowTotals
            selected={selectedTransition}
            hovered={hoveredTransition}
            onHover={setHoveredTransition}
            onSelect={(t) => setSelectedTransition(t)}
          />
        </div>

        <MatrixTable
          title="LLM = log2( p / b ) Log-Likelihood Matrix"
          caption="Positive values (green) indicate transitions more frequent in observed s0; negative values (crimson) favor s1."
          matrix={applied.llm}
          mode="llm"
          selected={selectedTransition}
          hovered={hoveredTransition}
          onHover={setHoveredTransition}
          onSelect={(t) => setSelectedTransition(t)}
        />
      </section>

      <section>
        <p className="kicker">Sliding Window Analysis</p>
        <h2>Window Scores Along Target Sequence S</h2>

        {bestWindow && (
          <div className="headline-box">
            <div className="big">
              Peak Window #{bestWindow.index + 1} ({bestWindow.start}–{bestWindow.end}):{" "}
              {formatScore(bestWindow.totalScore)}
            </div>
            <div className="sub">
              Subsequence <code>{bestWindow.sequence}</code> across {applied.windows.length} windows of length{" "}
              {bestWindow.sequence.length} in <code>{applied.target}</code>
            </div>
          </div>
        )}

        <div className="chart-wrap">
          <svg
            viewBox={`0 0 ${svgWidth} ${svgHeight}`}
            role="img"
            aria-label="Sliding window log-likelihood scores"
            onMouseLeave={() => setHoveredWindowIdx(null)}
          >
            <line
              x1={margin.left}
              y1={zeroY}
              x2={svgWidth - margin.right}
              y2={zeroY}
              stroke="var(--rule)"
              strokeWidth={1.2}
            />
            <line
              x1={margin.left}
              y1={margin.top}
              x2={margin.left}
              y2={margin.top + plotH}
              stroke="var(--hair)"
              strokeWidth={1}
            />

            <text x={margin.left - 8} y={zeroY + 4} textAnchor="end" className="tick">
              0
            </text>
            <text x={margin.left - 8} y={margin.top + 8} textAnchor="end" className="tick">
              {chartMetrics.maxY.toFixed(1)}
            </text>
            <text x={margin.left - 8} y={margin.top + plotH} textAnchor="end" className="tick">
              {chartMetrics.minY.toFixed(1)}
            </text>

            <text
              x={margin.left + plotW / 2}
              y={svgHeight - 8}
              textAnchor="middle"
              className="axis-label"
            >
              Window Start Index (1-based)
            </text>

            {applied.windows.map((w, idx) => {
              const slotW = plotW / Math.max(1, applied.windows.length);
              const barW = Math.max(6, slotW * 0.65);
              const x = margin.left + idx * slotW + (slotW - barW) / 2;
              const yVal = yToPx(w.totalScore);
              const top = Math.min(yVal, zeroY);
              const height = Math.max(2, Math.abs(yVal - zeroY));
              const isBest = idx === applied.bestWindowIndex;
              const isHovered = hoveredWindowIdx === idx;

              return (
                <g key={w.index}>
                  <rect
                    x={x}
                    y={top}
                    width={barW}
                    height={height}
                    className={`bar ${isBest ? "best" : ""} ${
                      hoveredWindowIdx !== null && !isHovered ? "dim" : ""
                    }`}
                  />
                  {idx % Math.max(1, Math.ceil(applied.windows.length / 10)) === 0 && (
                    <text
                      x={x + barW / 2}
                      y={margin.top + plotH + 16}
                      textAnchor="middle"
                      className="tick"
                    >
                      {w.start}
                    </text>
                  )}
                  <rect
                    x={margin.left + idx * slotW}
                    y={margin.top}
                    width={slotW}
                    height={plotH}
                    className="hit"
                    onMouseEnter={(e) => {
                      const rect = e.currentTarget.ownerSVGElement?.getBoundingClientRect();
                      setHoveredWindowIdx(idx);
                      if (rect) {
                        setTooltipPos({
                          x: e.clientX - rect.left,
                          y: e.clientY - rect.top,
                        });
                      }
                    }}
                    onClick={() =>
                      setOpenWindows((prev) => ({ ...prev, [idx]: !prev[idx] }))
                    }
                  />
                </g>
              );
            })}
          </svg>

          {hoveredWindowIdx !== null && applied.windows[hoveredWindowIdx] && (
            <div
              className="chart-tip"
              style={{
                display: "block",
                left: `${tooltipPos.x}px`,
                top: `${tooltipPos.y}px`,
              }}
            >
              W{hoveredWindowIdx + 1} ({applied.windows[hoveredWindowIdx].start}–
              {applied.windows[hoveredWindowIdx].end}):{" "}
              {formatScore(applied.windows[hoveredWindowIdx].totalScore)} ·{" "}
              {applied.windows[hoveredWindowIdx].sequence}
            </div>
          )}
          <div className="chart-caption">
            Hover bars for exact window totals; click any bar to toggle its step-by-step transition breakdown below.
          </div>
        </div>

        <h3>Window Summary Table</h3>
        <div className="table-wrap">
          <table className="sum-table">
            <thead>
              <tr>
                <th>#</th>
                <th>Span</th>
                <th>Window Sequence</th>
                <th>LLM Sum</th>
                <th>Dinucleotide Steps</th>
              </tr>
            </thead>
            <tbody>
              {applied.windows.map((w, idx) => (
                <tr key={w.index} className={idx === applied.bestWindowIndex ? "best" : ""}>
                  <td>{idx + 1}</td>
                  <td>
                    {w.start}–{w.end}
                  </td>
                  <td className="win">{w.sequence}</td>
                  <td className={w.totalScore >= 0 ? "pos" : "neg"}>
                    {formatScore(w.totalScore)}
                  </td>
                  <td className="expr">
                    {w.steps.map((st) => `${st.dinucleotide}(${formatScore(st.score)})`).join(" + ")}
                  </td>
                </tr>
              ))}
            </tbody>
          </table>
        </div>

        <h3>Step-by-Step Window Breakdowns</h3>
        {applied.windows.map((w, idx) => (
          <details
            key={w.index}
            open={Boolean(openWindows[idx])}
            onToggle={(e) => {
              const isOpen = (e.currentTarget as HTMLDetailsElement).open;
              setOpenWindows((prev) => ({ ...prev, [idx]: isOpen }));
            }}
          >
            <summary>
              Window #{idx + 1} ({w.start}–{w.end}): <code>{w.sequence}</code> — Score:{" "}
              <strong>{formatScore(w.totalScore)}</strong>
            </summary>
            <table className="detail-table">
              <thead>
                <tr>
                  <th>Step</th>
                  <th>Pair</th>
                  <th>p</th>
                  <th>b</th>
                  <th>log2(p/b)</th>
                  <th>Running Sum</th>
                </tr>
              </thead>
              <tbody>
                {w.steps.map((st) => (
                  <tr
                    key={st.step}
                    onMouseEnter={() => setHoveredTransition({ from: st.from, to: st.to })}
                    onMouseLeave={() => setHoveredTransition(null)}
                  >
                    <td>{st.step}</td>
                    <td>
                      {st.from} → {st.to}
                    </td>
                    <td>{st.p.toFixed(2)}</td>
                    <td>{st.b.toFixed(2)}</td>
                    <td>{formatScore(st.score)}</td>
                    <td>{formatScore(st.runningScore)}</td>
                  </tr>
                ))}
              </tbody>
            </table>
          </details>
        ))}
      </section>

      <footer>
        The Markov Ledger · TypeScript &amp; React First-Order Transition Analyzer
      </footer>
    </div>
  );
};

export default MarkovLedger;