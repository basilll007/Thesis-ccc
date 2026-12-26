import React, { useMemo, useState } from "react";
import {
  Bar,
  BarChart,
  CartesianGrid,
  ComposedChart,
  ErrorBar,
  LabelList,
  Legend,
  Line,
  ReferenceLine,
  ResponsiveContainer,
  Scatter,
  ScatterChart,
  Tooltip,
  XAxis,
  YAxis,
} from "recharts";
import {
  AXIS,
  axisLabel,
  ChartBlock,
  ChartTooltip,
  ciOffsets,
  CURSOR,
  DataTable,
  ERROR_BAR,
  fixed,
  GRID,
  LEGEND,
  num,
  pct,
  PillGroup,
  REF_LINE,
  useSeriesColors,
  type Row,
} from "./chartKit";

type ChartProps = { rows: Row[] };
const RATE_TICKS = [0, 0.25, 0.5, 0.75, 1];
const TWO_UP = "grid grid-cols-1 gap-x-8 gap-y-8 @3xl:grid-cols-2";
const controls = "flex flex-wrap items-center gap-x-6 gap-y-2";

/* ---------------------------------------------------------------- breast */
const BREAST = [
  { z: "glob_comp_z", q: "glob_comp_q_bh", name: "Additive, global null" },
  { z: "glob_matched_exact_z", q: "glob_matched_exact_q_bh", name: "Matched non-spatial, global null" },
  { z: "glob_edge_z", q: "glob_edge_q_bh", name: "Spatial edge, global null" },
  { z: "wtt100_ratio_z", q: "wtt100_ratio_q_bh", name: "Local enrichment, within type and 100 µm tile" },
] as const;

function BreastDecomposition({ rows }: ChartProps) {
  const colors = useSeriesColors();
  const [sort, setSort] = useState<string>("glob_matched_exact_z");
  const [limit, setLimit] = useState<"8" | "12" | "20">("8");

  const data = useMemo<Row[]>(
    () => rows.map((r) => ({ ...r, axis: `${r.ligand}–${r.receptor}  ${r.sender} → ${r.receiver}` })),
    [rows]
  );
  const top = useMemo(
    () =>
      data
        .filter((r) => num(r[sort]) !== null)
        .sort((a, b) => num(b[sort])! - num(a[sort])!)
        .slice(0, Number(limit)),
    [data, sort, limit]
  );
  const scatter = data.filter((r) => num(r.glob_matched_exact_z) !== null && num(r.wtt100_ratio_z) !== null);
  const isSig = (r: Row) => (num(r.wtt100_ratio_q_bh) ?? 1) < 0.05;

  return (
    <div className="space-y-7">
      <dl className="grid grid-cols-2 gap-4 @3xl:grid-cols-4">
        {BREAST.map((m, i) => (
          <div key={m.z}>
            <dt className="flex items-start gap-1.5 text-[11px] leading-snug text-ink-secondary">
              <span className="mt-1 h-2 w-2 shrink-0 rounded-sm" style={{ background: colors[i] }} />
              {m.name}
            </dt>
            <dd className="mt-1 text-xl font-semibold tracking-tight text-ink">
              {rows.filter((r) => (num(r[m.q]) ?? 1) < 0.05).length}
              <span className="ml-1 text-xs font-normal text-ink-muted">of {rows.length} at BH q &lt; 0.05</span>
            </dd>
          </div>
        ))}
      </dl>
      <div className={controls}>
        <PillGroup
          label="Rank by"
          value={sort}
          onChange={setSort}
          options={[
            { value: "glob_comp_z", label: "Additive" },
            { value: "glob_matched_exact_z", label: "Matched" },
            { value: "glob_edge_z", label: "Edge" },
            { value: "wtt100_ratio_z", label: "Local enrichment" },
          ]}
        />
        <PillGroup
          label="Show top"
          value={limit}
          onChange={setLimit}
          options={[{ value: "8", label: "8" }, { value: "12", label: "12" }, { value: "20", label: "20" }]}
        />
      </div>
      <ChartBlock
        title="Permutation z-score by score type"
        note="Each axis is one ligand–receptor pair between a sender and a receiver cell type. Hover for BH-adjusted q-values."
        height={top.length * 58 + 90}
      >
        <ResponsiveContainer>
          <BarChart data={top} layout="vertical" margin={{ left: 4, right: 20, bottom: 18 }} barGap={2} barCategoryGap="20%">
            <CartesianGrid {...GRID} horizontal={false} />
            <XAxis type="number" {...AXIS} label={axisLabel("z-score against the null")} />
            <YAxis type="category" dataKey="axis" {...AXIS} width={172} interval={0} />
            <Tooltip
              cursor={CURSOR}
              content={
                <ChartTooltip
                  format={(v, key, row) => {
                    const m = BREAST.find((b) => b.z === key);
                    return `${fixed(v)}  (q ${fixed(m && row?.[m.q], 3)})`;
                  }}
                  detail={(r) => `${r.n_qualifying_edges} qualifying edges`}
                />
              }
            />
            <Legend {...LEGEND} />
            <ReferenceLine x={0} stroke="var(--border-strong)" />
            {BREAST.map((m, i) => (
              <Bar key={m.z} dataKey={m.z} name={m.name} fill={colors[i]} radius={[0, 3, 3, 0]} maxBarSize={10} isAnimationActive={false} />
            ))}
          </BarChart>
        </ResponsiveContainer>
      </ChartBlock>
      <ChartBlock
        title="Expression compatibility against local enrichment"
        note={`${scatter.length} axes with both scores defined; ${rows.length - scatter.length} have no local-enrichment score.`}
        height={330}
      >
        <ResponsiveContainer>
          <ScatterChart margin={{ left: 4, right: 20, bottom: 18 }}>
            <CartesianGrid {...GRID} />
            <XAxis type="number" dataKey="glob_matched_exact_z" name="Matched non-spatial z" {...AXIS} label={axisLabel("Matched non-spatial z (global null)")} />
            <YAxis type="number" dataKey="wtt100_ratio_z" name="Local enrichment z" {...AXIS} width={52} label={axisLabel("Local enrichment z", true)} />
            <Tooltip
              cursor={false}
              content={<ChartTooltip title={(_, r) => r?.axis} detail={(r) => `Local enrichment q ${fixed(r.wtt100_ratio_q_bh, 3)}`} />}
            />
            <Legend {...LEGEND} />
            <ReferenceLine y={0} stroke="var(--border-strong)" />
            <ReferenceLine x={0} stroke="var(--border-strong)" />
            <Scatter name="Local enrichment BH q ≥ 0.05" data={scatter.filter((r) => !isSig(r))} fill={colors[0]} stroke="var(--bg-surface)" isAnimationActive={false} />
            <Scatter name="Local enrichment BH q < 0.05" data={scatter.filter(isSig)} fill={colors[1]} stroke="var(--bg-surface)" shape="diamond" legendType="diamond" isAnimationActive={false} />
          </ScatterChart>
        </ResponsiveContainer>
      </ChartBlock>
      <DataTable
        rows={top}
        columns={[
          { key: "axis", label: "Axis" },
          ...BREAST.flatMap((m) => [
            { key: m.z, label: `${m.z}`, format: (v: unknown) => fixed(v) },
            { key: m.q, label: "BH q", format: (v: unknown) => fixed(v, 3) },
          ]),
        ]}
      />
    </div>
  );
}

/* ---------------------------------------------------------------- PDAC headline */
const SCORES = [
  { key: "M", name: "M: matched non-spatial", slot: 1 },
  { key: "E", name: "E: spatial edge", slot: 2 },
  { key: "Q", name: "Q: local enrichment", slot: 3 },
] as const;

function PdacHeadline({ rows }: ChartProps) {
  const colors = useSeriesColors();
  const pivot = (metric: string): Row[] =>
    [...new Set(rows.map((r) => String(r.annotation)))].map((a) => {
      const own = rows.filter((r) => r.annotation === a);
      return {
        annotation: a,
        n: own[0]?.n_tumours ?? null,
        ...Object.fromEntries(own.map((r) => [String(r.score), r[metric]])),
      };
    });
  const counts = pivot("n_sig_bh");
  const z = pivot("median_tumour_mean_z");
  const withN = (a: string) => `${a} (n=${counts.find((c) => c.annotation === a)?.n ?? "?"})`;

  const chart = (data: Row[], yLabel: string, isCount: boolean) => (
    <ResponsiveContainer>
      <BarChart data={data} margin={{ top: 14, right: 12, bottom: 4 }} barGap={2}>
        <CartesianGrid {...GRID} vertical={false} />
        <XAxis dataKey="annotation" {...AXIS} interval={0} tick={{ ...AXIS.tick, fontSize: 10 }} />
        <YAxis
          {...AXIS}
          width={44}
          domain={isCount ? [0, 14] : undefined}
          ticks={isCount ? [0, 4, 8, 12] : undefined}
          label={axisLabel(yLabel, true)}
        />
        <Tooltip cursor={CURSOR} content={<ChartTooltip title={(l) => withN(String(l))} format={(v) => fixed(v, isCount ? 0 : 2)} />} />
        <Legend {...LEGEND} />
        {isCount && (
          <ReferenceLine y={13} {...REF_LINE} label={{ value: "13 tumours", position: "insideTopRight", dy: -14, fill: "var(--text-secondary)", fontSize: 10 }} />
        )}
        {SCORES.map((s) => (
          <Bar key={s.key} dataKey={s.key} name={s.name} fill={colors[s.slot]} radius={[4, 4, 0, 0]} maxBarSize={20} isAnimationActive={false}>
            {isCount && s.key === "Q" && <LabelList dataKey="Q" position="top" fill="var(--text-ink)" fontSize={11} />}
          </Bar>
        ))}
      </BarChart>
    </ResponsiveContainer>
  );

  return (
    <div className="space-y-7">
      <div className={TWO_UP}>
        <ChartBlock
          title="Tumours significant after BH correction"
          note="The two protein annotations could be evaluated in fewer than 13 tumours: 11 for protein_gmm and 10 for protein_mad."
        >
          {chart(counts, "Tumours", true)}
        </ChartBlock>
        <ChartBlock title="Median tumour-mean z-score" note="Median across the tumours evaluated for each T-cell annotation.">
          {chart(z, "z-score", false)}
        </ChartBlock>
      </div>
      <DataTable
        rows={rows}
        columns={[
          { key: "annotation", label: "T-cell annotation" },
          { key: "score", label: "Score" },
          { key: "n_tumours", label: "Tumours" },
          { key: "n_sig_uncorrected", label: "Uncorrected p < 0.05" },
          { key: "n_sig_bh", label: "BH significant" },
          { key: "min_q_bh", label: "Smallest q", format: (v) => fixed(v, 4) },
          { key: "median_tumour_mean_z", label: "Median z", format: (v) => fixed(v) },
          { key: "wilcoxon_z_gt0_p", label: "Wilcoxon p", format: (v) => fixed(v, 4) },
        ]}
      />
    </div>
  );
}

/* ---------------------------------------------------------------- calibration */
const NULLS = [
  { key: "global", name: "global" },
  { key: "block200", name: "200 µm block" },
  { key: "block100", name: "100 µm block" },
  { key: "block50", name: "50 µm block" },
] as const;

function PdacCalibration({ rows }: ChartProps) {
  const colors = useSeriesColors();
  const [section, setSection] = useState<"T2-b" | "T6-b" | "U5-a">("U5-a");
  const [score, setScore] = useState<"C" | "M" | "E" | "Q">("Q");

  const subset = rows.filter(
    (r) => r.section === section && r.score === score && NULLS.some((n) => n.key === r.null)
  );
  // The CSV labels the planted expression gradient "zonation".
  const byEffect = (scenario: string): Row[] => {
    const own = subset.filter((r) => r.scenario === scenario);
    return [...new Set(own.map((r) => Number(r.effect)))]
      .sort((a, b) => a - b)
      .map((effect) => ({
        effect,
        ...Object.fromEntries(own.filter((r) => Number(r.effect) === effect).map((r) => [String(r.null), r.rate_p05])),
      }));
  };
  const allZero = subset.length > 0 && subset.every((r) => num(r.rate_p05) === 0);
  const edges = subset.find((r) => num(r.n_edges_obs) !== null)?.n_edges_obs;
  const sims = subset[0]?.n_sims;

  const chart = (scenario: string, yLabel: string) => (
    <ResponsiveContainer>
      <ComposedChart data={byEffect(scenario)} margin={{ top: 8, right: 66, bottom: 18 }}>
        <CartesianGrid {...GRID} vertical={false} />
        <XAxis dataKey="effect" type="number" domain={[1, 2]} ticks={[1, 1.25, 1.5, 1.75, 2]} {...AXIS} label={axisLabel("Planted fold effect")} />
        <YAxis domain={[0, 1]} ticks={RATE_TICKS} tickFormatter={(v) => pct(v)} {...AXIS} width={56} label={axisLabel(yLabel, true)} />
        <Tooltip content={<ChartTooltip title={(l) => `${l}-fold effect`} format={(v) => pct(v)} />} />
        <Legend {...LEGEND} />
        <ReferenceLine y={0.05} {...REF_LINE} label={{ value: "nominal 5%", position: "right", fill: "var(--text-secondary)", fontSize: 10 }} />
        {NULLS.map((n, i) => (
          <Line
            key={n.key}
            dataKey={n.key}
            name={n.name}
            stroke={colors[i]}
            strokeWidth={2}
            dot={{ r: 4, fill: colors[i], stroke: "var(--bg-surface)", strokeWidth: 2 }}
            activeDot={{ r: 6 }}
            isAnimationActive={false}
          />
        ))}
      </ComposedChart>
    </ResponsiveContainer>
  );

  return (
    <div className="space-y-6">
      <div className={controls}>
        <PillGroup
          label="Section"
          value={section}
          onChange={setSection}
          options={(["T2-b", "T6-b", "U5-a"] as const).map((s) => ({ value: s, label: s }))}
        />
        <PillGroup
          label="Score"
          value={score}
          onChange={setScore}
          options={[
            { value: "Q", label: "Q local enrichment" },
            { value: "E", label: "E edge" },
            { value: "M", label: "M matched" },
            { value: "C", label: "C additive" },
          ]}
        />
        <span className="text-[11px] text-ink-muted">
          {String(edges ?? "—")} edges, {String(sims ?? "—")} simulations per point
        </span>
      </div>
      {allZero && (
        <p className="rounded-lg border border-warning/35 bg-warning/10 px-3 py-2 text-xs text-ink">
          Every rate is 0% here. {score} never reached p &lt; 0.05 in section {section}, so its 0% false-positive rate
          reflects a lack of power, not good calibration.
        </p>
      )}
      <div className={TWO_UP}>
        <ChartBlock title="Power: planted contact effect" note="Scenario “proximity”. The 1-fold point is the no-effect control. Higher is better above it.">
          {chart("proximity", "Detected at p < 0.05")}
        </ChartBlock>
        <ChartBlock title="False positives: planted expression gradient" note="Scenario “zonation” in the source file: a 200 µm gradient with no contact effect. Lower is better.">
          {chart("zonation", "Called at p < 0.05")}
        </ChartBlock>
      </div>
      <DataTable
        rows={subset}
        columns={[
          { key: "scenario", label: "Scenario" },
          { key: "effect", label: "Effect" },
          { key: "null", label: "Null" },
          { key: "rate_p05", label: "Rate", format: (v) => pct(v) },
          { key: "rate_meaning", label: "Meaning" },
          { key: "mean_z", label: "Mean z", format: (v) => fixed(v) },
        ]}
      />
    </div>
  );
}

/* ---------------------------------------------------------------- decoys */
const CLASS_LABEL: Record<string, string> = {
  ligand_plant: "Planted ligand",
  half_ligand_plant: "Half-strength ligand",
  count_only_decoy: "Count-only decoy",
  regional_field_decoy: "Regional decoy",
  carry_over_decoy: "Carry-over decoy",
  shifted_sender_null: "Shifted-sender null",
};
const GATES = [
  { key: "pass_unadj", name: "Unadjusted" },
  { key: "pass_full_cond", name: "Fully conditioned" },
  { key: "pass_full_raw_robust", name: "Conditioned + raw-count check" },
] as const;

function DecoyAudit({ rows }: ChartProps) {
  const colors = useSeriesColors();
  const [view, setView] = useState<"two" | "three">("two");
  const gates = GATES.slice(0, view === "two" ? 2 : 3);
  const data = [...new Set(rows.map((r) => String(r.claim_class)))].map((c) => {
    const out: Record<string, unknown> = { label: CLASS_LABEL[c] ?? c };
    for (const g of GATES) {
      const r = rows.find((x) => x.claim_class === c && x.gate === g.key);
      if (!r) continue;
      out[g.key] = r.pass_rate;
      out[`${g.key}_ci`] = ciOffsets(r.pass_rate, r.ci_low_95, r.ci_high_95);
      out[`${g.key}_n`] = `${r.k_passed}/${r.n_units}`;
    }
    return out as Row;
  });

  return (
    <div className="space-y-6">
      <PillGroup
        label="Gates"
        value={view}
        onChange={setView}
        options={[
          { value: "two", label: "Before and after conditioning" },
          { value: "three", label: "Add raw-count check (used in C06)" },
        ]}
      />
      <ChartBlock
        title="Pass rate by claim class"
        note="The two planted classes should pass. The three decoys and the null should not. Whiskers show 95% confidence intervals."
        height={360}
      >
        <ResponsiveContainer>
          <BarChart data={data} margin={{ top: 8, right: 12, bottom: 4 }} barGap={2}>
            <CartesianGrid {...GRID} vertical={false} />
            <XAxis dataKey="label" {...AXIS} interval={0} height={44} tick={<WrappedTick />} />
            <YAxis domain={[0, 1]} ticks={RATE_TICKS} tickFormatter={(v) => pct(v)} {...AXIS} width={56} label={axisLabel("Replicates passing", true)} />
            <Tooltip cursor={CURSOR} content={<ChartTooltip format={(v, key, row) => `${pct(v, 1)} (${row?.[`${key}_n`]})`} />} />
            <Legend {...LEGEND} />
            {gates.map((g, i) => (
              <Bar key={g.key} dataKey={g.key} name={g.name} fill={colors[i]} radius={[4, 4, 0, 0]} maxBarSize={22} isAnimationActive={false}>
                <ErrorBar dataKey={`${g.key}_ci`} {...ERROR_BAR} />
              </Bar>
            ))}
          </BarChart>
        </ResponsiveContainer>
      </ChartBlock>
      <DataTable
        rows={rows}
        columns={[
          { key: "claim_class", label: "Class", format: (v) => CLASS_LABEL[String(v)] ?? String(v) },
          { key: "gate", label: "Gate" },
          { key: "k_passed", label: "Passed" },
          { key: "n_units", label: "Replicates" },
          { key: "pass_rate", label: "Rate", format: (v) => pct(v, 1) },
          { key: "ci_low_95", label: "CI low", format: (v) => pct(v, 1) },
          { key: "ci_high_95", label: "CI high", format: (v) => pct(v, 1) },
        ]}
      />
    </div>
  );
}

function WrappedTick({ x = 0, y = 0, payload }: { x?: number; y?: number; payload?: { value: string } }) {
  const words = (payload?.value ?? "").split(" ");
  return (
    <text x={x} y={y + 10} textAnchor="middle" fontSize={11} fill="var(--text-secondary)">
      <tspan x={x}>{words[0]}</tspan>
      <tspan x={x} dy={13}>{words.slice(1).join(" ")}</tspan>
    </text>
  );
}

/* ---------------------------------------------------------------- spillover */
function SpilloverRate({ rows }: ChartProps) {
  const colors = useSeriesColors();
  const data = rows.map((r) => ({
    ...r,
    label: r.bin === "touching" ? "Touching" : r.bin === "near" ? "Near" : String(r.bin),
    ci: ciOffsets(r.spillover_rate, r.ci_low, r.ci_high),
  }));
  return (
    <div className="space-y-6">
      <ChartBlock
        title="Fibroblast-marker excess found in macrophages"
        note="Share of the fibroblast excess over isolated macrophages, by distance to the nearest fibroblast. Whiskers show 95% tumour-bootstrap intervals."
        height={210}
      >
        <ResponsiveContainer>
          <BarChart data={data} layout="vertical" margin={{ left: 4, right: 30, bottom: 18 }}>
            <CartesianGrid {...GRID} horizontal={false} />
            <XAxis type="number" domain={[0, 0.3]} ticks={[0, 0.1, 0.2, 0.3]} tickFormatter={(v) => pct(v)} {...AXIS} label={axisLabel("Spillover rate")} />
            <YAxis type="category" dataKey="label" {...AXIS} width={72} />
            <Tooltip
              cursor={CURSOR}
              content={<ChartTooltip format={(v) => pct(v, 1)} detail={(r) => `95% CI ${pct(r.ci_low, 1)} to ${pct(r.ci_high, 1)}`} />}
            />
            <Bar dataKey="spillover_rate" name="Spillover rate" fill={colors[0]} radius={[0, 4, 4, 0]} maxBarSize={24} isAnimationActive={false}>
              <LabelList dataKey="spillover_rate" position="insideLeft" formatter={(v: number) => pct(v, 1)} fill="#ffffff" fontSize={11} fontWeight={600} />
              <ErrorBar dataKey="ci" direction="x" {...ERROR_BAR} />
            </Bar>
          </BarChart>
        </ResponsiveContainer>
      </ChartBlock>
      <DataTable
        rows={rows}
        columns={[
          { key: "bin", label: "Distance bin" },
          { key: "spillover_rate", label: "Rate", format: (v) => pct(v, 1) },
          { key: "ci_low", label: "CI low", format: (v) => pct(v, 1) },
          { key: "ci_high", label: "CI high", format: (v) => pct(v, 1) },
          { key: "definition", label: "Definition" },
        ]}
      />
    </div>
  );
}

/* ---------------------------------------------------------------- neighbour ablation */
const R2 = [
  { key: "R2 all", name: "All neighbours" },
  { key: "R2 same", name: "Same type only" },
  { key: "R2 other_only", name: "Other types only" },
  { key: "R2 same_plus_other_comp", name: "Same type + other-type composition" },
] as const;
const GROUP_LABEL: Record<string, string> = {
  myeloid_orig: "Macrophage",
  tumour_orig: "Tumour",
  myeloid_adj_sc: "Macrophage, spillover-adjusted",
  myeloid_mean_ref: "Macrophage, gene-mean reference",
};
const CONTRIBUTIONS = [
  "neighbour gain (all - own)",
  "cross-type contribution (all - same)",
  "same-type contribution (all - other_only)",
];

function NeighbourAblation({ rows }: ChartProps) {
  const colors = useSeriesColors();
  const groups = [...new Set(rows.map((r) => String(r.group)))];
  const models = [...new Set(rows.map((r) => String(r.model)))];
  const [group, setGroup] = useState(groups[0] ?? "");
  const [model, setModel] = useState(models[0] ?? "");

  const own = rows.filter((r) => r.group === group && r.model === model);
  const cleanTarget = (t: unknown) => String(t).replace(/^(myeloid|tumour):/, "").replace(/_/g, " ");
  const data = [...new Set(own.map((r) => String(r.target)))].map((t) => {
    const out: Record<string, unknown> = { target: cleanTarget(t) };
    for (const q of R2) {
      const r = own.find((x) => x.target === t && x.quantity === q.key);
      if (!r) continue;
      out[q.key] = r.value;
      out[`${q.key}_ci`] = ciOffsets(r.value, r.ci_low, r.ci_high);
      out[`${q.key}_text`] = `${fixed(r.ci_low, 3)} to ${fixed(r.ci_high, 3)}`;
    }
    return out as Row;
  });
  const contributions = own.filter((r) => CONTRIBUTIONS.includes(String(r.quantity)));

  return (
    <div className="space-y-6">
      <div className={controls}>
        <PillGroup label="Receiver" value={group} onChange={setGroup} options={groups.map((g) => ({ value: g, label: GROUP_LABEL[g] ?? g }))} />
        <PillGroup label="Model" value={model} onChange={setModel} options={models.map((m) => ({ value: m, label: m }))} />
      </div>
      <ChartBlock
        title="Held-out R² by neighbour feature set"
        note="Cross-validation keeps each tumour in one fold. Whiskers show 95% confidence intervals for each R², which are wider than those for the paired differences below."
        height={350}
      >
        <ResponsiveContainer>
          <BarChart data={data} margin={{ top: 8, right: 12, bottom: 4 }} barGap={2}>
            <CartesianGrid {...GRID} vertical={false} />
            <XAxis dataKey="target" {...AXIS} interval={0} />
            <YAxis domain={[0, "auto"]} tickFormatter={(v) => fixed(v, 2)} {...AXIS} width={48} label={axisLabel("Held-out R²", true)} />
            <Tooltip cursor={CURSOR} content={<ChartTooltip format={(v, key, row) => `${fixed(v, 3)} (${row?.[`${key}_text`]})`} />} />
            <Legend {...LEGEND} />
            {R2.map((q, i) => (
              <Bar key={q.key} dataKey={q.key} name={q.name} fill={colors[i]} radius={[4, 4, 0, 0]} maxBarSize={24} isAnimationActive={false}>
                <ErrorBar dataKey={`${q.key}_ci`} {...ERROR_BAR} />
              </Bar>
            ))}
          </BarChart>
        </ResponsiveContainer>
      </ChartBlock>
      <section>
        <h3 className="text-[13px] font-semibold text-ink">Paired differences in R²</h3>
        <div className="mt-2 overflow-x-auto">
          <table className="w-full text-left text-[11px]">
            <thead className="border-b border-line text-ink-secondary">
              <tr>
                {["Target", "Difference", "Value", "95% CI", "CI excludes 0"].map((h) => (
                  <th key={h} scope="col" className="whitespace-nowrap py-1.5 pr-4 font-medium">{h}</th>
                ))}
              </tr>
            </thead>
            <tbody className="divide-y divide-line tabular-nums text-ink">
              {contributions.map((r) => (
                <tr key={`${r.target}${r.quantity}`}>
                  <td className="py-1.5 pr-4">{cleanTarget(r.target)}</td>
                  <td className="py-1.5 pr-4">{r.quantity}</td>
                  <td className="py-1.5 pr-4">{fixed(r.value, 3)}</td>
                  <td className="whitespace-nowrap py-1.5 pr-4">{fixed(r.ci_low, 3)} to {fixed(r.ci_high, 3)}</td>
                  <td className="py-1.5 pr-4">
                    {String(r.ci_excludes_0).toLowerCase() === "true" ? "Yes" : "No"}
                  </td>
                </tr>
              ))}
            </tbody>
          </table>
        </div>
      </section>
      <DataTable
        rows={own.filter((r) => R2.some((q) => q.key === r.quantity))}
        columns={[
          { key: "target", label: "Target", format: cleanTarget },
          { key: "quantity", label: "Feature set" },
          { key: "value", label: "R²", format: (v) => fixed(v, 3) },
          { key: "ci_low", label: "CI low", format: (v) => fixed(v, 3) },
          { key: "ci_high", label: "CI high", format: (v) => fixed(v, 3) },
        ]}
      />
    </div>
  );
}

export const DATASET_CHARTS: Record<string, { short: string; Chart: React.ComponentType<ChartProps> }> = {
  "breast-decomposition": { short: "Breast decomposition", Chart: BreastDecomposition },
  "pdac-headline": { short: "PDAC headline", Chart: PdacHeadline },
  "pdac-calibration": { short: "PDAC calibration", Chart: PdacCalibration },
  "decoy-audit": { short: "Decoy audit", Chart: DecoyAudit },
  "spillover-rate": { short: "Spillover rate", Chart: SpilloverRate },
  "neighbour-ablation": { short: "Neighbour ablation", Chart: NeighbourAblation },
};
