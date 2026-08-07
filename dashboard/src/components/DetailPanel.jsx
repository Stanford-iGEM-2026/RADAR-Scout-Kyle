import {
  BarChart,
  Bar,
  Cell,
  XAxis,
  YAxis,
  CartesianGrid,
  ResponsiveContainer,
  Tooltip,
  ScatterChart,
  Scatter,
  ZAxis,
  ReferenceArea,
  LabelList,
} from 'recharts'
import ChartCard from './ChartCard'
import { COLORS, fmt, hasCol } from '../lib/utils'

// Off-target populations that may appear alongside the pathogenic act_P.
const OFF_POPS = [
  { key: 'act_H', label: 'Healthy' },
  { key: 'act_B', label: 'Background' },
  { key: 'act_R', label: 'Related' },
]

// ---- custom tooltips (editorial, no recharts default chrome) -------------- //
function BreakdownTooltip({ active, payload }) {
  if (!active || !payload?.length) return null
  const p = payload[0].payload
  return (
    <div className="rc-tooltip">
      <div className="tt-title">{p.name}</div>
      <div className="tt-row">
        <span className="tt-k">value</span>
        <span>{fmt(p.value, 3)}</span>
      </div>
    </div>
  )
}

function ActTooltip({ active, payload, label }) {
  if (!active || !payload?.length) return null
  return (
    <div className="rc-tooltip">
      <div className="tt-title">{label}</div>
      {payload.map((s) => (
        <div className="tt-row" key={s.dataKey}>
          <span className="tt-k" style={{ color: s.color }}>
            {s.name}
          </span>
          <span>{fmt(s.value, 3)}</span>
        </div>
      ))}
    </div>
  )
}

function ScatterTooltip({ active, payload }) {
  if (!active || !payload?.length) return null
  const p = payload[0].payload
  return (
    <div className="rc-tooltip">
      <div className="tt-title">{p.gene}</div>
      <div className="tt-row">
        <span className="tt-k">Δ detection</span>
        <span>{fmt(p.dx, 1)} pts</span>
      </div>
      <div className="tt-row">
        <span className="tt-k">log2 fold-change</span>
        <span>{fmt(p.fc, 2)}</span>
      </div>
      <div className="tt-row">
        <span className="tt-k">Sensor score</span>
        <span>{fmt(p.sensor, 3)}</span>
      </div>
    </div>
  )
}

const Swatch = ({ color }) => <span className="swatch" style={{ background: color }} />

export default function DetailPanel({ gene, allGenes, rank, cohorts = [] }) {
  if (!gene) {
    return (
      <div className="detail-empty">
        <p style={{ margin: 0, fontSize: 15 }}>Select a gene to inspect its target profile.</p>
        <p className="muted" style={{ marginTop: 8, fontSize: 13 }}>
          Cross-cohort reproducibility, RACS breakdown, therapeutic-window activation, and where
          the gene sits in detection-difference vs fold-change space.
        </p>
      </div>
    )
  }

  // (a) RACS breakdown: the multiplicative factors present for this disease,
  // RACS highlighted. Repro is absent for some cohorts — omit it there.
  const breakdown = [
    { name: 'Sep', value: gene.Sep, kind: 'comp' },
    { name: 'Feas', value: gene.Feas, kind: 'comp' },
    { name: 'Repro', value: gene.Repro, kind: 'comp' },
    { name: '1 − OffMax', value: gene.OffMax != null ? 1 - gene.OffMax : undefined, kind: 'comp' },
    { name: 'RACS', value: gene.RACS, kind: 'racs' },
  ].filter((b) => b.value !== undefined && b.value !== null)

  // per-cohort reproducibility: percentile rank of this gene in each pooled cohort
  const perCohort = gene.per_cohort && typeof gene.per_cohort === 'object' ? gene.per_cohort : null
  const cohortLabel = (key) => cohorts.find((c) => c.key === key)?.cohort || key
  const reproRows = perCohort
    ? Object.entries(perCohort)
        .map(([key, pct]) => ({ key, label: cohortLabel(key), pct }))
        .sort((a, b) => b.pct - a.pct)
    : []

  // (b) per-population activation (therapeutic window). Only the off-target
  // populations actually present in this disease are shown.
  const offPops = OFF_POPS.filter((o) => gene[o.key] !== undefined && gene[o.key] !== null)
  const activation = [
    { pop: 'Pathogenic', P: gene.act_P, off: null },
    ...offPops.map((o) => ({ pop: o.label, P: null, off: gene[o.key] })),
  ]

  // (c) abundance-vs-specificity scatter for ALL genes.
  // Plot the calibration-independent axes the Consensus ranking actually uses:
  // x = change in the FRACTION of cells expressing, y = fold-change in level.
  // Their product is the Sensor score, so the top-right corner is genuinely the
  // top of the ranking — unlike the old Feas/Sep view, whose "sweet spot" sat
  // beyond the reachable range of the uncalibrated Hill curve.
  const scatterData = allGenes
    .filter((g) => g.delta_detect !== undefined && g.log2FC !== undefined)
    .map((g) => ({
      gene: g.gene,
      dx: g.delta_detect,
      fc: g.log2FC,
      sensor: g.spec_score ?? 0,
      z: Math.max(30, (g.spec_score ?? 0) * 260 + 30),
      selected: g.gene === gene.gene,
    }))
  // Data-driven, not hardcoded: the top quartile on both axes for THIS disease.
  const q = (arr, p) => {
    const a = [...arr].sort((x, y) => x - y)
    return a.length ? a[Math.floor((a.length - 1) * p)] : 0
  }
  const dxQ = q(scatterData.map((d) => d.dx), 0.75)
  const fcQ = q(scatterData.map((d) => d.fc), 0.75)
  const dxMax = Math.max(1, ...scatterData.map((d) => d.dx))
  const fcMax = Math.max(1, ...scatterData.map((d) => d.fc))
  const others = scatterData.filter((d) => !d.selected)
  const selPoint = scatterData.filter((d) => d.selected)

  // (d) off-target view: on-target vs worst-case off-target, in ABSOLUTE TPM.
  // This used to plot Hill activations (act_P vs act_H/act_B). Those ride on the
  // sigmoid, which flattens real differences — cardiac POSTN is 2.1x higher in the
  // pathogenic compartment (525 vs 244 TPM) but its activations are 0.187 vs 0.171,
  // i.e. 1.09x, which reads as "no separation". TPM is calibration-free and honest.
  const offTpmCandidates = [
    { label: 'Healthy same cell type', v: gene.tpm_H },
    { label: 'Bystander cell types', v: gene.tpm_B },
  ].filter((x) => typeof x.v === 'number')
  const worstOffTpm = offTpmCandidates.length ? Math.max(...offTpmCandidates.map((x) => x.v)) : null
  const worstOffTpmLabel =
    offTpmCandidates.find((x) => x.v === worstOffTpm)?.label ?? '—'
  const offTargetRatio =
    gene.tpm_P != null && worstOffTpm ? gene.tpm_P / Math.max(worstOffTpm, 1e-9) : null
  const offTarget = [
    {
      name: gene.gene,
      onTarget: gene.tpm_P,
      offTarget: worstOffTpm,
    },
  ]

  // (e) extended metric table — expose the fuller metric set, skipping any
  // columns this disease doesn't carry.
  const metricRows = [
    { k: 'tpm_P', label: 'Abundance in pathogenic cells (TPM)', v: gene.tpm_P, d: 0 },
    { k: 'tpm_H', label: 'Abundance in healthy cells (TPM)', v: gene.tpm_H, d: 0 },
    { k: 'tpm_B', label: 'Abundance in bystander cell types (TPM)', v: gene.tpm_B, d: 0 },
    { k: 'RCS', label: 'Consensus score (percentile)', v: gene.RCS, d: 1 },
    { k: 'p_top10', label: 'P(gene is a true top-10 target)', v: gene.p_top10, d: 2 },
    { k: 'signal_agreement', label: 'Metric agreement (0–1)', v: gene.signal_agreement, d: 2 },
    { k: 'spec_score', label: 'Sensor (detection specificity)', v: gene.spec_score, d: 2 },
    { k: 'DSS', label: 'DSS (disease specificity)', v: gene.DSS, d: 2 },
    { k: 'log2FC', label: 'Log2 fold-change', v: gene.log2FC, d: 2 },
    { k: 'detect_P', label: 'Detection in pathogenic (%)', v: gene.detect_P, d: 1 },
    { k: 'detect_H', label: 'Detection in healthy (%)', v: gene.detect_H, d: 1 },
    { k: 'delta_detect', label: 'Δ detection (P − H, %)', v: gene.delta_detect, d: 1 },
    { k: 'mean_P', label: 'Mean expr (pathogenic)', v: gene.mean_P, d: 2 },
    { k: 'dynrange', label: 'Dynamic range', v: gene.dynrange, d: 2 },
    { k: 'cv_P', label: 'CV (pathogenic)', v: gene.cv_P, d: 2 },
    { k: 'FDR', label: 'FDR', v: gene.FDR, d: 4 },
    { k: 'celltype_spec', label: 'Cell-type specificity', v: gene.celltype_spec, d: 2 },
    { k: 'disease_spec', label: 'Disease specificity', v: gene.disease_spec, d: 2 },
  ].filter((r) => r.v !== undefined && r.v !== null)

  return (
    <div>
      <div className="detail-header">
        <div className="detail-title">
          <h2>{gene.gene}</h2>
          <div className="detail-racs">
            <span className="num">
              {gene.RCS != null ? fmt(gene.RCS, 1) : fmt(gene.RACS, 3)}
            </span>
            <span className="cap">{gene.RCS != null ? 'Consensus' : 'RACS'}</span>
          </div>
          <span className="rank-badge">Rank #{rank}</span>
          {gene.confidence ? (
            <span
              className="rank-badge"
              title="Confidence tier from cross-cohort stability, agreement across metrics, and biological plausibility"
              style={{
                background:
                  gene.confidence === 'High'
                    ? '#1c7170'
                    : gene.confidence === 'Medium'
                      ? '#c98a2b'
                      : '#a3a3a3',
                color: '#fff',
              }}
            >
              {gene.confidence} confidence
            </span>
          ) : null}
        </div>
        <div className="kv-strip">
          {gene.tpm_P != null ? (
            <div className="kv">
              <span className="k">TPM · pathogenic</span>
              <span className="v" style={{ color: COLORS.crimson }}>
                {Math.round(gene.tpm_P).toLocaleString()}
              </span>
            </div>
          ) : null}
          {gene.tpm_H != null ? (
            <div className="kv">
              <span className="k">TPM · healthy</span>
              <span className="v">{Math.round(gene.tpm_H).toLocaleString()}</span>
            </div>
          ) : null}
          {gene.p_top10 != null ? (
            <div className="kv">
              <span className="k">P(top 10)</span>
              <span className="v">{fmt(gene.p_top10, 2)}</span>
            </div>
          ) : null}
          {gene.RACS != null ? (
            <div className="kv">
              <span className="k">RACS</span>
              <span className="v" style={{ color: COLORS.crimson }}>{fmt(gene.RACS, 3)}</span>
            </div>
          ) : null}
          {gene.DSS != null ? (
            <div className="kv">
              <span className="k">DSS</span>
              <span className="v" style={{ color: COLORS.teal }}>{fmt(gene.DSS, 2)}</span>
            </div>
          ) : null}
          {gene.n_cohorts != null ? (
            <div className="kv">
              <span className="k">Cohorts</span>
              <span className="v">{gene.n_cohorts}</span>
            </div>
          ) : null}
        </div>
      </div>

      {reproRows.length ? (
        <div className="chart-card full repro-card" style={{ marginTop: 20 }}>
          <div className="chart-head">
            <h3>
              Reproducibility across cohorts
              <span className="sub">  percentile rank of {gene.gene} in each pooled cohort</span>
            </h3>
          </div>
          <div className="repro-body">
            {reproRows.map((r) => (
              <div className="repro-row" key={r.key}>
                <span className="repro-label" title={r.label}>{r.label}</span>
                <span className="repro-track">
                  <span
                    className="repro-fill"
                    style={{ width: `${Math.max(1, r.pct)}%` }}
                  />
                </span>
                <span className="repro-val">{fmt(r.pct, 1)}</span>
              </div>
            ))}
          </div>
          <div className="chart-note">
            High bars in every cohort mean the target is a robust consensus hit, not a
            single-dataset artefact. Percentiles are the gene's expression rank within each cohort.
          </div>
        </div>
      ) : null}

      <div className="charts-grid">
        {/* (a) RACS breakdown */}
        <ChartCard
          title="RACS breakdown"
          sub="Multiplicative factors"
          filename={`${gene.gene}_racs_breakdown`}
          note="RACS = Sep · Feas · Repro · (1 − OffMax). Teal = components; crimson = composite."
        >
          <ResponsiveContainer width="100%" height={210}>
            <BarChart
              data={breakdown}
              layout="vertical"
              margin={{ top: 4, right: 44, bottom: 4, left: 8 }}
              barCategoryGap={8}
            >
              <CartesianGrid horizontal={false} stroke={COLORS.border} />
              <XAxis type="number" domain={[0, 1]} tick={{ fontSize: 11 }} stroke={COLORS.border} />
              <YAxis
                type="category"
                dataKey="name"
                width={78}
                tick={{ fontSize: 12 }}
                stroke={COLORS.border}
              />
              <Tooltip content={<BreakdownTooltip />} cursor={{ fill: 'rgba(0,0,0,0.03)' }} />
              <Bar dataKey="value" radius={[0, 2, 2, 0]} isAnimationActive={false}>
                {breakdown.map((d) => (
                  <Cell key={d.name} fill={d.kind === 'racs' ? COLORS.crimson : COLORS.teal} />
                ))}
                <LabelList
                  dataKey="value"
                  position="right"
                  formatter={(v) => fmt(v, 2)}
                  style={{ fontSize: 11, fill: COLORS.muted }}
                />
              </Bar>
            </BarChart>
          </ResponsiveContainer>
        </ChartCard>

        {/* (b) per-population activation */}
        <ChartCard
          title="Per-population activation"
          sub={`therapeutic window · k_op = ${fmt(gene.k_op, 1)}`}
          filename={`${gene.gene}_activation_window`}
          legend={
            <>
              <span className="lk">
                <Swatch color={COLORS.crimson} /> Pathogenic (on-target)
              </span>
              <span className="lk">
                <Swatch color={COLORS.teal} /> Off-target (healthy / related)
              </span>
            </>
          }
          note="A wide gap (crimson high, teal low) is the therapeutic window RADAR exploits."
        >
          <ResponsiveContainer width="100%" height={210}>
            <BarChart data={activation} margin={{ top: 8, right: 12, bottom: 4, left: -12 }}>
              <CartesianGrid vertical={false} stroke={COLORS.border} />
              <XAxis dataKey="pop" tick={{ fontSize: 12 }} stroke={COLORS.border} />
              <YAxis domain={[0, 1]} tick={{ fontSize: 11 }} stroke={COLORS.border} />
              <Tooltip content={<ActTooltip />} cursor={{ fill: 'rgba(0,0,0,0.03)' }} />
              <Bar
                dataKey="P"
                name="On-target"
                fill={COLORS.crimson}
                radius={[2, 2, 0, 0]}
                isAnimationActive={false}
                maxBarSize={64}
              />
              <Bar
                dataKey="off"
                name="Off-target"
                fill={COLORS.teal}
                radius={[2, 2, 0, 0]}
                isAnimationActive={false}
                maxBarSize={64}
              />
            </BarChart>
          </ResponsiveContainer>
        </ChartCard>

        {/* (c) abundance-vs-specificity scatter (full width) */}
        <ChartCard
          title="What the ranking actually optimises"
          sub="Detection difference vs fold-change · point size ∝ Sensor score"
          filename={`${gene.gene}_sensor_space`}
          full
          note="Both axes are calibration-independent, and their product IS the Sensor score — so the shaded corner (top quartile on both) contains the top-ranked targets. The selected gene is crimson."
        >
          <ResponsiveContainer width="100%" height={340}>
            <ScatterChart margin={{ top: 16, right: 24, bottom: 32, left: 8 }}>
              <CartesianGrid stroke={COLORS.border} />
              {/* sweet-spot annotation */}
              <ReferenceArea
                x1={dxQ}
                x2={dxMax}
                y1={fcQ}
                y2={fcMax}
                fill={COLORS.tealFaint}
                fillOpacity={0.35}
                stroke={COLORS.tealSoft}
                strokeDasharray="3 3"
                label={{
                  value: 'Top quartile on both axes',
                  position: 'insideTopRight',
                  fontSize: 11,
                  fill: COLORS.teal,
                }}
              />
              <XAxis
                type="number"
                dataKey="dx"
                name="Δdetection"
                domain={[0, Math.ceil(dxMax)]}
                tick={{ fontSize: 11 }}
                stroke={COLORS.border}
                label={{
                  value: 'Δ detection  (% more cells expressing, vs healthy →)',
                  position: 'insideBottom',
                  offset: -14,
                  fontSize: 11,
                  fill: COLORS.muted,
                }}
              />
              <YAxis
                type="number"
                dataKey="fc"
                name="log2FC"
                domain={[0, Math.ceil(fcMax)]}
                tick={{ fontSize: 11 }}
                stroke={COLORS.border}
                label={{
                  value: 'log2 fold-change  (level →)',
                  angle: -90,
                  position: 'insideLeft',
                  offset: 16,
                  fontSize: 11,
                  fill: COLORS.muted,
                }}
              />
              <ZAxis type="number" dataKey="z" range={[30, 340]} />
              <Tooltip content={<ScatterTooltip />} cursor={{ strokeDasharray: '3 3' }} />
              <Scatter data={others} fill={COLORS.tealSoft} fillOpacity={0.55} isAnimationActive={false} />
              <Scatter data={selPoint} fill={COLORS.crimson} isAnimationActive={false}>
                <LabelList
                  dataKey="gene"
                  position="top"
                  style={{ fontSize: 12, fontStyle: 'italic', fill: COLORS.crimson, fontWeight: 600 }}
                />
              </Scatter>
            </ScatterChart>
          </ResponsiveContainer>
        </ChartCard>

        {/* (d) off-target view */}
        <ChartCard
          title="Off-target check"
          sub={`Absolute abundance (TPM) — worst off-target is ${worstOffTpmLabel}`}
          filename={`${gene.gene}_off_target`}
          legend={
            <>
              <span className="lk">
                <Swatch color={COLORS.crimson} /> Pathogenic cells (TPM)
              </span>
              <span className="lk">
                <Swatch color={COLORS.teal} /> Worst off-target (TPM)
              </span>
            </>
          }
          note={offTargetRatio ? `${gene.gene} is ${offTargetRatio.toFixed(1)}x more abundant in pathogenic cells than in the worst off-target population. Absolute TPM from our own cohorts — no activation model involved, so nothing here depends on the uncalibrated Hill curve.` : "Absolute abundance in pathogenic vs worst off-target population."}
        >
          <ResponsiveContainer width="100%" height={210}>
            <BarChart data={offTarget} margin={{ top: 8, right: 12, bottom: 4, left: -12 }}>
              <CartesianGrid vertical={false} stroke={COLORS.border} />
              <XAxis dataKey="name" tick={{ fontSize: 12, fontStyle: 'italic' }} stroke={COLORS.border} />
              <YAxis
                tick={{ fontSize: 11 }}
                stroke={COLORS.border}
                width={64}
                tickFormatter={(v) => (v >= 1000 ? `${(v / 1000).toFixed(1)}k` : Math.round(v))}
              />
              <Tooltip
                cursor={{ fill: 'rgba(0,0,0,0.03)' }}
                formatter={(v, n) => [`${Number(v).toLocaleString()} TPM`, n]}
              />
              <Bar
                dataKey="onTarget"
                name="Pathogenic (TPM)"
                fill={COLORS.crimson}
                radius={[2, 2, 0, 0]}
                isAnimationActive={false}
                maxBarSize={70}
              />
              <Bar
                dataKey="offTarget"
                name="Worst off-target (TPM)"
                fill={COLORS.teal}
                radius={[2, 2, 0, 0]}
                isAnimationActive={false}
                maxBarSize={70}
              />
            </BarChart>
          </ResponsiveContainer>
        </ChartCard>
      </div>

      {metricRows.length ? (
        <div className="chart-card full" style={{ marginTop: 24 }}>
          <div className="chart-head">
            <h3>
              Full metric set
              <span className="sub">  abundance · specificity · significance</span>
            </h3>
          </div>
          <div className="compare-table-wrap" style={{ padding: '4px 14px 14px' }}>
            <table className="compare-table metric-table">
              <tbody>
                {metricRows.map((r) => (
                  <tr key={r.k}>
                    <td>{r.label}</td>
                    <td className={r.k === 'DSS' ? 'racs' : undefined}>{fmt(r.v, r.d)}</td>
                  </tr>
                ))}
              </tbody>
            </table>
          </div>
        </div>
      ) : null}
    </div>
  )
}
