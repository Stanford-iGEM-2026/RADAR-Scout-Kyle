// Shared helpers: brand colors, formatting, CSV export, chart-SVG/PNG download.

// Sentinel disease key for the cross-organ convergence view. It is not a disease,
// so it never appears in the manifest — the selector injects it separately.
export const MAGIC_KEY = '__magic_bullet__'

export const COLORS = {
  crimson: '#8e1918',
  crimsonSoft: '#b45150',
  teal: '#1c7170',
  tealSoft: '#5aa3a2',
  tealFaint: '#cfe3e3',
  ink: '#141414',
  muted: '#6b6b6b',
  border: '#e6e6e6',
  borderStrong: '#d5d5d5',
}

// Component fields shown across list / filters / compare.
export const COMPONENTS = [
  { key: 'spec_score', label: 'Sensor' },
  { key: 'DSS', label: 'DSS' },
  { key: 'log2FC', label: 'log2FC' },
  { key: 'detect_P', label: 'Detect %' },
  { key: 'Sep', label: 'Sep' },
]

// The ways a target can be ranked. Each carries the exact formula it computes and a
// plain-language reading of every term, so the ranking is never a black box.
// `scale` describes what the displayed number actually means.
export const RANK_METRICS = {
  RCS: {
    key: 'RCS',
    label: 'Consensus',
    long: 'Consensus score',
    d: 1,
    color: '#1c7170',
    // The consensus score itself is a percentile over ~10,000 genes, so every
    // shortlisted gene sits at 99–100 and the number cannot separate them. Display
    // the bootstrap P(top 10) instead — it spreads across the whole 0–1 range.
    displayKey: 'spec_score',
    displayLabel: 'Sensor score',
    displayD: 3,
    scale:
      'Genes are ordered by consensus; the number shown is the Sensor score, and "rank 1-8" is the bootstrap rank interval.',
    formula: 'Consensus(g) = [ Σ_cohorts Σ_metrics  w_cohort · w_metric · percentile(g) ] × coverage(g)',
    summary:
      'Averages each gene’s percentile rank across every cohort AND every metric, then penalises genes missing from some cohorts.',
    terms: [
      ['percentile(g)', 'The gene’s rank within one cohort on one metric, 0–100 (100 = best). Using ranks, not raw values, makes the score immune to scale and calibration.'],
      ['w_cohort = √(donors)', 'Bigger cohorts count more. A 39-donor cohort outweighs a 3-donor one.'],
      ['w_metric', 'Sensor 1.0 · DSS 1.0 · log2FC 0.8 · Sep 0.3 · Detection 0.3 — weighted toward disease specificity, because Sep alone also rewards mere cell-type identity.'],
      ['coverage(g) = 0.5 + 0.5·(cohorts with the gene / all cohorts)', 'A gene found in 1 of 4 cohorts cannot outrank one reproduced in all 4.'],
    ],
  },
  DSS: {
    key: 'DSS',
    label: 'DSS',
    long: 'Disease specificity',
    d: 2,
    color: '#1c7170',
    scale: 'Unbounded, ≥ 0. Genes not up-regulated in disease score exactly 0.',
    formula: 'DSS(g) = max(log2FC, 0) × log10(mean_P + 1)',
    summary: 'Classic disease-marker score: how strongly up-regulated the gene is, weighted by how abundant it is in the pathogenic cells.',
    terms: [
      ['log2FC', 'Log2 ratio of mean expression, pathogenic vs healthy counterpart. Clipped at 0 so down-regulated genes score 0.'],
      ['mean_P', 'Mean expression in pathogenic cells (CP10k), averaged per donor.'],
    ],
  },
  spec_score: {
    key: 'spec_score',
    label: 'Sensor',
    long: 'Detection specificity',
    d: 2,
    color: '#8e1918',
    scale: 'Unbounded, ≥ 0. This is the most RADAR-native metric.',
    formula: 'Sensor(g) = max(log2FC, 0) × max(detection_P − detection_ref, 0) / 100',
    summary:
      'Rewards near-binary targets: ON in most pathogenic cells, OFF in healthy ones.',
    terms: [
      ['log2FC', 'Fold-change in expression level, pathogenic vs reference.'],
      ['detection_P − detection_ref', 'Difference in the percentage of cells expressing the gene at all. A level change is not enough — the sensor needs the gene present in the cell.'],
    ],
  },
}

// Categorical palette for cell types etc. — brand-forward, muted, no neon.
export const PALETTE = [
  '#8e1918', '#1c7170', '#b45150', '#5aa3a2', '#c98a2b',
  '#6b6b6b', '#4a6d8c', '#8a6ea3', '#a3a3a3', '#3f7d54',
  '#c25b7a', '#7a8a3f', '#2f5d5c', '#b8823a', '#555555',
]

export const fmt = (v, d = 3) =>
  v === null || v === undefined || Number.isNaN(v) ? '—' : Number(v).toFixed(d)

// True if the field exists (and isn't null) on the first record.
export const hasCol = (rows, key) =>
  Array.isArray(rows) && rows.length > 0 && rows[0][key] !== undefined && rows[0][key] !== null

// Reds-style sequential colormap on t in [0,1] → 'rgb(...)'. White → crimson.
export function reds(t) {
  const x = Math.max(0, Math.min(1, Number.isFinite(t) ? t : 0))
  // interpolate #fff5f0 (near-white) → #8e1918 (crimson), gamma-ish for punch
  const g = Math.pow(x, 0.85)
  const r = Math.round(255 + (142 - 255) * g)
  const gg = Math.round(245 + (25 - 245) * g)
  const b = Math.round(240 + (24 - 240) * g)
  return `rgb(${r},${gg},${b})`
}

// Min/max of a numeric field, robust to missing values.
export function extent(rows, key) {
  let lo = Infinity
  let hi = -Infinity
  for (const r of rows) {
    const v = r[key]
    if (typeof v === 'number' && Number.isFinite(v)) {
      if (v < lo) lo = v
      if (v > hi) hi = v
    }
  }
  if (lo === Infinity) return [0, 1]
  if (lo === hi) return [lo - 0.5, hi + 0.5]
  return [lo, hi]
}

// Trigger a browser download of a Blob.
function downloadBlob(blob, filename) {
  const url = URL.createObjectURL(blob)
  const a = document.createElement('a')
  a.href = url
  a.download = filename
  document.body.appendChild(a)
  a.click()
  document.body.removeChild(a)
  URL.revokeObjectURL(url)
}

// Export an array of gene objects to CSV (respects a column order).
export function exportCsv(rows, filename = 'racs_table.csv') {
  if (!rows.length) return
  const cols = [
    'gene', 'spec_score', 'DSS', 'Sep', 'Repro', 'log2FC', 'detect_P', 'detect_H',
    'delta_detect', 'tpm_P', 'tpm_H', 'tpm_B', 'FDR', 'p_value',
    'celltype_spec', 'disease_spec', 'n_donors',
  ]
  const present = cols.filter((c) => c in rows[0])
  const header = present.join(',')
  const body = rows
    .map((r) =>
      present
        .map((c) => {
          const val = r[c]
          if (typeof val === 'string' && (val.includes(',') || val.includes('"'))) {
            return `"${val.replace(/"/g, '""')}"`
          }
          return val ?? ''
        })
        .join(','),
    )
    .join('\n')
  downloadBlob(new Blob([`${header}\n${body}\n`], { type: 'text/csv;charset=utf-8' }), filename)
}

// Locate the <svg> a recharts container rendered inside `container`, clone it,
// inline a white background + font, and hand back a serialized standalone SVG.
function serializeChartSvg(container) {
  const svg = container?.querySelector('svg')
  if (!svg) return null
  const clone = svg.cloneNode(true)
  const width = svg.clientWidth || svg.getBoundingClientRect().width || 600
  const height = svg.clientHeight || svg.getBoundingClientRect().height || 360
  clone.setAttribute('xmlns', 'http://www.w3.org/2000/svg')
  clone.setAttribute('width', width)
  clone.setAttribute('height', height)
  clone.setAttribute('viewBox', `0 0 ${width} ${height}`)
  // white background rect so exported file isn't transparent
  const rect = document.createElementNS('http://www.w3.org/2000/svg', 'rect')
  rect.setAttribute('width', '100%')
  rect.setAttribute('height', '100%')
  rect.setAttribute('fill', '#ffffff')
  clone.insertBefore(rect, clone.firstChild)
  const style = document.createElementNS('http://www.w3.org/2000/svg', 'style')
  style.textContent =
    "text{font-family:-apple-system,BlinkMacSystemFont,'Inter',system-ui,sans-serif;}"
  clone.insertBefore(style, clone.firstChild)
  return { markup: new XMLSerializer().serializeToString(clone), width, height }
}

export function downloadChartSvg(container, filename = 'chart.svg') {
  const out = serializeChartSvg(container)
  if (!out) return
  downloadBlob(new Blob([out.markup], { type: 'image/svg+xml;charset=utf-8' }), filename)
}

// Rasterize the chart SVG to PNG via a canvas (2x for crispness).
export function downloadChartPng(container, filename = 'chart.png') {
  const out = serializeChartSvg(container)
  if (!out) return
  const { markup, width, height } = out
  const scale = 2
  const img = new Image()
  const svgBlob = new Blob([markup], { type: 'image/svg+xml;charset=utf-8' })
  const url = URL.createObjectURL(svgBlob)
  img.onload = () => {
    const canvas = document.createElement('canvas')
    canvas.width = width * scale
    canvas.height = height * scale
    const ctx = canvas.getContext('2d')
    ctx.scale(scale, scale)
    ctx.drawImage(img, 0, 0)
    URL.revokeObjectURL(url)
    canvas.toBlob((blob) => {
      if (blob) downloadBlob(blob, filename)
    }, 'image/png')
  }
  img.onerror = () => URL.revokeObjectURL(url)
  img.src = url
}
