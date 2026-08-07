import { useState } from 'react'

// Collapsible threshold filters.
// Every slider here is computed directly from measured expression. The old
// RACS / Feas / OffMax sliders were removed with RACS itself: all three are
// outputs of the Hill activation curve, whose parameters are not fit to our
// data, so filtering on them would silently discard genes on a guess.
const MIN_FIELDS = [
  { key: 'Sep', label: 'Sep', max: 1, step: 0.01, d: 2 },
  { key: 'Repro', label: 'Repro', max: 1, step: 0.01, d: 2 },
]

export default function Filters({ filters, setFilters, activeCount, defaults, bounds }) {
  const [open, setOpen] = useState(false)

  const update = (key, value) => setFilters((f) => ({ ...f, [key]: value }))
  const reset = () => setFilters({ ...defaults })

  const dp = bounds?.detect_P || [0, 100]
  const fc = bounds?.log2FC || [0, 6]
  const tp = bounds?.tpm_P || [0, 1000]

  return (
    <div className="panel">
      <button className={`filters-toggle${open ? ' open' : ''}`} onClick={() => setOpen((o) => !o)}>
        <span className="caret">▶</span>
        Filters
        {activeCount > 0 ? <span className="count">{activeCount} active</span> : null}
      </button>

      {open ? (
        <div className="filters-body">
          {MIN_FIELDS.map((f) => (
            <div className="slider-row" key={f.key}>
              <label htmlFor={`flt-${f.key}`}>{f.label} ≥</label>
              <input
                id={`flt-${f.key}`}
                type="range"
                min="0"
                max={f.max}
                step={f.step}
                value={filters[f.key]}
                onChange={(e) => update(f.key, Number(e.target.value))}
              />
              <span className="thresh">{filters[f.key].toFixed(f.d)}</span>
            </div>
          ))}

          <div className="filters-divider" />

          <div className="slider-row">
            <label htmlFor="flt-detect">Detect % ≥</label>
            <input
              id="flt-detect"
              type="range"
              min={Math.floor(dp[0])}
              max={Math.ceil(dp[1])}
              step="1"
              value={filters.detect_P}
              onChange={(e) => update('detect_P', Number(e.target.value))}
            />
            <span className="thresh">{filters.detect_P.toFixed(0)}%</span>
          </div>
          <div className="slider-row">
            <label htmlFor="flt-log2fc">Log2FC ≥</label>
            <input
              id="flt-log2fc"
              type="range"
              min={Math.floor(fc[0])}
              max={Math.ceil(fc[1])}
              step="0.1"
              value={filters.log2FC}
              onChange={(e) => update('log2FC', Number(e.target.value))}
            />
            <span className="thresh">{filters.log2FC.toFixed(1)}</span>
          </div>
          <div className="slider-row">
            <label htmlFor="flt-tpm">TPM ≥</label>
            <input
              id="flt-tpm"
              type="range"
              min="0"
              max={Math.ceil(tp[1])}
              step="5"
              value={filters.tpm_P}
              onChange={(e) => update('tpm_P', Number(e.target.value))}
            />
            <span className="thresh">{filters.tpm_P.toFixed(0)}</span>
          </div>

          <div className="filters-actions">
            <span className="muted" style={{ fontSize: 12 }}>
              Detection floor and TPM floor keep sparse genes out. All four are measured
              quantities — nothing here passes through the activation model.
            </span>
            <button className="link-btn" onClick={reset}>
              Reset
            </button>
          </div>
        </div>
      ) : null}
    </div>
  )
}
