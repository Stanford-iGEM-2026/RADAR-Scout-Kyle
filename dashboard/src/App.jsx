import { useEffect, useMemo, useState } from 'react'
import Header from './components/Header'
import GeneList from './components/GeneList'
import Filters from './components/Filters'
import DetailPanel from './components/DetailPanel'
import ComparePanel from './components/ComparePanel'
import UmapPanel from './components/UmapPanel'
import VolcanoPanel from './components/VolcanoPanel'
import CrossCohortPanel from './components/CrossCohortPanel'
import FormulaPanel from './components/FormulaPanel'
import ComparisonPanel from './components/ComparisonPanel'
import CellTypeExpressionPanel from './components/CellTypeExpressionPanel'
import MagicBulletPanel from './components/MagicBulletPanel'
import AndGatePanel from './components/AndGatePanel'
import { RANK_METRICS, MAGIC_KEY, exportCsv, hasCol, extent } from './lib/utils'

const BASE_FILTERS = { Sep: 0, Repro: 0, detect_P: 0, log2FC: 0, tpm_P: 0 }

// Non-gene keys inside a umap record; everything else is an expression column.
const UMAP_META_KEYS = new Set(['UMAP1', 'UMAP2', 'cell_type', 'pop', 'donor'])

export default function App() {
  // manifest + per-disease payloads
  const [diseases, setDiseases] = useState(null)
  const [activeKey, setActiveKey] = useState(null)
  const [genes, setGenes] = useState(null)
  const [umap, setUmap] = useState(null)
  const [volcano, setVolcano] = useState(null)
  const [ctExpr, setCtExpr] = useState(null)
  const [crossCohort, setCrossCohort] = useState(null)
  const [magic, setMagic] = useState(null)
  const [andGate, setAndGate] = useState(null)
  const [loading, setLoading] = useState(true)
  const [error, setError] = useState(null)

  // view state — the cross-cohort Consensus score is the default lens
  const [rankMetric, setRankMetric] = useState('RCS')
  const [query, setQuery] = useState('')
  const [sortKey, setSortKey] = useState('RCS')
  const [sortDir, setSortDir] = useState('desc')
  const [filters, setFilters] = useState(BASE_FILTERS)
  const [selected, setSelected] = useState(null)
  const [compareOpen, setCompareOpen] = useState(false)
  const [compareIds, setCompareIds] = useState([])

  const base = import.meta.env.BASE_URL || '/'

  // ---- load the disease manifest + shared cross-cohort once ---------------- //
  useEffect(() => {
    Promise.all([
      fetch(`${base}data/diseases.json`).then((r) => {
        if (!r.ok) throw new Error(`diseases.json ${r.status}`)
        return r.json()
      }),
      fetch(`${base}data/cross_cohort.json`)
        .then((r) => (r.ok ? r.json() : null))
        .catch(() => null),
      fetch(`${base}data/magic_bullet.json`)
        .then((r) => (r.ok ? r.json() : null))
        .catch(() => null),
      fetch(`${base}data/and_gate.json`)
        .then((r) => (r.ok ? r.json() : null))
        .catch(() => null),
    ])
      .then(([manifest, xc, mb, ag]) => {
        setMagic(mb)
        setAndGate(ag)
        const list = manifest?.diseases || []
        setDiseases(list)
        setCrossCohort(xc)
        if (list.length) setActiveKey(list[0].key)
      })
      .catch((e) => setError(e.message))
  }, [])

  const isMagic = activeKey === MAGIC_KEY
  const info = useMemo(
    () => (diseases && activeKey && !isMagic ? diseases.find((d) => d.key === activeKey) : null),
    [diseases, activeKey, isMagic],
  )

  // ---- load the selected disease's gene records (+ umap if present) --------- //
  useEffect(() => {
    if (isMagic) {
      setLoading(false)
      return
    }
    if (!info) return
    let cancelled = false
    setLoading(true)
    setGenes(null)
    setUmap(null)
    setVolcano(null)
    setCtExpr(null)

    const jobs = [
      fetch(`${base}data/${info.key}_racs.json`).then((r) => {
        if (!r.ok) throw new Error(`${info.key}_racs.json ${r.status}`)
        return r.json()
      }),
    ]
    // The pooled key has no umap of its own — fetch the disease's umap_key file.
    const umapKey = info.has_umap && info.umap_key ? info.umap_key : null
    jobs.push(
      umapKey
        ? fetch(`${base}data/${umapKey}_umap.json`)
            .then((r) => (r.ok ? r.json() : null))
            .catch(() => null)
        : Promise.resolve(null),
    )
    // Full-distribution volcano set (the ranked table is up-regulated by construction,
    // so it cannot show the down-regulated half on its own).
    jobs.push(
      fetch(`${base}data/${info.key}_volcano.json`)
        .then((r) => (r.ok ? r.json() : null))
        .catch(() => null),
    )
    // Absolute per-cell-type abundance for the profiled trigger genes (optional).
    jobs.push(
      fetch(`${base}data/${info.key}_celltype_expr.json`)
        .then((r) => (r.ok ? r.json() : null))
        .catch(() => null),
    )

    Promise.all(jobs)
      .then(([racs, um, vol, ct]) => {
        if (cancelled) return
        setGenes(racs)
        setUmap(um)
        setVolcano(vol)
        setCtExpr(ct)
        setSelected(racs.length ? racs[0].gene : null)
        setCompareIds([])
        setLoading(false)
      })
      .catch((e) => {
        if (!cancelled) {
          setError(e.message)
          setLoading(false)
        }
      })
    return () => {
      cancelled = true
    }
  }, [info, isMagic])

  const hasFDR = useMemo(() => hasCol(genes, 'FDR'), [genes])

  // The AND-gate profile is computed per cohort; surface the one belonging to
  // whichever disease tab is open.
  const gateData = useMemo(() => {
    if (!andGate || !info) return null
    return Object.values(andGate).find((g) => g.disease_key === info.key) || null
  }, [andGate, info])
  const isKeloid = info?.disease === 'keloid'

  // if the active rank metric isn't available for this disease, fall back to the
  // first metric that is (Consensus normally).
  useEffect(() => {
    if (genes && !hasCol(genes, rankMetric)) {
      const fallback = Object.keys(RANK_METRICS).find((k) => hasCol(genes, k))
      if (fallback) setRankMetric(fallback)
    }
  }, [genes, rankMetric])

  // keep the display sort valid when switching diseases (a metric column may
  // vanish, e.g. DSS/Repro absent for some cohorts).
  useEffect(() => {
    if (genes && sortKey && !hasCol(genes, sortKey)) setSortKey(rankMetric)
  }, [genes, sortKey, rankMetric])

  // when the rank metric changes, default the display sort to match it
  useEffect(() => {
    setSortKey(rankMetric)
    setSortDir('desc')
  }, [rankMetric])

  // filter bounds for the dynamic sliders (detect_P, log2FC)
  const bounds = useMemo(() => {
    if (!genes) return null
    return {
      detect_P: extent(genes, 'detect_P'),
      log2FC: extent(genes, 'log2FC'),
      tpm_P: extent(genes, 'tpm_P'),
    }
  }, [genes])

  // rank by the active metric (stable, independent of the display sort)
  const ranked = useMemo(() => {
    if (!genes) return []
    const mk = rankMetric
    const byMetric = [...genes].sort((a, b) => (b[mk] ?? -Infinity) - (a[mk] ?? -Infinity))
    const rankMap = new Map(byMetric.map((g, i) => [g.gene, i + 1]))
    return genes.map((g) => ({ ...g, _rank: rankMap.get(g.gene) }))
  }, [genes, rankMetric])

  // ---- filter + search + sort --------------------------------------------- //
  const filtered = useMemo(() => {
    const q = query.trim().toLowerCase()
    // Component metrics may be absent for some cohorts (e.g. Repro in PF); treat
    // a missing value as "passes" so the default (0) filters never hide genes.
    const geq = (v, t) => v === undefined || v === null || v >= t
    let out = ranked.filter(
      (g) =>
        geq(g.Sep, filters.Sep) &&
        geq(g.Repro, filters.Repro) &&
        geq(g.detect_P, filters.detect_P) &&
        geq(g.log2FC, filters.log2FC) &&
        geq(g.tpm_P, filters.tpm_P),
    )
    if (q) out = out.filter((g) => g.gene.toLowerCase().includes(q))
    const dir = sortDir === 'desc' ? -1 : 1
    out = [...out].sort((a, b) => {
      const av = a[sortKey]
      const bv = b[sortKey]
      if (av === bv) return a._rank - b._rank
      if (av === undefined || av === null) return 1
      if (bv === undefined || bv === null) return -1
      return (av < bv ? -1 : 1) * dir
    })
    return out
  }, [ranked, filters, query, sortKey, sortDir])

  const maxMetric = useMemo(() => {
    const mk = rankMetric
    return ranked.length ? Math.max(...ranked.map((g) => g[mk] ?? 0)) : 0
  }, [ranked, rankMetric])

  const activeFilterCount = useMemo(() => {
    let n = 0
    if (filters.Sep > 0) n++
    if (filters.Repro > 0) n++
    if (filters.detect_P > 0) n++
    if (filters.log2FC > 0) n++
    if (filters.tpm_P > 0) n++
    return n
  }, [filters])

  const selectedGene = useMemo(
    () => ranked.find((g) => g.gene === selected) || null,
    [ranked, selected],
  )
  const compareGenes = useMemo(
    () => compareIds.map((id) => ranked.find((g) => g.gene === id)).filter(Boolean),
    [ranked, compareIds],
  )

  // umap expression columns (genes embedded in the umap json)
  const umapGeneCols = useMemo(() => {
    if (!umap || !umap.length) return []
    return Object.keys(umap[0]).filter((k) => !UMAP_META_KEYS.has(k))
  }, [umap])

  // the cohort whose single-cell data backs the umap (for the panel label)
  const umapCohort = useMemo(
    () => info?.cohorts?.find((c) => c.key === info.umap_key) || null,
    [info],
  )

  // keep selection valid when filters hide the current gene
  useEffect(() => {
    if (selected && !filtered.some((g) => g.gene === selected) && filtered.length) {
      setSelected(filtered[0].gene)
    }
  }, [filtered, selected])

  // ---- handlers ------------------------------------------------------------ //
  const onSort = (key) => {
    if (key === sortKey) {
      setSortDir((d) => (d === 'desc' ? 'asc' : 'desc'))
    } else {
      setSortKey(key)
      setSortDir('desc')
    }
  }

  const toggleCompare = (id) =>
    setCompareIds((ids) => {
      if (ids.includes(id)) return ids.filter((x) => x !== id)
      if (ids.length >= 4) return ids // cap at 4
      return [...ids, id]
    })

  const selectGene = (g) => {
    setSelected(g)
    setCompareOpen(false)
  }

  // From the convergence view, open a gene in whichever organ ranks it highest —
  // that is the cohort where the evidence for it is strongest.
  const openGeneInBestOrgan = (g) => {
    const rec = (magic?.genes || []).find((x) => x.gene === g)
    let target = null
    if (rec) {
      let best = Infinity
      for (const [organ, v] of Object.entries(rec.per_organ || {})) {
        if (v?.rank != null && v.rank < best) {
          best = v.rank
          target = organ
        }
      }
    }
    const d = target
      ? (diseases || []).find((x) => x.disease === target)
      : (diseases || [])[0]
    if (d) setActiveKey(d.key)
    setQuery(g)
    setSelected(g)
    setCompareOpen(false)
  }

  if (error) {
    return (
      <div className="app">
        <div className="error">
          Failed to load data: {error}
          <div className="muted" style={{ marginTop: 8, fontSize: 13 }}>
            Ensure <code>public/data/diseases.json</code> and the per-disease files exist, then
            reload.
          </div>
        </div>
      </div>
    )
  }

  if (!diseases) {
    return (
      <div className="app">
        <div className="loading">Loading disease manifest…</div>
      </div>
    )
  }

  return (
    <div className="app">
      <Header
        diseases={diseases}
        activeKey={activeKey}
        setActiveKey={setActiveKey}
        info={info}
        query={query}
        setQuery={setQuery}
        nCandidates={filtered.length}
        nTotal={ranked.length}
        loading={loading}
      />

      {isMagic ? null : <ComparisonPanel info={info} />}

      {/* rank-metric toggle */}
      {isMagic ? null : (
      <div className="rank-toggle-bar">
        <div className="rank-toggle">
          <span className="rt-label">Rank by</span>
          <div className="seg">
            {Object.values(RANK_METRICS).map((m) => (
              <button
                key={m.key}
                className={`seg-btn${rankMetric === m.key ? ' active' : ''}`}
                onClick={() => setRankMetric(m.key)}
                disabled={!hasCol(genes, m.key)}
                title={!hasCol(genes, m.key) ? `${m.label} not available for this cohort` : undefined}
              >
                {m.label}
              </button>
            ))}
          </div>
        </div>
      </div>
      )}

      {isMagic ? null : <FormulaPanel rankMetric={rankMetric} />}

      {isMagic ? (
        <MagicBulletPanel data={magic} onSelectGene={openGeneInBestOrgan} />
      ) : loading ? (
        <div className="loading">
          Loading {info?.disease}
          {info?.n_cohorts ? ` · ${info.n_cohorts} cohort${info.n_cohorts > 1 ? 's' : ''}` : ''}…
        </div>
      ) : (
        <>
          <div className="main-grid">
            {/* left column: list + filters */}
            <div>
              <GeneList
                genes={filtered}
                maxMetric={maxMetric}
                rankMetric={rankMetric}
                selected={selected}
                onSelect={setSelected}
                sortKey={sortKey}
                sortDir={sortDir}
                onSort={onSort}
                compareIds={compareIds}
                onToggleCompare={toggleCompare}
                compareEnabled={compareOpen}
              />
              <Filters
                filters={filters}
                setFilters={setFilters}
                activeCount={activeFilterCount}
                defaults={BASE_FILTERS}
                bounds={bounds}
              />
              <div className="panel">
                <div className="panel-body" style={{ display: 'flex', gap: 10, flexWrap: 'wrap' }}>
                  <button className="chip" onClick={() => exportCsv(filtered, `${activeKey}_filtered.csv`)}>
                    Download CSV ({filtered.length})
                  </button>
                  <button
                    className={`chip${compareOpen ? ' active' : ''}`}
                    onClick={() => setCompareOpen((o) => !o)}
                  >
                    {compareOpen ? 'Exit compare mode' : 'Compare mode'}
                  </button>
                </div>
              </div>
            </div>

            {/* right column: detail or compare */}
            <div>
              {compareOpen ? (
                <div className="panel">
                  <div className="panel-head">
                    <h2>Compare targets</h2>
                    <span className="hint">Up to 4 genes</span>
                  </div>
                  <ComparePanel
                    genes={compareGenes}
                    onRemove={(id) => toggleCompare(id)}
                    onClear={() => setCompareIds([])}
                  />
                </div>
              ) : (
                <>
                  {selectedGene ? (
                    <div style={{ marginBottom: 14, display: 'flex', gap: 10, flexWrap: 'wrap' }}>
                      <button
                        className="chip"
                        onClick={() => {
                          toggleCompare(selectedGene.gene)
                          setCompareOpen(true)
                        }}
                      >
                        + Add “{selectedGene.gene}” to compare
                      </button>
                    </div>
                  ) : null}
                  <DetailPanel
                    gene={selectedGene}
                    allGenes={ranked}
                    rank={selectedGene?._rank}
                    cohorts={info?.cohorts || []}
                  />
                </>
              )}
            </div>
          </div>

          {/* full-width analysis panels */}
          <div className="panels-stack">
            {ctExpr ? (
              <CellTypeExpressionPanel
                data={ctExpr}
                gene={selected}
                pathogenicHint={info?.cohorts?.[0]?.comparison?.cell_type}
              />
            ) : null}
            {gateData ? (
              <AndGatePanel
                data={gateData}
                selectedGene={selected}
                onSelectGene={selectGene}
              />
            ) : null}
            {hasFDR || hasCol(genes, 'p_value') ? (
              <div className="panel viz-panel">
                <div className="panel-head">
                  <h2>Differential expression</h2>
                  <span className="hint">Volcano · click a point to select</span>
                </div>
                <div className="panel-body">
                  <VolcanoPanel
                    genes={volcano && volcano.length ? volcano : genes}
                    selectedGene={selected}
                    onSelect={selectGene}
                    hasFDR={hasFDR}
                    isFullSet={Boolean(volcano && volcano.length)}
                  />
                </div>
              </div>
            ) : null}

            {info?.has_umap && info?.umap_key && umap && umap.length ? (
              <div className="panel viz-panel">
                <div className="panel-head">
                  <h2>Cell embedding</h2>
                  <span className="hint" style={{ textTransform: 'capitalize' }}>
                    {umapCohort?.cell_type ?? info.disease} · {umapCohort?.cohort ?? 'Single-cell atlas'}
                  </span>
                </div>
                <div className="panel-body">
                  <UmapPanel points={umap} geneCols={umapGeneCols} selectedGene={selected} />
                </div>
              </div>
            ) : null}

            {isKeloid && crossCohort ? (
              <CrossCohortPanel rows={crossCohort} onSelect={selectGene} />
            ) : null}
          </div>
        </>
      )}

    </div>
  )
}
