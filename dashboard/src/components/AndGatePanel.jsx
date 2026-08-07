import { useMemo, useState } from 'react'
import {
  ScatterChart, Scatter, XAxis, YAxis, ZAxis, CartesianGrid, ResponsiveContainer, Tooltip,
} from 'recharts'
import ChartCard from './ChartCard'
import Disclosure from './Disclosure'
import { COLORS, fmt } from '../lib/utils'

const pct = (v) => (v == null || Number.isNaN(v) ? '—' : `${(v * 100).toFixed(1)}%`)

function GateTooltip({ active, payload }) {
  if (!active || !payload?.length) return null
  const p = payload[0].payload
  return (
    <div className="rc-tooltip">
      <div className="tt-title" style={{ fontStyle: 'normal' }}>{p.label}</div>
      <div className="tt-row"><span className="tt-k">Fires in target</span><span>{pct(p.onP)}</span></div>
      <div className="tt-row"><span className="tt-k">Worst leak</span><span>{pct(p.leak)}</span></div>
      <div className="tt-row"><span className="tt-k">Selectivity</span><span>{fmt(p.sel, 1)}×</span></div>
    </div>
  )
}

export default function AndGatePanel({ data, selectedGene, onSelectGene }) {
  const [criterion, setCriterion] = useState('sel')
  const [order, setOrder] = useState('pairs')

  const rows = useMemo(() => {
    if (!data) return []
    if (order === 'triples') return data.triples || []
    return criterion === 'sel' ? data.pairs_by_sel || [] : data.pairs || []
  }, [data, criterion, order])

  // Combinations containing the gene the user has selected in the ranked list.
  const forGene = useMemo(() => {
    if (!data || !selectedGene) return []
    const all = [...(data.pairs || []), ...(data.triples || [])]
    return all
      .filter((x) => x.genes.includes(selectedGene))
      .sort((a, b) => (criterion === 'sel' ? b.sel - a.sel : b.J - a.J))
      .slice(0, 8)
  }, [data, selectedGene, criterion])

  const scatter = useMemo(() => {
    if (!data) return { singles: [], pairs: [], triples: [] }
    const mk = (x, kind) => ({
      label: Array.isArray(x.genes) ? x.genes.join(' + ') : x.gene,
      onP: x.onP, leak: x.leak, sel: x.sel, kind, z: 60,
    })
    return {
      singles: (data.singles || []).map((x) => mk(x, 'single')),
      pairs: (data.pairs || []).map((x) => mk(x, 'pair')),
      triples: (data.triples || []).map((x) => mk(x, 'triple')),
    }
  }, [data])

  if (!data) return null

  const bestSingleSel = data.best_single_sel
  const bestPairSel = data.best_pair_sel
  const gainSel = bestSingleSel ? bestPairSel / bestSingleSel : null
  const topSel = (data.pairs_by_sel || [])[0]
  const bestSingle = (data.singles || [])[0]

  return (
    <div className="panel viz-panel">
      <div className="panel-head">
        <h2>AND-gate combinations</h2>
        <span className="hint">
          {data.cohort} · {data.n_cells?.P?.toLocaleString()} target cells ·{' '}
          {data.n_donors?.P} donors
        </span>
      </div>
      <div className="panel-body">
        {/* ---- the trade-off, stated up front ---- */}
        <div className="ag-verdict">
          <div className="ag-figure">
            <span className="ag-n">{gainSel ? `${gainSel.toFixed(1)}×` : '—'}</span>
            <span className="ag-cap">Selectivity gain</span>
          </div>
          <div>
            <h3>
              {topSel
                ? `${topSel.genes.join(' AND ')} reaches ${fmt(topSel.sel, 0)}× selectivity`
                : 'No combination clears the coverage floor'}
            </h3>
            <p>
              {topSel && bestSingle ? (
                <>
                  The best single trigger here is <strong>{bestSingle.gene}</strong> at{' '}
                  {fmt(bestSingle.sel, 1)}× — it fires in {pct(bestSingle.onP)} of target cells and
                  leaks into {pct(bestSingle.leak)} of the worst off-target population. Requiring{' '}
                  {topSel.genes.map((g, i) => (
                    <span key={g}>
                      {i > 0 ? <span className="ag-and">AND</span> : null}
                      <strong>{g}</strong>
                    </span>
                  ))}{' '}
                  cuts the leak to{' '}
                  {pct(topSel.leak)} while still firing in {pct(topSel.onP)} of target cells. That is
                  the whole trade: an AND gate always costs coverage, and it is worth taking only
                  when the leak falls faster than the coverage does.
                </>
              ) : (
                'Every pair fell below the minimum coverage threshold.'
              )}
            </p>
          </div>
        </div>

        {/* ---- partner finder for the selected gene ---- */}
        {selectedGene ? (
          <div className="ag-partner">
            <div className="ag-partner-head">
              Best partners for <em>{selectedGene}</em>
            </div>
            {forGene.length ? (
              <div className="ag-partner-rows">
                {forGene.map((x) => (
                  <div className="ag-partner-row" key={x.genes.join('|')}>
                    <span className="ag-combo">
                      {x.genes.map((g, i) => (
                        <span key={g}>
                          {i > 0 ? <span className="ag-and">AND</span> : null}
                          <button
                            className={`gene-link${g === selectedGene ? ' strong' : ''}`}
                            onClick={() => onSelectGene?.(g)}
                          >
                            {g}
                          </button>
                        </span>
                      ))}
                    </span>
                    <span className="ag-m">{pct(x.onP)}<i>fires</i></span>
                    <span className="ag-m">{pct(x.leak)}<i>leak</i></span>
                    <span className="ag-m strong">{fmt(x.sel, 1)}×<i>selectivity</i></span>
                  </div>
                ))}
              </div>
            ) : (
              <p className="muted" style={{ fontSize: 12, margin: '8px 0 0' }}>
                <em>{selectedGene}</em> is not among the top candidates profiled per cell for this
                cohort, so no combination containing it was evaluated.
              </p>
            )}
          </div>
        ) : null}

        {/* ---- controls ---- */}
        <div className="mb-controls" style={{ marginTop: 18 }}>
          <div className="seg">
            {[['sel', 'Rank by selectivity'], ['J', 'Rank by Youden J']].map(([k, l]) => (
              <button
                key={k}
                className={`seg-btn${criterion === k ? ' active' : ''}`}
                onClick={() => setCriterion(k)}
                disabled={order === 'triples'}
              >
                {l}
              </button>
            ))}
          </div>
          <div className="seg">
            {[['pairs', 'Pairs'], ['triples', 'Triples']].map(([k, l]) => (
              <button
                key={k}
                className={`seg-btn${order === k ? ' active' : ''}`}
                onClick={() => setOrder(k)}
              >
                {l}
              </button>
            ))}
          </div>
        </div>

        {/* ---- combination table ---- */}
        <div className="mb-matrix-wrap" style={{ marginTop: 12 }}>
          <table className="mb-matrix">
            <thead>
              <tr>
                <th>Combination</th>
                <th className="mb-num">Fires in target</th>
                <th className="mb-num">Worst leak</th>
                <th className="mb-num">Selectivity</th>
                <th className="mb-num">Youden J</th>
                {order === 'pairs' ? <th className="mb-num">Co-dependence</th> : null}
                <th className="mb-th">Worst off-target</th>
              </tr>
            </thead>
            <tbody>
              {rows.slice(0, 25).map((x) => (
                <tr key={x.genes.join('|')}>
                  <td>
                    {x.genes.map((g, i) => (
                      <span key={g}>
                        {i > 0 ? <span className="ag-and">AND</span> : null}
                        <button className="gene-link" onClick={() => onSelectGene?.(g)}>{g}</button>
                      </span>
                    ))}
                  </td>
                  <td className="mb-num">{pct(x.onP)}</td>
                  <td className="mb-num">{pct(x.leak)}</td>
                  <td className="mb-num strong">{fmt(x.sel, 1)}×</td>
                  <td className="mb-num">{fmt(x.J, 3)}</td>
                  {order === 'pairs' ? (
                    <td
                      className="mb-num"
                      title="Observed co-detection divided by what independence would predict. Above 1 means the two genes mark the same cells."
                    >
                      {x.codep == null ? '—' : `${fmt(x.codep, 2)}×`}
                    </td>
                  ) : null}
                  <td className="mb-th">{x.worst_pop || '—'}</td>
                </tr>
              ))}
            </tbody>
          </table>
        </div>

        {/* ---- the frontier ---- */}
        <div style={{ marginTop: 20 }}>
          <ChartCard
            title="Coverage vs leak"
            sub="Every single, pair and triple · up-and-left is better"
            filename={`${data.cohort}_and_gate_frontier`}
            legend={
              <>
                <span className="lk"><span className="swatch" style={{ background: COLORS.muted }} /> Single</span>
                <span className="lk"><span className="swatch" style={{ background: COLORS.crimson }} /> Pair</span>
                <span className="lk"><span className="swatch" style={{ background: COLORS.teal }} /> Triple</span>
              </>
            }
            note="Each AND input pulls a point down (less leak) and left (less coverage). A combination is only worth building if it sits above the line its singles already trace."
          >
            <ResponsiveContainer width="100%" height={300}>
              <ScatterChart margin={{ top: 10, right: 18, bottom: 22, left: 4 }}>
                <CartesianGrid stroke={COLORS.border} />
                <XAxis
                  type="number" dataKey="onP" name="Fires in target"
                  tick={{ fontSize: 11 }} stroke={COLORS.border}
                  tickFormatter={(v) => `${Math.round(v * 100)}%`}
                  label={{ value: 'Fires in target cells  (coverage →)', position: 'insideBottom',
                           offset: -12, fontSize: 11, fill: COLORS.muted }}
                />
                <YAxis
                  type="number" dataKey="leak" name="Worst leak"
                  tick={{ fontSize: 11 }} stroke={COLORS.border}
                  tickFormatter={(v) => `${Math.round(v * 100)}%`}
                  label={{ value: 'Worst off-target leak', angle: -90, position: 'insideLeft',
                           offset: 14, fontSize: 11, fill: COLORS.muted }}
                />
                <ZAxis type="number" dataKey="z" range={[50, 60]} />
                <Tooltip content={<GateTooltip />} cursor={{ strokeDasharray: '3 3' }} />
                <Scatter data={scatter.singles} fill={COLORS.muted} fillOpacity={0.75} isAnimationActive={false} />
                <Scatter data={scatter.pairs} fill={COLORS.crimson} fillOpacity={0.7} isAnimationActive={false} />
                <Scatter data={scatter.triples} fill={COLORS.teal} fillOpacity={0.7} isAnimationActive={false} />
              </ScatterChart>
            </ResponsiveContainer>
          </ChartCard>
        </div>

        <Disclosure
          title="How the combinations are evaluated"
          sub="Real per-cell co-detection — not marginal rates multiplied together"
        >
          <p className="prov-lead">
            An AND gate fires only in cells where every input is present. Whether that helps depends
            entirely on how much the inputs overlap, which is a per-cell quantity: the ranked tables
            elsewhere in this portal store only marginal detection rates, and multiplying those
            assumes the genes fire independently.
          </p>
          <ol className="prov-steps">
            <li>
              <span className="prov-n">01</span>
              <div>
                <h4>Back to the cells</h4>
                <p>
                  For each cohort the top candidates are re-extracted from the raw count matrix as a
                  per-cell detection matrix — one row per cell, one bit per gene, detection meaning
                  at least one captured molecule, the same convention the scorer uses. Combinations
                  are then counted, never inferred.
                </p>
              </div>
            </li>
            <li>
              <span className="prov-n">02</span>
              <div>
                <h4>Donor-aware rates</h4>
                <p>
                  The ON rate is computed within each donor and then averaged across donors, with
                  donors contributing fewer than 10 cells dropped. Counting cells directly would let
                  one heavily-sampled patient decide which combination wins.
                </p>
              </div>
            </li>
            <li>
              <span className="prov-n">03</span>
              <div>
                <h4>Two criteria, because they disagree</h4>
                <p>
                  Youden J is coverage minus worst leak, and rewards firing broadly. Selectivity is
                  the coverage-to-leak ratio, and is what bounds off-target toxicity. AND-gating
                  almost always trades the first for the second, so both rankings are shown and the
                  choice is left to the designer rather than hidden in a composite.
                </p>
              </div>
            </li>
            <li>
              <span className="prov-n">04</span>
              <div>
                <h4>Co-dependence is reported, not assumed</h4>
                <p>
                  The co-dependence column is observed co-detection divided by the independence
                  prediction. Values above 1 mean the two genes mark largely the same cells, so the
                  gate costs coverage without buying much specificity. This is the column that would
                  be invisible — and silently assumed to be 1.0 — in any analysis built from
                  marginal rates alone.
                </p>
              </div>
            </li>
          </ol>
          <p className="prov-src">
            Source: <code>modal_app/census_pull.py::codetect_h5ad</code> (per-cell extraction) ·{' '}
            <code>scripts/and_gate.py</code> (combinatorics). Coverage floor{' '}
            {pct(data.min_coverage)} — a gate firing in fewer target cells than that is not a usable
            sensor regardless of its selectivity.
          </p>
        </Disclosure>
      </div>
    </div>
  )
}
