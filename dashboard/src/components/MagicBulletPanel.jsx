import { useMemo, useState } from 'react'
import { BarChart, Bar, XAxis, YAxis, CartesianGrid, ResponsiveContainer, Tooltip, Cell } from 'recharts'
import ChartCard from './ChartCard'
import Disclosure from './Disclosure'
import { COLORS, fmt } from '../lib/utils'

const short = (o) => o.replace(' fibrosis', '').replace('keloid', 'Keloid')

// Rank -> cell shading. Inside the shortlist reads crimson, a near miss reads
// pale, and a genuine absence reads empty. The point of the matrix is that these
// three states are visually distinct — a Venn collapses the last two into one.
function rankFill(rank, inside) {
  if (rank == null) return '#ffffff'
  if (inside) {
    const t = Math.max(0, Math.min(1, 1 - Math.log10(rank) / Math.log10(300)))
    const g = Math.pow(t, 0.7)
    return `rgb(${Math.round(255 + (142 - 255) * g)},${Math.round(245 + (25 - 245) * g)},${Math.round(240 + (24 - 240) * g)})`
  }
  return rank <= 1000 ? '#eef2f4' : '#ffffff'
}

export default function MagicBulletPanel({ data, onSelectGene }) {
  const [minOrgans, setMinOrgans] = useState(3)
  const [sortBy, setSortBy] = useState('universality')

  const organs = data?.organs || []
  const rows = useMemo(() => {
    const g = (data?.genes || []).filter((x) => x.n_organs >= minOrgans)
    const key = sortBy === 'universality' ? 'universality' : 'min_log2FC'
    return [...g].sort((a, b) => (b.n_organs - a.n_organs) || ((b[key] ?? 0) - (a[key] ?? 0))).slice(0, 40)
  }, [data, minOrgans, sortBy])

  if (!data) return null

  const kBars = (data.by_k || []).map((d) => ({ ...d, name: `${d.k} organ${d.k > 1 ? 's' : ''}` }))
  const core = (data.genes || []).filter((g) => g.n_organs === data.n_organs)
  const combos = (data.combos || []).filter((c) => c.k >= 3).slice(0, 14)
  const maxCombo = Math.max(1, ...combos.map((c) => c.n_genes))

  return (
    <div className="panels-stack">
      {/* ---- the headline finding, stated plainly ---- */}
      <div className="panel">
        <div className="panel-head">
          <h2>Magic Bullet · Cross-organ convergence</h2>
          <span className="hint">
            {data.n_organs} organ fibroses · top {data.top_n} up-regulated targets each
          </span>
        </div>
        <div className="panel-body">
          <div className="mb-verdict">
            <div className="mb-verdict-n">{core.length}</div>
            <div>
              <h3>
                {core.length === 0
                  ? 'No single target is shared by every organ'
                  : `${core.length} target${core.length > 1 ? 's are' : ' is'} shared by all ${data.n_organs} organs`}
              </h3>
              <p>
                {core.length ? (
                  <>
                    <strong>{core.map((g) => g.gene).join(' and ')}</strong> appear in the top{' '}
                    {data.top_n} of every organ — but read their fold-changes before calling either a
                    magic bullet. The weakest organ gives {core.map((g) => `${g.gene} ${fmt(g.min_log2FC, 2)}`).join(' and ')}{' '}
                    log2FC, i.e. roughly {core.map((g) => `${(2 ** (g.min_log2FC ?? 0)).toFixed(1)}×`).join(' and ')} over
                    its healthy counterpart. Convergence is real; the specificity margin is thin.
                  </>
                ) : (
                  'The candidate pools intersect only partially.'
                )}
              </p>
            </div>
          </div>
          <p className="mb-note">
            Each organ was scored independently — its own cohorts, its own healthy and bystander
            populations, no shared normalisation. That is what makes the overlap meaningful: a gene
            in several lists was put there by five separate analyses, not by one pipeline artefact.
            The corollary is that the intersection is small, and honestly so.
          </p>
        </div>
      </div>

      <div className="charts-grid">
        {/* ---- set-size structure (the readable stand-in for a 5-way Venn) ---- */}
        <ChartCard
          title="Convergence spectrum"
          sub="How many organs share each candidate"
          filename="magic_bullet_set_sizes"
          note={`A 5-set Venn has 31 regions and cannot be read; this is the same information as a distribution. The tall left bar is the honest result — most candidates are organ-specific.`}
        >
          <ResponsiveContainer width="100%" height={230}>
            <BarChart data={kBars} margin={{ top: 8, right: 12, bottom: 4, left: -8 }}>
              <CartesianGrid vertical={false} stroke={COLORS.border} />
              <XAxis dataKey="name" tick={{ fontSize: 11 }} stroke={COLORS.border} />
              <YAxis tick={{ fontSize: 11 }} stroke={COLORS.border} />
              <Tooltip
                cursor={{ fill: 'rgba(0,0,0,0.03)' }}
                formatter={(v) => [`${v} genes`, 'Candidates']}
              />
              <Bar dataKey="n_genes" isAnimationActive={false} radius={[0, 0, 0, 0]} maxBarSize={54}>
                {kBars.map((d) => (
                  <Cell key={d.k} fill={d.k >= 4 ? COLORS.crimson : d.k === 3 ? COLORS.crimsonSoft : COLORS.tealSoft} />
                ))}
              </Bar>
            </BarChart>
          </ResponsiveContainer>
        </ChartCard>

        {/* ---- pairwise organ similarity ---- */}
        <ChartCard
          title="Which organs resemble each other"
          sub="Jaccard overlap of the two candidate lists"
          filename="magic_bullet_pairwise"
          note="Overlap is low across the board (peak ~0.15). Fibrosis converges on a shared programme, but each organ's most sensor-suitable targets are largely its own."
        >
          <div className="mb-pairs">
            {(data.pairwise || []).map((p) => (
              <div className="mb-pair" key={`${p.a}|${p.b}`}>
                <span className="mb-pair-l">
                  {short(p.a)} <span className="mb-x">×</span> {short(p.b)}
                </span>
                <span className="mb-pair-track">
                  <span
                    className="mb-pair-fill"
                    style={{ width: `${Math.max(2, (p.jaccard / 0.16) * 100)}%` }}
                  />
                </span>
                <span className="mb-pair-v">{p.shared}</span>
              </div>
            ))}
          </div>
        </ChartCard>
      </div>

      {/* ---- UpSet: exact intersections ---- */}
      <div className="panel viz-panel">
        <div className="panel-head">
          <h2>Exact intersections</h2>
          <span className="hint">UpSet · combinations of 3 or more organs</span>
        </div>
        <div className="panel-body">
          <div className="upset">
            {combos.map((c, i) => (
              <div className="upset-row" key={i}>
                <span className="upset-bar-wrap">
                  <span className="upset-bar" style={{ width: `${(c.n_genes / maxCombo) * 100}%` }} />
                  <span className="upset-n">{c.n_genes}</span>
                </span>
                <span className="upset-dots">
                  {organs.map((o) => (
                    <span
                      key={o}
                      className={`upset-dot${c.organs.includes(o) ? ' on' : ''}`}
                      title={o}
                    />
                  ))}
                </span>
                <span className="upset-genes">
                  {c.genes.slice(0, 6).map((g) => (
                    <button key={g} className="gene-link" onClick={() => onSelectGene?.(g)}>
                      {g}
                    </button>
                  ))}
                  {c.n_genes > 6 ? <span className="muted"> +{c.n_genes - 6}</span> : null}
                </span>
              </div>
            ))}
          </div>
          <div className="upset-legend">
            {organs.map((o, i) => (
              <span key={o} className="lk">
                <span className="upset-dot on" /> {i + 1} · {short(o)}
              </span>
            ))}
          </div>
        </div>
      </div>

      {/* ---- the matrix: rank in EVERY organ ---- */}
      <div className="panel viz-panel">
        <div className="panel-head">
          <h2>Rank in every organ</h2>
          <span className="hint">Filled = inside the shortlist · pale = near miss · empty = absent</span>
        </div>
        <div className="panel-body">
          <div className="mb-controls">
            <div className="seg">
              {[5, 4, 3, 2].map((k) => (
                <button
                  key={k}
                  className={`seg-btn${minOrgans === k ? ' active' : ''}`}
                  onClick={() => setMinOrgans(k)}
                >
                  ≥ {k} organs
                </button>
              ))}
            </div>
            <div className="seg">
              {[
                ['universality', 'Universality'],
                ['min_log2FC', 'Weakest fold-change'],
              ].map(([k, l]) => (
                <button
                  key={k}
                  className={`seg-btn${sortBy === k ? ' active' : ''}`}
                  onClick={() => setSortBy(k)}
                >
                  {l}
                </button>
              ))}
            </div>
          </div>

          <div className="mb-matrix-wrap">
            <table className="mb-matrix">
              <thead>
                <tr>
                  <th className="mb-g">Gene</th>
                  {organs.map((o) => (
                    <th key={o} className="mb-o">{short(o)}</th>
                  ))}
                  <th className="mb-num">Organs</th>
                  <th className="mb-num">Weakest FC</th>
                  <th className="mb-num">Weakest TPM</th>
                  <th className="mb-th">Mechanism</th>
                </tr>
              </thead>
              <tbody>
                {rows.map((g) => (
                  <tr key={g.gene}>
                    <td className="mb-g">
                      <button className="gene-link strong" onClick={() => onSelectGene?.(g.gene)}>
                        {g.gene}
                      </button>
                    </td>
                    {organs.map((o) => {
                      const p = g.per_organ?.[o] || {}
                      return (
                        <td
                          key={o}
                          className="mb-cell"
                          style={{ background: rankFill(p.rank, p.inside) }}
                          title={
                            p.rank == null
                              ? `${g.gene} is not up-regulated in ${o}`
                              : `${o} — rank ${p.rank}${p.inside ? '' : ' (outside shortlist)'} · log2FC ${p.log2FC ?? '—'} · ${p.tpm_P ?? '—'} TPM`
                          }
                        >
                          {p.rank == null ? '·' : p.rank}
                        </td>
                      )
                    })}
                    <td className="mb-num strong">{g.n_organs}</td>
                    <td className="mb-num">{fmt(g.min_log2FC, 2)}</td>
                    <td className="mb-num">{g.min_tpm == null ? '—' : Math.round(g.min_tpm).toLocaleString()}</td>
                    <td className="mb-th">{g.theme || '—'}</td>
                  </tr>
                ))}
              </tbody>
            </table>
          </div>

          <p className="mb-note" style={{ marginTop: 14 }}>
            Numbers are the gene's rank within that organ's own up-regulated ranking. Reading the
            near misses is the point: <em>POSTN</em> is rank 1, 2, 18 and 7 in four organs and 753 in
            liver — a near-universal target with one specific gap, which a Venn diagram would have
            recorded as a flat absence. A gene sitting in the thousands in one organ is genuinely
            not a target there.
          </p>

          <Disclosure
            title="How this view is built"
            sub="Independent per-organ scoring → top 300 up-regulated → intersection"
          >
            <ol className="prov-steps">
              <li>
                <span className="prov-n">01</span>
                <div>
                  <h4>Each organ is scored on its own</h4>
                  <p>
                    Every organ's cohorts are pooled into one ranking by the same consensus
                    procedure used elsewhere in the portal, against that organ's own healthy and
                    bystander populations. No cross-organ normalisation is applied at any point.
                  </p>
                </div>
              </li>
              <li>
                <span className="prov-n">02</span>
                <div>
                  <h4>Only up-regulated genes are eligible</h4>
                  <p>
                    Candidates are filtered to log2FC &gt; 0 before the cut. Without this, a gene
                    strongly <em>down</em> in every organ would look exactly as convergent as one
                    that is up — identical consistency, inverted biology, and useless as a sensor
                    target.
                  </p>
                </div>
              </li>
              <li>
                <span className="prov-n">03</span>
                <div>
                  <h4>Top {data.top_n} per organ defines membership</h4>
                  <p>
                    Roughly the top 4% of each organ's ~7,000 up-regulated genes. The full ranking is
                    retained so that a gene outside the cut still reports its true position — the
                    difference between rank 312 and rank 9,400 is the difference between a near miss
                    and an absence.
                  </p>
                </div>
              </li>
              <li>
                <span className="prov-n">04</span>
                <div>
                  <h4>Universality = breadth × weakest link</h4>
                  <p>
                    Breadth is the share of organs a gene appears in; strength is the{' '}
                    <em>minimum</em> fold-change and detection difference across those organs, not
                    the mean. A universal sensor is limited by its worst organ, so averaging would
                    reward a gene that is spectacular in one tissue and absent in another — the
                    opposite of universal.
                  </p>
                </div>
              </li>
            </ol>
            <p className="prov-src">
              Source: <code>scripts/magic_bullet.py</code> · mechanism labels are literature
              assignments for display only and enter no calculation.
            </p>
          </Disclosure>
        </div>
      </div>
    </div>
  )
}
