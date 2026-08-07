import Disclosure from './Disclosure'

// Exactly where the TPM numbers in this portal come from.
// Every step below is a real line in the pipeline, not a description of intent:
//   modal_app/census_pull.py   normalize_total(target_sum=1e4)  <- before gene filtering
//   radar_scout/scoring.py     _group_stats -> per-donor mean -> mean over donors
//   scripts/build_dashboard_data.py  add_tpm(): TPM = CP10k x 100
const STEPS = [
  {
    n: '01',
    h: 'Raw UMI counts',
    b: `Each cohort is loaded as an integer count matrix — one row per cell, one column per
        gene, each entry the number of unique mRNA molecules captured. The loader refuses
        anything that is not raw counts: it prefers layers['counts'], falls back to .raw,
        and hard-fails if the matrix contains negatives (already scaled) or non-integers
        (already log- or CP10k-normalised). Molecule counts cannot be recovered from a
        normalised matrix, so this guard is the difference between a real number and a
        plausible-looking wrong one.`,
  },
  {
    n: '02',
    h: 'Normalise each cell to 10,000 transcripts',
    b: `scanpy normalize_total(target_sum=1e4) rescales every cell so its counts sum to
        10,000. This divides out sequencing depth: a deeply-sequenced cell and a shallow
        one become comparable. The output unit is CP10k — counts per 10,000 transcripts,
        i.e. each gene's share of that cell's transcriptome.`,
  },
  {
    n: '03',
    h: 'Normalise before filtering, not after',
    b: `The rescaling runs on the complete gene space, and only afterwards are low-detection
        and technical genes dropped. That ordering matters: the denominator is the whole
        transcriptome, so a retained gene's value is unchanged by what was removed. It is
        why the tables here sum to roughly 53–84% of a million rather than exactly a
        million — the missing share sits in the filtered-out genes, and none of it was
        redistributed onto the survivors to inflate them.`,
  },
  {
    n: '04',
    h: 'Average within each donor, then across donors',
    b: `For every (population, donor) group the mean CP10k is taken across that donor's
        cells; those per-donor means are then averaged across donors. Averaging over cells
        directly would let one patient who contributed 8,000 cells outvote five who
        contributed 300 each — classic pseudoreplication. This two-stage mean is what
        mean_P / mean_H / mean_B hold.`,
  },
  {
    n: '05',
    h: 'CP10k × 100 = TPM',
    b: `Per 10,000 to per 1,000,000 is a factor of 100. Nothing else is applied — no model,
        no fitting, no calibration constant. For a pooled disease view the per-cohort values
        are averaged (unweighted) across the cohorts in which the gene was measured.`,
  },
]

const CAVEATS = [
  [
    'No gene-length correction is needed, and none is applied',
    `Bulk RNA-seq TPM must divide by transcript length because longer transcripts generate
     proportionally more reads. 10x-style UMI counting tags each captured molecule once
     regardless of its length, so counts are already transcript counts. CP10k×100 is
     therefore a legitimate transcripts-per-million, not an approximation of one.`,
  ],
  [
    'These are single-cell-derived, not bulk values',
    `A bulk TPM for the same tissue averages over every cell type present. Ours is
     restricted to the labelled population, which is the entire point — but it means the
     numbers will not match a bulk reference such as GTEx, and should not be expected to.`,
  ],
  [
    'Dropout makes these conservative, not inflated',
    `Droplet capture misses a substantial fraction of the mRNA in each cell. That loss is
     roughly multiplicative across genes, so it largely cancels in the fraction — but the
     residual effect pushes low-expressed genes down, never up. A gene reading 400 TPM here
     is not reading high because of dropout.`,
  ],
  [
    'Two cohorts are single-nucleus',
    `kidney_kpmp_sn and lung_wt1_snrna measure nuclear RNA. Nuclei are depleted of mature
     cytoplasmic message and enriched for unspliced transcript, so the same gene can read
     differently there than in a whole-cell cohort. Pooled values that mix the two carry
     that mixture.`,
  ],
  [
    'Cell-type labels are inherited, not re-derived',
    `The pathogenic / healthy / bystander assignment uses each dataset’s own annotation.
     A TPM value is only as trustworthy as the label on the cells it was averaged over.`,
  ],
]

export default function TpmProvenance({ compact = false }) {
  return (
    <Disclosure
      title="Where these TPM values come from"
      sub="Raw UMI counts → CP10k → donor-aware mean → ×100. No model, no calibration."
    >
      <p className="prov-lead">
        Every TPM in this portal is computed from the count matrices of our own cohorts by
        the chain below. It passes through no activation model and no fitted parameter, so
        unlike the removed RACS family these numbers do not depend on anything we guessed.
      </p>

      <ol className="prov-steps">
        {STEPS.map((s) => (
          <li key={s.n}>
            <span className="prov-n">{s.n}</span>
            <div>
              <h4>{s.h}</h4>
              <p>{s.b}</p>
            </div>
          </li>
        ))}
      </ol>

      <div className="prov-eq">
        <code>
          TPM(gene, population) = 100 × mean<sub>donors</sub>( mean<sub>cells in donor</sub>(
          counts<sub>gene</sub> ⁄ counts<sub>all genes in cell</sub> × 10<sup>4</sup> ) )
        </code>
      </div>

      {compact ? null : (
        <>
          <h4 className="prov-sec">What these numbers are not</h4>
          <dl className="prov-caveats">
            {CAVEATS.map(([h, b]) => (
              <div key={h}>
                <dt>{h}</dt>
                <dd>{b}</dd>
              </div>
            ))}
          </dl>
        </>
      )}

      <p className="prov-src">
        Source:{' '}
        <code>modal_app/census_pull.py</code> (normalisation) ·{' '}
        <code>radar_scout/scoring.py</code> (donor-aware means) ·{' '}
        <code>scripts/build_dashboard_data.py</code> (<code>add_tpm</code>)
      </p>
    </Disclosure>
  )
}
