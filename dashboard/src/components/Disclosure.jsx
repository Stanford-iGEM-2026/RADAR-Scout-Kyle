import { useState } from 'react'

// Collapsible technical note. Used for provenance / method detail that must be
// available and exact, but shouldn't crowd the panel by default.
export default function Disclosure({ title, sub, children, defaultOpen = false }) {
  const [open, setOpen] = useState(defaultOpen)
  return (
    <div className={`disclosure${open ? ' open' : ''}`}>
      <button className="disclosure-toggle" onClick={() => setOpen((o) => !o)} aria-expanded={open}>
        <span className="caret">▶</span>
        <span className="disclosure-title">{title}</span>
        {sub ? <span className="disclosure-sub">{sub}</span> : null}
      </button>
      {open ? <div className="disclosure-body">{children}</div> : null}
    </div>
  )
}
