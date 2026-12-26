import { useEffect, useId, useMemo, useRef, useState } from 'react'
import {
  HEARTBEAT_LIMIT_MS, artifactsOf, blockerOf, formatElapsed, isActive, isIssue, reduceEvents, time,
  type Agent, type StudioArtifact, type StudioBlocker, type StudioEvent,
} from './model'
import './live.css'

export type { StudioArtifact, StudioBlocker, StudioEvent } from './model'

export interface LivePanelProps {
  events: StudioEvent[]
  connected: boolean
  onArtifact: (path: string) => void
  onSection: (section: string) => void
}

const STATUS: Record<string, { icon: string; label: string; tone: string }> = {
  working: { icon: '●', label: 'Working', tone: 'work' },
  retrying: { icon: '↻', label: 'Retrying', tone: 'wait' },
  queued: { icon: '○', label: 'Waiting to start', tone: 'idle' },
  waiting: { icon: '‖', label: 'Waiting for author', tone: 'wait' },
  blocked: { icon: '‖', label: 'Blocked', tone: 'wait' },
  paused: { icon: '‖', label: 'Paused with the run', tone: 'idle' },
  done: { icon: '✓', label: 'Done', tone: 'done' },
  failed: { icon: '✕', label: 'Failed', tone: 'fail' },
  skipped: { icon: '–', label: 'Skipped', tone: 'idle' },
  interrupted: { icon: '✕', label: 'Did not finish', tone: 'fail' },
  unknown: { icon: '?', label: 'Status not reported', tone: 'idle' },
}
const STAGE: Record<string, string> = {
  preflight: 'Checking prerequisites', outline: 'Planning the outline', draft: 'Drafting',
  assemble: 'Assembling the manuscript', review: 'Reviewing', revise: 'Revising', build: 'Building the PDF',
}
const TYPE: Record<string, string> = {
  'run.started': 'Run started', 'run.finished': 'Run finished', 'run.failed': 'Run failed', 'run.stopped': 'Run stopped',
  'run.waiting': 'Waiting for an author decision',
  'stage.started': 'Stage started', 'stage.finished': 'Stage finished',
  'agent.started': 'Started', 'agent.retrying': 'Retrying', 'agent.finished': 'Finished', 'agent.failed': 'Failed',
  'gate.accepted': 'Check passed', 'gate.rejected': 'Check rejected the change',
  'artifact.ready': 'Output ready', 'blocker.raised': 'Blocked', 'blocker.cleared': 'Blocker cleared',
}
const RUN = {
  none: 'No run', running: 'Run in progress', waiting: 'Waiting for an author decision',
  finished: 'Run finished', failed: 'Run failed', stopped: 'Run stopped',
}
const ANNOUNCED = new Set([
  'run.finished', 'run.failed', 'run.stopped', 'run.waiting', 'agent.started', 'agent.finished', 'agent.failed',
  'agent.retrying', 'gate.rejected', 'blocker.raised',
])
const FILTERS = [
  { id: 'all', label: 'All', test: () => true },
  { id: 'agents', label: 'Agents', test: (e: StudioEvent) => !!e.agent },
  { id: 'issues', label: 'Issues', test: isIssue },
]

const stageLabel = (s: string | null | undefined) => (s ? STAGE[s] ?? s : null)
const clock = (t: number) => new Date(t).toLocaleTimeString([], { hour: '2-digit', minute: '2-digit', second: '2-digit' })

function describe(e: StudioEvent): string {
  const what = TYPE[e.type] ?? e.type
  return [e.agent && (e.agent.name || e.agent.id), e.type.startsWith('stage.') && stageLabel(e.stage), what]
    .filter(Boolean).join(': ')
}

/** Ticks once a second, and only while something is being timed. */
function useNow(on: boolean): number {
  const [now, setNow] = useState(() => Date.now())
  useEffect(() => {
    if (!on) return
    const tick = () => setNow(Date.now())
    tick()
    const id = setInterval(tick, 1000)
    return () => clearInterval(id)
  }, [on])
  return now
}

function Time({ at }: { at: number | null }) {
  if (at === null) return <span className="live-muted">time not reported</span>
  const iso = new Date(at).toISOString()
  return <time dateTime={iso} title={iso.replace('T', ' ').replace(/\.\d+Z$/, ' UTC')}>{clock(at)}</time>
}

function Reason({ blocker, fallback }: { blocker: StudioBlocker | null; fallback?: string | null }) {
  return (
    <p className="live-reason">
      <strong>Reason: </strong>
      {blocker?.message || blocker?.code || fallback || 'Not reported by the engine.'}
      {blocker?.owner && <> <span className="live-owner">Needs: {blocker.owner}</span></>}
    </p>
  )
}

function Artifacts({ items, onArtifact }: {
  items: StudioArtifact[]; onArtifact: (path: string) => void
}) {
  if (!items.length) return null
  return (
    <ul className="live-artifacts" aria-label="Outputs">
      {items.map((a, i) => {
        const path = a.path
        const label = a.label || path?.split('/').pop() || 'Unnamed output'
        if (!path) return <li key={i} className="live-muted">{label} (no link reported)</li>
        return (
          <li key={path}>
            <button type="button" className="live-link" title={path} onClick={() => onArtifact(path)}>
              {label}{a.kind && <span className="live-kind"> {a.kind}</span>}
            </button>
          </li>
        )
      })}
    </ul>
  )
}

function AgentRow({ agent, now, stale, onArtifact, onSection }: {
  agent: Agent; now: number; stale: boolean
  onArtifact: (path: string) => void; onSection: (section: string) => void
}) {
  const s = STATUS[agent.status] ?? { ...STATUS.unknown, label: agent.status }
  const active = isActive(agent.status)
  const end = agent.endedAt ?? (active ? now : agent.updatedAt)
  const { section } = agent
  const wholePaper = section?.toLowerCase() === 'whole paper'
  return (
    <li className="live-agent" data-tone={stale && active ? 'idle' : s.tone}>
      <div className="live-agent-head">
        <h4>{agent.name}</h4>
        <span className="live-status">
          <span aria-hidden="true" className={active && !stale ? 'live-pulse' : undefined}>{s.icon}</span>{' '}
          {stale && active ? `Last known: ${s.label.toLowerCase()}` : s.label}
        </span>
      </div>
      <p className="live-task">
        {agent.task || stageLabel(agent.stage) || <span className="live-muted">Task not reported</span>}
      </p>
      {(['blocked', 'waiting', 'failed', 'interrupted'].includes(agent.status) || agent.reason) && (
        <Reason blocker={agent.reason}
          fallback={agent.status === 'interrupted' ? 'The run ended before this agent reported a result.' : null} />
      )}
      <dl className="live-facts">
        <div>
          <dt>Section</dt>
          <dd>
            {section && !wholePaper
              ? <button type="button" className="live-link" onClick={() => onSection(section)}>{section}</button>
              : section || <span className="live-muted">Not reported</span>}
          </dd>
        </div>
        <div>
          <dt>Elapsed</dt>
          <dd className="live-num">
            {agent.startedAt !== null && end !== null
              ? formatElapsed(end - agent.startedAt)
              : <span className="live-muted">{agent.status === 'queued' ? 'Not started' : 'Not reported'}</span>}
          </dd>
        </div>
        <div><dt>Updated</dt><dd className="live-num"><Time at={agent.updatedAt} /></dd></div>
        {(agent.attempt ?? 1) > 1 && <div><dt>Attempt</dt><dd className="live-num">{agent.attempt}</dd></div>}
        {agent.round !== null && <div><dt>Round</dt><dd className="live-num">{agent.round}</dd></div>}
      </dl>
      <Artifacts items={agent.artifacts} onArtifact={onArtifact} />
    </li>
  )
}

function Timeline({ events, onArtifact, onSection }: {
  events: StudioEvent[]
  onArtifact: (path: string) => void; onSection: (section: string) => void
}) {
  const [filter, setFilter] = useState('all')
  const [open, setOpen] = useState(true)
  const [following, setFollowing] = useState(true)
  const box = useRef<HTMLDivElement>(null)
  const id = useId()
  const shown = useMemo(() => events.filter(FILTERS.find((f) => f.id === filter)!.test), [events, filter])

  // Follow new events only if the reader is already at the end.
  useEffect(() => {
    if (following && open && box.current) box.current.scrollTop = box.current.scrollHeight
  }, [shown, following, open])

  return (
    <section className="live-timeline" aria-labelledby={`${id}h`}>
      <div className="live-bar">
        <h3 id={`${id}h`}>
          <button type="button" aria-expanded={open} aria-controls={`${id}b`} onClick={() => setOpen(!open)}>
            <span aria-hidden="true">{open ? '▾' : '▸'}</span> Timeline
          </button>
        </h3>
        {open && (
          <div role="group" aria-label="Filter timeline" className="live-filters">
            {FILTERS.map((f) => (
              <button key={f.id} type="button" aria-pressed={filter === f.id} onClick={() => setFilter(f.id)}>{f.label}</button>
            ))}
          </div>
        )}
      </div>
      <div id={`${id}b`} hidden={!open} className="live-timeline-body">
        <div ref={box} className="live-scroll" tabIndex={0} role="region" aria-label="Timeline events, oldest first"
          onScroll={(ev) => {
            const el = ev.currentTarget
            setFollowing(el.scrollHeight - el.scrollTop - el.clientHeight < 24)
          }}>
          {!shown.length && <p className="live-muted live-pad">{filter === 'issues' ? 'No issues reported.' : 'No events to show.'}</p>}
          <ol>
            {shown.map((e) => {
              const reason = blockerOf(e)
              return (
                <li key={e.event_id} data-issue={isIssue(e) || undefined}>
                  <Time at={time(e.ts)} />
                  <div>
                    <p>
                      {isIssue(e) && <span className="live-flag">Issue</span>}
                      <strong>{describe(e)}</strong>
                      {e.section && e.section.toLowerCase() !== 'whole paper' && (
                        <> · <button type="button" className="live-link" onClick={() => onSection(e.section!)}>{e.section}</button></>
                      )}
                    </p>
                    {e.summary && <p>{e.summary}</p>}
                    {reason && (reason.message || reason.code) !== e.summary && <Reason blocker={reason} />}
                    <Artifacts items={artifactsOf(e)} onArtifact={onArtifact} />
                  </div>
                </li>
              )
            })}
          </ol>
        </div>
        {!following && (
          <button type="button" className="live-jump" onClick={() => {
            setFollowing(true)
            box.current?.focus()
          }}>Jump to latest</button>
        )}
      </div>
    </section>
  )
}

/** Screen-reader text for major events that happen while the panel is open; replayed history stays silent. */
function useAnnouncement(timeline: StudioEvent[], notice: string): string {
  const [text, setText] = useState('')
  const since = useRef(Date.now())
  const said = useRef(new Set<string>())
  useEffect(() => {
    const fresh = timeline.filter((e) =>
      ANNOUNCED.has(e.type) && !said.current.has(e.event_id) && (time(e.ts) ?? 0) >= since.current)
    if (!fresh.length) return
    fresh.forEach((e) => said.current.add(e.event_id))
    const last = fresh.slice(-3).map((e) => describe(e) + (e.section ? `, ${e.section}` : ''))
    setText((fresh.length > 3 ? `${fresh.length} updates. Latest: ` : '') + last.join('. '))
  }, [timeline])
  useEffect(() => { if (notice) setText(notice) }, [notice])
  return text
}

export default function LivePanel({ events, connected, onArtifact, onSection }: LivePanelProps) {
  const id = useId()
  const state = useMemo(() => reduceEvents(events), [events])
  const running = state.run === 'running'
  const now = useNow(running && connected)
  const silent = running && connected && state.hasHeartbeat && state.lastEventAt !== null &&
    now - state.lastEventAt > HEARTBEAT_LIMIT_MS
  // Once contact is lost, the last event is the latest moment we know anything about.
  const stale = running && (!connected || silent)
  const shownNow = stale && state.lastEventAt !== null ? state.lastEventAt : now
  const working = state.agents.filter((a) => isActive(a.status)).length
  const waiting = state.agents.filter((a) => a.status === 'blocked' || a.status === 'waiting').length

  let notice = ''
  if (stale) notice = connected ? 'Connection to engine lost' : 'Disconnected'
  else if (!connected && state.run === 'none') notice = 'Not connected'
  const spoken = useAnnouncement(state.timeline, notice)

  const counts = stale ? 'agent status unknown' : [
    `${working} ${working === 1 ? 'agent' : 'agents'} working`, waiting && `${waiting} waiting`,
  ].filter(Boolean).join(', ')

  return (
    <section className="live-panel" aria-labelledby={`${id}t`}>
      <div className="live-inner">
        <header className="live-bar">
          <h2 id={`${id}t`}>Live activity</h2>
          <p className="live-muted">{RUN[state.run]}{running && ` · ${counts}`}</p>
        </header>
        <p className="live-sr" role="status" aria-live="polite">{spoken}</p>

        {notice && (
          <div className="live-notice" data-tone="wait">
            <strong>{notice}.</strong>{' '}
            {state.lastEventAt !== null
              ? <>Showing what was known at <Time at={state.lastEventAt} />. Timers are paused until updates resume.</>
              : 'No activity has been received.'}
          </div>
        )}
        {(state.run === 'failed' || state.run === 'stopped') && (
          <div className="live-notice" data-tone="fail">
            <strong>{RUN[state.run]}.</strong> <Reason blocker={state.runReason} />
          </div>
        )}
        {state.run === 'waiting' && (
          <div className="live-notice" data-tone="wait">
            <strong>{RUN.waiting}.</strong> The run continues only after an author decides.
            <Reason blocker={state.runReason} />
            {!connected && <p>Live updates are off, so this may have changed since <Time at={state.lastEventAt} />.</p>}
          </div>
        )}
        {state.run !== 'finished' && state.blockers.map((b, i) => (
          <div key={b.code ?? i} className="live-notice" data-tone="wait">
            <strong>{running ? 'Run is waiting.' : 'Unresolved.'}</strong> <Reason blocker={b} />
          </div>
        ))}

        <div className="live-columns">
          <section aria-labelledby={`${id}a`}>
            <div className="live-bar"><h3 id={`${id}a`}>Agents</h3></div>
            {state.agents.length ? (
              <ul className="live-agents">
                {state.agents.map((a) => (
                  <AgentRow key={a.id} agent={a} now={shownNow} stale={stale}
                    onArtifact={onArtifact} onSection={onSection} />
                ))}
              </ul>
            ) : <p className="live-muted live-pad">No agent has reported activity.</p>}
          </section>
          <Timeline key={state.runId} events={state.timeline}
            onArtifact={onArtifact} onSection={onSection} />
        </div>
      </div>
    </section>
  )
}
