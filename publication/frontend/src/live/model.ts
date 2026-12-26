/** Turns the engine's append-only event log into what the panel shows. Pure: nothing here invents progress. */

export interface StudioArtifact {
  /** Run-relative path, passed unchanged to onArtifact. Without it there is no link. */
  path?: string | null
  label?: string | null
  kind?: string | null
  sha256?: string | null
}

export interface StudioBlocker {
  code?: string | null
  message?: string | null
  /** Who must act. */
  owner?: string | null
}

/**
 * One line of events.jsonl ("studio-event/1", intelligence/contracts.py `Event`), unconverted: the frames made by
 * to_frontend_frame() drop `type` and `started_at`, which this panel needs. Unset strings may arrive as "".
 */
export interface StudioEvent {
  event_id: string
  seq: number
  run_id: string
  ts: string
  /** run.*, stage.*, agent.*, gate.*, artifact.ready, blocker.raised|cleared, heartbeat */
  type: string
  schema?: string
  stage?: string | null
  round?: number | null
  agent?: { id: string; name?: string | null } | null
  section?: string | null
  /** queued | working | retrying | waiting | done | failed | blocked | skipped */
  status?: string | null
  attempt?: number | null
  started_at?: string | null
  summary_code?: string | null
  summary?: string | null
  blocker?: StudioBlocker | string | null
  artifacts?: (StudioArtifact | string)[] | null
  usage?: Record<string, unknown> | null
}

export interface Agent {
  id: string
  name: string
  section: string | null
  stage: string | null
  round: number | null
  attempt: number | null
  /** A reported status; or "interrupted" / "paused" when the run ended / began waiting while this agent was working. */
  status: string
  task: string | null
  reason: StudioBlocker | null
  startedAt: number | null
  endedAt: number | null
  updatedAt: number | null
  artifacts: StudioArtifact[]
}

export interface LiveState {
  runId: string | null
  run: 'none' | 'running' | 'waiting' | 'finished' | 'failed' | 'stopped'
  /** Why the run ended or is waiting. */
  runReason: StudioBlocker | null
  agents: Agent[]
  /** Open blockers that belong to the run, not to one agent. */
  blockers: StudioBlocker[]
  /** Everything worth reading, oldest first; heartbeats excluded. */
  timeline: StudioEvent[]
  lastEventAt: number | null
  hasHeartbeat: boolean
}

export const HEARTBEAT_LIMIT_MS = 30_000

const ACTIVE = new Set(['working', 'retrying'])
const OPEN = new Set(['working', 'retrying', 'queued', 'waiting', 'blocked'])
const TYPE_STATUS: Record<string, string> = {
  'agent.started': 'working',
  'agent.retrying': 'retrying',
  'agent.finished': 'done',
  'agent.failed': 'failed',
  'run.waiting': 'waiting',
  'blocker.raised': 'blocked',
}
const RESUMES = new Set(['run.started', 'stage.started', 'agent.started', 'agent.retrying'])
const RUN_END: Record<string, LiveState['run']> = {
  'run.finished': 'finished',
  'run.failed': 'failed',
  'run.stopped': 'stopped',
}

export const isActive = (status: string) => ACTIVE.has(status)

export function time(iso: string | null | undefined): number | null {
  const t = iso ? Date.parse(iso) : NaN
  return Number.isNaN(t) ? null : t
}

export function blockerOf(e: StudioEvent): StudioBlocker | null {
  if (!e.blocker) return null
  return typeof e.blocker === 'string' ? { message: e.blocker } : e.blocker
}

export function artifactsOf(e: StudioEvent): StudioArtifact[] {
  return (e.artifacts ?? []).map((a) => (typeof a === 'string' ? { path: a } : a))
}

export function isIssue(e: StudioEvent): boolean {
  return (
    ['agent.failed', 'agent.retrying', 'run.failed', 'run.stopped', 'run.waiting', 'gate.rejected', 'blocker.raised'].includes(e.type) ||
    e.status === 'failed' ||
    e.status === 'blocked' ||
    e.status === 'waiting'
  )
}

function mergeArtifacts(old: StudioArtifact[], added: StudioArtifact[]): StudioArtifact[] {
  const key = (a: StudioArtifact) => a.path ?? a.label
  // Newest first; a rewritten file replaces its earlier entry.
  return [...added, ...old.filter((o) => !added.some((a) => key(a) === key(o)))]
}

export function reduceEvents(events: StudioEvent[]): LiveState {
  const state: LiveState = {
    runId: null, run: 'none', runReason: null, agents: [], blockers: [],
    timeline: [], lastEventAt: null, hasHeartbeat: false,
  }
  if (!events.length) return state

  // A reconnect replays events, so drop repeats and restore order. Only the newest run is shown.
  state.runId = events[events.length - 1].run_id
  const unique = new Map<string, StudioEvent>()
  for (const e of events) if (e.run_id === state.runId) unique.set(e.event_id, e)
  const ordered = [...unique.values()].sort((a, b) => a.seq - b.seq)

  const agents = new Map<string, Agent>()
  state.run = 'running'

  for (const e of ordered) {
    const at = time(e.ts)
    if (at !== null) state.lastEventAt = Math.max(state.lastEventAt ?? at, at)
    if (e.type === 'heartbeat') {
      state.hasHeartbeat = true
      continue
    }
    state.timeline.push(e)

    if (RESUMES.has(e.type) && state.run !== 'running') {
      // A resumed run appends to the same log.
      state.run = 'running'
      state.runReason = null
      state.blockers = []
    } else if (e.type === 'run.waiting') {
      state.run = 'waiting'
      state.runReason = blockerOf(e) ?? { message: e.summary }
      for (const a of agents.values()) {
        if (ACTIVE.has(a.status)) {
          a.status = 'paused'
          a.endedAt = at
        }
      }
    } else if (RUN_END[e.type]) {
      state.run = RUN_END[e.type]
      state.runReason = blockerOf(e) ?? { message: e.summary }
      for (const a of agents.values()) {
        if (OPEN.has(a.status)) {
          a.status = 'interrupted'
          a.endedAt = at
        }
      }
    }

    if (!e.agent) {
      const b = blockerOf(e)
      if (e.type === 'blocker.raised') {
        const next = b ?? { message: e.summary }
        state.blockers = [...state.blockers.filter((x) => !next.code || x.code !== next.code), next]
      } else if (e.type === 'blocker.cleared') {
        state.blockers = b?.code ? state.blockers.filter((x) => x.code !== b.code) : []
      }
      continue
    }

    const prev = agents.get(e.agent.id)
    const a: Agent = prev ?? {
      id: e.agent.id, name: e.agent.id, section: null, stage: null, round: null, attempt: null,
      status: 'unknown', task: null, reason: null, startedAt: null, endedAt: null, updatedAt: null, artifacts: [],
    }
    agents.set(a.id, a)
    a.name = e.agent.name || a.name
    a.section = e.section || a.section
    a.stage = e.stage || a.stage
    a.round = e.round ?? a.round
    a.updatedAt = at ?? a.updatedAt
    a.artifacts = mergeArtifacts(a.artifacts, artifactsOf(e))

    // Gates and artifacts describe an agent's output; only these types change its state.
    if (!e.type.startsWith('agent.') && !e.type.startsWith('blocker.') && e.type !== 'run.waiting') continue
    const cleared = e.type === 'blocker.cleared'
    // The engine's default status is "working" whatever the type, so a more specific type wins over it.
    const status = e.status && e.status !== 'working' ? e.status : TYPE_STATUS[e.type] ?? e.status
    if (status) a.status = status
    // Cleared without a new status: we know it is no longer blocked, not that it is working.
    else if (cleared && a.status === 'blocked') a.status = 'queued'
    a.attempt = e.attempt ?? a.attempt
    a.task = e.summary || (e.type === 'agent.started' ? null : a.task)
    a.reason = cleared || ['working', 'done'].includes(a.status) ? null : blockerOf(e) ?? (['blocked', 'waiting'].includes(a.status) ? a.reason : null)

    if (e.type === 'agent.started') a.startedAt = time(e.started_at) ?? at
    else a.startedAt = time(e.started_at) ?? a.startedAt
    a.endedAt = OPEN.has(a.status) ? null : at
  }

  const rank = (s: string) => (s === 'blocked' || s === 'waiting' ? 0 : s === 'failed' ? 1 : ACTIVE.has(s) ? 2 : s === 'queued' ? 3 : 4)
  // Map order is first-seen order and sort is stable, so rows move only when their status group changes.
  state.agents = [...agents.values()].sort((x, y) => rank(x.status) - rank(y.status))
  return state
}

export function formatElapsed(ms: number): string {
  const s = Math.max(0, Math.floor(ms / 1000))
  const h = Math.floor(s / 3600)
  const mm = Math.floor((s % 3600) / 60)
  const ss = String(s % 60).padStart(2, '0')
  return h ? `${h}:${String(mm).padStart(2, '0')}:${ss}` : `${mm}:${ss}`
}
