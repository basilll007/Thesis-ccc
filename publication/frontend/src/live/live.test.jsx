// @vitest-environment jsdom
import { act } from 'react'
import { createRoot } from 'react-dom/client'
import { afterEach, beforeEach, expect, test, vi } from 'vitest'
import LivePanel from './index'
import { formatElapsed, reduceEvents } from './model'

const T0 = Date.parse('2026-01-01T12:00:00Z')
let seq = 0
/** Test event at T0 + s seconds. */
const ev = (s, type, more = {}) => {
  seq += 1
  return { event_id: `r1:${seq}`, seq, run_id: 'r1', ts: new Date(T0 + s * 1000).toISOString(), type, ...more }
}
const intro = { agent: { id: 'intro', name: 'Introduction writer' }, section: 'Introduction', stage: 'draft' }
const results = { agent: { id: 'results', name: 'Results writer' }, section: 'Results', stage: 'draft' }

let root, host
const onArtifact = vi.fn(), onSection = vi.fn()
const show = (events, props = {}) =>
  act(() => root.render(<LivePanel events={events} connected onArtifact={onArtifact} onSection={onSection} {...props} />))
const text = () => host.textContent ?? ''
const row = (name) => [...host.querySelectorAll('.live-agent')].find((r) => r.textContent.includes(name))
const button = (name) => [...host.querySelectorAll('button')].find((b) => b.textContent.trim().endsWith(name))

beforeEach(() => {
  globalThis.IS_REACT_ACT_ENVIRONMENT = true
  vi.useFakeTimers({ now: T0 + 60_000 })
  vi.clearAllMocks()
  seq = 0
  host = document.body.appendChild(document.createElement('div'))
  root = createRoot(host)
})
afterEach(() => {
  act(() => root.unmount())
  host.remove()
  vi.useRealTimers()
})

test('concurrent agents each show role, task, section and their own running timer', () => {
  show([ev(0, 'run.started'), ev(10, 'agent.started', { ...intro, summary: 'Drafting from 22 references' }), ev(30, 'agent.started', results)])
  expect(text()).toContain('2 agents working')
  expect(row('Introduction writer').textContent).toContain('Drafting from 22 references')
  expect(row('Introduction writer').textContent).toContain('0:50')
  expect(row('Results writer').textContent).toContain('0:30')
  act(() => vi.advanceTimersByTime(5000))
  expect(row('Results writer').textContent).toContain('0:35')
})

test('a finished agent stops its timer and links its real output', () => {
  show([ev(10, 'agent.started', intro), ev(25, 'agent.finished', { ...intro, artifacts: [{ path: 'literature/a b.tex', label: 'Introduction draft' }] })])
  act(() => vi.advanceTimersByTime(9000))
  const r = row('Introduction writer')
  expect(r.textContent).toContain('Done')
  expect(r.textContent).toContain('0:15')
  act(() => r.querySelector('.live-artifacts button').click())
  expect(onArtifact).toHaveBeenCalledExactlyOnceWith('literature/a b.tex')
  act(() => button('Introduction').click())
  expect(onSection).toHaveBeenCalledExactlyOnceWith('Introduction')
})

test('an artifact without a path is not a link; a plain string path is', () => {
  show([ev(1, 'artifact.ready', { artifacts: [{ label: 'Orphan' }, 'draft.tex'] })])
  expect([...host.querySelectorAll('.live-artifacts button')].map((a) => a.textContent)).toEqual(['draft.tex'])
  expect(text()).toContain('Orphan (no link reported)')
})

test('blocked and failed agents give the reported reason, or say there is none', () => {
  show([
    ev(1, 'agent.started', intro), ev(2, 'blocker.raised', { ...intro, blocker: { message: 'Claims need approval', owner: 'Author' } }),
    ev(3, 'agent.started', results), ev(4, 'agent.failed', results),
  ])
  expect(row('Introduction writer').textContent).toContain('Claims need approval Needs: Author')
  expect(row('Results writer').textContent).toContain('Not reported by the engine.')
  expect(text()).toContain('1 waiting')
})

test('disconnecting freezes timers at the last event and stops claiming work is happening', () => {
  const events = [ev(0, 'run.started'), ev(10, 'agent.started', intro), ev(40, 'artifact.ready', intro)]
  show(events, { connected: false })
  act(() => vi.advanceTimersByTime(20_000))
  expect(text()).toContain('Disconnected.')
  expect(text()).toContain('agent status unknown')
  expect(row('Introduction writer').textContent).toContain('Last known: working')
  expect(row('Introduction writer').textContent).toContain('0:30')
  show(events)
  expect(text()).not.toContain('Disconnected.')
  expect(row('Introduction writer').textContent).toContain('1:10')
})

test('a silent engine is reported lost only if it was sending heartbeats', () => {
  const start = [ev(50, 'run.started'), ev(51, 'agent.started', intro)]
  show(start)
  act(() => vi.advanceTimersByTime(60_000))
  expect(text()).not.toContain('Connection to engine lost')
  show([...start, ev(119, 'heartbeat')])
  expect(text()).not.toContain('Connection to engine lost')
  act(() => vi.advanceTimersByTime(31_000))
  expect(text()).toContain('Connection to engine lost')
})

test('an agent with no finish event is never left working after the run ends', () => {
  show([ev(0, 'run.started'), ev(1, 'agent.started', intro), ev(9, 'run.failed', { summary: 'Spending limit reached' })], { connected: false })
  expect(row('Introduction writer').textContent).toContain('Did not finish')
  expect(text()).toContain('Spending limit reached')
  expect(text()).not.toContain('Disconnected') // the stream closing after the end is expected
})

test('an interrupted agent states its last known reason once', () => {
  show([ev(1, 'agent.retrying', { ...intro, blocker: 'Timed out' }), ev(2, 'run.stopped')])
  expect(row('Introduction writer').querySelectorAll('.live-reason')).toHaveLength(1)
})

test('replayed, duplicated and out-of-order events give the same state', () => {
  const events = [ev(0, 'run.started'), ev(1, 'agent.started', intro), ev(5, 'agent.finished', intro), ev(6, 'run.finished')]
  expect(reduceEvents([events[2], events[0], ...events, events[1]])).toEqual(reduceEvents(events))
})

test('a retry or a resumed run returns the agent to work with a new start', () => {
  const s = reduceEvents([
    ev(0, 'run.started'), ev(1, 'agent.started', intro), ev(5, 'run.stopped'),
    ev(10, 'run.started'), ev(11, 'agent.started', { ...intro, attempt: 2 }),
  ])
  expect(s.run).toBe('running')
  expect(s.agents[0]).toMatchObject({ status: 'working', attempt: 2, startedAt: T0 + 11_000, endedAt: null })
})

test('run.waiting asks for an author decision, stops timers, and resumes', () => {
  const editor = { agent: { id: 'framing', name: 'Framing editor' }, stage: 'framing' }
  const events = [
    ev(0, 'run.started'), ev(1, 'agent.started', intro), ev(2, 'agent.started', editor),
    ev(8, 'blocker.raised', { ...editor, status: 'waiting', blocker: 'Choose a framing' }),
    ev(9, 'run.waiting', { status: 'waiting', blocker: 'Choose a framing' }),
  ]
  show(events, { connected: false })
  act(() => vi.advanceTimersByTime(60_000))
  expect(text()).toContain('Waiting for an author decision.')
  expect(row('Framing editor').textContent).toContain('Waiting for author')
  expect(row('Framing editor').textContent).toContain('Reason: Choose a framing')
  expect(row('Introduction writer').textContent).toContain('Paused with the run')
  expect(row('Introduction writer').textContent).toContain('0:08')
  expect(text()).toContain('Live updates are off')
  const s = reduceEvents([...events, ev(90, 'agent.started', editor)])
  expect([s.run, s.runReason, s.agents.find((a) => a.id === 'framing').status]).toEqual(['running', null, 'working'])
})

test('engine defaults (status "working", empty strings) do not hide what the event type says', () => {
  const defaults = { status: 'working', section: '', stage: '', summary: '', attempt: 1, blocker: null, artifacts: [] }
  const s = reduceEvents([
    ev(1, 'agent.started', { ...defaults, ...intro }), ev(2, 'agent.finished', { ...defaults, agent: intro.agent }),
    ev(3, 'agent.started', { ...defaults, ...results }), ev(4, 'agent.failed', { ...defaults, agent: results.agent }),
  ])
  expect(s.agents.map((a) => [a.status, a.section])).toEqual([['failed', 'Results'], ['done', 'Introduction']])
})

test('clearing a run blocker removes it', () => {
  const raised = ev(1, 'blocker.raised', { blocker: { code: 'approval', message: 'Approve claims' } })
  expect(reduceEvents([raised]).blockers).toHaveLength(1)
  expect(reduceEvents([raised, ev(2, 'blocker.cleared', { blocker: { code: 'approval' } })]).blockers).toEqual([])
})

test('timeline filters issues, hides heartbeats and collapses', () => {
  show([ev(0, 'run.started'), ev(1, 'heartbeat'), ev(2, 'agent.started', intro), ev(3, 'gate.rejected', { summary: 'Added a number not in the evidence' })])
  const items = () => host.querySelectorAll('.live-scroll ol > li').length
  expect(items()).toBe(3)
  act(() => button('Issues').click())
  expect(items()).toBe(1)
  expect(button('Issues').getAttribute('aria-pressed')).toBe('true')
  act(() => button('Timeline').click())
  expect(button('Timeline').getAttribute('aria-expanded')).toBe('false')
})

test('screen readers hear new major events, not replayed history', () => {
  const old = [ev(0, 'run.started'), ev(1, 'agent.started', intro)]
  show(old)
  const live = () => host.querySelector('[role=status]').textContent
  expect(live()).toBe('')
  show([...old, ev(61, 'agent.finished', intro)])
  expect(live()).toBe('Introduction writer: Finished, Introduction')
})

test('empty and incomplete data say so instead of guessing', () => {
  show([], { connected: false })
  expect(text()).toContain('Not connected.')
  expect(text()).toContain('No agent has reported activity.')
  show([ev(0, 'agent.finished', { agent: { id: 'x' }, ts: 'garbage' })])
  expect(text()).toContain('time not reported')
  expect(text()).toContain('Task not reported')
})

test('elapsed time format', () => {
  expect([-5, 65_000, 3_725_000].map(formatElapsed)).toEqual(['0:00', '1:05', '1:02:05'])
})
