import React, { useCallback, useEffect, useMemo, useRef, useState } from "react";
import {
  AlertTriangle,
  Bot,
  CheckCircle2,
  ExternalLink,
  MessageSquare,
  RotateCcw,
  Send,
  Terminal,
  User,
} from "lucide-react";
import { Badge, Button, StatusDot } from "@/components/ui/primitives";
import { dialogueApi } from "@/lib/dialogueApi";
import { cn } from "@/lib/utils";
import type { StudioEvent } from "@/live";
import type { DialogueAbout, DialogueMessage } from "@/types/research";

const ABOUT_OPTIONS: Array<{ value: DialogueAbout; label: string }> = [
  { value: "", label: "General" },
  { value: "framing", label: "Framing" },
  { value: "experiments", label: "Experiments" },
  { value: "criticisms", label: "Criticisms" },
  { value: "references", label: "References" },
];

const KIND_LABELS: Record<DialogueMessage["kind"], string> = {
  note: "Instruction",
  question: "Question",
  answer: "Answer",
  decision: "Decision",
};

function mergeMessages(prev: DialogueMessage[], incoming: DialogueMessage[]): DialogueMessage[] {
  const bySeq = new Map<number, DialogueMessage>();
  for (const m of prev) bySeq.set(m.seq, m);
  for (const m of incoming) bySeq.set(m.seq, m);
  return [...bySeq.values()].sort((a, b) => a.seq - b.seq);
}

function formatClock(at?: string): string {
  if (!at) return "";
  const d = new Date(at);
  if (Number.isNaN(d.getTime())) return at;
  return d.toLocaleTimeString([], { hour: "2-digit", minute: "2-digit", second: "2-digit" });
}

export interface AuthorDialoguePanelProps {
  runId: string;
  /** Hint from run snapshot / SSE stream; reconciled with GET /api/runs/{id}/dialogue. */
  runWaiting?: boolean;
  /** Live studio-event/1 stream for this run; triggers thread refresh on dialogue/decision events. */
  events?: StudioEvent[];
  dossierUrl?: string | null;
  onDecisionComplete?: () => void;
  className?: string;
}

export function AuthorDialoguePanel({
  runId,
  runWaiting = false,
  events = [],
  dossierUrl,
  onDecisionComplete,
  className,
}: AuthorDialoguePanelProps) {
  const [messages, setMessages] = useState<DialogueMessage[]>([]);
  const [waiting, setWaiting] = useState<boolean>(runWaiting);
  const [ask, setAsk] = useState<string>("");
  const [loading, setLoading] = useState<boolean>(true);
  const [endpointPending, setEndpointPending] = useState<boolean>(false);
  const [error, setError] = useState<string | null>(null);

  // Author inputs — never pre-filled or defaulted
  const [authorName, setAuthorName] = useState<string>("");
  const [about, setAbout] = useState<DialogueAbout>("framing");
  const [draftText, setDraftText] = useState<string>("");
  const [revisionNote, setRevisionNote] = useState<string>("");
  const [sending, setSending] = useState<boolean>(false);
  const [deciding, setDeciding] = useState<"accept" | "revise" | null>(null);
  const [decisionNotice, setDecisionNotice] = useState<string | null>(null);

  const threadEndRef = useRef<HTMLDivElement>(null);
  const lastSeenEventSeq = useRef<number>(0);

  const loadDialogue = useCallback(
    async (signal?: AbortSignal) => {
      if (!runId) return;
      try {
        const res = await dialogueApi.getDialogue(runId, signal);
        setMessages((prev) => mergeMessages([], res.messages));
        setWaiting(res.waiting || (res.messages.length === 0 && runWaiting));
        setAsk(res.ask);
        setEndpointPending(false);
        setError(null);
      } catch (err: any) {
        if (signal?.aborted) return;
        const msg = err?.message ?? "Unable to load author dialogue.";
        if (msg.includes("404") || msg.includes("405")) {
          setEndpointPending(true);
          setWaiting(runWaiting);
        } else {
          setError(msg);
        }
      } finally {
        if (!signal?.aborted) setLoading(false);
      }
    },
    [runId, runWaiting]
  );

  useEffect(() => {
    const ctrl = new AbortController();
    setLoading(true);
    setMessages([]);
    setAsk("");
    setDecisionNotice(null);
    setError(null);
    lastSeenEventSeq.current = 0;
    void loadDialogue(ctrl.signal);
    return () => ctrl.abort();
  }, [runId, loadDialogue]);

  // Re-sync thread whenever a dialogue or run-lifecycle studio event arrives over SSE
  useEffect(() => {
    if (!events.length) return;
    const latest = events[events.length - 1];
    const seq = typeof latest?.seq === "number" ? latest.seq : events.length;
    if (seq <= lastSeenEventSeq.current) return;

    const relevant = events.slice(-6).some((ev) => {
      const t = String(ev?.type ?? "").toLowerCase();
      const s = String(ev?.stage ?? "").toLowerCase();
      return (
        t === "author.message" ||
        t === "author.answered" ||
        t.startsWith("author.") ||
        t.includes("dialogue") ||
        t.includes("decision") ||
        t.includes("waiting") ||
        t.includes("resumed") ||
        t.includes("finished") ||
        t.includes("stopped") ||
        s.includes("author") ||
        s.includes("dialogue")
      );
    });

    lastSeenEventSeq.current = seq;
    if (relevant) {
      void loadDialogue();
    }
  }, [events, loadDialogue]);

  // Keep newest message in view
  useEffect(() => {
    threadEndRef.current?.scrollIntoView({ behavior: "smooth", block: "nearest" });
  }, [messages.length]);

  const sortedMessages = useMemo(
    () => [...messages].sort((a, b) => a.seq - b.seq),
    [messages]
  );

  const canSendMessage =
    !sending && authorName.trim().length > 0 && draftText.trim().length > 0;
  const canAccept = waiting && !deciding && authorName.trim().length > 0;
  const canRevise =
    waiting &&
    !deciding &&
    authorName.trim().length > 0 &&
    revisionNote.trim().length > 0;

  const handleSend = async (e?: React.FormEvent) => {
    e?.preventDefault();
    if (!canSendMessage) return;
    setSending(true);
    setError(null);
    try {
      const added = await dialogueApi.postDialogue(runId, {
        by: authorName.trim(),
        text: draftText.trim(),
        about,
      });
      if (added.length > 0) {
        setMessages((prev) => mergeMessages(prev, added));
      } else {
        await loadDialogue();
      }
      setDraftText("");
    } catch (err: any) {
      setError(err?.message ?? "Failed to post message.");
    } finally {
      setSending(false);
    }
  };

  const handleDecision = async (decision: "accept" | "revise") => {
    if (decision === "accept" && !canAccept) return;
    if (decision === "revise" && !canRevise) return;
    setDeciding(decision);
    setError(null);
    setDecisionNotice(null);
    try {
      await dialogueApi.postDecision(runId, {
        by: authorName.trim(),
        decision,
        note: decision === "revise" ? revisionNote.trim() : revisionNote.trim(),
      });
      setWaiting(false);
      setDecisionNotice(
        decision === "accept"
          ? "Framing accepted and recorded. Refreshing run state…"
          : "Revision request sent to the engine. Resuming run…"
      );
      setRevisionNote("");
      await loadDialogue();
      onDecisionComplete?.();
    } catch (err: any) {
      const msg = err?.message ?? "Unable to submit decision.";
      setError(msg);
      if (msg.toLowerCase().includes("no longer waiting")) {
        setWaiting(false);
        onDecisionComplete?.();
      }
    } finally {
      setDeciding(null);
    }
  };

  return (
    <section
      aria-label="Author conversation and decision"
      className={cn(
        "flex flex-col rounded-xl border border-line bg-surface overflow-hidden",
        waiting && "border-warning/40",
        className
      )}
    >
      {/* Header */}
      <div className="flex flex-wrap items-center justify-between gap-2 border-b border-line bg-panel/50 px-4 py-2.5">
        <div className="flex flex-wrap items-center gap-2 min-w-0">
          <MessageSquare className="h-3.5 w-3.5 text-warning shrink-0" />
          <h3 className="text-xs font-semibold text-ink whitespace-nowrap">
            Author Dialogue &amp; Decision
          </h3>
          <Badge tone={waiting ? "warning" : "neutral"} className="whitespace-nowrap shrink-0">
            <StatusDot tone={waiting ? "warning" : "neutral"} pulse={waiting} />
            {waiting ? "Waiting for author" : "Not waiting"}
          </Badge>
        </div>

        <div className="flex items-center gap-2 shrink-0">
          {dossierUrl && (
            <a
              href={dossierUrl}
              target="_blank"
              rel="noopener noreferrer"
              className="inline-flex items-center gap-1 rounded-md border border-warning/40 bg-surface px-2 py-1 font-mono text-[11px] text-warning hover:bg-warning/10 whitespace-nowrap"
            >
              Read dossier.md <ExternalLink className="h-3 w-3" />
            </a>
          )}
        </div>
      </div>

      {/* Engine's verbatim ask prompt when present */}
      {ask && (
        <div className="border-b border-line bg-warning/8 px-4 py-2 text-xs text-ink">
          <span className="font-semibold text-warning mr-1.5">Engine asks:</span>
          <span className="font-editorial text-[13px]">{ask}</span>
        </div>
      )}

      {endpointPending && (
        <div className="border-b border-line bg-panel/60 px-4 py-2 text-[11px] text-ink-secondary">
          Dialogue endpoint is not active on this server yet; thread will connect automatically once available.
        </div>
      )}

      {error && (
        <div
          role="alert"
          className="flex items-center gap-2 border-b border-danger/30 bg-danger/10 px-4 py-2 text-xs text-danger"
        >
          <AlertTriangle className="h-3.5 w-3.5 shrink-0" />
          <span>{error}</span>
        </div>
      )}

      {decisionNotice && (
        <div
          role="status"
          className="flex items-center gap-2 border-b border-verified/30 bg-verified/10 px-4 py-2 text-xs text-verified"
        >
          <CheckCircle2 className="h-3.5 w-3.5 shrink-0" />
          <span>{decisionNotice}</span>
        </div>
      )}

      {/* Conversation Thread (newest last) */}
      <div
        aria-label="Dialogue messages"
        className="max-h-[300px] min-h-[120px] overflow-y-auto px-4 py-3 space-y-2.5 bg-canvas/60"
      >
        {loading ? (
          <p className="text-xs text-ink-muted py-4 text-center">Loading conversation…</p>
        ) : sortedMessages.length === 0 ? (
          <p className="text-xs text-ink-muted py-4 text-center leading-relaxed max-w-md mx-auto">
            No messages yet. Ask the engine about the proposed framing, experiments, criticisms, or references — or leave instructions before deciding.
          </p>
        ) : (
          sortedMessages.map((msg) => {
            const isAuthor = msg.role === "author";
            return (
              <div
                key={msg.seq}
                className={cn(
                  "flex flex-col gap-1 max-w-[88%]",
                  isAuthor ? "ml-auto items-end" : "mr-auto items-start"
                )}
              >
                <div className="flex items-center gap-1.5 text-[10px] text-ink-muted">
                  {isAuthor ? (
                    <User className="h-3 w-3 text-ink-secondary" />
                  ) : (
                    <Bot className="h-3 w-3 text-accent" />
                  )}
                  <span className="font-medium text-ink-secondary">
                    {isAuthor ? msg.by || "Author" : "Engine"}
                  </span>
                  <Badge
                    tone={
                      msg.kind === "decision"
                        ? "verified"
                        : isAuthor
                        ? "neutral"
                        : "accent"
                    }
                    className="text-[9.5px] py-0"
                  >
                    {KIND_LABELS[msg.kind] ?? msg.kind}
                  </Badge>
                  {msg.about && (
                    <span className="font-mono text-[9.5px] text-ink-muted">
                      #{msg.about}
                    </span>
                  )}
                  {msg.at && (
                    <time dateTime={msg.at} className="tabular-nums">
                      {formatClock(msg.at)}
                    </time>
                  )}
                </div>
                <div
                  className={cn(
                    "rounded-lg border px-3 py-2 text-xs leading-relaxed whitespace-pre-wrap break-words",
                    isAuthor
                      ? "border-line-strong bg-surface text-ink"
                      : "border-accent/25 bg-accent-soft/45 text-ink font-editorial text-[13px]"
                  )}
                >
                  {msg.text}
                </div>
              </div>
            );
          })
        )}
        <div ref={threadEndRef} />
      </div>

      {/* Author Identity + Message Composer */}
      <form onSubmit={handleSend} className="border-t border-line bg-surface p-3.5 space-y-2.5">
        <div className="grid grid-cols-1 sm:grid-cols-3 gap-2">
          <label className="sm:col-span-2 flex flex-col gap-1">
            <span className="text-[10.5px] font-medium text-ink-muted">
              Author name (required for messages and decisions)
            </span>
            <input
              type="text"
              value={authorName}
              onChange={(e) => setAuthorName(e.target.value)}
              placeholder="Type your name (e.g. A. Author)"
              autoComplete="name"
              className="rounded-md border border-line-strong bg-canvas px-2.5 py-1.5 text-xs text-ink placeholder:text-ink-muted focus:border-accent focus:outline-none"
            />
          </label>
          <label className="flex flex-col gap-1">
            <span className="text-[10.5px] font-medium text-ink-muted">Topic</span>
            <select
              aria-label="Message topic"
              value={about}
              onChange={(e) => setAbout(e.target.value as DialogueAbout)}
              className="rounded-md border border-line-strong bg-canvas px-2.5 py-1.5 text-xs text-ink focus:border-accent focus:outline-none"
            >
              {ABOUT_OPTIONS.map((opt) => (
                <option key={opt.value || "general"} value={opt.value}>
                  {opt.label}
                </option>
              ))}
            </select>
          </label>
        </div>

        <div className="flex gap-2 items-end">
          <textarea
            aria-label="Instruction or question for the engine"
            rows={2}
            value={draftText}
            onChange={(e) => setDraftText(e.target.value)}
            onKeyDown={(e) => {
              if ((e.metaKey || e.ctrlKey) && e.key === "Enter") {
                e.preventDefault();
                void handleSend();
              }
            }}
            placeholder="Ask a question or give instructions for this pause… (⌘Enter to send)"
            className="flex-1 resize-y rounded-md border border-line-strong bg-canvas px-2.5 py-1.5 text-xs text-ink placeholder:text-ink-muted focus:border-accent focus:outline-none"
          />
          <Button type="submit" variant="primary" size="md" disabled={!canSendMessage}>
            <Send className="h-3.5 w-3.5" />
            {sending ? "Sending…" : "Send"}
          </Button>
        </div>
        <p className="text-[10.5px] text-ink-muted">
          End with <code className="font-mono">?</code> for an immediate offline answer from this run&apos;s artifacts; other messages are stored as instructions.
        </p>
      </form>

      {/* Human-Author Decision Gate */}
      <div className="border-t border-line bg-panel/45 px-3.5 py-3 space-y-2.5">
        <div className="flex flex-wrap items-center justify-between gap-2">
          <span className="text-[11px] font-semibold text-ink">
            Author Decision
          </span>
          {!waiting && (
            <span className="text-[11px] text-ink-muted">
              Decision controls are disabled because this run is not waiting.
            </span>
          )}
        </div>

        <label className="flex flex-col gap-1">
          <span className="text-[10.5px] text-ink-muted">
            Revision note (required to ask for a revision; optional when accepting)
          </span>
          <textarea
            aria-label="Revision note"
            rows={2}
            value={revisionNote}
            disabled={!waiting || Boolean(deciding)}
            onChange={(e) => setRevisionNote(e.target.value)}
            placeholder="Specify what should change if asking for a revision…"
            className="w-full resize-y rounded-md border border-line-strong bg-surface px-2.5 py-1.5 text-xs text-ink placeholder:text-ink-muted focus:border-accent focus:outline-none disabled:opacity-50"
          />
        </label>

        <div className="flex flex-wrap items-center gap-2">
          <Button
            type="button"
            variant="primary"
            size="sm"
            disabled={!canAccept}
            onClick={() => void handleDecision("accept")}
          >
            <CheckCircle2 className="h-3.5 w-3.5" />
            {deciding === "accept" ? "Accepting…" : "Accept this framing"}
          </Button>
          <Button
            type="button"
            variant="secondary"
            size="sm"
            disabled={!canRevise}
            onClick={() => void handleDecision("revise")}
          >
            <RotateCcw className="h-3.5 w-3.5" />
            {deciding === "revise" ? "Requesting revision…" : "Ask for a revision"}
          </Button>
          {waiting && authorName.trim().length === 0 && (
            <span className="text-[11px] text-warning">
              Type your name above to enable decisions.
            </span>
          )}
        </div>

        <details className="pt-1 text-[11px] text-ink-muted">
          <summary className="inline-flex items-center gap-1 cursor-pointer hover:text-ink">
            <Terminal className="h-3 w-3" /> CLI equivalent
          </summary>
          <pre className="mt-1.5 rounded border border-line bg-surface px-2.5 py-1.5 font-mono text-[10.5px] text-ink overflow-x-auto">
{`cd publication && .venv/bin/python -m intelligence resume --run-id ${runId} --accept --by "Your Name"
cd publication && .venv/bin/python -m intelligence resume --run-id ${runId} --revise --by "Your Name" --note "Reason"`}
          </pre>
        </details>
      </div>
    </section>
  );
}
