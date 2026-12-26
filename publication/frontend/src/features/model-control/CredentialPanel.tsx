import React from "react";
import { Check, Lock, Minus, TriangleAlert } from "lucide-react";
import { Badge, PanelHeader, Surface } from "@/components/ui/primitives";
import type { ModelsPayload } from "@/types/research";

/** Read-only by design: this panel must never contain an input for a key. */
export function CredentialPanel({ credentials: c }: { credentials: ModelsPayload["credentials"] }) {
  const rows = [
    { label: "publication/.env file", on: c.envFilePresent, yes: "Present", no: "Not found" },
    { label: "Gemini key", on: c.geminiConfigured, yes: "Configured", no: "Not configured" },
    { label: "OpenAI key (optional)", on: c.openaiConfigured, yes: "Configured", no: "Not configured" },
  ];
  return (
    <Surface>
      <PanelHeader
        title={<span className="inline-flex items-center gap-1.5"><Lock className="h-3.5 w-3.5 text-ink-muted" /> Credentials</span>}
        actions={<Badge>read only</Badge>}
      />
      <div className="p-4">
        <ul className="divide-y divide-line text-xs">
          {rows.map((r) => (
            <li key={r.label} className="flex items-center justify-between py-2 first:pt-0">
              <span className="text-ink">{r.label}</span>
              <Badge tone={r.on ? "verified" : "neutral"}>
                {r.on ? <Check className="h-3 w-3" /> : <Minus className="h-3 w-3" />}
                {r.on ? r.yes : r.no}
              </Badge>
            </li>
          ))}
          <li className="flex items-center justify-between py-2">
            <span className="text-ink">Vertex AI project variable</span>
            <Badge tone={c.vertexBlocked ? "danger" : "verified"}>
              {c.vertexBlocked ? <TriangleAlert className="h-3 w-3" /> : <Check className="h-3 w-3" />}
              {c.vertexBlocked ? "Set: paid runs blocked" : "Not set"}
            </Badge>
          </li>
        </ul>
        <p className="mt-2 text-[11px] leading-relaxed text-ink-secondary">
          Keys belong only in <span className="font-mono text-ink">publication/.env</span>. Edit that file in a local
          editor. This app never asks for a key, and the server sends it only the yes/no values above.
        </p>
      </div>
    </Surface>
  );
}
