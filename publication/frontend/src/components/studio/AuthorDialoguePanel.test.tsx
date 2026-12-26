// @vitest-environment jsdom
import React from "react";
import { act } from "react";
import { createRoot } from "react-dom/client";
import { afterEach, beforeEach, describe, expect, it, vi } from "vitest";
import { AuthorDialoguePanel } from "./AuthorDialoguePanel";
import type { StudioEvent } from "@/live";

(globalThis as any).IS_REACT_ACT_ENVIRONMENT = true;

function jsonResponse(body: unknown, status = 200): Response {
  return new Response(JSON.stringify(body), {
    status,
    headers: { "Content-Type": "application/json" },
  });
}

function setNativeValue(el: HTMLInputElement | HTMLTextAreaElement, value: string) {
  const proto = el instanceof HTMLTextAreaElement ? HTMLTextAreaElement.prototype : HTMLInputElement.prototype;
  const setter = Object.getOwnPropertyDescriptor(proto, "value")?.set;
  setter?.call(el, value);
  el.dispatchEvent(new Event("input", { bubbles: true }));
}

describe("AuthorDialoguePanel (stubbed fetch only — never calls real /decision)", () => {
  let container: HTMLDivElement;
  let root: ReturnType<typeof createRoot>;

  beforeEach(() => {
    container = document.createElement("div");
    document.body.appendChild(container);
    root = createRoot(container);
    Element.prototype.scrollIntoView = vi.fn();
  });

  afterEach(async () => {
    await act(async () => {
      root.unmount();
    });
    container.remove();
    vi.unstubAllGlobals();
  });

  it("loads dialogue, sends a message, renders immediate engine answer, and enforces decision guards", async () => {
    const fetchMock = vi.fn(async (input: RequestInfo | URL, init?: RequestInit) => {
      const url = String(input);
      if (url.endsWith("/dialogue") && (!init?.method || init.method === "GET")) {
        return jsonResponse({
          waiting: true,
          ask: "Review framing.json and decide whether to accept or revise.",
          messages: [
            { seq: 1, at: "2026-12-26T09:10:00Z", role: "engine", kind: "answer", text: "Framing ready for review.", about: "framing" },
          ],
        });
      }
      if (url.endsWith("/dialogue") && init?.method === "POST") {
        const body = JSON.parse(String(init.body));
        return jsonResponse({
          message: { seq: 2, at: "2026-12-26T09:11:00Z", role: "author", kind: "question", by: body.by, text: body.text, about: body.about },
          answer: { seq: 3, at: "2026-12-26T09:11:01Z", role: "engine", kind: "answer", text: "C08–C10 are anchored to tumour-level BH FDR.", about: body.about },
        });
      }
      if (url.endsWith("/decision") && init?.method === "POST") {
        return jsonResponse({ detail: "Run already resumed" }, 409);
      }
      return jsonResponse({}, 404);
    });
    vi.stubGlobal("fetch", fetchMock);

    await act(async () => {
      root.render(<AuthorDialoguePanel runId="run_stub_1" runWaiting={true} />);
    });

    expect(container.textContent).toContain("Review framing.json and decide whether to accept or revise.");
    expect(container.textContent).toContain("Framing ready for review.");

    const acceptBtn = [...container.querySelectorAll("button")].find((b) =>
      b.textContent?.includes("Accept this framing")
    )!;
    const reviseBtn = [...container.querySelectorAll("button")].find((b) =>
      b.textContent?.includes("Ask for a revision")
    )!;

    // Both disabled until author types name
    expect(acceptBtn.disabled).toBe(true);
    expect(reviseBtn.disabled).toBe(true);

    const nameInput = container.querySelector('input[placeholder*="Type your name"]') as HTMLInputElement;
    await act(async () => {
      setNativeValue(nameInput, "Dr. Researcher");
    });

    // Accept enabled now, Revise still requires a note
    expect(acceptBtn.disabled).toBe(false);
    expect(reviseBtn.disabled).toBe(true);

    // Send a dialogue question and verify immediate engine answer appears
    const msgBox = container.querySelector('textarea[aria-label="Instruction or question for the engine"]') as HTMLTextAreaElement;
    await act(async () => {
      setNativeValue(msgBox, "Which claims cover PDAC tumour-level tests?");
    });
    const sendBtn = [...container.querySelectorAll("button")].find((b) =>
      b.textContent?.trim() === "Send"
    )!;
    await act(async () => {
      sendBtn.click();
    });

    expect(container.textContent).toContain("Which claims cover PDAC tumour-level tests?");
    expect(container.textContent).toContain("C08–C10 are anchored to tumour-level BH FDR.");

    // Fill revision note and test 409 handling against stubbed fetch
    const noteBox = container.querySelector('textarea[aria-label="Revision note"]') as HTMLTextAreaElement;
    await act(async () => {
      setNativeValue(noteBox, "Emphasize spillover caveat in the abstract.");
    });
    expect(reviseBtn.disabled).toBe(false);

    await act(async () => {
      reviseBtn.click();
    });
    expect(container.textContent).toContain("This run is no longer waiting.");
  });

  it("disables decision controls when run is not waiting and refreshes on SSE dialogue events", async () => {
    let callCount = 0;
    const fetchMock = vi.fn(async () => {
      callCount += 1;
      return jsonResponse({
        waiting: false,
        ask: "",
        messages:
          callCount === 1
            ? [{ seq: 1, at: "2026-12-26T09:00:00Z", role: "author", kind: "note", by: "A. Author", text: "First note" }]
            : [
                { seq: 1, at: "2026-12-26T09:00:00Z", role: "author", kind: "note", by: "A. Author", text: "First note" },
                { seq: 2, at: "2026-12-26T09:00:05Z", role: "engine", kind: "answer", text: "SSE-synced answer" },
              ],
      });
    });
    vi.stubGlobal("fetch", fetchMock);

    await act(async () => {
      root.render(<AuthorDialoguePanel runId="run_closed" runWaiting={false} events={[]} />);
    });

    const acceptBtn = [...container.querySelectorAll("button")].find((b) =>
      b.textContent?.includes("Accept this framing")
    )!;
    const reviseBtn = [...container.querySelectorAll("button")].find((b) =>
      b.textContent?.includes("Ask for a revision")
    )!;
    expect(acceptBtn.disabled).toBe(true);
    expect(reviseBtn.disabled).toBe(true);
    expect(container.textContent).toContain("Decision controls are disabled because this run is not waiting.");

    // Simulate incoming SSE author.answered event
    const sseEvent = { seq: 12, type: "author.answered", stage: "author" } as unknown as StudioEvent;
    await act(async () => {
      root.render(<AuthorDialoguePanel runId="run_closed" runWaiting={false} events={[sseEvent]} />);
    });

    expect(container.textContent).toContain("SSE-synced answer");
  });
});
