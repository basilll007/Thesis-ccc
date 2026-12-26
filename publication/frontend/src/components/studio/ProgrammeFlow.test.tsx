// @vitest-environment jsdom
import React, { act } from "react";
import { createRoot } from "react-dom/client";
import { afterEach, beforeEach, describe, expect, it, vi } from "vitest";
import { CarryForwardPanel } from "./CarryForwardPanel";
import { ProgrammeLaunchForm } from "./ProgrammeLaunchForm";
import { ProgrammePhaseControl } from "./ProgrammePhaseControl";
import { ProgrammeTimeline } from "./ProgrammeTimeline";
import type { ProgrammeResponse } from "@/types/research";

(globalThis as any).IS_REACT_ACT_ENVIRONMENT = true;

function jsonResponse(body: unknown, status = 200): Response {
  return new Response(JSON.stringify(body), {
    status,
    headers: { "Content-Type": "application/json" },
  });
}

function setNativeValue(el: HTMLInputElement | HTMLTextAreaElement, value: string) {
  const proto =
    el instanceof HTMLTextAreaElement
      ? HTMLTextAreaElement.prototype
      : HTMLInputElement.prototype;
  const setter = Object.getOwnPropertyDescriptor(proto, "value")?.set;
  setter?.call(el, value);
  el.dispatchEvent(new Event("input", { bubbles: true }));
}

describe("Incremental Research Programme UI (100% stubbed fetch — never touches real endpoints)", () => {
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

  it("ProgrammeLaunchForm requires a goal and locks draft phase until experiments are marked satisfactory", async () => {
    await act(async () => {
      root.render(
        <ProgrammeLaunchForm
          repoRoot="/tmp/repo"
          fastApiOnline={true}
          earlierRuns={[
            {
              run_id: "001-initial-audit",
              goal: "Audit breast and PDAC claims",
              phase: "explore",
              continues: null,
              status: "completed",
            },
          ]}
          allRuns={[
            {
              runId: "run_e4739c207be340dfbfd961b592b5d10f",
              path: "publication/runs/intelligence/run_e4739c207be340dfbfd961b592b5d10f",
              status: "waiting_approval",
              totalUsd: 0,
              hasPdf: false,
              hasTex: false,
              hasOverleafZip: false,
              artifactCount: 5,
              events: [],
              usage: [],
            },
          ]}
          experimentsSatisfied={null}
          onRunStarted={vi.fn()}
        />
      );
    });

    const startBtn = [...container.querySelectorAll("button")].find((b) =>
      b.textContent?.includes("Start Programme Run")
    )!;
    const draftBtn = [...container.querySelectorAll("button")].find((b) =>
      b.textContent?.includes("Draft manuscript sections")
    )!;

    expect(startBtn.disabled).toBe(true);
    expect(draftBtn.disabled).toBe(true);

    // Both NNN-slug and legacy timestamp runs appear in continues selector
    const select = container.querySelector('select[aria-label="Continues from run"]') as HTMLSelectElement;
    expect(select.textContent).toContain("001-initial-audit");
    expect(select.textContent).toContain("run_e4739c207be340dfbfd961b592b5d10f");

    const goalInput = container.querySelector('input[aria-label="Run goal"]') as HTMLInputElement;
    await act(async () => {
      setNativeValue(goalInput, "Verify null calibration across 50, 100 and 400 um gradients.");
    });
    expect(startBtn.disabled).toBe(false);
  });

  it("CarryForwardPanel loads carry_forward.json, allows unticking an item, and posts only remaining apply IDs to stub", async () => {
    let postedBody: any = null;
    const fetchMock = vi.fn(async (input: RequestInfo | URL, init?: RequestInit) => {
      const url = String(input);
      if (url.includes("carry_forward.json")) {
        return jsonResponse({
          from: "003-pdac-calibration",
          goal: "Re-test zonation at 50 and 400 um",
          proposes: [
            { kind: "decision", id: "003-pdac-calibration", summary: "accepted framing", apply: true },
            { kind: "lesson", id: "L2", summary: "framer failed twice; start on fallback", apply: true },
          ],
        });
      }
      if (url.endsWith("/carry-forward") && init?.method === "POST") {
        postedBody = JSON.parse(String(init.body));
        return jsonResponse({ ok: true });
      }
      return jsonResponse({}, 404);
    });
    vi.stubGlobal("fetch", fetchMock);

    const onApproved = vi.fn();
    await act(async () => {
      root.render(
        <CarryForwardPanel
          runId="004-zonation-scales"
          isProposing={true}
          onApproved={onApproved}
        />
      );
    });

    expect(container.textContent).toContain("003-pdac-calibration");
    expect(container.textContent).toContain("framer failed twice; start on fallback");

    const approveBtn = [...container.querySelectorAll("button")].find((b) =>
      b.textContent?.includes("Approve carry-forward")
    )!;
    expect(approveBtn.disabled).toBe(true);

    // Untick L2
    const checkboxes = container.querySelectorAll('input[type="checkbox"]');
    expect(checkboxes.length).toBe(2);
    await act(async () => {
      (checkboxes[1] as HTMLInputElement).click();
    });

    const nameInput = container.querySelector('input[placeholder*="Type your name"]') as HTMLInputElement;
    await act(async () => {
      setNativeValue(nameInput, "A. Author");
    });
    expect(approveBtn.disabled).toBe(false);

    await act(async () => {
      approveBtn.click();
    });

    expect(postedBody).toEqual({
      by: "A. Author",
      drop: ["L2"],
      note: "",
    });
    expect(onApproved).toHaveBeenCalledTimes(1);
  });

  it("ProgrammeTimeline renders oldest-first chain, drawn inheritance, outcome, and lessons do_next", async () => {
    const programme: ProgrammeResponse = {
      runs: [
        {
          run_id: "001-initial-audit",
          goal: "Map verified breast and PDAC claims",
          phase: "explore",
          continues: null,
          status: "completed",
          outcome: {
            goal: "Map verified breast and PDAC claims",
            reached: true,
            what: "All 14 usable claims mapped; 4 excluded claims quarantined.",
            lessons: [
              {
                id: "L1",
                kind: "model_failure",
                stage: "framer",
                what: "Primary provider timed out twice.",
                do_next: "Start framer on fallback provider.",
              },
            ],
          },
          lessons: [
            {
              id: "L1",
              kind: "model_failure",
              stage: "framer",
              what: "Primary provider timed out twice.",
              do_next: "Start framer on fallback provider.",
            },
          ],
        },
        {
          run_id: "002-null-scales",
          goal: "Check zonation at 50 and 400 um",
          phase: "experiment",
          continues: "001-initial-audit",
          status: "completed",
          outcome: {
            goal: "Check zonation at 50 and 400 um",
            reached: false,
            what: "Stopped early after memory limit on 400 um block.",
          },
          lessons: [],
        },
      ],
      satisfied: { experiments: null },
    };

    await act(async () => {
      root.render(
        <ProgrammeTimeline
          programme={programme}
          selectedRunId="001-initial-audit"
          fastApiOnline={true}
          liveEvents={[]}
          dossierUrl={null}
          onSelectRun={vi.fn()}
          onContinueFrom={vi.fn()}
          onStartNewRun={vi.fn()}
          onOpenLivePanel={vi.fn()}
          onRefresh={vi.fn()}
        />
      );
    });

    const items = container.querySelectorAll('ol[aria-label="Programme runs oldest first"] > li');
    expect(items.length).toBe(2);
    expect(items[0].textContent).toContain("001-initial-audit");
    expect(items[1].textContent).toContain("inherits from 001-initial-audit");
    expect(container.textContent).toContain("Goal reached");
    expect(container.textContent).toContain("Start framer on fallback provider.");
  });

  it("ProgrammePhaseControl posts to stubbed /api/programme/satisfied only after author confirms with typed name", async () => {
    let satisfiedPayload: any = null;
    vi.stubGlobal(
      "fetch",
      vi.fn(async (input: RequestInfo | URL, init?: RequestInit) => {
        if (String(input).endsWith("/api/programme/satisfied") && init?.method === "POST") {
          satisfiedPayload = JSON.parse(String(init.body));
          return jsonResponse({ ok: true });
        }
        return jsonResponse({}, 404);
      })
    );

    const onSatisfied = vi.fn();
    await act(async () => {
      root.render(
        <ProgrammePhaseControl
          experimentsSatisfied={null}
          fastApiOnline={true}
          onSatisfied={onSatisfied}
        />
      );
    });

    const openBtn = [...container.querySelectorAll("button")].find((b) =>
      b.textContent?.includes("I am satisfied with the experiments")
    )!;
    await act(async () => {
      openBtn.click();
    });

    const confirmBtn = [...container.querySelectorAll("button")].find((b) =>
      b.textContent?.includes("Confirm: I am satisfied with the experiments")
    )!;
    expect(confirmBtn.disabled).toBe(true);

    const nameInput = container.querySelector('input[placeholder*="Type your name"]') as HTMLInputElement;
    await act(async () => {
      setNativeValue(nameInput, "Dr. Basil");
    });
    expect(confirmBtn.disabled).toBe(false);

    await act(async () => {
      confirmBtn.click();
    });

    expect(satisfiedPayload).toEqual({
      by: "Dr. Basil",
      topic: "experiments",
      note: "",
    });
    expect(onSatisfied).toHaveBeenCalledTimes(1);
  });
});
