// @vitest-environment jsdom
import { act } from "react";
import { createRoot } from "react-dom/client";
import { expect, it, vi } from "vitest";
import ManuscriptEditor from "./index";

it("navigates to the requested section, previews a PDF and shows compile failures", async () => {
  vi.stubGlobal("IS_REACT_ACT_ENVIRONMENT", true);
  const tex = "\\section*{Results}\nText";
  const api = vi.fn()
    .mockResolvedValueOnce(Response.json({ tex, revision: 2 }))
    .mockResolvedValueOnce(Response.json({ ok: true, revision: 2, pdfUrl: "/example.pdf", warnings: [], errors: [] }))
    .mockResolvedValueOnce(Response.json({ ok: false, revision: 2, warnings: [], errors: ["TeX failed"], log: "Unknown macro" }));
  vi.stubGlobal("fetch", api);
  const host = document.createElement("div");
  document.body.append(host);
  const root = createRoot(host);
  try {
    await act(async () => root.render(<ManuscriptEditor runId="example" section="results" />));
    expect(host.querySelector("textarea")?.selectionEnd).toEqual(tex.indexOf("\n"));
    const button = host.querySelectorAll("button")[1];
    await act(async () => button.click());
    expect(api.mock.calls[1][0]).toBe("/api/runs/example/editor/compile?revision=2");
    expect(host.querySelector("iframe")?.getAttribute("src")).toBe("/example.pdf");
    await act(async () => button.click());
    expect(host.querySelector("iframe")).toBeNull();
    expect(host.querySelector("pre")?.textContent).toBe("Unknown macro");
  } finally {
    await act(async () => root.unmount());
    host.remove();
    vi.unstubAllGlobals();
  }
});
