import http from "node:http";
import { describe, expect, it } from "vitest";
import { createRepoBridgeMiddleware } from "./repoBridge";

function listen(server: http.Server): Promise<number> {
  return new Promise((resolve) => {
    server.listen(0, "127.0.0.1", () => {
      const addr = server.address();
      resolve(typeof addr === "object" && addr ? addr.port : 0);
    });
  });
}

describe("repoBridge FastAPI proxy on Node 24", () => {
  it("returns nonempty JSON on POST /api/runs and cancels SSE upstream on disconnect", async () => {
    let receivedLastEventId: string | undefined;
    let sseUpstreamClosed = false;

    const fakeFastApi = http.createServer((req, res) => {
      if (req.url === "/api/health") {
        res.writeHead(200, { "Content-Type": "application/json" });
        res.end(JSON.stringify({ status: "ok", mode: "fastapi" }));
        return;
      }
      if (req.url === "/api/runs" && req.method === "POST") {
        let body = "";
        req.on("data", (c) => (body += c));
        req.on("end", () => {
          res.writeHead(200, { "Content-Type": "application/json" });
          res.end(JSON.stringify({ ok: true, echoed: JSON.parse(body || "{}") }));
        });
        return;
      }
      if (req.url === "/api/runs/r1/events") {
        receivedLastEventId = String(req.headers["last-event-id"] ?? "");
        res.writeHead(200, {
          "Content-Type": "text/event-stream",
          "Cache-Control": "no-cache",
          Connection: "keep-alive",
        });
        res.write("id: 5\ndata: {\"seq\":5}\n\n");
        res.on("close", () => {
          sseUpstreamClosed = true;
        });
        return;
      }
      res.writeHead(404);
      res.end();
    });

    const fastApiPort = await listen(fakeFastApi);
    process.env.VITE_API_BASE_URL = `http://127.0.0.1:${fastApiPort}`;

    const middleware = createRepoBridgeMiddleware();
    const proxyServer = http.createServer((req, res) => {
      void middleware(req, res, () => {
        res.writeHead(404);
        res.end();
      });
    });
    const proxyPort = await listen(proxyServer);

    try {
      // 1. Verify POST /api/runs returns nonempty JSON (not Content-Length 0)
      const postRes = await fetch(`http://127.0.0.1:${proxyPort}/api/runs`, {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify({ engine: "intelligence", execute: false }),
      });
      expect(postRes.status).toBe(200);
      const postJson = (await postRes.json()) as { ok: boolean; echoed: { engine: string } };
      expect(postJson.ok).toBe(true);
      expect(postJson.echoed.engine).toBe("intelligence");

      // 2. Verify SSE streams immediately, forwards Last-Event-ID, and cancels upstream on disconnect
      const sseCtrl = new AbortController();
      const sseRes = await fetch(`http://127.0.0.1:${proxyPort}/api/runs/r1/events`, {
        headers: { Accept: "text/event-stream", "Last-Event-ID": "4" },
        signal: sseCtrl.signal,
      });
      expect(sseRes.status).toBe(200);
      const reader = sseRes.body!.getReader();
      const firstChunk = await reader.read();
      const chunkText = new TextDecoder().decode(firstChunk.value);
      expect(chunkText).toContain("id: 5");
      expect(receivedLastEventId).toBe("4");

      // Abort client and verify upstream closes promptly
      sseCtrl.abort();
      await new Promise((r) => setTimeout(r, 150));
      expect(sseUpstreamClosed).toBe(true);
    } finally {
      proxyServer.close();
      fakeFastApi.close();
      delete process.env.VITE_API_BASE_URL;
    }
  });
});
