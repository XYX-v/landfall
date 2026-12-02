import { createReadStream, cpSync, existsSync } from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";
import type { IncomingMessage, ServerResponse } from "node:http";
import { defineConfig, type Plugin, type ViteDevServer } from "vitest/config";
import react from "@vitejs/plugin-react";

const root = path.dirname(fileURLToPath(import.meta.url));
const demoSrc = path.resolve(root, "../web/public/demo-data");

function demoDataPlugin(): Plugin {
  return {
    name: "landfall-demo-data",
    configureServer(server: ViteDevServer) {
      server.middlewares.use((req: IncomingMessage, res: ServerResponse, next: () => void) => {
        const url = req.url?.split("?")[0] ?? "";
        if (!url.startsWith("/demo-data/")) {
          next();
          return;
        }
        const rel = decodeURIComponent(url.slice("/demo-data/".length));
        const file = path.resolve(demoSrc, rel);
        if (!file.startsWith(demoSrc) || !existsSync(file)) {
          next();
          return;
        }
        const ext = path.extname(file).toLowerCase();
        const types: Record<string, string> = {
          ".json": "application/json; charset=utf-8",
          ".cif": "chemical/x-cif",
          ".txt": "text/plain; charset=utf-8",
        };
        res.setHeader("Content-Type", types[ext] ?? "application/octet-stream");
        createReadStream(file).on("error", () => {
          res.statusCode = 404;
          res.end();
        }).pipe(res);
      });
    },
    closeBundle() {
      if (!existsSync(demoSrc)) return;
      cpSync(demoSrc, path.resolve(root, "dist/demo-data"), { recursive: true });
    },
  };
}

export default defineConfig({
  plugins: [react(), demoDataPlugin()],
  base: process.env.LANDFALL_BASE || "./",
  server: { port: 5174, strictPort: true, fs: { allow: [root, path.resolve(root, "..")] } },
  preview: { port: 4174, strictPort: true },
  test: {
    environment: "jsdom",
    setupFiles: ["./src/test/setup.ts"],
  },
});
