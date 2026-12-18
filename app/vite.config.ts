import type { IncomingMessage, ServerResponse } from "node:http";
import type { Plugin } from "vite";
import { defineConfig } from "vitest/config";
import react from "@vitejs/plugin-react";

function utf8Text(): Plugin {
  const stamp = (req: IncomingMessage, res: ServerResponse, next: () => void) => {
    const url = req.url?.split("?")[0] ?? "";
    if (/\.(md|txt|csv|json)$/i.test(url)) {
      const orig = res.setHeader.bind(res);
      res.setHeader = ((name: string, value: string | number | readonly string[]) => {
        if (name.toLowerCase() === "content-type" && typeof value === "string" && !/charset=/i.test(value)) {
          return orig(name, `${value}; charset=utf-8`);
        }
        return orig(name, value);
      }) as typeof res.setHeader;
    }
    next();
  };
  return {
    name: "utf8-text",
    configureServer(server) {
      return () => {
        server.middlewares.use(stamp);
      };
    },
    configurePreviewServer(server) {
      return () => {
        server.middlewares.use(stamp);
      };
    },
  };
}

// Static deployment: HashRouter means deep links never hit the server.
// Relative base by default, so a plain `dist/` works at the domain root or a
// GitHub/Gitee Pages project sub-path. Override with BASE_PATH=/<repo>/.
export default defineConfig({
  base: process.env.BASE_PATH || "./",
  plugins: [react(), utf8Text()],
  server: {
    watch: {
      ignored: ["**/.live/**"],
    },
  },
  build: {
    target: "es2020",
    cssTarget: "chrome100",
  },
  test: {
    environment: "node",
    include: ["src/**/*.test.ts"],
  },
});
