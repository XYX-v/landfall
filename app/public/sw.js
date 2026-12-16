/* Landfall service worker — hand-written, no build-time dependency. */
const VERSION = "landfall-v1";
const SHELL = [
  "./",
  "./index.html",
  "./manifest.webmanifest",
  "./icons/icon.svg",
  "./icons/icon-192.png",
  "./fonts/plex.css",
  "./fonts/IBMPlexSans-Regular.woff2",
  "./fonts/IBMPlexSans-Medium.woff2",
  "./fonts/IBMPlexSans-SemiBold.woff2",
  "./fonts/IBMPlexSansCondensed-SemiBold.woff2",
  "./fonts/IBMPlexSansSC-Regular.woff2",
  "./fonts/IBMPlexMono-Regular.woff2",
];

self.addEventListener("install", (event) => {
  event.waitUntil(
    caches.open(VERSION).then((cache) =>
      Promise.all(
        SHELL.map((url) =>
          cache.add(new Request(url, { cache: "reload" })).catch(() => undefined),
        ),
      ),
    ),
  );
  self.skipWaiting();
});

self.addEventListener("activate", (event) => {
  event.waitUntil(
    caches.keys().then((keys) =>
      Promise.all(keys.filter((k) => k !== VERSION).map((k) => caches.delete(k))),
    ),
  );
  self.clients.claim();
});

function isSameOrigin(url) {
  return new URL(url, self.location.href).origin === self.location.origin;
}

self.addEventListener("fetch", (event) => {
  const req = event.request;
  if (req.method !== "GET" || !isSameOrigin(req.url)) return;
  const url = new URL(req.url);
  const path = url.pathname;

  if (req.mode === "navigate") {
    event.respondWith(
      fetch(req)
        .then((res) => {
          const copy = res.clone();
          caches.open(VERSION).then((c) => c.put(req, copy));
          return res;
        })
        .catch(() => caches.match(req).then((hit) => hit || caches.match("./index.html"))),
    );
    return;
  }

  const isData =
    path.includes("/demo-data/") ||
    path.includes("/structures/") ||
    path.includes("/data/") ||
    path.endsWith(".json");

  if (isData) {
    // stale-while-revalidate: fast repeat visits, refreshed in the background
    event.respondWith(
      caches.open(VERSION).then(async (cache) => {
        const cached = await cache.match(req);
        const network = fetch(req)
          .then((res) => {
            if (res && res.ok) cache.put(req, res.clone());
            return res;
          })
          .catch(() => cached);
        return cached || network;
      }),
    );
    return;
  }

  if (path.includes("/assets/") || path.includes("/fonts/") || path.includes("/icons/")) {
    event.respondWith(
      caches.match(req).then(
        (hit) =>
          hit ||
          fetch(req).then((res) => {
            if (res && res.ok) {
              const copy = res.clone();
              caches.open(VERSION).then((c) => c.put(req, copy));
            }
            return res;
          }),
      ),
    );
    return;
  }
});
