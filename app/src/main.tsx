import React from "react";
import ReactDOM from "react-dom/client";
import { AppProvider } from "./lib/store";
import { App } from "./App";
import "./styles/tokens.css";
import "./styles/chrome.css";
import "./styles/desks.css";
import "./styles/motion.css";

ReactDOM.createRoot(document.getElementById("root")!).render(
  <React.StrictMode>
    <AppProvider>
      <App />
    </AppProvider>
  </React.StrictMode>,
);

if (import.meta.env.PROD && "serviceWorker" in navigator) {
  window.addEventListener("load", () => {
    const base = import.meta.env.BASE_URL || "/";
    navigator.serviceWorker.register(`${base}sw.js`, { scope: base }).catch(() => {
      /* offline support is an enhancement, never a hard failure */
    });
  });
}
