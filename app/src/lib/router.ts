import { useEffect, useState } from "react";
import { parseHash, type RouteState } from "./url";
import { startRouteTransition } from "./motion";

export function useRoute(): RouteState {
  const [route, setRoute] = useState<RouteState>(() => parseHash());
  useEffect(() => {
    const onChange = () => startRouteTransition(() => setRoute(parseHash()));
    window.addEventListener("hashchange", onChange);
    return () => window.removeEventListener("hashchange", onChange);
  }, []);
  return route;
}
