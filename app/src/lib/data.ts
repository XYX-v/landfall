import { useEffect, useState } from "react";
import { asset } from "./url";
import type { GeneBundle, L1ScoreFile, L2ScoreFile, StructurePayload } from "./types";

const cache = new Map<string, Promise<unknown>>();

export function loadJson<T>(rel: string): Promise<T> {
  const url = asset(rel);
  if (!cache.has(url)) {
    cache.set(
      url,
      fetch(url).then((r) => {
        if (!r.ok) throw new Error(`${r.status} ${r.statusText} · ${rel}`);
        return r.json() as Promise<T>;
      }),
    );
  }
  return cache.get(url) as Promise<T>;
}

export type AsyncState<T> = { data: T | null; error: Error | null; loading: boolean };

export function useJson<T>(rel: string | null): AsyncState<T> {
  const [state, setState] = useState<AsyncState<T>>({ data: null, error: null, loading: !!rel });
  useEffect(() => {
    if (!rel) {
      setState({ data: null, error: null, loading: false });
      return;
    }
    let alive = true;
    setState({ data: null, error: null, loading: true });
    loadJson<T>(rel)
      .then((data) => alive && setState({ data, error: null, loading: false }))
      .catch((error) => alive && setState({ data: null, error, loading: false }));
    return () => {
      alive = false;
    };
  }, [rel]);
  return state;
}

export const useGene = (symbol: string | null) =>
  useJson<GeneBundle>(symbol ? `demo-data/genes/${symbol}.json` : null);
export const useL1 = (symbol: string | null) =>
  useJson<L1ScoreFile>(symbol ? `demo-data/scores/l1_${symbol}.json` : null);
export const useL2 = (symbol: string | null) =>
  useJson<L2ScoreFile>(symbol ? `demo-data/scores/l2_${symbol}.json` : null);
export const useStructure = (symbol: string | null) =>
  useJson<StructurePayload>(symbol ? `structures/${symbol}.json` : null);
