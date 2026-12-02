import { useWorkspace } from "../store/workspace";

let timers: number[] = [];

function wait(ms: number, reduced: boolean) {
  return new Promise<void>((resolve) => {
    const id = window.setTimeout(resolve, reduced ? 0 : ms);
    timers.push(id);
  });
}

export function stopDemo() {
  for (const id of timers) window.clearTimeout(id);
  timers = [];
  useWorkspace.getState().setDemoPlaying(false);
}

export async function playDemo() {
  stopDemo();
  const start = useWorkspace.getState();
  start.setDemoPlaying(true);
  start.setPage("explore");
  start.setExploreStep(1);
  start.pinQuery("BRAF V600E");
  const reduced = () => useWorkspace.getState().reducedMotion;
  try {
    await wait(280, reduced());
    if (!useWorkspace.getState().demoPlaying) return;
    const q = useWorkspace.getState();
    const hit = q.demo && q.activeQuery ? q.demo.queries.find((item) => item.query === q.activeQuery) : undefined;
    const other = hit?.consequences?.find((c) => !c.is_mane);
    if (other) q.setSelectedIsoform(other.transcript_id);
    useWorkspace.getState().setExploreStep(2);
    await wait(280, reduced());
    if (!useWorkspace.getState().demoPlaying) return;
    if (hit?.active_transcript_id) useWorkspace.getState().setSelectedIsoform(hit.active_transcript_id);
    useWorkspace.getState().setEvidenceTab("am");
    useWorkspace.getState().setExploreStep(4);
    await wait(260, reduced());
    if (!useWorkspace.getState().demoPlaying) return;
    useWorkspace.getState().setDrawerTab("export");
    useWorkspace.getState().setSheetOpen(true);
  } finally {
    useWorkspace.getState().setDemoPlaying(false);
  }
}
