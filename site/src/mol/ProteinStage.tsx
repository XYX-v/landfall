import { useEffect, useRef } from "react";
import { demoUrl } from "../lib/assets";
import { atomAt, parseBackbone, plddtRgb, type Backbone, type CaAtom } from "../lib/parseStructure";
import { useSession } from "../store/session";

const cache = new Map<string, Backbone>();

function isLowEnd() {
  if (typeof navigator === "undefined") return true;
  const cores = navigator.hardwareConcurrency || 8;
  const mem = (navigator as Navigator & { deviceMemory?: number }).deviceMemory;
  return cores <= 2 || (typeof mem === "number" && mem <= 2);
}

function project(a: CaAtom, c: Backbone["centroid"], rot: number, w: number, h: number, radius: number) {
  const x0 = a.x - c.x;
  const y0 = a.y - c.y;
  const z0 = a.z - c.z;
  const cos = Math.cos(rot);
  const sin = Math.sin(rot);
  const x = x0 * cos - z0 * sin;
  const z = x0 * sin + z0 * cos;
  const scale = Math.min(w, h) * 0.42 / Math.max(24, radius);
  return { x: w * 0.58 + x * scale, y: h * 0.5 - (y0 * 0.92 - z * 0.18) * scale };
}

function drawStill(
  ctx: CanvasRenderingContext2D,
  bb: Backbone,
  residue: number | undefined,
  w: number,
  h: number,
  rot: number,
  label: string | undefined,
  dark: boolean,
) {
  ctx.clearRect(0, 0, w, h);
  ctx.fillStyle = dark ? "#05060a" : "#0b1014";
  ctx.fillRect(0, 0, w, h);
  const { atoms, centroid, radius } = bb;
  ctx.lineCap = "round";
  ctx.lineJoin = "round";
  for (let i = 1; i < atoms.length; i += 1) {
    const a = project(atoms[i - 1], centroid, rot, w, h, radius);
    const b = project(atoms[i], centroid, rot, w, h, radius);
    const [r, g, bl] = plddtRgb((atoms[i].plddt + atoms[i - 1].plddt) / 2);
    ctx.strokeStyle = `rgba(${r | 0},${g | 0},${bl | 0},0.98)`;
    ctx.lineWidth = 5.2;
    ctx.beginPath();
    ctx.moveTo(a.x, a.y);
    ctx.lineTo(b.x, b.y);
    ctx.stroke();
  }
  const mut = atomAt(bb, residue);
  if (mut) {
    const p = project(mut, centroid, rot, w, h, radius);
    const g = ctx.createRadialGradient(p.x, p.y, 0, p.x, p.y, 36);
    g.addColorStop(0, "rgba(212,163,106,0.85)");
    g.addColorStop(1, "rgba(212,163,106,0)");
    ctx.fillStyle = g;
    ctx.beginPath();
    ctx.arc(p.x, p.y, 36, 0, Math.PI * 2);
    ctx.fill();
    ctx.fillStyle = "#d4a36a";
    ctx.beginPath();
    ctx.arc(p.x, p.y, 5, 0, Math.PI * 2);
    ctx.fill();
    if (label) {
      ctx.font = "500 12px 'IBM Plex Mono', ui-monospace, monospace";
      ctx.fillStyle = "#f3f0ea";
      ctx.fillText(label, p.x + 10, p.y - 10);
    }
  }
}

type Props = {
  url?: string | null;
  residue?: number;
  gene?: string;
  label?: string;
  fallback?: string;
  onResidueClick?: (pos: number) => void;
  mode?: "hero" | "stage";
  testId?: string;
};

export function ProteinStage({
  url,
  residue,
  gene,
  label,
  fallback,
  onResidueClick,
  mode = "stage",
  testId = "view-mol",
}: Props) {
  const host = useRef<HTMLDivElement>(null);
  const canvasRef = useRef<HTMLCanvasElement>(null);
  const reduced = useSession((s) => s.reducedMotion);
  const theme = useSession((s) => s.theme);
  const onClickRef = useRef(onResidueClick);
  onClickRef.current = onResidueClick;

  useEffect(() => {
    const canvas = canvasRef.current;
    if (!canvas || !url) return;
    let dead = false;
    let stop = () => {};
    const resolved = url.startsWith("http") || url.startsWith("blob:") ? url : demoUrl(url);

    (async () => {
      const useGl = !reduced && !isLowEnd();
      const glPromise = useGl ? import("three") : null;
      let bb = cache.get(resolved);
      if (!bb) {
        try {
          const res = await fetch(resolved);
          if (!res.ok || dead) return;
          const text = await res.text();
          const parsed = parseBackbone(text);
          if (!parsed || dead) return;
          cache.set(resolved, parsed);
          bb = parsed;
        } catch {
          return;
        }
      }
      if (dead || !canvas) return;

      const dark = true;
      if (useGl && glPromise) {
        try {
          const THREE = await glPromise;
          if (dead) return;
          stop = await mountGl(canvas, bb, residue, label, reduced, () => dead, THREE);
          return;
        } catch {
          /* still frame */
        }
      }
      canvas.onclick = (ev) => {
        const fn = onClickRef.current;
        if (!fn) return;
        const rect = canvas.getBoundingClientRect();
        const x = ev.clientX - rect.left;
        const y = ev.clientY - rect.top;
        let best = bb.atoms[0];
        let bestD = Infinity;
        for (const a of bb.atoms) {
          const p = project(a, bb.centroid, 0.55, rect.width, rect.height, bb.radius);
          const d = (p.x - x) ** 2 + (p.y - y) ** 2;
          if (d < bestD) {
            bestD = d;
            best = a;
          }
        }
        if (bestD < 900) fn(best.seq);
      };
      const ctx = canvas.getContext("2d");
      if (!ctx) return;
      const paint = () => {
        const w = canvas.clientWidth || 800;
        const h = canvas.clientHeight || 600;
        const dpr = Math.min(2, window.devicePixelRatio || 1);
        canvas.width = Math.floor(w * dpr);
        canvas.height = Math.floor(h * dpr);
        ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
        drawStill(ctx, bb!, residue, w, h, 0.55, label, dark);
      };
      paint();
      const ro = new ResizeObserver(paint);
      ro.observe(canvas);
      stop = () => ro.disconnect();
    })();

    return () => {
      dead = true;
      stop();
    };
  }, [url, residue, label, reduced, theme, mode]);

  return (
    <div
      className={mode === "hero" ? "protein-hero" : "protein-stage"}
      data-testid={testId}
      data-residue={residue ?? ""}
      data-gene={gene ?? ""}
      ref={host}
    >
      {url ? (
        <canvas ref={canvasRef} className="protein-canvas" aria-hidden="true" />
      ) : (
        <p className="protein-fallback">{fallback}</p>
      )}
      {label && residue ? (
        <span className="protein-tag" data-testid="mol-focus-tag">
          {gene ? `${gene} ` : ""}
          {label}
          <i>p.{residue}</i>
        </span>
      ) : null}
    </div>
  );
}

async function mountGl(
  canvas: HTMLCanvasElement,
  bb: Backbone,
  residue: number | undefined,
  _label: string | undefined,
  reduced: boolean,
  isDead: () => boolean,
  THREE: typeof import("three"),
): Promise<() => void> {
  if (isDead()) return () => {};
  const renderer = new THREE.WebGLRenderer({
    canvas,
    antialias: true,
    alpha: true,
    powerPreference: "high-performance",
  });
  renderer.setClearColor(0x05060a, 1);
  renderer.setPixelRatio(Math.min(1.5, window.devicePixelRatio || 1));

  const scene = new THREE.Scene();
  scene.fog = new THREE.FogExp2(0x05060a, 0.0055);
  const camera = new THREE.PerspectiveCamera(36, 1, 0.1, 2000);
  const root = new THREE.Group();
  scene.add(root);

  const pts = bb.atoms.map((a) => new THREE.Vector3(a.x - bb.centroid.x, a.y - bb.centroid.y, a.z - bb.centroid.z));
  const curve = new THREE.CatmullRomCurve3(pts, false, "centripetal", 0.15);
  const segs = Math.min(900, Math.max(80, pts.length * 2));
  const tube = new THREE.TubeGeometry(curve, segs, Math.max(1.35, bb.radius * 0.022), 8, false);
  const colors = new Float32Array(tube.attributes.position.count * 3);
  const radial = 8;
  for (let i = 0; i <= segs; i += 1) {
    const t = i / segs;
    const idx = Math.min(bb.atoms.length - 1, Math.round(t * (bb.atoms.length - 1)));
    const [r, g, b] = plddtRgb(bb.atoms[idx].plddt);
    for (let j = 0; j < radial; j += 1) {
      const k = (i * radial + j) * 3;
      if (k + 2 >= colors.length) continue;
      colors[k] = r / 255;
      colors[k + 1] = g / 255;
      colors[k + 2] = b / 255;
    }
  }
  tube.setAttribute("color", new THREE.BufferAttribute(colors, 3));
  const mat = new THREE.MeshPhysicalMaterial({
    vertexColors: true,
    roughness: 0.28,
    metalness: 0.08,
    emissive: new THREE.Color(0x163f3c),
    emissiveIntensity: 0.55,
    clearcoat: 0.35,
  });
  const mesh = new THREE.Mesh(tube, mat);
  root.add(mesh);

  const glowGeo = new THREE.TubeGeometry(curve, Math.min(400, segs), Math.max(3.4, bb.radius * 0.055), 6, false);
  const glowMat = new THREE.MeshBasicMaterial({
    color: 0x7ee8e0,
    transparent: true,
    opacity: 0.22,
    blending: THREE.AdditiveBlending,
    depthWrite: false,
  });
  root.add(new THREE.Mesh(glowGeo, glowMat));

  scene.add(new THREE.AmbientLight(0xd7eeea, 0.85));
  const key = new THREE.DirectionalLight(0xf5fffc, 1.55);
  key.position.set(40, 60, 30);
  scene.add(key);
  const fill = new THREE.DirectionalLight(0x7ee8e0, 0.7);
  fill.position.set(-50, -10, -40);
  scene.add(fill);

  const mut = atomAt(bb, residue);
  let mutGroup: InstanceType<typeof THREE.Group> | null = null;
  if (mut) {
    mutGroup = new THREE.Group();
    mutGroup.position.set(mut.x - bb.centroid.x, mut.y - bb.centroid.y, mut.z - bb.centroid.z);
    const sph = new THREE.Mesh(
      new THREE.SphereGeometry(1.8, 24, 16),
      new THREE.MeshPhysicalMaterial({
        color: 0xd4a36a,
        emissive: 0xd4a36a,
        emissiveIntensity: 0.9,
        roughness: 0.25,
        metalness: 0.45,
      }),
    );
    mutGroup.add(sph);
    const halo = new THREE.Mesh(
      new THREE.SphereGeometry(5.5, 20, 12),
      new THREE.MeshBasicMaterial({
        color: 0xd4a36a,
        transparent: true,
        opacity: 0.16,
        blending: THREE.AdditiveBlending,
        depthWrite: false,
      }),
    );
    mutGroup.add(halo);
    const lamp = new THREE.PointLight(0xd4a36a, 3.2, 48);
    mutGroup.add(lamp);
    root.add(mutGroup);
  }

  const dist = Math.max(48, bb.radius * 2.35);
  camera.position.set(dist * 0.15, dist * 0.22, dist);
  const look = mut
    ? new THREE.Vector3(mut.x - bb.centroid.x, mut.y - bb.centroid.y, mut.z - bb.centroid.z)
    : new THREE.Vector3(0, 0, 0);
  camera.lookAt(look);

  const pointer = { x: 0, y: 0 };
  const onMove = (ev: PointerEvent) => {
    const r = canvas.getBoundingClientRect();
    pointer.x = ((ev.clientX - r.left) / r.width) * 2 - 1;
    pointer.y = ((ev.clientY - r.top) / r.height) * 2 - 1;
  };
  canvas.addEventListener("pointermove", onMove);

  const resize = () => {
    const w = canvas.clientWidth || 800;
    const h = canvas.clientHeight || 600;
    renderer.setSize(w, h, false);
    camera.aspect = w / Math.max(1, h);
    camera.updateProjectionMatrix();
  };
  resize();
  const ro = new ResizeObserver(resize);
  ro.observe(canvas);

  let raf = 0;
  const t0 = performance.now();
  const spin = reduced ? 0 : 0.08;
  const tick = (now: number) => {
    if (isDead()) return;
    const t = (now - t0) / 1000;
    root.rotation.y = t * spin;
    camera.position.x = dist * 0.15 + pointer.x * 8;
    camera.position.y = dist * 0.22 + pointer.y * -6;
    camera.lookAt(look);
    renderer.render(scene, camera);
    if (!reduced) raf = requestAnimationFrame(tick);
  };
  renderer.render(scene, camera);
  if (!reduced) raf = requestAnimationFrame(tick);

  return () => {
    cancelAnimationFrame(raf);
    ro.disconnect();
    canvas.removeEventListener("pointermove", onMove);
    tube.dispose();
    glowGeo.dispose();
    mat.dispose();
    glowMat.dispose();
    renderer.dispose();
  };
}

export function MolStage({
  cifUrl,
  residue,
  fallback,
  onResidueClick,
}: {
  cifUrl?: string | null;
  residue?: number;
  chain?: string;
  alphafoldView?: boolean;
  pocketResidues?: number[];
  pocketColor?: string;
  fallback: string;
  onResidueClick?: (pos: number) => void;
}) {
  return (
    <ProteinStage
      url={cifUrl}
      residue={residue}
      fallback={fallback}
      onResidueClick={onResidueClick}
      testId="view-mol"
      mode="stage"
    />
  );
}
