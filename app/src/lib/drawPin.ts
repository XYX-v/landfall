export function isLightTheme(): boolean {
  return document.documentElement.dataset.theme === "light";
}

/** Mutation pin on the Cα canvas. Day: dark teal on paper. Night: ice on the well. */

export function drawMutationPin(
  ctx: CanvasRenderingContext2D,
  x: number,
  y: number,
  opts?: {
    time?: number;
    pinY?: number;
    label?: string;
    maxX?: number;
    alpha?: number;
  },
) {
  const time = opts?.time ?? 0;
  const pinY = opts?.pinY ?? y;
  const pulse = 0.5 + 0.5 * Math.sin(time / 600);
  const radius = 48 + pulse * 14;
  const light = isLightTheme();
  const prevAlpha = ctx.globalAlpha;
  if (opts?.alpha !== undefined) ctx.globalAlpha = opts.alpha;

  const knock = ctx.createRadialGradient(x, y, 0, x, y, radius);
  if (light) {
    knock.addColorStop(0, "rgba(247, 249, 251, 0.94)");
    knock.addColorStop(0.42, "rgba(247, 249, 251, 0.5)");
    knock.addColorStop(1, "rgba(238, 241, 244, 0)");
  } else {
    knock.addColorStop(0, "rgba(8, 16, 24, 0.72)");
    knock.addColorStop(0.45, "rgba(8, 16, 24, 0.28)");
    knock.addColorStop(1, "rgba(8, 16, 24, 0)");
  }
  ctx.fillStyle = knock;
  ctx.beginPath();
  ctx.arc(x, y, radius, 0, Math.PI * 2);
  ctx.fill();

  const glow = ctx.createRadialGradient(x, y, 0, x, y, radius);
  if (light) {
    glow.addColorStop(0, "rgba(15, 118, 110, 0.5)");
    glow.addColorStop(0.34, "rgba(13, 148, 136, 0.28)");
    glow.addColorStop(1, "rgba(15, 118, 110, 0)");
  } else {
    glow.addColorStop(0, "rgba(94, 234, 212, 0.7)");
    glow.addColorStop(0.38, "rgba(94, 234, 212, 0.28)");
    glow.addColorStop(1, "rgba(94, 234, 212, 0)");
  }
  ctx.fillStyle = glow;
  ctx.beginPath();
  ctx.arc(x, y, radius, 0, Math.PI * 2);
  ctx.fill();

  ctx.beginPath();
  ctx.moveTo(x, pinY + 17);
  ctx.quadraticCurveTo(x - 10, pinY - 1, x, pinY - 17);
  ctx.quadraticCurveTo(x + 10, pinY - 1, x, pinY + 17);
  ctx.fillStyle = light ? "#0f766e" : "#5eead4";
  ctx.strokeStyle = light ? "#ecfeff" : "#06241f";
  ctx.lineWidth = 1.8;
  ctx.fill();
  ctx.stroke();

  ctx.beginPath();
  ctx.arc(x, pinY - 7, 3.4, 0, Math.PI * 2);
  ctx.fillStyle = light ? "#ecfeff" : "#fff";
  ctx.fill();

  if (opts?.label) {
    ctx.font = "600 12px 'IBM Plex Mono', monospace";
    ctx.lineWidth = 4;
    ctx.strokeStyle = light ? "rgba(247, 249, 251, 0.94)" : "rgba(8, 16, 24, 0.82)";
    ctx.fillStyle = light ? "#0b3d38" : "#f4fffc";
    const tx = opts.maxX !== undefined ? Math.min(opts.maxX, x + 14) : x + 14;
    const ty = Math.max(16, y - 24);
    ctx.strokeText(opts.label, tx, ty);
    ctx.fillText(opts.label, tx, ty);
  }

  ctx.globalAlpha = prevAlpha;
}
