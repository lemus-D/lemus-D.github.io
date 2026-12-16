/* Shared helpers for the mockups. Physics (PRESETS, stepSystem, energy, DT,
   STEPS_PER_FRAME) comes from ../sim.js, loaded first. */

function makeSystem(index) {
  const preset = PRESETS[index];
  const bodies = preset.bodies.map((b) => ({
    x: b.x, y: b.y,
    xPrev: b.x - b.vx * DT, yPrev: b.y - b.vy * DT,
    mass: b.mass, trail: [],
  }));
  let M = 0, px = 0, py = 0, cx = 0, cy = 0;
  for (const b of bodies) {
    const vx = (b.x - b.xPrev) / DT, vy = (b.y - b.yPrev) / DT;
    M += b.mass; px += b.mass * vx; py += b.mass * vy; cx += b.mass * b.x; cy += b.mass * b.y;
  }
  cx /= M; cy /= M; px /= M; py /= M;
  for (const b of bodies) {
    const vx = (b.x - b.xPrev) / DT - px, vy = (b.y - b.yPrev) / DT - py;
    b.x -= cx; b.y -= cy; b.xPrev = b.x - vx * DT; b.yPrev = b.y - vy * DT;
  }
  let r = 0;
  for (const b of bodies) r = Math.max(r, Math.hypot(b.x, b.y));
  return { bodies, G: preset.G, extent: r || 1, preset, E0: energy(bodies, preset.G), t: 0 };
}

function advance(sys, steps = STEPS_PER_FRAME) {
  for (let s = 0; s < steps; s++) stepSystem(sys.bodies, sys.G);
  sys.t += steps * DT;
}

function velocity(b) { return Math.hypot(b.x - b.xPrev, b.y - b.yPrev) / DT; }

function addBodyAt(sys, x, y, vx = 0, vy = 0, mass = 1) {
  if (sys.bodies.length >= 10) return;
  sys.bodies.push({ x, y, xPrev: x - vx * DT, yPrev: y - vy * DT, mass, trail: [] });
  sys.E0 = energy(sys.bodies, sys.G);
}

/* Pointer-to-fling for any canvas: map screen -> world with toWorld(px, py). */
function bindFling(canvas, getSys, toWorld, onDrag) {
  let d = null;
  const at = (e) => { const r = canvas.getBoundingClientRect(); const p = e.touches ? e.touches[0] : e; return [p.clientX - r.left, p.clientY - r.top]; };
  canvas.addEventListener('pointerdown', (e) => { const [x, y] = at(e); d = { x0: x, y0: y, x1: x, y1: y }; onDrag && onDrag(d); });
  window.addEventListener('pointermove', (e) => { if (!d) return; const [x, y] = at(e); d.x1 = x; d.y1 = y; });
  window.addEventListener('pointerup', () => {
    if (!d) return;
    const [wx, wy] = toWorld(d.x0, d.y0), [wx1, wy1] = toWorld(d.x1, d.y1);
    addBodyAt(getSys(), wx, wy, (wx - wx1) * 0.6, (wy - wy1) * 0.6);
    d = null; onDrag && onDrag(null);
  });
  // On phones a swipe scrolls the page (touch-action: pan-y), which cancels the pointer.
  window.addEventListener('pointercancel', () => { d = null; onDrag && onDrag(null); });
}
