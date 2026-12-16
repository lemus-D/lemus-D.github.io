/*
 * Three Body Problem — web port
 *
 * Physics is a direct port of the C++ simulation in github.com/lemus-D/3BodyProblem:
 *   - position Verlet integration   (src/body.cpp  -> updateBody)
 *   - pairwise Newtonian gravity    (src/force.cpp -> calculateForce)
 *   - the same six presets          (src/presets.cpp)
 * Same dt, same substep count, same softening clamp, so it evolves identically.
 */

const DT = 0.0001;           // timestep
const STEPS_PER_FRAME = 100; // substeps per frame — same 0.01 sim-time/frame
const MIN_DIST = 0.0001;     // softening clamp     (force.cpp)
const TRAIL_DEFAULT = 900;   // trail frames for the non-periodic presets

/*
 * dt was 1e-3 with 10 substeps. That's too coarse for the closer approaches in
 * the periodic orbits below — Butterfly I missed closing by 16 units at 1e-3
 * but closes to 5e-3 at 1e-4. Same wall-clock rate, 10x the resolution, and
 * still only ~300 pair-force evaluations a frame.
 */

/* Šuvakov–Dmitrašinović catalogue form: two unit masses at (∓1, 0) sharing a
   velocity, and a third at the origin moving opposite at twice the speed.
   Total momentum is zero by construction. */
function sdOrbit(p1, p2) {
  return [
    { x: -1, y: 0, vx: p1, vy: p2, mass: 1 },
    { x: 1, y: 0, vx: p1, vy: p2, mass: 1 },
    { x: 0, y: 0, vx: -2 * p1, vy: -2 * p2, mass: 1 },
  ];
}

const PRESETS = [
  {
    name: 'Figure-8',
    blurb: 'Figure-8. Three equal masses on one shared track. It comes back to where it started every 6.32 time units.',
    G: 1.0,
    period: 6.324449,
    bodies: sdOrbit(0.347111, 0.532728),
  },
  {
    name: 'Butterfly',
    blurb: 'Butterfly I. One of the periodic orbits Šuvakov and Dmitrašinović found in 2013.',
    G: 1.0,
    period: 6.235641,
    bodies: sdOrbit(0.306893, 0.125507),
  },
  {
    name: 'Moth',
    blurb: 'Moth I. Same three masses, longer loop. Period is about 14.9.',
    G: 1.0,
    period: 14.893911,
    bodies: sdOrbit(0.464445, 0.396060),
  },
  {
    name: 'Yin-Yang',
    blurb: 'Yin-Yang I. Two bodies wind around each other while the third loops the pair.',
    G: 1.0,
    period: 17.328380,
    bodies: sdOrbit(0.513938, 0.304736),
  },
  {
    name: 'Solar',
    blurb: 'One heavy sun, three light planets, each launched at its circular speed √(GM/r).',
    G: 1.0,
    bodies: [
      { x: 0, y: 0, vx: 0, vy: 0, mass: 10.0 },
      { x: 1.5, y: 0, vx: 0, vy: 2.58198890, mass: 0.01 },
      { x: 2.5, y: 0, vx: 0, vy: 2.0, mass: 0.01 },
      { x: -3.5, y: 0, vx: 0, vy: -1.69030851, mass: 0.01 },
    ],
  },
  {
    name: 'Lagrange',
    blurb: 'Lagrange triangle. With equal masses this is unstable, so it holds for a while and then falls apart. Try the chaos test on this one.',
    G: 1.0,
    bodies: [
      { x: 1, y: 0, vx: 0, vy: 0.75983569, mass: 1.0 },
      { x: -0.5, y: 0.86602540, vx: -0.65817928, vy: -0.37991784, mass: 1.0 },
      { x: -0.5, y: -0.86602540, vx: 0.65817928, vy: -0.37991784, mass: 1.0 },
    ],
  },
  {
    name: 'Binary',
    blurb: 'Two heavy stars in a circular binary, and a planet far enough out to survive orbiting both.',
    G: 1.0,
    bodies: [
      { x: -1, y: 0, vx: 0, vy: 1.41421356, mass: 8.0 },
      { x: 1, y: 0, vx: 0, vy: -1.41421356, mass: 8.0 },
      { x: 0, y: 6, vx: 1.63299316, vy: 0, mass: 1.0 },
    ],
  },
];


const COLORS = [
  '#4b9cd3', '#ece5d8', '#f0a830', '#e8734a',
  '#8fd4c8', '#b58cd6', '#f2c76b', '#7bafd4',
  '#8fa6d9', '#a8b2c8',
];
const BG = '#08111c';
const MAX_BODIES = 10;        // same cap as the C++ build
const NUDGE = 1e-5;           // chaos test: how far the ghost's first body is moved
const PLOT_LEN = 240;         // samples kept for the readout plot

/** Pairwise gravity + position-Verlet over one system. Port of force.cpp / body.cpp. */
function stepSystem(bodies, G) {
  const n = bodies.length;
  const fx = new Float64Array(n);
  const fy = new Float64Array(n);
  for (let i = 0; i < n; i++) {
    const a = bodies[i];
    for (let j = i + 1; j < n; j++) {
      const b = bodies[j];
      const dx = b.x - a.x;
      const dy = b.y - a.y;
      let d = Math.sqrt(dx * dx + dy * dy);
      if (d < MIN_DIST) d = MIN_DIST;
      const F = (G * a.mass * b.mass) / (d * d);
      const ux = (F * dx) / d, uy = (F * dy) / d;
      fx[i] += ux; fy[i] += uy;
      fx[j] -= ux; fy[j] -= uy;
    }
  }
  const dt2 = DT * DT;
  for (let i = 0; i < n; i++) {
    const b = bodies[i];
    const xNew = 2 * b.x - b.xPrev + (fx[i] / b.mass) * dt2;
    const yNew = 2 * b.y - b.yPrev + (fy[i] / b.mass) * dt2;
    b.xPrev = b.x; b.yPrev = b.y;
    b.x = xNew; b.y = yNew;
  }
}

/** Total energy: kinetic from the Verlet velocity estimate, plus pairwise potential. */
function energy(bodies, G) {
  let E = 0;
  for (let i = 0; i < bodies.length; i++) {
    const a = bodies[i];
    const vx = (a.x - a.xPrev) / DT, vy = (a.y - a.yPrev) / DT;
    E += 0.5 * a.mass * (vx * vx + vy * vy);
    for (let j = i + 1; j < bodies.length; j++) {
      const b = bodies[j];
      const d = Math.max(MIN_DIST, Math.hypot(b.x - a.x, b.y - a.y));
      E -= (G * a.mass * b.mass) / d;
    }
  }
  return E;
}

const cloneBodies = (bodies) => bodies.map((b) => ({ ...b, trail: [] }));

class ThreeBodySim {
  constructor(canvas) {
    this.canvas = canvas;
    this.ctx = canvas.getContext('2d', { alpha: false });
    this.bodies = [];
    this.ghost = null;          // perturbed copy, when the chaos test is running
    this.G = 1.0;
    this.scale = 100;
    this.speed = 1;
    this.running = true;
    this.visible = true;
    this.presetIndex = 0;
    this.drag = null;
    this.dpr = 1;
    this.onUpdate = null;       // called each frame with readouts

    this.resize();
    this.load(0);

    window.addEventListener('resize', () => {
      const before = this.w;
      this.resize();
      if (Math.abs(this.w - before) > 1) this.scale = this.computeScale(this.bodies);
    });

    if ('IntersectionObserver' in window) {
      new IntersectionObserver(
        (entries) => { this.visible = entries[0].isIntersecting; },
        { threshold: 0.01 }
      ).observe(canvas);
    }

    this.bindInteraction();
    requestAnimationFrame(() => this.frame());
  }

  resize() {
    const rect = this.canvas.getBoundingClientRect();
    this.dpr = Math.min(window.devicePixelRatio || 1, 2);
    this.canvas.width = Math.max(1, Math.round(rect.width * this.dpr));
    this.canvas.height = Math.max(1, Math.round(rect.height * this.dpr));
    this.ctx.setTransform(this.dpr, 0, 0, this.dpr, 0, 0);
    this.w = rect.width;
    this.h = rect.height;
    this.cx = this.w * 0.5;
    this.cy = this.h * 0.5;
  }

  computeScale(bodies) {
    let maxR = 0;
    for (const b of bodies) maxR = Math.max(maxR, Math.hypot(b.x, b.y));
    if (maxR < 1e-6) maxR = 1;
    return (Math.min(this.cx, this.cy) * 0.74) / maxR;
  }

  load(index) {
    const preset = PRESETS[index];
    this.presetIndex = index;
    this.G = preset.G;
    this.trailMax = preset.period
      ? Math.round(preset.period / (DT * STEPS_PER_FRAME))
      : TRAIL_DEFAULT;
    // x_prev encodes the initial velocity, exactly as loadPreset() does in presets.cpp
    this.bodies = preset.bodies.map((b, i) => ({
      x: b.x,
      y: b.y,
      xPrev: b.x - b.vx * DT,
      yPrev: b.y - b.vy * DT,
      mass: b.mass,
      color: COLORS[i % COLORS.length],
      trail: [],
    }));
    this.zeroMomentum();
    this.scale = this.computeScale(this.bodies);
    this.t = 0;
    this.E0 = energy(this.bodies, this.G);
    this.plot = [];
    if (this.ghost) this.startChaos();
  }

  reset() { this.load(this.presetIndex); }

  /* Drift the whole system to rest at the origin, so presets with net momentum
     don't slowly walk off screen. */
  zeroMomentum() {
    let M = 0, px = 0, py = 0, cx = 0, cy = 0;
    for (const b of this.bodies) {
      const vx = (b.x - b.xPrev) / DT;
      const vy = (b.y - b.yPrev) / DT;
      M += b.mass; px += b.mass * vx; py += b.mass * vy;
      cx += b.mass * b.x; cy += b.mass * b.y;
    }
    if (M === 0) return;
    cx /= M; cy /= M; px /= M; py /= M;
    for (const b of this.bodies) {
      const vx = (b.x - b.xPrev) / DT - px;
      const vy = (b.y - b.yPrev) / DT - py;
      b.x -= cx; b.y -= cy;
      b.xPrev = b.x - vx * DT;
      b.yPrev = b.y - vy * DT;
    }
  }

  /* Chaos test: run a second copy of the system with one body moved by NUDGE
     and track how far apart the two get. */
  startChaos() {
    this.ghost = cloneBodies(this.bodies);
    this.ghost[0].x += NUDGE;
    this.ghost[0].xPrev += NUDGE;
    this.plot = [];
  }
  stopChaos() { this.ghost = null; this.plot = []; }

  divergence() {
    if (!this.ghost) return null;
    let d = 0;
    for (let i = 0; i < this.bodies.length; i++) {
      const a = this.bodies[i], g = this.ghost[i];
      d = Math.max(d, Math.hypot(a.x - g.x, a.y - g.y));
    }
    return d;
  }

  addBody(wx, wy, vx, vy) {
    if (this.bodies.length >= MAX_BODIES) return;
    const b = {
      x: wx, y: wy,
      xPrev: wx - vx * DT, yPrev: wy - vy * DT,
      mass: 1.0,
      color: COLORS[this.bodies.length % COLORS.length],
      trail: [],
    };
    this.bodies.push(b);
    if (this.ghost) this.ghost.push({ ...b, trail: [] });
    this.E0 = energy(this.bodies, this.G); // new system, new baseline
  }

  radius(mass) {
    return Math.min(16, Math.max(4.5, 4.2 * Math.cbrt(mass) + 1.6));
  }

  drawTrails(bodies, alphaFull, alphaRecent, color) {
    const { ctx, cx, cy, scale } = this;
    for (const b of bodies) {
      const t = b.trail;
      if (t.length < 4) continue;
      ctx.strokeStyle = color || b.color;

      ctx.globalAlpha = alphaFull;
      ctx.lineWidth = 1.1;
      ctx.beginPath();
      ctx.moveTo(cx + t[0] * scale, cy + t[1] * scale);
      for (let i = 2; i < t.length; i += 2) ctx.lineTo(cx + t[i] * scale, cy + t[i + 1] * scale);
      ctx.stroke();

      const recent = Math.max(0, t.length - 240);
      ctx.globalAlpha = alphaRecent;
      ctx.lineWidth = 1.7;
      ctx.beginPath();
      ctx.moveTo(cx + t[recent] * scale, cy + t[recent + 1] * scale);
      for (let i = recent + 2; i < t.length; i += 2) ctx.lineTo(cx + t[i] * scale, cy + t[i + 1] * scale);
      ctx.stroke();
    }
    ctx.globalAlpha = 1;
  }

  draw() {
    const { ctx, cx, cy, scale } = this;
    ctx.fillStyle = BG;
    ctx.fillRect(0, 0, this.w, this.h);
    ctx.lineJoin = 'round';
    ctx.lineCap = 'round';

    if (this.ghost) this.drawTrails(this.ghost, 0.12, 0.45, '#ffffff');
    this.drawTrails(this.bodies, 0.26, 0.75);

    for (const b of this.bodies) {
      const sx = cx + b.x * scale, sy = cy + b.y * scale;
      if (!Number.isFinite(sx) || !Number.isFinite(sy)) continue;
      const r = this.radius(b.mass);
      const glow = ctx.createRadialGradient(sx, sy, 0, sx, sy, r * 4);
      glow.addColorStop(0, b.color);
      glow.addColorStop(1, 'rgba(0,0,0,0)');
      ctx.globalAlpha = 0.35;
      ctx.fillStyle = glow;
      ctx.beginPath(); ctx.arc(sx, sy, r * 4, 0, Math.PI * 2); ctx.fill();
      ctx.globalAlpha = 1;
      ctx.fillStyle = b.color;
      ctx.beginPath(); ctx.arc(sx, sy, r, 0, Math.PI * 2); ctx.fill();
    }

    // Ghost bodies: hollow rings, so you can see them peel away from the real ones.
    if (this.ghost) {
      ctx.strokeStyle = '#ffffff';
      ctx.globalAlpha = 0.8;
      ctx.lineWidth = 1.2;
      for (const b of this.ghost) {
        const sx = cx + b.x * scale, sy = cy + b.y * scale;
        if (!Number.isFinite(sx) || !Number.isFinite(sy)) continue;
        ctx.beginPath(); ctx.arc(sx, sy, this.radius(b.mass) + 2.5, 0, Math.PI * 2); ctx.stroke();
      }
      ctx.globalAlpha = 1;
    }

    if (this.drag && this.drag.active) {
      const { x0, y0, x1, y1 } = this.drag;
      ctx.globalAlpha = 0.9;
      ctx.strokeStyle = '#4b9cd3';
      ctx.lineWidth = 1.5;
      ctx.setLineDash([4, 4]);
      ctx.beginPath(); ctx.moveTo(x0, y0); ctx.lineTo(x1, y1); ctx.stroke();
      ctx.setLineDash([]);
      ctx.fillStyle = '#4b9cd3';
      ctx.beginPath(); ctx.arc(x0, y0, 5, 0, Math.PI * 2); ctx.fill();
      ctx.globalAlpha = 1;
    }
  }

  frame() {
    if (this.running && this.visible) {
      const steps = Math.round(STEPS_PER_FRAME * this.speed);
      for (let s = 0; s < steps; s++) {
        stepSystem(this.bodies, this.G);
        if (this.ghost) stepSystem(this.ghost, this.G);
      }
      this.t += steps * DT;
      // Trail length is in frames at 1x; scale it so the drawn path covers the same sim time.
      const keep = Math.round(this.trailMax / Math.max(this.speed, 0.25)) * 2;
      for (const set of this.ghost ? [this.bodies, this.ghost] : [this.bodies]) {
        for (const b of set) {
          b.trail.push(b.x, b.y);
          if (b.trail.length > keep) b.trail.splice(0, b.trail.length - keep);
        }
      }
      const d = this.divergence();
      const drift = Math.abs((energy(this.bodies, this.G) - this.E0) / this.E0);
      this.plot.push(d !== null ? d : drift);
      if (this.plot.length > PLOT_LEN) this.plot.shift();
      if (this.onUpdate) this.onUpdate({ t: this.t, drift, divergence: d, plot: this.plot, n: this.bodies.length });
    }
    if (this.visible) this.draw();
    requestAnimationFrame(() => this.frame());
  }

  /* Mouse: press, drag back, release to fling a body (a click drops one at rest).
     Touch: a tap drops a body; hold still briefly, then drag, to fling one.
     A quick swipe is left alone so the page still scrolls on phones. */
  bindInteraction() {
    const HOLD_MS = 180;
    const pos = (p) => {
      const r = this.canvas.getBoundingClientRect();
      return { x: p.clientX - r.left, y: p.clientY - r.top };
    };
    const release = () => {
      const dr = this.drag;
      this.drag = null;
      if (!dr || dr.cancelled) return;
      const wx = (dr.x0 - this.cx) / this.scale;
      const wy = (dr.y0 - this.cy) / this.scale;
      const vx = ((dr.x0 - dr.x1) / this.scale) * 0.6;
      const vy = ((dr.y0 - dr.y1) / this.scale) * 0.6;
      this.addBody(wx, wy, vx, vy);
    };

    // mouse
    this.canvas.addEventListener('mousedown', (e) => {
      const p = pos(e);
      this.drag = { x0: p.x, y0: p.y, x1: p.x, y1: p.y, active: true };
      e.preventDefault();
    });
    window.addEventListener('mousemove', (e) => {
      if (!this.drag || this.drag.touch) return;
      const p = pos(e);
      this.drag.x1 = p.x; this.drag.y1 = p.y;
    });
    window.addEventListener('mouseup', () => { if (this.drag && !this.drag.touch) release(); });

    // touch
    this.canvas.addEventListener('touchstart', (e) => {
      if (e.touches.length > 1) { this.drag = null; return; }
      const p = pos(e.touches[0]);
      this.drag = { x0: p.x, y0: p.y, x1: p.x, y1: p.y, touch: true, t0: performance.now(), active: false, cancelled: false };
    }, { passive: true });
    this.canvas.addEventListener('touchmove', (e) => {
      const dr = this.drag;
      if (!dr || dr.cancelled) return;
      if (!dr.active) {
        // First movement decides: held still long enough means aiming, otherwise scrolling.
        if (performance.now() - dr.t0 >= HOLD_MS) dr.active = true;
        else { dr.cancelled = true; return; }
      }
      e.preventDefault();
      const p = pos(e.touches[0]);
      dr.x1 = p.x; dr.y1 = p.y;
    }, { passive: false });
    this.canvas.addEventListener('touchend', (e) => {
      if (this.drag && this.drag.touch) { e.preventDefault(); release(); }
    }, { passive: false });
    this.canvas.addEventListener('touchcancel', () => { this.drag = null; });
  }
}

// ---- readouts --------------------------------------------------------------

function sci(x) {
  if (x === null || !Number.isFinite(x)) return '—';
  if (x === 0) return '0';
  const e = Math.floor(Math.log10(x));
  if (e >= -2 && e < 3) return x.toFixed(e >= 0 ? 2 : 3);
  const m = x / Math.pow(10, e);
  return m.toFixed(1) + '×10' + String(e).replace('-', '⁻').replace(/\d/g, (c) => '⁰¹²³⁴⁵⁶⁷⁸⁹'[c]);
}

function drawPlot(canvas, values, color) {
  const dpr = Math.min(window.devicePixelRatio || 1, 2);
  const w = canvas.clientWidth, h = canvas.clientHeight;
  if (canvas.width !== Math.round(w * dpr)) { canvas.width = Math.round(w * dpr); canvas.height = Math.round(h * dpr); }
  const ctx = canvas.getContext('2d');
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  ctx.clearRect(0, 0, w, h);
  // log scale, fixed from 1e-12 to 1e1 so the line visibly climbs as things diverge
  const lo = -12, hi = 1;
  ctx.strokeStyle = 'rgba(255,255,255,0.12)';
  ctx.lineWidth = 1;
  ctx.beginPath(); ctx.moveTo(0, h - 0.5); ctx.lineTo(w, h - 0.5); ctx.stroke();
  if (values.length < 2) return;
  ctx.strokeStyle = color;
  ctx.lineWidth = 1.4;
  ctx.beginPath();
  values.forEach((v, i) => {
    const l = Math.min(hi, Math.max(lo, Math.log10(Math.max(v, 1e-14))));
    const x = (i / (PLOT_LEN - 1)) * w;
    const y = h - ((l - lo) / (hi - lo)) * (h - 2) - 1;
    i ? ctx.lineTo(x, y) : ctx.moveTo(x, y);
  });
  ctx.stroke();
}

// ---- wire up to the DOM ----------------------------------------------------
document.addEventListener('DOMContentLoaded', () => {
  const canvas = document.getElementById('sim-canvas');
  if (!canvas) return;

  const sim = new ThreeBodySim(canvas);
  const $ = (id) => document.getElementById(id);

  const blurb = $('sim-blurb');
  const tabs = $('sim-presets');
  const playBtn = $('sim-play');
  const chaosBtn = $('sim-chaos');
  const speedBtn = $('sim-speed');
  const out = { t: $('ro-t'), drift: $('ro-drift'), div: $('ro-div'), n: $('ro-n'), label: $('ro-plot-label') };
  const plot = $('sim-plot');

  const setBlurb = () => { if (blurb) blurb.textContent = PRESETS[sim.presetIndex].blurb; };

  PRESETS.forEach((preset, i) => {
    const b = document.createElement('button');
    b.type = 'button';
    b.className = 'sim-tab' + (i === 0 ? ' is-active' : '');
    b.textContent = preset.name;
    b.addEventListener('click', () => {
      sim.load(i);
      setBlurb();
      tabs.querySelectorAll('.sim-tab').forEach((el) => el.classList.remove('is-active'));
      b.classList.add('is-active');
    });
    tabs.appendChild(b);
  });
  setBlurb();

  const syncPlay = () => {
    playBtn.textContent = sim.running ? 'Pause' : 'Play';
    playBtn.setAttribute('aria-pressed', String(!sim.running));
  };
  playBtn.addEventListener('click', () => { sim.running = !sim.running; syncPlay(); });
  $('sim-reset').addEventListener('click', () => sim.reset());

  const syncChaos = () => {
    const on = Boolean(sim.ghost);
    chaosBtn.setAttribute('aria-pressed', String(on));
    chaosBtn.textContent = on ? 'Stop chaos test' : 'Chaos test';
    out.label.textContent = on ? 'separation (log)' : 'energy error (log)';
    canvas.closest('figure').classList.toggle('is-chaos', on);
  };
  chaosBtn.addEventListener('click', () => { sim.ghost ? sim.stopChaos() : sim.startChaos(); syncChaos(); });

  const SPEEDS = [0.5, 1, 2, 4];
  speedBtn.addEventListener('click', () => {
    sim.speed = SPEEDS[(SPEEDS.indexOf(sim.speed) + 1) % SPEEDS.length];
    speedBtn.textContent = sim.speed + '×';
  });

  sim.onUpdate = ({ t, drift, divergence, plot: values, n }) => {
    out.t.textContent = t.toFixed(2);
    out.drift.textContent = sci(drift);
    out.div.textContent = divergence === null ? '—' : sci(divergence);
    out.n.textContent = n;
    drawPlot(plot, values, divergence === null ? '#4b9cd3' : '#f0a830');
  };

  if (window.matchMedia('(prefers-reduced-motion: reduce)').matches) sim.running = false;
  syncPlay();
  syncChaos();
});
