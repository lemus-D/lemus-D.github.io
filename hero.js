/* Homepage hero. Physics (PRESETS, stepSystem, energy, DT, STEPS_PER_FRAME)
   comes from sim.js. The system is drawn as red point clouds on black; each
   body you throw in cuts to the white name page for a second. */
{
  const stage = document.getElementById('stage');
  const flash = document.getElementById('flash');
  const cloud = document.getElementById('cloud'), cc = cloud.getContext('2d');
  const ink = document.getElementById('ink'), ic = ink.getContext('2d');
  const touch = document.getElementById('touch'), tc = touch.getContext('2d');
  const readout = document.getElementById('readout');
  const hint = document.getElementById('hint');
  const presetBar = document.getElementById('presets');

  const PITCH = 0.72;          // tilt of the orbital plane away from the viewer
  const FLASH_MS = 1100;       // how long the white page holds before fading
  const MAX_BODIES = 10;

  let sys, W, H, dpr, S, yaw = 0, yawTarget = 0, aim = null, flashUntil = 0;
  let running = !matchMedia('(prefers-reduced-motion: reduce)').matches;
  let visible = true;
  const dust = [];             // [x, y, z, vz, age]

  // Unit-ball sample reused for every body's point cloud
  const BALL = [];
  for (let i = 0; i < 900; i++) {
    const u = Math.random() * 2 - 1, a = Math.random() * 6.283, r = Math.cbrt(Math.random());
    BALL.push([Math.sqrt(1 - u * u) * Math.cos(a) * r, Math.sqrt(1 - u * u) * Math.sin(a) * r, u * r]);
  }

  function load(index) {
    const preset = PRESETS[index];
    const bodies = preset.bodies.map((b) => ({
      x: b.x, y: b.y, xPrev: b.x - b.vx * DT, yPrev: b.y - b.vy * DT, mass: b.mass, trail: [],
    }));
    // Move to the centre-of-mass frame so nothing drifts off screen
    let M = 0, px = 0, py = 0, cx = 0, cy = 0;
    for (const b of bodies) {
      const vx = (b.x - b.xPrev) / DT, vy = (b.y - b.yPrev) / DT;
      M += b.mass; px += b.mass * vx; py += b.mass * vy; cx += b.mass * b.x; cy += b.mass * b.y;
    }
    cx /= M; cy /= M; px /= M; py /= M;
    let extent = 0;
    for (const b of bodies) {
      const vx = (b.x - b.xPrev) / DT - px, vy = (b.y - b.yPrev) / DT - py;
      b.x -= cx; b.y -= cy; b.xPrev = b.x - vx * DT; b.yPrev = b.y - vy * DT;
      extent = Math.max(extent, Math.hypot(b.x, b.y));
    }
    sys = { bodies, G: preset.G, preset, extent: extent || 1, t: 0, E0: energy(bodies, preset.G) };
    dust.length = 0;
    resize();
  }

  function fit(c, x) { c.width = Math.round(W * dpr); c.height = Math.round(H * dpr); x.setTransform(dpr, 0, 0, dpr, 0, 0); }
  function resize() {
    dpr = Math.min(devicePixelRatio || 1, 2);
    W = stage.clientWidth; H = stage.clientHeight;
    fit(cloud, cc); fit(ink, ic); fit(touch, tc);
    S = Math.min(W * 0.36, H * 0.42) / sys.extent;    // cloud view
  }

  function project(x, y, z) {
    const cx = x * Math.cos(yaw) - y * Math.sin(yaw), cy = x * Math.sin(yaw) + y * Math.cos(yaw);
    const py = cy * Math.cos(PITCH) - z * Math.sin(PITCH), pz = cy * Math.sin(PITCH) + z * Math.cos(PITCH);
    const f = 5 / (5 + pz);
    return [W / 2 + cx * S * f, H * 0.44 + py * S * f, f];
  }
  // Exact inverse of project() for points on the orbital plane (z = 0), so a
  // body lands exactly where you pressed.
  function toWorld(sx, sy) {
    const u = (sx - W / 2) / S, v = (sy - H * 0.44) / S;
    const cy = (5 * v) / (5 * Math.cos(PITCH) - v * Math.sin(PITCH));
    const f = 5 / (5 + cy * Math.sin(PITCH));
    const cx = u / f;
    return [cx * Math.cos(yaw) + cy * Math.sin(yaw), -cx * Math.sin(yaw) + cy * Math.cos(yaw)];
  }

  function throwBody(d) {
    if (sys.bodies.length >= MAX_BODIES) return;
    const [x, y] = toWorld(d.x0, d.y0), [x1, y1] = toWorld(d.x1, d.y1);
    const vx = (x - x1) * 0.6, vy = (y - y1) * 0.6;
    sys.bodies.push({ x, y, xPrev: x - vx * DT, yPrev: y - vy * DT, mass: 1, trail: [] });
    sys.E0 = energy(sys.bodies, sys.G);
    flashUntil = performance.now() + FLASH_MS;
    flash.classList.add('on');
    stage.classList.add('lit');
    hint.textContent = sys.bodies.length >= MAX_BODIES ? 'that’s ten, hit a preset to start over' : 'throw another';
    running = true;
  }

  // Pointer input. On phones a swipe scrolls the page (touch-action: pan-y),
  // which cancels the pointer, so only a tap or a held drag throws.
  const at = (e) => { const r = touch.getBoundingClientRect(); return [e.clientX - r.left, e.clientY - r.top]; };
  touch.addEventListener('pointerdown', (e) => { const [x, y] = at(e); aim = { x0: x, y0: y, x1: x, y1: y }; });
  addEventListener('pointermove', (e) => {
    yawTarget = (e.clientX / innerWidth - 0.5) * 0.9;
    if (aim) { const [x, y] = at(e); aim.x1 = x; aim.y1 = y; }
  });
  addEventListener('pointerup', () => { if (aim) { throwBody(aim); aim = null; } });
  addEventListener('pointercancel', () => { aim = null; });

  function drawCloud() {
    cc.globalAlpha = 1;
    cc.fillStyle = '#0a0a0a'; cc.fillRect(0, 0, W, H);
    cc.fillStyle = '#ff2a14';
    for (const d of dust) {
      const [sx, sy] = project(d[0], d[1], d[2]);
      cc.globalAlpha = Math.max(0, 0.7 - d[4] / 1400);
      cc.fillRect(sx, sy, 1.3, 1.3);
    }
    for (const b of sys.bodies) {
      const r = 0.06 * Math.cbrt(b.mass) * sys.extent;
      for (const p of BALL) {
        const [sx, sy, f] = project(b.x + p[0] * r, b.y + p[1] * r, p[2] * r);
        cc.globalAlpha = Math.min(1, 0.5 + (f - 0.9) * 2.5);
        cc.fillRect(sx, sy, 1.4, 1.4);
      }
    }
    cc.globalAlpha = 1;
  }

  // The flash uses the same camera as the cloud, so every body and trail sits
  // exactly where it was a moment before. Drawn white; mix-blend-mode:
  // difference makes it black on paper and white on the letters.
  function drawInk() {
    ic.clearRect(0, 0, W, H);
    ic.strokeStyle = '#fff'; ic.lineWidth = 2; ic.lineCap = ic.lineJoin = 'round';
    for (const b of sys.bodies) {
      const t = b.trail; if (t.length < 4) continue;
      ic.beginPath();
      for (let i = 0; i < t.length; i += 2) {
        const [x, y] = project(t[i], t[i + 1], 0);
        i ? ic.lineTo(x, y) : ic.moveTo(x, y);
      }
      ic.stroke();
    }
    const last = sys.bodies.length - 1;
    sys.bodies.forEach((b, i) => {
      const [x, y, f] = project(b.x, b.y, 0);
      const r = Math.max(9, 0.06 * Math.cbrt(b.mass) * sys.extent * S * f);   // same size as the cloud sphere
      ic.fillStyle = i === last && last >= sys.preset.bodies.length ? '#00d5eb' : '#fff'; // newest reads as red
      ic.beginPath(); ic.arc(x, y, r, 0, 7); ic.fill();
    });
  }

  function frame(now) {
    if (visible && running) {
      for (let s = 0; s < STEPS_PER_FRAME; s++) stepSystem(sys.bodies, sys.G);
      sys.t += STEPS_PER_FRAME * DT;
      const g = () => (Math.random() + Math.random() + Math.random() - 1.5) * 0.012 * sys.extent;
      for (const b of sys.bodies) {
        for (let k = 0; k < 4; k++) dust.push([b.x + g(), b.y + g(), g(), (Math.random() - 0.5) * 0.0012, 0]);
        b.trail.push(b.x, b.y);
        if (b.trail.length > 1300) b.trail.splice(0, 2);
      }
      for (const d of dust) { d[2] += d[3]; d[4]++; }
      if (dust.length > 16000) dust.splice(0, dust.length - 16000);
    }
    if (visible) {
      yaw += (yawTarget - yaw) * 0.03;
      drawCloud();
      if (flashUntil && now < flashUntil + 800) drawInk();
      if (flashUntil && now > flashUntil && flash.classList.contains('on')) {
        flash.classList.remove('on'); stage.classList.remove('lit');
      }
      tc.clearRect(0, 0, W, H);
      if (aim) {
        tc.strokeStyle = '#ff2a14'; tc.fillStyle = '#ff2a14'; tc.lineWidth = 1.5;
        tc.setLineDash([5, 5]); tc.beginPath(); tc.moveTo(aim.x0, aim.y0); tc.lineTo(aim.x1, aim.y1); tc.stroke(); tc.setLineDash([]);
        tc.beginPath(); tc.arc(aim.x0, aim.y0, 4, 0, 7); tc.fill();
      }
      const err = Math.abs((energy(sys.bodies, sys.G) - sys.E0) / sys.E0);
      readout.textContent = `${sys.preset.name}  t ${sys.t.toFixed(2)}  energy error ${err.toExponential(1)}`;
    }
    requestAnimationFrame(frame);
  }

  PRESETS.forEach((p, i) => {
    const b = document.createElement('button');
    b.type = 'button'; b.textContent = p.name; if (!i) b.className = 'on';
    b.addEventListener('click', () => {
      load(i);
      presetBar.querySelectorAll('button').forEach((x) => x.classList.remove('on'));
      b.classList.add('on');
      hint.textContent = 'drag and let go to throw a body in';
      running = true;
    });
    presetBar.appendChild(b);
  });

  // Don't burn battery when the hero is scrolled away
  new IntersectionObserver((e) => { visible = e[0].isIntersecting; }, { threshold: 0.01 }).observe(stage);
  addEventListener('resize', resize);

  load(0);
  requestAnimationFrame(frame);
}
