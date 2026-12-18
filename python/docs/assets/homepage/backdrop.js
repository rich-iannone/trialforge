// The homepage hero's animated backdrop: a field of small swimmer plots, as in the README's hero.
// Each lane is a subject, drawn out from randomization as their time on study runs, with their
// visits, a progression and a death along it; when a subject's follow-up ends, the lane holds,
// fades, and a new subject is randomized into it. It's faint behind the name and tagline, paused
// out of view, and still with reduced motion.
(() => {
  "use strict";

  const hero = document.querySelector(".gd-hero");
  if (!hero) return;
  const canvas = document.createElement("canvas");
  canvas.id = "gdh-backdrop";
  canvas.setAttribute("aria-hidden", "true");
  const ctx = canvas.getContext("2d");
  if (!ctx) return;
  hero.prepend(canvas);

  const motion = window.matchMedia("(prefers-reduced-motion: reduce)");
  const root = document.documentElement;
  const isDark = () => root.classList.contains("quarto-dark") || document.body.classList.contains("quarto-dark");

  const rand = (lo, hi) => lo + Math.random() * (hi - lo);
  const exponential = (median) => (-Math.log(1 - Math.random()) * median) / Math.LN2;
  const clamp = (x, lo, hi) => Math.min(hi, Math.max(lo, x));
  const smooth = (lo, hi, x) => {
    const k = clamp((x - lo) / (hi - lo), 0, 1);
    return k * k * (3 - 2 * k);
  };

  // The canvas's size (in CSS pixels); the name and tagline's box in it, which is kept clear; and
  // the page's text over it (the lead, the calls to action, the numbers and the sidebar), kept
  // nearly so
  let W = 0;
  let H = 0;
  let dpr = 1;
  const focus = { left: 0, right: 0, top: 0, bottom: 0 };
  let texts = [];
  const TEXTS = ["#quarto-document-content > p:first-of-type", ".gdh-cta", ".gdh-stats", "#quarto-margin-sidebar"];

  // How much of a thing to draw at a point: less near the name and tagline, and over text
  const gap = (r, x, y) => Math.hypot(Math.max(r.left - x, 0, x - r.right), Math.max(r.top - y, 0, y - r.bottom));
  const clearing = (x, y, over = 0.3) => {
    let k = 0.08 + 0.92 * smooth(0, 120, gap(focus, x, y));
    for (const r of texts) k = Math.min(k, over + (1 - over) * smooth(0, 110, gap(r, x, y)));
    return k;
  };

  function layout() {
    const box = hero.getBoundingClientRect();
    const nav = document.getElementById("quarto-header");
    const navHeight = nav ? nav.offsetHeight : 0;
    const heroTop = box.top + window.scrollY;
    // From under the navbar to below the hero (where it fades out), across the page
    const top = navHeight - heroTop;
    const width = root.clientWidth;
    const height = Math.round(heroTop - navHeight + box.height + Math.min(340, window.innerHeight * 0.4));
    canvas.style.left = `${-box.left}px`;
    canvas.style.top = `${top}px`;
    canvas.style.width = `${width}px`;
    canvas.style.height = `${height}px`;

    const parts = Array.from(hero.querySelectorAll(".gd-hero-logo, .gd-hero-name, .gd-hero-tagline"))
      .map((el) => el.getBoundingClientRect())
      .filter((r) => r.width > 0 && r.height > 0);
    if (parts.length > 0) {
      focus.left = Math.min(...parts.map((r) => r.left));
      focus.right = Math.max(...parts.map((r) => r.right));
      focus.top = Math.min(...parts.map((r) => r.top)) - box.top - top;
      focus.bottom = Math.max(...parts.map((r) => r.bottom)) - box.top - top;
    } else {
      focus.left = width * 0.3;
      focus.right = width * 0.7;
      focus.top = height * 0.2;
      focus.bottom = height * 0.6;
    }
    texts = TEXTS.map((selector) => document.querySelector(selector))
      .filter((el) => el !== null)
      .map((el) => el.getBoundingClientRect())
      .filter((r) => r.width > 0 && r.height > 0)
      .map((r) => ({ left: r.left, right: r.right, top: r.top - box.top - top, bottom: r.bottom - box.top - top }));

    const ratio = Math.min(2, window.devicePixelRatio || 1);
    const resized = Math.abs(width - W) > W * 0.1 || Math.abs(height - H) > H * 0.1;
    if (width !== W || height !== H || ratio !== dpr) {
      W = width;
      H = height;
      dpr = ratio;
      canvas.width = Math.round(W * dpr);
      canvas.height = Math.round(H * dpr);
    }
    return resized;
  }

  /* ── The swimmer plots ─────────────────────────────────────────────────────────────────────── */

  // A plot's size, its lanes (one subject each) and their spacing; the months across a plot's
  // width, and how many go by in a second; the visit schedule; how long a finished lane holds and
  // fades, and the pause before the next subject is randomized into it
  const PW = 230;
  const PGAP = 40;
  const LANES = 9;
  const LH = 13;
  const PH = LANES * LH + 22;
  const MONTHS = 30;
  const SPEED = 2.4;
  const VISIT = 2;
  const HOLD = [2.5, 6];
  const FADE = 1.6;
  const PAUSE = [0.4, 2.2];

  let plots = [];

  // A subject: an arm, then progression, death and the end of follow-up drawn from the arm's
  // hazards (Drug A's longer), and a response at one of the first visits for some of those it's
  // confirmed for (still progression-free at the next)
  function subject(born) {
    const drug = Math.random() < 0.5;
    const pfs = exponential(drug ? 9 : 5.5);
    const os = pfs + exponential(drug ? 14 : 10);
    const follow = rand(4, MONTHS);
    const end = Math.min(os, follow);
    const response = VISIT * Math.ceil(rand(1, 3));
    return {
      drug,
      born,
      end,
      response: response + VISIT < Math.min(pfs, end) && Math.random() < (drug ? 0.7 : 0.4) ? response : null,
      progression: pfs < end ? pfs : null,
      death: os <= follow,
      hold: rand(...HOLD),
    };
  }

  // How long a lane lasts, from randomization to the end of its fade
  const lifetime = (s) => s.end / SPEED + s.hold + FADE;

  function init(t) {
    plots = [];
    const cols = Math.ceil(W / (PW + PGAP)) + 1;
    const rows = Math.ceil(H / (PH + PGAP)) + 1;
    // (The grid's columns are staggered, and it's centred on the page)
    const left = (W - (cols * (PW + PGAP) - PGAP)) / 2;
    for (let c = 0; c < cols; c++) {
      for (let r = 0; r < rows; r++) {
        const plot = {
          x: left + c * (PW + PGAP),
          y: r * (PH + PGAP) - (c % 2 ? PH / 2 : 0) + 10,
          lanes: [],
        };
        // (As if the study had been running: each lane partway through a subject's course)
        for (let k = 0; k < LANES; k++) {
          const s = subject(0);
          s.born = t - rand(0, lifetime(s) - FADE);
          plot.lanes.push(s);
        }
        plots.push(plot);
      }
    }
  }

  // How much of a lane shows: in at randomization, out at the end of its hold
  const presence = (s, t) => {
    const age = t - s.born;
    const done = s.end / SPEED + s.hold;
    if (age < 0 || age > done + FADE) return 0;
    return smooth(0, 0.4, age) * (1 - smooth(done, done + FADE, age));
  };

  function draw(t) {
    const dark = isDark();
    const ember = dark ? "255,138,80" : "224,83,31";
    const steel = dark ? "121,168,240" : "63,114,181";
    const amber = dark ? "255,190,90" : "232,148,12";
    const crimson = dark ? "255,111,158" : "200,35,90";
    const teal = dark ? "76,198,214" : "20,137,154";
    const axis = dark ? "230,232,236" : "40,44,52";

    for (const plot of plots) {
      if (plot.x > W || plot.x + PW < 0 || plot.y > H || plot.y + PH < 0) continue;
      const sx = (months) => plot.x + 6 + (clamp(months, 0, MONTHS) / MONTHS) * (PW - 12);
      const fade = clearing(plot.x + PW / 2, plot.y + PH / 2, 0.25);
      if (fade < 0.02) continue;

      // Lanes whose time is up go to new subjects, after a pause
      for (let k = 0; k < LANES; k++) {
        if (t - plot.lanes[k].born > lifetime(plot.lanes[k])) plot.lanes[k] = subject(t + rand(...PAUSE));
      }

      // The time axis: randomization, and a tick every six months
      const base = plot.y + LANES * LH + 8;
      ctx.strokeStyle = `rgba(${axis},${(dark ? 0.2 : 0.16) * fade})`;
      ctx.lineWidth = 1;
      ctx.beginPath();
      ctx.moveTo(sx(0), plot.y + 2);
      ctx.lineTo(sx(0), base);
      ctx.lineTo(sx(MONTHS), base);
      for (let m = 6; m <= MONTHS; m += 6) {
        ctx.moveTo(sx(m), base);
        ctx.lineTo(sx(m), base + 3);
      }
      ctx.stroke();

      for (let k = 0; k < LANES; k++) {
        const s = plot.lanes[k];
        const a = presence(s, t) * fade;
        if (a < 0.01) continue;
        const y = plot.y + 6 + k * LH;
        const now = Math.min(s.end, (t - s.born) * SPEED);
        const ink = s.drug ? ember : steel;

        // The lane, as far as the subject's time on study has run
        ctx.strokeStyle = `rgba(${ink},${(dark ? 0.55 : 0.45) * a})`;
        ctx.lineWidth = 3.2;
        ctx.lineCap = "round";
        ctx.beginPath();
        ctx.moveTo(sx(0), y);
        ctx.lineTo(sx(Math.max(now, 0.05)), y);
        ctx.stroke();

        // The visits it has reached
        ctx.fillStyle = dark ? `rgba(13,17,23,${0.9 * a})` : `rgba(255,255,255,${0.95 * a})`;
        for (let v = VISIT; v < now; v += VISIT) {
          ctx.beginPath();
          ctx.arc(sx(v), y, 1, 0, 2 * Math.PI);
          ctx.fill();
        }

        // A confirmed response (a ring), a progression (a diamond) and a death (a dot)
        if (s.response !== null && s.response <= now) {
          ctx.strokeStyle = `rgba(${teal},${(dark ? 0.75 : 0.65) * a})`;
          ctx.lineWidth = 1.3;
          ctx.beginPath();
          ctx.arc(sx(s.response), y - 0.2, 3.1, 0, 2 * Math.PI);
          ctx.stroke();
        }
        if (s.progression !== null && s.progression <= now) {
          const px = sx(s.progression);
          ctx.fillStyle = `rgba(${amber},${(dark ? 0.85 : 0.8) * a})`;
          ctx.beginPath();
          ctx.moveTo(px - 3.6, y);
          ctx.lineTo(px, y - 3.6);
          ctx.lineTo(px + 3.6, y);
          ctx.lineTo(px, y + 3.6);
          ctx.closePath();
          ctx.fill();
        }
        if (now >= s.end) {
          if (s.death) {
            ctx.fillStyle = `rgba(${crimson},${(dark ? 0.8 : 0.7) * a})`;
            ctx.beginPath();
            ctx.arc(sx(s.end) + 1.5, y, 2.8, 0, 2 * Math.PI);
            ctx.fill();
          } else {
            // (Censored: a short tick at the end of follow-up)
            ctx.strokeStyle = `rgba(${axis},${(dark ? 0.45 : 0.35) * a})`;
            ctx.lineWidth = 1.2;
            ctx.beginPath();
            ctx.moveTo(sx(s.end) + 3, y - 3.5);
            ctx.lineTo(sx(s.end) + 3, y + 3.5);
            ctx.stroke();
          }
        }
      }
    }
  }

  /* ── Running it ────────────────────────────────────────────────────────────────────────────── */

  let t = 0;
  let last = 0;
  let frame = 0;
  let inView = true;
  let ready = false;

  function paint() {
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.clearRect(0, 0, W, H);
    draw(t);
  }

  const running = () => inView && !motion.matches && !document.hidden;

  function tick(now) {
    frame = 0;
    const dt = last ? Math.min(0.05, (now - last) / 1000) : 0;
    last = now;
    t += dt;
    paint();
    if (running()) frame = requestAnimationFrame(tick);
  }

  function start() {
    if (!ready) return;
    if (running()) {
      if (frame === 0) {
        last = 0;
        frame = requestAnimationFrame(tick);
      }
    } else {
      // (Still: one frame, as it is)
      if (frame !== 0) cancelAnimationFrame(frame);
      frame = 0;
      paint();
    }
  }

  let pending = 0;
  function refit() {
    cancelAnimationFrame(pending);
    pending = requestAnimationFrame(() => {
      if (layout() || !ready) init(t);
      ready = true;
      canvas.classList.add("gdh-on");
      start();
    });
  }

  t = 20;
  refit();
  if ("ResizeObserver" in window) new ResizeObserver(refit).observe(hero);
  window.addEventListener("resize", refit);
  motion.addEventListener("change", start);
  document.addEventListener("visibilitychange", start);
  if ("IntersectionObserver" in window) {
    new IntersectionObserver((entries) => {
      inView = entries[entries.length - 1].isIntersecting;
      start();
    }).observe(canvas);
  }
  // (A theme's toggle: redrawn at once, if it's still)
  new MutationObserver(() => {
    if (!running()) paint();
  }).observe(root, { attributes: true, attributeFilter: ["class", "data-bs-theme"] });
})();
