// Canvas genome viewer. Data is fetched from the local server per visible region, so
// the browser never holds the whole alignment: per-base counts + reads at high zoom,
// binned depth when zoomed out.
(function (root) {
  "use strict";

  const COLORS = { A: "#4ade80", C: "#60a5fa", G: "#fb923c", T: "#f87171", N: "#94a3b8" };
  const BASES = "ACGT";
  const FONT = "11px ui-monospace, SFMono-Regular, Menlo, monospace";
  const DETAIL_MAX = 10000; // must match DETAIL_MAX in engine.py
  const MAX_VISIBLE_READS = 4000;

  function niceMax(v) {
    if (v <= 5) return 5;
    const p = Math.pow(10, Math.floor(Math.log10(v)));
    for (const m of [1, 2, 5, 10]) if (v <= m * p) return m * p;
    return v;
  }

  function parseCigar(s) {
    const out = [];
    const re = /(\d+)([MIDNSHP=X])/g;
    let m;
    while ((m = re.exec(s))) {
      if (m[2] === "H" || m[2] === "P") continue;
      out.push([m[2] === "=" || m[2] === "X" ? "M" : m[2], Number(m[1])]);
    }
    return out;
  }

  const sameRead = (a, b) => !!a && !!b && a.name === b.name && a.pos === b.pos && a.rev === b.rev;

  // fetchRegion(ci, start, end, mode, bins) -> Promise of server data
  function Viewer(container, onChange, onSelect) {
    this.container = container;
    this.onChange = onChange || function () {};
    this.onSelect = onSelect || function () {};
    this.canvas = document.createElement("canvas");
    this.canvas.className = "viewer-canvas";
    this.tip = document.createElement("div");
    this.tip.className = "viewer-tip";
    this.tip.hidden = true;
    container.append(this.canvas, this.tip);
    this.ctx = this.canvas.getContext("2d");
    this.src = null;
    this.ci = 0;
    this.start = 0;
    this.end = 1;
    this.win = null;
    this.winId = 0;
    this.token = 0;
    this.timer = 0;
    this.loading = false;
    this.error = null;
    this.mark = null;
    this.selectedRead = null;
    this.hits = [];
    this.geom = null;
    this.layoutCache = null;
    this.raf = 0;
    this.bind();
    new ResizeObserver(() => this.schedule()).observe(container);
  }

  Viewer.prototype.setSource = function (src) {
    this.src = src;
    this.win = null;
    this.mark = null;
    this.selectedRead = null;
    this.token++;
    this.setContig(0);
  };

  Viewer.prototype.setContig = function (ci) {
    this.ci = ci;
    this.win = null;
    this.layoutCache = null;
    this.setRegion(0, this.src.contigs[ci].len);
  };

  Viewer.prototype.setRegion = function (start, end) {
    const len = this.src.contigs[this.ci].len;
    const span = Math.max(20, Math.min(len, end - start));
    start = Math.max(0, Math.min(len - span, start));
    this.start = start;
    this.end = start + span;
    this.ensureData();
    this.schedule();
    this.onChange(this.ci, Math.floor(this.start) + 1, Math.ceil(this.end));
  };

  Viewer.prototype.zoom = function (factor, frac) {
    if (frac === undefined) frac = 0.5;
    const span = this.end - this.start;
    const anchor = this.start + span * frac;
    const ns = span * factor;
    this.setRegion(anchor - ns * frac, anchor + ns * (1 - frac));
  };

  Viewer.prototype.goTo = function (pos, span) {
    span = span || 100;
    this.setRegion(pos - span / 2, pos + span / 2);
  };

  Viewer.prototype.setMark = function (start, len) {
    this.mark = start === null ? null : { start, len };
    this.schedule();
  };

  Viewer.prototype.schedule = function () {
    if (this.raf) return;
    this.raf = requestAnimationFrame(() => {
      this.raf = 0;
      this.render();
    });
  };

  // Decide whether the cached window covers the view; if not, fetch a larger one.
  Viewer.prototype.ensureData = function () {
    const span = this.end - this.start;
    const need = span <= DETAIL_MAX ? "bases" : "bins";
    const w = this.win;
    const plotW = (this.geom && this.geom.plotW) || 1000;
    // A window that had too many reads to send must be refetched once the view narrows.
    const stale = w && w.mode === "bases" && w.tooMany && w.end - w.start > 2.5 * span;
    const ok =
      w && !stale && w.ci === this.ci && w.mode === need && w.start <= this.start && w.end >= this.end &&
      (need === "bases" || w.binSize <= Math.max(1, Math.ceil((span / plotW) * 2)));
    if (ok) return;
    clearTimeout(this.timer);
    this.timer = setTimeout(() => this.load(need), 120);
  };

  Viewer.prototype.load = async function (need) {
    const len = this.src.contigs[this.ci].len;
    const span = this.end - this.start;
    const pad = span / 2;
    let a = Math.max(0, Math.floor(this.start - pad));
    let b = Math.min(len, Math.ceil(this.end + pad));
    if (need === "bins" && span >= len * 0.5) {
      a = 0;
      b = len;
    }
    const token = ++this.token;
    this.loading = true;
    this.error = null;
    this.schedule();
    try {
      const d = await this.src.fetchRegion(this.ci, a, b, need);
      if (token !== this.token) return;
      if (d.reads) for (const r of d.reads) r.cigar = parseCigar(r.cigar);
      d.id = ++this.winId;
      this.win = d;
      this.layoutCache = null;
    } catch (e) {
      if (token !== this.token) return;
      this.error = e.message;
    }
    this.loading = false;
    this.schedule();
  };

  Viewer.prototype.bind = function () {
    const c = this.canvas;
    let drag = null;
    let down = null;
    c.addEventListener("wheel", (e) => {
      if (!this.src) return;
      e.preventDefault();
      const r = c.getBoundingClientRect();
      if (e.shiftKey || Math.abs(e.deltaX) > Math.abs(e.deltaY)) {
        const d = ((e.deltaX || e.deltaY) / r.width) * (this.end - this.start);
        this.setRegion(this.start + d, this.end + d);
      } else this.zoom(e.deltaY > 0 ? 1.25 : 0.8, (e.clientX - r.left) / r.width);
    }, { passive: false });
    c.addEventListener("click", (e) => {
      if (!this.src || !down || Math.hypot(e.clientX - down.x, e.clientY - down.y) > 4) return;
      const r = c.getBoundingClientRect();
      const x = e.clientX - r.left;
      const y = e.clientY - r.top;
      const g = this.geom;
      if (!g || x < g.left || x > g.left + g.plotW) return;
      const p = Math.floor(this.start + ((x - g.left) / g.plotW) * (this.end - this.start));
      let read = null;
      for (let i = this.hits.length - 1; i >= 0; i--) {
        const h = this.hits[i];
        if (h.read && x >= h.x && x <= h.x + h.w && y >= h.y && y <= h.y + h.h) {
          read = h.read;
          break;
        }
      }
      this.selectedRead = read;
      this.onSelect(this.ci, p, read);
      this.schedule();
    });
    c.addEventListener("mousedown", (e) => {
      down = { x: e.clientX, y: e.clientY };
      drag = { x: e.clientX, start: this.start, end: this.end };
      c.classList.add("dragging");
    });
    window.addEventListener("mouseup", () => {
      drag = null;
      c.classList.remove("dragging");
    });
    window.addEventListener("mousemove", (e) => {
      if (!drag || !this.src) return;
      const r = c.getBoundingClientRect();
      const d = ((drag.x - e.clientX) / r.width) * (drag.end - drag.start);
      this.setRegion(drag.start + d, drag.end + d);
    });
    c.addEventListener("mousemove", (e) => {
      if (drag) return this.hideTip();
      const r = c.getBoundingClientRect();
      const x = e.clientX - r.left;
      const y = e.clientY - r.top;
      for (let i = this.hits.length - 1; i >= 0; i--) {
        const h = this.hits[i];
        if (x >= h.x && x <= h.x + h.w && y >= h.y && y <= h.y + h.h) {
          this.tip.hidden = false;
          this.tip.innerHTML = h.html;
          const tw = this.tip.offsetWidth;
          this.tip.style.left = Math.max(4, Math.min(x + 14, r.width - tw - 4)) + "px";
          this.tip.style.top = y + 14 + "px";
          return;
        }
      }
      this.hideTip();
    });
    c.addEventListener("mouseleave", () => this.hideTip());
  };

  Viewer.prototype.hideTip = function () {
    this.tip.hidden = true;
  };

  // Pack the visible reads of the current window into rows.
  Viewer.prototype.layout = function () {
    const w = this.win;
    const key = w.id + ":" + Math.floor(this.start) + ":" + Math.ceil(this.end);
    if (this.layoutCache && this.layoutCache.key === key) return this.layoutCache;
    const vis = w.reads.filter((r) => r.end > this.start && r.pos < this.end);
    const res = { key, total: vis.length, rows: null };
    if (vis.length <= MAX_VISIBLE_READS) {
      vis.sort((a, b) => a.pos - b.pos);
      const rowEnds = [];
      const rows = [];
      for (const r of vis) {
        let k = 0;
        while (k < rowEnds.length && rowEnds[k] > r.pos + 1) k++;
        if (k === rowEnds.length) {
          rowEnds.push(0);
          rows.push([]);
        }
        rowEnds[k] = r.end;
        rows[k].push(r);
      }
      res.rows = rows;
    }
    this.layoutCache = res;
    return res;
  };

  Viewer.prototype.render = function () {
    if (!this.src) return;
    const W = Math.max(300, this.container.clientWidth);
    const dpr = window.devicePixelRatio || 1;
    const covH = 130;
    const rulerH = 34;
    const varH = 34;
    const refH = 24;
    const readsTop = rulerH + covH + varH + refH + 14;
    const rowH = 10;
    const readsMaxH = 340;
    const H = readsTop + readsMaxH + 8;
    this.canvas.style.height = H + "px";
    this.canvas.width = Math.round(W * dpr);
    this.canvas.height = Math.round(H * dpr);
    const ctx = this.ctx;
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.clearRect(0, 0, W, H);
    this.hits = [];

    const c = this.src.contigs[this.ci];
    const P = this.src.params;
    const w = this.win && this.win.ci === this.ci ? this.win : null;
    const s = this.start;
    const e = this.end;
    const span = e - s;
    const left = 44;
    const plotW = W - left - 8;
    const px = (p) => left + ((p - s) / span) * plotW;
    const pxPerBase = plotW / span;
    this.geom = { left, plotW };

    ctx.font = FONT;
    ctx.textBaseline = "middle";

    // Ruler
    ctx.fillStyle = "#94a3b8";
    ctx.strokeStyle = "#334155";
    const stepTarget = span / (plotW / 90);
    const pow = Math.pow(10, Math.floor(Math.log10(stepTarget)));
    const step = [1, 2, 5, 10].map((m) => m * pow).find((v) => v >= stepTarget) || pow * 10;
    ctx.textAlign = "center";
    for (let p = Math.ceil(s / step) * step; p <= e; p += step) {
      const x = px(p);
      ctx.beginPath();
      ctx.moveTo(x, rulerH - 8);
      ctx.lineTo(x, rulerH - 2);
      ctx.stroke();
      ctx.fillText(Math.round(p).toLocaleString(), x, rulerH - 18);
    }
    ctx.textAlign = "left";
    ctx.fillStyle = "#e2e8f0";
    ctx.fillText(c.name, left, 8);
    if (this.loading || this.error) {
      ctx.textAlign = "right";
      ctx.fillStyle = this.error ? "#f87171" : "#94a3b8";
      ctx.fillText(this.error ? "Eroare: " + this.error : "Se încarcă...", left + plotW, 8);
      ctx.textAlign = "left";
    }

    // Coverage
    const covTop = rulerH;
    const bottom = covTop + covH - 6;
    const i0 = Math.max(0, Math.floor(s));
    const i1 = Math.min(c.len, Math.ceil(e));
    const nCols = Math.max(1, Math.floor(plotW));
    const baseMode = w && w.mode === "bases";
    const baseBars = baseMode && pxPerBase >= 2;
    const depthAt = (p) => {
      const o = 5 * (p - w.start);
      return w.counts[o] + w.counts[o + 1] + w.counts[o + 2] + w.counts[o + 3] + w.counts[o + 4];
    };
    const depth = new Float32Array(nCols);
    let maxD = 1;
    if (w) {
      if (baseBars) {
        for (let p = Math.max(i0, w.start); p < Math.min(i1, w.end); p++) maxD = Math.max(maxD, depthAt(p));
      } else if (baseMode) {
        const cnt = new Float32Array(nCols);
        for (let p = Math.max(i0, w.start); p < Math.min(i1, w.end); p++) {
          const col = Math.min(nCols - 1, Math.floor(((p - s) / span) * plotW));
          if (col < 0) continue;
          depth[col] += depthAt(p);
          cnt[col]++;
        }
        for (let k = 0; k < nCols; k++) {
          if (cnt[k]) depth[k] /= cnt[k];
          maxD = Math.max(maxD, depth[k]);
        }
      } else {
        for (let k = 0; k < nCols; k++) {
          const p = s + ((k + 0.5) / nCols) * span;
          const bi = Math.floor((p - w.start) / w.binSize);
          if (bi >= 0 && bi < w.depth.length) {
            depth[k] = w.depth[bi];
            maxD = Math.max(maxD, depth[k]);
          }
        }
      }
    }
    const top = niceMax(maxD);
    const yOf = (d) => bottom - (d / top) * (covH - 14);
    ctx.fillStyle = "#0b1220";
    ctx.fillRect(left, covTop, plotW, covH - 4);
    ctx.strokeStyle = "#1e293b";
    ctx.fillStyle = "#64748b";
    ctx.textAlign = "right";
    for (let t = 0; t <= 4; t++) {
      const d = (top * t) / 4;
      const y = yOf(d);
      ctx.beginPath();
      ctx.moveTo(left, y);
      ctx.lineTo(left + plotW, y);
      ctx.stroke();
      ctx.fillText(Math.round(d), left - 6, y);
    }
    if (w && baseBars) {
      const bw = Math.max(1, pxPerBase - (pxPerBase > 6 ? 1 : 0));
      for (let p = Math.max(i0, w.start); p < Math.min(i1, w.end); p++) {
        const d = depthAt(p);
        if (!d) continue;
        const x = px(p);
        const o = 5 * (p - w.start);
        const counts = [w.counts[o], w.counts[o + 1], w.counts[o + 2], w.counts[o + 3]];
        const del = w.counts[o + 4];
        const rb = w.ref[p - w.refStart] || "N";
        const alt = BASES.includes(rb) ? d - counts[BASES.indexOf(rb)] : d;
        const y = yOf(d);
        if (alt / d < 0.2) {
          ctx.fillStyle = "#475569";
          ctx.fillRect(x, y, bw, bottom - y);
        } else {
          let yy = bottom;
          const parts = counts.map((n, b) => [BASES[b], n]);
          parts.push(["-", del]);
          for (const [b, n] of parts) {
            if (!n) continue;
            const h = (n / d) * (bottom - y);
            ctx.fillStyle = b === "-" ? "#e2e8f0" : COLORS[b];
            ctx.fillRect(x, yy - h, bw, h);
            yy -= h;
          }
        }
        this.hits.push({
          x, y: covTop, w: Math.max(bw, 2), h: covH,
          html: `<b>${c.name}:${p + 1}</b><br>Ref ${rb} &middot; adâncime ${d}<br>` +
            BASES.split("").map((b, k) => `<span style="color:${COLORS[b]}">${b}</span> ${counts[k]}`).join(" &nbsp;") +
            (del ? `<br>del ${del}` : ""),
        });
      }
    } else if (w) {
      ctx.beginPath();
      ctx.moveTo(left, bottom);
      for (let k = 0; k < nCols; k++) ctx.lineTo(left + k, yOf(depth[k]));
      ctx.lineTo(left + nCols, bottom);
      ctx.closePath();
      ctx.fillStyle = "rgba(59,130,246,.55)";
      ctx.fill();
      ctx.strokeStyle = "#60a5fa";
      ctx.beginPath();
      for (let k = 0; k < nCols; k++) {
        if (k === 0) ctx.moveTo(left, yOf(depth[k]));
        else ctx.lineTo(left + k, yOf(depth[k]));
      }
      ctx.stroke();
      const group = Math.max(1, Math.floor(nCols / 200));
      for (let k = 0; k < nCols; k += group) {
        let m = 0;
        for (let t = k; t < Math.min(nCols, k + group); t++) m = Math.max(m, depth[t]);
        this.hits.push({
          x: left + k, y: covTop, w: group, h: covH,
          html: `<b>${c.name}:${Math.round(s + (k / nCols) * span).toLocaleString()}</b><br>adâncime ~${Math.round(m)}`,
        });
      }
    }
    ctx.fillStyle = "#64748b";
    ctx.textAlign = "left";
    ctx.fillText("Acoperire", left + 6, covTop + 10);

    // Variants
    const varTop = covTop + covH;
    ctx.fillStyle = "#64748b";
    ctx.fillText("Variante", left + 6, varTop + 8);
    for (const r of this.src.records) {
      if (r.chrom !== c.name) continue;
      const p0 = r.pos - 1;
      const p1 = p0 + Math.max(r.ref.length, r.alt.length);
      if (p1 < s || p0 > e) continue;
      const x = px(p0);
      const vw = Math.max(5, (p1 - p0) * pxPerBase);
      ctx.fillStyle = r.type === "SNP" ? "#f43f5e" : r.type === "INS" ? "#a855f7" : r.type === "DEL" ? "#f59e0b" : "#ec4899";
      ctx.beginPath();
      ctx.roundRect(x, varTop + 14, vw, 14, 3);
      ctx.fill();
      this.hits.push({
        x, y: varTop + 10, w: vw, h: 22,
        html: `<b>${r.type}</b> ${c.name}:${r.pos}<br>${r.ref} &rarr; ${r.alt}<br>DP ${r.dp} &middot; AF ${r.af.toFixed(2)} &middot; QUAL ${r.qual}`,
      });
    }

    // Reference
    const refTop = varTop + varH;
    ctx.fillStyle = "#64748b";
    ctx.textAlign = "left";
    ctx.fillText("Referință", left + 6, refTop + 2);
    if (baseMode && pxPerBase >= 1) {
      ctx.textAlign = "center";
      for (let p = Math.max(i0, w.refStart); p < Math.min(i1, w.refStart + w.ref.length); p++) {
        const b = w.ref[p - w.refStart];
        const x = px(p);
        ctx.fillStyle = COLORS[b] || COLORS.N;
        if (pxPerBase >= 9) ctx.fillText(b, x + pxPerBase / 2, refTop + 14);
        else ctx.fillRect(x, refTop + 8, Math.max(1, pxPerBase), 8);
      }
    } else {
      ctx.fillStyle = "#334155";
      ctx.fillRect(left, refTop + 11, plotW, 2);
    }

    // Reads
    ctx.textAlign = "left";
    ctx.fillStyle = "#0b1220";
    ctx.fillRect(left, readsTop, plotW, readsMaxH);
    const message = (t) => {
      ctx.fillStyle = "#94a3b8";
      ctx.textAlign = "center";
      ctx.fillText(t, left + plotW / 2, readsTop + 40);
      this.drawMark(ctx, px, covTop, H, pxPerBase, s, e);
    };
    if (!w || !baseMode) {
      ctx.fillStyle = "#64748b";
      ctx.fillText("Citiri", left, readsTop - 8);
      return message(span > DETAIL_MAX ? `Mărește (sub ${DETAIL_MAX.toLocaleString()} bp) pentru a vedea citirile` : "Se încarcă...");
    }
    if (w.tooMany || !w.reads) {
      ctx.fillStyle = "#64748b";
      ctx.fillText("Citiri: foarte multe în fereastră", left, readsTop - 8);
      return message("Prea multe citiri în fereastră — mărește (zoom) pentru a le vedea");
    }
    const lay = this.layout();
    ctx.fillStyle = "#64748b";
    ctx.fillText(`Citiri în fereastră: ${lay.total.toLocaleString()}`, left, readsTop - 8);
    if (!lay.rows) return message("Prea multe citiri în fereastră — mărește (zoom) pentru a le vedea");

    const refAt = (p) => w.ref[p - w.refStart];
    const maxRows = Math.floor((readsMaxH - 4) / rowH);
    const showBases = pxPerBase >= 3;
    const letters = pxPerBase >= 8;
    ctx.save();
    ctx.beginPath();
    ctx.rect(left, readsTop, plotW, readsMaxH);
    ctx.clip();
    lay.rows.slice(0, maxRows).forEach((row, ri) => {
      const y = readsTop + 3 + ri * rowH;
      for (const r of row) {
        const alpha = r.mapq < P.min_mapq ? 0.3 : 1;
        const x0 = px(r.pos);
        const x1 = px(r.end);
        ctx.globalAlpha = alpha;
        let rp = r.pos;
        let qp = 0;
        for (const [op, len] of r.cigar) {
          if (op === "M") {
            ctx.fillStyle = r.rev ? "#64748b" : "#475569";
            ctx.fillRect(px(rp), y, Math.max(1, len * pxPerBase), rowH - 2);
            if (showBases) {
              const a = Math.max(0, Math.floor(s) - rp);
              const b = Math.min(len, Math.ceil(e) - rp);
              for (let t = a; t < b; t++) {
                const base = r.seq[qp + t];
                const rb = refAt(rp + t);
                if (rb === undefined || base === rb) continue;
                const lowQ = r.qual.charCodeAt(qp + t) - 33 < P.min_baseq;
                ctx.globalAlpha = alpha * (lowQ ? 0.4 : 1);
                ctx.fillStyle = COLORS[base] || COLORS.N;
                ctx.fillRect(px(rp + t), y, Math.max(1, pxPerBase), rowH - 2);
                if (letters) {
                  ctx.fillStyle = "#0f172a";
                  ctx.textAlign = "center";
                  ctx.fillText(base, px(rp + t) + pxPerBase / 2, y + rowH / 2 - 1);
                }
                ctx.globalAlpha = alpha;
              }
            }
            rp += len;
            qp += len;
          } else if (op === "D" || op === "N") {
            ctx.fillStyle = "#f59e0b";
            ctx.fillRect(px(rp), y + rowH / 2 - 2, Math.max(1, len * pxPerBase), 2);
            rp += len;
          } else if (op === "I") {
            ctx.fillStyle = "#a855f7";
            ctx.fillRect(px(rp) - 1, y - 1, 3, rowH);
            qp += len;
          } else qp += len;
        }
        ctx.globalAlpha = 1;
        if (sameRead(r, this.selectedRead)) {
          ctx.strokeStyle = "#facc15";
          ctx.lineWidth = 1.5;
          ctx.strokeRect(x0 - 0.5, y - 1, Math.max(2, x1 - x0) + 1, rowH);
          ctx.lineWidth = 1;
        }
        this.hits.push({
          x: x0, y, w: Math.max(2, x1 - x0), h: rowH - 2, read: r,
          html: `<b>${r.name}</b><br>${c.name}:${r.pos + 1}-${r.end} (${r.rev ? "−" : "+"})<br>MAPQ ${r.mapq} &middot; CIGAR ${r.cigar.map(([o, l]) => l + o).join("")}`,
        });
      }
    });
    ctx.restore();
    if (lay.rows.length > maxRows) {
      ctx.fillStyle = "#94a3b8";
      ctx.textAlign = "right";
      ctx.fillText(`+${lay.rows.length - maxRows} rânduri ascunse`, left + plotW - 6, readsTop + readsMaxH - 8);
    }
    this.drawMark(ctx, px, covTop, H, pxPerBase, s, e);
  };

  Viewer.prototype.drawMark = function (ctx, px, top, H, pxPerBase, s, e) {
    const m = this.mark;
    if (!m || m.start + m.len < s || m.start > e) return;
    const x = px(m.start);
    const mw = Math.max(3, m.len * pxPerBase);
    ctx.fillStyle = "rgba(250,204,21,.14)";
    ctx.fillRect(x, top, mw, H - top);
    ctx.strokeStyle = "rgba(250,204,21,.8)";
    ctx.strokeRect(x + 0.5, top + 0.5, mw - 1, H - top - 1);
  };

  root.Viewer = Viewer;
  root.parseCigar = parseCigar;
})(typeof self !== "undefined" ? self : this);
