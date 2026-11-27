/* CRC UMAP padded viewport v1 */
(function (root) {
  "use strict";
  if (root.CRC_UMAP_VIEWPORT?.version === 1) return;

  function computeViewport(width, height, grid) {
    if (width < 100 || height < 90) return null;
    const left = 46, right = 16, top = 12, bottom = 41;
    const availableWidth = width - left - right, availableHeight = height - top - bottom;
    const [dataXMin, dataXMax] = grid.x_range, [dataYMin, dataYMax] = grid.y_range;
    const dx = dataXMax - dataXMin, dy = dataYMax - dataYMin;
    // A single scale preserves angles. The pixel minimum also protects very narrow axes.
    const fraction = 0.06, minPadPx = 5;
    const scale = Math.min(availableWidth / (dx * (1 + 2 * fraction)),
      availableHeight / (dy * (1 + 2 * fraction)),
      (availableWidth - 2 * minPadPx) / dx, (availableHeight - 2 * minPadPx) / dy);
    const dataWidth = dx * scale, dataHeight = dy * scale;
    const padX = Math.max(dataWidth * fraction, minPadPx);
    const padY = Math.max(dataHeight * fraction, minPadPx);
    const w = dataWidth + 2 * padX, h = dataHeight + 2 * padY;
    const x0 = left + (availableWidth - w) / 2, y0 = top + (availableHeight - h) / 2;
    return {
      x0, y0, w, h, scale,
      xMin: dataXMin - padX / scale, xMax: dataXMax + padX / scale,
      yMin: dataYMin - padY / scale, yMax: dataYMax + padY / scale,
      dataLeft: x0 + padX, dataTop: y0 + padY, dataWidth, dataHeight
    };
  }

  function makeTicks(min, max, desired) {
    const approximate = (max - min) / desired;
    const magnitude = 10 ** Math.floor(Math.log10(approximate));
    const step = [1, 2, 5, 10].find(v => v * magnitude >= approximate) * magnitude;
    const start = Math.ceil(min / step), end = Math.floor(max / step), values = [];
    for (let i = 0; i <= end - start && i <= desired + 1; i++) {
      values.push(Number(((start + i) * step).toPrecision(10)));
    }
    return values;
  }

  function paintAxes(ctx, viewport, rx, ry) {
    const {x0, y0, w, h, scale, xMin, xMax, yMin, yMax} = viewport;
    const bottom = y0 + h;
    ctx.save();
    ctx.setTransform(rx, 0, 0, ry, 0, 0);
    ctx.lineWidth = 0.8;
    ctx.strokeStyle = "#97a39d";
    ctx.fillStyle = "#475d53";
    ctx.font = "11px system-ui, sans-serif";
    ctx.beginPath();
    ctx.moveTo(x0, y0);
    ctx.lineTo(x0, bottom);
    ctx.lineTo(x0 + w, bottom);
    ctx.textAlign = "center";
    for (const value of makeTicks(xMin, xMax, Math.max(2, Math.min(6, Math.floor(w / 62))))) {
      const x = x0 + (value - xMin) * scale;
      ctx.moveTo(x, bottom);
      ctx.lineTo(x, bottom + 3);
      ctx.fillText(String(value), x, bottom + 16);
    }
    ctx.textAlign = "right";
    for (const value of makeTicks(yMin, yMax, Math.max(2, Math.min(6, Math.floor(h / 48))))) {
      const y = y0 + (yMax - value) * scale;
      ctx.moveTo(x0, y);
      ctx.lineTo(x0 - 3, y);
      ctx.fillText(String(value), x0 - 6, y + 4);
    }
    ctx.stroke();
    ctx.textAlign = "center";
    ctx.fillText(root.AtlasI18n?.t("UMAP 1") || "UMAP 1", x0 + w / 2, bottom + 32);
    ctx.translate(Math.max(10, x0 - 35), y0 + h / 2);
    ctx.rotate(-Math.PI / 2);
    ctx.fillText(root.AtlasI18n?.t("UMAP 2") || "UMAP 2", 0, 0);
    ctx.restore();
  }

  root.CRC_UMAP_VIEWPORT = {version: 1, layout: computeViewport, ticks: makeTicks, drawAxes: paintAxes};
})(typeof window === "undefined" ? globalThis : window);
/* End CRC UMAP padded viewport v1 */
/* Offline renderer. The original grid owns filters and exact legend counts. */
(function (root) {
  "use strict";
  const dimensions = ["major", "detail", "model", "tissue", "cohort"];
  const decoded = new WeakMap();
  const layouts = new WeakMap();
  const tr=key=>root.AtlasI18n?.t(key) ?? key;
  const same = (a, b) => Array.isArray(a) && a.length === b.length && a.every((v, i) => v === b[i]);

  function checkData(raw, grid) {
    const previous = decoded.get(raw);
    if (previous && previous.grid === grid) {
      if (previous.error) throw previous.error;
      return previous.points;
    }
    try {
      const n = grid.included_n;
      if (raw.version !== 1 || raw.species !== grid.species ||
          ["included_n", "atlas_n", "input_n"].some(k => raw[k] !== grid[k]) ||
          !["x_range", "y_range", "grid"].every(k => same(raw[k], grid[k])) ||
          !dimensions.every(k => same(raw.dims?.[k], grid.dims[k]))) {
        throw Error("Point coordinates use a different atlas version or different labels.");
      }
      let hash = 2166136261;
      for (const bucket of grid.buckets) {
        for (const v of bucket) hash = Math.imul((hash ^ v) >>> 0, 16777619) >>> 0;
      }
      if (hash.toString(16).padStart(8, "0") !== raw.bucket_hash) throw Error("Point coordinates use a different group order.");
      if (typeof raw.xy !== "string" || raw.xy.length !== Math.ceil(n * 8 / 3) * 4) throw Error("Incomplete coordinate data.");
      let bytes;
      if (typeof Uint8Array.fromBase64 === "function") {
        bytes = Uint8Array.fromBase64(raw.xy);
      } else {
        const text = root.atob(raw.xy);
        bytes = new Uint8Array(text.length);
        for (let i = 0; i < text.length; i++) bytes[i] = text.charCodeAt(i);
      }
      if (bytes.length !== n * 8) throw Error("The coordinate count differs from the atlas total.");
      const nativeLittleEndian = new Uint8Array(new Uint16Array([1]).buffer)[0] === 1;
      let points;
      if (nativeLittleEndian) {
        points = new Float32Array(bytes.buffer, bytes.byteOffset, n * 2);
      } else {
        const source = new DataView(bytes.buffer, bytes.byteOffset, bytes.byteLength);
        points = Float32Array.from({length: n * 2}, (_, i) => source.getFloat32(i * 4, true));
      }
      const [xmin, xmax] = grid.x_range, [ymin, ymax] = grid.y_range;
      const ex = Math.max(1, Math.abs(xmin), Math.abs(xmax)) * 1e-6;
      const ey = Math.max(1, Math.abs(ymin), Math.abs(ymax)) * 1e-6;
      const binX = (xmax - xmin) / grid.grid[0], binY = (ymax - ymin) / grid.grid[1];
      let index = 0;
      for (const b of grid.buckets) {
        const x0 = xmin + b[0] * binX, y0 = ymin + b[1] * binY;
        const end = index + b[7] * 2;
        while (index < end) {
          const x = points[index++], y = points[index++];
          if (!(x >= x0 - ex && x <= x0 + binX + ex && y >= y0 - ey && y <= y0 + binY + ey)) {
            throw Error("Coordinates are missing or out of order for this atlas.");
          }
        }
      }
      decoded.set(raw, {grid, points});
      return points;
    } catch (error) {
      decoded.set(raw, {grid, error});
      throw error;
    }
  }

  function ticks(min, max, desired) {
    return root.CRC_UMAP_VIEWPORT.ticks(min, max, desired);
  }

  function layout(canvas, grid, points) {
    const box = canvas.getBoundingClientRect();
    const width = Math.max(1, Math.round(box.width)), height = Math.max(1, Math.round(box.height));
    if (width < 100 || height < 90) return null;
    const dpr = Math.min(root.devicePixelRatio || 1, 2, Math.sqrt(2000000 / (width * height)));
    const pw = Math.round(width * dpr), ph = Math.round(height * dpr);
    const old = layouts.get(points);
    if (old && old.pw === pw && old.ph === ph && old.width === width && old.height === height) return old;
    const rx = pw / width, ry = ph / height;
    const viewport = root.CRC_UMAP_VIEWPORT.layout(width, height, grid);
    const {x0, y0, w, h, scale, xMin: xmin, yMax: ymax} = viewport;
    const n = grid.included_n;
    const position = new Int32Array(n), phase = new Uint8Array(n);
    const radius = Math.max(0.48, Math.min(1.35, 0.65 * Math.sqrt(w * h / n))) * Math.min(rx, ry);
    // A 16x16 subpixel antialias kernel for circular glyphs, unrelated to the scientific grid.
    const stamps = [];
    for (let sy = 0; sy < 16; ++sy) {
      for (let sx = 0; sx < 16; ++sx) {
        const fx = (sx + 0.5) / 16, fy = (sy + 0.5) / 16;
        const stamp = [];
        for (let j = Math.ceil(fy - radius - 0.5); j <= fy + radius + 0.5; ++j) {
          for (let i = Math.ceil(fx - radius - 0.5); i <= fx + radius + 0.5; ++i) {
            const weight = Math.min(1, radius + 0.5 - Math.hypot(i - fx, j - fy));
            if (weight > 0) stamp.push(j * pw + i, weight);
          }
        }
        stamps.push(stamp);
      }
    }
    for (let i = 0; i < n; ++i) {
      const x = (x0 + (points[2 * i] - xmin) * scale) * rx - 0.5;
      const y = (y0 + (ymax - points[2 * i + 1]) * scale) * ry - 0.5;
      const ix = Math.floor(x), iy = Math.floor(y);
      position[i] = iy * pw + ix;
      phase[i] = (Math.floor((y - iy) * 16) << 4) + Math.floor((x - ix) * 16);
    }
    const state = {...viewport, pw, ph, width, height, rx, ry, position, phase, stamps, background: null};
    layouts.set(points, state);
    return state;
  }

  function background(s) {
    if (s.background) return s.background;
    const weight = new Float32Array(s.pw * s.ph);
    for (let k = 0; k < s.position.length; ++k) {
      const start = s.position[k], stamp = s.stamps[s.phase[k]];
      for (let j = 0; j < stamp.length; j += 2) weight[start + stamp[j]] += stamp[j + 1];
    }
    s.background = weight;
    return weight;
  }

  function paint(canvas, view, result, filters, shade, palette, points) {
    const d = view.d, s = layout(canvas, d, points);
    if (!s) return;
    const ctx = canvas.getContext("2d");
    if (!ctx) throw Error("This browser does not support Canvas 2D.");
    const active = dimensions.map(k => filters[k] === "*" ? null : Number(filters[k]));
    const filtered = active.some(v => v !== null);
    const size = s.pw * s.ph;
    const coverage = new Float32Array(size), red = new Float32Array(size), green = new Float32Array(size), blue = new Float32Array(size);
    const colors = new Map();
    for (const [id, info] of result.categories) {
      const hex = parseInt(palette[info.palette % palette.length].slice(1), 16);
      colors.set(id, [(hex >>> 16) & 255, (hex >>> 8) & 255, hex & 255]);
    }
    const counts = new Map();
    let first = 0, selected = 0;
    for (const b of d.buckets) {
      const det = (b[2] + 1) * view.mult + b[3] + 1;
      const match = (active[0] === null || active[0] === b[2]) &&
        (active[1] === null || active[1] === det) && (active[2] === null || active[2] === b[4]) &&
        (active[3] === null || active[3] === b[5]) && (active[4] === null || active[4] === b[6]);
      const end = first + b[7];
      if (match) {
        const id = shade === "detail" ? det : b[2], rgb = colors.get(id);
        if (!rgb) throw Error("Invalid color index for selected cells.");
        counts.set(id, (counts.get(id) || 0) + b[7]); selected += b[7];
        for (let i = first; i < end; ++i) {
          const start = s.position[i], stamp = s.stamps[s.phase[i]];
          for (let j = 0; j < stamp.length; j += 2) {
            const at = start + stamp[j], v = stamp[j + 1];
            coverage[at] += v; red[at] += v * rgb[0]; green[at] += v * rgb[1]; blue[at] += v * rgb[2];
          }
        }
      }
      first = end;
    }
    if (selected !== result.n || first !== d.included_n || counts.size !== result.counts.size ||
        [...counts].some(([id, v]) => result.counts.get(id) !== v)) throw Error("Point counts differ from the current legend.");
    const bg = filtered ? background(s) : null;
    const frame = ctx.createImageData(s.pw, s.ph), pixels = frame.data;
    // Compute coverage-weighted colors so overlapping cell types have no arbitrary drawing priority.
    for (let p = 0, i = 0; p < size; ++p, i += 4) {
      const weight = coverage[p], base = bg && bg[p] ? 0.55 * (1 - Math.exp(-bg[p])) : 0;
      const r = 255 - 99 * base, g = 255 - 90 * base, b = 255 - 94 * base;
      const alpha = weight ? 1 - Math.exp(-1.45 * weight) : 0;
      const weightedAlpha = weight ? alpha / weight : 0;
      pixels[i] = r * (1 - alpha) + red[p] * weightedAlpha;
      pixels[i + 1] = g * (1 - alpha) + green[p] * weightedAlpha;
      pixels[i + 2] = b * (1 - alpha) + blue[p] * weightedAlpha;
      pixels[i + 3] = 255;
    }
    if (canvas.width !== s.pw) canvas.width = s.pw;
    if (canvas.height !== s.ph) canvas.height = s.ph;
    ctx.putImageData(frame, 0, 0);
    drawAxes(ctx, s, d);
  }

  function drawAxes(ctx, s, d) {
    root.CRC_UMAP_VIEWPORT.drawAxes(ctx, s, s.rx, s.ry);
  }

  function draw({canvas, view, result, filters, shade, palette}) {
    const caption = canvas.ownerDocument?.getElementById("caption");

    const raw = root.CRC_UMAP_POINTS?.[view.d.species];
    let issue = "Per-cell coordinates are unavailable.";
    if (raw) {
      try {
        paint(canvas, view, result, filters, shade, palette, checkData(raw, view.d));
        if (caption) caption.textContent = tr("Each point is a cell at its frozen UMAP coordinates. Overlapping points may blend. Light gray shows the full atlas context. Color shows cells matching the filters.");
        canvas.setAttribute("aria-label", tr("Per-cell UMAP scatter plot"));
        return true;
      } catch (error) { issue = error.message || "Could not verify per-cell coordinates."; }
    }
    if (caption) caption.textContent = [tr(issue),tr("Showing the aggregated grid."),tr(caption.dataset.atlasFallbackText || "")].join(" ");
    canvas.setAttribute("aria-label", tr("Aggregated UMAP grid"));
    return false;
  }

  root.CRC_UMAP_POINT_VIEW = {draw, checkData, layout, background, drawAxes};
  if (typeof module === "object" && module.exports) module.exports = {draw, checkData, ticks};
})(typeof window === "undefined" ? globalThis : window);
