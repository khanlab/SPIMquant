// Segmentation QC report of one subject (segqc_subject.py writes the data).
(() => {
  const data = JSON.parse(document.getElementById('segqc-data').textContent);
  const app = document.getElementById('app');
  const tip = document.getElementById('tip');
  const SVG = 'http://www.w3.org/2000/svg';
  const MIP = -1;

  const state = {
    stain: 0, analysis: 0,
    plane: 0, slice: Math.floor(data.overview.planes[0].positions.length / 2),
    channel: null, overlay: null, markers: null, atlas: true, opacity: 0.7,
    cropChannel: null, z: null, masks: new Set(), objs: new Set(),
    colorBy: 'method', seeds: false, minVol: 0,
  };

  const el = (tag, attrs = {}, ...kids) => {
    const e = document.createElement(tag);
    for (const [k, v] of Object.entries(attrs)) {
      if (k === 'class') e.className = v;
      else if (k === 'text') e.textContent = v;
      else if (k.startsWith('on')) e.addEventListener(k.slice(2), v);
      else if (v !== null && v !== undefined && v !== false) e.setAttribute(k, v === true ? '' : v);
    }
    for (const kid of kids.flat()) if (kid !== null && kid !== undefined) e.append(kid);
    return e;
  };
  const sv = (tag, attrs = {}) => {
    const e = document.createElementNS(SVG, tag);
    for (const [k, v] of Object.entries(attrs)) e.setAttribute(k, v);
    return e;
  };
  const fmt = (v, digits = 3) => {
    if (v === null || v === undefined || Number.isNaN(v)) return '–';
    const a = Math.abs(v);
    if (a !== 0 && (a >= 1e5 || a < 1e-2)) return v.toExponential(2);
    return Number(v.toPrecision(digits)).toLocaleString();
  };
  const stain = () => data.stains[state.stain];
  const analysis = () => stain().analyses[state.analysis];
  const objsOf = (s) => s.analyses.flatMap((a) => a.objs.map((o) => ({ ...o, desc: a.desc, maskColor: a.color })));
  const objByKey = (key) => objsOf(stain()).find((o) => o.key === key);

  function segButtons(container, items, current, onPick) {
    container.replaceChildren(...items.map((label, i) => el('button', {
      type: 'button', 'aria-pressed': String(i === current), text: label,
      onclick: () => onPick(i),
    })));
    container.hidden = items.length < 2;
  }

  function showTip(evt, lines) {
    tip.replaceChildren(...lines.map((l, i) => (i === 0 ? el('b', { text: l }) : el('div', { text: l }))));
    tip.hidden = false;
    const pad = 14;
    const r = tip.getBoundingClientRect();
    let x = evt.clientX + pad, y = evt.clientY + pad;
    if (x + r.width > innerWidth - 8) x = evt.clientX - r.width - pad;
    if (y + r.height > innerHeight - 8) y = evt.clientY - r.height - pad;
    tip.style.left = `${x}px`; tip.style.top = `${y}px`;
  }
  const hideTip = () => { tip.hidden = true; };

  // a colour for an object's volume: viridis-like ramp over log10 volume
  const RAMP = ['#440154', '#3b528b', '#21918c', '#5ec962', '#fde725'];
  function sizeColor(vol, lo, hi) {
    const t = Math.min(1, Math.max(0, (Math.log10(Math.max(vol, 1e-6)) - lo) / Math.max(hi - lo, 1e-6)));
    return RAMP[Math.min(RAMP.length - 1, Math.round(t * (RAMP.length - 1)))];
  }

  // ---------- defaults when the stain or mask method changes ----------
  function resetForAnalysis() {
    const s = stain();
    const a = analysis();
    state.masks = new Set([a.desc]);
    state.objs = new Set(a.objs.map((o) => o.key));
    state.overlay = `ff:${s.name}:${a.desc}`;
    state.markers = a.objs.length ? a.objs[0].key : null;
    if (!data.channels.includes(state.channel)) state.channel = null;
  }
  function resetForStain() {
    const s = stain();
    state.analysis = 0;
    state.channel = data.channels.includes(s.name) ? s.name : data.channels[0];
    state.cropChannel = state.channel;
    const n = s.crops.length ? s.crops[0].z.length : 1;
    state.z = Math.floor(n / 2);
    resetForAnalysis();
  }

  // ---------- summary ----------
  function summaryCard() {
    const s = stain();
    const card = el('section', { class: 'card' });
    card.append(el('div', { class: 'card-head' }, el('h2', { text: 'Summary' }),
      el('span', { class: 'sub', text: `${s.name}: every mask method and object method` })));
    const head = el('tr', {}, el('th', { scope: 'col', text: 'Mask · objects' }),
      ...data.maskMetrics.map((m) => el('th', { scope: 'col', title: m[4], text: m[2] ? `${m[1]} (${m[2]})` : m[1] })),
      ...data.objectMetrics.map((m) => el('th', { scope: 'col', title: m[4], text: m[2] ? `${m[1]} (${m[2]})` : m[1] })));
    const rows = [];
    s.analyses.forEach((a) => {
      const objs = a.objs.length ? a.objs : [null];
      objs.forEach((o) => {
        rows.push(el('tr', {},
          el('th', { scope: 'row' }, el('span', { class: 'key' }, el('i', { class: 'sq', style: `color:${a.color}` }),
            `${a.desc}`), o ? el('span', { class: 'key', style: 'margin-left:8px' }, el('i', { style: `color:${o.color}` }), o.obj) : ' · no objects'),
          el('td', { class: 'num', text: fmt(a.fieldfrac_pct) }),
          ...data.objectMetrics.map((m) => el('td', { class: 'num', text: o ? fmt(o.metrics[m[0]]) : '–' }))));
      });
    });
    card.append(el('div', { class: 'table-wrap' }, el('table', {}, el('thead', {}, head), el('tbody', {}, rows))));
    const objs = objsOf(s);
    if (objs.length) {
      const split = el('div', { class: 'split', style: 'margin-top:14px' });
      const left = el('div', {}, el('h3', { text: 'Object volume (fraction of objects)' }),
        volumeHistogram(objs.map((o) => ({ counts: o.volumeHist, color: o.color, label: `${o.desc} · ${o.obj}`, dash: o.desc !== s.analyses[0].desc }))),
        el('div', { class: 'keys' }, objs.map((o) => el('span', { class: 'key' }, el('i', { style: `color:${o.color}` }), `${o.desc} · ${o.obj}`))));
      const right = el('div', { class: 'hists' });
      objs.forEach((o) => Object.entries(o.extraHists).forEach(([name, h]) => {
        right.append(el('div', { class: 'small' }, el('h3', { text: `${o.obj} ${name}` }),
          valueHistogram(h, o.color)));
      }));
      split.append(left, right);
      card.append(split);
    }
    card.append(el('p', { class: 'hint', text: 'Volumes are of the objects in the object tables; diameters are of the sphere of the same volume. ' +
      'Tiny objects (one or two voxels) point at noise or over-splitting; a large share of the volume in the largest 1% points at fused objects. ' +
      'Compare the object methods on the crops below.' }));
    return card;
  }

  function axes(svg, w, h, m, xTicks) {
    svg.append(sv('line', { class: 'axis', x1: m.l, x2: w - m.r, y1: h - m.b, y2: h - m.b }));
    xTicks.forEach(([x, label]) => {
      svg.append(sv('line', { class: 'axis', x1: x, x2: x, y1: h - m.b, y2: h - m.b + 4 }));
      const t = sv('text', { x, y: h - m.b + 16, 'text-anchor': 'middle' });
      t.textContent = label;
      svg.append(t);
    });
  }

  function volumeHistogram(series, opts = {}) {
    const edges = data.volumeEdges;
    const w = 520, h = opts.height || 190, m = { l: 8, r: 8, t: 8, b: 24 };
    const svg = sv('svg', { class: 'hist', viewBox: `0 0 ${w} ${h}`, preserveAspectRatio: 'none', role: 'img',
      'aria-label': 'Histogram of log object volume' });
    const fracs = series.map((s) => { const n = s.counts.reduce((a, b) => a + b, 0) || 1; return s.counts.map((c) => c / n); });
    // x range: where any series has objects
    let lo = edges.length - 1, hi = 0;
    series.forEach((s) => s.counts.forEach((c, i) => { if (c > 0) { lo = Math.min(lo, i); hi = Math.max(hi, i + 1); } }));
    if (lo >= hi) { lo = 0; hi = edges.length - 1; }
    lo = Math.max(0, lo - 2); hi = Math.min(edges.length - 1, hi + 2);
    const ymax = Math.max(1e-9, ...fracs.flatMap((f, k) => (series[k].dim ? [] : f.slice(lo, hi))));
    const X = (e) => m.l + ((e - edges[lo]) / (edges[hi] - edges[lo])) * (w - m.l - m.r);
    const Y = (f) => h - m.b - (Math.min(f, ymax) / ymax) * (h - m.t - m.b);
    const ticks = [];
    for (let p = Math.ceil(edges[lo]); p <= Math.floor(edges[hi]); p += 1) ticks.push([X(p), `10${'⁰¹²³⁴⁵⁶⁷'[p] || (p < 0 ? '⁻¹' : '')}`]);
    axes(svg, w, h, m, ticks);
    const label = sv('text', { x: m.l, y: m.t + 10, 'text-anchor': 'start' });
    label.textContent = 'object volume, µm³';
    svg.append(label);
    series.forEach((s, k) => {
      let d = '';
      for (let i = lo; i < hi; i += 1) {
        const y = Y(fracs[k][i]);
        d += `${i === lo ? 'M' : 'L'}${X(edges[i]).toFixed(1)},${y.toFixed(1)}H${X(edges[i + 1]).toFixed(1)}`;
      }
      if (!s.dim) svg.append(sv('path', { class: 'area', d: `${d}V${h - m.b}H${X(edges[lo])}Z`, fill: s.color }));
      const path = sv('path', { class: `line${s.dim ? ' dim' : ''}${s.cur ? ' cur' : ''}`, d, stroke: s.color });
      if (s.dash) path.setAttribute('stroke-dasharray', '5 3');
      if (s.label) { const t = sv('title', {}); t.textContent = s.label; path.append(t); }
      svg.append(path);
    });
    return svg;
  }

  function valueHistogram(hgram, color) {
    const w = 260, h = 120, m = { l: 6, r: 6, t: 6, b: 22 };
    const svg = sv('svg', { class: 'hist', viewBox: `0 0 ${w} ${h}`, preserveAspectRatio: 'none' });
    const { edges, counts } = hgram;
    const ymax = Math.max(1, ...counts);
    const X = (e) => m.l + ((e - edges[0]) / (edges[edges.length - 1] - edges[0] || 1)) * (w - m.l - m.r);
    const Y = (c) => h - m.b - (c / ymax) * (h - m.t - m.b);
    axes(svg, w, h, m, [[X(edges[0]), fmt(edges[0])], [X(edges[edges.length - 1]), fmt(edges[edges.length - 1])]]);
    let d = '';
    counts.forEach((c, i) => { d += `${i ? 'L' : 'M'}${X(edges[i]).toFixed(1)},${Y(c).toFixed(1)}H${X(edges[i + 1]).toFixed(1)}`; });
    svg.append(sv('path', { class: 'area', d: `${d}V${h - m.b}H${X(edges[0])}Z`, fill: color }));
    svg.append(sv('path', { class: 'line', d, stroke: color }));
    return svg;
  }

  // ---------- overview ----------
  function overviewCard() {
    const s = stain();
    const ov = data.overview;
    const card = el('section', { class: 'card' });
    card.append(el('div', { class: 'card-head' }, el('h2', { text: 'Overview' }),
      el('span', { class: 'sub', text: 'Subject space, registration level' })));
    const planeSeg = el('div', { class: 'seg', role: 'group', 'aria-label': 'Plane' });
    const chanSel = el('select', { 'aria-label': 'Channel' }, data.channels.map((c) => el('option', { value: c, text: c })));
    chanSel.value = state.channel;
    const overlaySel = el('select', { 'aria-label': 'Overlay' }, el('option', { value: '', text: 'No overlay' }));
    s.analyses.forEach((a) => {
      overlaySel.append(el('option', { value: `ff:${s.name}:${a.desc}`, text: `Field fraction · ${a.desc}` }));
      a.objs.forEach((o) => {
        overlaySel.append(el('option', { value: `dens:${o.key}`, text: `Object density · ${a.desc} · ${o.obj}` }));
        overlaySel.append(el('option', { value: `size:${o.key}`, text: `Mean object volume · ${a.desc} · ${o.obj}` }));
      });
    });
    overlaySel.value = state.overlay || '';
    const markSel = el('select', { 'aria-label': 'Object markers' }, el('option', { value: '', text: 'No markers' }),
      objsOf(s).map((o) => el('option', { value: o.key, text: `Objects · ${o.desc} · ${o.obj}` })));
    markSel.value = state.markers || '';
    const atlas = el('input', { type: 'checkbox', checked: state.atlas });
    const opacity = el('input', { type: 'range', min: 0, max: 1, step: 0.05, value: state.opacity, 'aria-label': 'Overlay opacity' });
    const slider = el('input', { type: 'range', min: 0, max: ov.planes[0].positions.length - 1, step: 1, value: state.slice, 'aria-label': 'Slice' });
    const pos = el('output');
    card.append(el('div', { class: 'toolbar' }, planeSeg,
      el('label', { class: 'ctl' }, 'Channel', chanSel),
      el('label', { class: 'ctl' }, overlaySel),
      el('label', { class: 'ctl' }, markSel),
      el('label', { class: 'check' }, atlas, 'Atlas outlines'),
      el('label', { class: 'ctl' }, 'Opacity', opacity),
      el('label', { class: 'ctl' }, 'Slice', slider, pos)));
    const stack = el('div', { class: 'stack' });
    const base = el('img', { alt: '' });
    const over = el('img', { class: 'ol', alt: '' });
    const atl = el('img', { class: 'ol', alt: '' });
    const marks = sv('svg', { class: 'marks' });
    const cap = el('span', { class: 'cap' });
    const note = el('span', { class: 'note' });
    stack.append(base, over, atl, marks, cap, note);
    const legend = el('div', { class: 'legend' });
    card.append(el('div', { class: 'viewer' }, stack, legend));
    card.append(el('p', { class: 'hint', text: 'Markers are the objects whose centres are within half a voxel of the slice, drawn at their equivalent radius ' +
      `(at most ${fmt(2500)} per slice; a random subset beyond). Where objects are dense, use the object density and the crops below instead.` }));

    function render() {
      const p = ov.planes[state.plane];
      const i = state.slice;
      segButtons(planeSeg, ov.planes.map((q) => q.name), state.plane, (k) => { state.plane = k; render(); });
      pos.textContent = p.positions[i];
      stack.style.aspectRatio = p.aspect;
      base.src = ov.channels[state.channel][state.plane][i];
      base.alt = `${state.channel}, ${p.name}, ${p.positions[i]}`;
      cap.textContent = `${p.name} ${p.positions[i]}`;
      const o = state.overlay ? ov.overlays[state.overlay] : null;
      over.hidden = !o;
      if (o) { over.src = o.slices[state.plane][i]; over.style.opacity = state.opacity; }
      atl.hidden = !state.atlas;
      if (state.atlas) atl.src = ov.atlas[state.plane][i];
      legend.replaceChildren();
      if (o) {
        legend.append(el('span', { text: o.label }), el('span', { text: fmt(o.legend[0]) }),
          el('span', { class: `bar ${o.cmap}` }), el('span', { text: `${fmt(o.legend[1])} ${o.unit}${o.log ? ' (log)' : ''}` }));
      }
      marks.replaceChildren();
      note.hidden = true;
      if (state.markers && ov.markers[state.markers]) {
        const info = objByKey(state.markers);
        const sl = ov.markers[state.markers][state.plane][i];
        marks.setAttribute('viewBox', `0 0 ${p.size[0]} ${p.size[1]}`);
        marks.setAttribute('preserveAspectRatio', 'none');
        sl.xyrrv.forEach(([x, y, rx, ry, v]) => {
          const c = sv('ellipse', { cx: x, cy: y, rx: Math.max(rx, 0.6), ry: Math.max(ry, 0.6), stroke: info.color, class: 'hit' });
          c.addEventListener('mousemove', (e) => showTip(e, [`${info.obj} object`, `volume ${fmt(v)} µm³`]));
          c.addEventListener('mouseleave', hideTip);
          marks.append(c);
        });
        legend.append(el('span', { class: 'key' }, el('i', { style: `color:${info.color}` }), `${info.desc} · ${info.obj}`));
        note.hidden = false;
        note.textContent = sl.total > sl.xyrrv.length ? `${fmt(sl.xyrrv.length)} of ${fmt(sl.total)} objects` : `${fmt(sl.total)} objects`;
      }
    }
    chanSel.addEventListener('change', () => { state.channel = chanSel.value; render(); });
    overlaySel.addEventListener('change', () => { state.overlay = overlaySel.value || null; render(); });
    markSel.addEventListener('change', () => { state.markers = markSel.value || null; render(); });
    atlas.addEventListener('change', () => { state.atlas = atlas.checked; render(); });
    opacity.addEventListener('input', () => { state.opacity = Number(opacity.value); render(); });
    slider.addEventListener('input', () => { state.slice = Number(slider.value); render(); });
    render();
    return card;
  }

  // ---------- crops ----------
  function cropsCard() {
    const s = stain();
    const card = el('section', { class: 'card' });
    card.append(el('div', { class: 'card-head' }, el('h2', { text: 'Objects at full resolution' }),
      el('span', { class: 'sub', text: s.crops.length ? `${s.crops.length} crops at the segmentation level` : 'no objects to place crops at' })));
    if (!s.crops.length) return card;
    const c0 = s.crops[0];
    const nz = c0.z.length;
    const chanSel = el('select', { 'aria-label': 'Crop channel' }, data.channels.map((c) => el('option', { value: c, text: c })));
    chanSel.value = state.cropChannel;
    const zSlider = el('input', { type: 'range', min: 0, max: nz, step: 1, value: state.z === MIP ? nz : state.z, 'aria-label': 'Slice in the crop' });
    const zOut = el('output');
    const maskBoxes = s.analyses.map((a) => {
      const box = el('input', { type: 'checkbox', checked: state.masks.has(a.desc) });
      box.addEventListener('change', () => { if (box.checked) state.masks.add(a.desc); else state.masks.delete(a.desc); renderAll(); });
      return el('label', { class: 'check' }, box, el('span', { class: 'key' }, el('i', { class: 'sq', style: `color:${a.color}` }), `mask ${a.desc}`));
    });
    const objBoxes = objsOf(s).map((o) => {
      const box = el('input', { type: 'checkbox', checked: state.objs.has(o.key) });
      box.addEventListener('change', () => { if (box.checked) state.objs.add(o.key); else state.objs.delete(o.key); renderAll(); });
      return el('label', { class: 'check' }, box, el('span', { class: 'key' }, el('i', { style: `color:${o.color}` }), `${o.obj}${s.analyses.length > 1 ? ` (${o.desc})` : ''}`));
    });
    const colorSeg = el('div', { class: 'seg', role: 'group', 'aria-label': 'Colour objects by' });
    const seeds = el('input', { type: 'checkbox', checked: state.seeds });
    const hasSeeds = objsOf(s).some((o) => o.hasSeeds);
    const minVol = el('input', { type: 'range', min: -1, max: 5, step: 0.1, value: state.minVol ? Math.log10(state.minVol) : -1, 'aria-label': 'Smallest object volume shown' });
    const minOut = el('output');
    card.append(el('div', { class: 'toolbar' },
      el('label', { class: 'ctl' }, 'Channel', chanSel),
      el('label', { class: 'ctl' }, 'Slice', zSlider, zOut),
      ...maskBoxes, ...objBoxes,
      el('span', { class: 'ctl' }, 'Colour', colorSeg),
      hasSeeds ? el('label', { class: 'check' }, seeds, 'Watershed seeds') : null,
      el('label', { class: 'ctl' }, 'Hide below', minVol, minOut)));
    const grid = el('div', { class: 'crops' });
    card.append(grid);
    const keyRow = el('div', { class: 'legend' });
    card.append(keyRow);
    card.append(el('p', { class: 'hint', text: 'Each object is drawn as a circle where the sphere of its volume, centred on its centroid, cuts the slice ' +
      '(dashed in the maximum projection, at full radius). The circle is the sphere of the same volume, not the object\'s shape: an object stretched along z ' +
      '(by the point spread function) reaches slices where its circle is not drawn. Objects of different methods that are counted once by one and several times by the other show what is split or fused. ' +
      'Each crop has its own display range per channel. Click a crop to enlarge it; the inset shows where it is in its slice.' }));

    // volume range for colouring by size
    const allVols = s.crops.flatMap((c) => Object.values(c.objects).flatMap((e) => e.rows.map((r) => r[4]))).filter((v) => v > 0);
    const logs = allVols.map((v) => Math.log10(v)).sort((a, b) => a - b);
    const vlo = logs.length ? logs[Math.floor(logs.length * 0.02)] : 0;
    const vhi = logs.length ? logs[Math.floor(logs.length * 0.98)] : 1;

    const tiles = s.crops.map((c, k) => {
      const tile = el('div', { class: 'crop' });
      const stack = el('div', { class: 'stack', style: `--ar:${(c.size[0] * c.px_um[0]) / (c.size[1] * c.px_um[1])}` });
      const base = el('img', { alt: '' });
      const masks = s.analyses.map(() => el('img', { class: 'ol', alt: '' }));
      const marks = sv('svg', { class: 'marks', viewBox: `0 0 ${c.size[0]} ${c.size[1]}`, preserveAspectRatio: 'none' });
      const cap = el('span', { class: 'cap' });
      const scalebar = el('span', { class: 'tag' });
      stack.append(base, ...masks, marks, cap, scalebar);
      stack.addEventListener('click', () => { tile.classList.toggle('wide'); });
      const loc = el('div', { class: 'loc', style: `aspect-ratio:${c.locator.size[0]} / ${c.locator.size[1]}` },
        el('img', { src: c.locator.uri, alt: 'Where the crop is in its slice' }));
      const lsvg = sv('svg', { viewBox: `0 0 ${c.locator.size[0]} ${c.locator.size[1]}`, preserveAspectRatio: 'none' });
      const [bx, by, bw, bh] = c.locator.box;
      lsvg.append(sv('rect', { class: 'box', x: bx, y: by, width: Math.max(bw, 2), height: Math.max(bh, 2), fill: 'none', stroke: '#ff4d4f', 'stroke-width': 2, 'vector-effect': 'non-scaling-stroke' }));
      loc.append(lsvg);
      const counts = el('div', { class: 'counts' });
      tile.append(stack, el('div', { class: 'meta' }, el('div', { class: 'txt' },
        el('b', { text: `${k + 1}. ${c.region}` }),
        el('span', { text: `(${c.pos.map((v) => v.toFixed(2)).join(', ')}) mm` }),
        el('div', { class: 'tags' }, el('span', { class: 'reason', text: { largest: 'large object', dense: 'dense', random: 'random object' }[c.reason] || c.reason }),
          counts)), loc));
      grid.append(tile);
      const widthUm = c.size[0] * c.px_um[0];
      scalebar.textContent = `${fmt(widthUm, 3)} µm wide`;
      return { c, base, masks, marks, cap, counts };
    });

    function renderTile(t) {
      const { c } = t;
      const zi = state.z === MIP ? c.z.length : state.z;
      t.base.src = c.channels[state.cropChannel][zi];
      t.base.alt = `${state.cropChannel} crop`;
      s.analyses.forEach((a, i) => {
        const on = state.masks.has(a.desc) && c.masks[a.desc];
        t.masks[i].hidden = !on;
        if (on) t.masks[i].src = c.masks[a.desc][zi];
      });
      t.cap.textContent = state.z === MIP ? `max over ${fmt((c.z[c.z.length - 1] - c.z[0] + 1) * c.dz_um)} µm` : `z ${c.z[zi]} (${fmt((c.z[zi] - c.z[Math.floor(c.z.length / 2)]) * c.dz_um)} µm)`;
      t.marks.replaceChildren();
      t.counts.replaceChildren();
      const zPlane = state.z === MIP ? null : c.z[zi];
      for (const o of objsOf(s)) {
        const entry = c.objects[o.key];
        if (!entry) continue;
        let shown = 0;
        const on = state.objs.has(o.key);
        entry.rows.forEach((row, ri) => {
          const [x, y, z, rUm, vol, nvox, ...extra] = row;
          if (vol < state.minVol) return;
          let rr = rUm;
          if (zPlane !== null) {
            const dz = (z - zPlane) * c.dz_um;
            if (Math.abs(dz) >= rUm) return;
            rr = Math.sqrt(rUm * rUm - dz * dz);
          }
          if (x + rr / c.px_um[0] < 0 || x - rr / c.px_um[0] > c.size[0] || y + rr / c.px_um[1] < 0 || y - rr / c.px_um[1] > c.size[1]) return;
          shown += 1;
          if (!on) return;
          const color = state.colorBy === 'size' ? sizeColor(vol, vlo, vhi) : o.color;
          const e = sv('ellipse', { cx: x, cy: y, rx: Math.max(rr / c.px_um[0], 0.5), ry: Math.max(rr / c.px_um[1], 0.5), stroke: color, class: 'hit' });
          if (zPlane === null) e.setAttribute('stroke-dasharray', '3 2');
          e.addEventListener('mousemove', (evt) => showTip(evt, [
            `${o.obj} object (${o.desc})`,
            `volume ${fmt(vol)} µm³ · ${fmt(nvox)} voxels`,
            `diameter ${fmt(2 * rUm)} µm`,
            `centre z ${fmt(z, 4)}${zPlane !== null ? ` (${fmt((z - zPlane) * c.dz_um)} µm from slice)` : ''}`,
            ...o.extras.map((name, j) => `${name} ${fmt(extra[j])}`),
          ]));
          e.addEventListener('mouseleave', hideTip);
          t.marks.append(e);
          if (state.seeds && entry.seeds) {
            const [sx, sy] = entry.seeds[ri];
            const d = 2.5;
            t.marks.append(sv('path', { class: 'seed', d: `M${sx - d},${sy}H${sx + d}M${sx},${sy - d}V${sy + d}`, stroke: color }));
          }
        });
        t.counts.append(el('span', { style: on ? '' : 'opacity:0.55' }, el('b', { style: `color:${o.color}`, text: fmt(shown) }), ` ${o.obj}`));
      }
    }
    function renderAll() {
      zOut.textContent = state.z === MIP ? 'max' : `${state.z + 1}/${nz}`;
      minOut.textContent = state.minVol ? `${fmt(state.minVol)} µm³` : 'none';
      segButtons(colorSeg, ['Method', 'Volume'], state.colorBy === 'size' ? 1 : 0, (i) => { state.colorBy = i ? 'size' : 'method'; renderAll(); });
      colorSeg.hidden = false;
      keyRow.replaceChildren();
      if (state.colorBy === 'size') {
        keyRow.append(el('span', { text: `${fmt(10 ** vlo)} µm³` }), el('span', { class: 'bar viridis' }), el('span', { text: `${fmt(10 ** vhi)} µm³` }));
      }
      tiles.forEach(renderTile);
    }
    chanSel.addEventListener('change', () => { state.cropChannel = chanSel.value; renderAll(); });
    zSlider.addEventListener('input', () => { const v = Number(zSlider.value); state.z = v === nz ? MIP : v; renderAll(); });
    seeds.addEventListener('change', () => { state.seeds = seeds.checked; renderAll(); });
    minVol.addEventListener('input', () => { const v = Number(minVol.value); state.minVol = v <= -1 ? 0 : 10 ** v; renderAll(); });
    renderAll();
    return card;
  }

  function render() {
    const s = stain();
    segButtons(document.getElementById('stains'), data.stains.map((x) => x.name), state.stain, (i) => { state.stain = i; resetForStain(); render(); });
    segButtons(document.getElementById('analyses'), s.analyses.map((a) => a.desc), state.analysis, (i) => { state.analysis = i; resetForAnalysis(); render(); });
    app.replaceChildren(summaryCard(), overviewCard(), cropsCard());
  }

  document.addEventListener('keydown', (e) => {
    if (['INPUT', 'SELECT', 'TEXTAREA'].includes(e.target.tagName) && e.target.type !== 'range') return;
    if (e.key === 'Escape') hideTip();
  });
  if (!data.stains.length) {
    app.append(el('p', { class: 'hint', text: 'No segmented stains.' }));
    return;
  }
  resetForStain();
  render();
})();
