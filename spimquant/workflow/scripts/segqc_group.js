// Group segmentation QC page (segqc_group.py writes the data).
(() => {
  const data = JSON.parse(document.getElementById('segqc-group-data').textContent);
  const app = document.getElementById('app');
  const tip = document.getElementById('tip');
  const SVG = 'http://www.w3.org/2000/svg';
  const PALETTE = ['#0b6e8f', '#d0632b', '#6a51a3', '#2e8b57', '#b8336a', '#8c6d1f'];
  const state = { analysis: 0, subject: 0, sort: null, desc: false };
  const n = data.subjects.length;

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
  function showTip(evt, text) {
    tip.textContent = text;
    tip.hidden = false;
    tip.style.left = `${Math.min(evt.clientX + 14, innerWidth - 260)}px`;
    tip.style.top = `${evt.clientY + 14}px`;
  }
  const hideTip = () => { tip.hidden = true; };

  // colour of each subject: by the first --groupqc_group_by column
  const groupKey = data.groupBy[0];
  const groups = groupKey ? [...new Set(data.subjects.map((s) => s.covariates[groupKey]).filter(Boolean))] : [];
  const colorOf = (i) => {
    const g = groupKey ? data.subjects[i].covariates[groupKey] : null;
    return g ? PALETTE[groups.indexOf(g) % PALETTE.length] : 'var(--dot)';
  };
  const label = (a) => `${a.stain} · ${a.desc}${a.obj ? ` · ${a.obj}` : ''}`;
  const analysis = () => data.analyses[state.analysis];
  const flagged = (a, i) => Object.values(a.flags).some((f) => f && f[i]);

  const anaSel = document.getElementById('analysis');
  data.analyses.forEach((a, i) => anaSel.append(el('option', { value: i, text: label(a) })));
  anaSel.addEventListener('change', () => { state.analysis = Number(anaSel.value); render(); });
  const subSel = document.getElementById('subject');
  function fillSubjects() {
    const a = analysis();
    subSel.replaceChildren(...data.subjects.map((s, i) => el('option', { value: i, text: `${flagged(a, i) ? '⚑ ' : ''}${s.label}` })));
    subSel.value = state.subject;
  }
  subSel.addEventListener('change', () => pick(Number(subSel.value)));
  document.getElementById('prev').addEventListener('click', () => pick((state.subject + n - 1) % n));
  document.getElementById('next').addEventListener('click', () => pick((state.subject + 1) % n));
  document.addEventListener('keydown', (e) => {
    if (['INPUT', 'SELECT', 'TEXTAREA'].includes(e.target.tagName)) return;
    if (e.key === 'ArrowLeft') pick((state.subject + n - 1) % n);
    if (e.key === 'ArrowRight') pick((state.subject + 1) % n);
  });

  let frame = null;
  let views = {};
  function pick(i) {
    state.subject = i;
    subSel.value = i;
    try { history.replaceState(null, '', `#${encodeURIComponent(data.subjects[i].label)}`); } catch (e) { /* file:// */ }
    update();
  }

  function stripPlot(a, key, dir) {
    const vals = a.values[key];
    const w = 400, h = 26;
    const ok = vals.map((v, i) => [v, i]).filter(([v]) => v !== null && v !== undefined && Number.isFinite(v));
    const svg = sv('svg', { class: 'dots', viewBox: `0 0 ${w} ${h}`, preserveAspectRatio: 'none' });
    if (!ok.length) return svg;
    const lo = Math.min(...ok.map(([v]) => v)), hi = Math.max(...ok.map(([v]) => v));
    const X = (v) => 6 + ((v - lo) / ((hi - lo) || 1)) * (w - 12);
    const sorted = ok.map(([v]) => v).sort((x, y) => x - y);
    const med = sorted[Math.floor(sorted.length / 2)];
    svg.append(sv('line', { class: 'axis', x1: 0, x2: w, y1: h / 2, y2: h / 2 }));
    svg.append(sv('line', { class: 'med', x1: X(med), x2: X(med), y1: 3, y2: h - 3 }));
    const flags = a.flags[key] || [];
    ok.forEach(([v, i]) => {
      const c = sv('circle', { cx: X(v), cy: h / 2, r: 4.5, class: `d${flags[i] ? ' flag' : ''}`, 'data-i': i });
      if (!flags[i] && groupKey) c.setAttribute('style', `fill:${colorOf(i)}`);
      c.addEventListener('mousemove', (e) => showTip(e, `${data.subjects[i].label}: ${fmt(v)}`));
      c.addEventListener('mouseleave', hideTip);
      c.addEventListener('click', () => pick(i));
      svg.append(c);
    });
    const cur = sv('circle', { class: 'cur', r: 6, cy: h / 2, cx: -20 });
    svg.append(cur);
    svg.cur = (i) => {
      const v = vals[i];
      cur.setAttribute('cx', v === null || v === undefined ? -20 : X(v));
    };
    return svg;
  }

  function histogram(a) {
    const edges = data.volumeEdges;
    const w = 560, h = 220, m = { l: 8, r: 8, t: 10, b: 24 };
    const svg = sv('svg', { class: 'hist', viewBox: `0 0 ${w} ${h}`, preserveAspectRatio: 'none' });
    const fr = a.hists.map((c) => { if (!c) return null; const s = c.reduce((x, y) => x + y, 0) || 1; return c.map((x) => x / s); });
    let lo = edges.length - 1, hi = 0;
    a.hists.forEach((c) => c && c.forEach((x, i) => { if (x > 0) { lo = Math.min(lo, i); hi = Math.max(hi, i + 1); } }));
    if (lo >= hi) { lo = 0; hi = edges.length - 1; }
    lo = Math.max(0, lo - 2); hi = Math.min(edges.length - 1, hi + 2);
    const ymax = Math.max(1e-9, ...fr.filter(Boolean).flatMap((f) => f.slice(lo, hi)));
    const X = (e) => m.l + ((e - edges[lo]) / (edges[hi] - edges[lo])) * (w - m.l - m.r);
    const Y = (f) => h - m.b - (f / ymax) * (h - m.t - m.b);
    svg.append(sv('line', { class: 'axis', x1: m.l, x2: w - m.r, y1: h - m.b, y2: h - m.b }));
    for (let p = Math.ceil(edges[lo]); p <= Math.floor(edges[hi]); p += 1) {
      const t = sv('text', { x: X(p), y: h - 6, 'text-anchor': 'middle' });
      t.textContent = `1e${p}`;
      svg.append(t);
    }
    const unit = sv('text', { x: m.l, y: m.t + 8, 'text-anchor': 'start' });
    unit.textContent = 'object volume, µm³';
    svg.append(unit);
    const paths = fr.map((f, i) => {
      if (!f) return null;
      let d = '';
      for (let k = lo; k < hi; k += 1) d += `${k === lo ? 'M' : 'L'}${X(edges[k]).toFixed(1)},${Y(f[k]).toFixed(1)}H${X(edges[k + 1]).toFixed(1)}`;
      const p = sv('path', { class: 'line dim', d, stroke: flagged(a, i) ? 'var(--bad)' : colorOf(i) });
      p.addEventListener('click', () => pick(i));
      const t = sv('title', {}); t.textContent = data.subjects[i].label; p.append(t);
      svg.append(p);
      return p;
    });
    svg.cur = (i) => paths.forEach((p, k) => {
      if (!p) return;
      p.setAttribute('class', k === i ? 'line cur' : 'line dim');
      if (k === i) { p.setAttribute('stroke', 'var(--accent)'); svg.append(p); } else p.setAttribute('stroke', flagged(a, k) ? 'var(--bad)' : colorOf(k));
    });
    return svg;
  }

  function table(a) {
    const metrics = data.metrics.filter(([k]) => a.values[k].some((v) => v !== null && v !== undefined));
    const order = data.subjects.map((_, i) => i);
    if (state.sort) {
      const vals = a.values[state.sort];
      order.sort((x, y) => ((vals[x] ?? -Infinity) - (vals[y] ?? -Infinity)) * (state.desc ? -1 : 1));
    }
    const head = el('tr', {}, el('th', { text: 'Subject' }),
      ...(groupKey ? [el('th', { text: groupKey })] : []),
      ...metrics.map(([k, lab, unit, , help]) => el('th', {
        title: help, 'aria-sort': state.sort === k ? (state.desc ? 'descending' : 'ascending') : null,
        onclick: () => { state.desc = state.sort === k ? !state.desc : false; state.sort = k; renderTable(); },
      }, unit ? `${lab} (${unit})` : lab)));
    const rows = order.map((i) => el('tr', { onclick: () => pick(i), 'data-i': i },
      el('th', { text: data.subjects[i].label }),
      ...(groupKey ? [el('td', { text: data.subjects[i].covariates[groupKey] || '' })] : []),
      ...metrics.map(([k]) => el('td', { class: `num${a.flags[k] && a.flags[k][i] ? ' bad' : ''}`, text: fmt(a.values[k][i]) }))));
    return el('div', { class: 'table-wrap' }, el('table', {}, el('thead', {}, head), el('tbody', {}, rows)));
  }
  let tableHolder = null;
  function renderTable() { tableHolder.replaceChildren(table(analysis())); update(); }

  function render() {
    const a = analysis();
    fillSubjects();
    const metrics = data.metrics.filter(([k]) => a.values[k].some((v) => v !== null && v !== undefined));
    const strips = metrics.map(([k, lab, unit, dir, help]) => ({ k, svg: stripPlot(a, k, dir), lab, unit, help, value: el('span', { class: 'mv' }) }));
    const hist = a.obj ? histogram(a) : null;
    const cohort = el('section', { class: 'card' },
      el('div', { class: 'card-head' }, el('h2', { text: 'Cohort' }), el('span', { class: 'sub', text: `${label(a)} · ${n} subjects` })),
      el('div', { class: 'split' },
        el('div', {}, hist || el('p', { class: 'hint', text: 'No objects for this mask method.' }),
          groupKey ? el('div', { class: 'keys' }, groups.map((g, i) => el('span', { class: 'key' }, el('i', { style: `color:${PALETTE[i % PALETTE.length]}` }), g))) : null),
        el('div', { class: 'mrows' }, strips.flatMap((s) => [el('span', { class: 'ml', title: s.help, text: s.unit ? `${s.lab} (${s.unit})` : s.lab }), s.value, s.svg]))),
      el('p', { class: 'hint', text: n >= 5 ? `Red: more than ${data.outlierZ} robust SDs from the group median, in the direction that points at a problem. Click a dot, line or row to show that subject.` : 'Outliers are flagged from 5 subjects. Click a dot, line or row to show that subject.' }));
    const caption = el('a', { class: 'sub', target: '_blank', rel: 'noopener' });
    frame = el('iframe', { class: 'frame', title: 'Segmentation QC of the subject' });
    const subject = el('section', { class: 'card', id: 'subject-card' },
      el('div', { class: 'card-head' }, el('h2', { text: 'Subject' }), el('span', { class: 'spacer' }), caption), frame);
    tableHolder = el('div', {}, table(a));
    const tableCard = el('section', { class: 'card' }, el('div', { class: 'card-head' }, el('h2', { text: 'Metrics' }),
      el('span', { class: 'sub', text: 'click a column to sort; written to segqc.tsv' })), tableHolder);
    app.replaceChildren(cohort, subject, tableCard);
    views = { strips, hist, caption, a };
    update();
  }

  function update() {
    const i = state.subject;
    const s = data.subjects[i];
    const { strips, hist, caption, a } = views;
    strips.forEach((st) => {
      st.svg.cur(i);
      const v = a.values[st.k][i];
      st.value.textContent = fmt(v);
      st.value.className = `mv${a.flags[st.k] && a.flags[st.k][i] ? ' bad' : ''}`;
    });
    if (hist) hist.cur(i);
    caption.textContent = `${s.label} — open on its own`;
    caption.href = s.page;
    if (frame.getAttribute('src') !== s.page) frame.setAttribute('src', s.page);
    tableHolder.querySelectorAll('tbody tr').forEach((r) => {
      r.style.outline = Number(r.dataset.i) === i ? '2px solid var(--accent)' : '';
    });
  }

  if (!n) { app.append(el('p', { class: 'hint', text: 'No subjects.' })); return; }
  const fromHash = data.subjects.findIndex((s) => `#${encodeURIComponent(s.label)}` === location.hash);
  state.subject = fromHash >= 0 ? fromHash : 0;
  render();
})();
