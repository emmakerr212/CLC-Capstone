/* =========================================================
   Step test: reduction fuel flow (input), outlet CO2 flux (output) and the change from a
   nominal run. Step detection, nominal matching and the subtraction are in step_test.py.
   ========================================================= */

const $ = id => document.getElementById(id);
const MAX_RUNS = 4;
const LETTERS = ['A', 'B', 'C', 'D'];
const DASHES = ['solid', 'dash', 'dot', 'dashdot'];  // runs often overlap, so color is not the only cue
const C = { slots: [null, null, null, null], data: [], recs: new Map(), seq: 0, stamp: '' };

const slotOf = name => C.slots.indexOf(name);

const list = new RunList({
  multi: true,
  onPick: name => toggle(name),
  isSelected: n => slotOf(n) >= 0,
  colorOf: n => RUN_COLORS[slotOf(n)],
  filter: r => C.recs.has(r.name),
  describe: r => stepLabel(C.recs.get(r.name)),
  emptyMessage: 'No runs save rfluxCO2 and rfuelFluxIn.',
});

// Every refresh of the list also refreshes the step data, so new runs appear by themselves.
list.load = async function (quiet) {
  try {
    const d = await api('/api/steptest');
    C.recs = new Map(d.runs.map(r => [r.name, r]));
    const bad = Object.keys(d.errors);
    $('readErrors').hidden = !bad.length;
    $('readErrors').textContent = bad.length ? `Could not read ${bad.length} file${bad.length > 1 ? 's' : ''}` : '';
    $('readErrors').title = bad.map(n => `${n}: ${d.errors[n]}`).join('\n');
    const runs = await RunList.prototype.load.call(this, quiet);
    const stamp = JSON.stringify(d.runs);
    if (stamp !== C.stamp) {
      const first = !C.stamp;
      C.stamp = stamp;
      C.slots = C.slots.map(n => (C.recs.has(n) ? n : null));
      fillNominal();
      this.render();
      if (!first) refresh();  // a new run can be a better nominal
    }
    return runs;
  } catch (e) {
    if (!quiet) this.body.innerHTML = `<tr><td colspan="4"><div class="error-box">${esc(e.message)}</div></td></tr>`;
    return this.runs;
  }
};

function stepLabel(rec) {
  if (!rec) return '—';
  if (!rec.steps.length) return 'No steps';
  return `${rec.steps.length} step${rec.steps.length > 1 ? 's' : ''}${rec.fit ? ' · fit' : ''}`;
}

const signed = (v, digits) => `${v > 0 ? '+' : '−'}${Math.abs(v).toFixed(digits)}`;
const pct = v => `${signed(v, 2)}%`;

function fillNominal(want) {
  const sel = $('selNominal'), prev = want || sel.value || 'auto';
  const opts = [...C.recs.values()].filter(r => !r.steps.length);
  sel.innerHTML = '<option value="auto">Auto (best match for each run)</option>' + opts.map(r =>
    `<option value="${esc(r.name)}">${fmtDate(r.date)} · ${fmt(r.u0)} kg/s · ${r.nt} points · ${esc(statusInfo(r.status)[1])}</option>`).join('');
  sel.value = opts.some(r => r.name === prev) ? prev : 'auto';
}

function toggle(name) {
  if (!C.recs.has(name)) return;
  const i = slotOf(name);
  if (i >= 0) C.slots[i] = null;
  else {
    const free = C.slots.indexOf(null);
    if (free < 0) { alert(`At most ${MAX_RUNS} runs: remove one before adding another.`); return; }
    C.slots[free] = name;
  }
  list.render();
  refresh();
}

function show(on, html) {
  $('stepContent').hidden = !on;
  $('mainEmpty').hidden = on;
  if (!on) $('mainEmpty').innerHTML = html;
}

function saveURL() {
  const mode = $('selAxis').value, nominal = $('selNominal').value;
  writeURL({
    runs: C.slots.filter(Boolean).join('|'),
    nominal: nominal === 'auto' ? '' : nominal,
    axis: mode === 's' ? '' : mode,
    step: mode === 'since' ? $('selStep').value : '',
  });
}

async function refresh() {
  const seq = ++C.seq;
  const picked = C.slots.map((name, i) => ({ name, i })).filter(x => x.name);
  if (!picked.length) {
    C.data = [];
    saveURL();
    show(false, '<span class="ph-icon">📶</span><p>Pick a run from the list.</p>');
    setHeaderStatus('neutral', 'No runs');
    return;
  }
  setHeaderStatus('running', 'Loading…');
  const nominal = encodeURIComponent($('selNominal').value);
  try {
    const got = await Promise.all(picked.map(p => api(`/api/steptest/run/${encodeURIComponent(p.name)}?nominal=${nominal}`)));
    if (seq !== C.seq) return;
    C.data = got.map((d, k) => Object.assign(d, { i: picked[k].i, color: RUN_COLORS[picked[k].i], dash: DASHES[picked[k].i] }));
  } catch (e) {
    if (seq !== C.seq) return;
    C.data = [];
    show(false, `<div class="error-box">${esc(e.message)}</div>`);
    setHeaderStatus('fail', 'Read error');
    return;
  }
  const notOk = C.data.filter(d => d.run.status !== 'optimal').length;
  setHeaderStatus(notOk ? 'warn' : 'ok', `${C.data.length} run${C.data.length > 1 ? 's' : ''}${notOk ? ` · ${notOk} not optimal` : ''}`);
  show(true);
  fillSteps();
  saveURL();
  renderAll();
}

function fillSteps(want) {
  const sel = $('selStep'), prev = want || sel.value;
  const n = Math.max(0, ...C.data.map(d => d.run.steps.length));
  const single = C.data.length === 1 ? C.data[0].run.steps : null;
  sel.innerHTML = Array.from({ length: n }, (_, k) =>
    `<option value="${k}">${k + 1}${single ? ` · ${fmt(single[k].t_s)} s · ${pct(single[k].pct)}` : ''}</option>`).join('');
  if (n) sel.value = prev !== '' && +prev < n ? String(+prev) : '0';
  $('stepGroup').hidden = $('selAxis').value !== 'since';
}

// ---------------------------------------------------------------------------
// Charts
// ---------------------------------------------------------------------------

const AXIS_TITLES = { s: 'reduction time (s)', norm: 'normalized reduction time (–)', since: 'time since step (s)' };

/** Time axis for one run: x(series) and at(step). Null if the run does not have the chosen step. */
function timeAxis(d) {
  const mode = $('selAxis').value;
  if (mode === 'norm') return { key: 'norm', x: s => s.t_norm, at: st => st.t_norm };
  if (mode === 's') return { key: 's', x: s => s.t_s, at: st => st.t_s };
  const ref = d.run.steps[+$('selStep').value];
  if (!ref) return null;
  return { key: 'since ' + ref.t_s, x: s => s.t_s.map(t => t - ref.t_s), at: st => st.t_s - ref.t_s };
}

function stepMarks(rows) {
  const shapes = [], annotations = [], seen = new Set();
  rows.forEach(({ d, ax }) => d.run.steps.forEach(st => {
    const x = ax.at(st), id = x.toFixed(6);
    if (seen.has(id)) return;  // runs with the same schedule share one line
    seen.add(id);
    shapes.push({ type: 'line', xref: 'x', yref: 'paper', x0: x, x1: x, y0: 0, y1: 1, layer: 'below',
                  line: { color: INK.muted, width: 1, dash: 'dot' } });
    if (rows.length === 1) {
      annotations.push({ x, y: 1, xref: 'x', yref: 'paper', yanchor: 'top', xanchor: 'left', xshift: 2, showarrow: false,
                         text: pct(st.pct), font: { size: 10.5, color: INK.mid } });
    }
  }));
  return { shapes, annotations };
}

function runLines(rows, plotId, yOf, lineStyle = {}) {
  return rows.map(({ d, ax }) => line(d.run.name, `${LETTERS[d.i]} · ${fmtDate(d.run.date)}`, ax.x(d.run), yOf(d), d.color, plotId,
    { line: { width: 2, color: d.color, dash: d.dash, ...lineStyle } }));
}

/** Each nominal run is drawn once per time shift, in gray behind the selected runs. */
function nominalLines(rows, plotId, field, lineStyle = {}) {
  const out = new Map();
  const drawn = new Set(rows.map(({ d }) => d.run.name));
  rows.forEach(({ d, ax }) => {
    if (!d.nominal || drawn.has(d.nominal.name)) return;
    const id = `${d.nominal.name}|${ax.key}`;
    if (out.has(id)) return;
    out.set(id, line('nominal|' + id, `Nominal · ${fmtDate(d.nominal.date)}`, ax.x(d.nominal), d.nominal[field], INK.muted, plotId,
      { line: { width: 2, color: INK.muted, ...lineStyle } }));
  });
  return [...out.values()];
}

/** Extra space at the top of a chart so step labels do not cover the lines. */
const labelRoom = r => r && [r[0], r[1] + 0.15 * (r[1] - r[0])];

const visibleY = traces => traces.filter(t => t.visible === true).map(t => t.y);

function draw(id, traces, marks, xRange, yTitle, yExtra, withLabels) {
  const xTitle = AXIS_TITLES[$('selAxis').value];
  const div = $(id);
  Plotly.react(div, traces, baseLayout(xTitle, yTitle, {
    xaxis: axis(xTitle, { range: xRange }),
    yaxis: axis(yTitle, { automargin: false, ...yExtra }),
    shapes: marks.shapes, annotations: withLabels ? marks.annotations : [],
    margin: { l: 72, r: 14, t: 26, b: 40 },  // fixed left margin: the three time axes line up
  }), plotConfig('step_test_' + id));
  bindLegend(div, renderAll);
}

function renderAll() {
  const rows = C.data.map(d => ({ d, ax: timeAxis(d) })).filter(r => r.ax);
  renderLegend();
  renderNotes(C.data.filter(d => !rows.some(r => r.d === d)));
  renderTable();
  renderFit();

  const marks = stepMarks(rows);
  const xRange = extent(rows.flatMap(({ d, ax }) => [ax.x(d.run), ...(d.nominal ? [ax.x(d.nominal)] : [])]), 0.02) || undefined;

  // the new flow is held from its time point onward
  const u = [...nominalLines(rows, 'plotU', 'u', { shape: 'hv' }), ...runLines(rows, 'plotU', d => d.run.u, { shape: 'hv' })];
  draw('plotU', u, marks, xRange, 'Fuel flow (kg/s)', { range: labelRoom(rangeWithMinSpan(visibleY(u), 0.01)) }, true);

  const y = [...nominalLines(rows, 'plotY', 'y'), ...runLines(rows, 'plotY', d => d.run.y)];
  draw('plotY', y, marks, xRange, 'CO₂ flux (mol/m²/s)', { range: rangeWithMinSpan(visibleY(y), 0.01) }, false);

  const withDy = rows.filter(({ d }) => d.dy);
  const dy = runLines(withDy, 'plotDy', d => d.dy);
  // solver noise (about 1e-8) must not be stretched until it looks like a response
  const minSpan = 1e-3 * Math.max(0, ...withDy.map(({ d }) => Math.max(...d.nominal.y)));
  draw('plotDy', dy, marks, xRange, 'Δ CO₂ flux (mol/m²/s)', {
    range: dy.length ? labelRoom(rangeWithMinSpan([...visibleY(dy), [0]], 0, minSpan)) : undefined,
    zeroline: true, zerolinecolor: INK.muted, zerolinewidth: 1,
  }, dy.length > 0);
  $('noteDy').hidden = dy.length > 0;
  $('noteDy').textContent = dy.length ? '' : 'No change to show. Pick a step-test run that has a matching nominal run.';
}

function renderLegend() {
  $('stepLegend').innerHTML = C.data.map(d =>
    `<span><span class="swatch" style="background:${d.color}"></span><b>${LETTERS[d.i]}</b> ${esc(d.run.name)} ${statusBadge(d.run.status)}
      ${d.nominal ? `<span class="kbd-hint">nominal: ${esc(d.nominal.name)}</span>` : ''}</span>`).join('');
}

function renderNotes(skipped) {
  const rows = C.data.flatMap(d => d.notes.map(n => [d, n]));
  skipped.forEach(d => rows.push([d, `Not shown: this run has no step ${(+$('selStep').value || 0) + 1}.`]));
  $('stepNotes').innerHTML = rows.length
    ? `<div class="notice-box">${rows.map(([d, n]) => `<div><b>${LETTERS[d.i]}</b> ${esc(n)}</div>`).join('')}</div>` : '';
}

function renderTable() {
  const rows = C.data.flatMap(d => d.run.steps.map((st, k) => `<tr>
    <td><span class="swatch" style="background:${d.color}"></span> ${LETTERS[d.i]}</td>
    <td class="num">${k + 1}</td><td class="num">${fmt(st.t_s)}</td><td class="num">${fmt(st.t_norm)}</td>
    <td class="num">${fmt(st.u0, 5)}</td><td class="num">${fmt(st.u1, 5)}</td>
    <td class="num">${signed(st.du, 5)}</td><td class="num">${pct(st.pct)}</td></tr>`));
  const heads = ['Step', 'Time (s)', 'Normalized time', 'Flow before (kg/s)', 'Flow after (kg/s)', 'Change (kg/s)', 'Change (%)'];
  $('stepTable').innerHTML = `<thead><tr><th>Run</th>${heads.map(h => `<th style="text-align:right">${h}</th>`).join('')}</tr></thead>
    <tbody>${rows.join('') || '<tr><td colspan="8" class="results-empty">No fuel-flow steps in the selected runs.</td></tr>'}</tbody>`;
}

const STAGE_NAMES = { nominal: 'Nominal run', step_simulation: 'Step simulation', initial_guess: 'Initial guess (scipy)',
                      fit: 'Fit', polish: 'Polish' };

/** Seconds as "4.2 s", "3 min 05 s" or "1 h 02 min". */
function duration(s) {
  if (s === null || s === undefined) return '—';
  if (s < 9.95) return `${s.toFixed(1)} s`;
  const sec = Math.round(s);
  if (sec < 60) return `${sec} s`;
  const m = Math.floor(sec / 60);
  if (m < 60) return `${m} min ${String(sec % 60).padStart(2, '0')} s`;
  return `${Math.floor(m / 60)} h ${String(m % 60).padStart(2, '0')} min`;
}

function renderFit() {
  const right = h => `<th style="text-align:right">${h}</th>`;
  const rows = C.data.map(d => {
    const f = d.run.fit, t = d.run.times;
    const order = k => { const i = Object.keys(STAGE_NAMES).indexOf(k); return i < 0 ? 99 : i; };
    const stages = t ? Object.entries(t.stages).sort((a, b) => order(a[0]) - order(b[0])).map(([k, v]) => `${STAGE_NAMES[k] || k}: ${duration(v)}`).join(' · ') : '';
    const fitCells = f
      ? `<td class="num">${fmt(f.K, 5)}</td>
         <td class="num">${fmt(f.tau_s, 4)} <span class="kbd-hint">(${fmt(f.tau, 4)})</span></td>
         <td class="num">${fmt(f.theta_s, 4)} <span class="kbd-hint">(${fmt(f.theta, 4)})</span></td>
         <td class="num">${f.r2 === null ? '—' : f.r2.toFixed(4)}</td><td class="num">${fmt(f.sse, 4)}</td>`
      : '<td colspan="5" class="kbd-hint">No fit saved in this run</td>';
    return `<tr>
      <td><span class="swatch" style="background:${d.color}"></span> ${LETTERS[d.i]}</td>
      <td>${statusBadge(d.run.status)}</td>${fitCells}
      <td class="num" title="${esc(stages)}">${t ? duration(t.total) : '<span class="kbd-hint">not saved</span>'}</td>
      <td class="kbd-hint">${esc(stages)}</td></tr>`;
  });
  $('fitTable').innerHTML = `<thead><tr><th>Run</th><th>Solver</th>${['K', 'τ (s)', 'θ (s)', 'R²', 'SSE', 'Solve time'].map(right).join('')}<th>Solve time by stage</th></tr></thead>
    <tbody>${rows.join('')}</tbody>`;
}

(async function init() {
  bindExpandButtons();
  const u = readURL();
  if ([...$('selAxis').options].some(o => o.value === u.axis)) $('selAxis').value = u.axis;
  $('selNominal').onchange = refresh;
  $('selAxis').onchange = () => { fillSteps(); saveURL(); if (C.data.length) renderAll(); };
  $('selStep').onchange = () => { saveURL(); renderAll(); };
  $('btnClear').onclick = () => { C.slots = [null, null, null, null]; list.render(); refresh(); };
  await list.load();
  fillNominal(u.nominal);
  const want = (u.runs || '').split('|').filter(n => C.recs.has(n)).slice(0, MAX_RUNS);
  if (!want.length) {  // start on the newest step test that solved
    const recs = [...C.recs.values()];
    const first = recs.find(r => r.steps.length && r.status === 'optimal') || recs.find(r => r.steps.length) || recs[0];
    if (first) want.push(first.name);
  }
  want.forEach((n, i) => { C.slots[i] = n; });
  list.render();
  list.scrollToActive();
  await refresh();
  if (u.step && C.data.length) { fillSteps(u.step); saveURL(); renderAll(); }
})();
