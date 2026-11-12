(() => {
  const MODELS = [
    ['gc', 'GC corrected'],
    ['gc_chromdisp', 'CHASM chromosome dispersion'],
    ['uncorrected', 'uncorrected (untrimmed)'],
    ['uncorrected_chromdisp', 'uncorrected + per-chrom dispersion'],
    ['uncorrected_no10_12', 'uncorrected, chr10/12 removed'],
    ['trimmed_original', 'CHASM'],
    ['v2', 'v2 LOCO factor model'],
    ['v3', 'v3 NB model'],
  ];
  const ML = Object.fromEntries(MODELS);
  const CHR = [...Array.from({ length: 20 }, (_, i) => 'chr' + (i + 1)), 'chrX'];
  const AUTO = CHR.filter((c) => c !== 'chrX');
  // study options shared by every study dropdown
  const STUDIES = [['ADER24', 'ADER24 (DEFND-seq)'], ['RAID25', 'RAID25 (Multiome)'], ['joint_incl', 'both (incl chr10/12)'], ['joint_excl', 'both (excl chr10/12)']];
  const SL = Object.fromEntries(STUDIES);
  const sv = (s) => (s.startsWith('joint') ? 'joint' : s);   // study / scope value in datasets with pooled ("joint") rows
  const wsv = (s) => ({ joint_incl: 'joint (incl chr10/12)', joint_excl: 'joint (excl chr10/12)' })[s] || s;   // ws_state_celltype study
  const chroms = (s, set = 'all') => { const c = set === 'autosomes' ? AUTO : set === 'chrX' ? ['chrX'] : CHR; return s === 'joint_excl' ? c.filter((x) => x !== 'chr10' && x !== 'chr12') : c; };
  const noTenTwelve = (s, chrom) => s !== 'joint_excl' || (chrom !== 'chr10' && chrom !== 'chr12');
  const root = document.querySelector('.cx');
  const $ = (s) => root.querySelector(s);
  const num = (x) => (x === '' || x == null ? NaN : Number(x));
  const f1 = d3.format('.1f'), f2 = d3.format('.2f'), f3 = d3.format('.3~g');
  const fp = (x) => (isNaN(x) ? '' : x < 1e-3 ? d3.format('.1e')(x) : d3.format('.3f')(x));
  // chaotic / partial cells toggle (2026-10-26): use '<id>__nochaos' when excluded and that dataset exists; record working-set datasets
  // without an excluded version so the page can say which panels still include all cells
  // call model selector (2026-10-26): Prevalence-tab datasets resolve to '<id>__<model>' (v2, v2p05, v3, v3p05; v1 = the plain id); for the v3 family the
  // v2 histogram / threshold / power / RNA datasets map to ws_v3_* and the mixture datasets to '<id>__v3'. A missing model dataset shows as unavailable (never
  // silently falls back to another model); v1 has no mixture of its own, so its Estimated prevalence uses the v2 mixture (noted on the tab).
  const miss = new Set(), mmiss = new Set();
  const FAM = () => (state.tab === 'mix' ? state.mxmodel : state.cmodel.slice(0, 2));   // Estimated prevalence tab: its own model dropdown
  const MLAB = () => ({ v3: 'v3 (NB)', v1: 'CHASM chromosome dispersion' }[FAM()] || 'v2 (LOCO factor)'), MSHORT = () => (FAM() === 'v1' ? 'CHASM chromosome dispersion' : FAM());
  const MSET = ['ws_state_celltype', 'ws_state_factor', 'ws_library', 'ws_group_tests', 'ws_multivariable', 'ws_enrichment', 'ws_chrom_rates',
    'ws_ct_genes', 'ws_ct_genes_summary', 'ws_burden_genes', 'ws_burden_genes_summary', 'ws_dosage_genes', 'ws_dosage_genes_summary', 'ws_motif', 'ws_motif_qc', 'ws_motif_dosage', 'ws_motif_dosage_summary', 'ws_called_cc', 'ws_ct_factor_tests', 'ws_ct_heat', 'ws_rna_validation', 'ws_sx_state', 'ws_sx_factor', 'ws_sx_library', 'ws_sx_tests'];
  const ok = (id) => {
    const fam = FAM(); let base = id;
    if (MSET.includes(id) && state.cmodel !== 'v1') base = id + '__' + state.cmodel;
    else if ((fam === 'v3' || fam === 'v1') && id.startsWith('ws_v2_')) base = id.replace('ws_v2_', 'ws_' + fam + '_');
    else if ((fam === 'v3' || fam === 'v1') && id.startsWith('ws_mix_')) base = id + '__' + fam;
    if (base !== id && dash.data(base).status !== 'ok') { mmiss.add(base); return null; }
    let use = base;
    if (state.chaos === 'exclude') { if (dash.data(base + '__nochaos').status === 'ok') use = base + '__nochaos'; else if (dash.data(base).status === 'ok' && !['ws_chry_celltype', 'ws_chry_library', 'ws_chry_rna_call', 'ws_chry_rna_ratio', 'ws_chry_coupling', 'ws_chry_gcslope', 'ws_chry_recovery', 'ws_chry_depth', 'ws_seg_classes', 'ws_seg_mixcheck', 'ws_seg_dose', 'ws_seg_core_width', 'ws_seg_coherence', 'ws_seg_core_rna', 'ws_seg_power', 'ws_seg_recovery', 'ws_seg_wavelet_addon', 'ws_ratio_hist_edges', 'ws_v2_hist_edges', 'ws_v2_power', 'ws_mix_recovery', 'ws_v2_thr_meta', 'ws_v2_rna_classes', 'ws_v2_rna_dose', 'ws_v2_rna_mix'].includes(id.replace('ws_v3_', 'ws_v2_'))) miss.add(base); }
    const d = dash.data(use); return d.status === 'ok' ? d.data : null;
  };
  const state = { chaos: 'include', tab: 'ws', wcset: 'autosomes', whand: 'reliable', wdiet: 'all', wsex: 'all', wxstudy: 'ADER24', wxdiet: 'all', wxsex: 'all', wastudy: 'ADER24', wadiet: 'all', wasex: 'all', wbstudy: 'ADER24', wbdiet: 'all', wbsex: 'all', wsstudy: 'ADER24', wsdiet: 'all', wssex: 'all', wsshow: 'stack', wsby: '', westudy: 'ADER24', weout: 'cna', wlm: 'pct_any', wtcomp: '', wrs: 'ADER24', ctstate: 'any', gmeasure: 'all_autosomes', tscope: 'any', tcomp: '', lchrom: 'chr10', lstate: 'loss',
    rscope: 'ADER24', gan: 'library-pooled, composition matched', gscope: 'ADER24', gstate: '', gcis: '', gq: '', gcstudy: 'ADER24', gccmp: 'any', gcdir: '', gcct: '', gcgene: '', gbstudy: 'ADER24', gbdir: '', gbct: '', gbgene: '', gdstudy: 'ADER24', gddir: '', gdct: '', gdgene: '', mcmp: 'any', madj: '', mct: 'ALL', msig: 'padj', mctq: '', mtf: '', mdeff: 'cis', mdst: 'loss', mdchr: 'all', mdcts: 'FIB', mdsig: 'padj', mdct: '', mdtf: '', dstudy: 'ADER24', dct: 'ALL', dchr: 'ALL', dnorm: 'own', dlog: 'lin', dsm: '3', dcls: 'neutral,loss,gain,null,fit', cmodel: 'v1', cbase: 'v1', cpadj: '0.001', mxmodel: 'v1', wmstudy: 'ADER24', wmstate: 'loss', wmby: 'chrom', mxpstudy: 'ADER24', mxpchange: '1-copy loss', mxstudy: 'ADER24', mxstate: 'loss1', mxct: 'ALL', mxrstate: 'loss1', mxtstudy: 'ADER24', mxtrows: 'autosomes', sxx: 'on', sxy: 'off', wex: 'off', wey: 'off', cystudy: 'RAID25', wcby: '', wtrows: 'all', wehs: 'ADER24', we1012: 'off', wemet: 'oe', sgstudy: 'RAID25', sgevent: 'loss1', sgpchange: '1-copy loss', dpadj: '3', dlmax: '2', dgmin: '2', mxrnastudy: 'RAID25' };
  const P = () => { const p = dash.params(); return { model: p.model || 'gc_chromdisp', compare: p.compare || 'uncorrected', padj: p.padj || '0.001', study: p.study || 'ADER24' }; };
  const C = (i) => dash.colors[i % dash.colors.length];
  const GAIN = '#d6453d', LOSS = '#2a78d6', SERIES_INK = 'var(--color-fg-muted)';   // calls-by-chromosome: gains red above the axis, losses blue below

  // ---------- controls ----------
  const fillStudies = (scope) => scope.querySelectorAll('select.study-sel').forEach((el) => { if (!el.options.length) STUDIES.forEach(([k, l]) => el.append(new Option(l, k))); });
  fillStudies(root.querySelector('.controls'));
  const selModel = $('#c-model'), selCmp = $('#c-compare');
  MODELS.forEach(([k, l]) => { selModel.append(new Option(l, k)); selCmp.append(new Option(l, k)); });
  selModel.addEventListener('change', () => dash.setParams({ model: selModel.value }));
  selCmp.addEventListener('change', () => dash.setParams({ compare: selCmp.value }));
  $('#c-padj').addEventListener('change', (e) => dash.setParams({ padj: e.target.value }));
  $('#c-chaos').addEventListener('change', (e) => { state.chaos = e.target.value; draw(); });
  // call model = base model x padj toggle (2026-10-27): v1 / v2 / v3 [+ wavelet add-on] at padj < 0.001 or < 0.05 -> cmodel id
  // (v3, v3p05, v2, v2p05, v1, v1p05, v3seg, v3p05seg, v1seg, v1p05seg, v1dc, v1dcp05)
  const setCmodel = () => { const b = state.cbase, p5 = state.cpadj === '0.05';
    state.cmodel = b.endsWith('seg') ? b.slice(0, 2) + (p5 ? 'p05' : '') + 'seg' : b + (p5 ? 'p05' : '');
    state.dpadj = p5 ? '1' : '3'; const dp = $('#c-dpadj'); if (dp) dp.value = state.dpadj; };
  const cpSeg = $('#c-cpadj'); const cpPress = () => cpSeg.querySelectorAll('button').forEach((b) => b.setAttribute('aria-pressed', b.dataset.v === state.cpadj));
  cpSeg.querySelectorAll('button').forEach((b) => b.addEventListener('click', () => { state.cpadj = b.dataset.v; cpPress(); setCmodel(); draw(); })); cpPress();
  $('#c-cmodel').value = state.cbase;
  $('#c-cmodel').addEventListener('change', (e) => { state.cbase = e.target.value; setCmodel(); draw(); });
  // the header Study sets every per-card study selector (each card can still be changed on its own afterwards)
  const STUDY_KEYS = ['mxrnastudy', 'dstudy', 'wmstudy', 'mxpstudy', 'mxstudy', 'mxtstudy', 'wxstudy', 'wastudy', 'wbstudy', 'wsstudy', 'westudy', 'wrs', 'rscope', 'gscope', 'gcstudy', 'gbstudy', 'gdstudy'];
  $('#c-study').addEventListener('change', (e) => {
    const v = e.target.value; STUDY_KEYS.forEach((k) => { state[k] = v; const el = $('#c-' + k); if (el) el.value = v; });
    if (v.startsWith('joint')) { state.gmeasure = v === 'joint_excl' ? 'excl_chr10_12' : 'all_autosomes'; const el = $('#c-gmeasure'); if (el) el.value = state.gmeasure; }
    dash.setParams({ study: v });
  });

  // ---------- tabs (templates cloned on first view) ----------
  const panes = $('#panes'); const made = {};
  function show(tab) {
    state.tab = tab;
    root.querySelectorAll('.tabs button').forEach((b) => b.setAttribute('aria-selected', b.dataset.tab === tab));
    if (!made[tab]) { const frag = document.getElementById('t-' + tab).content.cloneNode(true); fillStudies(frag); panes.append(frag); made[tab] = true; wire(tab); }
    panes.querySelectorAll('.pane').forEach((p) => (p.hidden = p.id !== tab));
    dash.setLink(tab); draw();
  }
  root.querySelectorAll('.tabs button').forEach((b) => b.addEventListener('click', () => show(b.dataset.tab)));
  const bind = (sel, key) => { const el = $(sel); if (!el) return; el.value = state[key]; el.addEventListener(el.type === 'search' ? 'input' : 'change', () => { state[key] = el.value; draw(); }); };
  function wire(tab) {
    if (tab === 'ws') {
      ['diet (ADER24, F+M)', 'diet (ADER24, F)', 'diet (ADER24, M)', 'sex (ADER24, all diets)', 'sex (ADER24 control)', 'sex (ADER24 adenine)', 'age (ADER24, all diets)', 'assay (adenine males)', 'treatment (RAID25)']
        .forEach((c) => $('#c-wtcomp').append(new Option(c, c)));
      ['sxx', 'sxy', 'wex', 'wey'].forEach((k) => { const sg = $('#c-' + k); if (!sg) return; const pr = () => sg.querySelectorAll('button').forEach((b) => b.setAttribute('aria-pressed', b.dataset.v === state[k]));
        sg.querySelectorAll('button').forEach((b) => b.addEventListener('click', () => { state[k] = b.dataset.v; pr(); draw(); })); pr(); });
      const s12 = $('#c-we1012'); const p12 = () => s12.querySelectorAll('button').forEach((b) => b.setAttribute('aria-pressed', b.dataset.v === state.we1012));
      s12.querySelectorAll('button').forEach((b) => b.addEventListener('click', () => { state.we1012 = b.dataset.v; p12(); draw(); })); p12();
      const seg = $('#c-wsby'); const press = () => seg.querySelectorAll('button').forEach((b) => b.setAttribute('aria-pressed', b.dataset.v === state.wsby));
      seg.querySelectorAll('button').forEach((b) => b.addEventListener('click', () => { state.wsby = b.dataset.v; press(); draw(); })); press();
      ['wcby', 'wtrows', 'wehs', 'wemet', 'wmstudy', 'wmstate', 'wmby', 'wcset', 'whand', 'wdiet', 'wsex', 'wxstudy', 'wxdiet', 'wxsex', 'wastudy', 'wadiet', 'wasex', 'wbstudy', 'wbdiet', 'wbsex', 'wsstudy', 'wsdiet', 'wssex', 'wsshow', 'westudy', 'weout', 'wlm', 'wtcomp', 'wrs'].forEach((k) => bind('#c-' + k, k));
    }
    if (tab === 'dens') {
      const dc = $('#c-dchr'); dc.append(new Option('all chromosomes', 'ALL')); CHR.forEach((c) => dc.append(new Option(c, c)));
      const cl = $('#c-dcls'); [...DCLS, DFIT].forEach(([k, l, col]) => { const lab = document.createElement('label'); lab.style.cssText = 'flex-direction:row;align-items:center;gap:2px'; const cb = document.createElement('input'); cb.type = 'checkbox'; cb.checked = state.dcls.split(',').includes(k);
        cb.addEventListener('change', () => { const s = new Set(state.dcls.split(',').filter(Boolean)); cb.checked ? s.add(k) : s.delete(k); state.dcls = [...s].join(','); draw(); });
        const sw = document.createElement('i'); sw.style.cssText = `display:inline-block;width:12px;height:3px;background:${col};margin:0 4px`; lab.append(cb, sw, document.createTextNode(l)); cl.append(lab); });
      ['dpadj', 'dlmax', 'dgmin', 'dstudy', 'dct', 'dchr', 'dnorm', 'dlog', 'dsm'].forEach((k) => bind('#c-' + k, k));
    }
    if (tab === 'chry') bind('#c-cystudy', 'cystudy');
    if (tab === 'seg') ['sgstudy', 'sgevent', 'sgpchange'].forEach((k) => bind('#c-' + k, k));
    if (tab === 'mix') ['mxmodel', 'mxrnastudy', 'mxpstudy', 'mxpchange', 'mxstudy', 'mxstate', 'mxct', 'mxrstate', 'mxtstudy', 'mxtrows'].forEach((k) => bind('#c-' + k, k));
    if (tab === 'prev') bind('#c-ctstate', 'ctstate');
    if (tab === 'groups') {
      const lc = $('#c-lchrom'); CHR.forEach((c) => lc.append(new Option(c, c)));
      ['diet (ADER24, F+M)', 'diet (ADER24, F)', 'diet (ADER24, M)', 'sex (ADER24, all diets)', 'sex (ADER24 control)', 'assay (adenine male rats)', 'treatment (RAID25)']
        .forEach((c) => $('#c-tcomp').append(new Option(c, c)));
      bind('#c-gmeasure', 'gmeasure'); bind('#c-tscope', 'tscope'); bind('#c-tcomp', 'tcomp'); bind('#c-lchrom', 'lchrom'); bind('#c-lstate', 'lstate');
    }
    if (tab === 'rna') bind('#c-rscope', 'rscope');
    if (tab === 'motifs') { ['mcmp', 'madj', 'msig', 'mctq', 'mtf', 'mdeff', 'mdst', 'mdchr', 'mdsig', 'mdct', 'mdtf'].forEach((k) => bind('#c-' + k, k)); const mds = $('#c-mdcts'); mds.addEventListener('change', () => { state.mdcts = mds.value; draw(); }); const ms = $('#c-mct'); ms.addEventListener('change', () => { state.mct = ms.value; draw(); }); }
    if (tab === 'genes') { bind('#c-gan', 'gan'); bind('#c-gscope', 'gscope'); bind('#c-gstate', 'gstate'); bind('#c-gcis', 'gcis'); bind('#c-gq', 'gq'); ['gcstudy', 'gccmp', 'gcdir', 'gcct', 'gcgene', 'gbstudy', 'gbdir', 'gbct', 'gbgene', 'gdstudy', 'gddir', 'gdct', 'gdgene'].forEach((k) => bind('#c-' + k, k)); }
  }

  // ---------- helpers ----------
  function fail(el, ids) {
    const bad = ids.some((id) => dash.data(id).status === 'error');
    el.replaceChildren(); el.classList.toggle('dash-skeleton', !bad && ids.some((id) => dash.data(id).status !== 'ok'));
    if (bad) { const d = document.createElement('div'); d.className = 'fail'; d.textContent = 'Failed to load'; el.append(d); }
  }
  function empty(el, msg) { el.replaceChildren(); el.classList.remove('dash-skeleton'); const p = document.createElement('p'); p.className = 'note'; p.textContent = msg; el.append(p); }
  function svgIn(el, h) {
    el.replaceChildren(); el.classList.remove('dash-skeleton');
    const w = Math.max(320, el.clientWidth || 600);
    const svg = d3.select(el).append('svg').attr('width', '100%').attr('viewBox', `0 0 ${w} ${h}`).style('display', 'block').style('overflow', 'visible');
    const tip = d3.select(el).append('div').attr('class', 'tip');
    return { svg, w, h, tip };
  }
  function tipShow(tip, el, ev, title, lines) {
    tip.style('display', 'block').selectAll('*').remove();
    tip.append('div').attr('class', 't').text(title);
    lines.forEach((l) => tip.append('div').text(l));
    const r = el.getBoundingClientRect(), tw = tip.node().offsetWidth;
    let x = ev.clientX - r.left + 12; if (x + tw > r.width) x = Math.max(0, ev.clientX - r.left - tw - 12);
    tip.style('left', x + 'px').style('top', Math.max(0, ev.clientY - r.top - 10) + 'px');
  }
  const tipHide = (tip) => tip.style('display', 'none');
  function axis(g, ax) { g.call(ax).attr('font-size', null).attr('font-family', null); g.selectAll('text').attr('fill', 'var(--color-fg-muted)').style('font-size', 'var(--cds-font-size-caption)'); g.selectAll('line,path').attr('stroke', 'var(--cds-chart-axis)'); return g; }
  function legend(el, items) {
    if (!el) return; el.replaceChildren();
    items.forEach(([label, color, outline]) => { const s = document.createElement('span'); const i = document.createElement('i'); i.style.background = outline ? 'transparent' : color; i.style.border = `1.5px solid ${color}`; s.append(i, document.createTextNode(label)); el.append(s); });
  }
  // grouped signed bars: series [{name, color, outline, vals: Map(cat -> [{v, label, color?}])}]; a value's own color overrides the series color
  function signedBars(el, cats, series, opt) {
    const { svg, w, h, tip } = svgIn(el, opt.h || 260);
    const vals = series.flatMap((s) => cats.flatMap((c) => (s.vals.get(c) || []).map((d) => d.v))).filter((v) => !isNaN(v));
    const lo = Math.min(0, d3.min(vals) ?? 0, ...(opt.refs || [])), hi = Math.max(0, d3.max(vals) ?? 0, ...(opt.refs || []));
    const y = d3.scaleLinear([lo, hi], [h - 22, 8]).nice();
    const yt = y.ticks(5).map(y.tickFormat(5, opt.yfmt || '~f'));
    const tmp = svg.append('text').style('font-size', 'var(--cds-font-size-caption)').text(yt.reduce((a, b) => (b.length > a.length ? b : a), ''));
    const ml = (tmp.node().getComputedTextLength?.() || 30) + 10; tmp.remove();
    const x = d3.scaleBand(cats, [ml, w - 4]).padding(0.18);
    const xs = d3.scaleBand(series.map((s) => s.name), [0, x.bandwidth()]).padding(0.08);
    svg.append('g').selectAll('line').data(y.ticks(5)).join('line').attr('x1', ml).attr('x2', w - 4).attr('y1', y).attr('y2', y).attr('stroke', 'var(--cds-chart-grid)');
    axis(svg.append('g').attr('transform', `translate(${ml},0)`), d3.axisLeft(y).ticks(5, opt.yfmt || '~f')).select('.domain').remove();
    const xa = axis(svg.append('g').attr('transform', `translate(0,${h - 22})`), d3.axisBottom(x).tickSizeOuter(0).tickFormat(opt.xlab || ((c) => c.replace('chr', ''))));
    if (!opt.xlab && x.bandwidth() < 14) xa.selectAll('text').filter((d, i) => i % 2).remove();
    (opt.refs || []).forEach((r) => svg.append('line').attr('x1', ml).attr('x2', w - 4).attr('y1', y(r)).attr('y2', y(r)).attr('stroke', 'var(--cds-chart-reference)').attr('stroke-dasharray', '4 3'));
    svg.append('line').attr('x1', ml).attr('x2', w - 4).attr('y1', y(0)).attr('y2', y(0)).attr('stroke', 'var(--cds-chart-axis)');
    series.forEach((s) => cats.forEach((c) => (s.vals.get(c) || []).forEach((d) => {
      if (isNaN(d.v)) return;
      const bx = x(c) + xs(s.name), bw = Math.max(1, xs.bandwidth());
      svg.append('rect').attr('x', bx).attr('width', bw).attr('y', Math.min(y(0), y(d.v))).attr('height', Math.max(0.5, Math.abs(y(d.v) - y(0)))).attr('rx', 2)
        .attr('fill', s.outline ? 'transparent' : (d.color || s.color)).attr('stroke', d.color || s.color).attr('stroke-width', s.outline ? 1.2 : 0)
        .on('mousemove', (ev) => tipShow(tip, el, ev, `${c} · ${s.name}`, [d.label])).on('mouseleave', () => tipHide(tip));
    })));
  }
  // lollipop dot plot (as the human explorer): rows = categories; one panel (losses or gains); up to two series per row (dark / light dots)
  function dotPanel(el, rows, series, opt) {
    const rh = 22, H = 26 + rows.length * rh + 34; const { svg, w, tip } = svgIn(el, H);
    const ml = opt.ml || 70, mr = 42, [x0, x1] = opt.range, x = d3.scaleLinear([x0, x1], [ml, w - mr]).clamp(true);
    svg.append('text').attr('x', ml).attr('y', 12).style('font-weight', 600).style('font-size', '12px').attr('fill', 'var(--color-fg)').text(opt.title);
    x.ticks(5).forEach((v) => svg.append('line').attr('x1', x(v)).attr('x2', x(v)).attr('y1', 22).attr('y2', H - 34).attr('stroke', 'var(--cds-chart-grid)'));
    axis(svg.append('g').attr('transform', `translate(0,${H - 34})`), d3.axisBottom(x).ticks(5));
    svg.append('line').attr('x1', x(0)).attr('x2', x(0)).attr('y1', 22).attr('y2', H - 34).attr('stroke', 'var(--cds-chart-axis)');
    svg.append('line').attr('x1', x(opt.ref)).attr('x2', x(opt.ref)).attr('y1', 22).attr('y2', H - 34).attr('stroke', 'var(--color-fg)').attr('stroke-dasharray', '4 3');
    svg.append('text').attr('x', x(opt.ref)).attr('y', 19).attr('text-anchor', 'middle').style('font-size', '9px').attr('fill', 'var(--color-fg-muted)').text(opt.refLab);
    svg.append('text').attr('x', (ml + w - mr) / 2).attr('y', H - 4).attr('text-anchor', 'middle').style('font-size', 'var(--cds-font-size-caption)').attr('fill', 'var(--color-fg-muted)').text('RNA log2 observed / expected (vs neutral)');
    rows.forEach((r, i) => {
      const y0 = 26 + i * rh + rh / 2;
      svg.append('text').attr('x', ml - 6).attr('y', y0).attr('dy', '0.35em').attr('text-anchor', 'end').style('font-size', 'var(--cds-font-size-caption)').attr('fill', 'var(--color-fg)').text(opt.lab ? opt.lab(r) : r);
      series.forEach((s, k) => {
        const d = s.get(r); if (!d || d.v == null || isNaN(d.v)) return; const y = y0 + (k - (series.length - 1) / 2) * 7;
        svg.append('line').attr('x1', x(0)).attr('x2', x(d.v)).attr('y1', y).attr('y2', y).attr('stroke', 'var(--cds-chart-grid)').attr('stroke-width', 1.2);
        svg.append('circle').attr('cx', x(d.v)).attr('cy', y).attr('r', 4.4).attr('fill', s.color).attr('stroke', 'var(--color-fg)').attr('stroke-width', 0.5)
          .on('mousemove', (ev) => tipShow(tip, el, ev, `${opt.lab ? opt.lab(r) : r} · ${s.name}`, [`log2 O/E ${f2(d.v)}`, ...(d.n != null ? [`n = ${d3.format(',')(d.n)}${d.libs != null ? ', ' + d.libs + ' libraries' : ''}`] : []), ...(d.extra ? [d.extra] : [])])).on('mouseleave', () => tipHide(tip));
        if (d.n != null) svg.append('text').attr('x', w - mr + 4).attr('y', y).attr('dy', '0.35em').style('font-size', '8px').attr('fill', 'var(--color-fg-muted)').text(d.n >= 1000 ? (d.n / 1000).toFixed(1) + 'k' : d.n);
      });
    });
  }
  function strip(el, cats, pts, opt) {
    // pts: [{cat, v, color, hollow, title, lines}]
    const { svg, w, h, tip } = svgIn(el, opt.h || 260);
    const vs = pts.map((p) => p.v).filter((v) => !isNaN(v));
    const y = d3.scaleLinear([Math.min(0, d3.min(vs) ?? 0, ...(opt.refs || [])), Math.max(d3.max(vs) ?? 1, ...(opt.refs || []))], [h - (opt.mb || 22), 8]).nice();
    const yt = y.ticks(5).map(y.tickFormat(5));
    const tmp = svg.append('text').style('font-size', 'var(--cds-font-size-caption)').text(yt.reduce((a, b) => (b.length > a.length ? b : a), ''));
    const ml = (tmp.node().getComputedTextLength?.() || 30) + 10; tmp.remove();
    const x = d3.scaleBand(cats, [ml, w - 4]).padding(0.25);
    svg.append('g').selectAll('line').data(y.ticks(5)).join('line').attr('x1', ml).attr('x2', w - 4).attr('y1', y).attr('y2', y).attr('stroke', 'var(--cds-chart-grid)');
    axis(svg.append('g').attr('transform', `translate(${ml},0)`), d3.axisLeft(y).ticks(5)).select('.domain').remove();
    const xa = axis(svg.append('g').attr('transform', `translate(0,${h - (opt.mb || 22)})`), d3.axisBottom(x).tickSizeOuter(0).tickFormat(opt.xfmt || ((c) => c)));
    if (opt.rot) xa.selectAll('text').attr('text-anchor', 'end').attr('transform', 'rotate(-30)').attr('dx', '-0.3em').attr('dy', '0.6em');
    else if (x.bandwidth() < 14) xa.selectAll('text').filter((d, i) => i % 2).remove();
    (opt.refs || []).forEach((r) => svg.append('line').attr('x1', ml).attr('x2', w - 4).attr('y1', y(r)).attr('y2', y(r)).attr('stroke', 'var(--cds-chart-reference)').attr('stroke-dasharray', '4 3'));
    const jit = (i) => ((i * 0.618) % 1 - 0.5) * x.bandwidth() * 0.7;
    pts.forEach((p, i) => {
      if (isNaN(p.v) || x(p.cat) == null) return;
      svg.append('circle').attr('cx', x(p.cat) + x.bandwidth() / 2 + (p.dx ?? jit(i))).attr('cy', y(p.v)).attr('r', opt.r || 4)
        .attr('fill', p.hollow ? 'transparent' : p.color).attr('stroke', p.color).attr('stroke-width', 1.4).attr('fill-opacity', 0.85)
        .on('mousemove', (ev) => tipShow(tip, el, ev, p.title, p.lines)).on('mouseleave', () => tipHide(tip));
    });
  }
  function scatter(el, pts, opt) {
    const { svg, w, h, tip } = svgIn(el, opt.h || 260);
    const xs = pts.map((p) => p.x), ys = pts.map((p) => p.y);
    const x = (opt.xlog ? d3.scaleLog : d3.scaleLinear)(opt.xd || d3.extent(xs), [44, w - 8]).nice();
    const y = (opt.ylog ? d3.scaleLog : d3.scaleLinear)(opt.yd || d3.extent(ys), [h - 30, 8]).nice();
    axis(svg.append('g').attr('transform', `translate(0,${h - 30})`), d3.axisBottom(x).ticks(5, opt.xfmt || ''));
    axis(svg.append('g').attr('transform', 'translate(44,0)'), d3.axisLeft(y).ticks(5, opt.yfmt || ''));
    svg.append('text').attr('x', w - 8).attr('y', h - 2).attr('text-anchor', 'end').attr('fill', 'var(--color-fg-muted)').style('font-size', 'var(--cds-font-size-caption)').text(opt.xl || '');
    svg.append('text').attr('x', 46).attr('y', 6).attr('fill', 'var(--color-fg-muted)').style('font-size', 'var(--cds-font-size-caption)').text(opt.yl || '');
    (opt.hrefs || []).forEach((r) => svg.append('line').attr('x1', 44).attr('x2', w - 8).attr('y1', y(r)).attr('y2', y(r)).attr('stroke', 'var(--cds-chart-reference)').attr('stroke-dasharray', '4 3'));
    (opt.vrefs || []).forEach((r) => svg.append('line').attr('y1', 8).attr('y2', h - 30).attr('x1', x(r)).attr('x2', x(r)).attr('stroke', 'var(--cds-chart-reference)').attr('stroke-dasharray', '4 3'));
    pts.sort((a, b) => (a.z || 0) - (b.z || 0)).forEach((p) => {
      svg.append('circle').attr('cx', x(p.x)).attr('cy', y(p.y)).attr('r', opt.r || 3.5).attr('fill', p.color).attr('fill-opacity', opt.op || 0.75)
        .on('mousemove', (ev) => tipShow(tip, el, ev, p.title, p.lines)).on('mouseleave', () => tipHide(tip));
    });
  }
  // sortable table: cols [{f, label, num, fmt}] ; key: column(s) of the dataset
  const sortState = {};
  function table(tb, cols, rows, key) {
    if (!tb) return;
    tb.replaceChildren(); tb.classList.remove('dash-skeleton');
    const s = sortState[tb.id];
    if (s) rows = rows.slice().sort((a, b) => { const A = s.num ? num(a[s.f]) : a[s.f], B = s.num ? num(b[s.f]) : b[s.f]; return (A > B ? 1 : A < B ? -1 : 0) * s.dir; });
    const tr = document.createElement('tr');
    cols.forEach((c) => {
      const th = document.createElement('th'); th.textContent = c.label || c.f; th.dataset.field = c.f; if (c.num) th.className = 'num';
      th.setAttribute('aria-sort', s && s.f === c.f ? (s.dir > 0 ? 'ascending' : 'descending') : 'none');
      th.addEventListener('click', () => { sortState[tb.id] = { f: c.f, num: c.num, dir: s && s.f === c.f ? -s.dir : 1 }; draw(); });
      tr.append(th);
    });
    const thead = document.createElement('thead'); thead.append(tr); tb.append(thead);
    const body = document.createElement('tbody');
    rows.slice(0, 2000).forEach((r) => {
      const t = document.createElement('tr');
      const ks = key.split(','); t.dataset.key = ks.length === 1 ? String(r[ks[0]]) : ks.map((k) => encodeURIComponent(r[k])).join(',');
      cols.forEach((c) => { const td = document.createElement('td'); const v = r[c.f]; td.textContent = c.fmt ? (v === '' || v == null ? '' : c.fmt(num(v), r)) : v ?? ''; if (c.num) td.className = 'num'; t.append(td); });
      body.append(t);
    });
    tb.append(body);
  }
  const mark = (el, where) => { if (el) el.setAttribute('data-where', where); };

  // ---------- draws ----------
  function drawHeader() {
    const p = P(); const rows = ok('ws_state_celltype');
    [['#tk-ader', 'ADER24'], ['#tk-raid', 'RAID25']].forEach(([s, st]) => {
      const el = $(s); const r = rows && rows.find((x) => x.key === `${st}|autosomes|all|all|ALL`);
      if (rows) el.classList.remove('dash-skeleton'); el.textContent = r ? f1(num(r.pct_any_cna)) : '—';
    });
    selModel.value = p.model; selCmp.value = p.compare; $('#c-padj').value = p.padj; $('#c-study').value = p.study;
    // the Working call set tab is the locked call set: model, comparison and threshold do not apply there
    // CHASM Model / Compare / threshold apply only to the model-comparison tabs; the Call model selector drives Prevalence, Fragment distributions, Genes, TF motifs
    const fixed = ['ws', 'motifs', 'dens', 'mix', 'genes', 'seg', 'chry'].includes(state.tab); [selModel, selCmp, $('#c-padj')].forEach((el) => { el.disabled = fixed; el.closest('label').style.display = fixed ? 'none' : ''; });
    selCmp.closest('label').style.display = (fixed || ['groups', 'rna'].includes(state.tab)) ? 'none' : '';
    { const sh = ['ws', 'dens', 'genes', 'motifs'].includes(state.tab); $('#c-cmodel').closest('label').style.display = sh ? '' : 'none'; $('#c-cpadj').style.display = sh ? '' : 'none'; $('#l-cpadj').style.display = sh ? '' : 'none'; }
    $('#n-fixed').textContent = state.tab === 'mix' ? 'Model chosen with the Model dropdown below. Study sets the study selectors below.'
      : ['ws', 'dens', 'genes', 'motifs'].includes(state.tab) ? 'Calls from the Call model selector above.' + (state.tab === 'motifs' ? ' TF motif analyses are RAID25 only (ADER24 DEFND-seq has no ATAC peaks).' : '') : '';
  }

  dash.calc('ws_rna_med', {
    title: 'Median RNA change, loss calls',
    description: 'Median across reliable chromosomes (chrX included) of the cell-level log2 RNA shift for loss-called cells, per study.',
    inputs: ['ws_rna_validation'],
    fn: (ws_rna_validation) => {
      const med = (sc) => d3.median(ws_rna_validation.filter((r) => r.scope === sc && r.reliable === 'True' && r.cell_loss_log2_shift !== ''), (r) => Number(r.cell_loss_log2_shift));
      return { ADER24: Math.round(med('ADER24') * 100) / 100, RAID25: Math.round(med('RAID25') * 100) / 100 };
    },
  });
  function drawWs() {
    const p = P(); const st = ok('ws_state_celltype'); const cs = state.wcset;
    const CSL = { autosomes: 'autosomes', chrX: 'chrX', all: 'all chromosomes' }[cs];
    const sRow = (study, ct = 'ALL', diet = 'all', sex = 'all') => st && st.find((x) => x.key === `${wsv(study)}|${cs}|${diet}|${sex}|${ct}`);
    [['1', 'ADER24'], ['2', 'RAID25'], ['3', 'joint_incl'], ['5', 'joint_excl']].forEach(([i, s]) => {
      const r = sRow(s), k = 'key=' + encodeURIComponent(`${wsv(s)}|${cs}|all|all|ALL`);
      mark($('#w' + i), k); mark($('#w' + i + 'n'), k);
      $('#w' + i).textContent = r ? f1(num(r.pct_any_cna)) : '—'; $('#w' + i + 'n').textContent = r ? d3.format(',')(num(r.n_cells)) : '—';
      $('#w' + i + 'l').textContent = `${{ ADER24: 'ADER24', RAID25: 'RAID25', joint_incl: 'Both studies, chr10/12 included', joint_excl: 'Both studies, chr10/12 excluded' }[s]}: cells with any call (${CSL})`;
    });
    // calls by chromosome
    const cr = ok('ws_chrom_rates'); const ec = $('#ch-wchrom');
    if (!cr) fail(ec, ['ws_chrom_rates']);
    else {
      const cats = chroms(p.study, cs);
      const r = cr.filter((x) => x.study === sv(p.study) && x.diet === state.wdiet && x.sex === state.wsex && cats.includes(x.chrom));
      $('#h-wchrom').textContent = `Calls by chromosome — ${SL[p.study]}, ${state.wdiet === 'all' ? 'all rats' : state.wdiet}, ${state.wsex === 'all' ? 'both sexes' : state.wsex === 'F' ? 'females' : 'males'}`;
      if (!r.length && !state.wcby) empty(ec, 'No rats in this group (RAID25 rats are all adenine-fed males).');
      else {
        const mk = (rel, name, outline) => ({ name, color: C(0), outline, vals: new Map(cats.map((c) => { const q = r.find((x) => x.chrom === c && x.reliable === rel); return [c, q ? [
          { v: num(q.pct_gain), color: GAIN, label: `gain ${f2(num(q.pct_gain))}% (${q.n_gain} of ${q.n_cells})` }, { v: -num(q.pct_loss), color: LOSS, label: `loss ${f2(num(q.pct_loss))}% (${q.n_loss} of ${q.n_cells})` }] : []]; })) });
        const by = state.wcby;
        if (by) {   // two factor levels side by side: first filled, second hollow; the other filter (diet or sex) still applies
          const lv = by === 'diet' ? [['control', 'control'], ['adenine', 'adenine']] : [['F', 'female'], ['M', 'male']];
          const rows = (l) => cr.filter((x) => x.study === sv(p.study) && (by === 'diet' ? x.diet === l && x.sex === state.wsex : x.sex === l && x.diet === state.wdiet) && cats.includes(x.chrom));
          const ser = lv.map(([l, lab], i) => { const rr = rows(l); return { name: lab, color: C(0), outline: i === 1, vals: new Map(cats.map((c) => { const q = rr.find((x) => x.chrom === c); return [c, q ? [
            { v: num(q.pct_gain), color: GAIN, label: `${lab}: gain ${f2(num(q.pct_gain))}% (${q.n_gain} of ${q.n_cells})` }, { v: -num(q.pct_loss), color: LOSS, label: `${lab}: loss ${f2(num(q.pct_loss))}% (${q.n_loss} of ${q.n_cells})` }] : []]; })) }; });
          if (!ser.every((s) => [...s.vals.values()].some((v) => v.length))) { empty(ec, 'Compare by needs both levels in this study (ADER24 has diet and sex; RAID25 rats are all adenine-fed males).'); }
          else {
            legend($('#lg-wchrom'), [['gain (above axis)', GAIN, false], ['loss (below axis)', LOSS, false], [`${lv[0][1]} = filled`, SERIES_INK, false], [`${lv[1][1]} = hollow`, SERIES_INK, true]]);
            $('#h-wchrom').textContent = `Calls by chromosome — ${SL[p.study]}, ${lv[0][1]} vs ${lv[1][1]}${by === 'diet' ? (state.wsex === 'all' ? ', both sexes' : state.wsex === 'F' ? ', females' : ', males') : (state.wdiet === 'all' ? ', all rats' : ', ' + state.wdiet)}`;
            signedBars(ec, cats, ser, { h: 300 });
          }
        } else {
        const ss = [mk('True', 'reliable', false)]; if (r.some((x) => x.reliable === 'False')) ss.push(mk('False', 'flagged unreliable', true));
        legend($('#lg-wchrom'), [['gain (above axis)', GAIN, false], ['loss (below axis)', LOSS, false], ...(ss.length > 1 ? [['reliable = filled', SERIES_INK, false], ['flagged unreliable = outline', SERIES_INK, true]] : [])]);
        signedBars(ec, cats, ss, { h: 280 });
        }
      }
    }
    // calls-by-sex windows: chrX, autosomes, autosomes + chrX (same template)
    const lb = ok('ws_library'); const stCT = st, lbLib = lb;
    const sxSet = 'A' + (state.sxx === 'on' ? 'X' : '') + (state.sxy === 'on' ? 'Y' : ''), sxLab = ['chr1–20', ...(state.sxx === 'on' ? ['chrX'] : []), ...(state.sxy === 'on' ? ['chrY (LOY)'] : [])].join(' + ');
    const sexWin = (p, set, L, D) => {   // D: {st, lb} datasets for the combined sex-chromosome card (ws_sx_*)
      const st = D ? D.st : stCT, lb = D ? D.lb : lbLib;
      const hd = { joint_incl: 'incl', joint_excl: 'excl' }[state[p + 'study']] || 'reliable';
      const ex = $(`#ch-${p}sex`), exr = $(`#ch-${p}rat`), exc = $(`#ch-${p}ct`), tx = $(`#tb-${p}`);
      if (!st) [ex, exc, tx].forEach((e) => fail(e, ['ws_state_celltype']));
      else {
        const xs = wsv(state[p + 'study']), xd = state[p + 'diet'];
        $(`#h-${p}`).textContent = `${L} calls by sex — ${SL[state[p + 'study']]}, ${xd === 'all' ? 'all rats' : xd}`;
        const bySex = ['F', 'M', 'all'].map((sx) => st.find((x) => x.key === `${xs}|${set}|${xd}|${sx}|ALL`)).filter((r) => r && num(r.n_cells) > 0);
        if (!bySex.length) empty(ex, 'No rats in this group.');
        else {
          const lab = (r) => (r.sex === 'all' ? 'both sexes' : r.sex === 'F' ? 'female' : 'male');
          legend($(`#lg-${p}sex`), [['gain', C(3)], ['loss', C(0)]]);
          const cats = bySex.map(lab);
          const ser = (f, sg, name, color) => ({ name, color, outline: false, vals: new Map(bySex.map((r) => [lab(r), [{ v: sg * num(r[f]), label: `${name} ${f2(num(r[f]))}% of ${d3.format(',')(num(r.n_cells))} cells (${r.n_libraries} rats)` }]])) });
          signedBars(ex, cats, [ser('pct_any_gain', 1, 'gain', C(3)), ser('pct_any_loss', -1, 'loss', C(0))], { h: 220 });
        }
        const ctRows = st.filter((x) => x.study === xs && x.chrom_set === set && x.diet === xd && x.sex === state[p + 'sex'] && x.celltype !== 'ALL' && num(x.n_cells) >= 50)
          .sort((a, b) => num(b.pct_any_cna) - num(a.pct_any_cna));
        $(`#h-${p}ct`).textContent = `${L} calls by celltype — ${state[p + 'sex'] === 'all' ? 'both sexes' : state[p + 'sex'] === 'F' ? 'females' : 'males'}`;
        if (!ctRows.length) { empty(exc, 'No celltypes with ≥ 50 cells in this group.'); table(tx, [], [], 'key'); }
        else {
          legend($(`#lg-${p}ct`), [['gain', C(3)], ['loss', C(0)]]);
          const H = ctRows.length * 18 + 26; const { svg, w, tip } = svgIn(exc, H);
          const mx = d3.max(ctRows, (d) => Math.max(num(d.pct_any_gain), num(d.pct_any_loss))) || 1;
          const ml = 70, mid = ml + (w - ml) / 2, x = d3.scaleLinear([-mx, mx], [ml, w - 8]).nice(), y = d3.scaleBand(ctRows.map((d) => d.celltype), [4, H - 22]).padding(0.18);
          axis(svg.append('g').attr('transform', `translate(0,${H - 22})`), d3.axisBottom(x).ticks(6).tickFormat((v) => Math.abs(v) + '%'));
          axis(svg.append('g').attr('transform', `translate(${ml},0)`), d3.axisLeft(y).tickSize(0)).select('.domain').remove();
          svg.append('line').attr('x1', x(0)).attr('x2', x(0)).attr('y1', 4).attr('y2', H - 22).attr('stroke', 'var(--cds-chart-axis)');
          ctRows.forEach((d) => [['pct_any_loss', -1, C(0), 'loss'], ['pct_any_gain', 1, C(3), 'gain']].forEach(([f, sg, c, l]) => {
            const v = num(d[f]); svg.append('rect').attr('x', Math.min(x(0), x(sg * v))).attr('width', Math.abs(x(sg * v) - x(0))).attr('y', y(d.celltype)).attr('height', y.bandwidth()).attr('fill', c)
              .on('mousemove', (ev) => tipShow(tip, exc, ev, `${d.celltype} · ${L} ${l}`, [`${f2(v)}% of ${d3.format(',')(num(d.n_cells))} cells`])).on('mouseleave', () => tipHide(tip)); }));
          svg.append('text').attr('x', ml + 2).attr('y', H - 26).attr('fill', 'var(--color-fg-muted)').style('font-size', 'var(--cds-font-size-caption)').text('← loss');
          svg.append('text').attr('x', w - 8).attr('y', H - 26).attr('text-anchor', 'end').attr('fill', 'var(--color-fg-muted)').style('font-size', 'var(--cds-font-size-caption)').text('gain →');
          table(tx, [{ f: 'celltype' }, { f: 'sex' }, { f: 'n_libraries', label: 'rats', num: true }, { f: 'n_cells', label: 'cells', num: true, fmt: d3.format(',') },
            { f: 'pct_any_gain', label: `% ${L} gain`, num: true, fmt: f2 }, { f: 'pct_any_loss', label: `% ${L} loss`, num: true, fmt: f2 }, { f: 'pct_any_cna', label: '% any call (gain or loss)', num: true, fmt: f2 }, { f: 'key', label: 'row id' }], ctRows, 'key');
        }
      }
      if (!lb) fail(exr, ['ws_library']);
      else {
        const grp = (l) => (l.study === 'ADER24' ? `ADER24 ${l.diet} ${l.sex}` : `RAID25 ${l.treatment}`);
        const allCats = ['ADER24 control F', 'ADER24 adenine F', 'ADER24 control M', 'ADER24 adenine M', 'RAID25 vehicle', 'RAID25 DCLK1-IN-1'];
        const r = lb.filter((l) => l.chrom_set === set && l.handling === hd && (state[p + 'study'].startsWith('joint') || l.study === state[p + 'study']) && (state[p + 'diet'] === 'all' || l.diet === state[p + 'diet']));
        const cats = allCats.filter((c) => r.some((l) => grp(l) === c));
        legend($(`#lg-${p}rat`), [['gain', C(3)], ['loss (hollow)', C(0), true]]);
        if (!r.length) empty(exr, 'No rats in this group.');
        else strip(exr, cats, r.flatMap((l, i) => [{ cat: grp(l), v: num(l.pct_any_gain), color: C(3), dx: -6 + ((i * 0.618) % 1 - 0.5) * 8, title: `${l.rat} (${l.sex})`, lines: [`${L} gain ${f2(num(l.pct_any_gain))}%`, `${d3.format(',')(num(l.n_cells))} cells`] },
          { cat: grp(l), v: num(l.pct_any_loss), color: C(0), hollow: true, dx: 6 + ((i * 0.618) % 1 - 0.5) * 8, title: `${l.rat} (${l.sex})`, lines: [`${L} loss ${f2(num(l.pct_any_loss))}%`] }]), { h: 240, rot: true, mb: 60 });
      }
    };
    sexWin('wb', sxSet, sxLab, { st: ok('ws_sx_state'), lb: ok('ws_sx_library') });
    // cell state by celltype (optionally split by a factor, levels side by side)
    const es = $('#ch-wstate'), ts = $('#tb-wstate'); const by = state.wsby, show = state.wsshow;
    const SXS = ok('ws_sx_state'); const sf = by ? ok('ws_sx_factor') : SXS; const sid = by ? 'ws_sx_factor' : 'ws_sx_state';
    ts.setAttribute('data-source', sid);
    if (!sf) { fail(es, [sid]); fail(ts, [sid]); }
    else {
      const base = (x) => x.study === wsv(state.wbstudy) && x.chrom_set === sxSet && x.diet === state.wbdiet && x.sex === state.wbsex && num(x.n_cells) > 0;
      let r = sf.filter((x) => base(x) && (!by || x.factor === by));
      const levels = by ? [...new Set(r.map((x) => x.level))].sort() : [''];
      const tot = d3.rollup(r, (v) => d3.sum(v, (d) => num(d.n_cells)), (d) => d.celltype);
      r = r.filter((x) => x.celltype === 'ALL' || tot.get(x.celltype) >= 50);
      const metric = show === 'stack' ? 'pct_any_cna' : show;
      const order = d3.rollup(r, (v) => d3.max(v, (d) => num(d[metric])), (d) => d.celltype);
      const cts = [...order].sort((a, b) => (a[0] === 'ALL') - (b[0] === 'ALL') || b[1] - a[1]).map(([k]) => k);
      const SHOWL = { stack: 'state', pct_any_cna: 'any call', pct_any_gain: 'any gain', pct_any_loss: 'any loss' }[show];
      $('#h-wstate').textContent = `Cell CNA state by celltype — ${SL[state.wbstudy]}, ${sxLab}, ${SHOWL}${by ? ', by ' + by : ''}`;
      if (!cts.length) { empty(es, 'No rats in this group (RAID25 rats are all adenine-fed males).'); table(ts, [], [], 'key'); }
      else {
        const parts = [['pct_loss_only', 'loss only', C(0)], ['pct_gain_only', 'gain only', C(3)], ['pct_gain_and_loss', 'gain and loss', C(4)]];
        const lvColor = (i) => C([0, 3, 2, 4, 1, 5][i % 6]);
        if (show === 'stack') legend($('#lg-wstate'), parts.map(([, l, c]) => [l, c]));
        else legend($('#lg-wstate'), by ? levels.map((lv, i) => [lv, lvColor(i)]) : [[SHOWL, C(0)]]);
        const sub = levels.length, rowH = by ? 14 : 20, H = cts.length * (sub * rowH + (by ? 8 : 0)) + 26;
        const { svg, w, tip } = svgIn(es, H);
        const ml = 70, x = d3.scaleLinear([0, d3.max(r, (d) => num(d[metric])) || 1], [ml, w - (by ? 110 : 40)]).nice();
        const y = d3.scaleBand(cts, [4, H - 22]).paddingInner(by ? 0.12 : 0.18), ys = d3.scaleBand(levels, [0, y.bandwidth()]).padding(by ? 0.1 : 0);
        axis(svg.append('g').attr('transform', `translate(0,${H - 22})`), d3.axisBottom(x).ticks(6).tickFormat((v) => v + '%'));
        axis(svg.append('g').attr('transform', `translate(${ml},0)`), d3.axisLeft(y).tickSize(0)).select('.domain').remove();
        r.filter((d) => cts.includes(d.celltype)).forEach((d) => {
          const li = levels.indexOf(by ? d.level : ''), y0 = y(d.celltype) + ys(levels[li]), bh = ys.bandwidth();
          const head = `${d.celltype}${by ? ' · ' + d.level : ''}`, nline = `${d3.format(',')(num(d.n_cells))} cells`;
          if (show === 'stack') {
            let x0 = 0; parts.forEach(([f, l, c]) => { const v = num(d[f]);
              svg.append('rect').attr('x', x(x0)).attr('y', y0).attr('width', Math.max(0, x(x0 + v) - x(x0))).attr('height', bh).attr('fill', c).attr('fill-opacity', d.celltype === 'ALL' ? 1 : 0.85)
                .on('mousemove', (ev) => tipShow(tip, es, ev, `${head} · ${l}`, [`${f2(v)}% of ${nline}`, `any call ${f2(num(d.pct_any_cna))}%`])).on('mouseleave', () => tipHide(tip));
              x0 += v; });
          } else {
            const v = num(d[metric]);
            svg.append('rect').attr('x', x(0)).attr('y', y0).attr('width', Math.max(0, x(v) - x(0))).attr('height', bh).attr('fill', by ? lvColor(li) : C(0)).attr('fill-opacity', d.celltype === 'ALL' ? 1 : 0.85)
              .on('mousemove', (ev) => tipShow(tip, es, ev, head, [`${SHOWL} ${f2(v)}% of ${nline}`])).on('mouseleave', () => tipHide(tip));
          }
          svg.append('text').attr('x', x(num(d[metric])) + 4).attr('y', y0 + bh / 2).attr('dy', '0.35em').attr('fill', 'var(--color-fg-muted)').style('font-size', 'var(--cds-font-size-caption)')
            .text(by ? `${d.level} ${f1(num(d[metric]))}` : f1(num(d[metric])));
        });
        if (by) {   // factor test per celltype (per-rat %, Mann-Whitney / Kruskal-Wallis, BH across celltypes): * = padj < 0.05, NS otherwise
          const FT = ok('ws_sx_tests'); const met = show === 'stack' ? 'pct_any_cna' : show;
          cts.forEach((ct) => { const q = FT && FT.find((x) => x.key === `${wsv(state.wbstudy)}|${sxSet}|${state.wbdiet}|${state.wbsex}|${by}|${ct}|${met}`);
            const t = svg.append('text').attr('x', w - 4).attr('y', y(ct) + y.bandwidth() / 2).attr('dy', '0.35em').attr('text-anchor', 'end').style('font-size', 'var(--cds-font-size-caption)')
              .attr('fill', q && q.sig === '*' ? 'var(--color-fg)' : 'var(--color-fg-muted)').style('font-weight', q && q.sig === '*' ? 700 : 400).text(q ? q.sig : '–');
            if (q) t.on('mousemove', (ev) => tipShow(tip, es, ev, `${ct} · ${by}`, [`${q.levels}: medians ${q.medians}% (rats ${q.n_rats})`, `p ${fp(num(q.p))}${ct === 'ALL' ? '' : ', BH p ' + fp(num(q.padj))}`])).on('mouseleave', () => tipHide(tip)); });
        }
        const rows = r.filter((d) => cts.includes(d.celltype)).sort((a, b) => cts.indexOf(a.celltype) - cts.indexOf(b.celltype) || (a.level > b.level ? 1 : -1));
        table(ts, [{ f: 'celltype' }, ...(by ? [{ f: 'level', label: by }] : [{ f: 'n_libraries', label: 'rats', num: true }]), { f: 'n_cells', label: 'cells', num: true, fmt: d3.format(',') }, { f: 'pct_any_cna', label: '% any', num: true, fmt: f2 },
          { f: 'pct_gain_only', label: '% gain only', num: true, fmt: f2 }, { f: 'pct_loss_only', label: '% loss only', num: true, fmt: f2 }, { f: 'pct_gain_and_loss', label: '% both', num: true, fmt: f2 },
          { f: 'pct_any_gain', label: '% any gain', num: true, fmt: f2 }, { f: 'pct_any_loss', label: '% any loss', num: true, fmt: f2 }, { f: 'key', label: 'row id' }], rows, 'key');
      }
    }
    // celltype x chromosome heatmap (make_ct_heat.py): study ADER24 / RAID25 / both, chr10/12 toggle, choice of value
    const hm = ok('ws_ct_heat'); const ee = $('#ch-wenr');
    if (!hm) fail(ee, ['ws_ct_heat']);
    else {
      const stv = state.wehs, met = state.wemet, o = state.weout, on12 = state.we1012 === 'on', onX = state.wex === 'on', onY = state.wey === 'on';
      const base = [...CHR.filter((c) => c !== 'chrX' || onX), ...(onY ? ['chrY'] : [])];
      const cats = base.filter((c) => on12 || !(c === 'chr10' || c === 'chr12'));
      const r = hm.filter((x) => x.study === stv && x.outcome === o && cats.includes(x.chrom));
      const shTot = d3.rollup(r, (v) => d3.sum(v, (d) => num(d.obs)), (d) => d.celltype);   // share denominator = calls over the chromosomes shown
      $('#wenr-chr').textContent = `Chromosomes counted (one column each): chr1–20${on12 ? '' : ' except chr10 and chr12'}${onX ? ' + chrX' : '; chrX off'}${onY ? ' + chrY (loss of Y in testable male nuclei' + (o === 'gain' ? '; no gain calls, column empty' : '') + ')' : '; chrY off'}.`;
      const val = (d) => met === 'oe' ? (d.OE === '' || isNaN(num(d.OE)) ? NaN : Math.log2(Math.max(num(d.OE), 1 / 8))) : met === 'share' ? 100 * num(d.obs) / (shTot.get(d.celltype) || NaN) : met === 'frac_rats_up' ? 100 * num(d.frac_rats_up) : num(d[met]);
      const ML_ = { oe: 'log2 O/E', pct: '% of cells called', excess_pct: 'excess calls (% of cells)', frac_rats_up: '% of rats above expected', share: "share of the celltype's calls (%)" }[met];
      const div = met === 'oe' || met === 'excess_pct' || met === 'frac_rats_up';
      $('#h-wenr').textContent = `Celltype × chromosome — ${{ ADER24: 'ADER24', RAID25: 'RAID25', both: 'both studies' }[stv]}, ${o === 'cna' ? 'any call' : o}, ${ML_} — chr1–20${on12 ? '' : ' (no chr10/12)'}${onX ? ' + chrX' : ''}${onY ? ' + chrY (LOY)' : ''}`;
      const cts = [...d3.rollup(r, (v) => d3.mean(v, (d) => (isNaN(val(d)) ? undefined : val(d))), (d) => d.celltype)].filter(([, m]) => m !== undefined).sort((a, b) => b[1] - a[1]).map(([k_]) => k_);
      if (!cts.length) empty(ee, 'No celltype groups pass the filters.');
      else {
        const vs = r.map(val).filter((v) => !isNaN(v)); const cen = met === 'frac_rats_up' ? 50 : 0;
        const span = div ? (met === 'oe' ? 1.5 : met === 'frac_rats_up' ? 50 : d3.quantile(vs.map((v) => Math.abs(v)).sort(d3.ascending), 0.98) || 1) : d3.quantile(vs.slice().sort(d3.ascending), 0.98) || 1;
        const seqCol = o === 'gain' ? C(3) : o === 'loss' ? C(0) : C(4);
        const H = 22 + cts.length * 18; const { svg, w, tip } = svgIn(ee, H + 14);
        const ml = 70, x = d3.scaleBand(cats, [ml, Math.min(w - 4, ml + cats.length * 60)]).padding(0.05), y = d3.scaleBand(cts, [4, H - 18]).padding(0.08);
        axis(svg.append('g').attr('transform', `translate(0,${H - 18})`), d3.axisBottom(x).tickSizeOuter(0).tickFormat((c) => c.replace('chr', ''))).select('.domain').remove();
        axis(svg.append('g').attr('transform', `translate(${ml},0)`), d3.axisLeft(y).tickSize(0)).select('.domain').remove();
        r.filter((d) => cts.includes(d.celltype)).forEach((d) => {
          const v = val(d); if (isNaN(v)) return; const a = Math.min(1, Math.abs(v - cen) / span);
          svg.append('rect').attr('x', x(d.chrom)).attr('y', y(d.celltype)).attr('width', x.bandwidth()).attr('height', y.bandwidth()).attr('rx', 2)
            .attr('fill', div ? (v < cen ? C(0) : C(3)) : seqCol).attr('fill-opacity', div ? 0.05 + 0.9 * a : 0.05 + 0.95 * Math.sqrt(Math.min(1, v / span)))
            .attr('stroke', d.reliable === 'False' ? 'var(--color-fg-muted)' : 'none').attr('stroke-dasharray', '2 2')
            .on('mousemove', (ev) => tipShow(tip, ee, ev, `${d.celltype} · ${d.chrom} ${d.chrom === 'chrY' ? 'loss of Y (testable male nuclei)' : o === 'cna' ? 'any call' : o}${d.reliable === 'False' ? ' (flagged unreliable)' : ''}`,
              [`${ML_}: ${met === 'oe' ? f2(v) + ' (O/E ' + f2(num(d.OE)) + ')' : f2(v)}`, `called ${d.obs} of ${d3.format(',')(num(d.n_cells))} cells (${f2(num(d.pct))}%), expected ${f1(num(d.exp))}`, `${d.n_rats} rats; ${d3.format('.0%')(num(d.frac_rats_up))} above expected`])).on('mouseleave', () => tipHide(tip));
        });
        svg.append('text').attr('x', w - 4).attr('y', H + 10).attr('text-anchor', 'end').attr('fill', 'var(--color-fg-muted)').style('font-size', 'var(--cds-font-size-caption)')
          .text(div ? `blue = below, red = above ${met === 'frac_rats_up' ? '50% of rats' : 'expected'}; darker = further (capped at ±${met === 'oe' ? '1.5 log2' : f2(span)})` : `darker = higher (scale to ${f2(span)}, 98th percentile)`);
      }
    }
    const gt = ok('ws_group_tests'); const tg = $('#tb-wtests');
    if (state.wtrows === 'celltype') {
      const FT = ok('ws_sx_tests'); tg.setAttribute('data-source', 'ws_sx_tests');
      if (!FT) fail(tg, ['ws_ct_factor_tests']);
      else {
        const r = FT.filter((x) => x.study === wsv(state.wbstudy) && x.chrom_set === sxSet && x.diet === state.wbdiet && x.sex === state.wbsex && (!state.wsby || x.factor === state.wsby));
        $('#h-wtests').textContent = `Group comparisons per celltype — ${SL[state.wbstudy]}, ${sxLab}${state.wsby ? ', ' + state.wsby : ''}`;
        table(tg, [{ f: 'celltype' }, { f: 'factor' }, { f: 'metric' }, { f: 'levels' }, { f: 'n_rats', label: 'rats' }, { f: 'medians', label: 'medians (%)' }, { f: 'p', num: true, fmt: fp }, { f: 'padj', label: 'BH p (across celltypes)', num: true, fmt: fp }, { f: 'sig' }], r, 'key');
      }
    } else if (!gt) fail(tg, ['ws_group_tests']);
    else {
      tg.setAttribute('data-source', 'ws_group_tests');
      let r = gt.filter((x) => x.chrom_set === cs && x.handling === state.whand); if (state.wtcomp) r = r.filter((x) => x.comparison === state.wtcomp);
      $('#h-wtests').textContent = `Group comparisons (Mann-Whitney on per-rat %) — ${CSL}`;
      table(tg, [{ f: 'comparison' }, { f: 'metric' }, { f: 'group1', label: 'group 1' }, { f: 'group2', label: 'group 2' }, { f: 'n1', num: true }, { f: 'n2', num: true },
        { f: 'median1', label: 'median 1 (%)', num: true, fmt: f2 }, { f: 'median2', label: 'median 2 (%)', num: true, fmt: f2 }, { f: 'diff_median', label: 'diff', num: true, fmt: f2 }, { f: 'p_mannwhitney', label: 'p', num: true, fmt: fp }, { f: 'handling_used', label: 'chr10/12 used' }, { f: 'key', label: 'row id' }], r, 'key');
    }
    const mv = ok('ws_multivariable'); const tm = $('#tb-wmv');
    if (!mv) fail(tm, ['ws_multivariable']);
    else {
      $('#h-wmv').textContent = `All 22 rats: multivariable model — ${CSL}`;
      table(tm, [{ f: 'metric' }, { f: 'term' }, { f: 'odds_ratio', label: 'odds ratio', num: true, fmt: f2 }, { f: 't', num: true, fmt: f2 }, { f: 'p_perm', label: 'p (perm)', num: true, fmt: fp }, { f: 'n_libraries', label: 'rats', num: true }, { f: 'key', label: 'row id' }],
        mv.filter((x) => x.chrom_set === cs && x.handling === state.whand), 'key');
    }
    // RNA support
    const rv = ok('ws_rna_validation'); const er = $('#ch-wrna'), tr = $('#tb-wrna');
    if (!rv) { fail(er, ['ws_rna_validation']); fail(tr, ['ws_rna_validation']); }
    else {
      const cats = chroms(state.wrs, cs);
      const r = rv.filter((x) => x.scope === sv(state.wrs) && cats.includes(x.chrom)).sort((a, b) => CHR.indexOf(a.chrom) - CHR.indexOf(b.chrom));
      const sig = (q, s) => num(q[`cell_${s}_p_adj`]) < 0.05, PALE = { gain: '#f2b8b4', loss: '#a9c8ef' };
      const mk = (rel, name, outline) => ({ name, color: SERIES_INK, outline, vals: new Map(cats.map((c) => { const q = r.find((x) => x.chrom === c && x.reliable === rel); return [c, q ? ['gain', 'loss'].map((s) => (
        { v: num(q[`cell_${s}_log2_shift`]), color: sig(q, s) ? (s === 'gain' ? GAIN : LOSS) : PALE[s], label: `${s}: ${f2(num(q[`cell_${s}_log2_shift`]))} log2, ${q[`cell_${s}_n_cna`]} cells, p adj ${fp(num(q[`cell_${s}_p_adj`]))}${sig(q, s) ? ' *' : ' (NS)'}` })) : []]; })) });
      const ss = [mk('True', 'reliable', false)]; if (r.some((x) => x.reliable === 'False')) ss.push(mk('False', 'flagged unreliable', true));
      legend($('#lg-wrna'), [['gain, significant *', GAIN], ['gain, NS', PALE.gain], ['loss, significant *', LOSS], ['loss, NS', PALE.loss], ...(ss.length > 1 ? [['flagged unreliable = hollow', SERIES_INK, true]] : [])]);
      $('#h-wrna').textContent = `RNA support by chromosome — ${SL[state.wrs]}, ${CSL}`;
      signedBars(er, cats, ss, { h: 280, refs: [-1, 0.585] });
      {   // * above significant bars
        const svg = d3.select(er).select('svg'); const vb = svg.attr('viewBox').split(' ').map(Number); const Wd = vb[2], Hd = vb[3];
        const vals = ss.flatMap((s) => cats.flatMap((c) => (s.vals.get(c) || []).map((d) => d.v))).filter((v) => !isNaN(v));
        const y = d3.scaleLinear([Math.min(0, d3.min(vals), -1), Math.max(0, d3.max(vals), 0.585)], [Hd - 22, 8]).nice();
        const rects = svg.selectAll('rect').nodes(); let i = 0;
        ss.forEach((s) => cats.forEach((c) => (s.vals.get(c) || []).forEach((d) => { if (isNaN(d.v)) return; const rc = rects[i++]; if (!rc || !d.label.endsWith(' *')) return;
          const x = +rc.getAttribute('x') + +rc.getAttribute('width') / 2; svg.append('text').attr('x', x).attr('y', d.v >= 0 ? y(d.v) - 2 : y(d.v) + 9).attr('text-anchor', 'middle').style('font-size', '10px').attr('fill', 'var(--color-fg)').text('*'); })));
        void Wd;
      }
      table(tr, [{ f: 'chrom' }, { f: 'reliable' }, { f: 'cell_loss_n_cna', label: 'loss cells', num: true, fmt: d3.format('d') }, { f: 'cell_loss_log2_shift', label: 'loss log2 (cell)', num: true, fmt: f2 }, { f: 'cell_loss_p_adj', label: 'p adj', num: true, fmt: fp },
        { f: 'cell_gain_n_cna', label: 'gain cells', num: true, fmt: d3.format('d') }, { f: 'cell_gain_log2_shift', label: 'gain log2 (cell)', num: true, fmt: f2 }, { f: 'cell_gain_p_adj', label: 'p adj', num: true, fmt: fp },
        { f: 'pooled_mean_rel_loss', label: 'loss log2 (pooled)', num: true, fmt: f2 }, { f: 'pooled_mean_rel_gain', label: 'gain log2 (pooled)', num: true, fmt: f2 }, { f: 'pooled_slope_per_copy', label: 'slope/copy', num: true, fmt: f2 }, { f: 'key', label: 'row id' }], r, 'key');
    }
  }
  function drawPrev() {
    const p = P(); const s = ok('any_cna_summary');
    [['#k1', 'all_autosomes', 'ADER24', p.model], ['#k1c', 'all_autosomes', 'ADER24', p.compare], ['#k2', 'excl_chr10_12', 'ADER24', p.model], ['#k2c', 'excl_chr10_12', 'ADER24', p.compare],
     ['#k3', 'all_autosomes', 'RAID25', p.model], ['#k3c', 'all_autosomes', 'RAID25', p.compare], ['#k4', 'excl_chr10_12', 'RAID25', p.model], ['#k4c', 'excl_chr10_12', 'RAID25', p.compare]]
      .forEach(([sel, cs, st, m]) => { const k = `${m}|${p.padj}|${cs}|${st}|all`; const el = $(sel); mark(el, 'key=' + encodeURIComponent(k)); const r = s && s.find((x) => x.key === k); el.textContent = r ? f1(num(r.pct_any)) : '—'; });
    const pc = ok('prev_chrom'); const el = $('#ch-chrom');
    if (!pc) { fail(el, ['prev_chrom']); }
    else {
      $('#h-chrom').textContent = `Calls by chromosome — ${SL[p.study]}, padj < ${p.padj}`; const PC = chroms(p.study);
      const ser = (m, dietv, color, outline, name) => {
        const r = pc.filter((x) => x.model === m && x.padj === p.padj && x.study === (dietv ? 'ADER24' : sv(p.study)) && x.diet === (dietv || 'all'));
        const gc = dietv ? undefined : GAIN, lc = dietv ? undefined : LOSS;
        const vals = new Map(CHR.map((c) => { const q = r.find((x) => x.chrom === c); return [c, q ? [{ v: num(q.pct_gain), color: gc, label: `gain ${f2(num(q.pct_gain))}% (${q.gain} of ${q.n})` }, { v: -num(q.pct_loss), color: lc, label: `loss ${f2(num(q.pct_loss))}% (${q.loss} of ${q.n})` }] : []]; }));
        return { name, color, outline, vals };
      };
      const ss = [ser(p.model, null, C(0), false, ML[p.model])]; if (p.compare !== p.model) ss.push(ser(p.compare, null, C(1), true, ML[p.compare]));
      legend($('#lg-chrom'), [['gain (above axis)', GAIN, false], ['loss (below axis)', LOSS, false], ...(ss.length > 1 ? [[`${ss[0].name} = filled`, SERIES_INK, false], [`${ss[1].name} = outline`, SERIES_INK, true]] : [])]);
      signedBars(el, PC, ss, { h: 280, yfmt: '~f' });

    }
  }
  function drawGroups() {
    const p = P(); const al = ok('any_cna_library'), lib = ok('libraries'); const el = $('#ch-libdots');
    const L = lib ? new Map(lib.map((r) => [r.library, r])) : null;
    const grp = (l) => (l.study === 'ADER24' ? `ADER24 ${l.diet} ${l.sex}` : `RAID25 ${l.treatment}`);
    // header Study: one study's rats and tests, or both (assay comparison only with both)
    const inSt = (l) => p.study.startsWith('joint') || l.study === p.study;
    const cats = ['ADER24 control F', 'ADER24 adenine F', 'ADER24 control M', 'ADER24 adenine M', 'RAID25 vehicle', 'RAID25 DCLK1-IN-1'].filter((c) => p.study.startsWith('joint') || c.startsWith(p.study));
    const compSt = (c) => (c.includes('ADER24') ? 'ADER24' : c.includes('RAID25') ? 'RAID25' : 'joint');
    if (!al || !L) fail(el, ['any_cna_library', 'libraries']);
    else {
      const pts = [];
      [[p.model, false, C(0)]].forEach(([m, hollow, color], k) => {
        al.filter((r) => r.model === m && r.padj === p.padj && r.chrom_set === state.gmeasure).forEach((r, i) => {
          const l = L.get(r.library); if (!l || !inSt(l)) return;
          pts.push({ cat: grp(l), v: num(r.pct_any), color, hollow, dx: (k ? 8 : -8) + ((i * 0.618) % 1 - 0.5) * 10, title: `${l.rat} · ${ML[m]}`, lines: [`${f2(num(r.pct_any))}% of ${r.n_cells} cells`, `${l.sex}, ${l.diet}${l.treatment !== 'none' ? ', ' + l.treatment : ''}`] });
        });
      });
      $('#h-libdots').textContent = `Per rat: % cells with ${state.gmeasure === 'all_autosomes' ? 'any autosomal call' : 'any autosomal call (excl. chr10/12)'} — ${ML[p.model]}, padj < ${p.padj}`;
      strip(el, cats, pts, { h: 300, rot: true, mb: 60 });
    }
    const gt = ok('group_tests'); const tb = $('#tb-tests');
    if (!gt) fail(tb, ['group_tests']);
    else {
      let r = gt.filter((x) => x.model === p.model && x.padj === p.padj);
      r = state.tscope === 'any' ? r.filter((x) => x.measure === 'any CNA') : r.filter((x) => x.measure === state.tscope);
      r = r.filter((x) => p.study.startsWith('joint') || compSt(x.comparison) === p.study);
      if (state.tcomp) r = r.filter((x) => x.comparison === state.tcomp);
      table(tb, [{ f: 'comparison' }, { f: 'chrom', label: state.tscope === 'any' ? 'chrom set' : 'chrom' }, { f: 'group1', label: 'group 1' }, { f: 'group2', label: 'group 2' },
        { f: 'n1', num: true, fmt: d3.format('d') }, { f: 'n2', num: true, fmt: d3.format('d') }, { f: 'median1', label: 'median 1 (%)', num: true, fmt: f2 }, { f: 'median2', label: 'median 2 (%)', num: true, fmt: f2 },
        { f: 'diff', num: true, fmt: f2 }, { f: 'p_mannwhitney', label: 'p', num: true, fmt: fp }, { f: 'p_adj_bh_within', label: 'p adj', num: true, fmt: fp }, { f: 'id', label: 'row id' }], r, 'id');
    }
    const pl = ok('prev_library'); const ec = $('#ch-libchrom');
    if (!pl || !L) return fail(ec, ['prev_library', 'libraries']);
    const pts = [];
    [[p.model, false, C(0)]].forEach(([m, hollow, color], k) => {
      pl.filter((r) => r.model === m && r.padj === p.padj && r.chrom === state.lchrom).forEach((r, i) => {
        const l = L.get(r.library); if (!l || !inSt(l)) return; const v = num(r['pct_' + state.lstate]);
        pts.push({ cat: grp(l), v, color, hollow, dx: (k ? 8 : -8) + ((i * 0.618) % 1 - 0.5) * 10, title: `${l.rat} · ${state.lchrom} ${state.lstate}`, lines: [`${f2(v)}% (${r[state.lstate]} of ${r.n})`, ML[m]] });
      });
    });
    $('#h-libchrom').textContent = `Per-rat ${state.lstate} calls on ${state.lchrom}`;
    if (!pts.length) return empty(ec, 'This model has no calls for that chromosome (chr10/12 are removed in the "chr10/12 removed" model).');
    strip(ec, cats, pts, { h: 280, rot: true, mb: 60 });
  }
  const EXPR_MODELS = ['gc', 'gc_chromdisp', 'uncorrected', 'uncorrected_no10_12', 'v2', 'v3'];
  function drawRna() {
    const p = P(); const dp = ok('dose_pooled'); const tb = $('#tb-dose');
    const sc = sv(state.rscope), RC = chroms(state.rscope);
    const RD = ok('rna_dot'); const LD = LOSS, LL = '#a9c8ef', GD = GAIN, GL = '#f2b8b4';
    const dget = (gt, g, cls) => { const q = RD && RD.find((x) => x.key === `${p.model}|${p.padj}|${sc}|${gt}|${g}|${cls}`); return q ? { v: num(q.v), n: num(q.n), libs: num(q.libs) } : null; };
    if (!EXPR_MODELS.includes(p.model)) { [$('#ch-rnactl'), $('#ch-rnactg'), $('#ch-dosel'), $('#ch-doseg')].forEach((e) => empty(e, `No RNA analysis was run for "${ML[p.model]}". Pick GC corrected, GC + per-chrom dispersion, uncorrected, chr10/12 removed, v2 or v3.`)); }
    else {
      $('#h-rnact').textContent = `RNA dosage support by celltype — ${ML[p.model]}, padj < ${p.padj}, ${SL[state.rscope]}`;
      if (!RD) { fail($('#ch-rnactl'), ['rna_dot']); fail($('#ch-rnactg'), ['rna_dot']); }
      else {
        const cts = [...new Set(RD.filter((x) => x.model === p.model && x.padj === p.padj && x.scope === sc && x.group_type === 'celltype').map((x) => x.group))]
          .sort((a, b) => (dget('celltype', a, 'loss_whole')?.v ?? 0) - (dget('celltype', b, 'loss_whole')?.v ?? 0));
        dotPanel($('#ch-rnactl'), cts, [{ name: 'whole chromosome', color: LD, get: (c) => dget('celltype', c, 'loss_whole') }, { name: 'sub-chromosomal (v3 windows)', color: LL, get: (c) => dget('celltype', c, 'loss_sub') }], { title: 'Losses', range: [-1.6, 0.1], ref: -1, refLab: '1 copy lost' });
        dotPanel($('#ch-rnactg'), cts, [{ name: 'whole chromosome', color: GD, get: (c) => dget('celltype', c, 'gain_whole') }, { name: 'sub-chromosomal (v3 windows)', color: GL, get: (c) => dget('celltype', c, 'gain_sub') }], { title: 'Gains', range: [-0.2, 0.8], ref: 0.585, refLab: '1 copy gained' });
        legend($('#lg-rnact'), [['loss, whole chromosome', LD], ['loss, sub-chromosomal', LL], ['gain, whole chromosome', GD], ['gain, sub-chromosomal', GL]]);
      }
      $('#h-dose').textContent = `RNA dosage by chromosome — ${ML[p.model]}, padj < ${p.padj}, ${SL[state.rscope]}`;
      if (!dp) { fail($('#ch-dosel'), ['dose_pooled']); fail($('#ch-doseg'), ['dose_pooled']); }
      else {
        const r = dp.filter((x) => x.model === p.model && x.padj === p.padj && x.scope === sc);
        const whole = (c, s) => { const q = r.find((x) => x.chrom === c); return q && !isNaN(num(q['mean_rel_' + s])) ? { v: num(q['mean_rel_' + s]), n: num(q['n_cells_' + s]), libs: num(q['n_libs_' + s]), extra: `p adj ${fp(num(q[`p_${s}_t_adj`]))}` } : null; };
        dotPanel($('#ch-dosel'), RC, [{ name: 'whole chromosome', color: LD, get: (c) => whole(c, 'loss') }, { name: 'sub-chromosomal (v3 windows)', color: LL, get: (c) => dget('chrom', c, 'loss_sub') }], { title: 'Losses', range: [-1.6, 0.1], ref: -1, refLab: '1 copy lost', ml: 50 });
        dotPanel($('#ch-doseg'), RC, [{ name: 'whole chromosome', color: GD, get: (c) => whole(c, 'gain') }, { name: 'sub-chromosomal (v3 windows)', color: GL, get: (c) => dget('chrom', c, 'gain_sub') }], { title: 'Gains', range: [-0.2, 0.8], ref: 0.585, refLab: '1 copy gained', ml: 50 });
        legend($('#lg-dose'), [['loss, whole chromosome', LD], ['loss, sub-chromosomal', LL], ['gain, whole chromosome', GD], ['gain, sub-chromosomal', GL]]);
      }
    }
    if (dp) {
      table(tb, [{ f: 'chrom' }, { f: 'n_libs_loss', label: 'libs loss', num: true }, { f: 'n_cells_loss', label: 'cells loss', num: true }, { f: 'mean_rel_loss', label: 'loss log2', num: true, fmt: f2 }, { f: 'p_loss_t_adj', label: 'p adj loss', num: true, fmt: fp },
        { f: 'n_libs_gain', label: 'libs gain', num: true }, { f: 'n_cells_gain', label: 'cells gain', num: true }, { f: 'mean_rel_gain', label: 'gain log2', num: true, fmt: f2 }, { f: 'p_gain_t_adj', label: 'p adj gain', num: true, fmt: fp },
        { f: 'slope_per_copy', label: 'slope/copy', num: true, fmt: f2 }, { f: 'p_slope_adj', label: 'p adj slope', num: true, fmt: fp }, { f: 'key', label: 'row id' }],
        dp.filter((x) => x.model === p.model && x.padj === p.padj && x.scope === sc && RC.includes(x.chrom)).sort((a, b) => CHR.indexOf(a.chrom) - CHR.indexOf(b.chrom)), 'key');
    }
    const lr = ok('library_chrom_rna'); const el2 = $('#ch-librna');
    if (!lr) fail(el2, ['library_chrom_rna']);
    else {
      const r = lr.filter((x) => x.model === p.model && x.padj_thr === p.padj && (sc === 'joint' || x.study === sc) && x.state !== 'neutral' && RC.includes(x.chrom));
      if (!r.length) empty(el2, 'No library-level rows for this selection.');
      else strip(el2, RC, r.map((q) => ({ cat: q.chrom, v: num(q.rel), color: q.state === 'loss' ? C(0) : C(3), dx: (q.state === 'loss' ? -5 : 5), title: `${q.library.split('-')[1]} · ${q.chrom} ${q.state}`, lines: [`${f2(num(q.rel))} log2, ${q.n} cells`] })),
        { h: 280, refs: [-1, 0.585], xfmt: (c) => c.replace('chr', ''), r: 3 });
    }
  }
  function drawGenes() {
    const p = P(); const g = ok('genes'), ct = ok('cis_trans');
    const tb = $('#tb-genes'), t2 = $('#tb-cistrans'); const GM = { v1: 'gc_chromdisp', v1p05: 'gc_chromdisp', v2: 'v2', v2p05: 'v2', v3: 'v3', v3p05: 'v3' }[state.cmodel], GP = state.cmodel.endsWith('p05') ? '0.05' : '0.001'; const v1only = !GM;
    [tb, t2].forEach((t) => (t.closest('.card').hidden = v1only)); $('#n-genesv1').hidden = !v1only;
    if (v1only) return;
    if (!ct) fail(t2, ['cis_trans']);
    else {
      let r = ct.filter((x) => x.model === GM && x.padj_thr === GP && x.scope === sv(state.gscope) && x.analysis === state.gan && noTenTwelve(state.gscope, x.cna_chrom));
      if (state.gstate) r = r.filter((x) => x.cna_state === state.gstate);
      table(t2, [{ f: 'cna_chrom', label: 'CNA chrom' }, { f: 'cna_state', label: 'state' }, { f: 'n_libraries', label: 'libs', num: true }, { f: 'n_cis_genes', label: 'cis genes', num: true },
        { f: 'median_lfc_cis', label: 'median LFC cis', num: true, fmt: f2 }, { f: 'median_lfc_trans', label: 'median LFC trans', num: true, fmt: f2 }, { f: 'p_cis_vs_trans', label: 'p cis vs trans', num: true, fmt: fp },
        { f: 'n_sig_cis_down', label: 'sig cis down', num: true }, { f: 'n_sig_cis_up', label: 'sig cis up', num: true }, { f: 'n_sig_trans', label: 'sig trans', num: true }, { f: 'key', label: 'row id' }],
        r.sort((a, b) => CHR.indexOf(a.cna_chrom) - CHR.indexOf(b.cna_chrom)), 'key');
    }
    if (!g) return fail(tb, ['genes']);
    let r = g.filter((x) => x.model === GM && x.padj_thr === GP && x.scope === sv(state.gscope) && x.analysis === state.gan && noTenTwelve(state.gscope, x.cna_chrom));
    if (state.gstate) r = r.filter((x) => x.cna_state === state.gstate);
    if (state.gcis) r = r.filter((x) => (x.cis === 'True') === (state.gcis === 'cis'));
    if (state.gq) { const q = state.gq.toLowerCase(); r = r.filter((x) => x.gene.toLowerCase().includes(q) || x.cna_chrom === q || x.gene_chrom === q); }
    if (!sortState['tb-genes']) r = r.slice().sort((a, b) => num(a.padj) - num(b.padj));
    $('#h-genes').textContent = `Significant genes (DESeq2 padj < 0.05): ${d3.format(',')(r.length)} rows`;
    table(tb, [{ f: 'gene' }, { f: 'gene_chrom', label: 'gene chrom' }, { f: 'cna_chrom', label: 'CNA chrom' }, { f: 'cna_state', label: 'state' }, { f: 'cis' },
      { f: 'log2FoldChange', label: 'log2FC', num: true, fmt: f2 }, { f: 'padj', num: true, fmt: fp }, { f: 'baseMean', num: true, fmt: d3.format('.1f') }, { f: 'id', label: 'row id' }], r, 'id');
  }
  function drawCtGenes() {
    const cg = ok('ws_ct_genes'), cs = ok('ws_ct_genes_summary'); const tb = $('#tb-ctgenes'), nt = $('#n-ctgenes');
    if (!cg || !cs) { nt.textContent = ''; return fail(tb, ['ws_ct_genes', 'ws_ct_genes_summary'].filter((d) => !ok(d))); }
    const terms = state.gcct.toLowerCase().split(',').map((s) => s.trim()).filter(Boolean);
    const ctOk = (c) => !terms.length || terms.some((t) => c.toLowerCase().includes(t));
    const gq = state.gcgene.trim().toLowerCase();
    let r = cg.filter((x) => x.scope === state.gcstudy && x.comparison === state.gccmp && ctOk(x.celltype) && (!gq || x.gene.toLowerCase().includes(gq)));
    if (state.gcdir) r = r.filter((x) => (num(x.log2FoldChange) > 0) === (state.gcdir === 'up'));
    if (!sortState['tb-ctgenes']) r = r.slice().sort((a, b) => num(a.padj) - num(b.padj));
    $('#h-ctgenes').textContent = `Genes up or down with somatic CNA within each celltype: ${d3.format(',')(r.length)} rows${r.length > 2000 ? ' (first 2,000 shown; narrow with the filters)' : ''}`;
    const sm = cs.filter((x) => x.scope === state.gcstudy && x.comparison === state.gccmp && ctOk(x.celltype)).sort((a, b) => a.celltype.localeCompare(b.celltype));
    const fmt = d3.format(',');
    nt.textContent = !sm.length ? `No celltype${terms.length ? ' matching "' + state.gcct + '"' : ''} had enough called cells to test in ${SL[state.gcstudy]}.`
      : 'Tested: ' + sm.map((x) => `${x.celltype} (${x.n_libraries} rats, ${fmt(num(x.n_cna_cells))} vs ${fmt(num(x.n_neutral_cells))} cells, ${x.n_up} up / ${x.n_down} down)`).join('; ') + '.';
    table(tb, [{ f: 'celltype' }, { f: 'gene' }, { f: 'gene_chrom', label: 'gene chrom' }, { f: 'log2FoldChange', label: 'log2FC (CNA / neutral)', num: true, fmt: f2 },
      { f: 'padj', num: true, fmt: fp }, { f: 'baseMean', num: true, fmt: d3.format('.1f') }, { f: 'cis_frac', label: "% CNA cells, gene's chrom", num: true, fmt: (v) => d3.format('.1f')(v * 100) },
      { f: 'n_libraries', label: 'rats', num: true }, { f: 'n_cna_cells', label: 'CNA cells', num: true, fmt }, { f: 'n_neutral_cells', label: 'neutral cells', num: true, fmt }, { f: 'key', label: 'row id' }], r, 'key');
  }
  function drawBurdenGenes() {
    const bg = ok('ws_burden_genes'), bs = ok('ws_burden_genes_summary'); const tb = $('#tb-bgenes'), nt = $('#n-bgenes');
    if (!bg || !bs) { nt.textContent = ''; return fail(tb, ['ws_burden_genes', 'ws_burden_genes_summary'].filter((d) => !ok(d))); }
    const terms = state.gbct.toLowerCase().split(',').map((s) => s.trim()).filter(Boolean);
    const ctOk = (c) => !terms.length || terms.some((t) => c.toLowerCase().includes(t));
    const gq = state.gbgene.trim().toLowerCase();
    let r = bg.filter((x) => x.scope === state.gbstudy && ctOk(x.celltype) && (!gq || x.gene.toLowerCase().includes(gq)));
    if (state.gbdir) r = r.filter((x) => (num(x.log2FoldChange) > 0) === (state.gbdir === 'up'));
    if (!sortState['tb-bgenes']) r = r.slice().sort((a, b) => num(a.padj) - num(b.padj));
    $('#h-bgenes').textContent = `Genes associated with high vs low somatic CNA burden: ${d3.format(',')(r.length)} rows${r.length > 2000 ? ' (first 2,000 shown; narrow with the filters)' : ''}`;
    const sm = bs.filter((x) => x.scope === state.gbstudy && ctOk(x.celltype)).sort((a, b) => a.celltype.localeCompare(b.celltype));
    const fmt = d3.format(',');
    nt.textContent = !sm.length ? `No celltype${terms.length ? ' matching "' + state.gbct + '"' : ''} had enough rats to test in ${SL[state.gbstudy]}.`
      : `Burden range of rats tested: ${f2(d3.min(sm, (x) => num(x.burden_min)))}–${f2(d3.max(sm, (x) => num(x.burden_max)))}% of cells. Tested: ` + sm.map((x) => `${x.celltype} (${x.n_libraries} rats, ${fmt(num(x.n_cells))} cells, ${x.n_up} high / ${x.n_down} low)`).join('; ') + '.';
    table(tb, [{ f: 'celltype' }, { f: 'gene' }, { f: 'gene_chrom', label: 'gene chrom' }, { f: 'log2FoldChange', label: 'log2FC per +1% burden', num: true, fmt: d3.format('.3f') },
      { f: 'lfc_range', label: 'log2FC lowest → highest rat', num: true, fmt: f2 }, { f: 'padj', num: true, fmt: fp }, { f: 'baseMean', num: true, fmt: d3.format('.1f') },
      { f: 'n_libraries', label: 'rats', num: true }, { f: 'n_cells', label: 'cells', num: true, fmt }, { f: 'key', label: 'row id' }], r, 'key');
  }
  function drawDosageGenes() {
    const dg = ok('ws_dosage_genes'), ds = ok('ws_dosage_genes_summary'); const tb = $('#tb-dgenes'), nt = $('#n-dgenes');
    if (!dg || !ds) { nt.textContent = ''; return fail(tb, ['ws_dosage_genes', 'ws_dosage_genes_summary'].filter((d) => !ok(d))); }
    const sc = state.gdstudy.startsWith('joint') ? 'joint' : state.gdstudy, ex = state.gdstudy === 'joint_excl';
    const terms = state.gdct.toLowerCase().split(',').map((s) => s.trim()).filter(Boolean);
    const ctOk = (c) => !terms.length || terms.some((t) => c.toLowerCase().includes(t));
    const gq = state.gdgene.trim().toLowerCase();
    const sig = (v) => v !== '' && num(v) < 0.05;
    let r = dg.filter((x) => x.scope === sc && ctOk(x.celltype) && (!gq || x.gene.toLowerCase().includes(gq)) && !(ex && (x.chrom === 'chr10' || x.chrom === 'chr12')));
    if (state.gddir === 'loss') r = r.filter((x) => sig(x.padj_cis_loss) && num(x.log2FoldChange_loss) < 0);
    if (state.gddir === 'gain') r = r.filter((x) => sig(x.padj_cis_gain) && num(x.log2FoldChange_gain) > 0);
    if (state.gddir === 'both') r = r.filter((x) => num(x.log2FoldChange_loss) < 0 && num(x.log2FoldChange_gain) > 0);
    const best = (x) => Math.min(x.padj_cis_loss === '' ? 1 : num(x.padj_cis_loss), x.padj_cis_gain === '' ? 1 : num(x.padj_cis_gain));
    if (!sortState['tb-dgenes']) r = r.slice().sort((a, b) => best(a) - best(b));
    $('#h-dgenes').textContent = `Dosage-sensitive genes: down with loss, up with gain of their own chromosome: ${d3.format(',')(r.length)} rows${r.length > 2000 ? ' (first 2,000 shown)' : ''}`;
    const sm = ds.filter((x) => x.scope === sc && ctOk(x.celltype));
    const cts = [...new Set(sm.map((x) => x.celltype))].sort(); const fmt = d3.format(',');
    const part = (ct, st) => { const q = sm.find((x) => x.celltype === ct && x.state === st); return q ? `${st} ${q.n_chroms} chrom, ${fmt(num(q.n_cis_cells))} cells, ${fmt(num(q.n_genes))} genes, median log2FC ${f2(num(q.median_lfc))}, ${q.n_sig} sig` : `${st} not testable`; };
    nt.textContent = !cts.length ? `No celltype${terms.length ? ' matching "' + state.gdct + '"' : ''} had enough called cells per chromosome in ${SL[state.gdstudy]}.`
      : 'Tested: ' + cts.map((ct) => `${ct} (${part(ct, 'loss')}; ${part(ct, 'gain')})`).join('; ') + '.';
    table(tb, [{ f: 'celltype' }, { f: 'gene' }, { f: 'chrom' }, { f: 'log2FoldChange_loss', label: 'loss log2FC', num: true, fmt: f2 }, { f: 'padj_cis_loss', label: 'loss padj', num: true, fmt: fp },
      { f: 'log2FoldChange_gain', label: 'gain log2FC', num: true, fmt: f2 }, { f: 'padj_cis_gain', label: 'gain padj', num: true, fmt: fp }, { f: 'pvalue_gain', label: 'gain p', num: true, fmt: fp },
      { f: 'baseMean_loss', label: 'baseMean', num: true, fmt: d3.format('.1f') }, { f: 'n_rats_loss', label: 'rats (loss)', num: true }, { f: 'n_cis_cells_loss', label: 'loss cells', num: true },
      { f: 'n_rats_gain', label: 'rats (gain)', num: true }, { f: 'n_cis_cells_gain', label: 'gain cells', num: true }, { f: 'key', label: 'row id' }], r, 'key');
  }
  const ADJ = [['', 'full'], ['_nogc', 'depth + promoter'], ['_noprom', 'depth only'], ['_naive', 'naive'], ['_cvg', 'chromVAR full'], ['_cvp', 'chromVAR + promoter'], ['_cvd', 'chromVAR depth only']];
  function drawMotifs() {
    const p = P(); const mo = ok('ws_motif'), qc = ok('ws_motif_qc');
    $('#n-mstudy').textContent = p.study === 'ADER24' ? 'ADER24 has no ATAC data (DEFND-seq), so every result on this tab is RAID25 (6 rats); the Study selector does not apply here.' : 'All results on this tab are RAID25 (6 rats); ADER24 has no ATAC data.';
    const ms = $('#c-mct');
    if (mo) {
      const cts = ['ALL', ...[...new Set(mo.filter((x) => x.comparison === state.mcmp && x.celltype !== 'ALL').map((x) => x.celltype))].sort()];
      if (ms.options.length !== cts.length || [...ms.options].some((o, i) => o.value !== cts[i])) { ms.replaceChildren(...cts.map((c) => new Option(c === 'ALL' ? 'all celltypes pooled' : c, c))); }
      if (!cts.includes(state.mct)) state.mct = 'ALL'; ms.value = state.mct;
    }
    const sfx = state.madj, eff = 'mean_effect' + sfx, pc = 'p' + sfx, pa = 'padj' + sfx;
    const ea = $('#ch-madj'), ev = $('#ch-mvol'), tq = $('#tb-mqc'), tb = $('#tb-motif');
    if (!mo) { [ea, ev, tb].forEach((e) => fail(e, ['ws_motif'])); }
    else {
      const sel = mo.filter((x) => x.comparison === state.mcmp && x.celltype === state.mct);
      const cats = ADJ.map((a) => a[1]);
      const cnt = (sf, sg) => sel.filter((x) => x['padj' + sf] !== '' && num(x['padj' + sf]) < 0.05 && Math.sign(num(x['mean_effect' + sf])) === sg).length;
      legend($('#lg-madj'), [['up in CNA cells', C(3)], ['down in CNA cells', C(0)]]);
      const ser = (sg, name, color) => ({ name, color, outline: false, vals: new Map(ADJ.map(([sf, l]) => [l, [{ v: sg * cnt(sf, sg), label: `${name}: ${cnt(sf, sg)} of ${sel.length} motifs at padj < 0.05` }]])) });
      $('#h-madj').textContent = `Significant motifs by adjustment — ${state.mct === 'ALL' ? 'all celltypes' : state.mct}, ${state.mcmp}`;
      if (!sel.length) empty(ea, 'Not testable (fewer than 3 rats with enough called cells).'); else signedBars(ea, cats, [ser(1, 'up', C(3)), ser(-1, 'down', C(0))], { h: 240, yfmt: 'd' });
      d3.select(ea).selectAll('.tick text').filter((d) => typeof d === 'number').text((d) => Math.abs(d));
      legend($('#lg-mvol'), [['up, padj < 0.05', C(3)], ['down, padj < 0.05', C(0)], ['not significant', 'var(--cds-chart-muted)']]);
      const pts = sel.filter((x) => x[pc] !== '').map((x) => { const s = x[pa] !== '' && num(x[pa]) < 0.05; const e = num(x[eff]);
        return { x: e, y: -Math.log10(num(x[pc])), color: s ? (e > 0 ? C(3) : C(0)) : 'var(--cds-chart-muted)', z: s ? 1 : 0, title: `${x.tf} (${x.motif})`,
          lines: [`${sfx.startsWith('_cv') ? 'z difference' : 'log2 effect'} ${d3.format('+.3f')(e)}`, `p ${fp(num(x[pc]))}, padj ${fp(num(x[pa]))}`, `${x.n_rats} rats, ${x.n_cna_cells} CNA cells`] }; });
      if (!pts.length) empty(ev, 'Not testable.'); else { const mx = d3.max(pts, (q) => Math.abs(q.x)) || 0.01; scatter(ev, pts, { h: 240, xd: [-mx, mx], yd: [0, Math.max(2, d3.max(pts, (q) => q.y))], xl: sfx.startsWith('_cv') ? 'chromVAR z-score difference (CNA vs neutral)' : 'log2 change in motif read share (CNA vs neutral)', yl: '−log10 p', vrefs: [0], r: 2.8, xfmt: '+.2f' }); }
      const terms = state.mctq.toLowerCase().split(',').map((s) => s.trim()).filter(Boolean), tq2 = state.mtf.trim().toLowerCase();
      let r = mo.filter((x) => x.comparison === state.mcmp && (!terms.length || terms.some((t) => x.celltype.toLowerCase().includes(t))) && (!tq2 || x.tf.toLowerCase().includes(tq2) || x.motif.toLowerCase().includes(tq2)));
      if (state.msig !== 'all') r = r.filter((x) => x[state.msig + sfx] !== '' && num(x[state.msig + sfx]) < 0.05);
      if (!sortState['tb-motif']) r = r.slice().sort((a, b) => num(a[pc]) - num(b[pc]));
      $('#h-mtab').textContent = `Motif results (${ADJ.find((a) => a[0] === sfx)[1]} adjustment, ${state.mcmp}): ${d3.format(',')(r.length)} rows${r.length > 2000 ? ' (first 2,000 shown)' : ''}`;
      table(tb, [{ f: 'celltype' }, { f: 'tf', label: 'TF' }, { f: 'motif' }, { f: 'family' }, { f: eff, label: sfx.startsWith('_cv') ? 'z difference' : 'log2 effect', num: true, fmt: d3.format('+.3f') }, { f: pc, label: 'p', num: true, fmt: fp }, { f: pa, label: 'padj', num: true, fmt: fp },
        { f: 'mean_effect_naive', label: 'naive effect', num: true, fmt: d3.format('+.3f') }, { f: 'frac_rats_same_sign', label: 'rats same sign', num: true, fmt: d3.format('.0%') },
        { f: 'n_rats', label: 'rats', num: true }, { f: 'n_cna_cells', label: 'CNA cells', num: true, fmt: d3.format(',') }, { f: 'n_peaks', label: 'motif peaks', num: true, fmt: d3.format(',') }, { f: 'key', label: 'row id' }], r, 'key');
    }
    if (!qc) fail(tq, ['ws_motif_qc']);
    else table(tq, [{ f: 'celltype' }, { f: 'n_rats', label: 'rats', num: true }, { f: 'n_cna_cells', label: 'CNA cells', num: true, fmt: d3.format(',') }, { f: 'n_neutral_cells', label: 'neutral cells', num: true, fmt: d3.format(',') },
      { f: 'log2_reads_cna', label: 'log2 reads CNA', num: true, fmt: f2 }, { f: 'log2_reads_neutral', label: 'log2 reads neutral', num: true, fmt: f2 },
      { f: 'prom_frac_cna', label: 'promoter frac CNA', num: true, fmt: f3 }, { f: 'prom_frac_neutral', label: 'promoter frac neutral', num: true, fmt: f3 },
      { f: 'gc_bias_cna', label: 'GC bias CNA', num: true, fmt: f3 }, { f: 'gc_bias_neutral', label: 'GC bias neutral', num: true, fmt: f3 }, { f: 'key', label: 'row id' }],
      qc.filter((x) => x.comparison === state.mcmp).sort((a, b) => (a.celltype === 'ALL' ? -1 : b.celltype === 'ALL' ? 1 : a.celltype.localeCompare(b.celltype))), 'key');
  }
  const MDE = { cis: 'chromosome-specific', rel: 'relative', abs: 'absolute' };
  function drawMotifDosage() {
    const md = ok('ws_motif_dosage'), sm = ok('ws_motif_dosage_summary'); const tb = $('#tb-mdos'), ts = $('#tb-mdsum'), eg = $('#ch-mdgc'), ev = $('#ch-mdvol');
    if (!md || !sm) { [tb, ts, eg, ev].forEach((e) => fail(e, ['ws_motif_dosage', 'ws_motif_dosage_summary'].filter((d) => !ok(d)))); $('#n-mdos').textContent = ''; return; }
    const e = state.mdeff, st = state.mdst, lf = 'lfc_' + e, pc = 'p_' + e, pa = 'padj_' + e, f3s = d3.format('+.3f'), fmt = d3.format(',');
    const sg = (x, c) => x[c] !== '' && num(x[c]) < 0.05;
    const ss = sm.filter((x) => x.state === st);
    const sel = $('#c-mdcts'), cts = ss.map((x) => x.celltype).sort();
    if (sel.options.length !== cts.length || [...sel.options].some((o, i) => o.value !== cts[i])) sel.replaceChildren(...cts.map((c) => new Option(c, c)));
    if (!cts.includes(state.mdcts)) state.mdcts = cts.includes('FIB') ? 'FIB' : cts[0] || ''; sel.value = state.mdcts;
    $('#n-mdos').textContent = !ss.length ? `No celltype had ≥ 3 rats with enough cells called ${st} on any chromosome.`
      : `Cells with a ${st}: chromosome-wide ATAC change in called vs neutral cells (median over chromosomes) ranges ${f2(d3.min(ss, (x) => num(x.chrom_lfc)))} to ${f2(d3.max(ss, (x) => num(x.chrom_lfc)))} log2. Counts below are motifs with padj < 0.05, all chromosomes combined (per-chromosome tests in brackets); ρ GC = Spearman correlation of the motif effect with its peaks' GC content.`;
    table(ts, [{ f: 'celltype' }, { f: 'n_chroms', label: 'chromosomes', num: true }, { f: 'n_rats', label: 'rats (max)', num: true }, { f: 'n_cis_cells', label: 'called cells', num: true, fmt },
      { f: 'chrom_lfc', label: 'chromosome ATAC log2FC', num: true, fmt: f2 },
      ...['cis', 'rel', 'abs'].flatMap((k) => [{ f: 'n_sig_' + k, label: `${MDE[k]}: sig (up) [per chrom]`, num: true, fmt: (v, r) => `${v} (${r['n_up_' + k]}) [${r['n_sig_chrom_' + k]}]` }, { f: 'rho_gc_' + k, label: `${MDE[k]}: ρ GC`, num: true, fmt: f2 }]),
      { f: 'key', label: 'row id' }], ss, 'key');
    const leg = [['up, padj < 0.05', C(3)], ['down, padj < 0.05', C(0)], ['not significant', 'var(--cds-chart-muted)']];
    const pt = (x, xv, yv) => { const s = sg(x, pa), v = num(x[lf]); return { x: xv, y: yv, color: s ? (v > 0 ? C(3) : C(0)) : 'var(--cds-chart-muted)', z: s ? 1 : 0, title: `${x.tf} (${x.motif}) ${x.chrom}`,
      lines: [`${MDE[e]} log2FC ${f3s(v)}`, `p ${fp(num(x[pc]))}, padj ${fp(num(x[pa]))}`, `peak GC ${d3.format('.1f')(num(x.motif_peak_gc))}%`, `${x.n_rats} rats, ${fmt(num(x.n_cis_cells))} called cells`] }; };
    const ga = md.filter((x) => x.celltype === state.mdcts && x.state === st && x.chrom === 'all' && x[lf] !== '');
    legend($('#lg-mdgc'), leg); legend($('#lg-mdvol'), leg);
    $('#h-mdgc').textContent = `Motif dosage effect vs motif GC content — ${state.mdcts || 'none'}, ${st}, ${MDE[e]}`;
    if (!ga.length) empty(eg, 'Not testable.'); else scatter(eg, ga.map((x) => pt(x, num(x.motif_peak_gc), num(x[lf]))), { h: 240, xl: 'mean GC % of the motif\'s peaks', yl: `${MDE[e]} log2FC`, hrefs: [0], r: 2.6, yfmt: '+.2f' });
    const gv = md.filter((x) => x.celltype === state.mdcts && x.state === st && x.chrom === state.mdchr && x[pc] !== '');
    $('#h-mdvol').textContent = `Effect vs significance — ${state.mdcts || 'none'}, ${st}, ${state.mdchr === 'all' ? 'all chromosomes' : state.mdchr}`;
    if (!gv.length) empty(ev, state.mdchr === 'all' ? 'Not testable.' : `No stored rows for ${state.mdchr} (not testable, or no motif with p < 0.05).`);
    else { const mx = d3.max(gv, (q) => Math.abs(num(q[lf]))) || 0.1; scatter(ev, gv.map((x) => pt(x, num(x[lf]), -Math.log10(Math.max(num(x[pc]), 1e-300)))), { h: 240, xd: [-mx, mx], yl: '−log10 p', xl: `${MDE[e]} log2FC (called vs neutral)`, vrefs: [0], r: 2.6, xfmt: '+.2f' }); }
    const terms = state.mdct.toLowerCase().split(',').map((t) => t.trim()).filter(Boolean), tq = state.mdtf.trim().toLowerCase();
    let r = md.filter((x) => x.state === st && x.chrom === state.mdchr && (!terms.length || terms.some((t) => x.celltype.toLowerCase().includes(t))) && (!tq || x.tf.toLowerCase().includes(tq) || x.motif.toLowerCase().includes(tq) || x.family.toLowerCase().includes(tq)));
    if (state.mdsig !== 'all') r = r.filter((x) => sg(x, state.mdsig + '_' + e));
    if (!sortState['tb-mdos']) r = r.slice().sort((a, b) => num(a[pc]) - num(b[pc]));
    $('#h-mdtab').textContent = `Motif dosage results (${MDE[e]}, ${st}, ${state.mdchr === 'all' ? 'all chromosomes' : state.mdchr}): ${fmt(r.length)} rows${r.length > 2000 ? ' (first 2,000 shown)' : ''}`;
    table(tb, [{ f: 'celltype' }, { f: 'tf', label: 'TF' }, { f: 'motif' }, { f: 'family' }, { f: 'chrom' },
      { f: lf, label: `${MDE[e]} log2FC`, num: true, fmt: f3s }, { f: pc, label: 'p', num: true, fmt: fp }, { f: pa, label: 'padj', num: true, fmt: fp },
      ...['cis', 'rel', 'abs'].filter((k) => k !== e).map((k) => ({ f: 'lfc_' + k, label: `${MDE[k]} log2FC`, num: true, fmt: f3s })),
      { f: 'frac_chrom_same_sign_cis', label: 'chromosomes same sign (chrom-specific)', num: true, fmt: d3.format('.0%') }, { f: 'n_chrom', label: 'chromosomes', num: true },
      { f: 'motif_peak_gc', label: 'peak GC %', num: true, fmt: d3.format('.1f') }, { f: 'n_peaks', label: 'motif peaks on chrom', num: true, fmt },
      { f: 'n_rats', label: 'rats', num: true }, { f: 'n_cis_cells', label: 'called cells', num: true, fmt }, { f: 'key', label: 'row id' }], r, 'key');
  }
  function drawCalib() {
    const p = P(); const nc = ok('null_calibration'); const el = $('#ch-null'), tb = $('#tb-null');
    const col = `pct_called_padj${p.padj}`;
    if (!nc) { fail(el, ['null_calibration']); fail(tb, ['null_calibration']); }
    else {
      const models = [...new Set(nc.map((r) => r.model))];
      const vals = new Map(models.map((m) => [m, ['ADER24', 'RAID25'].map((st) => { const q = nc.find((r) => r.model === m && r.study === st); return q ? { v: num(q[col]), st, label: `${st}: ${f3(num(q[col]))}% of ${d3.format(',')(num(q.n_tests))} tests; obs/exp at p<0.001 = ${f2(num(q['obs_exp_p0.001']))}` } : null; }).filter(Boolean)]));
      const ss = ['ADER24', 'RAID25'].map((st, i) => ({ name: st, color: C(i), outline: false, vals: new Map(models.map((m) => [m, vals.get(m).filter((d) => d.st === st)])) }));
      signedBars(el, models, ss, { h: 240, yfmt: '~f' });
      d3.select(el).selectAll('.tick text').filter((d) => typeof d === 'string').text((d) => d.replace('null', '').replace('_', ' ').replace('_', ' '));
      table(tb, [{ f: 'model' }, { f: 'study' }, { f: 'n_tests', label: 'tests', num: true, fmt: d3.format(',') }, { f: 'obs_exp_p0.001', label: 'obs/exp p<0.001', num: true, fmt: f2 },
        { f: 'pct_called_padj0.05', label: '% called padj<0.05', num: true, fmt: f3 }, { f: 'pct_called_padj0.001', label: '% padj<0.001', num: true, fmt: f3 }, { f: 'pct_called_padj1e-06', label: '% padj<1e-6', num: true, fmt: f3 }, { f: 'key', label: 'row id' }], nc, 'key');
    }
    const gc = ok('gc_by_chrom'); const eg = $('#ch-gcchrom');
    if (!gc) fail(eg, ['gc_by_chrom']);
    else {
      const cats = [...CHR, 'chrY'];
      // re-draw with zoomed axis: GC differences are small
      const { svg, w, h, tip } = svgIn(eg, 220);
      const x = d3.scaleBand(cats, [40, w - 4]).padding(0.2); const yy = d3.scaleLinear([38, 47.5], [h - 22, 8]);
      axis(svg.append('g').attr('transform', 'translate(40,0)'), d3.axisLeft(yy).ticks(5)).select('.domain').remove();
      axis(svg.append('g').attr('transform', `translate(0,${h - 22})`), d3.axisBottom(x).tickFormat((c) => c.replace('chr', '')));
      gc.forEach((q) => { if (x(q.chrom) == null) return; const hi = ['chr10', 'chr12', 'chr19', 'chr20'].includes(q.chrom);
        svg.append('rect').attr('x', x(q.chrom)).attr('width', x.bandwidth()).attr('y', yy(num(q.GC_pct))).attr('height', yy(38) - yy(num(q.GC_pct))).attr('rx', 2).attr('fill', hi ? C(0) : 'var(--cds-chart-muted)')
          .on('mousemove', (ev) => tipShow(tip, eg, ev, q.chrom, [`${f2(num(q.GC_pct))}% GC (rank ${q.rank})`])).on('mouseleave', () => tipHide(tip)); });
      svg.append('text').attr('x', w - 4).attr('y', 12).attr('text-anchor', 'end').attr('fill', 'var(--color-fg-muted)').style('font-size', 'var(--cds-font-size-caption)').text('axis starts at 38%');
    }
    const sp = ok('chrom_spread'); const es = $('#ch-spread');
    if (!sp) fail(es, ['chrom_spread']);
    else {
      const r = sp.filter((x) => (sv(p.study) === 'joint' || x.study === p.study) && noTenTwelve(p.study, x.chrom)); const SC = chroms(p.study);
      const med = (inp, c) => d3.median(r.filter((x) => x.input === inp && x.chrom === c), (d) => num(d.robust_sd_log2));
      legend($('#lg-spread'), [['uncorrected', C(1), true], ['GC corrected', C(0), false]]);
      strip(es, SC, SC.flatMap((c) => [['uncorrected', C(1), true, -4], ['gc', C(0), false, 4]].map(([inp, color, hollow, dx]) => ({ cat: c, v: med(inp, c), color, hollow, dx, title: `${c} · ${inp}`, lines: [`median robust SD ${f2(med(inp, c))} log2`] }))),
        { h: 240, xfmt: (c) => c.replace('chr', '') });
    }
    const sl = ok('gc_slope_by_library'); const e3 = $('#ch-slope');
    if (!sl) fail(e3, ['gc_slope_by_library']);
    else {
      const libs = sl.map((r) => r.library).sort();
      strip(e3, libs, sl.flatMap((r) => [['median_abs_slope_raw', C(1), true, 'raw'], ['median_abs_slope_corrected', C(0), false, 'corrected']].map(([f, color, hollow, lab]) => ({ cat: r.library, v: num(r[f]), color, hollow, dx: 0, title: r.library, lines: [`${lab}: ${f3(num(r[f]))}`] }))),
        { h: 260, rot: true, mb: 70, xfmt: (l) => l.split('-').slice(0, 2).join('-') });
    }
    const bd = ok('bin_dispersion_gc'); const e4 = $('#ch-bins');
    if (!bd) fail(e4, ['bin_dispersion_gc']);
    else {
      const r = bd.filter((x) => (sv(p.study) === 'joint' || x.study === p.study) && x.chrom !== 'chrY' && num(x.disp) > 0 && noTenTwelve(p.study, x.chrom));
      const colr = (c) => (c === 'chr10' ? C(0) : c === 'chr12' ? C(3) : 'var(--cds-chart-muted)');
      legend($('#lg-bins'), [['chr10', C(0)], ['chr12', C(3)], ['other', 'var(--cds-chart-muted)']]);
      scatter(e4, r.map((q) => ({ x: num(q.gc) * 100, y: num(q.disp), color: colr(q.chrom), z: q.chrom === 'chr10' || q.chrom === 'chr12' ? 1 : 0, title: `${q.study} ${q.chrom}:${d3.format(',')(num(q.start))}`, lines: [`GC ${f1(num(q.gc) * 100)}%`, `dispersion ${f2(num(q.disp))}`] })),
        { h: 260, ylog: true, xl: 'bin GC %', yl: 'dispersion (log)', r: 2.2, op: 0.6 });
    }
    const au = ok('gc_slope_auc'); const t3 = $('#tb-auc');
    if (!au) fail(t3, ['gc_slope_auc']);
    else table(t3, [{ f: 'model' }, { f: 'study' }, { f: 'chrom' }, { f: 'state' }, { f: 'n', label: 'called cells', num: true }, { f: 'auc_gc_slope', label: 'AUC', num: true, fmt: f2 }, { f: 'key', label: 'row id' }],
      au.filter((x) => (sv(p.study) === 'joint' || x.study === p.study) && noTenTwelve(p.study, x.chrom) && (x.model === p.model || x.model === p.compare)).sort((a, b) => CHR.indexOf(a.chrom) - CHR.indexOf(b.chrom) || (a.state > b.state ? 1 : -1) || (a.model > b.model ? 1 : -1)), 'key');
  }
  // ---------- fragment distributions (locked call set; build_ratio_hist.py) ----------
  const DFIT = ['fit', 'mixture fit (v2 / v3 only; expected share of all cells)', 'var(--color-fg)'];
  const DCLS = [['neutral', 'no call on this chromosome', '#8a8984'], ['loss', 'loss (whole chromosome)', LOSS], ['gain', 'gain (whole chromosome)', GAIN], ['null', 'shuffled-bin null (no CNA)', '#c9a227']];
  function drawDens() {
    const v2 = true, hid = 'ws_v2_hist';   // every model (v1 via ws_v1_hist) has the ratio x padj table and mixture fit   // <model>seg: whole-chromosome histograms of the base model
    const H = ok(hid), E = ok(hid + '_edges'); const el = $('#ch-dens'), tb = $('#tb-dens');
    if (!H || !E) { fail(el, [hid, hid + '_edges']); fail(tb, [hid]); return; }
    const edges = E.map((r) => num(r.edge)), mid = edges.slice(0, -1).map((e, i) => (e + edges[i + 1]) / 2), bw = edges[1] - edges[0], XM = edges[edges.length - 1];
    const studies = state.dstudy.startsWith('joint') ? ['ADER24', 'RAID25'] : [state.dstudy];
    // chromosomes pooled for "all": ADER24 drops its flagged chr10/12 unless both-studies-including is chosen; joint_excl drops them everywhere
    const useChr = (st, ch) => state.dchr !== 'ALL' ? ch === state.dchr : !((ch === 'chr10' || ch === 'chr12') && (state.dstudy === 'joint_excl' || (st === 'ADER24' && state.dstudy !== 'joint_incl')));
    const ctSel = $('#c-dct'); const cts = ['ALL', ...[...new Set(H.map((r) => r.celltype))].filter((c) => c !== 'ALL').sort()];
    if (ctSel.options.length !== cts.length) { ctSel.replaceChildren(...cts.map((c) => new Option(c === 'ALL' ? 'all celltypes' : c, c))); ctSel.value = state.dct; }
    const sum = {}; H.forEach((r) => { if (!studies.includes(r.study) || r.celltype !== state.dct || !useChr(r.study, r.chrom)) return; const v = r.counts.split(';').map(Number); const s = (sum[r.cls] ||= new Array(v.length).fill(0)); v.forEach((x, i) => (s[i] += x)); });
    $('#c-dthr').hidden = !v2; $('#d-kpis').hidden = !v2;
    let thr = null;
    if (v2) {   // recompute neutral / loss / gain from the ratio x padj table for the chosen thresholds (06_explorer_threshold_data.py)
      const TH = ok('ws_v2_thr'); const NP = 7, NR = mid.length, T = +state.dpadj, lmax = +state.dlmax, gmin = +state.dgmin;
      if (TH) {
        const acc = { n: new Array(NR * NP).fill(0), rn: new Array(NR * NP).fill(0), rs: new Array(NR * NP).fill(0), nn: new Array(NR * NP).fill(0) };
        TH.forEach((r) => { if (!studies.includes(r.study) || r.celltype !== state.dct || !useChr(r.study, r.chrom)) return; ['n', 'rn', 'rs', 'nn'].forEach((f) => r[f].split(';').forEach((v, i) => (acc[f][i] += +v))); });
        const cls = (rb, pc) => (pc >= T && mid[rb] < 2 && mid[rb] <= lmax ? 'loss' : pc >= T && mid[rb] > 2 && mid[rb] >= gmin ? 'gain' : 'neutral');
        ['neutral', 'loss', 'gain'].forEach((k) => (sum[k] = new Array(NR).fill(0)));
        thr = { loss: { n: 0, nn: 0, rn: 0, rs: 0 }, gain: { n: 0, nn: 0, rn: 0, rs: 0 }, neutral: { n: 0, nn: 0, rn: 0, rs: 0 }, tot: 0, totn: 0 };
        for (let rb = 0; rb < NR; rb++) for (let pc = 0; pc < NP; pc++) { const i = rb * NP + pc, k = cls(rb, pc); sum[k][rb] += acc.n[i]; const t = thr[k]; t.n += acc.n[i]; t.nn += acc.nn[i]; t.rn += acc.rn[i]; t.rs += acc.rs[i]; thr.tot += acc.n[i]; thr.totn += acc.nn[i]; }
      }
    }
    const kp = $('#d-kpis'); kp.replaceChildren();
    if (thr) [['loss', -1, LOSS], ['gain', 0.585, GAIN]].forEach(([k, ex]) => { const t = thr[k], rna = t.rn ? t.rs / t.rn : NaN, fdr = t.n ? (t.nn / thr.totn) / (t.n / thr.tot) : NaN;
      const c = document.createElement('div'); c.className = 'card kpi';
      c.innerHTML = `<div class="l">${k} calls at these thresholds</div><div class="v">${d3.format(',')(t.n)}</div><div class="s">${f2(100 * t.n / Math.max(thr.tot, 1))}% of tests · null false-call rate ${isNaN(fdr) ? '—' : f1(100 * fdr) + '%'}<br>mean RNA shift ${isNaN(rna) ? '—' : f2(rna)} (n = ${d3.format(',')(t.rn)}; one-copy ${ex > 0 ? '+' : ''}${ex}; neutral ${thr.neutral.rn ? f2(thr.neutral.rs / thr.neutral.rn) : '—'})</div>`; kp.append(c); });
    const tot = (h) => h.reduce((a, b) => a + b, 0), totReal = ['neutral', 'loss', 'gain'].reduce((a, k) => a + (sum[k] ? tot(sum[k]) : 0), 0);
    const w = +state.dsm, hw = (w - 1) / 2, smooth = (h) => h.map((_, i) => { if (i === h.length - 1) return h[i]; let a = 0, c = 0; for (let j = Math.max(0, i - hw); j <= Math.min(h.length - 2, i + hw); j++) { a += h[j]; c++; } return a / c; });
    const on = state.dcls.split(',');
    const lab = (k, l) => (v2 && k !== 'null' ? l.replace('no call on this chromosome', `no ${MSHORT()} call`).replace('loss (whole chromosome)', `${MSHORT()} loss call`).replace('gain (whole chromosome)', `${MSHORT()} gain call`) : l);
    const curves = DCLS.filter(([k]) => on.includes(k) && sum[k]).map(([k, l, col]) => { const n = tot(sum[k]); const den = state.dnorm === 'own' || k === 'null' ? n : totReal; return { k, l: lab(k, l), col, n, y: smooth(sum[k]).map((v) => v / Math.max(den, 1) / bw) }; });
    const fits = [];
    if (v2 && on.includes('fit') && sum.fit_neutral) {
      const comb = (ks) => sum[ks[0]].map((_, i) => ks.reduce((a, k) => a + (sum[k] ? sum[k][i] : 0), 0));
      const obsAll = comb(['neutral', 'loss', 'gain']);
      [['all cells (observed)', obsAll, 'var(--color-fg-muted)', null], ['mixture fit, total', comb(['fit_neutral', 'fit_loss1', 'fit_gain1', 'fit_xloss', 'fit_xgain']), 'var(--color-fg)', '6 3'],
       ['fit: one-copy loss', sum.fit_loss1, LOSS, '2 2'], ['fit: one-copy gain', sum.fit_gain1, GAIN, '2 2'], ['fit: extreme loss + gain', comb(['fit_xloss', 'fit_xgain']), '#8a5cc2', '2 2']]
        .forEach(([l, hh, col, da]) => fits.push({ k: 'fit', l, col, da, n: tot(hh), y: hh.map((v) => v / Math.max(totReal, 1) / bw) }));
    }
    $('#h-dens').textContent = `${{ v3: 'v3 NB model', v2: 'v2 factor model', v1: 'CHASM chromosome dispersion' }[FAM()]} · Normalized fragment counts · ${SL[state.dstudy]} · ${state.dct === 'ALL' ? 'all celltypes' : state.dct} · ${state.dchr === 'ALL' ? 'all chromosomes' : state.dchr}`;
    legend($('#lg-dens'), [...curves.map((c) => [`${c.l} (n = ${d3.format(',')(c.n)})`, c.col]), ...fits.map((c) => [`${c.l} (${f2(100 * c.n / Math.max(totReal, 1))}% of cell × chromosomes)`, c.col, true])]);
    if (!curves.length && !fits.length) { empty(el, 'No data for this selection.'); tb.replaceChildren(); return; }
    const { svg, w: W, h, tip } = svgIn(el, 360);
    const x = d3.scaleLinear([0, XM], [52, W - 10]);
    const ys = [...curves, ...fits].flatMap((c) => c.y), ymax = d3.max(ys) || 1, ymin = state.dlog === 'log' ? Math.max(1e-6, d3.min(ys.filter((v) => v > 0)) || 1e-6) : 0;
    const y = (state.dlog === 'log' ? d3.scaleLog([ymin, ymax * 1.2], [h - 34, 8]) : d3.scaleLinear([0, ymax * 1.08], [h - 34, 8])).clamp(true);
    svg.append('g').selectAll('line').data(y.ticks(5)).join('line').attr('x1', 52).attr('x2', W - 10).attr('y1', y).attr('y2', y).attr('stroke', 'var(--cds-chart-grid)');
    axis(svg.append('g').attr('transform', 'translate(52,0)'), d3.axisLeft(y).ticks(5, state.dlog === 'log' ? '.0e' : '')).select('.domain').remove();
    axis(svg.append('g').attr('transform', `translate(0,${h - 34})`), d3.axisBottom(x).ticks(XM));
    svg.append('text').attr('x', (52 + W - 10) / 2).attr('y', h - 2).attr('text-anchor', 'middle').attr('fill', 'var(--color-fg-muted)').style('font-size', 'var(--cds-font-size-caption)').text('normalized copy ratio on the chromosome (2 = neutral; dashed = 1, 3 and 4 copies; last bin = values ≥ 8)');
    svg.append('text').attr('x', 54).attr('y', 6).attr('fill', 'var(--color-fg-muted)').style('font-size', 'var(--cds-font-size-caption)').text(state.dnorm === 'own' ? 'density (each class sums to 1)' : 'density (share of all cells)');
    [1, 3, 4].forEach((v) => svg.append('line').attr('x1', x(v)).attr('x2', x(v)).attr('y1', 8).attr('y2', h - 34).attr('stroke', 'var(--cds-chart-reference)').attr('stroke-dasharray', '3 3'));
    svg.append('line').attr('x1', x(2)).attr('x2', x(2)).attr('y1', 8).attr('y2', h - 34).attr('stroke', 'var(--cds-chart-axis)');
    curves.forEach((c) => {
      const pts = mid.map((m, i) => [x(m), y(state.dlog === 'log' ? Math.max(c.y[i], ymin) : c.y[i])]);
      if (c.k === 'neutral' || c.k === 'null') svg.append('path').attr('d', d3.area().x((p) => p[0]).y0(y(state.dlog === 'log' ? ymin : 0)).y1((p) => p[1])(pts)).attr('fill', c.col).attr('fill-opacity', 0.15);
      svg.append('path').attr('d', d3.line()(pts)).attr('fill', 'none').attr('stroke', c.col).attr('stroke-width', c.k === 'null' ? 1.6 : 2).attr('stroke-dasharray', c.k === 'null' ? '5 3' : null);
    });
    fits.forEach((c) => { const pts = mid.map((m, i) => [x(m), y(state.dlog === 'log' ? Math.max(c.y[i], ymin) : c.y[i])]);
      svg.append('path').attr('d', d3.line()(pts)).attr('fill', 'none').attr('stroke', c.col).attr('stroke-width', c.da ? 1.6 : 1.2).attr('stroke-dasharray', c.da); });
    const hl = svg.append('line').attr('y1', 8).attr('y2', h - 34).attr('stroke', 'var(--color-fg-muted)').attr('stroke-width', 0.6).style('display', 'none');
    svg.append('rect').attr('x', 52).attr('y', 8).attr('width', W - 62).attr('height', h - 42).attr('fill', 'transparent')
      .on('mousemove', (ev) => { const [mx] = d3.pointer(ev); const i = Math.max(0, Math.min(mid.length - 1, Math.floor(x.invert(mx) / bw))); hl.attr('x1', x(mid[i])).attr('x2', x(mid[i])).style('display', null);
        tipShow(tip, el, ev, `ratio ${f2(edges[i])}–${f2(edges[i + 1])}`, [...curves, ...fits].map((c) => `${c.l}: ${f2(c.y[i] * bw * 100)}%`)); })
      .on('mouseleave', () => { hl.style('display', 'none'); tipHide(tip); });
    // zoomed mixture components (v2 + fit only)
    const c2 = $('#card-dens2'); c2.hidden = !(v2 && on.includes('fit') && sum.fit_neutral);
    if (!c2.hidden) {
      const per = (hh) => hh.map((v) => v / Math.max(totReal, 1) / bw);
      const obsAll = sum.neutral.map((_, i) => ['neutral', 'loss', 'gain'].reduce((a, k) => a + (sum[k] ? sum[k][i] : 0), 0));
      const excess = per(obsAll.map((v, i) => v - sum.fit_neutral[i]));
      const comps = [['fit: one-copy loss', per(sum.fit_loss1), LOSS], ['fit: one-copy gain', per(sum.fit_gain1), GAIN], ['fit: extreme loss', per(sum.fit_xloss), '#8a5cc2'], ['fit: extreme gain', per(sum.fit_xgain), '#c25c9a']];
      legend($('#lg-dens2'), [['observed − fitted neutral', 'var(--cds-chart-muted)'], ...comps.map(([l, , c]) => [`${l} (${f2(100 * tot(sum[{ 'fit: one-copy loss': 'fit_loss1', 'fit: one-copy gain': 'fit_gain1', 'fit: extreme loss': 'fit_xloss', 'fit: extreme gain': 'fit_xgain' }[l]]) / Math.max(totReal, 1))}%)`, c])]);
      const el2 = $('#ch-dens2'); const { svg: s2, w: W2, h: h2, tip: tip2 } = svgIn(el2, 260);
      const x2 = d3.scaleLinear([0, XM], [52, W2 - 10]); const yv = [...excess, ...comps.flatMap((c) => c[1])];
      const y2 = d3.scaleLinear([Math.min(0, d3.min(yv)), d3.max(yv) * 1.1 || 1], [h2 - 34, 8]).nice();
      s2.append('g').selectAll('line').data(y2.ticks(5)).join('line').attr('x1', 52).attr('x2', W2 - 10).attr('y1', y2).attr('y2', y2).attr('stroke', 'var(--cds-chart-grid)');
      axis(s2.append('g').attr('transform', 'translate(52,0)'), d3.axisLeft(y2).ticks(5)).select('.domain').remove();
      axis(s2.append('g').attr('transform', `translate(0,${h2 - 34})`), d3.axisBottom(x2).ticks(XM));
      s2.append('line').attr('x1', 52).attr('x2', W2 - 10).attr('y1', y2(0)).attr('y2', y2(0)).attr('stroke', 'var(--cds-chart-axis)');
      [1, 3, 4].forEach((v) => s2.append('line').attr('x1', x2(v)).attr('x2', x2(v)).attr('y1', 8).attr('y2', h2 - 34).attr('stroke', 'var(--cds-chart-reference)').attr('stroke-dasharray', '3 3'));
      const P2 = (arr) => mid.map((m, i) => [x2(m), y2(arr[i])]);
      s2.append('path').attr('d', d3.area().x((p) => p[0]).y0(y2(0)).y1((p) => p[1])(P2(excess))).attr('fill', 'var(--cds-chart-muted)').attr('fill-opacity', 0.55);
      comps.forEach(([, arr, col]) => s2.append('path').attr('d', d3.line()(P2(arr))).attr('fill', 'none').attr('stroke', col).attr('stroke-width', 2));
      s2.append('text').attr('x', (52 + W2 - 10) / 2).attr('y', h2 - 2).attr('text-anchor', 'middle').attr('fill', 'var(--color-fg-muted)').style('font-size', 'var(--cds-font-size-caption)').text('normalized copy ratio on the chromosome');
      const hl2 = s2.append('line').attr('y1', 8).attr('y2', h2 - 34).attr('stroke', 'var(--color-fg-muted)').attr('stroke-width', 0.6).style('display', 'none');
      s2.append('rect').attr('x', 52).attr('y', 8).attr('width', W2 - 62).attr('height', h2 - 42).attr('fill', 'transparent')
        .on('mousemove', (ev) => { const [mx] = d3.pointer(ev); const i = Math.max(0, Math.min(mid.length - 1, Math.floor(x2.invert(mx) / bw))); hl2.attr('x1', x2(mid[i])).attr('x2', x2(mid[i])).style('display', null);
          tipShow(tip2, el2, ev, `ratio ${f2(edges[i])}–${f2(edges[i + 1])}`, [`observed − fitted neutral: ${f3(excess[i] * bw * 100)}%`, ...comps.map(([l, arr]) => `${l}: ${f3(arr[i] * bw * 100)}%`)]); })
        .on('mouseleave', () => { hl2.style('display', 'none'); tipHide(tip2); });
    }
    const q = (hh, p) => { const n = tot(hh); let s = 0; for (let i = 0; i < hh.length; i++) { s += hh[i]; if (s >= p * n) return mid[i]; } return mid[mid.length - 1]; };
    const ref = sum.null || sum.neutral, lo = q(ref, 0.005), hi = q(ref, 0.995);
    $('#n-dsep').textContent = `Share of each class outside the central 99% of the ${sum.null ? 'shuffled-bin null' : 'no-call'} distribution (${f2(lo)}–${f2(hi)}). Calls that clearly separate have most of their mass beyond these limits (losses below, gains above).`;
    const rows = DCLS.filter(([k]) => sum[k]).map(([k, l]) => { const hh = sum[k], n = tot(hh); const below = hh.reduce((a, v, i) => a + (mid[i] < lo ? v : 0), 0), above = hh.reduce((a, v, i) => a + (mid[i] > hi ? v : 0), 0);
      return { cls: lab(k, l), n, median: q(hh, 0.5), p05: q(hh, 0.05), p95: q(hh, 0.95), below: 100 * below / Math.max(n, 1), above: 100 * above / Math.max(n, 1), rna: thr && thr[k] && thr[k].rn ? thr[k].rs / thr[k].rn : '' }; });
    table(tb, [{ f: 'cls', label: 'class' }, { f: 'n', label: 'cells × chromosomes', num: true, fmt: d3.format(',') }, { f: 'median', label: 'median', num: true, fmt: f2 }, { f: 'p05', label: '5th pct', num: true, fmt: f2 }, { f: 'p95', label: '95th pct', num: true, fmt: f2 },
      { f: 'below', label: '% below null 0.5th pct', num: true, fmt: f1 }, { f: 'above', label: '% above null 99.5th pct', num: true, fmt: f1 }, ...(thr ? [{ f: 'rna', label: 'mean RNA log2 shift', num: true, fmt: f2 }] : [])], rows, 'cls');
  }
  // ---------- mixture prevalence (model_v2_loco/scripts/02_mixture_prevalence.py) ----------
  const MXN = { loss1: 'one-copy loss', gain1: 'one-copy gain', xloss: 'extreme loss', xgain: 'extreme gain' };
  const single = (s) => (s.startsWith('joint') ? null : s);
  function drawWsMix() {
    const el = $('#ch-wmix'); if (!el) return; const P = ok('ws_mix_prev'); if (!P) { fail(el, ['ws_mix_prev']); return; }
    const st = single(state.wmstudy); if (!st) { empty(el, 'Mixture estimates are per study: choose ADER24 or RAID25.'); return; }
    const k = state.wmstate === 'loss' ? 'loss1' : 'gain1', s = state.wmstate;
    const r = P.filter((x) => x.run === 'real' && x.study === st && (state.wmby === 'chrom' ? x.celltype === 'ALL' && x.chrom !== 'autosomes' : x.chrom === 'autosomes' && x.celltype !== 'ALL' && num(x.n_cells) >= 50));
    const cats = state.wmby === 'chrom' ? CHR.filter((c) => r.some((x) => x.chrom === c)) : r.slice().sort((a, b) => num(b['pi_' + k]) - num(a['pi_' + k])).map((x) => x.celltype);
    const by = (x) => (state.wmby === 'chrom' ? x.chrom : x.celltype);
    const mk = (f, lab) => new Map(r.map((x) => [by(x), [{ v: num(x[f]), label: `${lab}: ${f2(num(x[f]))}%` + (f === 'pi_' + k && x['lo_' + k] !== '' ? ` (95% CI ${f2(num(x['lo_' + k]))}–${f2(num(x['hi_' + k]))})` : '') }]]));
    const col = s === 'loss' ? LOSS : GAIN;
    const CC = ok('ws_called_cc'); const cml = $('#c-cmodel').selectedOptions[0].textContent.replace(' (default)', ''); const eml = FAM();
    const called = new Map(cats.map((cat) => { const q = CC && CC.find((x) => x.study === st && (state.wmby === 'chrom' ? x.celltype === 'ALL' && x.chrom === cat : x.celltype === cat && x.chrom === 'autosomes'));
      return [cat, q ? [{ v: num(q['pct_called_' + s]), label: `${cml}: ${f2(num(q['pct_called_' + s]))}% called` }] : []]; }));
    const series = [{ name: 'called', color: col, outline: true, vals: called }, { name: 'estimated', color: col, vals: mk('pi_' + k, `${eml} mixture estimate`) }];
    legend($('#lg-wmix'), [[`${cml} calls`, col, true], [`mixture estimate (${eml} model, % of cell × chromosome)`, col]]);
    signedBars(el, cats, series, { h: 280, yfmt: '.1f' });
    if (state.wmby === 'celltype') el.querySelectorAll('g text').forEach((t) => { if (cats.includes(t.textContent)) { t.setAttribute('transform', 'rotate(-30)'); t.setAttribute('text-anchor', 'end'); } });
  }
  function drawMix() {
    const nm = $('#n-mixmodel'); nm.textContent = FAM() === 'v1'
      ? 'CHASM chromosome dispersion model: calls = CHASM NB test (GC corrected + per-chromosome dispersion, padj < 0.001). Estimated prevalence = the same NB mixture as v3, on CHASM\'s expected depth with the NB dispersion recalibrated as in v3 (central 50% of PIT values per library × chromosome × expected-depth quintile; CHASM\'s own phi made the neutral distribution ~2× too wide and under-recovered one-copy losses): neutral, one-copy loss ×0.5 reads, one-copy gain ×1.5, broad extreme loss / gain; per-rat estimates empirical-Bayes shrunk. Reliable chromosomes only (ADER24 chr10/12 out). The chaotic-cell toggle above applies.'
      : FAM() === 'v3'
      ? 'v3 NB model (frozen 2026-10-26): expectation as v2 (each cell × chromosome against the expectation from that cell\'s other chromosomes, after library × celltype centring); negative-binomial counts with dispersion per library × chromosome × expected-count quintile, calibrated on the central 50% of PIT values; padj < 0.001. Estimated prevalence = mixture weights (neutral, one-copy loss ×0.5 reads, one-copy gain ×1.5, broad extreme loss / gain) sharing that dispersion; per-rat estimates empirical-Bayes shrunk. RNA panels: held-out check run after freezing. Reliable chromosomes only (ADER24 chr10/12 out). The chaotic-cell toggle above applies.'
      : 'v2 = leave-one-chromosome-out factor model (each cell × chromosome compared with the expectation from that cell\'s other chromosomes, after library × celltype centring; calibrated extra variance; padj < 0.001). Estimated prevalence = mixture weights of the v2 residuals (one-copy loss / gain components at ×0.5 / ×1.5 reads, plus broad extreme components). Reliable chromosomes only (ADER24 chr10/12 out). The chaotic-cell toggle above applies.';
    const P = ok('ws_mix_prev'), PW = ok('ws_v2_power'), RC = ok('ws_mix_recovery'), RT = ok('ws_mix_rat'), TT = ok('ws_mix_tests');
    const kp = $('#mx-kpis'); kp.replaceChildren();
    if (PW && P) ['ADER24', 'RAID25'].forEach((st) => {
      const g = (m, c) => PW.find((x) => x.model === m && x.study === st && x.change === c && x.group === 'all');
      const nl = P.find((x) => x.run === 'null' && x.study === st && x.celltype === 'ALL' && x.chrom === 'autosomes');
      const rl = P.find((x) => x.run === 'real' && x.study === st && x.celltype === 'ALL' && x.chrom === 'autosomes');
      [[`${st}: 1-copy loss sensitivity`, `${f1(num(g(MLAB(), '1-copy loss')?.sensitivity_pct))}%`, `per-cell ${MSHORT()} calls, padj < 0.001`],
       [`${st}: 1-copy gain sensitivity`, `${f1(num(g(MLAB(), '1-copy gain')?.sensitivity_pct))}%`, `per-cell ${MSHORT()} calls, padj < 0.001`],
       [`${st}: RNA-calibrated one-copy loss prevalence`, (() => { const m = (ok('ws_v2_rna_mix') || []).find((x) => x.study === st && x.component === 'loss1' && x.chaos === (state.chaos === 'exclude' ? 'exclude' : 'include')); return m ? f2(num(m.rna_calibrated_pct)) + '%' : '—'; })(), 'of cell × chromosomes (mixture weight × RNA shift ÷ RNA of confirmed losses); gains have no RNA support'],
       [`${st}: raw mixture estimate`, rl ? `${f2(num(rl.pi_loss1))}% / ${f2(num(rl.pi_gain1))}%` : '—', `loss / gain, autosomes; shuffled null ${nl ? f2(num(nl.pi_loss1)) + '% / ' + f2(num(nl.pi_gain1)) + '%' : '—'}`]]
        .forEach(([l, v, s]) => { const c = document.createElement('div'); c.className = 'card kpi'; c.innerHTML = `<div class="l">${l}</div><div class="v">${v}</div><div class="s">${s}</div>`; kp.append(c); });
    });
    // calibration: power by depth quartile
    const ep = $('#ch-mxpow');
    if (!PW) fail(ep, ['ws_v2_power']); else {
      const st = single(state.mxpstudy) || 'ADER24'; const qs = ['all', 'Q1 (lowest)', 'Q2', 'Q3', 'Q4 (highest)'];
      const ser = [[MLAB(), C(0)]].map(([m, c]) => ({ name: m, color: c, vals: new Map(qs.map((q) => { const x = PW.find((y) => y.model === m && y.study === st && y.change === state.mxpchange && y.group === q); return [q, x ? [{ v: num(x.sensitivity_pct), label: `${m}: ${f1(num(x.sensitivity_pct))}% of ${d3.format(',')(num(x.n_tests))} simulated events` }] : []]; })) }));
      legend($('#lg-mxpow'), ser.map((s) => [s.name, s.color])); signedBars(ep, qs, ser, { h: 240, yfmt: '.0f' });
    }
    const er = $('#ch-mxrec');
    if (!RC) fail(er, ['ws_mix_recovery']); else {
      const st = single(state.mxpstudy) || 'ADER24'; const r = RC.filter((x) => x.study === st);
      legend($('#lg-mxrec'), [['injected one-copy loss', LOSS], ['injected one-copy gain', GAIN]]);
      scatter(er, r.map((x) => ({ x: num(x.true_pct), y: num(x[x.injected === 'loss1' ? 'est_loss1' : 'est_gain1']), color: x.injected === 'loss1' ? LOSS : GAIN, title: `${st}: injected ${MXN[x.injected]} ${x.true_pct}%`, lines: [`estimated ${f2(num(x[x.injected === 'loss1' ? 'est_loss1' : 'est_gain1']))}%`, `other components: loss ${f2(num(x.est_loss1))}%, gain ${f2(num(x.est_gain1))}%, extreme ${f2(num(x.est_xloss) + num(x.est_xgain))}%`] })),
        { h: 240, xd: [0, 10.5], yd: [0, 10.5], xl: 'injected %', yl: 'estimated %', r: 5, op: 0.9, xfmt: '.0f', yfmt: '.0f' });
      const svg = d3.select(er).select('svg'); const W = +svg.attr('viewBox').split(' ')[2]; const xs = d3.scaleLinear([0, 10.5], [44, W - 8]).nice(), ys = d3.scaleLinear([0, 10.5], [210, 8]).nice();
      svg.append('line').attr('x1', xs(0)).attr('y1', ys(0)).attr('x2', xs(10)).attr('y2', ys(10)).attr('stroke', 'var(--cds-chart-reference)').attr('stroke-dasharray', '4 3');
    }
    // RNA validation
    const RCL = ok('ws_v2_rna_classes'), RDO = ok('ws_v2_rna_dose'), RMX = ok('ws_v2_rna_mix'); const rst = single(state.mxrnastudy) || 'RAID25';
    const chz = state.chaos === 'exclude' ? 'exclude' : 'include';
    if (!RCL) fail($('#tb-mxrnacls'), ['ws_v2_rna_classes']); else table($('#tb-mxrnacls'), [{ f: 'class', label: 'call class' }, { f: 'n', label: 'cell × chrom', num: true, fmt: d3.format(',') }, { f: 'mean_lo', label: 'mean RNA log2', num: true, fmt: f2 }, { f: 'median_lo', label: 'median', num: true, fmt: f2 }, { f: 'median_dna_ratio', label: 'median DNA ratio', num: true, fmt: f2 }],
      RCL.filter((x) => x.study === rst && x.chaos === chz && (!x.v3_threshold || x.v3_threshold === 'padj<1e-3')), 'key');
    const ed = $('#ch-mxdose');
    if (!RDO) fail(ed, ['ws_v2_rna_dose']); else {
      const r = RDO.filter((x) => x.study === rst);
      legend($('#lg-mxdose'), [['mean RNA shift per DNA-ratio bin', C(0)], ['RNA fully following DNA', 'var(--cds-chart-reference)', true]]);
      scatter(ed, r.map((x) => ({ x: num(x.median_ratio), y: num(x.mean_lo), color: C(0), title: `${rst}: DNA ratio bin ${x.bin}`, lines: [`mean RNA ${f2(num(x.mean_lo))} (median ${f2(num(x.median_lo))})`, `expected if RNA follows DNA ${f2(num(x.expected_if_dosage))}`, `${d3.format(',')(num(x.n))} cell × chrom`] })),
        { h: 240, xd: [0, 6], yd: [-1.6, 1.6], xl: `${MSHORT()} DNA read ratio (2 = neutral)`, yl: 'RNA log2 O/E', r: 5, op: 0.9, hrefs: [0], xfmt: '.0f' });
      const svg = d3.select(ed).select('svg'); const W = +svg.attr('viewBox').split(' ')[2]; const xs = d3.scaleLinear([0, 6], [44, W - 8]).nice(), ys = d3.scaleLinear([-1.6, 1.6], [210, 8]).nice();
      const pts = d3.range(0.3, 6.01, 0.05).map((v) => [xs(v), ys(Math.max(-1.6, Math.min(1.6, Math.log2(v / 2))))]);
      svg.append('path').attr('d', d3.line()(pts)).attr('fill', 'none').attr('stroke', 'var(--cds-chart-reference)').attr('stroke-dasharray', '4 3');
    }
    if (!RMX) fail($('#tb-mxrnamix'), ['ws_v2_rna_mix']); else table($('#tb-mxrnamix'), [{ f: 'component' }, { f: 'mixture_weight_pct', label: 'mixture weight %', num: true, fmt: f2 }, { f: 'rna_shift', label: 'RNA shift per unit posterior', num: true, fmt: f2 }, { f: 'ci_lo', label: 'CI low', num: true, fmt: f2 }, { f: 'ci_hi', label: 'CI high', num: true, fmt: f2 }, { f: 'real_loss_shift', label: FAM() !== 'v2' ? 'reference RNA shift (losses: called losses; gains: +0.585)' : 'RNA of losses called by both', num: true, fmt: f2 }, { f: 'rna_calibrated_pct', label: 'RNA-calibrated prevalence %', num: true, fmt: f2 }],
      RMX.filter((x) => x.study === rst && x.chaos === chz), 'key');
    // heatmap
    const eh = $('#ch-mxheat');
    if (!P) fail(eh, ['ws_mix_prev']); else {
      const st = single(state.mxstudy); if (!st) empty(eh, 'Choose ADER24 or RAID25.'); else {
        const k = state.mxstate; const r = P.filter((x) => x.run === 'real' && x.study === st && x.celltype !== 'ALL' && x.chrom !== 'autosomes' && num(x.n_cells) >= 50);
        const nul = new Map(P.filter((x) => x.run === 'null' && x.study === st).map((x) => [x.celltype + '|' + x.chrom, x]));
        const cats = CHR.filter((c) => r.some((x) => x.chrom === c)); const cts = [...d3.rollup(r, (v) => d3.mean(v, (d) => num(d['pi_' + k])), (d) => d.celltype)].sort((a, b) => b[1] - a[1]).map(([c]) => c);
        $('#h-mxheat').textContent = `Estimated ${MXN[k]} prevalence, celltype × chromosome — ${SL[st]}`;
        const vmax = d3.quantile(r.map((x) => num(x['pi_' + k])).sort(d3.ascending), 0.98) || 1;
        const Hh = 22 + cts.length * 18; const { svg, w, tip } = svgIn(eh, Hh + 14);
        const ml = 70, x = d3.scaleBand(cats, [ml, Math.min(w - 4, ml + cats.length * 60)]).padding(0.05), y = d3.scaleBand(cts, [4, Hh - 18]).padding(0.08);
        axis(svg.append('g').attr('transform', `translate(0,${Hh - 18})`), d3.axisBottom(x).tickSizeOuter(0).tickFormat((c) => c.replace('chr', ''))).select('.domain').remove();
        axis(svg.append('g').attr('transform', `translate(${ml},0)`), d3.axisLeft(y).tickSize(0)).select('.domain').remove();
        const col = k.includes('loss') ? LOSS : GAIN;
        r.forEach((d) => { const v = num(d['pi_' + k]); const nl = nul.get(d.celltype + '|' + d.chrom);
          svg.append('rect').attr('x', x(d.chrom)).attr('y', y(d.celltype)).attr('width', x.bandwidth()).attr('height', y.bandwidth()).attr('rx', 2).attr('fill', col).attr('fill-opacity', 0.04 + 0.92 * Math.min(1, v / vmax))
            .on('mousemove', (ev) => tipShow(tip, eh, ev, `${d.celltype} · ${d.chrom}`, [`estimated ${MXN[k]}: ${f2(v)}%` + (d['lo_' + k] ? ` (95% CI ${f2(num(d['lo_' + k]))}–${f2(num(d['hi_' + k]))})` : ''), `shuffled null: ${nl ? f2(num(nl['pi_' + k])) + '%' : '—'}`, `called: CHASM chromosome dispersion ${f2(num(d['pct_called_v1_' + (k.includes('loss') ? 'loss' : 'gain')]))}%, v2 ${f2(num(d['pct_called_v2_' + (k.includes('loss') ? 'loss' : 'gain')]))}%`, `${d3.format(',')(num(d.n_cells))} cells, ${d.n_libs} rats`])).on('mouseleave', () => tipHide(tip));
        });
        svg.append('text').attr('x', w - 4).attr('y', Hh + 10).attr('text-anchor', 'end').attr('fill', 'var(--color-fg-muted)').style('font-size', 'var(--cds-font-size-caption)').text(`darker = higher (scale to ${f2(vmax)}%, 98th percentile)`);
      }
    }
    // per rat
    const ea = $('#ch-mxrat');
    if (!RT) fail(ea, ['ws_mix_rat']); else {
      const cs = $('#c-mxct'); const cts = ['ALL', ...[...new Set(RT.map((x) => x.celltype))].filter((c) => c !== 'ALL').sort()];
      if (cs.options.length !== cts.length) { cs.replaceChildren(...cts.map((c) => new Option(c === 'ALL' ? 'all celltypes' : c, c))); cs.value = state.mxct; }
      const k = state.mxrstate; const r = RT.filter((x) => x.celltype === state.mxct);
      const grp = (l) => (l.study === 'ADER24' ? `ADER24 ${l.diet} ${l.sex}` : `RAID25 ${l.treatment}`);
      const cats = ['ADER24 control F', 'ADER24 adenine F', 'ADER24 control M', 'ADER24 adenine M', 'RAID25 vehicle', 'RAID25 DCLK1-IN-1'];
      $('#h-mxrat').textContent = `Per rat — estimated ${MXN[k]} prevalence, ${state.mxct === 'ALL' ? 'all celltypes' : state.mxct}, autosomes`;
      strip(ea, cats, r.map((l) => ({ cat: grp(l), v: num(l['pi_' + k]), color: l.sex === 'F' ? C(4) : C(0), title: l.rat || l.library, lines: [`${f2(num(l['pi_' + k]))}% of ${d3.format(',')(num(l.n_tests))} cell × chromosomes`, `${l.sex}, ${l.diet}`] })), { h: 300, rot: true, mb: 60 });
    }
    const tt = $('#tb-mxtests');
    if (!TT) fail(tt, ['ws_mix_tests']); else table(tt, [{ f: 'study' }, { f: 'celltype' }, { f: 'factor' }, { f: 'outcome', label: 'event' }, { f: 'level1', label: 'group 1' }, { f: 'median1', label: 'median 1 (%)', num: true, fmt: f3 }, { f: 'level2', label: 'group 2' }, { f: 'median2', label: 'median 2 (%)', num: true, fmt: f3 }, { f: 'n1', label: 'n1', num: true }, { f: 'n2', label: 'n2', num: true }, { f: 'p', label: 'p (Mann-Whitney)', num: true, fmt: fp }],
      TT.filter((x) => x.celltype === state.mxct), 'key');
    const tp = $('#tb-mxprev');
    if (!P) fail(tp, ['ws_mix_prev']); else {
      const st = single(state.mxtstudy) || 'ADER24';
      table(tp, [{ f: 'celltype' }, { f: 'chrom' }, { f: 'n_cells', label: 'cells', num: true }, { f: 'pi_loss1', label: 'one-copy loss %', num: true, fmt: f3 }, { f: 'lo_loss1', label: 'CI low', num: true, fmt: f3 }, { f: 'hi_loss1', label: 'CI high', num: true, fmt: f3 }, { f: 'pi_gain1', label: 'one-copy gain %', num: true, fmt: f3 }, { f: 'lo_gain1', label: 'CI low', num: true, fmt: f3 }, { f: 'hi_gain1', label: 'CI high', num: true, fmt: f3 }, { f: 'pi_xloss', label: 'extreme loss %', num: true, fmt: f3 }, { f: 'pi_xgain', label: 'extreme gain %', num: true, fmt: f3 }, { f: 'pct_called_v1_loss', label: 'CHASM chrom-disp loss called %', num: true, fmt: f3 }, { f: 'pct_called_v2_loss', label: 'v2 loss called %', num: true, fmt: f3 }, { f: 'pct_called_v1_gain', label: 'CHASM chrom-disp gain called %', num: true, fmt: f3 }, { f: 'pct_called_v2_gain', label: 'v2 gain called %', num: true, fmt: f3 }],
        P.filter((x) => x.run === 'real' && x.study === st && (state.mxtrows === 'autosomes' ? x.chrom === 'autosomes' : x.celltype === 'ALL')), 'key');
    }
  }
  // ---------- Sub-chromosomal tab (model_v3_segments; 2026-10-26) ----------
  function drawSeg() {
    const st = state.sgstudy, k = state.sgevent, chz = state.chaos === 'exclude' ? 'exclude' : 'include';
    const SEGN = { loss1: 'one-copy loss', xloss: 'extreme loss', gain1: 'one-copy gain', xgain: 'extreme gain' };
    const W = ok('ws_seg_windows'), CT = ok('ws_seg_celltype'), CL = ok('ws_seg_classes'), MX = ok('ws_seg_mixcheck'), DO = ok('ws_seg_dose'), CW = ok('ws_seg_core_width'),
      CO = ok('ws_seg_coherence'), CR = ok('ws_seg_core_rna'), PW = ok('ws_seg_power'), RC = ok('ws_seg_recovery'), WA = ok('ws_seg_wavelet_addon');
    const col = k.includes('loss') ? LOSS : GAIN;
    // KPIs
    const kp = $('#sg-kpis'); kp.replaceChildren();
    const neu = CL && CL.find((x) => x.study === st && x.chaos === chz && x.class === 'neutral');
    const sl = CL && CL.find((x) => x.study === st && x.chaos === chz && x.class.startsWith('loss: segmental'));
    const wl = CL && CL.find((x) => x.study === st && x.chaos === chz && x.class.startsWith('loss: on v3-loss'));
    const mx = (c) => MX && MX.find((x) => x.study === st && x.chaos === chz && x.component === c);
    const cw = CW && CW.find((x) => x.study === st);
    const coh = (run) => (CO ? d3.median(CO.filter((x) => x.study === st && x.run === run), (x) => num(x.r)) : NaN);
    const allw = W ? W.filter((x) => x.study === st) : [];
    const sumw = (f) => d3.sum(allw, (x) => num(x[f]) * num(x.n_tests)) / Math.max(1, d3.sum(allw, (x) => num(x.n_tests)));
    [[`${st}: segmental loss calls`, W ? `${f2(sumw('pct_called_loss'))}%` : '—', W ? `of segmental window tests (padj < 0.001); shuffled null ${f3(sumw('null_pct_called_loss'))}%` : ''],
     [`${st}: RNA of segmental loss calls`, sl && neu ? f2(num(sl.mean_lo) - num(neu.mean_lo)) : '—', wl && neu ? `log2, relative to neutral windows; losses on v3-loss chromosomes ${f2(num(wl.mean_lo) - num(neu.mean_lo))}` : ''],
     [`${st}: RNA-calibrated segmental loss prevalence`, mx('loss1') ? `${f2(num(mx('loss1').rna_calibrated_pct) + num(mx('xloss').rna_calibrated_pct))}%` : '—', 'of segmental window tests (one-copy + extreme loss components × their RNA-implied real fraction)'],
     [`${st}: core excess variance from segmental events`, cw ? `≤ ${f1(num(cw.excess_var_removed_pct))}%` : '—', cw ? `robust SD real ${f3(num(cw.robust_sd_real))} → ${f3(num(cw.robust_sd_real_without_segmental))} without them; null ${f3(num(cw.robust_sd_null))}` : ''],
     [`${st}: first vs last window correlation`, CO ? `${f2(coh('real'))} vs ${f2(coh('shuffled null'))}` : '—', 'real vs null (median over chromosomes): the two ends of a chromosome shift together, i.e. chromosome-wide, not segmental']]
      .forEach(([l, v, s]) => { const c = document.createElement('div'); c.className = 'card kpi'; c.innerHTML = `<div class="l">${l}</div><div class="v">${v}</div><div class="s">${s}</div>`; kp.append(c); });
    // genome windows
    const ew = $('#ch-sgwin');
    if (!W) fail(ew, ['ws_seg_windows']); else {
      const r = allw.slice().sort((a, b) => num(a.order) - num(b.order)); const cats = r.map((x) => x.window); const by = new Map(r.map((x) => [x.window, x]));
      const ser = [{ name: 'estimated', color: col, vals: new Map(r.map((x) => [x.window, [{ v: num(x['pi_' + k]), label: `${x.chrom}:${d3.format('.0f')(num(x.start) / 1e6)}–${d3.format('.0f')(num(x.end) / 1e6)} Mb · estimated ${f2(num(x['pi_' + k]))}% (null ${f2(num(x['null_pi_' + k]))}%) · called loss ${f2(num(x.pct_called_loss))}% / gain ${f2(num(x.pct_called_gain))}% · ${d3.format(',')(num(x.n_tests))} tests` }]])) },
        { name: 'null', color: '#8a8984', vals: new Map(r.map((x) => [x.window, [{ v: num(x['null_pi_' + k]), label: `shuffled-bin null ${f2(num(x['null_pi_' + k]))}%` }]])) }];
      if (k === 'loss1') ser.push({ name: 'RNA-calibrated', color: col, outline: true, vals: new Map(r.map((x) => [x.window, [{ v: num(x.rna_calibrated_loss1), label: `RNA-calibrated ${f3(num(x.rna_calibrated_loss1))}%` }]])) });
      $('#h-sgwin').textContent = `Segmental ${SEGN[k]} prevalence along the genome — ${SL[st]}`;
      legend($('#lg-sgwin'), [[`estimated (% of segmental tests)`, col], ['shuffled-bin null', '#8a8984'], ...(k === 'loss1' ? [['RNA-calibrated', col, true]] : [])]);
      signedBars(ew, cats, ser, { h: 280, yfmt: '.1f', xlab: (c) => (c.endsWith('_w01') ? c.split('_')[0].replace('chr', '') : '') });
      void by;
    }
    const ec = $('#ch-sgct');
    if (!CT) fail(ec, ['ws_seg_celltype']); else {
      const r = CT.filter((x) => x.study === st && x.celltype !== 'ALL' && !isNaN(num(x['pi_' + k]))).sort((a, b) => num(b['pi_' + k]) - num(a['pi_' + k])); const cats = r.map((x) => x.celltype);
      $('#h-sgct').textContent = `Segmental ${SEGN[k]} prevalence by celltype — ${SL[st]}`;
      legend($('#lg-sgct'), [['estimated', col], ['shuffled-bin null', '#8a8984']]);
      signedBars(ec, cats, [{ name: 'estimated', color: col, vals: new Map(r.map((x) => [x.celltype, [{ v: num(x['pi_' + k]), label: `estimated ${f2(num(x['pi_' + k]))}% · called loss ${f2(num(x.pct_called_loss))}% / gain ${f2(num(x.pct_called_gain))}%` }]])) },
        { name: 'null', color: '#8a8984', vals: new Map(r.map((x) => [x.celltype, [{ v: num(x['null_pi_' + k]), label: `null ${f2(num(x['null_pi_' + k]))}%` }]])) }], { h: 260, yfmt: '.1f', xlab: (c) => c });
      ec.querySelectorAll('g text').forEach((t) => { if (cats.includes(t.textContent)) { t.setAttribute('transform', 'rotate(-30)'); t.setAttribute('text-anchor', 'end'); } });
    }
    if (!CL) fail($('#tb-sgcls'), ['ws_seg_classes']); else table($('#tb-sgcls'), [{ f: 'class', label: 'window class' }, { f: 'n', label: 'window tests', num: true, fmt: d3.format(',') }, { f: 'mean_lo', label: 'mean RNA log2', num: true, fmt: f2 }, { f: 'median_lo', label: 'median', num: true, fmt: f2 }, { f: 'median_dna_ratio', label: 'median DNA ratio', num: true, fmt: f2 }],
      CL.filter((x) => x.study === st && x.chaos === chz), 'key');
    const ed = $('#ch-sgdose');
    if (!DO) fail(ed, ['ws_seg_dose']); else {
      const r = DO.filter((x) => x.study === st); const base = num((r.find((x) => x.bin.startsWith('[1.75')) || {}).mean_lo) || 0;
      legend($('#lg-sgdose'), [['mean RNA per window DNA-ratio bin (segmental)', C(0)], ['RNA fully following DNA', 'var(--cds-chart-reference)', true]]);
      scatter(ed, r.map((x) => ({ x: num(x.median_ratio), y: num(x.mean_lo), color: C(0), title: `${st}: window ratio ${x.bin}`, lines: [`mean RNA ${f2(num(x.mean_lo))}`, `${d3.format(',')(num(x.n))} window tests`] })),
        { h: 240, xd: [0, 6], yd: [-1.6, 1.6], xl: 'window DNA read ratio (2 = neutral)', yl: 'RNA log2 O/E', r: 5, op: 0.9, hrefs: [base], xfmt: '.0f' });
      const svg = d3.select(ed).select('svg'); const Wd = +svg.attr('viewBox').split(' ')[2]; const xs = d3.scaleLinear([0, 6], [44, Wd - 8]).nice(), ys = d3.scaleLinear([-1.6, 1.6], [210, 8]).nice();
      svg.append('path').attr('d', d3.line()(d3.range(0.3, 6.01, 0.05).map((v) => [xs(v), ys(Math.max(-1.6, Math.min(1.6, base + Math.log2(v / 2))))]))).attr('fill', 'none').attr('stroke', 'var(--cds-chart-reference)').attr('stroke-dasharray', '4 3');
    }
    if (!MX) fail($('#tb-sgmix'), ['ws_seg_mixcheck']); else table($('#tb-sgmix'), [{ f: 'component' }, { f: 'segmental_weight_pct', label: 'mixture weight %', num: true, fmt: f2 }, { f: 'rna_shift', label: 'RNA shift per unit posterior', num: true, fmt: f2 }, { f: 'ci_lo', label: 'CI low', num: true, fmt: f2 }, { f: 'ci_hi', label: 'CI high', num: true, fmt: f2 }, { f: 'reference_shift', label: 'reference shift', num: true, fmt: f2 }, { f: 'rna_calibrated_pct', label: 'RNA-calibrated %', num: true, fmt: f3 }],
      MX.filter((x) => x.study === st && x.chaos === chz), 'key');
    if (!CW) fail($('#tb-sgwidth'), ['ws_seg_core_width']); else table($('#tb-sgwidth'), [{ f: 'study' }, { f: 'robust_sd_real', label: 'robust SD real', num: true, fmt: f3 }, { f: 'robust_sd_null', label: 'null', num: true, fmt: f3 }, { f: 'pct_with_segmental_event', label: '% with segmental event', num: true, fmt: f1 }, { f: 'robust_sd_real_without_segmental', label: 'real without them', num: true, fmt: f3 }, { f: 'excess_var_removed_pct', label: 'excess variance removed % (upper bound)', num: true, fmt: f1 }], CW, 'key');
    if (!CR) fail($('#tb-sgcorerna'), ['ws_seg_core_rna']); else table($('#tb-sgcorerna'), [{ f: 'bin', label: 'v3 chromosome ratio' }, { f: 'n', label: 'window tests', num: true, fmt: d3.format(',') }, { f: 'mean_lo', label: 'mean window RNA log2', num: true, fmt: f2 }, { f: 'expected_if_dosage', label: 'if RNA followed DNA (vs 0)', num: true, fmt: f2 }], CR.filter((x) => x.study === st), 'key');
    const eo = $('#ch-sgcoh');
    if (!CO) fail(eo, ['ws_seg_coherence']); else {
      legend($('#lg-sgcoh'), [['real', C(0)], ['shuffled-bin null', '#8a8984']]);
      strip(eo, ['real', 'shuffled null'], CO.filter((x) => x.study === st).map((x) => ({ cat: x.run, v: num(x.r), color: x.run === 'real' ? C(0) : '#8a8984', title: `${x.chrom} (${x.run})`, lines: [`r = ${f3(num(x.r))}`, `${d3.format(',')(num(x.n))} cells`] })), { h: 240, refs: [0] });
    }
    const ep = $('#ch-sgpow');
    if (!PW) fail(ep, ['ws_seg_power']); else {
      const qs = ['all', 'Q1 (lowest)', 'Q2', 'Q3', 'Q4 (highest)'];
      signedBars(ep, qs, [{ name: 'window model', color: C(0), vals: new Map(qs.map((q) => { const x = PW.find((y) => y.study === st && y.change === state.sgpchange && y.group === q); return [q, x ? [{ v: num(x.sensitivity_pct), label: `${f1(num(x.sensitivity_pct))}% of ${d3.format(',')(num(x.n_tests))} simulated events` }] : []]; })) }], { h: 220, yfmt: '.0f', xlab: (c) => c });
    }
    if (!RC) fail($('#tb-sgrec'), ['ws_seg_recovery']); else table($('#tb-sgrec'), [{ f: 'injected' }, { f: 'true_pct', label: 'injected %', num: true, fmt: f1 }, { f: 'est_loss1', label: 'est. one-copy loss %', num: true, fmt: f2 }, { f: 'est_gain1', label: 'est. one-copy gain %', num: true, fmt: f2 }, { f: 'increment', label: 'increment over 0%', num: true, fmt: f2 }], RC.filter((x) => x.study === st), 'key');
    if (!WA) fail($('#tb-sgwav'), ['ws_seg_wavelet_addon']); else table($('#tb-sgwav'), [{ f: 'celltype' }, { f: 'cells', num: true, fmt: d3.format(',') }, { f: 'pct_loss_v1', label: '% cells with loss, CHASM chrom-disp', num: true, fmt: f2 }, { f: 'pct_loss_all', label: 'CHASM chrom-disp + add-on', num: true, fmt: f2 }, { f: 'OE_loss_v1', label: 'loss O/E CHASM chrom-disp', num: true, fmt: f2 }, { f: 'OE_loss_all', label: 'loss O/E CHASM chrom-disp + add-on', num: true, fmt: f2 }, { f: 'rank_OE_v1', label: 'rank CHASM chrom-disp', num: true }, { f: 'rank_OE_all', label: 'rank with add-on', num: true }], WA, 'key');
  }
  // ---------- chrY tab (chasm/chrY_rat; 2026-10-27) ----------
  function drawChry() {
    const st = state.cystudy, PC = ok('ws_chry_celltype'), PL = ok('ws_chry_library'), RC = ok('ws_chry_rna_call'), RR = ok('ws_chry_rna_ratio'), CP = ok('ws_chry_coupling'), GS = ok('ws_chry_gcslope'), RE = ok('ws_chry_recovery'), DP = ok('ws_chry_depth');
    const kp = $('#cy-kpis'); kp.replaceChildren();
    const all = PC && PC.find((x) => x.study === st && x.celltype === 'ALL'), rl = RC && RC.find((x) => x.study === st && x.call === 'LOY'), rg = RC && RC.find((x) => x.study === st && x.call === 'GOY');
    const r5 = RE && RE.find((x) => x.study === st && x.injected === 'loss' && num(x.injected_pct) === 5);
    [[`${st}: loss of Y`, all ? `${f2(num(all.loy_est_pct))}%` : '—', all ? `of male nuclei (95% CI ${f2(num(all.loy_lo))}–${f2(num(all.loy_hi))}); called ${f2(num(all.loy_called_pct))}% of ${d3.format(',')(num(all.n_testable))} testable` : ''],
     [`${st}: RNA of LOY nuclei`, rl ? f2(num(rl.log2_obs_exp)) : '—', rl ? `log2 chrY genes (CI ${f2(num(rl.lo))} to ${f2(num(rl.hi))}); XY ≈ 0` : ''],
     [`${st}: gain component`, all ? `${f1(num(all.goy_est_pct))}%` : '—', rg ? `not supported: RNA of GOY-called nuclei ${f2(num(rg.log2_obs_exp))} (a doubled Y would be +1)` : ''],
     [`${st}: recovery`, r5 ? `5% → ${f2(num(r5.est_loy_pct))}%` : '—', 'simulated LOY re-estimated']]
      .forEach(([l, v, s]) => { const c = document.createElement('div'); c.className = 'card kpi'; c.innerHTML = `<div class="l">${l}</div><div class="v">${v}</div><div class="s">${s}</div>`; kp.append(c); });
    const ec = $('#ch-cyct');
    if (!PC) fail(ec, ['ws_chry_celltype']); else {
      const r = PC.filter((x) => x.study === st && x.celltype !== 'ALL' && num(x.n_nuclei) >= 100).sort((a, b) => num(b.loy_est_pct) - num(a.loy_est_pct)); const cats = r.map((x) => x.celltype);
      $('#h-cyct').textContent = `Loss of Y by celltype — ${SL[st]}`;
      legend($('#lg-cyct'), [['estimated LOY % (mixture)', LOSS], ['called LOY % of testable', LOSS, true]]);
      signedBars(ec, cats, [{ name: 'estimated', color: LOSS, vals: new Map(r.map((x) => [x.celltype, [{ v: num(x.loy_est_pct), label: `estimated LOY ${f2(num(x.loy_est_pct))}% of ${d3.format(',')(num(x.n_nuclei))} nuclei; gain component ${f1(num(x.goy_est_pct))}% (no RNA support)` }]])) },
        { name: 'called', color: LOSS, outline: true, vals: new Map(r.map((x) => [x.celltype, [{ v: num(x.loy_called_pct), label: `called ${f2(num(x.loy_called_pct))}% of ${d3.format(',')(num(x.n_testable))} testable` }]])) }], { h: 260, yfmt: '.1f', xlab: (c) => c });
      ec.querySelectorAll('g text').forEach((t) => { if (cats.includes(t.textContent)) { t.setAttribute('transform', 'rotate(-30)'); t.setAttribute('text-anchor', 'end'); } });
    }
    const er = $('#ch-cyrat');
    if (!PL) fail(er, ['ws_chry_library']); else {
      const r = PL.filter((x) => x.study === st); const grp = (x) => (st === 'ADER24' ? `ADER24 ${x.diet}` : `RAID25 ${x.treatment}`);
      const cats = st === 'ADER24' ? ['ADER24 control', 'ADER24 adenine'] : ['RAID25 vehicle', 'RAID25 DCLK1-IN-1'];
      legend($('#lg-cyrat'), [['LOY %', LOSS], ['gain component % (no RNA support)', GAIN, true]]);
      strip(er, cats, r.flatMap((x, i) => [{ cat: grp(x), v: num(x.loy_est_pct), color: LOSS, dx: -8 + ((i * .618) % 1 - .5) * 8, title: x.rat, lines: [`LOY ${f2(num(x.loy_est_pct))}% of ${d3.format(',')(num(x.n_nuclei))} nuclei`] },
        { cat: grp(x), v: num(x.goy_est_pct), color: GAIN, hollow: true, dx: 8 + ((i * .618) % 1 - .5) * 8, title: x.rat, lines: [`gain component ${f1(num(x.goy_est_pct))}%`] }]), { h: 260 });
    }
    if (!RC) fail($('#tb-cyrna'), ['ws_chry_rna_call']); else table($('#tb-cyrna'), [{ f: 'call', label: 'DNA call' }, { f: 'n', label: 'nuclei', num: true, fmt: d3.format(',') }, { f: 'chrY_umi', label: 'chrY UMIs', num: true, fmt: d3.format(',') }, { f: 'log2_obs_exp', label: 'RNA log2 O/E', num: true, fmt: f2 }, { f: 'lo', label: 'CI low', num: true, fmt: f2 }, { f: 'hi', label: 'CI high', num: true, fmt: f2 }, { f: 'xist_pos_pct', label: '% Xist+', num: true, fmt: f1 }], RC.filter((x) => x.study === st), 'key');
    const ed = $('#ch-cyrna');
    if (!RR) fail(ed, ['ws_chry_rna_ratio']); else {
      const r = RR.filter((x) => x.study === st);
      scatter(ed, r.map((x) => ({ x: Math.max(-5, Math.min(3, num(x.dna_bin_mid))), y: num(x.log2_obs_exp), color: num(x.dna_bin_mid) < -3 ? LOSS : C(0), title: `DNA chrY log2 ratio ${x.bin}`, lines: [`RNA ${f2(num(x.log2_obs_exp))} [${f2(num(x.lo))}, ${f2(num(x.hi))}]`, `${d3.format(',')(num(x.n))} nuclei`] })),
        { h: 240, xd: [-5.5, 3.5], yd: [-3, 2], xl: 'DNA chrY log2 ratio (bin; extremes clipped)', yl: 'RNA log2 O/E', r: 5, op: .9, hrefs: [0], xfmt: '.0f' });
      const svg = d3.select(ed).select('svg'); const Wd = +svg.attr('viewBox').split(' ')[2]; const xs = d3.scaleLinear([-5.5, 3.5], [44, Wd - 8]).nice(), ys = d3.scaleLinear([-3, 2], [210, 8]).nice();
      svg.append('line').attr('x1', xs(-3)).attr('y1', ys(-3)).attr('x2', xs(2)).attr('y2', ys(2)).attr('stroke', 'var(--cds-chart-reference)').attr('stroke-dasharray', '4 3');
    }
    const eg = $('#ch-cygc');
    if (!CP) fail(eg, ['ws_chry_coupling']); else {
      const r = CP.filter((x) => x.study === st);
      legend($('#lg-cygc'), [['raw counts', C(0)], ['GC corrected', '#8a8984']]);
      scatter(eg, r.map((x) => ({ x: num(x.gc_pct), y: num(x.r), color: x.run === 'raw' ? (x.chrom === 'chrX' ? LOSS : C(0)) : '#8a8984', title: `${x.chrom} (${x.run})`, lines: [`r with chrY ${f2(num(x.r))}`, `GC ${f1(num(x.gc_pct))}%`] })),
        { h: 240, xd: [39, 47], yd: [-.6, .5], xl: 'chromosome GC % (chrY 38.9%)', yl: 'r with chrY', r: 5, op: .9, hrefs: [0], xfmt: '.0f' });
    }
    if (!GS) fail($('#tb-cygs'), ['ws_chry_gcslope']); else table($('#tb-cygs'), [{ f: 'run', label: 'counts' }, { f: 'study' }, { f: 'r_chrY_gcslope', label: 'r chrY ratio vs cell GC slope', num: true, fmt: f2 }, { f: 'r_chrX_gcslope', label: 'r chrX ratio vs cell GC slope', num: true, fmt: f2 }], GS, 'key');
    if (!RE) fail($('#tb-cyrec'), ['ws_chry_recovery']); else table($('#tb-cyrec'), [{ f: 'injected' }, { f: 'injected_pct', label: 'injected %', num: true, fmt: f1 }, { f: 'est_loy_pct', label: 'estimated LOY %', num: true, fmt: f2 }, { f: 'est_goy_pct', label: 'estimated gain %', num: true, fmt: f2 }], RE.filter((x) => x.study === st), 'key');
    if (!DP) fail($('#tb-cydep'), ['ws_chry_depth']); else table($('#tb-cydep'), [{ f: 'depth_bin', label: 'expected chrY reads' }, { f: 'n', label: 'nuclei', num: true, fmt: d3.format(',') }, { f: 'loy_est_pct', label: 'LOY %', num: true, fmt: f2 }, { f: 'goy_est_pct', label: 'gain component %', num: true, fmt: f1 }], DP.filter((x) => x.study === st), 'key');
  }
  function draw() {
    miss.clear(); mmiss.clear(); drawHeader();
    const CMT = { v1: 'CHASM chromosome dispersion call set (GC corrected + per-chromosome NB dispersion), BH padj < 0.001. One-copy spike-in sensitivity ~1–2%.',
      v2: 'v2 leave-one-chromosome-out factor model, BH padj < 0.001. One-copy loss sensitivity 33% ADER24 / 60% RAID25; RNA: v2-only losses ~30% real, gains not supported.',
      v2p05: 'v2 leave-one-chromosome-out factor model, BH padj < 0.05 (direction from the residual). More one-copy calls than padj < 0.001, with a higher false-call rate (Fragment distributions tab shows the null rate and RNA shift at each threshold); RNA validation was run at padj < 0.001.',
      v3: 'v3 NB model (v2 expectation, negative-binomial counts), BH padj < 0.001. Null false-call rate ≤ 0.06%; one-copy loss sensitivity 15% ADER24 / 34% RAID25. Held-out RNA: v3-only losses −0.41 (RAID25), gains ≈ 0.',
      v1p05: 'CHASM chromosome dispersion call set at BH padj < 0.05 (more one-copy calls, higher false-call rate).',
      v3p05seg: 'v3 NB model (padj < 0.05) + RAID25 wavelet segmental losses (≥ 20 Mb, CN ≥ 1.5 below the library median; RAID25 only).',
      v1p05seg: 'CHASM chromosome dispersion (padj < 0.05) + RAID25 wavelet segmental losses (≥ 20 Mb, CN ≥ 1.5 below the library median; RAID25 only).',
      v3seg: 'v3 NB model (padj < 0.001) + RAID25 wavelet segmental losses: a sub-chromosomal wavelet segment ≥ 20 Mb with CN ≥ 1.5 below the library median turns that cell × chromosome into a loss (RNA of these add-on segments −0.52; ADER24 unchanged, its wavelet-only losses have no RNA support). Partial-chromosome losses count as chromosome losses here.',
      v1seg: 'CHASM chromosome dispersion call set + RAID25 wavelet segmental losses (≥ 20 Mb, CN ≥ 1.5 below the library median, not already a v1 loss; RNA −0.52). ADER24 unchanged.',
      v1dc: 'CHASM chromosome dispersion, depletion-corrected (exploratory): each nucleus\'s chromosome counts corrected for nucleosome-depletion efficiency (TSS fraction, FRiP) and for 10 shared technical factors learned without the tested chromosome; LOSSES ONLY (no gain calls), cut calibrated so the matched null has ≤ 0.3% of nuclei with a loss. ADER24 loss RNA −0.71 vs −0.51 for the locked set; chr10 losses RNA-supported. About 20% fewer losses.',
      v1dcp05: 'CHASM chromosome dispersion, depletion-corrected (exploratory), losses only, at BH padj < 0.05 (more calls, higher false-call rate than the calibrated cut).',
      v3p05: 'v3 NB model (v2 expectation, negative-binomial counts), BH padj < 0.05 (direction from observed vs expected). Held-out RNA: v3-only losses −0.24 (RAID25), gains ≈ 0.' };
    const ncm = $('#n-cmodel'); const cmTab = ['ws', 'dens'].includes(state.tab); ncm.hidden = !cmTab; ncm.textContent = cmTab ? 'Call model: ' + CMT[state.cmodel] : '';
    $('#tk-model').textContent = `Call set: ${$('#c-cmodel').selectedOptions[0].textContent.replace(' (default)', '')}, padj < ${state.cpadj}. chrY excluded, ADER24 chr10/12 flagged unreliable. `;
    const t = state.tab;
    if (!made[t]) return;
    ({ ws: () => { drawWsMix(); drawWs(); }, dens: drawDens, mix: drawMix, seg: drawSeg, chry: drawChry, prev: drawPrev, groups: drawGroups, rna: drawRna, genes: () => { drawGenes(); drawCtGenes(); drawBurdenGenes(); drawDosageGenes(); }, motifs: () => { drawMotifs(); drawMotifDosage(); }, calib: drawCalib, methods: () => {} })[t]();
    const nc = $('#n-chaos'); const modelTab = ['prev', 'groups', 'rna', 'calib'].includes(t);
    nc.hidden = state.chaos !== 'exclude' && !mmiss.size;
    if (mmiss.size) { const rn = [...mmiss].filter((x) => x.includes('_rna_')), ot = [...mmiss].filter((x) => !x.includes('_rna_'));
      nc.textContent = (rn.length ? 'v3 RNA validation is held out until the model is frozen (RNA panels empty). ' : '') + (ot.length ? `Not available for the selected call model (panels left empty): ${ot.join(', ')}.` : ''); return; }
    nc.textContent = state.chaos !== 'exclude' ? '' : modelTab ? 'Chaotic / partial cells are excluded only from the call-model tabs (Prevalence, Fragment distributions, Estimated prevalence); this model-comparison tab uses all cells.'
      : miss.size ? `Chaotic / partial cells excluded (any reliable chromosome ratio ≥ 8 or ≥ 5 autosomes called: ADER24 461 cells, RAID25 839). Not yet available without them, so these panels still use all cells: ${[...miss].join(', ')}.`
      : 'Chaotic / partial cells excluded (any reliable chromosome ratio ≥ 8 or ≥ 5 autosomes called: ADER24 461 cells = 17% of calls, RAID25 839 cells = 35% of calls).';
  }
  dash.onData(draw);
  const named = location.hash.slice(1);
  show(['ws', 'dens', 'mix', 'seg', 'chry', 'prev', 'rna', 'genes', 'motifs', 'calib', 'methods'].includes(named) ? named : 'ws');
})();
