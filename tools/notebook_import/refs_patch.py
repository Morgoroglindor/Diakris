# Executed by make_core.py: reference spectra (load / keep / compare / find the best match), shown on the UV-vis plot.
REF_BLOCK = """
# ------------------------------------------------------------------------------------------------ reference spectra
# Stored in STYLE['refs'] (name, wavelengths, absorbances, colour, line style, ...) so they travel with the saved style.
REF_OPTS = dict(scale=True, lo=220.0, hi=700.0, sim=True)
REF_COLORS = ['#d62728', '#1f77b4', '#9467bd', '#ff7f0e', '#17becf', '#8c564b']


def _clean_refs(v):
    out = []
    for r in list(v or [])[:12]:
        try:
            x = np.asarray(r['wl'], float); y = np.asarray(r['a'], float)
            if len(x) != len(y):
                continue
            ok = np.isfinite(x) & np.isfinite(y); x, y = x[ok], y[ok]
            o = np.argsort(x); x, y = x[o], y[o]
            keep = np.concatenate([[True], np.diff(x) > 0]); x, y = x[keep], y[keep]
            if len(x) < 5:
                continue
            ls = r.get('ls', '-')
            out.append(dict(name=str(r.get('name', 'reference'))[:60] or 'reference', wl=[round(float(a), 3) for a in x],
                            a=[round(float(b), 5) for b in y], color=mcolors.to_hex(r.get('color', '#d62728')),
                            ls=ls if ls in ('-', '--', ':', '-.') else '-', lw=float(np.clip(float(r.get('lw', 1.2)), 0.2, 6)),
                            show=bool(r.get('show', True)), src='pda' if r.get('src') == 'pda' else 'csv'))
        except (KeyError, TypeError, ValueError, AttributeError):
            continue
    return out


def _clean_refopts(v):
    o = dict(REF_OPTS)
    try:
        v = dict(v or {})
        o['scale'] = bool(v.get('scale', o['scale'])); o['sim'] = bool(v.get('sim', o['sim']))
        lo, hi = float(v.get('lo', o['lo'])), float(v.get('hi', o['hi']))
        if hi - lo >= 10:
            o['lo'], o['hi'] = float(np.clip(lo, 150, 1200)), float(np.clip(hi, 150, 1200))
    except (TypeError, ValueError):
        pass
    return o


def spec_similarity(g, v, x, y, lo, hi):
    # cosine of the angle between two spectra over [lo, hi] nm on a 1 nm grid: 1 = identical shape
    grid = np.arange(lo, hi + 0.5, 1.0)
    a = np.interp(grid, g, v, left=np.nan, right=np.nan); b = np.interp(grid, x, y, left=np.nan, right=np.nan)
    ok = np.isfinite(a) & np.isfinite(b)
    if ok.sum() < 5:
        return float('nan')
    a, b = a[ok], b[ok]; d = float(np.linalg.norm(a) * np.linalg.norm(b))
    return float(a @ b / d) if d > 0 else float('nan')


"""
REF_PAGE = """
    # ---- reference spectra: tab 'Reference spectra'
    _RF_WIDGETS = (('rf_scale', 'scale'), ('rf_lo', 'lo'), ('rf_hi', 'hi'), ('rf_sim', 'sim'))

    def _ref_page(self, page, row, note):
        px = lambda v: w.Layout(width=f'{v}px')
        D = lambda d, dw=150: dict(description=d, style={'description_width': f'{dw}px'})
        sub = lambda s: w.HTML(f"<div class='pda-sub'>{s}</div>")
        self._rlock = True
        self.rf_file = w.Button(description='Load from file…', tooltip='CSV / TXT with wavelength (nm) and absorbance columns', layout=px(150))
        self.rf_cur = w.Button(description='Use cursor spectrum', tooltip='Keep the spectrum shown now as a reference: it stays when you open another file', layout=px(170))
        self.rf_run = w.Button(description='From a data file…', tooltip='The spectrum at a retention time of another data file', layout=px(150))
        self.rf_dir = w.Button(description='… from a .D / .raw folder', layout=px(180))
        self.rf_list = w.Select(options=[], rows=6, layout=w.Layout(width='100%'))
        self.rf_del = w.Button(description='Remove', layout=px(90)); self.rf_clear = w.Button(description='Clear all', layout=px(90))
        self.rf_show = w.Checkbox(True, description='Show on the UV-vis plot', indent=False, layout=px(250))
        self.rf_name = w.Text(value='', continuous_update=False, layout=px(320), **D('Name', 100))
        self.rf_color = w.ColorPicker(concise=False, layout=px(250), **D('Colour', 100))
        self.rf_ls = w.Dropdown(options=[('solid', '-'), ('dashed', '--'), ('dotted', ':'), ('dash-dot', '-.')], value='-', layout=px(250), **D('Line style', 100))
        self.rf_lw = w.BoundedFloatText(value=1.2, min=0.2, max=6, step=0.1, layout=px(250), **D('Line width', 100))
        self.rf_scale = w.Checkbox(True, description='Scale references to the cursor spectrum (same height at the strongest band)', indent=False, layout=px(520))
        self.rf_sim = w.Checkbox(True, description='Show the match (similarity) in the legend', indent=False, layout=px(340))
        self.rf_lo = w.BoundedFloatText(value=220, min=150, max=1100, step=10, layout=px(250), **D('Compare from (nm)', 150))
        self.rf_hi = w.BoundedFloatText(value=700, min=200, max=1200, step=10, layout=px(250), **D('to (nm)', 150))
        self.rf_find = w.Button(description='Find best match', tooltip='Compare every integrated peak with the selected reference and jump to the best one; press again for the next', layout=px(150))
        self.rf_find.add_class('pda-primary')
        self.rf_info = w.HTML()
        S = self._safe
        self.rf_list.observe(S(lambda ch: None if self._rlock else self._push_refs()), 'value')
        for a, k in (('rf_show', 'show'), ('rf_name', 'name'), ('rf_color', 'color'), ('rf_ls', 'ls'), ('rf_lw', 'lw')):
            getattr(self, a).observe(S(lambda ch, k=k: self._on_rf_edit(k, ch)), 'value')
        for a, k in self._RF_WIDGETS:
            getattr(self, a).observe(S(lambda ch, k=k: self._on_rf_opt(k, ch)), 'value')
        for b, fn in ((self.rf_file, self._rf_from_file), (self.rf_cur, self._rf_from_cursor), (self.rf_run, self._rf_from_run),
                      (self.rf_dir, lambda: self._rf_from_run(True)), (self.rf_del, self._rf_remove), (self.rf_clear, self._rf_clear),
                      (self.rf_find, self._rf_find)):
            b.on_click(S(lambda _b, fn=fn: fn()))
        self._rlock = False
        self._ref_ready = True
        self._push_refs()
        return page(row(self.rf_file, self.rf_cur, self.rf_run, self.rf_dir),
                    w.HBox([w.VBox([sub('References'), self.rf_list, row(self.rf_del, self.rf_clear)], layout=w.Layout(width='49%', min_width='400px')),
                            w.VBox([sub('Selected reference'), self.rf_show, self.rf_name, self.rf_color, self.rf_ls, self.rf_lw],
                                   layout=w.Layout(width='49%', min_width='400px'))],
                           layout=w.Layout(align_items='flex-start', flex_flow='row wrap', justify_content='space-between')),
                    row(self.rf_scale), row(self.rf_sim), row(self.rf_lo, self.rf_hi), row(self.rf_find), self.rf_info,
                    note('A reference is drawn over the UV-vis spectrum of the cursor (legend shows its similarity: 1.000 = identical shape over the '
                         'compared range). With <i>Normalize</i> on in the Spectrum tab everything is scaled to 1. References are kept with the style '
                         '(<i>Save style</i> in the Display tab), so they stay when you open another file.'))

    def _rf_sel(self):
        v = self.rf_list.value
        return v if isinstance(v, int) and 0 <= v < len(STYLE['refs']) else None

    def _on_rf_edit(self, key, ch):
        if self._rlock:
            return
        i = self._rf_sel()
        if i is None:
            return
        refs = [dict(r) for r in STYLE['refs']]; refs[i][key] = ch['new']
        STYLE['refs'] = _clean_refs(refs)
        self._push_refs(keep=i); self.draw_spec()

    def _on_rf_opt(self, key, ch):
        if self._rlock:
            return
        o = dict(STYLE['refs_opts']); o[key] = ch['new']
        STYLE['refs_opts'] = _clean_refopts(o)
        self._push_refs(); self.draw_spec()

    def _push_refs(self, keep=None):
        # STYLE['refs'] -> the Reference tab widgets (no redraw)
        if not getattr(self, '_ref_ready', False):
            return
        refs, o = STYLE['refs'], STYLE['refs_opts']; self._rlock = True
        try:
            cur = keep if keep is not None else self._rf_sel()
            self.rf_list.options = [(('● ' if r['show'] else '○ ') + r['name'], i) for i, r in enumerate(refs)]
            if refs:
                cur = min(cur if cur is not None else 0, len(refs) - 1); self.rf_list.value = cur
            sel = refs[cur] if refs else None
            for wd in (self.rf_show, self.rf_name, self.rf_color, self.rf_ls, self.rf_lw, self.rf_del):
                wd.disabled = sel is None
            if sel:
                for a, k in (('rf_show', 'show'), ('rf_name', 'name'), ('rf_color', 'color'), ('rf_ls', 'ls'), ('rf_lw', 'lw')):
                    if getattr(self, a).value != sel[k]:
                        getattr(self, a).value = sel[k]
            for a, k in self._RF_WIDGETS:
                if getattr(self, a).value != o[k]:
                    getattr(self, a).value = o[k]
            self.rf_clear.disabled = self.rf_find.disabled = not refs
        finally:
            self._rlock = False
        self._ref_info_update()

    def _ref_info_update(self, error=None):
        if getattr(self, 'rf_info', None) is None:
            return
        parts = []
        if error:
            parts.append(f"<span class='pda-err'>{html.escape(error)}</span>")
        sims = [(n, s) for n, s in getattr(self, '_rf_sims', []) if s == s]
        o = STYLE['refs_opts']
        if sims:
            parts.append(f"Match with the cursor spectrum ({o['lo']:.0f}–{o['hi']:.0f} nm): " + ' · '.join(f"<b>{html.escape(n)}</b> {s:.3f}" for n, s in sims))
        rank = getattr(self, '_rf_rank', None)
        if rank:
            k = getattr(self, '_rf_rank_i', 0)
            parts.append(f"Best-matching peaks (showing {k + 1} of {len(rank)}): " + ', '.join(f"{tt:.2f} min ({s:.3f})" for s, tt in rank[:6]))
        self.rf_info.value = ("<div class='pda-note'>" + '<br>'.join(parts) + '</div>') if parts else ''

    def _rf_add(self, name, x, y, src):
        refs = [dict(r) for r in STYLE['refs']]
        refs.append(dict(name=name, wl=[float(a) for a in x], a=[float(b) for b in y], color=REF_COLORS[len(refs) % len(REF_COLORS)],
                         ls='-', lw=1.2, show=True, src=src))
        new = _clean_refs(refs)
        if len(new) != len(refs):
            self._ref_info_update('This spectrum could not be added (at least 5 wavelength points are needed; at most 12 references).')
            return
        STYLE['refs'] = new
        self._rf_rank = None
        self._push_refs(keep=len(new) - 1); self.draw_spec()

    def _rf_from_file(self):
        from PyQt6.QtWidgets import QApplication, QFileDialog, QInputDialog
        from advisor_core import load_table
        parent = QApplication.activeWindow()
        path = QFileDialog.getOpenFileName(parent, 'Reference spectrum (wavelength, absorbance)', os.path.dirname(os.path.abspath(lcd.path)),
                                           'Spectra (*.csv *.txt *.tsv *.asc *.dat);;All files (*.*)')[0]
        if not path:
            return
        try:
            df = load_table(path)
            if df.shape[1] < 2:
                raise ValueError('need a wavelength column and an absorbance column')
            col = 1
            if df.shape[1] > 2:
                names = [str(c) for c in df.columns[1:]]
                pick, ok = QInputDialog.getItem(parent, 'Reference spectrum', 'Absorbance column', names, 0, False)
                if not ok:
                    return
                col = 1 + names.index(pick)
            self._rf_add(os.path.splitext(os.path.basename(path))[0], df.iloc[:, 0].to_numpy(float), df.iloc[:, col].to_numpy(float), 'csv')
        except Exception as ex:
            self._ref_info_update(f'Could not read {os.path.basename(path)}: {ex}')

    def _rf_from_run(self, folder=False):
        from PyQt6.QtWidgets import QApplication, QFileDialog, QInputDialog
        parent = QApplication.activeWindow(); start = os.path.dirname(os.path.abspath(lcd.path))
        path = (QFileDialog.getExistingDirectory(parent, 'Agilent .D or Waters .raw folder', start) if folder else
                QFileDialog.getOpenFileName(parent, 'Data file with the reference spectrum', start, DATA_FILTER)[0])
        if not path:
            return
        try:
            src = open_data(path)
            try:
                t2, wl2, A2 = src.pda(); nm = src.name
            finally:
                src.close()
            if len(wl2) < 5 or wl2[-1] - wl2[0] < 20:
                raise ValueError('this file has no PDA spectra')
            band = A2[:, (wl2 >= self.wl_s.value - 2) & (wl2 <= self.wl_s.value + 2)]
            default = float(t2[int(np.argmax(band.mean(axis=1)))]) if band.size else float(t2[len(t2) // 2])
            tt, ok = QInputDialog.getDouble(parent, 'Reference spectrum', f'Retention time in {nm} (min)', round(default, 3), float(t2[0]), float(t2[-1]), 3)
            if not ok:
                return
            j = int(np.argmin(abs(t2 - tt)))
            self._rf_add(f'{nm} @ {t2[j]:.2f} min', wl2, A2[max(j - 1, 0):j + 2].astype(float).mean(axis=0), 'pda')
        except Exception as ex:
            self._ref_info_update(f'Could not use {os.path.basename(path)}: {ex}')

    def _rf_from_cursor(self):
        j, n, jb, u, g, v = self.processed_spectrum(self.tsel.value)
        self._rf_add(f'{lcd.name} @ {t[j]:.2f} min', g, v, 'csv')

    def _rf_remove(self):
        i = self._rf_sel()
        if i is not None:
            refs = [r for k, r in enumerate(STYLE['refs']) if k != i]
            STYLE['refs'] = _clean_refs(refs); self._rf_rank = None
            self._push_refs(keep=max(i - 1, 0)); self.draw_spec()

    def _rf_clear(self):
        STYLE['refs'] = []; self._rf_rank = None
        self._push_refs(); self.draw_spec()

    def _rf_find(self):
        refs, o = STYLE['refs'], STYLE['refs_opts']
        i = self._rf_sel()
        if i is None:
            i = next((k for k, r in enumerate(refs) if r['show']), 0)
        if not refs:
            return
        r = refs[i]
        rts = np.unique(np.round([q['rt'] for q in self.rows], 4))
        if not len(rts):
            self._ref_info_update('No integrated peaks to compare: detect peaks first (Peak detection tab).')
            return
        key = (i, r['name'], len(rts))
        if getattr(self, '_rf_rank_key', None) == key and getattr(self, '_rf_rank', None):
            self._rf_rank_i = (self._rf_rank_i + 1) % len(self._rf_rank)
        else:
            idx = np.array([int(np.argmin(abs(t - x))) for x in rts])
            S = np.stack([A[max(j - 1, 0):j + 2].astype(float).mean(axis=0) for j in idx])
            m = (wl >= o['lo']) & (wl <= o['hi'])
            rv = np.interp(wl[m], r['wl'], r['a'], left=np.nan, right=np.nan); ok = np.isfinite(rv)
            S, rv = S[:, m][:, ok], rv[ok]
            if rv.size < 5:
                self._ref_info_update('The reference does not cover the compared wavelength range.')
                return
            cos = (S @ rv) / (np.linalg.norm(S, axis=1) * np.linalg.norm(rv) + 1e-12)
            order = np.argsort(-cos)
            self._rf_rank = [(float(cos[k]), float(t[idx[k]])) for k in order]
            self._rf_rank_i = 0; self._rf_rank_key = key
        self.tsel.value = self._rf_rank[self._rf_rank_i][1]
        self._ref_info_update()

    def _draw_refs(self, ax, g, v, sc, x0, x1, seen):
        # reference spectra on the UV-vis plot; returns how many were drawn
        refs = [r for r in STYLE['refs'] if r['show']]
        self._rf_sims = []
        if not refs:
            self._ref_info_update()
            return 0
        o = STYLE['refs_opts']; norm = self.sp_norm.value; LW = STYLE['line_scale']
        mv = (g >= o['lo']) & (g <= o['hi'])
        live_max = float(np.abs(v[mv]).max()) if mv.any() else float(np.abs(v).max() or 1.0)
        for r in refs:
            x, y = np.asarray(r['wl'], float), np.asarray(r['a'], float)
            if r['src'] == 'pda' and (self.sp_bw.value or self.sp_mask.value):
                bw_ = self.sp_bw.value
                x, y = clean_spectrum(x, y, bw_, self.sp_mask.value, 1.0 if bw_ else None)
            m = (x >= o['lo']) & (x <= o['hi'])
            peak = float(np.abs(y[m]).max()) if m.any() else float(np.abs(y).max())
            peak = peak or 1.0
            k = 1.0 / peak if norm else (live_max / peak if o['scale'] else 1.0)
            sim = spec_similarity(g, v, x, y, o['lo'], o['hi'])
            self._rf_sims.append((r['name'], sim))
            lab = r['name'] + (f' · {sim:.3f}' if o['sim'] and sim == sim else '')
            ax.plot(x, y * k, color=r['color'], lw=r['lw'] * LW, ls=r['ls'], label=lab, zorder=2.5)
            seen.append((y * k)[(x >= x0) & (x <= x1)])
        self._ref_info_update()
        return len(refs)

"""
gsub("STYLE_DEFAULT = dict(", REF_BLOCK + "STYLE_DEFAULT = dict(")
gsub("    spec={}, mss={}, grad=dict(GRAD_DEFAULT))", "    spec={}, mss={}, grad=dict(GRAD_DEFAULT), refs=[], refs_opts=dict(REF_OPTS))")
gsub("            elif k == 'grad': v = _clean_grad(v)\n", "            elif k == 'grad': v = _clean_grad(v)\n            elif k == 'refs': v = _clean_refs(v)\n            elif k == 'refs_opts': v = _clean_refopts(v)\n")
gsub("'cmap', 'fill_alpha', 'grad')}", "'cmap', 'fill_alpha', 'grad', 'refs', 'refs_opts')}")
gsub("        pages.append(self._grad_page(page, row, note)); names.append('Gradient (%B)')\n",
     "        pages.append(self._grad_page(page, row, note)); names.append('Gradient (%B)')\n        pages.append(self._ref_page(page, row, note)); names.append('Reference spectra')\n")
gsub("            self._push_grad()\n        finally:\n            self._slock = False\n", "            self._push_grad()\n            self._push_refs()\n        finally:\n            self._slock = False\n")
gsub("    def _head_html(self):", REF_PAGE + "    def _head_html(self):")
# draw on the spectrum plot
gsub("        seen.append((v * sc)[(g >= x0) & (g <= x1)])\n        maxima, minima = band_extrema(g, v)\n",
     "        seen.append((v * sc)[(g >= x0) & (g <= x1)])\n        nref = self._draw_refs(ax, g, v, sc, x0, x1, seen)\n        maxima, minima = band_extrema(g, v)\n")
gsub("        if self.pins:\n            legend(ax, fontsize=P['legend_size'], loc='upper right', handlelength=1.4, borderaxespad=0.6)\n",
     "        if self.pins or nref:\n            legend(ax, fontsize=P['legend_size'], loc='upper right', handlelength=1.4, borderaxespad=0.6)\n")
