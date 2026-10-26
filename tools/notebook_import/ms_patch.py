# Executed by make_core.py (shares its globals: src, gsub, ...). MS baseline + mouse zoom on chromatograms / mass spectrum.
MS_METHODS = '''
    # ---- MS trace baseline: none / asls / asls between break points (steps such as the TIC jump at high %B)
    def _ms_breaks(self, tm, tic):
        txt = (self.ms_breaks.value or '').strip().lower()
        if txt in ('none', 'no', '-'):
            brk, how = [], 'no break points'
        elif txt:
            brk = sorted(float(x) for x in re.findall(r'[-+]?\\d+\\.?\\d*', txt)); how = 'typed'
        else:
            brk, how = find_steps(tm, tic), 'automatic'
        self.ms_blinfo.value = ("<div class='pda-note'>Break points (%s): %s.</div>"
                                % (how, ', '.join(f'{b:.2f} min' for b in brk) if brk else 'none'))
        return brk

    def refresh_ms(self):
        """MS settings changed: recompute the MS traces only (the PDA part is untouched)."""
        mode = self.ms_blm.value
        self.ms_lam.disabled = self.ms_p.disabled = mode == 'none'
        self.ms_breaks.disabled = mode != 'seg'
        self.compute_ms()
        self._peak_rts = np.unique(np.round([q['rt'] for q in self.rows + self.ms_rows], 4))
        self.update_jump(); self.update_status()
        self.draw_ms_chrom(); self._export_preview()
        self.table_box.value = self.table_html()

    # ---- mouse on the chromatograms and the mass spectrum: wheel = zoom, drag = pan, click = move the cursor, double-click = reset
    _mss_x = None
    _mss_y = None
    _gdrag = None

    def _g_note(self, key, geo=None, lim=None):
        d = self.__dict__.setdefault('_gstate', {}).setdefault(key, {})
        if geo is not None: d['geo'] = geo
        if lim is not None: d['lim'] = lim

    def _y_override(self, key, tag, y0, y1):
        o = self.__dict__.setdefault('_ylim', {}).get(key)
        return (o[1], o[2]) if o and o[0] == tag else (y0, y1)

    def _mouse_handlers(self, on):
        mk = lambda key: self._safe(lambda e: self._on_mouse_g(key, e)) if on else None
        self.img_spec.set_mouse_handler(self._safe(self._on_mouse) if on else None)
        self.img_chrom.set_mouse_handler(mk('C'))
        if self.ms_ok:
            self.img_msc.set_mouse_handler(mk('MC')); self.img_mss.set_mouse_handler(mk('MS'))

    def _ptr_g(self, key, e):
        st = self.__dict__.get('_gstate', {}).get(key, {})
        fig = {'C': self.figC, 'MC': self.figMC, 'MS': self.figMS}[key]
        bw, bh = e.get('boundingRectWidth'), e.get('boundingRectHeight')
        if not (st.get('geo') and st.get('lim') and bw and bh and 'relativeX' in e):
            return None
        W, H = fig.get_size_inches(); left, bot, axw, axh = st['geo']
        fx = (e['relativeX'] / bw * W - left) / axw
        fy = ((1 - e['relativeY'] / bh) * H - bot) / axh
        if 0 <= fx <= 1 and 0 <= fy <= 1: region = 'axes'
        elif 0 <= fx <= 1 and fy < 0: region = 'x'
        elif 0 <= fy <= 1 and fx < 0: region = 'y'
        else: region = None
        return region, fx, fy

    def _lims_g(self, key):
        if key == 'MS':
            x0, x1, y0, y1 = self._gstate['MS']['lim']
        else:
            (x0, x1), (y0, y1) = self.view.value, self._gstate[key]['lim']
        return (x0, x1), (y0, y1)

    def _apply_g(self, key, x=None, y=None):
        if key == 'MS':
            if x is not None:
                lo, hi = self._ms_mzrange
                a, b = x; wd = max(b - a, 2.0)
                a = min(max(a, lo - 20), hi + 20 - wd); self._mss_x = (a, a + wd)
            if y is not None: self._mss_y = (y[0], y[1])
            self.draw_ms_spec(); return
        if y is not None:
            tag = self.mode.value if key == 'C' else self.ms_norm.value
            self.__dict__.setdefault('_ylim', {})[key] = (tag, y[0], y[1])
        self._fast = True                                          # traces only now, full quality when the mouse stops
        if x is not None:
            self.set_view(x[0], x[1], mark_custom=True)
        elif key == 'C':
            self.draw_main(); w.call_later('settle', 200, self._safe(self._settle))
        else:
            self.draw_ms_chrom(); w.call_later('settle', 200, self._safe(self._settle))

    def _reset_g(self, key):
        if key == 'MS':
            self._mss_x = self._mss_y = None; self.draw_ms_spec(); return
        self.__dict__.setdefault('_ylim', {}).clear()
        self._vlock = True; self.zoom.value = 0.0; self._vlock = False
        self.set_view(float(t[0]), float(t[-1]))

    def _on_mouse_g(self, key, e):
        typ = e.get('type')
        if typ in ('mouseup', 'mouseleave'):
            d, self._gdrag = self._gdrag, None
            if typ == 'mouseup' and d and not d['moved'] and key in ('C', 'MC') and d['region'] == 'axes':
                if key == 'C':
                    self.tsel.value = float(t[int(np.argmin(abs(t - d['xp'])))])
                else:
                    self.ms_t.value = float(min(max(d['xp'], self.ms_t.min), self.ms_t.max))
            return
        p = self._ptr_g(key, e)
        if p is None or p[0] is None:
            return
        region, fx, fy = p
        (x0, x1), (y0, y1) = self._lims_g(key)
        xp, yp = x0 + min(max(fx, 0), 1) * (x1 - x0), y0 + min(max(fy, 0), 1) * (y1 - y0)
        if typ == 'dblclick':
            self._reset_g(key)
        elif typ == 'wheel':
            f = (0.8 if e.get('deltaY', 0) < 0 else 1.25) ** max(int(e.get('steps', 1)), 1)     # wheel up = zoom in
            zx = region in ('axes', 'x') and not (region == 'axes' and e.get('ctrlKey'))
            zy = region == 'y' or (region == 'axes' and bool(e.get('ctrlKey')))
            self._apply_g(key, x=(xp - (xp - x0) * f, xp + (x1 - xp) * f) if zx else None,
                          y=(yp - (yp - y0) * f, yp + (y1 - yp) * f) if zy else None)
        elif typ == 'mousedown':
            self._gdrag = dict(region=region, fx=fx, fy=fy, xl=(x0, x1), yl=(y0, y1), xp=xp, moved=False,
                               px=e.get('relativeX', 0), py=e.get('relativeY', 0))
        elif typ == 'mousemove' and self._gdrag:
            d = self._gdrag
            if not d['moved'] and abs(e.get('relativeX', 0) - d['px']) + abs(e.get('relativeY', 0) - d['py']) < 5:
                return
            d['moved'] = True
            dx, dy = fx - d['fx'], fy - d['fy']; a, b = d['xl']; c, g = d['yl']
            pan_y = (self._mss_y is not None) if key == 'MS' else (self.__dict__.get('_ylim', {}).get(key) is not None)
            self._apply_g(key, x=(a - dx * (b - a), b - dx * (b - a)) if d['region'] in ('axes', 'x') else None,
                          y=(c - dy * (g - c), g - dy * (g - c)) if (pan_y and d['region'] in ('axes', 'y')) else None)

'''
gsub("    def add_manual(self):", MS_METHODS + "    def add_manual(self):")
gsub("channel_label, clean_spectrum\n", "channel_label, clean_spectrum, find_steps, segmented_baseline\n")
gsub("            self.ms_norm = w.Checkbox(True, description='Normalize traces', indent=False, layout=px(140))\n",
     "            self.ms_norm = w.Checkbox(True, description='Normalize traces', indent=False, layout=px(140))\n"
     "            self.ms_blm = w.Dropdown(options=[('none', 'none'), ('asls', 'asls'), ('asls by segments', 'seg')], value='seg',\n"
     "                                     layout=px(330), **D('MS baseline', 100))\n"
     "            self.ms_p = w.BoundedFloatText(value=0.001, min=1e-5, max=0.5, step=0.001, layout=px(255), **D('Asymmetry p', 100))\n"
     "            self.ms_lam = w.FloatSlider(value=5.0, min=2, max=9, step=0.5, continuous_update=False, readout_format='.1f',\n"
     "                                        layout=px(450), **D('Smoothness (log₁₀ λ)', 150))\n"
     "            self.ms_breaks = w.Text(value='', placeholder='empty = automatic;  e.g. 46.8, 57.5;  none = no breaks',\n"
     "                                    continuous_update=False, layout=px(450), **D('Break points (min)', 150))\n"
     "            self.ms_showbl = w.Checkbox(False, description='Show raw trace and fitted baseline', indent=False, layout=px(260))\n"
     "            self.ms_blinfo = w.HTML()\n")
gsub("            pages.append(page(row(self.ev, self.tic_on, self.ms_norm), row(self.eic_txt, w.Label('± m/z'), self.eic_tol),\n",
     "            pages.append(page(row(self.ev, self.tic_on, self.ms_norm), row(self.eic_txt, w.Label('± m/z'), self.eic_tol),\n"
     "                              row(self.ms_blm, self.ms_p), self.ms_lam, self.ms_breaks, row(self.ms_showbl), self.ms_blinfo,\n")
gsub("            self.ms_avg.observe(S(lambda ch: self.draw_ms_spec()), 'value')\n",
     "            self.ms_avg.observe(S(lambda ch: self.draw_ms_spec()), 'value')\n"
     "            for c in (self.ms_blm, self.ms_lam, self.ms_p, self.ms_breaks):\n"
     "                c.observe(S(lambda ch: self.refresh_ms()), 'value')\n"
     "            self.ms_showbl.observe(S(lambda ch: self.draw_ms_chrom()), 'value')\n")
gsub("        for i, (label, y) in enumerate(items):\n            peaks = []\n            if self.auto_on.value and len(y) > 5 and y.max() > 0:",
     "        mode = self.ms_blm.value; brk = None\n"
     "        for i, (label, y) in enumerate(items):\n"
     "            y_raw, bl = y, np.zeros_like(y)\n"
     "            if mode != 'none' and len(y) > 8 and y.max() > 0:\n"
     "                if mode == 'seg' and brk is None: brk = self._ms_breaks(tm, lcd.tic[sel].astype(float))\n"
     "                bl = segmented_baseline(tm, y, brk if mode == 'seg' else [], 10 ** self.ms_lam.value, self.ms_p.value)\n"
     "                y = y - bl\n"
     "            peaks = []\n            if self.auto_on.value and len(y) > 5 and y.max() > 0:")
gsub("self.ms_res.append(dict(label=label, t=tm, y=y, peaks=peaks, color=col))", "self.ms_res.append(dict(label=label, t=tm, y=y, peaks=peaks, color=col, y_raw=y_raw, bl=bl))")
gsub("            vis = (r['t'] >= v0) & (r['t'] <= v1)\n            ax.plot(r['t'], y * s, color=col, lw=0.8 * STYLE['line_scale'], label=r['label']); seen.append(y[vis] * s)",
     "            vis = (r['t'] >= v0) & (r['t'] <= v1)\n"
     "            if self.ms_showbl.value and np.any(r['bl']):\n"
     "                ax.plot(r['t'], r['y_raw'] * s, color=col, lw=0.6 * STYLE['line_scale'], alpha=0.35)\n"
     "                ax.plot(r['t'], r['bl'] * s, color='0.45', lw=0.9 * STYLE['line_scale'], ls='-.')\n"
     "                seen += [r['y_raw'][vis] * s, r['bl'][vis] * s]\n"
     "            ax.plot(r['t'], y * s, color=col, lw=0.8 * STYLE['line_scale'], label=r['label']); seen.append(y[vis] * s)")
gsub("        y0, y1 = nice_ylim(seen, top=0.15 if lab else 0.05, bottom=0.03)\n        ax.set_xlim(v0, v1); ax.set_ylim(y0, y1)",
     "        y0, y1 = nice_ylim(seen, top=0.15 if lab else 0.05, bottom=0.03)\n        y0, y1 = self._y_override('MC', norm, y0, y1)\n        ax.set_xlim(v0, v1); ax.set_ylim(y0, y1)\n        self._g_note('MC', lim=(y0, y1))")
gsub("        ax = place(f, M_LEFT, bot, axw, axh)\n        v0, v1 = self.view.value; norm", "        ax = place(f, M_LEFT, bot, axw, axh)\n        self._g_note('MC', geo=(M_LEFT, bot, axw, axh))\n        v0, v1 = self.view.value; norm")
gsub("                           bottom=0.12 if lab and any(m[4] for m in marks) else 0.05)\n        ax.set_xlim(v0, v1); ax.set_ylim(y0, y1)\n",
     "                           bottom=0.12 if lab and any(m[4] for m in marks) else 0.05)\n        y0, y1 = self._y_override('C', self.mode.value, y0, y1)\n        ax.set_xlim(v0, v1); ax.set_ylim(y0, y1)\n        self._g_note('C', lim=(y0, y1))\n")
gsub("        ax = place(f, M_LEFT, M_BOT, axw, AX_H)\n", "        ax = place(f, M_LEFT, M_BOT, axw, AX_H)\n        self._g_note('C', geo=(M_LEFT, M_BOT, axw, AX_H))\n")
gsub("        axh = G['axh']; ax = place(f, G['left'], G['bot'], G['axw'], axh)\n        sel, tm, j, lo, hi = self.ms_scan()",
     "        axh = G['axh']; ax = place(f, G['left'], G['bot'], G['axw'], axh)\n        self._g_note('MS', geo=(G['left'], G['bot'], G['axw'], axh))\n        sel, tm, j, lo, hi = self.ms_scan()")
gsub("            x0, x1, y0, y1 = mz.min() - 10, mz.max() + 10, 0.0, float(it.max()) * 1.15\n            ax.set_xlim(x0, x1); ax.set_ylim(y0, y1)\n            chosen = []\n            for k in np.argsort(it)[::-1]:                   # strongest ions, at least 5 m/z apart\n                if len(chosen) >= 12: break\n",
     "            x0, x1, y0, y1 = mz.min() - 10, mz.max() + 10, 0.0, float(it.max()) * 1.15\n"
     "            self._ms_mzrange = (float(mz.min()), float(mz.max()))\n"
     "            if self._mss_x: x0, x1 = self._mss_x\n"
     "            vis_ = (mz >= x0) & (mz <= x1)\n"
     "            if self._mss_y: y0, y1 = self._mss_y\n"
     "            elif self._mss_x and vis_.any(): y1 = float(it[vis_].max()) * 1.15       # zoomed: fit the tallest visible ion\n"
     "            ax.set_xlim(x0, x1); ax.set_ylim(y0, y1)\n"
     "            self._g_note('MS', lim=(x0, x1, y0, y1))\n"
     "            chosen = []\n            for k in np.argsort(it)[::-1]:                   # strongest ions, at least 5 m/z apart\n                if len(chosen) >= 12: break\n                if not vis_[k]: continue\n")
gsub("        cols = [('Time (min)', tm[m])] + [(f\"{r['label']} (counts)\", r['y'][m]) for r in self.ms_res]\n",
     "        cols = [('Time (min)', tm[m])] + [(f\"{r['label']} (counts)\", r['y'][m]) for r in self.ms_res]\n"
     "        if self.ex_raw.value:\n"
     "            for r in self.ms_res:\n"
     "                cols += [(f\"{r['label']} raw (counts)\", r['y_raw'][m]), (f\"{r['label']} baseline (counts)\", r['bl'][m])]\n")
