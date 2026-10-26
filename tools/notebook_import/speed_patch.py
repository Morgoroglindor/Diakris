# Executed by make_core.py: faster drawing with the same look (collections instead of per-peak artists, autoscale off,
# deferred spectrum redraws while the cursor moves, lines-only drawing while the view is being dragged / zoomed).
gsub("        self._g_note('C', geo=(M_LEFT, M_BOT, axw, AX_H))\n", "        self._g_note('C', geo=(M_LEFT, M_BOT, axw, AX_H))\n        ax.set_autoscale_on(False)\n")
gsub("        self._g_note('MC', geo=(M_LEFT, bot, axw, axh))\n", "        self._g_note('MC', geo=(M_LEFT, bot, axw, axh))\n        ax.set_autoscale_on(False)\n")
gsub("        self._g_note('MS', geo=(G['left'], G['bot'], G['axw'], axh))\n", "        self._g_note('MS', geo=(G['left'], G['bot'], G['axw'], axh))\n        ax.set_autoscale_on(False)\n")
gsub("        ax = place(f, G['left'], G['bot'], G['axw'], G['axh'])\n        norm = self.sp_norm.value; LW = STYLE['line_scale']\n",
     "        ax = place(f, G['left'], G['bot'], G['axw'], G['axh'])\n        ax.set_autoscale_on(False)\n        norm = self.sp_norm.value; LW = STYLE['line_scale']\n")
gsub("    ax2 = ax.twinx()\n", "    ax2 = ax.twinx()\n    ax2.set_autoscale_on(False)\n")
# ---- chromatogram: one PolyCollection / LineCollection per channel instead of 2 artists per peak
gsub("        seen, marks = [], []\n        for i, r in enumerate(self.res):\n            y = r['y']; col = self.color(r['channel'])\n",
     "        seen, marks = [], []; _pk = {}; fast = getattr(self, '_fast', False)\n        for i, r in enumerate(self.res):\n            y = r['y']; col = self.color(r['channel'])\n")
gsub("            for q in r['peaks']:\n"
     "                ax.fill_between(q['ts'], q['base'] * s + o, q['ys'] * s + o, color=col, alpha=FA, lw=0)\n"
     "                ax.plot(q['ts'], q['base'] * s + o, '--' if q['src'] == 'auto' else ':', color=col, lw=0.8 * LW)\n",
     "            pk = _pk.setdefault(i, (col, [], [], []))\n"
     "            for q in r['peaks']:\n"
     "                yq, bq = q['ys'] * s + o, q['base'] * s + o\n"
     "                pk[1].append(np.column_stack([np.r_[q['ts'], q['ts'][::-1]], np.r_[yq, bq[::-1]]]))\n"
     "                pk[2].append(np.column_stack([q['ts'], bq])); pk[3].append('--' if q['src'] == 'auto' else ':')\n")
gsub("        lab = self.labels.value and bool(marks)\n        y0, y1 = nice_ylim(seen, top=0.13 if lab else 0.05,",
     "        if not fast:\n"
     "            for col_, polys, segs, lss in _pk.values():\n"
     "                if polys:\n"
     "                    ax.add_collection(PolyCollection(polys, facecolors=col_, alpha=FA, linewidths=0))\n"
     "                    ax.add_collection(LineCollection(segs, colors=col_, linewidths=0.8 * LW, linestyles=lss))\n"
     "        lab = self.labels.value and bool(marks)\n        y0, y1 = nice_ylim(seen, top=0.13 if lab else 0.05,")
gsub("        if lab:\n            label_peaks(ax, marks, v0, v1, y0, y1, axw, AX_H)\n", "        if lab and not fast:\n            label_peaks(ax, marks, v0, v1, y0, y1, axw, AX_H)\n")
# ---- MS chromatogram
gsub("        v0, v1 = self.view.value; norm = self.ms_norm.value; seen, marks = [], []\n", "        v0, v1 = self.view.value; norm = self.ms_norm.value; seen, marks = [], []; _pk = {}; fast = getattr(self, '_fast', False)\n")
gsub("            for q in r['peaks']:\n                ax.fill_between(q['ts'], q['base'] * s, q['ys'] * s, color=col, alpha=STYLE['fill_alpha'], lw=0)\n",
     "            pk = _pk.setdefault(r['label'], (col, []))\n            for q in r['peaks']:\n                pk[1].append(np.column_stack([np.r_[q['ts'], q['ts'][::-1]], np.r_[q['ys'] * s, (q['base'] * s)[::-1]]]))\n")
gsub("        lab = self.labels.value and bool(marks)\n        y0, y1 = nice_ylim(seen, top=0.15 if lab else 0.05, bottom=0.03)",
     "        if not fast:\n            for col_, polys in _pk.values():\n                if polys:\n                    ax.add_collection(PolyCollection(polys, facecolors=col_, alpha=STYLE['fill_alpha'], linewidths=0))\n"
     "        lab = self.labels.value and bool(marks)\n        y0, y1 = nice_ylim(seen, top=0.15 if lab else 0.05, bottom=0.03)")
gsub("        if lab:\n            label_peaks(ax, marks, v0, v1, y0, y1, axw, axh)\n", "        if lab and not fast:\n            label_peaks(ax, marks, v0, v1, y0, y1, axw, axh)\n")
# ---- the spectra follow the cursor a moment later (coalesced), the cursor line itself is blitted at once
gsub("    def update_time(self):\n", "    def _draw_spectra(self):\n        self.draw_spec()\n        if self.ms_ok and self.ms_link.value:\n            self.draw_ms_spec()\n\n    def update_time(self):\n")
gsub("        else:\n            self.blit_all()\n        self.draw_spec()\n        if linked:\n            self.draw_ms_spec()\n", "        else:\n            self.blit_all()\n        w.call_later('spectra', 15, self._safe(self._draw_spectra))\n")
gsub("            self.blit('MC', self.figMC, [self.cur_ms], self.img_msc, tt)\n        self.draw_ms_spec()\n", "            self.blit('MC', self.figMC, [self.cur_ms], self.img_msc, tt)\n        w.call_later('mspec', 15, self._safe(self.draw_ms_spec))\n")
gsub("    def save_figures(self):\n        kinds = list(self.sv_what.value)\n", "    def save_figures(self):\n        w.flush_later()\n        kinds = list(self.sv_what.value)\n")
gsub("        keys = [only] if only else self._ex_selected()\n", "        w.flush_later()\n        keys = [only] if only else self._ex_selected()\n")
gsub("        with w.quiet():                                      # Qt emits change signals while widgets are deleted\n", "        w.cancel_later()\n        with w.quiet():                                      # Qt emits change signals while widgets are deleted\n")
# ---- lines-only drawing while the view is being changed, full quality when it settles
gsub("    def redraw(self):\n        self.draw_main(); self.draw_heat(); self.draw_ms_chrom(); self._export_preview()\n",
     "    def redraw(self):\n"
     "        if getattr(self, '_fast', False):                    # being dragged / zoomed: traces only, the rest follows when it settles\n"
     "            self.draw_main(); self.draw_ms_chrom()\n"
     "            w.call_later('settle', 200, self._safe(self._settle))\n"
     "            return\n"
     "        self.draw_main(); self.draw_heat(); self.draw_ms_chrom(); self._export_preview()\n\n"
     "    def _settle(self):\n        self._fast = False\n        self.redraw()\n")
gsub("        self._vlock = True; self.zoom.value = 0.0 if (a <= t[0] and b >= t[-1]) else -1.0; self._vlock = False\n        self.redraw()\n",
     "        self._vlock = True; self.zoom.value = 0.0 if (a <= t[0] and b >= t[-1]) else -1.0; self._vlock = False\n        self._fast = True\n        self.redraw()\n")
# minor ticks are about a third of the tick objects matplotlib has to create: leave them out while dragging
gsub("        minor_ticks(ax)\n        self._make_gcur(draw_gradient(ax, v0, v1, False), v0, v1)\n", "        if not fast: minor_ticks(ax)\n        self._make_gcur(draw_gradient(ax, v0, v1, False), v0, v1)\n")
gsub("        minor_ticks(ax)\n        draw_gradient(ax, v0, v1, True)\n", "        if not fast: minor_ticks(ax)\n        draw_gradient(ax, v0, v1, True)\n")
