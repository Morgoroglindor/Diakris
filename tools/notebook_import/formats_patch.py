# Executed by make_core.py: open any supported format (datasources.py) instead of only .lcd; file browser, dialogs, notes.
gsub("    new = LCDFile(path)\n    try:\n        nt, nwl, nA = new.pda()", "    new = open_data(path)\n    try:\n        nt, nwl, nA = new.pda()")
# file browser: .D / .raw folders are data files, every supported extension is listed
gsub("                    dnames[:] = sorted(d for d in dnames if not d.startswith('.')) if root[len(folder):].count(os.sep) < 6 else []\n"
     "                    files += [os.path.join(root, n) for n in fnames if n.lower().endswith('.lcd') and match(n)]\n",
     "                    dd = [d for d in dnames if is_data_path(os.path.join(root, d))]          # .D / .raw folders are data files\n"
     "                    dnames[:] = sorted(d for d in dnames if not d.startswith('.') and d not in dd) if root[len(folder):].count(os.sep) < 6 else []\n"
     "                    files += [os.path.join(root, n) for n in list(fnames) + dd if is_data_path(os.path.join(root, n)) and match(n)]\n")
gsub("                    if os.path.isdir(pth):\n                        if match(n): dirs.append(pth)\n                    elif n.lower().endswith('.lcd') and match(n):\n                        files.append(pth)\n",
     "                    if os.path.isdir(pth) and not is_data_path(pth):\n                        if match(n): dirs.append(pth)\n                    elif is_data_path(pth) and match(n):\n                        files.append(pth)\n")
gsub("                st = os.stat(p); stats[p] = (st.st_mtime, st.st_size)", "                st = os.stat(p); stats[p] = (st.st_mtime, dir_size(p) if os.path.isdir(p) else st.st_size)")
gsub("        if os.path.isfile(path):                             # a full file path was typed: show its folder",
     "        if os.path.isfile(path) or is_data_path(path):       # a full file path was typed: show its folder")
gsub('msg = f"{n} .lcd file(s) match {where}"', 'msg = f"{n} data file(s) match {where}"')
gsub('msg = f"{n} .lcd file(s) here. Select one and press Open." if n else \'No .lcd files in this folder.\'',
     'msg = f"{n} data file(s) here. Select one and press Open." if n else \'No supported data files in this folder.\'')
gsub("        import olefile as _ole\n        st = os.stat(path)\n",
     "        if kind_of(path) not in (None, 'lcd'):\n"
     "            return (f\"<span class='pda-note'><b>{html.escape(os.path.basename(path.rstrip('/' + os.sep)))}</b> &ndash; \" + ' &middot; '.join(describe(path)) + '</span>')\n"
     "        import olefile as _ole\n        st = os.stat(path)\n")
gsub("'Shimadzu LabSolutions data (*.lcd);;All files (*.*)')[0]", "DATA_FILTER)[0]")
gsub("title='Open a Shimadzu .lcd file'", "title='Open a chromatography data file'")
gsub("        files = sorted([n for n in os.listdir(folder) if n.lower().endswith('.lcd')], key=str.lower)\n        cur = os.path.basename(lcd.path)\n",
     "        files = sorted([n for n in os.listdir(folder) if is_data_path(os.path.join(folder, n))], key=str.lower)\n        cur = os.path.basename(lcd.path.rstrip('/' + os.sep))\n")
for old, new in (("Browse for another .lcd file", "Browse for another data file"), ("Previous .lcd file in this folder", "Previous data file in this folder"),
                 ("Next .lcd file in this folder", "Next data file in this folder"), ("Search .lcd files by name", "Search data files by name"),
                 ("Pick an .lcd file in the system file dialog", "Pick a data file in the system file dialog"),
                 ("Select an .lcd file first.", "Select a data file first."), ("No {'next' if step > 0 else 'previous'} .lcd file in this folder.", "No {'next' if step > 0 else 'previous'} data file in this folder."),
                 ("Load another .lcd into the same output area.", "Load another data file into the same output area.")):
    gsub(old, new)
# note about the file (what is approximate / missing), shown under the title
gsub("        app = w.VBox(parts, layout=w.Layout(width='100%'))\n        app.add_class('pda-app')\n",
     "        if getattr(lcd, 'note', '') or getattr(lcd, 'format', ''):\n"
     "            parts.insert(1, w.HTML(\"<div class='pda-note'>\" + html.escape(getattr(lcd, 'format', '')) + (': ' if getattr(lcd, 'note', '') else '')\n"
     "                                   + html.escape(getattr(lcd, 'note', '')) + '</div>'))\n"
     "        app = w.VBox(parts, layout=w.Layout(width='100%'))\n        app.add_class('pda-app')\n")
gsub("        nt, nwl, nA = new.pda()\n    except Exception:\n        new.close(); raise",
     "        nt, nwl, nA = new.pda()\n        if len(nt) < 8:\n            raise ValueError(f'Only {len(nt)} time points in this file: too few for a chromatogram.')\n    except Exception:\n        new.close(); raise")
gsub("def to_png(fig):", "def y_unit():\n    return getattr(lcd, 'unit_label', 'Absorbance (mAU)')\n\n\ndef y_norm():\n    return 'Normalized absorbance' if y_unit().startswith('Absorbance') else 'Normalized signal'\n\n\ndef to_png(fig):")
gsub("ax.set_ylabel({'overlay': 'Absorbance (mAU)', 'normalize': 'Normalized absorbance',", "ax.set_ylabel({'overlay': y_unit(), 'normalize': y_norm(),")
gsub("ax.set_ylabel('Normalized absorbance' if norm else ('ΔAbsorbance (mAU)' if jb is not None else 'Absorbance (mAU)'))", "ax.set_ylabel(y_norm() if norm else ('Δ' + y_unit() if jb is not None else y_unit()))")
