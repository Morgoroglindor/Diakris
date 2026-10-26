"""The legacy notebook importer must never write a half-patched viewer_core.py, nor overwrite one silently."""
import json
import os
import subprocess
import sys

from conftest import ROOT

SCRIPT = os.path.join(ROOT, 'tools', 'notebook_import', 'make_core.py')


def _run(*args):
    return subprocess.run([sys.executable, SCRIPT, *args], capture_output=True, text=True, timeout=120)


def _notebook(path, code):
    path.write_text(json.dumps({'cells': [{'cell_type': 'code', 'source': [code]}]}), encoding='utf-8')
    return str(path)


def test_refuses_to_overwrite(tmp_path):
    out = tmp_path / 'viewer_core.py'; out.write_text('# hand edits\n')
    r = _run(_notebook(tmp_path / 'nb.ipynb', 'class PDAApp: pass\n'), str(out))
    assert r.returncode != 0 and 'exists' in (r.stderr + r.stdout)
    assert out.read_text() == '# hand edits\n'


def test_stops_on_missing_anchors(tmp_path):
    out = tmp_path / 'new_core.py'
    r = _run(_notebook(tmp_path / 'nb.ipynb', '# @viewer-core\nclass PDAApp: pass\n'), str(out))
    assert r.returncode != 0 and 'Not written' in (r.stderr + r.stdout)
    assert not out.exists()


def test_needs_exactly_one_viewer_cell(tmp_path):
    nb = tmp_path / 'nb.ipynb'
    nb.write_text(json.dumps({'cells': [{'cell_type': 'code', 'source': ['x = 1\n']}]}), encoding='utf-8')
    r = _run(str(nb), str(tmp_path / 'o.py'))
    assert r.returncode != 0 and 'found 0' in (r.stderr + r.stdout)
