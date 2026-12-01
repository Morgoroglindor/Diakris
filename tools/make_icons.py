"""
make_icons.py - writes diakris.ico and pythia.ico (and 256 px PNG previews) from the vector designs below.

    python tools\\make_icons.py

Each size is rendered on its own: strokes get thicker and fine details (the dashed cut, the arrow) are simplified
at 16-24 px so the small icons stay sharp instead of being a shrunken 256 px picture.
"""
import io
import os
import sys

from PIL import Image
from PyQt6 import QtCore, QtGui, QtSvg, QtWidgets

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SIZES = (16, 20, 24, 32, 40, 48, 64, 128, 256)


def diakris(k, small):
    """1a: two peaks split by a dashed cut (the second one lighter) - diakrisis, 'separation'."""
    cut = ('' if small else
           f'<path d="M49 16 V78" stroke="#fff" stroke-width="{1.6 * k:.2f}" stroke-dasharray="3 3"/>')
    return f'''<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 96 96">
 <rect width="96" height="96" rx="22" fill="#8C2155"/>
 <path d="M14 72 H82" stroke="#fff" stroke-width="{2.4 * k:.2f}" stroke-linecap="round"/>
 <path d="M16 72 C29 72 30 24 38 24 C46 24 45 72 49 72" fill="none" stroke="#fff" stroke-width="{3 * k:.2f}" stroke-linecap="round"/>
 <path d="M49 72 C55 72 57 40 63 40 C69 40 70 72 80 72" fill="none" stroke="#F2B8CF" stroke-width="{3 * k:.2f}" stroke-linecap="round"/>
 {cut}
</svg>'''


def pythia(k, small):
    """D3: overlapped peaks (white, measured) on the left, the same peaks resolved (gold, predicted) on the right."""
    arrow = ('' if small else
             f'''<path d="M40 22 H56" stroke="#E3B341" stroke-width="{2.2 * k:.2f}" stroke-linecap="round"/>
 <path d="M51 17 L56 22 L51 27" fill="none" stroke="#E3B341" stroke-width="{2.2 * k:.2f}" stroke-linecap="round" stroke-linejoin="round"/>''')
    divider = '' if small else '<path d="M48 12 V84" stroke="#fff" stroke-width="1" opacity="0.35"/>'
    return f'''<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 96 96">
 <rect width="96" height="96" rx="22" fill="#2E2A6B"/>
 {divider}
 <path d="M10 70 H44" stroke="#fff" stroke-width="{1.8 * k:.2f}" stroke-linecap="round" opacity="0.7"/>
 <path d="M12 70 C18 70 20 34 26 34 C30 34 30 42 33 42 C36 42 36 70 42 70" fill="none" stroke="#fff" stroke-width="{2.4 * k:.2f}" stroke-linecap="round"/>
 <path d="M52 70 H86" stroke="#E3B341" stroke-width="{1.8 * k:.2f}" stroke-linecap="round" opacity="0.7"/>
 <path d="M54 70 C58 70 59 30 63 30 C67 30 67 70 70 70 C73 70 74 40 78 40 C82 40 82 70 85 70" fill="none" stroke="#E3B341" stroke-width="{2.4 * k:.2f}" stroke-linecap="round"/>
 {arrow}
</svg>'''


def render(svg, size):
    r = QtSvg.QSvgRenderer(QtCore.QByteArray(svg.encode()))
    img = QtGui.QImage(size, size, QtGui.QImage.Format.Format_ARGB32)
    img.fill(0)
    p = QtGui.QPainter(img); p.setRenderHint(QtGui.QPainter.RenderHint.Antialiasing)
    r.render(p, QtCore.QRectF(0, 0, size, size)); p.end()
    buf = QtCore.QBuffer(); buf.open(QtCore.QIODevice.OpenModeFlag.WriteOnly); img.save(buf, 'PNG')
    return Image.open(io.BytesIO(bytes(buf.data()))).convert('RGBA')


def build(design, name):
    imgs = []
    for s in SIZES:
        k = 2.2 if s <= 24 else 1.5 if s <= 48 else 1.0
        imgs.append(render(design(k, s <= 24), s))
    big = imgs[-1]
    big.save(os.path.join(ROOT, name + '.ico'), format='ICO', sizes=[(s, s) for s in SIZES], append_images=imgs[:-1])
    big.save(os.path.join(ROOT, 'tools', name + '_256.png'))
    return imgs


if __name__ == '__main__':
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication(sys.argv)
    build(diakris, 'diakris'); build(pythia, 'pythia')
    print('diakris.ico and pythia.ico written')
