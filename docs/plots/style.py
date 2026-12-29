# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
from pathlib import Path
import io
import xml.etree.ElementTree as ET

import house_style as hs
import matplotlib.pyplot as plt
import numpy as np

hs.configure(10.5, usetex=False, family='libertine')
plt.rcParams.update({'svg.hashsalt': 'WaveTurbulence', 'svg.fonttype': 'path',
                     'legend.frameon': False, 'legend.columnspacing': 1.3})
docs = Path(__file__).resolve().parents[1]

def curve(ax, i, x, y, label, every=1):
    ax.plot(x, y, label=label, **hs.series(i), markersize=4, markevery=every,
            linewidth=1.35, markeredgewidth=1)

def save(fig, key, description):
    # Keep presentation attributes, local paths and embedded field data only.
    problems = hs.check_overlaps(fig)
    if problems:
        raise ValueError(f"{key}: {problems}")
    stream = io.BytesIO()
    fig.savefig(stream, format='svg', dpi=200, transparent=True,
                bbox_inches='tight', pad_inches=.07)
    plt.close(fig)
    ns = 'http://www.w3.org/2000/svg'
    ET.register_namespace('', ns)
    ET.register_namespace('xlink', 'http://www.w3.org/1999/xlink')
    root = ET.fromstring(stream.getvalue())
    root.attrib = dict(viewBox=root.get('viewBox'), role='img', **{'aria-label':description})
    for group in list(root.iter()):
        for el in list(group):
            if el.tag in ('{'+ns+'}metadata', '{'+ns+'}style'):
                group.remove(el)
        for item in group.attrib.pop('style','').split(';'):
            if ':' in item:
                name, value = item.split(':', 1)
                group.set(name.strip(), value.strip())
        if 'id' in group.attrib:
            group.set('id',key+'-'+group.get('id'))
        for k, v in group.attrib.items():
            if k.endswith('}href'):
                group.set(k, '#'+key+'-'+v[1:] if v.startswith('#') else ''.join(v.split()))
            elif 'url(#' in v:
                group.set(k, v.replace('url(#','url(#'+key+'-'))
    # A marker inherits its colour from each use, including changes of theme.
    for path in root.findall('.//{'+ns+'}defs/{'+ns+'}path'):
        if path.get('id','').startswith(key+'-m'):
            path.attrib.pop('stroke',None)
    root.set('stroke-linejoin','round')
    root.set('stroke-linecap','butt')
    folder = docs / 'figures'
    folder.mkdir(exist_ok=True)
    xml = ET.tostring(root, encoding='unicode')
    (folder / (key+'.svg')).write_text('<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->\n'
                                      + '\n'.join(line.rstrip() for line in xml.splitlines() if line.strip())+'\n')
