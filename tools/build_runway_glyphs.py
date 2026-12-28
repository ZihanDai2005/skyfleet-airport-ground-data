"""把 Open Runway Fonts（CC0/OFL，按 ICAO 附件 14 图 5-3）的跑道编号字形转成矢量 JSON。

输出 web/data/runway_glyphs.json：
  height_units：字高（大写/数字的高度，字体单位）
  glyphs[ch] = { adv: 前进宽度, xmin, xmax, rings: [[[x, y], ...], ...] }
坐标以"字高 = 1"归一化，x 向右、y 向上，基线 y = 0。二次曲线按弦高误差展平成折线，
渲染端（SVG / Metal）只需按 even-odd 填充多边形，不依赖字体渲染。
"""
import json, sys, math
from fontTools.ttLib import TTFont
from fontTools.pens.recordingPen import RecordingPen

src, dst = sys.argv[1], sys.argv[2]
f = TTFont(src)
gs, cmap = f.getGlyphSet(), f.getBestCmap()
chars = '0123456789LCR'

def flatten(rec, tol):
    rings, cur = [], []
    def quad(p0, p1, p2):
        n = max(2, int(math.ceil(math.sqrt(math.dist(p0, p1) + math.dist(p1, p2)) / tol)))
        return [((1 - t) ** 2 * p0[0] + 2 * (1 - t) * t * p1[0] + t * t * p2[0], (1 - t) ** 2 * p0[1] + 2 * (1 - t) * t * p1[1] + t * t * p2[1]) for t in (k / n for k in range(1, n + 1))]
    for op, args in rec.value:
        if op == 'moveTo': cur = [args[0]]
        elif op == 'lineTo': cur.append(args[0])
        elif op == 'qCurveTo':
            pts = list(args); p0 = cur[-1]
            # TrueType 隐式中点
            for k in range(len(pts) - 1):
                c, e = pts[k], pts[k + 1] if k + 1 == len(pts) - 1 else ((pts[k][0] + pts[k + 1][0]) / 2, (pts[k][1] + pts[k + 1][1]) / 2)
                cur.extend(quad(p0, c, e)); p0 = e
        elif op == 'curveTo':
            raise SystemExit('cubic not expected in TTF')
        elif op in ('closePath', 'endPath'):
            if len(cur) > 2:
                if cur[0] == cur[-1]: cur = cur[:-1]
                rings.append(cur)
            cur = []
    return rings

recs = {}
for ch in chars:
    name = cmap.get(ord(ch))
    if not name: raise SystemExit(f'missing glyph {ch}')
    pen = RecordingPen(); gs[name].draw(pen); recs[ch] = (name, pen)
# 字高取 "0" 的包围盒高度（数字与 L C R 同高，6 和 9 的尖角另算）
def bbox(rings):
    xs = [p[0] for r in rings for p in r]; ys = [p[1] for r in rings for p in r]
    return min(xs), min(ys), max(xs), max(ys)
H = None
out = {'source': 'Open Runway Fonts / OpenRunwayNumbers.ttf (CC0-1.0 / OFL-1.1), ICAO Annex 14 Fig. 5-3', 'glyphs': {}}
for ch in chars:
    name, pen = recs[ch]
    rings = flatten(pen, tol=2.0)
    if ch == '0': H = bbox(rings)[3] - bbox(rings)[1]
    out['glyphs'][ch] = {'rings': rings, 'adv': gs[name].width}
for ch, g in out['glyphs'].items():
    g['rings'] = [[[round(x / H, 5), round(y / H, 5)] for x, y in r] for r in g['rings']]
    x0, y0, x1, y1 = bbox(g['rings'])
    g.update(adv=round(g['adv'] / H, 5), xmin=x0, xmax=x1, ymin=y0, ymax=y1)
out['height_units'] = H
# 字距（字体 kern 表，附件 14 图 5-3 的"11"间距）
out['kern'] = {}
if 'kern' in f:
    inv = {v: chr(k) for k, v in cmap.items()}
    for (a, b), v in f['kern'].kernTables[0].kernTable.items():
        if inv.get(a) in chars and inv.get(b) in chars: out['kern'][inv[a] + inv[b]] = round(v / H, 5)
json.dump(out, open(dst, 'w'), separators=(',', ':'))
for ch, g in out['glyphs'].items():
    print(ch, 'w(9m)=%.2f' % ((g['xmax'] - g['xmin']) * 9), 'h=%.3f..%.3f' % (g['ymin'], g['ymax']), 'rings', len(g['rings']), 'pts', sum(len(r) for r in g['rings']))
