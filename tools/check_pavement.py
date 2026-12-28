"""道面多边形几何自检：尖刺、缺口、锯齿边。发现一处就列出坐标，退出码非 0。

用法：check_pavement.py web/data/layout_<ID>.json [support.json] [--crops 目录]
  support.json：chart_pavement.py 写出的「矢量依据」（航图边线、海岛、建筑、跑道、X-Plane 道面外形、滑行线保底区边界）。
  沿这些线走的外缘是矢量数据定的，不查；其余外缘是卫星图判出来的，必须平顺。

判据（都是几何量，不看颜色）：
  尖刺 / 缺口：P 与 P 先缩后扩（或先扩后缩）final_r 米的差，连片面积 > 4 m²、且这片外缘不到 80% 沿矢量依据 → 报。
              直角拐角的差只有 r²(1−π/4) ≈ 1.9 m²，不会误报；矢量线围出的锐角（滑行道分叉）沿矢量依据，不报
  锯齿：非矢量外缘按 2 m 重采样，任取 30 m 窗口，Σ|转角| − |Σ转角| > 60° → 报（干净的拐角两者相等；来回抖动的边前者大）
"""
import json, math, re, sys, os
import numpy as np
from shapely.geometry import Polygon, LineString, Point
from shapely.ops import unary_union
from shapely.strtree import STRtree

args = [a for a in sys.argv[1:] if not a.startswith('--')]
crops = sys.argv[sys.argv.index('--crops') + 1] if '--crops' in sys.argv else None
if crops in args: args.remove(crops)
L = json.load(open(args[0]))
SUP = json.load(open(args[1])) if len(args) > 1 else {'lines': []}
FR, SUP_TOL, AREA_TH, WIN, TURN_TH = 3.0, 1.5, 4.0, 30.0, 60.0

polys = []
for d in L.get('pavement', []):
    rings = [[tuple(map(float, p.split())) for p in r.split('L')] for r in re.findall(r'M([^MZ]+)Z', d)]
    if rings and len(rings[0]) >= 3: polys.append(Polygon(rings[0], [r for r in rings[1:] if len(r) >= 3]).buffer(0))
P = unary_union(polys)
from shapely.validation import make_valid, explain_validity
import shapely
def poly_only(g):
    # make_valid / set_precision 可能带出线、点碎片：只留面
    g = make_valid(g)
    return unary_union([x for x in getattr(g, 'geoms', [g]) if x.geom_type in ('Polygon', 'MultiPolygon')])
if not P.is_valid: print('道面多边形无效：', explain_validity(P))
P = poly_only(shapely.set_precision(poly_only(P), 0.01))
sup_lines = [LineString(c) for c in SUP['lines'] if len(c) >= 2]
tree = STRtree(sup_lines)
def supported(pt):
    for i in tree.query(pt.buffer(SUP_TOL)):
        if sup_lines[i].distance(pt) <= SUP_TOL: return True
    return False

def sup_frac(region):
    # region 内的道面外缘有多少比例沿矢量依据
    b = P.boundary.intersection(region.buffer(0.5))
    segs = [g for g in getattr(b, 'geoms', [b]) if g.geom_type == 'LineString' and g.length > 0]
    tot = sum(g.length for g in segs)
    if tot < 1e-6: return 1.0
    ok = 0.0
    for g in segs:
        n = max(2, int(g.length / 0.5))
        pts = [g.interpolate(k / (n - 1), normalized=True) for k in range(n)]
        ok += g.length * sum(supported(q) for q in pts) / n
    return ok / tot

issues = []
# grid_size：缓冲后的环与原环共边时 GEOS 会报 non-noded intersection，按 1 cm 网格做布尔运算
spk = poly_only(P.difference(poly_only(shapely.set_precision(P.buffer(-FR, join_style=2).buffer(FR, join_style=2), 0.01))))
nch = poly_only(poly_only(shapely.set_precision(P.buffer(FR, join_style=2).buffer(-FR, join_style=2), 0.01)).difference(P))
for kind, G in (('尖刺', spk), ('缺口', nch)):
    for g in getattr(G, 'geoms', [G]):
        if g.is_empty or g.area <= AREA_TH: continue
        f = sup_frac(g)
        if f < 0.8: issues.append((kind, g.representative_point().coords[0], '面积 %.1f m²，沿矢量 %.0f%%' % (g.area, f * 100)))

def rings_of(G):
    for g in getattr(G, 'geoms', [G]):
        if g.geom_type != 'Polygon': continue
        yield g.exterior
        yield from g.interiors
for ring in rings_of(P):
    ls = LineString(ring.coords); n = int(ls.length / 2)
    if n < 10: continue
    pts = np.array([ls.interpolate(k * ls.length / n).coords[0] for k in range(n)])
    sup = np.array([supported(Point(q)) for q in pts])
    d = np.diff(np.vstack([pts, pts[:1]]), axis=0); h = np.arctan2(d[:, 1], d[:, 0])
    turn = (np.diff(np.concatenate([h, h[:1]])) + np.pi) % (2 * np.pi) - np.pi     # 点 k+1 处的转角
    w = int(WIN / 2); last = -1e9
    for k in range(n):
        idx = [(k + j) % n for j in range(w)]
        if sup[idx].mean() > 0.5: continue                  # 主要沿矢量线走的窗口不查
        t = turn[idx[:-1]]
        rag = math.degrees(np.abs(t).sum() - abs(t.sum()))
        if rag > TURN_TH and k - last > w:
            issues.append(('锯齿', tuple(pts[(k + w // 2) % n]), '30 m 内来回转 %.0f°' % rag)); last = k

for kind, p, msg in issues: print('%s (%.0f, %.0f) %s' % (kind, p[0], p[1], msg))
print('道面自检：%d 处问题（尖刺 %d、缺口 %d、锯齿 %d），道面 %.2f km²' % (len(issues), sum(k == '尖刺' for k, _, _ in issues), sum(k == '缺口' for k, _, _ in issues), sum(k == '锯齿' for k, _, _ in issues), P.area / 1e6))
if crops:
    os.makedirs(crops, exist_ok=True)
    json.dump([{'kind': k, 'p': p, 'msg': m} for k, p, m in issues], open(os.path.join(crops, 'issues.json'), 'w'))
sys.exit(1 if issues else 0)
