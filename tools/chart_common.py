"""航图矢量工具的公共函数（chart_georef.py / chart_net.py 共用）。"""
from shapely.geometry import Polygon, box


def runway_axis(V, fill_bbox):
    """图上跑道中线（页面 pt）：在 fill_bbox 附近找面积最大的填充多边形，取其最小外接矩形的长轴。
    不能直接用外接框中线：跑道在页面上常有零点几度倾斜，外接框中线两端会偏几米。"""
    B = box(*fill_bbox)
    best = None
    for p in V['paths']:
        if p['op'] not in ('f', 'B'): continue
        for s in p['subs']:
            if len(s) < 4: continue
            g = Polygon(s).buffer(0)
            if g.is_empty or not g.intersects(B): continue
            ov = g.intersection(B).area / max(B.area, 1e-9)
            if ov > 0.8 and g.area < 1.3 * B.area and (best is None or g.area > best.area): best = g
    if best is None: raise SystemExit(f'没找到跑道填充：{fill_bbox}')
    r = list(best.minimum_rotated_rectangle.exterior.coords)[:4]
    e = [(r[i], r[(i + 1) % 4]) for i in range(4)]
    e.sort(key=lambda ab: (ab[0][0] - ab[1][0]) ** 2 + (ab[0][1] - ab[1][1]) ** 2)
    (a1, b1), (a2, b2) = e[0], e[1]            # 两条短边
    m1 = ((a1[0] + b1[0]) / 2, (a1[1] + b1[1]) / 2); m2 = ((a2[0] + b2[0]) / 2, (a2[1] + b2[1]) / 2)
    return sorted([m1, m2])                     # 按页面 x 排，左端在前
