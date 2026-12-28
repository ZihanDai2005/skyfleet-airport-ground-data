"""Gateway 场景 DSF 文本里的贴地道面多边形 -> 与 pavement 同格式的 SVG path 字符串。

被 build_layout.py 导入：坐标换算 P 和成形函数 svg 都由 build_layout 传进来，保证与 apt.dat 110 完全同一套
（原点、cos(lat0)、111320/110540、贝塞尔镜像规则）。DSF 文本按不可信数据处理，只解析数字。

单独运行只做统计：python3 -I tools/build_pavement_dsf.py <ICAO.txt>

DSF 文本格式（WED 导出的 overlay）：
  POLYGON_DEF <库路径>            按出现顺序编号，可能在多边形之后才列出，所以要两遍
  BEGIN_POLYGON <def> <param> <depth>
  BEGIN_WINDING / POLYGON_POINT ... / END_WINDING   第一个环是外边界，其余是洞
  END_POLYGON
  param == 65535 表示带 UV（标牌等），不是道面；
  depth 2 = lon lat；depth 4 且无 UV = lon lat 控制点lon 控制点lat（贝塞尔，与 apt.dat 112 同语义）。
"""
import math
import sys

import numpy as np

# 道面类：X-Plane 库里的贴地铺装。安全区、标牌、彩色区、草地/地形效果都不算道面。
PAVEMENT_PREFIXES = ("lib/airport/pavement/", "lib/airport/ground/pavement/")


def is_pavement(defn):
    return defn.endswith(".pol") and defn.startswith(PAVEMENT_PREFIXES)


def read_polygons(path):
    """返回 [(库路径, [环, ...])]，环是 [(lon, lat, ctrl_lon|None, ctrl_lat|None), ...]。只收道面类。"""
    rows = [l.split() for l in open(path, encoding="utf-8", errors="replace")]
    defs = [t[1] for t in rows if len(t) >= 2 and t[0] == "POLYGON_DEF"]
    out, cur, ring, keep, depth = [], None, None, False, 2
    for t in rows:
        if not t:
            continue
        k = t[0]
        if k == "BEGIN_POLYGON":
            idx, param, depth = int(t[1]), t[2], int(t[3])
            defn = defs[idx] if 0 <= idx < len(defs) else ""
            keep = is_pavement(defn) and param != "65535" and depth in (2, 4)
            cur = (defn, []) if keep else None
        elif k == "BEGIN_WINDING" and keep:
            ring = []
        elif k == "POLYGON_POINT" and keep and ring is not None:
            v = [float(x) for x in t[1:1 + depth]]
            ring.append((v[0], v[1], v[2], v[3]) if depth == 4 else (v[0], v[1], None, None))
        elif k == "END_WINDING" and keep:
            if ring and len(ring) > 2:
                cur[1].append(ring)
            ring = None
        elif k == "END_POLYGON":
            if keep and cur[1]:
                out.append(cur)
            cur, keep = None, False
    return out


def read_lines(path):
    """DSF 里所有 .lin 贴地线 -> [(库路径, closed, [(lon, lat, ctrl_lon|None, ctrl_lat|None), ...])]。
    .lin 的 BEGIN_POLYGON 参数是开/闭（0 开，1 闭），每个多边形一个环；depth 4 是贝塞尔，语义同道面。
    这里不分类，分类在 build_layout 里做（只要 lib/airport/lines/ 下的画线）。"""
    rows = [l.split() for l in open(path, encoding="utf-8", errors="replace")]
    defs = [t[1] for t in rows if len(t) >= 2 and t[0] == "POLYGON_DEF"]
    out, cur, keep, depth = [], None, False, 2
    for t in rows:
        if not t:
            continue
        k = t[0]
        if k == "BEGIN_POLYGON":
            idx, param, depth = int(t[1]), t[2], int(t[3])
            defn = defs[idx] if 0 <= idx < len(defs) else ""
            keep = defn.endswith(".lin") and depth in (2, 4)
            cur = (defn, param == "1") if keep else None
        elif k == "BEGIN_WINDING" and keep:
            ring = []
        elif k == "POLYGON_POINT" and keep:
            v = [float(x) for x in t[1:1 + depth]]
            ring.append((v[0], v[1], v[2], v[3]) if depth == 4 else (v[0], v[1], None, None))
        elif k == "END_WINDING" and keep:
            if len(ring) >= 2:
                out.append((cur[0], cur[1], ring))
        elif k == "END_POLYGON":
            keep, cur = False, None
    return out


def local_rings(polys, P):
    """DSF 多边形 -> 本地坐标环 [[(pt, ctrl|None), ...], ...]，与 apt.dat 110 的环同构。"""
    out = []
    for _, rings in polys:
        rs = []
        for r in rings:
            ring = []
            for lon, lat, clon, clat in r:
                pt = P(lat, lon)
                ctrl = None
                if clon is not None:
                    c = P(clat, clon)
                    ctrl = c if c != pt else None  # 控制点与节点重合就是直角点
                ring.append((pt, ctrl))
            rs.append(ring)
        out.append(rs)
    return out


def to_svg_paths(rings_list, svg):
    """每个 DSF 多边形一条 path（外环 + 洞，evenodd），环一律闭合。"""
    return [" ".join(svg(r, True) for r in rs) for rs in rings_list]


# ---------- 空侧 / 陆侧判别（纯 numpy，几何都是展开后的折线，单位米） ----------
def _segs(ring):
    a = np.asarray(ring, float)
    return np.hstack([a, np.roll(a, -1, axis=0)])  # 闭合环的边 [x1 y1 x2 y2]


def _pt_seg_d2(px, py, s):
    """点 (n,) 到线段 (m,4) 的距离平方，返回 (n,m)。"""
    x1, y1, x2, y2 = (s[:, k][None, :] for k in range(4))
    dx, dy = x2 - x1, y2 - y1
    L2 = np.maximum(dx * dx + dy * dy, 1e-12)
    t = np.clip(((px[:, None] - x1) * dx + (py[:, None] - y1) * dy) / L2, 0, 1)
    ex, ey = x1 + t * dx - px[:, None], y1 + t * dy - py[:, None]
    return ex * ex + ey * ey


def _seg_seg_min(a, b, chunk=400):
    """两组线段间最小距离（相交为 0）。"""
    best = np.inf
    for i in range(0, len(a), chunk):
        A = a[i:i + chunk]
        ax1, ay1, ax2, ay2 = (A[:, k][:, None] for k in range(4))
        bx1, by1, bx2, by2 = (b[:, k][None, :] for k in range(4))

        def orient(px, py, qx, qy, rx, ry):
            return np.sign((qx - px) * (ry - py) - (qy - py) * (rx - px))
        o1 = orient(ax1, ay1, ax2, ay2, bx1, by1); o2 = orient(ax1, ay1, ax2, ay2, bx2, by2)
        o3 = orient(bx1, by1, bx2, by2, ax1, ay1); o4 = orient(bx1, by1, bx2, by2, ax2, ay2)
        if np.any((o1 * o2 < 0) & (o3 * o4 < 0)):
            return 0.0
        d2 = min(_pt_seg_d2(A[:, 0], A[:, 1], b).min(), _pt_seg_d2(A[:, 2], A[:, 3], b).min(),
                 _pt_seg_d2(b[:, 0], b[:, 1], A).min(), _pt_seg_d2(b[:, 2], b[:, 3], A).min())
        best = min(best, math.sqrt(d2))
    return best


def _inside(px, py, rings):
    """点 (n,) 是否在多环区域内（evenodd，外环减洞）。"""
    c = np.zeros(len(px), bool)
    for r in rings:
        s = _segs(r)
        x1, y1, x2, y2 = (s[:, k][None, :] for k in range(4))
        cross = ((y1 > py[:, None]) != (y2 > py[:, None])) & (
            px[:, None] < x1 + (py[:, None] - y1) * (x2 - x1) / np.where(y2 == y1, 1e-12, y2 - y1))
        c ^= (cross.sum(1) & 1).astype(bool)
    return c


def ring_area(ring):
    a = np.asarray(ring, float)
    return 0.5 * abs(np.dot(a[:, 0], np.roll(a[:, 1], -1)) - np.dot(a[:, 1], np.roll(a[:, 0], -1)))


def poly_area(rings):
    return ring_area(rings[0]) - sum(ring_area(r) for r in rings[1:])


def airside_keep(dsf_flat, target_segs, target_pts, target_regions, dist=15.0):
    """DSF 多边形（展开环列表）是否与空侧要素相交或距离 <= dist 米。

    target_segs    (k,4) 线段：滑行边、跑道矩形边、110 道面环边
    target_pts     (n,2) 点：机位、滑行节点、110 环和跑道矩形的一个顶点（判"整块被 DSF 包住"）
    target_regions [[环, ...], ...]：110 道面多边形、跑道矩形（判"DSF 整块落在它们里面"）
    返回 (keep, 原因)。
    """
    segs = np.vstack([_segs(r) for r in dsf_flat])
    allp = np.vstack([np.asarray(r, float) for r in dsf_flat])
    x0, y0 = allp.min(0) - dist
    x1, y1 = allp.max(0) + dist
    # 1. 与空侧线段相交或距离 <= dist
    ts = target_segs
    m = (np.maximum(ts[:, 0], ts[:, 2]) >= x0) & (np.minimum(ts[:, 0], ts[:, 2]) <= x1) & \
        (np.maximum(ts[:, 1], ts[:, 3]) >= y0) & (np.minimum(ts[:, 1], ts[:, 3]) <= y1)
    if m.any() and _seg_seg_min(segs, ts[m]) <= dist:
        return True, "seg"
    # 2. 空侧点落在多边形内，或离其边界 <= dist
    tp = target_pts
    m = (tp[:, 0] >= x0) & (tp[:, 0] <= x1) & (tp[:, 1] >= y0) & (tp[:, 1] <= y1)
    if m.any():
        p = tp[m]
        if _inside(p[:, 0], p[:, 1], dsf_flat).any():
            return True, "pt_in"
        if _pt_seg_d2(p[:, 0], p[:, 1], segs).min() <= dist * dist:
            return True, "pt_near"
    # 3. 整块落在 110 道面或跑道矩形里
    v = np.asarray(dsf_flat[0][:1], float)
    for rg in target_regions:
        if _inside(v[:, 0], v[:, 1], rg).any():
            return True, "in_region"
    return False, ""


if __name__ == "__main__":
    import collections
    ps = read_polygons(sys.argv[1])
    c = collections.Counter(d for d, _ in ps)
    for d, n in sorted(c.items()):
        print(n, d)
    print("total", len(ps), "rings", sum(len(r) for _, r in ps))


def mean_width(rings):
    """平均宽度 2A/周长：长条道路接近路宽，块状机坪远大于它。"""
    per = 0.0
    for r in rings:
        a = np.asarray(r, float)
        per += float(np.sum(np.hypot(*(np.roll(a, -1, axis=0) - a).T)))
    return 2 * poly_area(rings) / max(per, 1e-9)


def thin_is_airside(flat, taxi_samples, regions, step=2.0, min_taxi_m=30.0, min_cover=0.5):
    """细长多边形（服务道）的二次判别：滑行边在它内部走了 >= min_taxi_m 米，
    或者它一半以上的边界点落在 110 道面 / 跑道矩形里（是道面上的补丁、缝），才算空侧。
    仅仅贴着、横穿滑行道的服务道（穿过长度通常 < 30 m）剔除。"""
    allp = np.vstack([np.asarray(r, float) for r in flat])
    x0, y0 = allp.min(0); x1, y1 = allp.max(0)
    ts = taxi_samples
    m = (ts[:, 0] >= x0) & (ts[:, 0] <= x1) & (ts[:, 1] >= y0) & (ts[:, 1] <= y1)
    if m.any() and _inside(ts[m, 0], ts[m, 1], flat).sum() * step >= min_taxi_m:
        return True
    hit = np.zeros(len(allp), bool)
    for rg in regions:
        rp = np.vstack([np.asarray(r, float) for r in rg])
        (rx0, ry0), (rx1, ry1) = rp.min(0), rp.max(0)
        mm = ~hit & (allp[:, 0] >= rx0) & (allp[:, 0] <= rx1) & (allp[:, 1] >= ry0) & (allp[:, 1] <= ry1)
        if mm.any():
            hit[np.nonzero(mm)[0][_inside(allp[mm, 0], allp[mm, 1], rg)]] = True
    return hit.mean() >= min_cover
