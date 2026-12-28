"""FAA 机场图道面（faa_pavement.py 抽出的灰色填充）整理成可交付道面：合并、还原圆弧、停止道换实测形状、对齐卫星、人工修补。

用法：faa_pave_fix.py charts/<ICAO>.json [--fails]
只服务 FAA 航图路线的机场（PHNL 等），不读写 eAIP 航图路线（chart_pavement.py / RCTP）的任何文件。

为什么要整理（PHNL 12/28 用户对照卫星指出）：
  1. FAA 机场图是示意图，弯道在 PDF 里就是几段长弦（灰色填充 0 个曲线算子），叠到卫星上是折角、切角多边形。
     连续同向小转角、弦长不超过 80 m 的一串顶点按最小二乘拟合圆，残差 ≤ max_res 才换成圆弧；两顶点的拐角做相切圆角；
     拟合不上的保持原样（--fails 列出），pavement.arc_skip 可指定不拟合的位置。
  2. 跑道端外的防吹坪 / 停止道在 FAA 图上画成梯形，改用 FAA 机场测绘 GIS 的 AM_Stopway 多边形（实测，公共领域）。
  3. 示意图与卫星差 5–15 m 的弯道 / 等待坪：在配置窗口内换成 X-Plane 道面外形（与 NAIP 标线重合处才用）：
     pavement.xp_replace（窗口内整块替换，窗口边必须落在两套外形重合处）、xp_snap（窗口内把 FAA 外缘逐点贴到 X-Plane 边，
     窗口边 taper 米内渐弱）、xp_union（只并入，补 FAA 漏画的小块）。X-Plane 是 GPL，含它的结果只能服务端下发。
  4. pavement.runway_seam_m：FAA 跑道黑色填充比布局跑道矩形宽，滑行道接跑道处留缝；沿跑道法向把道面延伸到跑道边（只补缝，不改弯道）。
  5. 仍对不上的地方在 pavement.fill_polys（并入）/ cut_polys（扣掉）手描，note 必填写依据。
外缘只来自矢量：FAA 航图填充、AM 实测多边形、按矢量顶点拟合的圆弧、X-Plane 矢量外形、人工描线；不用卫星像素等值线。

输出：
  out          compare.html 读的 faa_pave.json（经纬度 polys，runways 原样保留），带 fixes 记录
  pavement_out {icao, origin, pavement:[M…L…Z 路径]}（与 layout.pavement 同格式），check_pavement.py 可直接读
  write_layout 为 true 时只替换布局文件的 pavement 一项（其余键不动），之后要重跑 build_prep.mjs
  support_out  check_pavement.py 的矢量依据：FAA 原始边线（闭合）、AM 多边形边、跑道矩形边、人工描线、用到的 X-Plane 外形。
               含 GPL 几何，只放本地 input/，不下发
"""
import json, math, os, sys
from shapely.geometry import Polygon, MultiPolygon, LineString, Point, shape
from shapely.ops import unary_union, transform
import shapely
import shapely.affinity

cfg_path = sys.argv[1]
cfg = json.load(open(cfg_path))
base = os.path.dirname(os.path.abspath(cfg_path))
rel = lambda p: p if p.startswith('/') else os.path.join(base, p)
PC = cfg.get('pavement', {})
LAY = json.load(open(rel(cfg['layout'])))
lat0, lon0 = LAY['origin']
KX, KY = math.cos(math.radians(lat0)) * 111320, 110540
to_m = lambda q: ((q[0] - lon0) * KX, -(q[1] - lat0) * KY)
to_ll = lambda p: [round(p[0] / KX + lon0, 9), round(-p[1] / KY + lat0, 9)]
RAW = json.load(open(rel(cfg['faa_raw'])))
fixes = []

# ---------- 1. FAA 灰色填充 → 本地米多边形 ----------
pieces = []
for poly in RAW['polys']:
    g = Polygon([to_m(q) for q in poly[0]], [[to_m(q) for q in r] for r in poly[1:] if len(r) >= 3]).buffer(0)
    if g.area > 0.5: pieces.append(g)

# ---------- 2. 停止道 / 防吹坪：AM_Stopway 实测形状替换 FAA 梯形 ----------
stopways = []
if PC.get('stopway_geojson'):
    for f in json.load(open(rel(PC['stopway_geojson'])))['features']:
        gm = f['geometry']
        polys = [gm['coordinates']] if gm['type'] == 'Polygon' else gm['coordinates']
        for p in polys:
            stopways.append((f['properties'].get('RWY_END'), Polygon([to_m(q) for q in p[0]], [[to_m(q) for q in r] for r in p[1:]]).buffer(0)))
    kept = []
    for g in pieces:
        hit = [(nm, s) for nm, s in stopways if g.intersection(s).area > 0.5 * g.area]
        if hit:
            c = g.centroid
            fixes.append({'kind': 'stopway_replaced', 'rwy_end': hit[0][0], 'at': [round(c.x, 1), round(c.y, 1)], 'faa_area': round(g.area), 'am_area': round(hit[0][1].area)})
        else:
            kept.append(g)
    pieces = kept       # AM 停止道在圆弧还原、X-Plane 局部替换之后再并入（不被窗口切、不被拟合）

# 相邻填充块之间有 PDF 取整留下的细缝：小半径闭运算并成一片（mitre，不磨圆拐角）
CL = PC.get('close_m', 0.3)
P = unary_union(pieces).buffer(CL, join_style=2).buffer(-CL, join_style=2)

# ---------- 3. 弦 → 圆弧 ----------
AC = dict(min_turn=3.0, max_turn=50.0, max_seg=80.0, max_res=1.0, min_r=6.0, max_r=800.0, collinear_deg=0.6, sag=0.05,
          fillet_min=15.0, fillet_max=120.0, fillet_asym=0.5, fillet_dev=3.0)
AC.update(PC.get('arc', {}))
skip = [(Point(s['at']), s.get('r', 10)) for s in PC.get('arc_skip', [])]

def turn(a, b, c):
    h1 = math.atan2(b[1] - a[1], b[0] - a[0]); h2 = math.atan2(c[1] - b[1], c[0] - b[0])
    return (h2 - h1 + math.pi) % (2 * math.pi) - math.pi

def fit_circle(pts):
    # Kåsa 代数拟合
    n = len(pts); mx = sum(p[0] for p in pts) / n; my = sum(p[1] for p in pts) / n
    u = [(p[0] - mx, p[1] - my) for p in pts]
    suu = sum(a * a for a, _ in u); svv = sum(b * b for _, b in u); suv = sum(a * b for a, b in u)
    suuu = sum(a ** 3 for a, _ in u); svvv = sum(b ** 3 for _, b in u); suvv = sum(a * b * b for a, b in u); svuu = sum(b * a * a for a, b in u)
    det = suu * svv - suv * suv
    if abs(det) < 1e-9: return None
    r1, r2 = 0.5 * (suuu + suvv), 0.5 * (svvv + svuu)
    uc, vc = (r1 * svv - r2 * suv) / det, (suu * r2 - suv * r1) / det
    cx, cy = uc + mx, vc + my
    r = math.sqrt(uc * uc + vc * vc + (suu + svv) / n)
    return cx, cy, r

def dedup(pts):
    out = []
    for p in pts:
        if not out or math.dist(out[-1], p) > 0.05: out.append(p)
    if len(out) > 1 and math.dist(out[0], out[-1]) <= 0.05: out.pop()
    # 去共线点（相邻块的接缝点会把一串弦打断）
    changed = True
    while changed and len(out) > 3:
        changed = False
        for i in range(len(out)):
            a, b, c = out[i - 1], out[i], out[(i + 1) % len(out)]
            if abs(math.degrees(turn(a, b, c))) < AC['collinear_deg']:
                out.pop(i); changed = True; break
    return out

FAILS = []
def arcify(ring):
    pts = dedup(list(ring.coords))
    n = len(pts)
    if n < 4: return list(ring.coords), 0
    tr = [turn(pts[i - 1], pts[i], pts[(i + 1) % n]) for i in range(n)]
    seg = [math.dist(pts[i], pts[(i + 1) % n]) for i in range(n)]       # seg[i]: i → i+1
    cand = [AC['min_turn'] <= abs(math.degrees(t)) <= AC['max_turn'] for t in tr]
    # 从一个非候选点起转一圈找链
    start = next((i for i in range(n) if not cand[i]), None)
    if start is None: return list(ring.coords), 0
    chains = []; cur = []
    for k in range(1, n + 1):
        i = (start + k) % n
        ok = cand[i] and (not cur or (tr[i] * tr[cur[-1]] > 0 and seg[cur[-1]] <= AC['max_seg']))
        if ok: cur.append(i)
        else:
            if len(cur) >= 2: chains.append(cur)
            cur = [i] if cand[i] else []
    if len(cur) >= 2: chains.append(cur)
    repl = {}
    for ch in [c for c in chains if len(c) == 2]:
        # 两段弦（两个转角）：按两侧直线做相切圆角。两切线长取平均，差太多（不像一段圆弧）就不动
        i, j = ch; A0, A, B, B1 = pts[i - 1], pts[i], pts[j], pts[(j + 1) % n]
        phi = abs(tr[i]) + abs(tr[j]); ab = math.dist(A, B)
        why = None
        if not (math.radians(AC['fillet_min']) <= phi <= math.radians(AC['fillet_max'])): why = '转角 %.0f°' % math.degrees(phi)
        elif min(seg[i - 1], seg[j]) < 0.5 * ab: why = '两侧直段太短'
        else:
            d1 = ((A[0] - A0[0]) / seg[i - 1], (A[1] - A0[1]) / seg[i - 1]); d2 = ((B1[0] - B[0]) / seg[j], (B1[1] - B[1]) / seg[j])
            den = d1[0] * d2[1] - d1[1] * d2[0]
            if abs(den) < 1e-6: why = '平行'
            else:
                tt = ((B[0] - A[0]) * d2[1] - (B[1] - A[1]) * d2[0]) / den
                C = (A[0] + d1[0] * tt, A[1] + d1[1] * tt); tA, tB = math.dist(C, A), math.dist(C, B); t = (tA + tB) / 2
                if abs(tA - tB) > AC['fillet_asym'] * t: why = '两切线长 %.0f/%.0f m' % (tA, tB)
                elif t > min(math.dist(C, A0), math.dist(C, B1)) - 0.5: why = '切点超出直段'
                else:
                    r = t / math.tan(phi / 2); sg = 1 if tr[i] > 0 else -1
                    T1 = (C[0] - d1[0] * t, C[1] - d1[1] * t)
                    nrm = (-d1[1] * sg, d1[0] * sg); O = (T1[0] + nrm[0] * r, T1[1] + nrm[1] * r)
                    a0 = math.atan2(T1[1] - O[1], T1[0] - O[0])
                    step = 2 * math.sqrt(max(2 * r * AC['sag'] - AC['sag'] ** 2, 1e-6)); m = max(2, int(math.ceil(phi * r / step)))
                    arc = [(O[0] + r * math.cos(a0 + sg * phi * u / m), O[1] + r * math.sin(a0 + sg * phi * u / m)) for u in range(m + 1)]
                    dev = max(Point(A).distance(LineString(arc)), Point(B).distance(LineString(arc)))
                    if dev > AC['fillet_dev']: why = '圆角离原顶点 %.1f m' % dev
                    else: repl[i] = (ch, arc, r, dev)
        if why: FAILS.append(('2 顶点：' + why, A, round(max(seg[i - 1], seg[i], seg[j]), 1)))
    chains = [c for c in chains if len(c) >= 3]
    for ch in chains:
        cp = [pts[i] for i in ch]
        if any(Point(cp[len(cp) // 2]).distance(sp) < sr for sp, sr in skip): continue
        fc = fit_circle(cp)
        if not fc: continue
        cx, cy, r = fc
        res = max(abs(math.dist(p, (cx, cy)) - r) for p in cp)
        if res > AC['max_res'] or not (AC['min_r'] <= r <= AC['max_r']):
            FAILS.append(('残差 %.1f m 半径 %.0f m' % (res, r), cp[len(cp) // 2], round(max(math.dist(cp[j], cp[j + 1]) for j in range(len(cp) - 1)), 1))); continue
        a0 = math.atan2(cp[0][1] - cy, cp[0][0] - cx); a1 = math.atan2(cp[-1][1] - cy, cp[-1][0] - cx)
        sgn = 1 if tr[ch[0]] > 0 else -1
        sweep = (a1 - a0) * sgn % (2 * math.pi)
        tot = sum(abs(tr[i]) for i in ch)
        if abs(sweep - tot) > math.radians(25) or sweep > math.radians(300): continue
        # 端点不动（与直线段相接），中间按弦高 sag 重采样；端点到拟合圆的残差在中间线性摊掉
        step = 2 * math.sqrt(max(2 * r * AC['sag'] - AC['sag'] ** 2, 1e-6))
        m = max(2, int(math.ceil(sweep * r / step)))
        e0 = math.dist(cp[0], (cx, cy)) - r; e1 = math.dist(cp[-1], (cx, cy)) - r
        arc = []
        for j in range(m + 1):
            u = j / m; a = a0 + sgn * sweep * u; rr = r + e0 * (1 - u) + e1 * u
            arc.append((cx + rr * math.cos(a), cy + rr * math.sin(a)))
        arc[0], arc[-1] = cp[0], cp[-1]
        repl[ch[0]] = (ch, arc, r, res)
    if not repl: return pts + [pts[0]], 0
    out = []; skipset = set()
    for i0, (ch, arc, r, res) in repl.items(): skipset.update(ch[1:])
    for i in range(n):
        if i in skipset: continue
        if i in repl:
            ch, arc, r, res = repl[i]; out.extend(arc)
            fixes.append({'kind': 'arc', 'at': [round(arc[len(arc) // 2][0], 1), round(arc[len(arc) // 2][1], 1)], 'r': round(r, 1), 'res': round(res, 2), 'chords': len(ch) - 1})
        else:
            out.append(pts[i])
    return out + [out[0]], len(repl)

def arcify_geom(G):
    polys = []; na = 0
    for g in getattr(G, 'geoms', [G]):
        if g.geom_type != 'Polygon' or g.is_empty: continue
        ext, k = arcify(g.exterior); na += k
        holes = []
        for h in g.interiors:
            hh, k = arcify(h); na += k; holes.append(hh)
        polys.append(Polygon(ext, holes).buffer(0))
    return unary_union(polys), na

if PC.get('arc', {}).get('enabled', True):
    P, na = arcify_geom(P)
    print('圆弧还原', na, '处')
    if '--fails' in sys.argv:
        for why, p, ch in FAILS:
            if ch >= 10: print('  未还原 %s (%.0f, %.0f) 最长弦 %.0f m' % (why, p[0], p[1], ch))

# ---------- 4. 局部换用 X-Plane 道面外形 ----------
# FAA 图弦太长、顶点也不在真实圆弧上的地方（PHNL 22L/22R 入口旁等待坪、北滑行道转弯），X-Plane 作者对着影像描的
# 滑行道多边形（贝塞尔）正好压在滑行道边线标线上。配置 pavement.xp_replace：window 窗口内道面整块换成所选 X-Plane 多边形，
# 窗口边界要选在两套外形重合（≤ 1 m）的直段上，否则会留台阶；note 写依据
def bez_rings(d, step=0.5):
    import re
    toks = re.findall(r'[MLCZ]|-?\d+\.?\d*(?:e-?\d+)?', d); rings = []; cur = []; i = 0; op = None
    def num():
        nonlocal i; v = float(toks[i]); i += 1; return v
    while i < len(toks):
        if toks[i] in 'MLCZ': op = toks[i]; i += 1
        if op == 'Z':
            if len(cur) > 2: rings.append(cur)
            cur = []; op = None; continue
        if op == 'M':
            if len(cur) > 2: rings.append(cur)
            cur = [(num(), num())]; op = 'L'
        elif op == 'L': cur.append((num(), num()))
        elif op == 'C':
            x1, y1, x2, y2, x3, y3 = [num() for _ in range(6)]; x0, y0 = cur[-1]
            ln = math.dist((x0, y0), (x1, y1)) + math.dist((x1, y1), (x2, y2)) + math.dist((x2, y2), (x3, y3)); m = max(2, int(ln / step))
            for k in range(1, m + 1):
                u = k / m; a, b, c, e = (1 - u) ** 3, 3 * u * (1 - u) ** 2, 3 * u * u * (1 - u), u ** 3
                cur.append((a * x0 + b * x1 + c * x2 + e * x3, a * y0 + b * y1 + c * y2 + e * y3))
    if len(cur) > 2: rings.append(cur)
    return rings
def rwy_rects(L):
    out = []
    for r in L['runways']:
        a, b = r['ends']; dx, dy = b['x'] - a['x'], b['y'] - a['y']; l = math.hypot(dx, dy); nx, ny = -dy / l * r['width'] / 2, dx / l * r['width'] / 2
        out.append(Polygon([(a['x'] + nx, a['y'] + ny), (b['x'] + nx, b['y'] + ny), (b['x'] - nx, b['y'] - ny), (a['x'] - nx, a['y'] - ny)]))
    return unary_union(out)
RWY = rwy_rects(LAY)
XPL = json.load(open(rel(PC['xplane_layout']))) if PC.get('xplane_layout') else None
if XPL: assert XPL['origin'] == LAY['origin'], 'X-Plane 布局原点不同'

# 贴边（pavement.xp_snap）：窗口里 FAA 外缘逐点挪到最近的、方向一致（夹角 ≤ max_ang）且不超过 max_d 的 X-Plane 多边形边上；
# 离窗口边界 taper 米以内按距离线性减弱，窗口外不动，两套外形偏差再大也不会在窗口边界留台阶。
# 用在 FAA 弦与卫星标线差几米、又找不到两套外形重合处好下刀整块替换的地方（PHNL 04L/04R 端等待坪）
def snap_rings(G, Wn, T, max_d, taper, max_ang):
    from shapely.strtree import STRtree
    segs = []
    for ln in T:
        c = list(ln.coords); segs += [LineString([c[i], c[i + 1]]) for i in range(len(c) - 1) if math.dist(c[i], c[i + 1]) > 1e-3]
    tree = STRtree(segs); Wb = Wn.exterior; moved = 0
    def snap_ring(coords):
        nonlocal moved
        ls = LineString(coords).segmentize(1.0); c = list(ls.coords)[:-1]; n = len(c); disp = [None] * n
        for i, v in enumerate(c):
            pv = Point(v)
            if not Wn.contains(pv): continue
            wt = min(1.0, Wb.distance(pv) / taper) if taper > 0 else 1.0
            a, b = c[i - 1], c[(i + 1) % n]; th = math.atan2(b[1] - a[1], b[0] - a[0])
            bestd, bq = None, None
            for j in tree.query(pv.buffer(max_d)):
                s = segs[j]; d = s.distance(pv)
                if d > max_d or (bestd is not None and d >= bestd): continue
                (x1, y1), (x2, y2) = s.coords; ts = math.atan2(y2 - y1, x2 - x1)
                da = abs((th - ts + math.pi / 2) % math.pi - math.pi / 2)
                if math.degrees(da) > max_ang: continue
                q = s.interpolate(s.project(pv)); bestd, bq = d, (q.x, q.y)
            if bq is not None: disp[i] = ((bq[0] - v[0]) * wt, (bq[1] - v[1]) * wt)
        # 没找到对应边的点：取前后最近两个有位移的点按弧长插值（窗口内整段连续挪，不留单点毛刺）
        idx = [i for i in range(n) if disp[i] is not None]
        if not idx: return list(coords)
        out = []
        for i in range(n):
            v = c[i]
            if disp[i] is None:
                if not Wn.contains(Point(v)): out.append(v); continue
                prv = max((k for k in idx if k < i), default=None); nxt = min((k for k in idx if k > i), default=None)
                if prv is None or nxt is None or nxt - prv > 12: out.append(v); continue
                u = (i - prv) / (nxt - prv); wt = min(1.0, Wb.distance(Point(v)) / taper) if taper > 0 else 1.0
                dx = (disp[prv][0] * (1 - u) + disp[nxt][0] * u); dy = (disp[prv][1] * (1 - u) + disp[nxt][1] * u)
                out.append((v[0] + dx, v[1] + dy))
            else:
                out.append((v[0] + disp[i][0], v[1] + disp[i][1])); moved += 1
        return out + [out[0]]
    polys = []
    for g in getattr(G, 'geoms', [G]):
        if g.geom_type != 'Polygon': continue
        if not g.intersects(Wn): polys.append(g); continue
        polys.append(Polygon(snap_ring(list(g.exterior.coords)), [snap_ring(list(h.coords)) for h in g.interiors]).buffer(0))
    return unary_union(polys).simplify(0.03), moved
for item in PC.get('xp_snap', []):
    Wn = Polygon(item['window']).buffer(0)
    T = []
    for k in item['xp']:
        for rr in bez_rings(XPL['pavement'][k]):
            ln = LineString(rr + [rr[0]]).difference(RWY.buffer(0.5))       # 跑道里的 X-Plane 边不当目标
            T += [g for g in getattr(ln, 'geoms', [ln]) if g.geom_type == 'LineString']
    P, mv = snap_rings(P, Wn, T, item.get('max_d', 12), item.get('taper', 20), item.get('max_ang', 30))
    fixes.append({'kind': 'xp_snap', 'note': item['note'][:60], 'xp': item['xp'], 'moved_pts': mv})

if PC.get('xp_replace'):
    for item in PC['xp_replace']:
        Wn = Polygon(item['window']).buffer(0)
        sel = []
        for k in item['xp']:
            rr = bez_rings(XPL['pavement'][k]); sel.append(Polygon(rr[0], rr[1:]).buffer(0))
        XS = unary_union(sel).buffer(CL, join_style=2).buffer(-CL, join_style=2).difference(RWY)   # 跑道另画，不进道面
        before = P.intersection(Wn).area
        P = P.difference(Wn).union(XS.intersection(Wn))
        fixes.append({'kind': 'xp_replace', 'note': item['note'][:60], 'xp': item['xp'], 'area_before': round(before), 'area_after': round(P.intersection(Wn).area)})

# 小块并入（pavement.xp_union）：FAA 内凹尖角处 X-Plane 是圆角时，把窗口里的 X-Plane 多边形并进来（只加不减）
for item in PC.get('xp_union', []):
    Wn = Polygon(item['window']).buffer(0)
    XS = unary_union([Polygon(*(lambda rr: (rr[0], rr[1:]))(bez_rings(XPL['pavement'][k]))).buffer(0) for k in item['xp']]).difference(RWY)
    add = XS.intersection(Wn).difference(P); P = P.union(XS.intersection(Wn))
    fixes.append({'kind': 'xp_union', 'note': item['note'][:60], 'xp': item['xp'], 'area_added': round(add.area, 1)})

# 跑道边细缝（pavement.runway_seam_m）：FAA 图的跑道黑色填充比布局跑道矩形宽一两米，滑行道接跑道处留下贴跑道边的细缝。
# 只沿跑道法向把道面往跑道方向平移 0..seam 米、限在跑道两侧 seam 米宽的带里补上，滑行道侧边按原方向延长，不做闭运算（不改弯道形状）
SEAM = PC.get('runway_seam_m', 0)
if SEAM:
    add = []
    for r in LAY['runways']:
        a, b = r['ends']; dx, dy = b['x'] - a['x'], b['y'] - a['y']; l = math.hypot(dx, dy); ux, uy = dx / l, dy / l; nx, ny = -uy, ux
        w = r['width'] / 2
        rect = lambda h0, h1: Polygon([(a['x'] + nx * h0, a['y'] + ny * h0), (b['x'] + nx * h0, b['y'] + ny * h0), (b['x'] + nx * h1, b['y'] + ny * h1), (a['x'] + nx * h1, a['y'] + ny * h1)])
        for sg in (1, -1):
            band = rect(sg * w, sg * (w + SEAM + 0.5))
            near = P.intersection(rect(sg * w, sg * (w + SEAM + 0.5)).buffer(0.01))
            if near.is_empty: continue
            # 与线段 [0, v] 的 Minkowski 和：原形 + 平移形 + 每条边扫过的四边形（离散平移会在斜边上留锯齿）
            vx, vy = -sg * nx * SEAM, -sg * ny * SEAM
            parts = [near, shapely.affinity.translate(near, vx, vy)]
            for g in getattr(near, 'geoms', [near]):
                if g.geom_type != 'Polygon': continue
                for ring in [g.exterior] + list(g.interiors):
                    cs = list(ring.coords)
                    for (x0, y0), (x1, y1) in zip(cs, cs[1:]):
                        q = Polygon([(x0, y0), (x1, y1), (x1 + vx, y1 + vy), (x0 + vx, y0 + vy)])
                        if q.area > 1e-6: parts.append(q.buffer(0))
            sh = unary_union(parts)
            add.append(sh.intersection(band))
    before = P.area
    P = unary_union([P] + add)   # band 在跑道矩形外，不扣跑道（FAA 道面本来就有跨跑道的部分）
    fixes.append({'kind': 'runway_seam', 'seam_m': SEAM, 'area_added': round(P.area - before, 1)})
if stopways: P = unary_union([P] + [s for _, s in stopways])

# ---------- 5. 人工修补 ----------
for f in PC.get('fill_polys', []):
    g = Polygon(f['pts']).buffer(0); P = P.union(g)
    fixes.append({'kind': 'fill', 'note': f['note'][:60], 'area': round(g.area)})
for f in PC.get('cut_polys', []):
    g = Polygon(f['pts']).buffer(0); P = P.difference(g)
    fixes.append({'kind': 'cut', 'note': f['note'][:60], 'area': round(g.area)})
P = shapely.set_precision(P, 0.01)
P = unary_union([g for g in getattr(P, 'geoms', [P]) if g.geom_type == 'Polygon' and g.area > 1.0])

# ---------- 6. 输出 ----------
polys = [g for g in getattr(P, 'geoms', [P]) if g.geom_type == 'Polygon']
ringpath = lambda r: 'M' + 'L'.join('%.2f %.2f' % (x, y) for x, y in list(r.coords)[:-1]) + 'Z'
paths = [ringpath(g.exterior) + ''.join(ringpath(h) for h in g.interiors) for g in polys]
json.dump({'icao': cfg['icao'], 'origin': LAY['origin'], 'pavement': paths}, open(rel(PC['pavement_out']), 'w'))
if PC.get('write_layout'):
    # 只替换布局里的 pavement 一项（其余键原样保留），sim / build_prep / check_pavement 都读这里
    lay_path = rel(cfg['layout']); LT = json.load(open(lay_path))
    LT['pavement'] = paths; LT['pavement_source'] = 'faa_pave_fix.py ' + os.path.basename(cfg_path)
    json.dump(LT, open(lay_path, 'w'), ensure_ascii=False, separators=(',', ':'))
out = dict(source=RAW.get('source'), fixed_by='tools/faa_pave_fix.py ' + os.path.basename(cfg_path),
           polys=[[[to_ll(p) for p in g.exterior.coords]] + [[to_ll(p) for p in h.coords] for h in g.interiors] for g in polys],
           runways=RAW.get('runways', []), fixes=fixes)
json.dump(out, open(rel(cfg['out']), 'w'))
# 矢量依据
sup = []
for poly in RAW['polys']:
    for r in poly:
        m = [[round(c, 2) for c in to_m(q)] for q in r]
        sup.append(m + ([m[0]] if m[0] != m[-1] else []))   # 原始环不一定闭合，闭合边也是航图边线
for _, s in stopways: sup.append([[round(c, 2) for c in p] for p in s.exterior.coords])
for r in LAY['runways']:
    a, b = r['ends']; dx, dy = b['x'] - a['x'], b['y'] - a['y']; l = math.hypot(dx, dy); nx, ny = -dy / l * r['width'] / 2, dx / l * r['width'] / 2
    sup.append([[a['x'] + nx, a['y'] + ny], [b['x'] + nx, b['y'] + ny], [b['x'] - nx, b['y'] - ny], [a['x'] - nx, a['y'] - ny], [a['x'] + nx, a['y'] + ny]])
for f in PC.get('fill_polys', []) + PC.get('cut_polys', []): sup.append(f['pts'] + [f['pts'][0]])
# 换用的 X-Plane 外形是矢量线；还原出的圆弧不算依据（交给 check_pavement 查是否平顺）
for item in PC.get('xp_replace', []) + PC.get('xp_snap', []) + PC.get('xp_union', []):
    for k in item['xp']:
        for r in bez_rings(XPL['pavement'][k]): sup.append([[round(x, 2), round(y, 2)] for x, y in r] + [[round(r[0][0], 2), round(r[0][1], 2)]])
json.dump({'lines': sup, 'note': 'FAA 航图道面边线、AM_Stopway、跑道矩形、人工描线（faa_pave_fix.py）'}, open(rel(PC['support_out']), 'w'))
print('道面 %d 块，%.3f km²；修补记录 %d 条（圆弧 %d，停止道 %d，人工 %d）→ %s' % (
    len(polys), P.area / 1e6, len(fixes), sum(f['kind'] == 'arc' for f in fixes), sum(f['kind'] == 'stopway_replaced' for f in fixes),
    sum(f['kind'] in ('fill', 'cut') for f in fixes), cfg['out']))
