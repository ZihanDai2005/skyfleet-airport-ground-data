"""由 FAA 机场测绘（AM_*）多边形生成规范几何的滑行道中线网络。

用法：am_centerlines.py ICAO AM_DIR LAYOUT_JSON OUT_JSON
输入：{ICAO}_AM_Taxiway / _AM_Runway / _AM_Apron .geojson（FAA ADDS，DO-272 采集规则，公共领域）。
      LAYOUT_JSON 只用它的 origin 做米制投影（与原型同一坐标系）。
规则（全部机场通用，参数在 CFG）：
  1. 滑行道"段"（DESIGNATOR 不含 '_'）：边界上贴着别的多边形的部分是"口"，其余是两条"边"；
     中线 = 两条边的中点连线，再规整成 直线 + 相切圆弧 的 G1 链（偏离原始中点 ≤ CFG.fit_tol）。
  2. "交叉口"（DESIGNATOR 含 '_'）：每两个口之间用 直线-圆弧-直线 的圆角连接（共线就直连）；
     连接线必须留在道面内，否则不画。
  3. 口贴跑道：沿进入方向直到跑道中线，两侧各一条与跑道中线相切的圆弧。
  4. 口贴机坪：中线停在机坪边界，留给机坪那一步接。
只生成直线和圆弧，不输出任何拟合出来的自由曲线。
"""
import json, math, sys
from shapely.geometry import shape, Polygon, LineString, Point
from shapely.ops import unary_union, transform

CFG = dict(through_off=3.0, touch=0.6, step=1.0, fit_tol=0.35, straight_tol=0.6, fit_ok=1.0, min_port=3.0, min_radius=12.0, max_tangent=120.0, inside_buf=1.5)

icao, amdir, layout, out = sys.argv[1:5]
lat0, lon0 = json.load(open(layout))['origin']
kx, ky = math.cos(math.radians(lat0)) * 111320, 110540
proj = lambda g: transform(lambda x, y, z=None: ((x - lon0) * kx, -(y - lat0) * ky), g)
load = lambda lay: [(f['properties'], proj(shape(f['geometry']))) for f in json.load(open(f'{amdir}/{icao}_{lay}.geojson'))['features']]
TW, RW, AP = load('AM_Taxiway'), load('AM_Runway'), load('AM_Apron')
TW = [(p, g.buffer(0)) for p, g in TW if (p.get('DESIGNATOR') or '') not in ('ATC NON-VISIBILITY AREA',)]
paved = unary_union([g for _, g in TW] + [g for _, g in RW] + [g for _, g in AP]).buffer(CFG['inside_buf'])

def name(p): return p.get('DESIGNATOR') or 'UNK'
def is_x(p): return '_' in name(p)

# 跑道中线：多边形最小外接矩形的长轴
def rwy_axis(g):
    r = g.minimum_rotated_rectangle; c = list(r.exterior.coords)[:4]
    e = [(c[i], c[(i + 1) % 4]) for i in range(4)]; e.sort(key=lambda s: -math.dist(*s))
    (a, b), (cc, d) = e[0], e[1]
    m1 = ((a[0] + d[0]) / 2, (a[1] + d[1]) / 2) if math.dist(a, d) < math.dist(a, cc) else ((a[0] + cc[0]) / 2, (a[1] + cc[1]) / 2)
    m2 = ((b[0] + cc[0]) / 2, (b[1] + cc[1]) / 2) if math.dist(b, cc) < math.dist(b, d) else ((b[0] + d[0]) / 2, (b[1] + d[1]) / 2)
    return LineString([m1, m2])
RAX = [(p, g, rwy_axis(g)) for p, g in RW]

POLYS = [('twy', i, p, g) for i, (p, g) in enumerate(TW)] + [('rwy', i, p, g) for i, (p, g, _) in enumerate(RAX)] + [('apron', i, p, g) for i, (p, g) in enumerate(AP)]

def unit(v):
    n = math.hypot(*v) or 1e-9; return (v[0] / n, v[1] / n)

def ports_of(k, g):
    """沿边界采样，贴着别的多边形的连续段 = 口。返回 [(邻居键, 口线段 LineString)]，以及自由边段列表。"""
    ring = g.exterior; n = max(8, int(ring.length / 0.5))
    pts = [ring.interpolate(i / n, normalized=True) for i in range(n)]
    others = [(kk, gg) for kk, gg in ((('%s%d' % (t, i)), gg) for t, i, _, gg in POLYS) if kk != k and gg.distance(g) < CFG['touch']]
    # 同一采样点贴着多个邻居时，归给总接触长度最短的那个（交叉口接触短，并排滑行道接触长）
    clen = {kk: g.exterior.intersection(gg.buffer(CFG['touch'])).length for kk, gg in others}
    lab = []
    for p in pts:
        hits = [kk for kk, gg in others if gg.distance(p) < CFG['touch']]
        lab.append(min(hits, key=lambda kk: clen[kk]) if hits else None)
    # 环状序列切段（从一个标签变化处开始，避免首尾断开）
    start = next((i for i in range(n) if lab[i] != lab[i - 1]), 0)
    runs = []; cur = [start]
    for j in range(1, n + 1):
        i = (start + j) % n
        if j < n and lab[i] == lab[cur[-1]]: cur.append(i)
        else:
            runs.append((lab[cur[0]], LineString([pts[q].coords[0] for q in cur]) if len(cur) > 1 else Point(pts[cur[0]].coords[0])))
            if j < n: cur = [i]
    per, area = ring.length, g.area
    disc = (per / 2) ** 2 - 4 * area
    W = (per / 2 - math.sqrt(disc)) / 2 if disc > 0 else math.sqrt(area)
    isport = [bool(lb) and getattr(ln, 'length', 0) >= CFG['min_port'] and (lb.startswith('rwy') or getattr(ln, 'length', 0) <= 3 * W) for lb, ln in runs]
    if not any(isport): return [], [], W
    # 以口为界把环切开，口之间的所有段（含不算口的接触）拼成一条边
    k0 = isport.index(True); order = runs[k0:] + runs[:k0]; isp = isport[k0:] + isport[:k0]
    ports, sides, cur = [], [], []
    for (lb, ln), ip in zip(order, isp):
        if ip:
            if cur: sides.append(LineString([c for seg in cur for c in seg.coords]))
            cur = []; ports.append((lb, ln))
        elif getattr(ln, 'length', 0) > 0: cur.append(ln)
    if cur: sides.append(LineString([c for seg in cur for c in seg.coords]))
    return ports, sides, W

def rdp(P, eps):
    if len(P) < 3: return P
    (x0, y0), (x1, y1) = P[0], P[-1]; dx, dy = x1 - x0, y1 - y0; n = math.hypot(dx, dy) or 1e-9
    dmax, idx = 0, 0
    for i in range(1, len(P) - 1):
        d = abs(dy * P[i][0] - dx * P[i][1] + x1 * y0 - y1 * x0) / n
        if d > dmax: dmax, idx = d, i
    return rdp(P[:idx + 1], eps)[:-1] + rdp(P[idx:], eps) if dmax > eps else [P[0], P[-1]]

def fillet_chain(V):
    """折线 V → G1 链：每个内角换成与两边相切的圆弧（切线长 ≤ 两侧各半），返回图元列表。"""
    prims = []; cur = V[0]
    for i in range(1, len(V) - 1):
        a, b, c = V[i - 1], V[i], V[i + 1]
        u, w = unit((b[0] - a[0], b[1] - a[1])), unit((c[0] - b[0], c[1] - b[1]))
        defl = math.acos(max(-1, min(1, u[0] * w[0] + u[1] * w[1])))
        if defl < 1e-3: continue
        T = min(math.dist(a, b) / 2 if i > 1 else math.dist(a, b), math.dist(b, c) / 2 if i < len(V) - 2 else math.dist(b, c))
        t1 = (b[0] - u[0] * T, b[1] - u[1] * T); t2 = (b[0] + w[0] * T, b[1] + w[1] * T)
        prims.append(('line', cur, t1)); prims.append(('arc', t1, t2, b, T / math.tan(defl / 2))); cur = t2
    prims.append(('line', cur, V[-1]))
    return [p for p in prims if not (p[0] == 'line' and math.dist(p[1], p[2]) < 1e-3)]

def fit_line_dir(pts):
    mx = sum(q[0] for q in pts) / len(pts); my = sum(q[1] for q in pts) / len(pts)
    sxx = sum((q[0] - mx) ** 2 for q in pts); syy = sum((q[1] - my) ** 2 for q in pts); sxy = sum((q[0] - mx) * (q[1] - my) for q in pts)
    th = 0.5 * math.atan2(2 * sxy, sxx - syy); return (math.cos(th), math.sin(th))

def fit_centerline(P1, P2, core):
    """只允许三种几何：直线；直线-圆弧-直线；（兜底）圆角链。返回 (图元, 模型名)。"""
    chord = LineString([P1, P2])
    if not core or max(chord.distance(Point(m)) for m in core) <= CFG['straight_tol']:
        return [('line', P1, P2)], 'line'
    n = len(core); a_pts = [P1] + core[: max(2, n // 3)]; b_pts = core[-max(2, n // 3):] + [P2]
    d1 = fit_line_dir(a_pts); d2 = fit_line_dir(b_pts)
    if d1[0] * (core[min(len(core) - 1, n // 3)][0] - P1[0]) + d1[1] * (core[min(len(core) - 1, n // 3)][1] - P1[1]) < 0: d1 = (-d1[0], -d1[1])
    if d2[0] * (P2[0] - core[max(0, n - 1 - n // 3)][0]) + d2[1] * (P2[1] - core[max(0, n - 1 - n // 3)][1]) < 0: d2 = (-d2[0], -d2[1])
    best = None
    pr = connector_raw(P1, d1, P2, (-d2[0], -d2[1]), scan=True, core=core)
    if pr:
        dev = max(LineString(sample(pr)).distance(Point(m)) for m in core)
        if dev <= CFG['fit_ok']: return pr, 'line-arc-line'
        best = (dev, pr)
    V = rdp([P1] + core + [P2], CFG['fit_tol'] * 3); pr2 = fillet_chain(V)
    dev2 = max(LineString(sample(pr2)).distance(Point(m)) for m in core)
    if best and best[0] <= dev2: return best[1], 'line-arc-line*'
    return pr2, 'chain'

def connector_raw(pi, di, pj, dj, scan=False, core=None):
    """pi 沿 di 出发，pj 处沿 -dj 到达。scan=True 时在可行切线长里找离 core 最近的半径。"""
    out_dir = (-dj[0], -dj[1])
    defl = math.acos(max(-1, min(1, di[0] * out_dir[0] + di[1] * out_dir[1])))
    den = di[0] * dj[1] - di[1] * dj[0]
    if defl < math.radians(3) or abs(den) < 1e-6: return None
    s = ((pj[0] - pi[0]) * dj[1] - (pj[1] - pi[1]) * dj[0]) / den
    tt = ((pj[0] - pi[0]) * di[1] - (pj[1] - pi[1]) * di[0]) / den
    if s <= 0 or tt <= 0: return None
    C = (pi[0] + di[0] * s, pi[1] + di[1] * s); Tmax = min(s, tt)
    def build(T):
        t1 = (C[0] - di[0] * T, C[1] - di[1] * T); t2 = (C[0] - dj[0] * T, C[1] - dj[1] * T)
        pr = [('line', pi, t1), ('arc', t1, t2, C, T / math.tan(defl / 2)), ('line', t2, pj)]
        return [q for q in pr if not (q[0] == 'line' and math.dist(q[1], q[2]) < 1e-3)]
    if not scan: return build(Tmax)
    best = None
    for k in range(1, 21):
        T = Tmax * k / 20; pr = build(T)
        dev = max(LineString(sample(pr)).distance(Point(m)) for m in core)
        if best is None or dev < best[0]: best = (dev, pr)
    return best[1]

def sample(prims, step=1.0):
    out = []
    for p in prims:
        if p[0] == 'line':
            n = max(1, int(math.dist(p[1], p[2]) / step))
            out += [(p[1][0] + (p[2][0] - p[1][0]) * k / n, p[1][1] + (p[2][1] - p[1][1]) * k / n) for k in range(n)]
        else:  # 二次贝塞尔近似采样：起点、控制点（切线交点）、终点——圆弧由几何定义，这里只用于取点
            _, a, b, c, r = p
            n = max(2, int(math.dist(a, b) / step) + 2)
            # 用圆弧精确采样：圆心在角平分线上
            u = unit((c[0] - a[0], c[1] - a[1])); w = unit((b[0] - c[0], b[1] - c[1]))
            cross = u[0] * w[1] - u[1] * w[0]; nrm = (-u[1], u[0]) if cross > 0 else (u[1], -u[0])
            o = (a[0] + nrm[0] * r, a[1] + nrm[1] * r)
            t0 = math.atan2(a[1] - o[1], a[0] - o[0]); t1 = math.atan2(b[1] - o[1], b[0] - o[0])
            dt = (t1 - t0 + math.pi) % (2 * math.pi) - math.pi
            out += [(o[0] + r * math.cos(t0 + dt * k / n), o[1] + r * math.sin(t0 + dt * k / n)) for k in range(n)]
    last = prims[-1]; out.append(last[2])
    return out

nodes, edges, issues = {}, [], []
def node(pt, tag):
    for k, (q, _) in nodes.items():
        if math.dist(q, pt) < 0.5: return k
    k = len(nodes); nodes[k] = (pt, tag); return k

# ---------- 1. 滑行道段 ----------
seg_ends = {}  # 'twy{i}' -> [(邻居键, 端点, 进入邻居的方向)]
for t, i, p, g in POLYS:
    if t != 'twy' or is_x(p): continue
    k = f'twy{i}'; ports, sides, W = ports_of(k, g)
    extra = []
    if len(ports) >= 3:
        cen = [pl.interpolate(0.5, normalized=True) for _, pl in ports]
        a_, b_ = max(((x, y) for x in range(len(ports)) for y in range(x + 1, len(ports))), key=lambda xy: cen[xy[0]].distance(cen[xy[1]]))
        extra = [ports[z] for z in range(len(ports)) if z not in (a_, b_)]
        main = [ports[a_], ports[b_]]
        # 两主口之间的边界重新切成两条边（侧口并入边）
        ring = g.exterior
        pa_, pb_ = ring.project(main[0][1].interpolate(0.5, normalized=True)), ring.project(main[1][1].interpolate(0.5, normalized=True))
        from shapely.ops import substring
        lo, hi = sorted((pa_, pb_))
        s1 = substring(ring, lo, hi); s2 = LineString(list(substring(ring, hi, ring.length).coords) + list(substring(ring, 0, lo).coords)[1:])
        trim = lambda ln: substring(ln, min(main[0][1].length, main[1][1].length) / 2 + 0.5, ln.length - min(main[0][1].length, main[1][1].length) / 2 - 0.5)
        ports = main; sides = [trim(s1), trim(s2)]
    if len(ports) == 1 and len(sides) == 1:
        # 断头：把唯一的边从口两侧对折成两条边
        sd = sides[0]; from shapely.ops import substring
        sides = [substring(sd, 0, sd.length / 2), LineString(list(substring(sd, sd.length / 2, sd.length).coords)[::-1])]
        far = sd.interpolate(0.5, normalized=True)
        ports = ports + [('deadend', LineString([far.coords[0], far.coords[0]]).buffer(0.01).exterior)]
    if len(ports) != 2 or len(sides) != 2:
        issues.append(dict(kind='segment_shape', name=name(p), ports=len(ports), sides=len(sides), at=list(g.centroid.coords[0]))); continue
    (n1, l1), (n2, l2) = ports
    A, B = sides
    nA = max(2, int(A.length / CFG['step']))
    mids, wid = [], []
    for q in range(nA + 1):
        pa = A.interpolate(q / nA, normalized=True); pb = B.interpolate(B.project(pa))
        mids.append(((pa.x + pb.x) / 2, (pa.y + pb.y) / 2)); wid.append(pa.distance(pb))
    wmed = sorted(wid)[len(wid) // 2]
    mids = [m for m, w in zip(mids, wid) if 0.6 * wmed <= w <= 1.25 * wmed] or mids
    # 离口太近的中点在圆角加宽区，会被拉偏，去掉
    core = [m for m in mids if l1.distance(Point(m)) > 1.0 * W and l2.distance(Point(m)) > 1.0 * W]
    if len(core) < 3: core = sorted(mids, key=lambda m: -min(l1.distance(Point(m)), l2.distance(Point(m))))[:max(3, len(mids) // 3)]
    ref = l1.interpolate(0.5, normalized=True)
    core.sort(key=lambda m: ref.distance(Point(m)))
    def port_point(lb, ln, ends):
        # 跑道口：中线停在带宽仍正常的最后一个中点，之后由"接跑道"一步用一条与跑道中线相切的圆弧接上
        if lb.startswith('rwy') and ends: return ends[-1]
        return ln.interpolate(0.5, normalized=True).coords[0]
    m3 = max(2, len(core) // 4)
    P1 = port_point(n1, l1, core[:m3][::-1]); P2 = port_point(n2, l2, core[-m3:])
    prims, model = fit_centerline(P1, P2, core)
    S = sample(prims)
    dev = max(LineString(S).distance(Point(m)) for m in core) if core else 0
    if dev > CFG['fit_ok']: issues.append(dict(kind='fit_dev', name=name(p), model=model, dev=round(dev, 2), at=list(g.centroid.coords[0])))
    a, b = node(P1, 'port'), node(P2, 'port')
    edges.append(dict(kind='taxiway', name=name(p), a=a, b=b, prims=prims, pts=S))
    d1 = unit((S[0][0] - S[1][0], S[0][1] - S[1][1])); d2 = unit((S[-1][0] - S[-2][0], S[-1][1] - S[-2][1]))
    seg_ends.setdefault(n1, []).append((a, P1, d1, name(p))); seg_ends.setdefault(n2, []).append((b, P2, d2, name(p)))
    for nx, lx in extra:
        issues.append(dict(kind='side_port', name=name(p), to=nx, at=list(lx.interpolate(0.5, normalized=True).coords[0])))

def neigh_keys(k):
    g = dict((('%s%d' % (t, i)), gg) for t, i, _, gg in POLYS)[k]
    return [('%s%d' % (t, i)) for t, i, _, gg in POLYS if t == 'twy' and ('%s%d' % (t, i)) != k and gg.distance(g) < CFG['touch']]

def connector(pi, di, pj, dj):
    """从 pi 沿 di 进入，到 pj 沿 -dj 离开：直线-圆弧-直线。返回图元或 None。"""
    out_dir = (-dj[0], -dj[1])
    defl = math.acos(max(-1, min(1, di[0] * out_dir[0] + di[1] * out_dir[1])))
    if defl < math.radians(8):
        off = abs((pj[0] - pi[0]) * di[1] - (pj[1] - pi[1]) * di[0])
        return [('line', pi, pj)] if off < CFG['through_off'] else None
    if defl > math.radians(165): return None
    den = di[0] * dj[1] - di[1] * dj[0]
    if abs(den) < 1e-6: return None
    s = ((pj[0] - pi[0]) * dj[1] - (pj[1] - pi[1]) * dj[0]) / den
    tt = ((pj[0] - pi[0]) * di[1] - (pj[1] - pi[1]) * di[0]) / den
    if s <= 0 or tt <= 0: return None
    C = (pi[0] + di[0] * s, pi[1] + di[1] * s); T = min(s, tt, CFG['max_tangent'])
    R = T / math.tan(defl / 2)
    if R < CFG['min_radius']: return None
    t1 = (C[0] - di[0] * T, C[1] - di[1] * T); t2 = (C[0] - dj[0] * T, C[1] - dj[1] * T)
    pr = [('line', pi, t1), ('arc', t1, t2, C, R), ('line', t2, pj)]
    return [q for q in pr if not (q[0] == 'line' and math.dist(q[1], q[2]) < 1e-3)]

# ---------- 2. 交叉口 ----------
for t, i, p, g in POLYS:
    if t != 'twy' or not is_x(p): continue
    ends = seg_ends.get(f'twy{i}', [])
    for x in range(len(ends)):
        for y in range(x + 1, len(ends)):
            (a, pa, da, na), (b, pb, db, nb) = ends[x], ends[y]
            pr = connector(pa, da, pb, db)
            if not pr: continue
            S = sample(pr)
            local = unary_union([g] + [TW[int(kk[3:])][1] for kk in neigh_keys(f'twy{i}')]).buffer(1.0)
            corner = [q[3] for q in pr if q[0] == 'arc']
            if not local.contains(LineString(S)) or any(not g.buffer(8).contains(Point(c)) for c in corner):
                issues.append(dict(kind='connector_outside', name=name(p), between=[na, nb], at=list(pa))); continue
            edges.append(dict(kind='connector', name=name(p), a=a, b=b, prims=pr, pts=S))
    if len(ends) < 2: issues.append(dict(kind='intersection_ports', name=name(p), n=len(ends), at=list(g.centroid.coords[0])))

# ---------- 3. 接跑道 ----------
for t, i, p, g in POLYS:
    if t != 'rwy': continue
    ax = RAX[i][2]; (x0, y0), (x1, y1) = ax.coords; u = unit((x1 - x0, y1 - y0))
    for a, pa, da, na in seg_ends.get(f'rwy{i}', []):
        # 沿进入方向与跑道中线的交点
        den = da[0] * u[1] - da[1] * u[0]
        if abs(den) < 1e-6: continue
        s = ((x0 - pa[0]) * u[1] - (y0 - pa[1]) * u[0]) / den
        if s <= 0: continue
        Cc = (pa[0] + da[0] * s, pa[1] + da[1] * s)
        cosang = abs(da[0] * u[0] + da[1] * u[1])
        if cosang < math.cos(math.radians(60)):
            edges.append(dict(kind='rwy_entry', name=na, a=a, b=node(Cc, 'rwy'), prims=[('line', pa, Cc)], pts=[pa, Cc], runway=p.get('RWY_ID'))); continue
        sg = 1 if da[0] * u[0] + da[1] * u[1] > 0 else -1
        far = (Cc[0] + u[0] * sg * 400, Cc[1] + u[1] * sg * 400)
        pr = connector_raw(pa, da, far, (-u[0] * sg, -u[1] * sg))
        if pr:
            pr = [q for q in pr if not (q[0] == 'line' and q[2] == far)]
            end = pr[-1][2]; S = sample(pr)
            edges.append(dict(kind='rwy_entry', name=na, a=a, b=node(end, 'rwy'), prims=pr, pts=S, runway=p.get('RWY_ID')))
        else: issues.append(dict(kind='rwy_entry_fail', name=na, at=list(pa)))

# ---------- 4. 接机坪：端点留在机坪边界 ----------
apron_ports = [dict(node=a, at=list(pa), dir=list(da), twy=na) for t, i, p, g in POLYS if t == 'apron' for a, pa, da, na in seg_ends.get(f'apron{i}', [])]

r2 = lambda v: [round(v[0], 2), round(v[1], 2)]
def ser(pr): return [[q[0]] + [r2(z) for z in q[1:3]] + ([r2(q[3]), round(q[4], 2)] if q[0] == 'arc' else []) for q in pr]
json.dump(dict(icao=icao, source='FAA ADDS Airport Mapping (AM_*), public domain', cfg=CFG,
               nodes={k: dict(p=r2(v[0]), tag=v[1]) for k, v in nodes.items()},
               edges=[dict(kind=e['kind'], name=e['name'], a=e['a'], b=e['b'], prims=ser(e['prims']), pts=[r2(q) for q in e['pts']], **({'runway': e['runway']} if 'runway' in e else {})) for e in edges],
               runways=[dict(id=p.get('RWY_ID'), axis=[r2(q) for q in ax.coords]) for p, g, ax in RAX],
               apron_ports=apron_ports, issues=issues), open(out, 'w'))
from collections import Counter
print(icao, 'nodes', len(nodes), 'edges', Counter(e['kind'] for e in edges), 'apron_ports', len(apron_ports))
print(' issues', Counter(i['kind'] for i in issues))
for it in issues[:15]: print('  ', it)
