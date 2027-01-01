"""用矢量航图给 X-Plane 布局补「数据里整块缺失」的机坪：道面、滑行线、机位（12/30 武汉 ZHHH 首用）。

用法：chart_fill.py charts/<ICAO>_fill.json
输出 config['out']（patches/<ICAO>.chart_fill.json），build_layout.py 按 patches/<ICAO>.json 的 "chart_fill" 键读入合并。
本脚本先用 build_layout.py 不带 chart_fill 重建一份底图布局（SKIP_CHART_FILL=1），保证重复运行结果不变。

与 chart_net / chart_layout（整场从航图出，RCTP-CHART）的区别：这里只补 X-Plane 数据没有的部分，已有的道面、滑行网、
机位一律不动，补进来的东西对齐到 X-Plane 数据（配准拟合的目标是现有滑行网，而不是经纬度），接缝处才不会错位。

步骤：
  1. 配准：config.similarity（图面 pt → 本地米的初始相似变换，跑道端点求得）起步，
     用现有滑行边（非跑道）每 4 m 一个采样点找图上最近的滑行中线，迭代拟合仿射，剔除残差 > max(3×中位数, 3 m) 的点。
  2. 道面：航图道面填充（styles.pavement）减去现有道面（含跑道矩形，外扩 4 m），开运算 8 m 去掉沿边的细条，
     留下面积 >= min_piece_m2 的块 = 「整块缺失」区；补进去的是航图道面与这些块外扩 12 m 的交集（压住接缝）。
  3. 滑行线：航图滑行中线 / 引入线（同一绘制样式）求交打断、合并成链；一条链有 >= 60% 落在缺失区（外扩 6 m）
     且不与现有滑行边重合（6 m 内的长度 < 50%）才收。收进来的链全部写 guide_lines（页面画黄线、模拟追引入线用）；
     其中不是机位引入短线的写进滑行网络（cls = taxi_cls），悬空端点 15 m 内有现有滑行边的，拆开那条边接上。
  4. 机位：config.stands 列出的编号，位置 / 方向取 chart_stands（图上编号圈 = 引入线末端）；
     停止点 = 编号圈 + along[等级] 沿机头方向（along 用本场已有、位置核对过的机位标定）。
     等级按与相邻平行机位的横向间距推（可用翼展 = 间距 − 净距，同 chart_layout.py），config.cls_cap 可再压。
     附近 jet_bridge_radius_m 内有廊桥（features.jet_bridges）的记 gate，否则 tie_down；用途按 op_re。
     编号圈到停止点补一段直线进 guide_lines，模拟从停止点沿机尾方向追得到引入线。
     config.stop_fix 对单个补出的机位按影像修正停止点（{机位: {along, lateral}}），编号圈到停止点的引入短线跟着接到新停止点。
  5. 已有机位的修正（移位、改属性、删除）写在 config.stand_fixes，原样并入补丁的 stand_overrides / remove_stands；
     lateral_fix 列出的机位按图上引入线做横向平移（纵向不动：图上没有停止位置）。
"""
import json
import math
import os
import re
import subprocess
import sys
import tempfile

import numpy as np
import shapely
import shapely.prepared
from shapely.geometry import LineString, MultiLineString, Point, Polygon
from shapely.ops import linemerge, unary_union
from shapely.strtree import STRtree

cfg_path = sys.argv[1]
cfg = json.load(open(cfg_path))
HERE = os.path.dirname(os.path.abspath(cfg_path))
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
rel = lambda p: os.path.normpath(os.path.join(HERE, p))
ICAO = cfg['icao']

# ---------- 0. 底图布局（不带 chart_fill） ----------
tmp = tempfile.NamedTemporaryFile(suffix='.json', delete=False).name
patch_path = os.path.join(ROOT, 'patches', ICAO + '.json')
env = dict(os.environ, SKIP_CHART_FILL='1')
subprocess.run([sys.executable, '-I', os.path.join(ROOT, 'tools', 'build_layout.py'),
                os.path.join(ROOT, 'input', 'gateway_packs', ICAO, ICAO + '.dat'),
                patch_path if os.path.exists(patch_path) else '-', tmp], check=True, env=env, stdout=subprocess.DEVNULL)
L = json.load(open(tmp)); os.unlink(tmp)
F = json.load(open(os.path.join(ROOT, 'web', 'data', f'features_{ICAO}.json')))
V = json.load(open(rel(cfg['vectors'])))
CS = json.load(open(rel(cfg['chart_stands'])))['stands']


def style_of(p):
    return dict(op=p['op'], sc=p.get('sc'), fc=p.get('fc'), w=round(p.get('w') or 0, 2))


def match(p, st):
    s = style_of(p)
    return all((s[k] == v) if k != 'w' else abs(s['w'] - v) < 0.02 for k, v in st.items())


ST = cfg['styles']
cl_paths = [s for p in V['paths'] if match(p, ST['centerline']) for s in p['subs'] if len(s) >= 2]
pav_paths = [p['subs'] for p in V['paths'] if match(p, ST['pavement'])]
# 道面填充是整片底色，草地海岛、建筑 / 跑道是后画的填充盖在上面：要扣掉才是真正的道面
cut_paths = [p['subs'] for p in V['paths'] if any(match(p, st) for st in ST.get('pavement_cut', []))]

# ---------- 1. 配准 ----------
a, b, tx, ty = cfg['similarity']          # 图面 pt -> 本地米：X = a x − b y + tx，Y = −(b x + a y + ty)
A = np.array([[a, -b], [-b, -a]]); t = np.array([tx, -ty])
cl_np = [np.array(s, float) for s in cl_paths]
taxi_samples = []
N0 = L['nodes']
for e in L['edges']:
    if e[3] == 'R': continue
    p0, p1 = np.array(N0[e[0]]), np.array(N0[e[1]])
    n = max(1, int(np.linalg.norm(p1 - p0) // 4))
    for k in range(n): taxi_samples.append(p0 + (p1 - p0) * (k + 0.5) / n)
taxi_samples = np.array(taxi_samples)
Ainv = None
for it in range(8):
    lines = [LineString(s @ A.T + t) for s in cl_np]
    tree = STRtree(lines)
    thr = 10 if it < 3 else 6
    idx = tree.query_nearest([Point(q) for q in taxi_samples], max_distance=thr, return_distance=True, all_matches=False)
    (qi, li), dd = idx
    near = []
    for q, l in zip(qi, li):
        g = lines[l]; pr = g.interpolate(g.project(Point(taxi_samples[q])))
        near.append((taxi_samples[q], np.array(pr.coords[0])))
    res = np.array([np.linalg.norm(o - c) for o, c in near])
    med = float(np.median(res))
    keep = res <= max(3 * med, 3.0)
    ours = np.array([o for (o, _), k in zip(near, keep) if k])
    chart_local = np.array([c for (_, c), k in zip(near, keep) if k])
    Ainv = np.linalg.inv(A)
    chart_pt = (chart_local - t) @ Ainv.T          # 回到图面 pt
    M = np.hstack([chart_pt, np.ones((len(chart_pt), 1))])
    sol, *_ = np.linalg.lstsq(M, ours, rcond=None)
    A, t = sol[:2].T, sol[2]
    print(f'配准第 {it + 1} 轮：样本 {len(res)}，保留 {keep.sum()}，残差中位 {med:.2f} m')
T = lambda pts: np.asarray(pts, float) @ A.T + t
lines = [LineString(T(s)) for s in cl_np]
fin = np.array([Point(taxi_samples[q]).distance(lines[l]) for q, l in zip(*STRtree(lines).query_nearest([Point(q) for q in taxi_samples], max_distance=6, all_matches=False))])
print(f'配准结果：现有滑行网采样点到图上中线 中位 {np.median(fin):.2f} m，P90 {np.percentile(fin, 90):.2f} m（{len(fin)} 点）')


# ---------- 2. 道面 ----------
def evenodd(rings):
    g = None
    for r in rings:
        if len(r) < 3: continue
        pg = Polygon(r).buffer(0)
        g = pg if g is None else g.symmetric_difference(pg)
    return g


NUM = re.compile(r'-?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?')


def svg_rings(d):
    """页面道面 path（M/L/Q/C/Z，绝对坐标）→ 折线环；贝塞尔 8 段展开，只用来判断「哪里已有道面」。"""
    rings, cur, pen = [], [], None
    for cmd, args in re.findall(r'([MLQCZ])([^MLQCZ]*)', d):
        v = [float(x) for x in NUM.findall(args)]
        if cmd == 'M':
            if len(cur) > 2: rings.append(cur)
            cur = [(v[0], v[1])]; pen = cur[0]
            for k in range(2, len(v), 2): cur.append((v[k], v[k + 1])); pen = cur[-1]
        elif cmd == 'L':
            for k in range(0, len(v), 2): cur.append((v[k], v[k + 1])); pen = cur[-1]
        elif cmd in 'QC':
            n = 4 if cmd == 'Q' else 6
            for k in range(0, len(v), n):
                c = [pen] + [(v[k + j], v[k + j + 1]) for j in range(0, n, 2)]
                for s in range(1, 9):
                    u = s / 8
                    if cmd == 'Q':
                        x = (1 - u) ** 2 * c[0][0] + 2 * (1 - u) * u * c[1][0] + u * u * c[2][0]
                        y = (1 - u) ** 2 * c[0][1] + 2 * (1 - u) * u * c[1][1] + u * u * c[2][1]
                    else:
                        x = (1 - u) ** 3 * c[0][0] + 3 * (1 - u) ** 2 * u * c[1][0] + 3 * (1 - u) * u * u * c[2][0] + u ** 3 * c[3][0]
                        y = (1 - u) ** 3 * c[0][1] + 3 * (1 - u) ** 2 * u * c[1][1] + 3 * (1 - u) * u * u * c[2][1] + u ** 3 * c[3][1]
                    cur.append((x, y))
                pen = cur[-1]
        elif cmd == 'Z':
            if len(cur) > 2: rings.append(cur)
            cur = [pen] if pen else []
    if len(cur) > 2: rings.append(cur)
    return rings


exist = [evenodd(svg_rings(d)) for d in L['pavement'] + L['pavement_extra']]
for r in L['runways']:
    p0 = np.array([r['ends'][0]['x'], r['ends'][0]['y']]); p1 = np.array([r['ends'][1]['x'], r['ends'][1]['y']])
    exist.append(LineString([p0, p1]).buffer(r['width'] / 2 + r.get('shoulder', 0), cap_style='flat'))
exist = unary_union([g for g in exist if g is not None and not g.is_empty])
chart_pav = unary_union([evenodd([T(r) for r in rings]) for rings in pav_paths])
# 挖除块（草岛 / 建筑 / 跑道填色）里混着等待位置、热点之类的小符号填充（几十 m²），不是道面缺口：按面积滤掉
_min_cut = cfg.get('min_cut_m2', 150)
_cut_parts = [q for g in (evenodd([T(r) for r in rings]) for rings in cut_paths) if g is not None
              for q in (getattr(g, 'geoms', None) or [g]) if q.area >= _min_cut]
chart_cut = unary_union(_cut_parts)
chart_pav = chart_pav.difference(chart_cut)

# 阴影区（图例：竖线 = Construction Area，斜线 = Temporary Disabled Area）：外框是 styles.hatch 样式的闭合折线，
# 框里有 >= 5 根同样式的两点短线（阴影线）。这些区域不补道面，并写进补丁 hide_areas：
# build_layout 把现有道面在这里挖掉、穿过的滑行边 / 引导线去掉（用户 12/30：施工区隐藏，路径也不能走）
hatch_segs, hatch_rings = [], []
for p in V['paths']:
    if not match(p, ST['hatch']): continue
    for sub in p['subs']:
        if len(sub) == 2 and math.dist(*sub) >= 4: hatch_segs.append(LineString(sub))   # 阴影线贯穿整块；等待线短杠等 < 4 pt 的不算
        elif len(sub) >= 5 and math.dist(sub[0], sub[-1]) < 0.5: hatch_rings.append(Polygon(sub).buffer(0))
hide = []
pav_page = unary_union([evenodd(rings) for rings in pav_paths])
# 阴影线按 1.5 pt 外扩连成簇；簇的范围 = 包住它大部分阴影线的外框，没有外框（有的块外框没闭合）就取阴影线端点的凸包。
# 只收和航图道面底色重叠 >= 30% 的（图例里的样例框不算）
def seg_ang(h): return round(math.degrees(math.atan2(h.coords[1][1] - h.coords[0][1], h.coords[1][0] - h.coords[0][0])) % 180 / 5) * 5 % 180


by_ang = {}
for h in hatch_segs: by_ang.setdefault(seg_ang(h), []).append(h)
groups = []
for ang_, hs in by_ang.items():       # 阴影线彼此平行：先按角度分组，再在组内按间距连簇
    cl_ = unary_union([h.buffer(1.5) for h in hs])
    for cl in getattr(cl_, 'geoms', [cl_]):
        groups.append([h for h in hs if cl.contains(h)])
for inner in groups:
    if len(inner) < 5: continue
    # 阴影线排成一片：垂直于线方向的展开宽度要 >= 线长中位数的 0.3（几根长长的平行线 = 道路 / 铁路，不是阴影）
    h0 = inner[0]; ux_, uy_ = (np.array(h0.coords[1]) - np.array(h0.coords[0])) / h0.length
    offs = [(h.coords[0][0] * uy_ - h.coords[0][1] * ux_) for h in inner]
    if max(offs) - min(offs) < 0.3 * sorted(h.length for h in inner)[len(inner) // 2]: continue
    ring = next((r for r in hatch_rings if sum(r.buffer(0.3).contains(h) for h in inner) >= 0.8 * len(inner)), None)
    g_page = ring if ring is not None else unary_union(inner).convex_hull
    if g_page.area < 30 or g_page.distance(pav_page) > 3: continue      # 施工区多在道面底色外（新建地块），只要求贴着道面；图例样例框离得远
    ang = sorted(round(math.degrees(math.atan2(h.coords[1][1] - h.coords[0][1], h.coords[1][0] - h.coords[0][0])) % 180) for h in inner)
    kind = 'construction' if abs(ang[len(ang) // 2] - 90) < 10 else 'disabled'
    g = Polygon(T(list(g_page.exterior.coords)))
    if any(g.equals(x) for _, x in hide): continue
    hide.append((kind, g))
    print(f'阴影区 {kind}：{g.area:,.0f} m2，阴影线 {len(inner)} 根，{"外框" if ring is not None else "凸包"}，图面 {[round(x) for x in g_page.bounds]}')
hide_u = unary_union([g for _, g in hide]) if hide else None
if hide_u is not None: chart_pav = chart_pav.difference(hide_u)
miss = chart_pav.difference(exist.buffer(4)).buffer(-8).buffer(8)
pieces = [g for g in getattr(miss, 'geoms', [miss]) if g.area >= cfg.get('min_piece_m2', 3000)]
miss = unary_union(pieces)
add_pav = chart_pav.intersection(miss.buffer(12, join_style='mitre'))
# 补的道面里的小洞（< 150 m²，符号残留）填上；先缩后扩 1.5 m 去掉和现有道面拼接处的细刺
add_pav = unary_union([Polygon(q.exterior, [h for h in q.interiors if Polygon(h).area >= _min_cut]) for q in (getattr(add_pav, 'geoms', None) or [add_pav]) if q.geom_type == 'Polygon'])
add_pav = shapely.set_precision(add_pav.buffer(-1.5, join_style='mitre').buffer(1.5, join_style='mitre').union(add_pav.intersection(exist.buffer(0.5))), 0.1)
print(f'缺失道面块 {len(pieces)} 块，{miss.area:,.0f} m2；补道面 {add_pav.area:,.0f} m2')


def poly_svg(g):
    out = []
    for pg in getattr(g, 'geoms', [g]):
        if pg.geom_type != 'Polygon': continue
        for ring in [pg.exterior, *pg.interiors]:
            c = list(ring.coords)[:-1]
            out.append('M' + 'L'.join(f'{x:.1f} {y:.1f}' for x, y in c) + 'Z')
    return ''.join(out)


# ---------- 3. 滑行线 ----------
noded = unary_union(lines)
chains = list(getattr(linemerge(noded), 'geoms', [linemerge(noded)]))
zone = miss.buffer(6)
taxi_exist = unary_union([LineString([N0[e[0]], N0[e[1]]]) for e in L['edges'] if e[3] != 'R']).buffer(6)
if hide_u is not None: chains = [c for c in chains if not c.intersects(hide_u)]
sel = [c for c in chains if c.length > 1 and c.intersection(zone).length >= 0.6 * c.length
       and c.intersection(taxi_exist).length < 0.5 * c.length]
print(f'航图线链 {len(chains)} 条，收进缺失区 {len(sel)} 条，{sum(c.length for c in sel):,.0f} m')


def key(p): return (round(p[0] * 2) / 2, round(p[1] * 2) / 2)


deg = {}
for c in sel:
    for p in (c.coords[0], c.coords[-1]): deg[key(p)] = deg.get(key(p), 0) + 1

# ---------- 4. 机位 ----------
SPAN = [('A', 15, 3), ('B', 24, 3), ('C', 36, 4.5), ('D', 52, 7.5), ('E', 65, 7.5), ('F', 80, 7.5)]
ALONG = cfg['along_m']
bridges = [LineString(j['pts']) for j in F.get('jet_bridges', []) if len(j['pts']) >= 2]


def chart_stand(name):
    c = CS[name]
    C = T([[c['x'], c['y']]])[0]
    u = cfg.get('dir_override', {}).get(name) or cfg.get('pull_through', {}).get(name) or [c['ux'], c['uy']]   # 图面方向（pt 坐标，y 向上）
    d = (A @ np.array(u, float))
    d = d / np.linalg.norm(d)
    return C, d


# 标定用：已有机位相对图上编号圈的纵向距离（along）与横向偏差，按机坪（编号首位）和等级汇总
calib = {}
for s in L['stands']:
    if s['name'] not in CS: continue
    C, d = chart_stand(s['name'])
    v = np.array(s['p']) - C
    calib.setdefault((s['name'][0], s['cls'], s['kind']), []).append((float(np.dot(v, d)), float(v[0] * d[1] - v[1] * d[0])))
for k in sorted(calib):
    al = sorted(x for x, _ in calib[k]); cr = sorted(abs(y) for _, y in calib[k])
    print(f'  标定 机坪{k[0]} {k[1]} {k[2]}: n={len(al)} along 中位 {al[len(al) // 2]:.1f} m（{al[0]:.0f}–{al[-1]:.0f}），横向 |偏差| 中位 {cr[len(cr) // 2]:.1f} m')
all_pos = {s['name']: (np.array(s['p']), math.radians(s['hdg'])) for s in L['stands']}
new = {}
for name in cfg['stands']:
    C, d = chart_stand(name)
    new[name] = dict(C=C, d=d)
    all_pos[name] = (C, math.atan2(d[0], -d[1]))


old_c = {}     # 已有机位也算邻居（同一排里新旧混排，如货机坪 512 与 513）：位置用它在图上的编号圈
for s_ in L['stands']:
    if s_['name'] in CS and s_['name'] not in new and s_['name'] not in cfg.get('stand_fixes', {}).get('remove', []):
        C_, d_ = chart_stand(s_['name']); old_c[s_['name']] = dict(C=C_, d=d_)


chain_tree = STRtree(chains)
adeg, at_node = {}, {}
for i, c in enumerate(chains):
    for p in (c.coords[0], c.coords[-1]):
        adeg[key(p)] = adeg.get(key(p), 0) + 1; at_node.setdefault(key(p), []).append(i)


if os.environ.get('CHART_FILL_DUMP'):     # 排查用：航图线链、悬空端点、编号圈（本地坐标）
    json.dump(dict(chains=[[list(map(float, q)) for q in c.coords] for c in chains],
                   ends=[list(map(float, k)) for k, v in adeg.items() if v == 1],
                   C={n: list(map(float, v['C'])) for n, v in new.items()}, d={n: list(map(float, v['d'])) for n, v in new.items()}),
              open(os.environ['CHART_FILL_DUMP'], 'w'))


def stub_end(C):
    near = chain_tree.query(Point(C).buffer(8))
    ends = [(math.dist(p, C), p, i) for i in near for p in (chains[i].coords[0], chains[i].coords[-1]) if adeg[key(p)] == 1]
    return min(ends, key=lambda x: x[0]) if ends else (1e9, None, None)


for v_ in list(new.values()) + list(old_c.values()):
    dd_, ep_, _ = stub_end(v_['C'])
    v_['E'] = np.array(ep_) if dd_ <= 8 else v_['C']      # 量间距用引入线末端（线画得准），没有就用编号圈


def lateral_gap(name, C, d):
    """与同向（±20°）、纵向错开 < 40 m 的相邻机位的最小横向距离；用编号圈（引入线末端，同一排对齐）量。"""
    best = None
    for o, v in list(new.items()) + list(old_c.items()):
        if o == name: continue
        dv = v['E'] - new[name]['E']
        if abs(float(np.dot(dv, d))) > 40 or float(np.dot(v['d'], d)) < math.cos(math.radians(20)): continue
        lat = abs(float(dv[0] * d[1] - dv[1] * d[0]))
        if lat > 1 and (best is None or lat < best): best = lat
    return best


stands_add, guide_add, stub_ids, lead_chains = [], [], set(), set()
pave_all = shapely.prepared.prep(exist.union(add_pav))
sel_ids = {id(c) for c in sel}
net_near = unary_union([LineString([N0[e[0]], N0[e[1]]]) for e in L['edges'] if e[3] != 'R']).buffer(4)


def trace_lead(endp, budget=250):
    """从引入线末端沿航图链往回广度搜索，到现有滑行边 4 m 内或收进来的滑行线为止；返回经过的链序号。
    预算按累计长度，超出就停（引入线不会长过 250 m）。"""
    got, todo, seen = set(), [(key(endp), 0.0)], {key(endp)}
    while todo:
        k, used = todo.pop(0)
        if used > 0 and (net_near.contains(Point(k)) or any(id(chains[i]) in sel_ids for i in at_node.get(k, []))):
            continue
        for i in at_node.get(k, []):
            if i in got: continue
            c = chains[i]; got.add(i)
            o = key(c.coords[-1]) if key(c.coords[0]) == k else key(c.coords[0])
            if used + c.length <= budget and o not in seen:
                seen.add(o); todo.append((o, used + c.length))
    return got
for name in cfg['stands']:
    C, d = new[name]['C'], new[name]['d']
    gap = lateral_gap(name, C, d)
    g_ = None if gap is None else gap + cfg.get('gap_tol_m', 0)   # 编号圈 / 引入线末端在图上的绘制误差
    cls = 'F' if g_ is None else next((c for c, sp, clr in reversed(SPAN) if g_ >= sp + clr), 'A')
    cap = cfg.get('cls_cap', {}).get(name)
    if cap and cls > cap: cls = cap
    pull = name in cfg.get('pull_through', {})
    if pull:
        # 穿越式机位（图上上弧从滑行线弯下来、下弧通到下一条滑行线，中间一段直线没画、编号竖写在空当里）：
        # 取编号圈前后（沿机头方向）最近的两个悬空端点 = 上弧末端 / 下弧起点，补上中间的直线，前轮停在下弧起点前 2 m
        # 编号圈位置不统一（有的在上弧端、有的在下弧端），按「沿机头方向成对、同一列」找：两个悬空端点连线与 d 平行
        # （横向差 < 4 m）、相距 35–75 m、编号圈离这条线横向 < 8 m 且纵向落在两端之间（±10 m）
        near = chain_tree.query(Point(C).buffer(80))
        ends = [(np.array(p), i) for i in near for p in (chains[i].coords[0], chains[i].coords[-1]) if adeg[key(p)] == 1]
        perp = np.array([d[1], -d[0]])
        best = None
        for Eb, i_b in ends:
            for Ef, i_f in ends:
                if i_f == i_b: continue
                v = Ef - Eb; al = float(np.dot(v, d))
                if not 35 <= al <= 75 or abs(float(np.dot(v, perp))) > 4: continue
                cl = abs(float(np.dot(C - Eb, perp))); ca = float(np.dot(C - Eb, d))
                if cl > 8 or not -10 <= ca <= al + 10: continue
                if best is None or cl < best[0]: best = (cl, Eb, i_b, Ef, i_f)
        if best is None:
            raise SystemExit(f'{name}: 穿越式机位没找到同一列的上下弧端')
        _, Eb, i_b, Ef, i_f = best
        stop = Ef - d * 2
        guide_add.append(dict(type=1, closed=False, pts=[[round(Eb[0], 1), round(Eb[1], 1)], [round(Ef[0], 1), round(Ef[1], 1)]]))
        stub_ids.update((i_f, i_b)); lead_chains.update((i_f, i_b))
        for i_ in (i_f, i_b):
            for e_ in (chains[i_].coords[0], chains[i_].coords[-1]): lead_chains.update(trace_lead(e_))
        print(f'  {name} 穿越式：上弧端→下弧起点 {math.dist(Eb, Ef):.0f} m')
    else:
        # 停止点不出道面：沿机头方向找离开道面（现有 + 补的）的位置，至少留 clamp_m
        al = ALONG[cls]
        if pave_all.contains(Point(C)):
            ex = next((k for k in np.arange(2, al + cfg.get('clamp_m', 6) + 1, 1.0) if not pave_all.contains(Point(C + d * k))), None)
            if ex is not None and ex - cfg.get('clamp_m', 6) < al:
                print(f'  {name} 停止点按道面边缘回缩：{al} → {max(ex - cfg.get("clamp_m", 6), 10):.0f} m')
                al = max(ex - cfg.get('clamp_m', 6), 10)
        stop = C + d * al
    fx = cfg.get('stop_fix', {}).get(name)
    if fx:
        # 影像量过的停止点修正（along 沿机头 +，lateral 向左 +，单位 m）：编号圈 + along[等级] 是按别处机位标定的，个别机位与地面画的引入线 / 停止线不符
        stop = stop + d * fx['along'] + np.array([d[1], -d[0]]) * fx['lateral']
        print(f'  {name} 停止点按影像修正：沿机头 {fx["along"]:+.1f} m、向左 {fx["lateral"]:+.1f} m')
    hdg = math.degrees(math.atan2(d[0], -d[1])) % 360
    op = next((v for k, v in cfg['op_re'].items() if re.fullmatch(k, name)), 'airline')
    near_bridge = any(bl.distance(Point(stop)) <= cfg.get('jet_bridge_radius_m', 25) for bl in bridges)
    kind = cfg.get('kind_override', {}).get(name) or ('gate' if near_bridge else 'tie_down')
    stands_add.append(dict(name=name, p=[round(stop[0], 2), round(stop[1], 2)], hdg=round(hdg, 1), kind=kind,
                           cats='heavy|jets' if cls >= 'D' else 'jets', cls=cls, op=op, src='chart_fill'))
    if pull:
        pass
    else:
        # 编号圈处的引入线末端（悬空端点）：离编号圈最近的度数 1 端点
        dist_, endp, ci = stub_end(C)
        if dist_ <= 8:
            stub_ids.add(ci)
            guide_add.append(dict(type=1, closed=False, pts=[[round(endp[0], 1), round(endp[1], 1)], [round(stop[0], 1), round(stop[1], 1)]]))
            lead_chains.update(trace_lead(endp))
        else:
            print(f'  ! {name} 编号圈 8 m 内没有引入线末端（最近 {dist_:.1f} m），停止点不接引入线')
    if os.environ.get('CHART_FILL_PROBE'):
        f_ = lambda G: next((k for k in np.arange(0, 120, 1.0) if not G.contains(Point(C + d * k))), None)
        b_ = lambda G: next((k for k in np.arange(0, 120, 1.0) if not G.contains(Point(C - d * k))), None)
        print(f'    探针 {name}: 编号圈前方 航图道面 {f_(chart_pav)} m / 现有+补 {f_(pave_all)} m；后方 航图 {b_(chart_pav)} / 现有+补 {b_(pave_all)} m；停止点 {np.dot(stop - C, d):.0f} m')
    print(f'  {name}: 等级 {cls}（横向间距 {gap and round(gap, 1)} m）{kind} {op}')

lead_only = [chains[i] for i in sorted(lead_chains) if id(chains[i]) not in sel_ids]
print(f'机位引入线及其连到现有滑行网的线：{len(lead_only)} 条，{sum(c.length for c in lead_only):,.0f} m')
for c in sel + lead_only:
    guide_add.append(dict(type=1, closed=False, pts=[[round(x, 1), round(y, 1)] for x, y in c.simplify(0.3).coords]))

# 滑行网：缺失区的线 + 从引入线追回现有滑行网途经的线（货机坪的停机坪滑行线 X-Plane 没有）进网；
# 机位引入短线本身（stub_ids）不进网，只留在 guide_lines 给模拟追
nodes_add, edges_add, nid = {}, [], {}


def node(p):
    k = key(p)
    if k not in nid:
        nid[k] = f'CF{len(nid)}'; nodes_add[nid[k]] = [round(p[0], 2), round(p[1], 2)]
    return nid[k]


taxi_cls = cfg.get('taxi_cls', 'E')
# 引入弧也不进网：引入短线根部分出的弧（离开根部的方向和引入线延长方向夹角 < 45°）是画给机头转弯的，
# 和 X-Plane 一样只留在 guide_lines 里，由模拟从机位沿线追到停机坪滑行线；弧进网会在弧与直线相切处原地掉头。
# 直接 T 接在滑行线上的引入线，根部两侧是直线段（夹角 ~90°），不受影响。
def _dir_from(c, k):
    pts_ = list(c.coords) if key(c.coords[0]) == k else list(c.coords)[::-1]
    q_ = next((q for q in pts_[1:] if math.dist(q, pts_[0]) >= 3), pts_[-1])
    v_ = np.array(q_) - np.array(pts_[0]); return v_ / (np.linalg.norm(v_) + 1e-9)
arc_ids = set()
for ci in stub_ids:
    c = chains[ci]; a_, b_ = key(c.coords[0]), key(c.coords[-1])
    for root, far in ((a_, b_), (b_, a_)):
        if adeg.get(far) != 1: continue          # far 是悬空端（编号圈处），root 是另一头
        ext = -_dir_from(c, root)                 # 引入线过根部后的延长方向
        for i in at_node.get(root, []):
            if i != ci and i not in stub_ids and float(np.dot(_dir_from(chains[i], root), ext)) > math.cos(math.radians(45)):
                arc_ids.add(i)
print(f'引入弧 {len(arc_ids)} 条只进 guide_lines，不进滑行网')
stub_obj = {id(chains[i]) for i in stub_ids | arc_ids}
for c in sel + lead_only:
    if id(c) in stub_obj: continue
    pts = list(c.simplify(0.5).coords)
    for p, q in zip(pts, pts[1:]):
        if math.dist(p, q) > 0.2: edges_add.append([node(p), node(q), False, taxi_cls, cfg.get('taxi_name', '')])

# 1.5 m 内的节点并成一个：航图上两条弧在引入线根部常差零点几米没交上，求交后留下几段 1–3 m 的碎边，
# 走到这里路径会在碎边上折返（质检 174° 急转，121/122 根部）
par = {k: k for k in nodes_add}
def find(k):
    while par[k] != k: par[k] = par[par[k]]; k = par[k]
    return k
ids_ = list(nodes_add); arr_ = np.array([nodes_add[k] for k in ids_])
for i_, k_ in enumerate(ids_):
    dd_ = np.hypot(*(arr_ - arr_[i_]).T)
    for j_ in np.nonzero((dd_ < 1.5) & (np.arange(len(ids_)) > i_))[0]:
        a_, b_ = find(k_), find(ids_[j_])
        if a_ != b_: par[b_] = a_
edges_add = [[find(e[0]), find(e[1])] + e[2:] for e in edges_add]
seen_ = set(); ded_ = []
for e in edges_add:
    kk_ = tuple(sorted(e[:2]))
    if e[0] != e[1] and kk_ not in seen_: seen_.add(kk_); ded_.append(e)
edges_add = ded_
used_ = {x for e in edges_add for x in e[:2]}
nodes_add = {k: v for k, v in nodes_add.items() if k in used_}

# 尖点拆开：两条弧在引入线根部汇成一个 2 度节点、两边朝同一方向离开（夹角 < 40°）时，
# 经过它等于原地掉头（质检 172° 急转，509/511/121 根部）。拆成两个节点，两条弧各自成为端头；
# 机位仍由模拟沿引导线追到弧端接入。
inc_ = {}
for i_, e in enumerate(edges_add):
    inc_.setdefault(e[0], []).append(i_); inc_.setdefault(e[1], []).append(i_)
n_cusp = 0
for k_, es_ in list(inc_.items()):
    if len(es_) != 2: continue
    P_ = np.array(nodes_add[k_]); dirs_ = []
    for i_ in es_:
        o_ = edges_add[i_][1] if edges_add[i_][0] == k_ else edges_add[i_][0]
        v_ = np.array(nodes_add[o_]) - P_; dirs_.append(v_ / (np.linalg.norm(v_) + 1e-9))
    if float(np.dot(*dirs_)) > math.cos(math.radians(40)):
        k2_ = k_ + 'b'; nodes_add[k2_] = list(nodes_add[k_]); i_ = es_[1]
        edges_add[i_] = [k2_ if x == k_ else x for x in edges_add[i_][:2]] + edges_add[i_][2:]
        n_cusp += 1
print(f'尖点拆开 {n_cusp} 处')

# 修剪：航图线在路口常画过头 2–7 m（线端越过交叉点留下短头），页面按滑行网画黄线，会在路口多出小刺（12/30 用户截图）。
# 悬空端离现有滑行边 15 m 外（不会被接上）、回到分叉点不足 prune_m 的短头删掉；整段孤立、总长不足 25 m 的碎线也删掉。反复做到不再变
_ex_lines = unary_union([LineString([N0[e[0]], N0[e[1]]]) for e in L['edges'] if e[3] != 'R'])
PRUNE = cfg.get('prune_m', 8)
n_pruned = 0
while True:
    adj_ = {}
    for i_, e in enumerate(edges_add):
        adj_.setdefault(e[0], []).append(i_); adj_.setdefault(e[1], []).append(i_)
    drop_ = set()
    for k_, es_ in adj_.items():
        if len(es_) != 1 or _ex_lines.distance(Point(nodes_add[k_])) <= 15: continue
        path_, prev_, cur_, ln_ = [], None, k_, 0.0
        while True:
            nxt_ = [i_ for i_ in adj_[cur_] if i_ not in path_]
            if len(nxt_) != 1: break
            i_ = nxt_[0]; e = edges_add[i_]; o_ = e[1] if e[0] == cur_ else e[0]
            path_.append(i_); ln_ += math.dist(nodes_add[cur_], nodes_add[o_]); cur_ = o_
            if len(adj_[cur_]) != 2: break
        end_deg = len(adj_[cur_])
        if (end_deg >= 3 and ln_ < PRUNE) or (end_deg == 1 and ln_ < 25):
            drop_.update(path_)
    if not drop_: break
    n_pruned += len(drop_)
    edges_add = [e for i_, e in enumerate(edges_add) if i_ not in drop_]
used_ = {x for e in edges_add for x in e[:2]}
nodes_add = {k: v for k, v in nodes_add.items() if k in used_}
print(f'修剪路口短头 / 碎线：去掉 {n_pruned} 段')

# 悬空端点接到现有滑行边
gdeg = {}
for e in edges_add:
    for x in e[:2]: gdeg[x] = gdeg.get(x, 0) + 1
joins = []
base_edges = [e for e in L['edges'] if e[3] != 'R']
for n_, dg in gdeg.items():
    if dg != 1: continue
    p = Point(nodes_add[n_])
    best = None
    for e in base_edges:
        seg = LineString([N0[e[0]], N0[e[1]]]); dd = seg.distance(p)
        if dd <= 15 and (best is None or dd < best[0]): best = (dd, e)
    if best: joins.append(dict(node=n_, edge=[best[1][0], best[1][1]]))
print(f'补进滑行网：节点 {len(nodes_add)}，边 {len(edges_add)}，接到现有滑行边 {len(joins)} 处')

# ---------- 5. 已有机位修正 ----------
over = dict(cfg.get('stand_fixes', {}).get('overrides', {}))
for name in cfg.get('lateral_fix', []):
    s = next(x for x in L['stands'] if x['name'] == name)
    C, d = chart_stand(name)
    P_ = np.array(s['p'])
    n = np.array([d[1], -d[0]])
    off = float(np.dot(P_ - C, n))            # 横向偏差（沿机头方向右侧为正）
    newp = P_ - n * off
    over.setdefault(name, {})['p'] = [round(newp[0], 2), round(newp[1], 2)]
    print(f'  {name} 横向平移 {off:+.1f} m')

out = dict(source=cfg['source'], hide_areas=[dict(kind=k, ring=[[round(x, 1), round(y, 1)] for x, y in g.exterior.coords]) for k, g in hide],
           pavement_extra=[poly_svg(add_pav)], guide_lines=guide_add, nodes=nodes_add,
           edges=edges_add, joins=joins, stands=stands_add, stand_overrides=over,
           remove_stands=cfg.get('stand_fixes', {}).get('remove', []))
json.dump(out, open(rel(cfg['out']), 'w'), ensure_ascii=False, separators=(',', ':'))
print('写出', rel(cfg['out']))

# ---------- 调试图（CHART_FILL_DEBUG=out.png）：灰 = 现有道面，红 = 补的道面，蓝 = 收进来的线，橙 = 现有滑行网，绿点 = 新机位 ----------
if os.environ.get('CHART_FILL_DEBUG'):
    from PIL import Image, ImageDraw
    bb = exist.union(add_pav).bounds; sc = 4000 / max(bb[2] - bb[0], bb[3] - bb[1])
    im = Image.new('RGB', (int((bb[2] - bb[0]) * sc) + 1, int((bb[3] - bb[1]) * sc) + 1), 'black'); dr = ImageDraw.Draw(im)
    P2 = lambda c: [((x - bb[0]) * sc, (y - bb[1]) * sc) for x, y in c]
    for g, col in ((exist, (90, 90, 90)), (add_pav, (200, 40, 40))):
        for pg in getattr(g, 'geoms', [g]):
            if pg.geom_type != 'Polygon': continue
            dr.polygon(P2(pg.exterior.coords), fill=col)
            for h in pg.interiors: dr.polygon(P2(h.coords), fill=(0, 0, 0))
    for e in L['edges']:
        dr.line(P2([N0[e[0]], N0[e[1]]]), fill=(255, 160, 0), width=2)
    for c in chains: dr.line(P2(c.coords), fill=(40, 60, 120), width=1)
    for c in sel: dr.line(P2(c.coords), fill=(80, 160, 255), width=3)
    for c in lead_only: dr.line(P2(c.coords), fill=(255, 0, 255), width=3)
    for s in stands_add:
        x, y = P2([s['p']])[0]; dr.ellipse([x - 6, y - 6, x + 6, y + 6], fill=(0, 230, 0)); dr.text((x + 8, y - 6), s['name'], fill=(255, 255, 255))
        cx_, cy_ = P2([new[s['name']]['C']])[0]; dr.ellipse([cx_ - 4, cy_ - 4, cx_ + 4, cy_ + 4], outline=(255, 255, 0))
    for s in L['stands']:
        x, y = P2([s['p']])[0]; dr.ellipse([x - 4, y - 4, x + 4, y + 4], fill=(0, 120, 255)); dr.text((x + 6, y - 6), s['name'], fill=(150, 200, 255))
    im.save(os.environ['CHART_FILL_DEBUG']); print('调试图', os.environ['CHART_FILL_DEBUG'], im.size)
