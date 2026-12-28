"""矢量航图 → 地面滑行网络（中线 + 机位引导线），几何直接取自航图，不拟合、不美化。

用法：chart_net.py config.json     （config 同 chart_georef.py，另需 georef 已生成）

输入层（config.styles）：
  centerline        滑行道中线（含交叉口圆角、脱离道圆弧）
  stand_line(_dash) 机位引导线（从中线分出的圆弧 + 直线到停止位置；_dash 为组合机位的 L/R 虚线）
  runway_lines / runways 的 fill_bbox 中线作为跑道中线
处理：
  1. 页面 pt → 本地米（georef 仿射）
  2. 端点吸附：一条线的端点离别的线 <= snap_m 时吸到最近点（CAD 出图端点常差零点几米）
  3. shapely 求交打断（noding），再按度数 != 2 的点合并成边
  4. 机位引导线：与中线网连通的组件才收；组件里离中线最远的端点 = 停止位置，末段方向 = 机头方向
     （文字也是用同样灰线描的，字形不与中线相连，自然被排除）
输出 web/<icao>/chart_net.json：nodes{id:{p}}, edges[{kind: taxiway|runway|stand, a, b, pts}], stands[{p, hdg, lead}], issues
  issues：悬空端点（度数 1 且不是机位停止点、不在跑道/图边上）、自交、过短边
"""
import json
import numpy as np, math, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from chart_common import runway_axis
from shapely.geometry import LineString, Point, MultiLineString
from shapely.ops import unary_union, linemerge, nearest_points

cfg = json.load(open(sys.argv[1]))
base = sys.argv[1].rsplit('/', 1)[0] + '/'
P = lambda f: f if f.startswith('/') else base + f
V = json.load(open(P(cfg['vectors'])))
G = json.load(open(P(cfg['out'])))
A = G['affine']
SNAP = cfg.get('snap_m', 1.0)
ap = lambda p: (A[0] * p[0] + A[1] * p[1] + A[2], A[3] * p[0] + A[4] * p[1] + A[5])

def style_paths(st):
    for p in V['paths']:
        if p['op'] != st['op'] or p['sc'] != st['sc'] or p['w'] != st['w']: continue
        if 'dash' in st and p['dash'] != st['dash']: continue
        if 'dash' not in st and p['dash']: continue
        yield p

def pick(st):
    out = []
    for p in style_paths(st):
        out += [regularize_anchored(s_) for s_ in p['subs']]
    return [LineString(s) for s in out if len(s) > 1 and LineString(s).length > 0.05]

# CAD 出图把坐标取整到固定网格（RCTP 0.12 pt ≈ 0.53 m），弧线折点因此抖动。
# 每段原始折线：在取整误差内是直线 → 两端点直线；是单段圆弧 → 用两端原坐标 + 拟合圆心按弦高重新取样；都不是 → 原样保留。
QTOL = cfg.get('quant_tol_m', 0.4)
# 锚点：任何所用样式里某段折线的端点。别的线把它当折点用时，规整在锚点处断开，保证共点关系不变。
ANCH = set()
for _k in ('centerline', 'centerline_alt', 'stand_line', 'stand_line_dash'):
    if _k in cfg['styles']:
        for _p in style_paths(cfg['styles'][_k]):
            for _s in _p['subs']:
                if len(_s) > 1: ANCH.add((round(_s[0][0], 2), round(_s[0][1], 2))); ANCH.add((round(_s[-1][0], 2), round(_s[-1][1], 2)))
def regularize_anchored(S):
    # S 是页面坐标折线：在页面坐标上判锚点（精确相等），在米制坐标上规整
    P = [ap(q) for q in S]
    if len(P) < 2: return P
    cut = [0] + [i for i in range(1, len(P) - 1) if (round(S[i][0], 2), round(S[i][1], 2)) in ANCH] + [len(P) - 1]
    out = []
    for a, b in zip(cut, cut[1:]):
        seg = regularize(P[a:b + 1])
        out += seg if not out else seg[1:]
    return out
reg_stat = {'line': 0, 'arc': 0, 'keep': 0}
def regularize(P):
    if len(P) < 3: return P
    a, b = P[0], P[-1]; L = math.dist(a, b)
    if L > 1e-6:
        off = max(abs((b[0] - a[0]) * (q[1] - a[1]) - (b[1] - a[1]) * (q[0] - a[0])) / L for q in P)
        if off <= QTOL: reg_stat['line'] += 1; return [a, b]
    X = np.array(P); A_ = np.c_[2 * X, np.ones(len(X))]; y_ = (X ** 2).sum(1)
    try: cx, cy, c0 = np.linalg.lstsq(A_, y_, rcond=None)[0]
    except Exception: reg_stat['keep'] += 1; return P
    R = math.sqrt(max(c0 + cx * cx + cy * cy, 0))
    res = np.abs(np.hypot(X[:, 0] - cx, X[:, 1] - cy) - R)
    ang = np.unwrap(np.arctan2(X[:, 1] - cy, X[:, 0] - cx)); dA = np.diff(ang)
    if R > 0 and res.max() <= QTOL and (np.all(dA > 0) or np.all(dA < 0)) and abs(ang[-1] - ang[0]) < math.pi * 1.01:
        r0, r1 = math.dist(a, (cx, cy)), math.dist(b, (cx, cy))
        # 按弦高取样（弦到真弧 <= sag_m）：既光滑，又让切点前一个点离切线约 4×sag，不会被求交网格吸成假交点
        sag = cfg.get('arc_sag_m', 0.05); th_max = 2 * math.acos(max(-1, 1 - sag / R)) if R > sag else math.pi / 4
        n = max(2, int(math.ceil(abs(ang[-1] - ang[0]) / th_max)))
        out = [a]
        for k in range(1, n):
            t = k / n; th = ang[0] + (ang[-1] - ang[0]) * t; r = r0 + (r1 - r0) * t   # 半径在两端原坐标间线性过渡，端点不动
            out.append((cx + r * math.cos(th), cy + r * math.sin(th)))
        reg_stat['arc'] += 1; return out + [b]
    reg_stat['keep'] += 1; return P

cl = pick(cfg['styles']['centerline']) + (pick(cfg['styles']['centerline_alt']) if 'centerline_alt' in cfg['styles'] else [])
rw = []
for r in cfg['runways'] + cfg.get('runway_lines', []):
    rw.append(LineString([ap(q) for q in runway_axis(V, r['fill_bbox'])]))
sl = pick(cfg['styles']['stand_line']) + pick(cfg['styles'].get('stand_line_dash', cfg['styles']['stand_line']))
print('regularize', reg_stat)

def snap_ends(lines, targets):
    """端点离 targets 中别的线 <= SNAP 时，把端点移到那条线上的最近点（只动端点，不动形状）。"""
    out = []
    T = unary_union(targets)
    for ln in lines:
        c = list(ln.coords)
        for idx in (0, -1):
            p = Point(c[idx])
            others = T.difference(ln.buffer(0.01)) if True else T
            if others.is_empty: continue
            d = others.distance(p)
            if 1e-6 < d <= SNAP:
                q = nearest_points(others, p)[0]; c[idx] = (q.x, q.y)
        out.append(LineString(c))
    return out

cl = snap_ends(cl, cl + rw)

def bridge_label_gaps(lines, others, G=None):
    """航图把滑行道名字压在中线上，线在字的位置断开。两个悬空端点方向相对、共线（横向偏差、夹角都很小）
    且距离 <= max_m 时用直线接上；不满足就不接，留给问题清单。"""
    G = G or cfg.get('label_gap')
    if not G: return lines, []
    U = linemerge(unary_union(lines)); segs = list(U.geoms) if hasattr(U, 'geoms') else [U]
    allU = unary_union(segs + others)
    ends = []
    for s in segs:
        c = list(s.coords)
        for idx, nb in ((0, 1), (-1, -2)):
            p = Point(c[idx])
            if allU.difference(s.buffer(0.05)).distance(p) < 0.05: continue   # 接在别的线上，不是悬空
            # 端点外指方向：取离端点 >= 3 m 的点
            back = s.interpolate(min(3.0, s.length) if idx == 0 else max(0, s.length - 3.0))
            d = (p.x - back.x, p.y - back.y); n = math.hypot(*d) or 1
            ends.append(dict(p=(p.x, p.y), d=(d[0] / n, d[1] / n), used=False))
    cand = []
    for i, a in enumerate(ends):
        for j in range(i + 1, len(ends)):
            b = ends[j]; v = (b['p'][0] - a['p'][0], b['p'][1] - a['p'][1]); L = math.hypot(*v)
            if L < 0.3 or L > G['max_m']: continue
            u = (v[0] / L, v[1] / L)
            ca = a['d'][0] * u[0] + a['d'][1] * u[1]; cb = -(b['d'][0] * u[0] + b['d'][1] * u[1])
            ang = math.degrees(math.acos(max(-1, min(1, min(ca, cb)))))
            off = max(abs(a['d'][0] * v[1] - a['d'][1] * v[0]), abs(b['d'][0] * v[1] - b['d'][1] * v[0]))
            if ang <= G['max_angle_deg'] and off <= G['max_offset_m']: cand.append((L, i, j))
    added = []
    for L, i, j in sorted(cand):
        if ends[i]['used'] or ends[j]['used']: continue
        ends[i]['used'] = ends[j]['used'] = True
        added.append(LineString([ends[i]['p'], ends[j]['p']]))
    return lines + added, added

cl, bridges = bridge_label_gaps(cl, rw)
print('label-gap bridges', len(bridges), 'max', round(max([b.length for b in bridges] or [0]), 1), 'm')
bridge_log = [dict(stage='centerline', kind='label_gap', at=[round(v, 2) for v in b.coords[0]], to=[round(v, 2) for v in b.coords[-1]], len=round(b.length, 2)) for b in bridges]
# 求交按 2 cm 网格做，避免浮点噪声拆出零长度小边
import shapely
noded = shapely.unary_union(cl + rw, grid_size=0.02)
merged = linemerge(noded)
segs = [s for s in (list(merged.geoms) if hasattr(merged, 'geoms') else [merged]) if s.length > 0]

# 清理：所有改动记进 fixes，便于逐条回看
#  - 悬空端点离跑道中线 <= ext_rwy_m：沿端点方向直线延到跑道中线（航图滑行道中线常停在跑道边几米处）
#  - 悬空端点离别的线 <= join_m：直线接到最近点
#  - 长度 < spur_m 的悬空小毛刺：删（重叠描边、圆角残段）
EXT_RWY, JOIN, SPUR = cfg.get('ext_rwy_m', 5.0), cfg.get('join_m', 1.5), cfg.get('spur_m', 8.0)
rwL = unary_union(rw)
fixes = []
def renode(lines):
    m = linemerge(shapely.unary_union(lines, grid_size=0.02))
    return [s for s in (list(m.geoms) if hasattr(m, 'geoms') else [m]) if s.length > 0]
def dangling_ends(segs):
    cnt = {}
    for s in segs:
        for q in (s.coords[0], s.coords[-1]): k = (round(q[0], 1), round(q[1], 1)); cnt[k] = cnt.get(k, 0) + 1
    out = []
    for s in segs:
        c = list(s.coords)
        for idx in (0, -1):
            if cnt[(round(c[idx][0], 1), round(c[idx][1], 1))] == 1:
                back = s.interpolate(min(3.0, s.length) if idx == 0 else max(0, s.length - 3.0))
                d = (c[idx][0] - back.x, c[idx][1] - back.y); n = math.hypot(*d) or 1
                out.append((s, c[idx], (d[0] / n, d[1] / n)))
    return out
def cleanup(segs, keep=(), stage='centerline'):
    for rnd in range(3):
        add = []; drop = set(); split_fix = []; snap_fix = []
        for s, p, d in dangling_ends(segs):
            P0 = Point(p)
            if any(math.dist(p, k) < 0.5 for k in keep): continue
            if rwL.distance(P0) <= EXT_RWY and rwL.distance(P0) > 0.02:
                ray = LineString([p, (p[0] + d[0] * (EXT_RWY + 2), p[1] + d[1] * (EXT_RWY + 2))])
                x = ray.intersection(rwL)
                q = (x.x, x.y) if x.geom_type == 'Point' else nearest_points(rwL, P0)[0].coords[0]
                add.append(LineString([p, q])); fixes.append(dict(stage=stage, kind='extend_to_runway', at=[round(v, 2) for v in p], len=round(math.dist(p, q), 2))); continue
            others = unary_union([o for o in segs if o is not s])
            dd = others.distance(P0)
            if 1e-9 < dd <= JOIN:
                # 端点投到最近那条线上，并在那条线上插入同一个顶点：保证求交一定在这里建节点（零点几厘米的偏差网格吸不上）
                o = min((o for o in segs if o is not s), key=lambda o: o.distance(P0))
                t = o.project(P0); q = o.interpolate(t).coords[0]
                oc = list(o.coords); acc = 0
                for k in range(1, len(oc)):
                    sl_ = math.dist(oc[k - 1], oc[k])
                    if acc + sl_ >= t: oc.insert(k, q); break
                    acc += sl_
                split_fix.append((o, LineString(oc)))
                add.append(LineString([p, q])) if dd > 0.02 else None
                if dd <= 0.02: snap_fix.append((s, p, q))
                fixes.append(dict(stage=stage, kind='join', at=[round(v, 2) for v in p], len=round(dd, 3))); continue
            if JOIN < dd <= cfg.get('merge_m', 3.0):
                # 小角度并线（航图上两条中线渐近并到一起）：沿端点方向往前 ~8 倍间距处落到对方线上，避免垂直折角
                q0 = nearest_points(others, P0)[0]
                t = (q0.x - p[0], q0.y - p[1]); ang = abs(math.degrees(math.asin(max(-1, min(1, (d[0] * t[1] - d[1] * t[0]) / (math.hypot(*t) or 1))))))
                ahead = Point(p[0] + d[0] * 8 * dd, p[1] + d[1] * 8 * dd)
                q = nearest_points(others, ahead)[0].coords[0]
                if math.dist(q, p) < 12 * dd and abs(d[0] * (q[0] - p[0]) + d[1] * (q[1] - p[1])) > 4 * dd:
                    add.append(LineString([p, q])); fixes.append(dict(stage=stage, kind='merge', at=[round(v, 2) for v in p], len=round(math.dist(p, q), 2), gap=round(dd, 2))); continue
            if s.length < SPUR and dd <= 0.02 or s.length < SPUR and rnd > 0:
                drop.add(id(s)); fixes.append(dict(stage=stage, kind='drop_spur', at=[round(v, 2) for v in p], len=round(s.length, 2)))
        if not add and not drop and not split_fix: break
        rep = {id(o): n for o, n in split_fix}
        for sg, p, q in snap_fix:
            c = list(rep.get(id(sg), sg).coords)
            if math.dist(c[0], p) < 1e-6: c[0] = q
            else: c[-1] = q
            rep[id(sg)] = LineString(c)
        segs = renode([rep.get(id(s), s) for s in segs if id(s) not in drop] + add)
    return segs
segs = cleanup(segs)
# 航图把上跑道的引导线一直画到跑道上，和跑道中线并行、相距 1 m 左右：整段都在跑道中线 runway_overlap_m 内的非跑道段由跑道边代替，删掉
RWO = cfg.get('runway_overlap_m', 2.0)
def on_runway_dup(sg):
    if sg.length < 3: return False
    if any(sg.equals(r) for r in rw): return False
    n = max(2, int(sg.length / 2))
    return all(rwL.distance(sg.interpolate(k / n, normalized=True)) <= RWO for k in range(n + 1)) and not rwL.buffer(0.05).contains(sg)
dup = [sg for sg in segs if on_runway_dup(sg)]
for sg in dup: fixes.append(dict(stage='centerline', kind='drop_on_runway', at=[round(v, 2) for v in sg.coords[0]], len=round(sg.length, 2)))
if dup:
    segs = cleanup(renode([sg for sg in segs if sg not in dup]))
print('drop_on_runway', len(dup), [round(sg.length, 1) for sg in dup])
import collections as _c
print('fixes', _c.Counter(f['kind'] for f in fixes), 'max extend', max([f['len'] for f in fixes if f['kind'] == 'extend_to_runway'] or [0]))

# 机位引导线：先自吸附、合并，按共享端点分组；与中线网相连的组才是引导线（字形、符号不与中线相连）
net = unary_union(segs)
sl_dash = pick(cfg['styles']['stand_line_dash']) if 'stand_line_dash' in cfg['styles'] else []
sl = snap_ends(sl, sl + cl)
# 端点聚并：引导线端点彼此 <= end_merge_m 的并到同一点（CAD 出图时同一点画断，分叉处两弧与直线起点差零点几米）
def merge_endpoints(lines, tol):
    pts = [(i, idx, lines[i].coords[idx]) for i in range(len(lines)) if not lines[i].is_ring for idx in (0, -1)]   # 闭合圈（L/R 圈）不参与
    par = list(range(len(pts)))
    def f(a):
        while par[a] != a: par[a] = par[par[a]]; a = par[a]
        return a
    for a in range(len(pts)):
        for b in range(a + 1, len(pts)):
            if math.dist(pts[a][2], pts[b][2]) <= tol: par[f(a)] = f(b)
    cl_ = {}
    for a in range(len(pts)): cl_.setdefault(f(a), []).append(a)
    newc = [list(l.coords) for l in lines]
    for mem in cl_.values():
        if len(mem) < 2: continue
        cx = sum(pts[a][2][0] for a in mem) / len(mem); cy = sum(pts[a][2][1] for a in mem) / len(mem)
        for a in mem: newc[pts[a][0]][pts[a][1]] = (cx, cy)
    return [LineString(c) for c in newc if LineString(c).length > 0]
sl = merge_endpoints(sl, cfg.get('end_merge_m', 0.6))
# 引导线穿过机坪边界虚线等处，航图会断开一小截：同样只接方向一致、共线的缺口
sl, sl_br = bridge_label_gaps(sl, cl, cfg.get('stand_gap', dict(max_m=15, max_offset_m=0.6, max_angle_deg=5)))
print('stand-line gap bridges', len(sl_br), 'max', round(max([b.length for b in sl_br] or [0]), 1), 'm')
dashU = unary_union(sl_dash) if sl_dash else None
slU = linemerge(unary_union(sl))
comps = list(slU.geoms) if hasattr(slU, 'geoms') else [slU]
groups = []
for c in comps:
    hit = [g for g in groups if any(c.distance(o) < 0.05 for o in g)]
    ng = [c] + [o for g in hit for o in g]
    groups = [g for g in groups if g not in hit] + [ng]
stands = []; issues = []; lead_lines = []
for g in groups:
    U = unary_union(g)
    if U.distance(net) > SNAP or U.length < cfg.get('min_lead_m', 15): continue
    lead_lines += [o for o in g if not o.is_ring]
    # 每个离中线 > 10 m 的自由端都是一个停止点（相邻机位共用分叉时一组里有多个）
    for ln in g:
        if ln.is_ring: continue
        for idx in (0, -1):
            p = ln.coords[idx]
            # 只数非闭合线：组合机位虚线的末端贴着 L/R 圆圈，圆圈不算连接
            if sum(Point(p).distance(o) < 0.05 for o in g if not o.is_ring) != 1 or Point(p).distance(net) < 10: continue
            back = ln.interpolate(min(3.0, ln.length) if idx == 0 else max(0, ln.length - 3.0))
            hdg = (math.degrees(math.atan2(p[0] - back.x, -(p[1] - back.y))) + 360) % 360   # 机头朝向（y 向南 → 真航向）
            mars = bool(dashU is not None and dashU.distance(Point(p)) < cfg.get('end_merge_m', 0.6) + 0.1)
            stands.append(dict(p=[round(p[0], 2), round(p[1], 2)], hdg=round(hdg, 1), mars=mars, _ln=ln))

# 机位命名：航图上的机位号文字（config.stand_label_re），按距离贪心一一配对；组合机位的虚线停止点取最近的 L/R 字
import re as _re
lab = [dict(t=t['t'], m=ap((t['x'], t['y']))) for t in V.get('texts', []) if _re.fullmatch(cfg.get('stand_label_re', r'^$'), t['t'])]
lr = [dict(t=t['t'], m=ap((t['x'], t['y']))) for t in V.get('texts', []) if t['t'] in ('L', 'R')]
pairs = sorted((math.dist(st['p'], l['m']), i, j) for i, st in enumerate(stands) if not st['mars'] for j, l in enumerate(lab))
used_s, used_l = set(), set()
for d, i, j in pairs:
    if i in used_s or j in used_l or d > cfg.get('stand_label_max_m', 80): continue
    stands[i]['name'] = lab[j]['t']; stands[i]['label_d'] = round(d, 1); used_s.add(i); used_l.add(j)
for st in stands:
    if not st['mars']: continue
    host = min((o for o in stands if not o['mars'] and 'name' in o), key=lambda o: math.dist(o['p'], st['p']), default=None)
    side = min(lr, key=lambda l: math.dist(l['m'], st['p']), default=None)
    if host and side and math.dist(side['m'], st['p']) < 25: st['name'] = host['name'] + side['t']
# 组合机位：同一主机位下两条虚线一左一右，一条读到了 L/R 字、另一条没读到（字形是轮廓）时取另一侧，并注明来源
for st in stands:
    if not st['mars'] or 'name' in st: continue
    host = min((o for o in stands if not o['mars'] and 'name' in o), key=lambda o: math.dist(o['p'], st['p']), default=None)
    if not host or math.dist(host['p'], st['p']) > 60: continue
    sib = [o for o in stands if o is not st and o['mars'] and o.get('name', '').startswith(host['name']) and len(o['name']) == len(host['name']) + 1]
    if len(sib) == 1:
        st['name'] = host['name'] + ('L' if sib[0]['name'][-1] == 'R' else 'R'); st['name_from'] = 'pair'
# 旁边没有机位号的分支（滑行道尽头的弧线残段、维修坪引入线）不当机位：去掉该分支，记入问题清单
for st in stands:
    if 'name' not in st:
        issues.append(dict(kind='stand_branch_unlabeled', at=st['p'], len=round(st['_ln'].length, 1)))
        lead_lines = [o for o in lead_lines if o is not st['_ln']]
stands = [dict((k, v) for k, v in st.items() if k != '_ln') for st in stands if 'name' in st]
for j, l in enumerate(lab):
    if j not in used_l: issues.append(dict(kind='label_without_stand', name=l['t'], at=[round(v, 1) for v in l['m']]))

# 引导线并入网络一起求交建边（仿真要能从滑行道开进机位）
standU = unary_union(lead_lines).buffer(0.05) if lead_lines else None
# 同时被滑行中线和机位线盖住的段（下面按拓扑再判）：机位弧线与滑行线相切，尾部几米贴着中线
taxiU = unary_union(segs).buffer(0.05)
segs = cleanup(renode(segs + lead_lines), keep=[tuple(st['p']) for st in stands], stage='stand')

# 节点：端点先按 key 归并，再把长度 < CONTRACT 的边两端并成一个节点（CAD 端点差几厘米到几十厘米）
CONTRACT = cfg.get('contract_m', 0.5)
key = lambda p: (round(p[0], 2), round(p[1], 2))
par = {}
def find(k):
    while par.setdefault(k, k) != k: par[k] = par[par[k]]; k = par[k]
    return k
for s in segs:
    if s.length < CONTRACT: par[find(key(s.coords[0]))] = find(key(s.coords[-1]))
nodes = {}
def nid(p):
    k = find(key(p))
    if k not in nodes: nodes[k] = dict(id=len(nodes), p=[k[0], k[1]], deg=0)
    return nodes[k]
rwU = unary_union(rw).buffer(0.3)
edges = []
for s in segs:
    if s.length < CONTRACT: continue
    c = list(s.coords); a, b = nid(c[0]), nid(c[-1])
    if a is b and s.length < cfg.get('loop_min_m', 5.0):
        # 收缩后两端落到同一节点的小圈：是相切处几条弧挤在一起留下的碎段，不是真的环路
        fixes.append(dict(stage='nodes', kind='drop_tiny_loop', at=[round(v, 2) for v in c[0]], len=round(s.length, 2))); continue
    a['deg'] += 1; b['deg'] += 1
    c[0], c[-1] = a['p'], b['p']
    kind = 'runway' if rwU.contains(s) else ('stand' if standU is not None and standU.contains(s) else 'taxiway')
    both = kind == 'stand' and taxiU.contains(s)
    edges.append(dict(kind=kind, a=a['id'], b=b['id'], len=round(s.length, 1), pts=[[round(x, 2), round(y, 2)] for x, y in c], _both=both))
# 机位线与滑行中线重合的段：两端都接着滑行边（夹在滑行线中间的相切段）才改算滑行边，否则滑行线在这里断开（RCTP C5–C8 那段 Q 线成了孤岛）；
# 只有一端接滑行边的是 Y 形分叉弧（航图有时用中线线型画），仍算机位边，否则路由图里分叉只剩一个方向，推出后要原地掉头（RCTP D8）
while True:
    tx = {}
    for e in edges:
        if e['kind'] != 'stand': tx[e['a']] = tx.get(e['a'], 0) + 1; tx[e['b']] = tx.get(e['b'], 0) + 1
    flip = [e for e in edges if e['kind'] == 'stand' and e['_both'] and tx.get(e['a']) and tx.get(e['b'])]
    if not flip: break
    for e in flip: e['kind'] = 'taxiway'; fixes.append(dict(stage='nodes', kind='stand_overlap_to_taxi', at=e['pts'][0], len=e['len']))
for e in edges: e.pop('_both')
# 滑行网络的死胡同段、末端只接机位线：航图用中线线型画的机位引入弧（RCTP D8 的 Y 形分叉一支）。算机位边，
# 让两支分叉都进引导线；否则分叉在路由图里只剩一个方向，推出后要开上这支弧再原地掉头。只处理这一段，不连环往回吃（服务道会被整条吃掉）
tx, sd = {}, {}
for e in edges:
    d_ = tx if e['kind'] == 'taxiway' else sd if e['kind'] == 'stand' else None
    if d_ is not None: d_[e['a']] = d_.get(e['a'], 0) + 1; d_[e['b']] = d_.get(e['b'], 0) + 1
for e in edges:
    if e['kind'] == 'taxiway' and e['len'] <= cfg.get('lead_spur_max_m', 60) and any(tx.get(x) == 1 and sd.get(x) for x in (e['a'], e['b'])):
        e['kind'] = 'stand'; fixes.append(dict(stage='nodes', kind='taxi_spur_to_lead', at=e['pts'][0], len=e['len']))

# 孤立的引导线残段（去掉无号分支后留下的分叉弧）：末端不是机位停止点的 stand 边逐层剪掉
stop_ids = {n['id'] for n in nodes.values() if any(math.dist(n['p'], st['p']) < 0.5 for st in stands)}
while True:
    deg = {}
    for e in edges: deg[e['a']] = deg.get(e['a'], 0) + 1; deg[e['b']] = deg.get(e['b'], 0) + 1
    cut = [e for e in edges if e['kind'] == 'stand' and ((deg[e['a']] == 1 and e['a'] not in stop_ids) or (deg[e['b']] == 1 and e['b'] not in stop_ids))]
    if not cut: break
    for e in cut: fixes.append(dict(stage='stand', kind='drop_orphan_lead', at=e['pts'][0], len=e['len']))
    edges = [e for e in edges if e not in cut]
deg = {}
for e in edges: deg[e['a']] = deg.get(e['a'], 0) + 1; deg[e['b']] = deg.get(e['b'], 0) + 1
for n in nodes.values(): n['deg'] = deg.get(n['id'], 0)
nodes = {k: n for k, n in nodes.items() if n['deg'] > 0}
# 问题：悬空端点
for k, n in nodes.items():
    if n['deg'] == 1 and not rwU.contains(Point(n['p'])) and not any(math.dist(n['p'], st['p']) < 0.1 for st in stands):
        issues.append(dict(kind='dangling', at=n['p']))
for e in edges:
    if e['len'] < 0.5: issues.append(dict(kind='short_edge', at=e['pts'][0], len=e['len']))
out = dict(icao=cfg['icao'], source=V['source'], georef_residual_note='见 georef.json points',
           nodes={str(n['id']): dict(p=n['p'], deg=n['deg']) for n in nodes.values()}, edges=edges, stands=stands, issues=issues, fixes=bridge_log + fixes)
json.dump(out, open(P(cfg['net_out']), 'w'))
import collections
print('nodes', len(nodes), 'edges', collections.Counter(e['kind'] for e in edges), 'total km', round(sum(e['len'] for e in edges) / 1000, 1),
      'stands', len(stands), 'issues', collections.Counter(i['kind'] for i in issues))
