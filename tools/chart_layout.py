"""航图网络（chart_net.py 输出）→ 模拟器布局格式（与 build_layout.py 的 layout_<ICAO>.json 同结构）。

用法：chart_layout.py charts/<ICAO>.json

- 滑行道 / 跑道边：折线逐段拆成「节点—直线段」，跑道边 cls='R'、name=跑道名；滑行边 cls 取配置 taxi_cls（航图不标滑行道等级）。
- 机位引入线：不进路由网络，写进 guide_lines（type 1 实线），由 sim.js 和 X-Plane 数据一样从机位往回追。
- 机位：名字、机头朝向来自航图；停止点用 AIP AD 2.8 官方坐标（投到引入线上）；等级按相邻机位横向间距推（可用翼展 = 间距 − 净距）；用途按配置的正则（AIP 机坪划分）。
- 跑道：配置里的 AIP AD 2.12 跑道头 / 道面端点坐标。
- 道面：chart_pavement.py 生成（航图海岛 / 建筑 / 跑道 + 卫星图判外缘），读 config.pavement_out；source='chart' 告诉页面不要对网络做圆角美化。
"""
import json, math, os, re, sys
from collections import defaultdict

cfg_path = sys.argv[1]
cfg = json.load(open(cfg_path))
base = os.path.dirname(os.path.abspath(cfg_path))
rel = lambda p: os.path.join(base, p)
N = json.load(open(rel(cfg['net_out'])))
G = json.load(open(rel(cfg['out'])))
lat0, lon0 = G['origin']
K = math.cos(math.radians(lat0)) * 111320


def dms(s):
    """'250422.42N 1211257.55E' → 本地米制 (x, y)，y 向南为正（与 layout 一致）。"""
    la, lo = s.split()
    lat = int(la[0:2]) + int(la[2:4]) / 60 + float(la[4:-1]) / 3600
    lon = int(lo[0:3]) + int(lo[3:5]) / 60 + float(lo[5:-1]) / 3600
    if la[-1] == 'S': lat = -lat
    if lo[-1] == 'W': lon = -lon
    return ((lon - lon0) * K, -(lat - lat0) * 110540)


hdg = lambda a, b: (math.degrees(math.atan2(b[0] - a[0], -(b[1] - a[1]))) + 360) % 360

# ---------- 跑道（AIP AD 2.12）----------
runways = []
for r in cfg['runways_aip']:
    e0, e1 = r['ends']
    s0, s1 = dms(e1['rwy_end']), dms(e0['rwy_end'])   # 05L 这头的道面起点 = 对头 23R 的「跑道末端」
    t0, t1 = dms(e0['thr']), dms(e1['thr'])
    runways.append(dict(name=r['name'], width=r['width'], length=round(math.dist(s0, s1)), ends=[
        dict(ident=e0['ident'], x=round(s0[0], 2), y=round(s0[1], 2), hdg=round(hdg(s0, s1), 1), displaced=round(math.dist(s0, t0), 1)),
        dict(ident=e1['ident'], x=round(s1[0], 2), y=round(s1[1], 2), hdg=round(hdg(s1, s0), 1), displaced=round(math.dist(s1, t1), 1))]))


def rwy_name(pts):
    """跑道边归属：离哪条跑道中心线近就算哪条。"""
    best = None
    for r in runways:
        a, b = (r['ends'][0]['x'], r['ends'][0]['y']), (r['ends'][1]['x'], r['ends'][1]['y'])
        vx, vy = b[0] - a[0], b[1] - a[1]; L2 = vx * vx + vy * vy
        d = 0
        for p in pts:
            t = max(0, min(1, ((p[0] - a[0]) * vx + (p[1] - a[1]) * vy) / L2))
            d = max(d, math.hypot(p[0] - a[0] - t * vx, p[1] - a[1] - t * vy))
        if not best or d < best[0]: best = (d, r['name'])
    return best[1]


# ---------- 路由网络 ----------
nodes, key2id = {}, {}
def nid(p):
    k = (round(p[0], 2), round(p[1], 2))
    if k not in key2id:
        key2id[k] = str(len(key2id)); nodes[key2id[k]] = [k[0], k[1]]
    return key2id[k]

edges, guide, net_lines = [], [], []
TAXI_CLS = cfg.get('taxi_cls', 'F')
SIMP = cfg.get('route_simplify_m', 0.5)   # 路由图用的折线按此容差抽稀（sim.js 只认直线段，节点越多寻路越慢）；显示用原分辨率 net_lines
def simplify(pts, tol):
    # Douglas–Peucker，端点不动
    if len(pts) < 3: return pts
    a, b = pts[0], pts[-1]; L_ = math.dist(a, b) or 1e-9
    dmax, imax = -1, 0
    for i in range(1, len(pts) - 1):
        q = pts[i]; d = abs((b[0] - a[0]) * (a[1] - q[1]) - (a[0] - q[0]) * (b[1] - a[1])) / L_
        if d > dmax: dmax, imax = d, i
    if dmax <= tol: return [a, b]
    return simplify(pts[:imax + 1], tol)[:-1] + simplify(pts[imax:], tol)
for e in N['edges']:
    pts = e['pts']
    if e['kind'] == 'stand':
        guide.append(dict(type=1, closed=False, pts=pts)); continue
    net_lines.append(dict(kind=e['kind'], pts=pts))
    cls, name = ('R', rwy_name(pts)) if e['kind'] == 'runway' else (TAXI_CLS, '')
    ids = [nid(p) for p in simplify(pts, SIMP)]
    for a, b in zip(ids, ids[1:]):
        if a != b: edges.append([a, b, False, cls, name])

# 挂在跑道节点上的极短滑行边（清理时「补到跑道」的 1–2 m 小段，几条弧线先汇成一点再由它接上跑道）收缩进跑道节点：
# sim.js 按进出跑道那条边的方向判顺逆向，短边把弧线的真实来向藏起来，飞机会从反向弧开上跑道再原地掉头（RCTP 05R 端 S2）
RMIN = cfg.get('runway_stub_contract_m', 2.0)
rwy_nodes = {x for e in edges if e[3] == 'R' for x in e[:2]}
alias = {}
for a, b, _, cls, _ in edges:
    if cls == 'R' or math.dist(nodes[a], nodes[b]) >= RMIN: continue
    if b in rwy_nodes and a not in rwy_nodes: alias[a] = b
    elif a in rwy_nodes and b not in rwy_nodes: alias[b] = a
if alias:
    edges = [[alias.get(a, a), alias.get(b, b), *rest] for a, b, *rest in edges]
    edges = [e for e in edges if e[0] != e[1]]
    seen = set(); uniq = []
    for e in edges:
        k = (min(e[0], e[1]), max(e[0], e[1]), e[3])
        if k not in seen: seen.add(k); uniq.append(e)
    edges = uniq
    for k in alias: nodes.pop(k, None)
print('runway stub contracted', len(alias))

# 显示用 net_lines 做同样的处理：滑行线末端落在跑道中线上、最后 ≤ RMIN_DRAW 米是折过去的小段（清理时补到跑道的那 1–2 m），
# 画出来是线头上的小钩子（12/22 用户截图 23L 一侧）。把小段去掉，线停在折点上（离中线 1 m 左右，看不出断开）
RMIN_DRAW = cfg.get('runway_stub_draw_m', 2.5)
rwy_pts = [nodes[x] for x in rwy_nodes if x in nodes]
def turn(a, b, c):
    h1 = math.atan2(b[1] - a[1], b[0] - a[0]); h2 = math.atan2(c[1] - b[1], c[0] - b[0])
    return abs((math.degrees(h2 - h1) + 540) % 360 - 180)
def trim_stub(pts):
    if len(pts) < 3 or not any(math.dist(pts[-1], q) < 0.05 for q in rwy_pts): return pts, 0
    acc, cut = 0.0, None
    for k in range(len(pts) - 2, 0, -1):
        acc += math.dist(pts[k], pts[k + 1])
        if acc > RMIN_DRAW: break
        if turn(pts[k - 1], pts[k], pts[k + 1]) > 30: cut = k
    return (pts[:cut + 1], 1) if cut else (pts, 0)
# 折返尖刺：端点吸附时线头被吸到路口点，而原线头已越过路口 1 m 左右，于是线先倒退一小段再掉头（≥ 150° 折返、一侧 ≤ 2 m）。
# 路口点在线的延长线上，删掉尖刺顶点线仍接在路口（12/22 用户截图：等待线旁滑行线上的小缺口）
def drop_spikes(pts):
    k, n = 1, 0
    while k < len(pts) - 1:
        if turn(pts[k - 1], pts[k], pts[k + 1]) >= 150 and min(math.dist(pts[k - 1], pts[k]), math.dist(pts[k], pts[k + 1])) <= 2.0:
            pts = pts[:k] + pts[k + 1:]; n += 1; k = max(1, k - 1)
        else:
            k += 1
    return pts, n
# 线头小钩：航图 CAD 线在路口处横向错开约 1 m，吸附后线头多出一段 ≤ 1.5 m、折角 ≥ 60° 的小钩（画出来是台阶）。
# 去掉紧挨线头的那个折点，线直接连到路口点：长段只偏 1°–2°，看不出来；只动线头，不碰中间真实的转角
def drop_end_hooks(pts):
    n = 0
    for _ in (0, 1):
        if len(pts) >= 3:
            a, b, c = pts[0], pts[1], pts[2]
            s1, s2 = math.dist(a, b), math.dist(b, c)
            if turn(a, b, c) >= 60 and min(s1, s2) <= 1.5 and max(s1, s2) >= 5 * min(s1, s2):
                pts = [a] + pts[2:]; n += 1
        pts = pts[::-1]
    return pts, n
n_spike = n_hook = 0
for l in net_lines:
    l['pts'], c = drop_spikes(l['pts']); n_spike += c
    l['pts'], c = drop_end_hooks(l['pts']); n_hook += c
print('net_lines spikes dropped', n_spike, 'end hooks dropped', n_hook)
n_trim = 0
for l in net_lines:
    if l['kind'] == 'runway': continue
    for _ in (0, 1):
        l['pts'], c = trim_stub(l['pts']); n_trim += c
        l['pts'] = l['pts'][::-1]
print('net_lines runway stub trimmed', n_trim)

# 坐标量化锯齿：航图 PDF 坐标按 0.12 pt 取整（本图 1 pt ≈ 4.4 m，即 0.53 m 一格），斜线和弧线被量化成 ±0.26 m 的台阶，
# 放大后是一串 ±27° 的小锯齿（12/22 自查）。在真实拐角（> QZ_CORNER）处断开，各段按弧长 0.25 m 重采样后做高斯平滑
# （σ = QZ_SIGMA，两端奇对称延拓：端点和端点切向不变、直线保持笔直），再按 0.03 m 抽稀。半径 10 m 的弧向内只收 σ²/2R ≈ 0.07 m
QZ_SIGMA, QZ_CORNER = cfg.get('quantize_smooth_sigma_m', 1.2), cfg.get('quantize_corner_deg', 60)
def _resample(pts, step):
    L = [0.0]
    for a, b in zip(pts, pts[1:]): L.append(L[-1] + math.dist(a, b))
    n = max(2, int(round(L[-1] / step)) + 1); out, j = [], 0
    for i in range(n):
        t = L[-1] * i / (n - 1)
        while j < len(pts) - 2 and L[j + 1] < t: j += 1
        l = (L[j + 1] - L[j]) or 1e-9; f = min(1, max(0, (t - L[j]) / l))
        out.append([pts[j][0] + (pts[j + 1][0] - pts[j][0]) * f, pts[j][1] + (pts[j + 1][1] - pts[j][1]) * f])
    return out, L[-1]
# 航图把一段弧拆成几截画（中间常夹一段几米长的直线），每截端点又各自量化：σ = 1.2 m 抹不平，接缝处是 0.5 m 的凹坑和 5°–10° 的折角
# （12/25 用户截图：RCTP 引入线分叉的弧中段发直、有凹痕）。所以 σ 逐级加大（×1.5，上限 QZ_FAIR_MAX），
# 取离原折线（双向）不超过 QZ_FAIR_TOL 的最大一级：只在一格量化误差之内取最顺的曲线，不改形状。
QZ_FAIR_TOL, QZ_FAIR_MAX = cfg.get('quantize_fair_tol_m', 0.6), cfg.get('quantize_fair_sigma_max_m', 6.0)
def _pl_dist(p, pl):
    best = 1e18
    for a, b in zip(pl, pl[1:]):
        dx, dy = b[0] - a[0], b[1] - a[1]; l2 = dx * dx + dy * dy
        t = 0 if l2 == 0 else max(0, min(1, ((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / l2))
        best = min(best, (p[0] - a[0] - dx * t) ** 2 + (p[1] - a[1] - dy * t) ** 2)
    return math.sqrt(best)
def _gauss(q, sig, step):
    r = int(3 * sig / step); w = [math.exp(-0.5 * (k * step / sig) ** 2) for k in range(-r, r + 1)]; ws = sum(w)
    n = len(q); P0, P1 = q[0], q[-1]
    def at(i):
        if i < 0: m = q[min(n - 1, -i)]; return (2 * P0[0] - m[0], 2 * P0[1] - m[1])
        if i >= n: m = q[max(0, 2 * (n - 1) - i)]; return (2 * P1[0] - m[0], 2 * P1[1] - m[1])
        return q[i]
    out = []
    for i in range(n):
        x = y = 0.0
        for k in range(-r, r + 1):
            v = at(i + k); x += w[k + r] * v[0]; y += w[k + r] * v[1]
        out.append([x / ws, y / ws])
    out[0], out[-1] = list(P0), list(P1)
    return simplify(out, 0.01)   # 0.03 m 时 R 25 m 的弧每 2.4 m 一个折点、折角 5.7°，放大能看出折面
def _smooth_piece(pts):
    if len(pts) < 3: return pts
    step = 0.25
    q, tot = _resample(pts, step)
    sig = min(QZ_SIGMA, tot / 4)
    if sig < 0.3: return pts
    best = _gauss(q, sig, step)
    s2 = sig * 1.5
    while s2 <= min(QZ_FAIR_MAX, tot / 4):
        cand = _gauss(q, s2, step)
        if max(max(_pl_dist(v, cand) for v in pts), max(_pl_dist(v, pts) for v in cand)) > QZ_FAIR_TOL: break
        best, s2 = cand, s2 * 1.5
    return [[round(a, 2), round(b, 2)] for a, b in best]
def smooth_quant(pts):
    pts = dedup(pts)
    if len(pts) < 3: return pts
    cuts = [0] + [k for k in range(1, len(pts) - 1) if turn(pts[k - 1], pts[k], pts[k + 1]) > QZ_CORNER] + [len(pts) - 1]
    out = []
    for a, b in zip(cuts, cuts[1:]):
        seg = _smooth_piece(pts[a:b + 1])
        out.extend(seg if not out else seg[1:])
    return out
def dedup(pts):
    out = [pts[0]]
    for q in pts[1:]:
        if math.dist(q, out[-1]) > 0.05: out.append(q)
    return out
for l in net_lines:
    if l['kind'] != 'runway': l['pts'] = smooth_quant(l['pts'])
print('net_lines quantization smoothed')

# 路口切线不连续：航图里直线与从它分出的弧线在路口相接，但弧线起始切向与直线差 2°–5°（制图时贝塞尔控制点没对齐），
# 画出来是路口处一个小折角（12/22 用户截图：等待线后面的分叉）。实地漆线是切向连续的。
# 处理：路口处一条线是直的（主干），另一条与主干延长方向差 < TAN_MAX，把后者开头 TAN_LEN 米按
# δ(s) = −s·tanΔ·(1 − s/Lb)² 横向弯过去：δ(0)=0、δ'(0) 抵消 Δ、δ(Lb)=δ'(Lb)=0，最大横移 ≈ 0.15·Lb·tanΔ（15 m、4° 约 0.15 m）
TAN_MAX, TAN_LEN = cfg.get('junction_tangent_max_deg', 10), cfg.get('junction_tangent_blend_m', 15)
def dedup(pts):
    out = [pts[0]]
    for q in pts[1:]:
        if math.dist(q, out[-1]) > 0.05: out.append(q)
    return out
def head_dir(pts, L):
    # 从线头沿线 L 米处的点相对线头的方向（单位向量）
    acc = 0
    for a, b in zip(pts, pts[1:]):
        acc += math.dist(a, b)
        if acc >= L: break
    q = b; d = math.dist(pts[0], q) or 1e-9
    return ((q[0] - pts[0][0]) / d, (q[1] - pts[0][1]) / d)
def straight_head(pts, L=20, tol=0.15):
    if L <= 0: return True
    # 线头 L 米内是不是直的：各点离「线头 → L 米处」连线 ≤ tol
    # 取线头起 L 米内的点，末点按弧长插值（长直段只有两个端点）
    acc, seg = 0, [pts[0]]
    for a, b in zip(pts, pts[1:]):
        l = math.dist(a, b)
        if acc + l >= L:
            t = (L - acc) / l; seg.append([a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t]); acc = L; break
        acc += l; seg.append(b)
    if acc < L * 0.6: return False
    a, b = seg[0], seg[-1]; Lb = math.dist(a, b) or 1e-9
    return all(abs((b[0] - a[0]) * (a[1] - q[1]) - (a[0] - q[0]) * (b[1] - a[1])) / Lb <= tol for q in seg[1:-1])
def blend_head(pts, want):
    # 把 pts 开头 Lb 米弯到起始切向 = want
    Lb = min(TAN_LEN, 0.4 * sum(math.dist(a, b) for a, b in zip(pts, pts[1:])))
    d0 = head_dir(pts, min(3.0, Lb))
    ang = math.atan2(d0[0] * want[1] - d0[1] * want[0], d0[0] * want[0] + d0[1] * want[1])
    # 开头 Lb 米按 1 m 重采样，之后的点原样保留
    dense, acc, k = [list(pts[0])], 0.0, 1
    while k < len(pts):
        a, b = pts[k - 1], pts[k]; l = math.dist(a, b)
        if acc >= Lb: dense.extend(pts[k:]); break
        m = max(1, math.ceil(min(l, Lb - acc)))
        for i in range(1, m + 1):
            t = min(1.0, i / m * min(l, Lb - acc) / l)
            dense.append([a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t])
        if t < 1: dense.append(list(b))
        acc += l; k += 1
    # 横移方向：主干方向的法向（以 want 为 x 轴，绕线头旋转 ang）
    n = (-want[1], want[0])
    out, acc = [dense[0]], 0
    for a, b in zip(dense, dense[1:]):
        acc += math.dist(a, b)
        if acc < Lb:
            dlt = acc * math.tan(ang) * (1 - acc / Lb) ** 2
            out.append([round(b[0] + n[0] * dlt, 2), round(b[1] + n[1] * dlt, 2)])
        else: out.append(b)
    return out, ang
ends_at = {}
for i, l in enumerate(net_lines):
    if l['kind'] == 'runway': continue
    l['pts'] = dedup(l['pts'])
    if len(l['pts']) < 2: continue
    for side in (0, -1):
        k = (round(l['pts'][side][0], 1), round(l['pts'][side][1], 1)); ends_at.setdefault(k, []).append((i, side))
n_tan, max_d = 0, 0.0
for k, lst in ends_at.items():
    if len(lst) < 2: continue
    hp = lambda i, side: net_lines[i]['pts'] if side == 0 else net_lines[i]['pts'][::-1]
    plen = lambda q: sum(math.dist(x, y) for x, y in zip(q, q[1:]))
    # 主干：线头直（取 min(20 m, 全长 90%) 判，且全长 ≥ 8 m）；只弯「线头本身是弧」的线，两条直线相交的真实折角不碰
    is_str = {(i, side): plen(hp(i, side)) >= 8 and straight_head(hp(i, side), L=min(20, 0.9 * plen(hp(i, side)))) for i, side in lst}
    curved = {(i, side): not straight_head(hp(i, side), L=min(20, 0.9 * plen(hp(i, side)))) for i, side in lst}
    trunks = [x for x in lst if is_str[x]]
    for ti, ts in trunks:
        dt = head_dir(hp(ti, ts), 10); want = (-dt[0], -dt[1])          # 主干在路口的延长方向
        for i, side in lst:
            if (i, side) == (ti, ts) or not curved[(i, side)]: continue
            p = hp(i, side); d = head_dir(p, 3.0)
            dev = math.degrees(math.acos(max(-1, min(1, d[0] * want[0] + d[1] * want[1]))))
            if 0.3 < dev < TAN_MAX:
                q, ang = blend_head(p, want)
                net_lines[i]['pts'] = q if side == 0 else q[::-1]; n_tan += 1; max_d = max(max_d, dev)
print('net_lines junction tangent blended', n_tan, 'max dev %.1f deg' % max_d)

# ---------- 机位 ----------
# 停止点：有 AIP AD 2.8 机位坐标就用官方坐标投到本机位引入线末段的直线上（横向差只有 1–3 m，纵向差是航图引入线没画到停止点）；
# 官方点在引入线末端之外时，沿末段方向把引入线直线延到官方点。没有官方坐标就用航图引入线末端。
aip = {}
if cfg.get('stands_aip'):
    for a in json.load(open(rel(cfg['stands_aip']))): aip[a['name']] = dms(a['lat'] + ' ' + a['lon'])
lead_of = {}
for g in guide:
    for idx in (0, -1):
        for st in N['stands']:
            if math.dist(g['pts'][idx], st['p']) < 0.5: lead_of[st['name']] = (g, idx)
moved = []
for st in N['stands']:
    if st['name'] not in aip: continue
    n = (math.sin(math.radians(st['hdg'])), -math.cos(math.radians(st['hdg'])))
    q = aip[st['name']]; v = (q[0] - st['p'][0], q[1] - st['p'][1]); along = v[0] * n[0] + v[1] * n[1]
    p_new = [round(st['p'][0] + n[0] * along, 2), round(st['p'][1] + n[1] * along, 2)]
    if st['name'] in lead_of:
        g, idx = lead_of[st['name']]
        if along > 0:   # 延长
            if idx == 0: g['pts'].insert(0, p_new)
            else: g['pts'].append(p_new)
        else:           # 截到官方点：去掉官方点之后的部分
            pts = g['pts'] if idx == -1 else g['pts'][::-1]
            acc_pts = [pts[0]]
            for a, b in zip(pts, pts[1:]):
                if (b[0] - st['p'][0]) * n[0] + (b[1] - st['p'][1]) * n[1] > along: break
                acc_pts.append(b)
            acc_pts.append(p_new)
            g['pts'] = acc_pts if idx == -1 else acc_pts[::-1]
    moved.append(round(along, 1)); st['p'] = p_new; st['p_from'] = 'aip'

# 等级（AIP 最大机型一栏为 NIL，只能按几何推）：在翼展所在位置（停止点往机尾退 wing_back_m）量与左右邻位的横向间距，
# 能停 c 类的条件 = 间距 >= c 类翼展上限 + c 类净距（ICAO 附件 14：A/B 3 m，C 4.5 m，D/E/F 7.5 m）。
# 放射状机位（指廊转角）机头收拢、翼展处才分开，所以不在停止点量。
# 同号机位（D14 / D14L / D14R）互相重叠不互算；组合机位的子位（L/R）按它和兄弟子位的间距算。
SPAN = [('A', 15, 3), ('B', 24, 3), ('C', 36, 4.5), ('D', 52, 7.5), ('E', 65, 7.5), ('F', 80, 7.5)]
WB = cfg.get('wing_back_m', 20)
fam = lambda s: s['name'][:-1] if s['mars'] else s['name']
op_re = [(re.compile(rx), op) for rx, op in cfg.get('stand_op_re', {}).items()]
nose = lambda s: (math.sin(math.radians(s['hdg'])), -math.cos(math.radians(s['hdg'])))
wing = lambda s: (s['p'][0] - nose(s)[0] * WB, s['p'][1] - nose(s)[1] * WB)
stands = []
for st in N['stands']:
    n, w = nose(st), wing(st)
    lat = []
    for o in N['stands']:
        if o is st: continue
        same = fam(o) == fam(st)
        if same and not (st['mars'] and o['mars']): continue
        if not same and st['mars']: continue
        wo = wing(o); v = (wo[0] - w[0], wo[1] - w[1])
        along, side = v[0] * n[0] + v[1] * n[1], abs(v[0] * n[1] - v[1] * n[0])
        if abs(along) < 40 and side > 5: lat.append(side)
    gap = min(lat) if lat else None
    cls = 'F' if gap is None else next((c for c, sp, clr in reversed(SPAN) if gap >= sp + clr), 'A')
    span = round(gap - dict((c, clr) for c, _, clr in SPAN)[cls], 1) if gap else None
    op = next((o for rx, o in op_re if rx.search(st['name'])), 'airline')
    stands.append(dict(name=st['name'], p=st['p'], hdg=round(st['hdg'], 1), kind='gate', cats='heavy|jets' if cls >= 'D' else 'jets',
                       cls=cls, op=op, span_max=round(span, 1) if span else None, p_from=st.get('p_from', 'chart')))
print('stop moved to AIP along lead: n', len(moved), 'median', sorted(moved)[len(moved) // 2] if moved else None, 'min', min(moved or [0]), 'max', max(moved or [0]))

# 页面底图：官方航图 PNG 放到本地米制坐标（与 compare.html 同一变换：PNG 像素 → PDF pt → 米）
bd = None
if G.get('png'):
    A = G['affine']; k = 72 / G['png_dpi']; H = G['media'][3]
    bd = dict(href=os.path.relpath(os.path.join(os.path.dirname(rel(cfg['out'])), G['png']), os.path.dirname(rel(cfg['layout_out'])) + '/..'),
              width=G['png_w'], height=G['png_h'], matrix=[A[0] * k, A[3] * k, -A[1] * k, -A[4] * k, A[1] * H + A[2], A[4] * H + A[5]],
              credit='Aerodrome Chart, eAIP Taiwan (CAA), ' + cfg.get('sources', {}).get('runways_aip', ''))
# 道面：chart_pavement.py 的输出（航图海岛 / 建筑 / 跑道 + 卫星图判外缘），没有就留空
pave = json.load(open(rel(cfg['pavement_out']))) if cfg.get('pavement_out') and os.path.exists(rel(cfg['pavement_out'])) else []
# 引入线同样有量化锯齿，但模拟器用 pts 推出机位朝向、推出路径和生成远机位，平滑会改动这些（实测多出 2 次推出原地转向、少 1 个远机位），
# 所以平滑结果只放 draw 给页面画，pts 保持原样
for g in guide:
    d = smooth_quant(g['pts'])
    if d != g['pts']: g['draw'] = d
# 引入线分叉：航图上两条圆角在分叉点和直引入线各差 8°–12°（中位 11°），画出来是个尖角；实地漆线是相切分出去的。
# 和上面滑行线路口一样把圆角开头 TAN_LEN 米弯到与直引入线相切（只改 draw，pts 给模拟器用不动）
GTAN_MAX = cfg.get('guide_junction_tangent_max_deg', 15)
gdraw = lambda g: g.get('draw', g['pts'])
g_ends = {}
for i, g in enumerate(guide):
    p = gdraw(g)
    if len(p) < 2: continue
    for side in (0, -1): g_ends.setdefault((round(p[side][0], 1), round(p[side][1], 1)), []).append((i, side))
n_gtan, gmax = 0, 0.0
for k, lst in g_ends.items():
    if len(lst) < 2: continue
    hp = lambda i, side: gdraw(guide[i]) if side == 0 else gdraw(guide[i])[::-1]
    plen = lambda q: sum(math.dist(x, y) for x, y in zip(q, q[1:]))
    trunks = [x for x in lst if plen(hp(*x)) >= 8 and straight_head(hp(*x), L=min(20, 0.9 * plen(hp(*x))))]
    if len(trunks) != 1: continue        # 只处理「一条直引入线 + 几条圆角」的分叉
    ti, ts = trunks[0]; dt = head_dir(hp(ti, ts), 10); want = (-dt[0], -dt[1])
    for i, side in lst:
        if (i, side) == (ti, ts) or straight_head(hp(i, side), L=min(20, 0.9 * plen(hp(i, side)))): continue
        p = hp(i, side); d = head_dir(p, 3.0)
        dev = math.degrees(math.acos(max(-1, min(1, d[0] * want[0] + d[1] * want[1]))))
        if 0.3 < dev < GTAN_MAX:
            q, ang = blend_head(p, want)
            # 弯过去的那段按 1 m 取点、后面接原来的稀疏点，放大看有折面：再按 σ = QZ_SIGMA 顺一遍（端点、端点切向不变）
            rq, tq = _resample(q, 0.25)
            if tq / 4 >= QZ_SIGMA: q = [[round(a, 2), round(b, 2)] for a, b in _gauss(rq, QZ_SIGMA, 0.25)]
            guide[i]['draw'] = q if side == 0 else q[::-1]; n_gtan += 1; gmax = max(gmax, dev)
print('guide junction tangent blended', n_gtan, 'max dev %.1f deg' % gmax)
out = dict(backdrop=bd, icao=cfg['icao'], name=cfg.get('name', cfg['icao']), source='chart', origin=[lat0, lon0], pavement=pave, pavement_extra=[], markings=[],
           guide_lines=guide, guide_lines_extra=[], net_lines=net_lines, allow_near_guide_m=cfg.get('allow_near_guide_m', 45), lead_trace_max_turn_deg=cfg.get('lead_trace_max_turn_deg', 75), lead_trace_to_line=True, lead_branches=True, stand_point='nose_gear', runways=runways, nodes=nodes, edges=edges, stands=stands, runway_modes={},
           patch_note='eAIP 航图矢量生成（chart_net.py → chart_layout.py）')
dst = rel(cfg['layout_out'])
json.dump(out, open(dst, 'w'), separators=(',', ':'))
print('nodes', len(nodes), 'edges', len(edges), 'guide', len(guide), 'stands', len(stands), 'runways', [(r['name'], r['length'], [e['displaced'] for e in r['ends']]) for r in runways])
from collections import Counter
print('stand cls', Counter(s['cls'] for s in stands))
print('→', dst)
