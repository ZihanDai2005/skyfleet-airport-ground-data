"""apt.dat -> 渲染要素 features_<ICAO>.json + 运行规则 rules_<ICAO>.json（坐标都换到布局的本地米制平面）。

用法：build_features.py <apt.dat> <layout.json> <features.json> <rules.json> [osm.json]
  layout.json 只用它的 origin（同一机场的不同来源布局共用原点时，一份 apt.dat 可以给多份布局出数据）和跑道（关联 PAPI、等待点）。

依据：X-Plane apt.dat 12.00 规范（developer.x-plane.com，Version 1200, 1-May-2022）。

features（只用于画图，模拟不读）：
  runways  [{name, width, surface, shoulder, cl_lights, edge_lights, dist_signs,
             ends: [{ident, x, y, displaced, blastpad, marking, als, tdzl, reil}]}]
           marking：0 无 1 目视 2 非精密 3 精密（FAA）4/5 英国非精密/精密 6/7 EASA（ICAO）非精密/精密
           als：0 无 1 ALSF-I 2 ALSF-II 3 Calvert 4 Calvert II/III 5 SSALR 6 SSALF 7 SALS 8 MALSR 9 MALSF 10 MALS 11 ODALS 12 RAIL
           reil：0 无 1 全向 2 单向；edge_lights：0 无 2 中强度（含入口灯）
  papi     [{p, type, hdg, gs, end}]  type：1 VASI 2 PAPI-4L 3 PAPI-4R 5 三色 VASI 7 APAPI-L 8 APAPI-R；end：关联的跑道端
           （规范的 21 行没有跑道字段，按位置和朝向关联：朝向与跑道端航向差 ≤ 30°、离入口 ≤ 800 m 的最近一端）
  guards   [{p, hdg}]               21 行类型 6：跑道警戒灯（wig-wag）
  signs    [{p, hdg, size, text}]    20 行；size 1/2/3 小/中/大滑行道标牌，4/5 大/小跑道剩余距离牌；text 原样保留
  light_lines [{light, pts}]        120 链上的灯光线型（101–108，见规范），按节点灯光属性切段
  buildings   [{kind, name, rings}]  可选，来自 OSM（osm_airports/osm_<ICAO>.json，api.openstreetmap.org 取的公开数据，ODbL，须署名）：
                                    aeroway=terminal / hangar / tower 的楼体外轮廓（多边形关系取 outer/inner）
  jet_bridges [{pts}]               OSM aeroway=jet_bridge 折线
  hold_lines  [{type, pts}]         120 链上的等待线画线（4/54 跑道等待、5/55 其他等待、6/56 ILS 等待）；
                                    规范：顺着折线方向看，跑道在左、滑行道在右

rules（模拟读，可热更新）：
  holds：由 1204 跑道活动区推导。X-Plane 把跑道附近会与起降冲突的滑行边标成该跑道的 departure / arrival / ils 活动区；
    从不在活动区的边进入活动区边的那个节点，就是该跑道的等待点（ils 活动区边界是 ILS 等待点）。
    离跑道中线 ≤ 350 m、沿跑道方向在两端外 150 m 以内的：kind runway / ils，按 sim 默认的 when（跑道在用 / 低能见度）；
    更远的（进近航径下方的滑行道）：when atc —— 只记录，模拟里不强制停（没有对进近航空器的冲突模型）。
  重建时只替换 src == 'apt.dat' 的条目，人工加的规则（没有 src）原样保留。
"""
import json
import math
import os
import sys

src, layout_path, feat_path, rules_path = sys.argv[1:5]
osm_path = sys.argv[5] if len(sys.argv) > 5 else None
layout = json.load(open(layout_path))
lat0, lon0 = layout['origin']
KX, KY = math.cos(math.radians(lat0)) * 111320.0, 110540.0


def P(lat, lon):
    return [round((lon - lon0) * KX, 2), round(-(lat - lat0) * KY, 2)]


rows = [l.split() for l in open(src, encoding='utf-8', errors='replace')]


def num(s, d=0.0):
    try:
        return float(s)
    except (TypeError, ValueError):
        return d


def dist(a, b):
    return math.hypot(a[0] - b[0], a[1] - b[1])


def hdg_of(a, b):
    return (math.degrees(math.atan2(b[0] - a[0], -(b[1] - a[1]))) + 360) % 360


def ang_diff(a, b):
    return abs((a - b + 540) % 360 - 180)


# ---------- 跑道 ----------
runways = []
for t in rows:
    if t and t[0] == '100' and len(t) >= 26:
        r = dict(width=num(t[1]), surface=int(num(t[2])), shoulder=int(num(t[3])), cl_lights=int(num(t[5])),
                 edge_lights=int(num(t[6])), dist_signs=int(num(t[7])), ends=[])
        for k in (8, 17):
            e = t[k:k + 9]
            r['ends'].append(dict(ident=e[0], **dict(zip(('x', 'y'), P(num(e[1]), num(e[2])))), displaced=num(e[3]), blastpad=num(e[4]),
                                  marking=int(num(e[5])), als=int(num(e[6])), tdzl=int(num(e[7])), reil=int(num(e[8]))))
        r['name'] = r['ends'][0]['ident'] + '/' + r['ends'][1]['ident']
        a, b = r['ends']
        a['hdg'] = round(hdg_of([a['x'], a['y']], [b['x'], b['y']]), 1)
        b['hdg'] = round(hdg_of([b['x'], b['y']], [a['x'], a['y']]), 1)
        runways.append(r)
ends = [e for r in runways for e in r['ends']]


def rwy_frame(r):
    a, b = r['ends']
    L = dist([a['x'], a['y']], [b['x'], b['y']])
    ux, uy = (b['x'] - a['x']) / L, (b['y'] - a['y']) / L
    return a, L, ux, uy


def rwy_rel(r, p):
    """点相对跑道：沿跑道 s（从第一端起）和离中线距离。"""
    a, L, ux, uy = rwy_frame(r)
    vx, vy = p[0] - a['x'], p[1] - a['y']
    return vx * ux + vy * uy, abs(vx * uy - vy * ux), L


# ---------- PAPI / 警戒灯 ----------
papi, guards = [], []
for t in rows:
    if t and t[0] == '21' and len(t) >= 6:
        p, typ, h, gs = P(num(t[1]), num(t[2])), int(num(t[3])), num(t[4]), num(t[5])
        if typ == 6:
            guards.append(dict(p=p, hdg=h))
            continue
        best = None
        for e in ends:
            d = dist(p, [e['x'] + 0, e['y']])
            if ang_diff(e['hdg'], h) <= 30 and d <= 800 + e['displaced'] and (best is None or d < best[0]):
                best = (d, e['ident'])
        papi.append(dict(p=p, type=typ, hdg=h, gs=gs, end=best[1] if best else None))

# ---------- 标牌 ----------
signs = []
for t in rows:
    if t and t[0] == '20' and len(t) >= 7:
        signs.append(dict(p=P(num(t[1]), num(t[2])), hdg=num(t[3]), size=int(num(t[5])), text=' '.join(t[6:])))


# ---------- 120 链：灯光线、等待线画线 ----------
def seg_pts(a, ac, b, bc, step=2.0):
    """与 build_layout.py 相同的贝塞尔展开（不含 a，含 b）。"""
    if not (ac or bc):
        return [list(b)]
    c1 = ac or a
    c2 = [2 * b[0] - bc[0], 2 * b[1] - bc[1]] if bc else b
    n = max(1, math.ceil((dist(a, c1) + dist(c1, c2) + dist(c2, b)) / step))
    while True:
        pts = []
        for k in range(1, n + 1):
            s = k / n
            u = 1 - s
            pts.append([u ** 3 * a[0] + 3 * u * u * s * c1[0] + 3 * u * s * s * c2[0] + s ** 3 * b[0],
                        u ** 3 * a[1] + 3 * u * u * s * c1[1] + 3 * u * s * s * c2[1] + s ** 3 * b[1]])
        if max(dist(p, q) for p, q in zip([a] + pts, pts)) <= step:
            return pts
        n *= 2


chains, i = [], 0
while i < len(rows):
    if rows[i] and rows[i][0] == '120':
        ring = []
        i += 1
        while i < len(rows) and rows[i] and rows[i][0] in ('111', '112', '113', '114', '115', '116'):
            c = rows[i]
            bez = c[0] in ('112', '114', '116')
            pt = P(num(c[1]), num(c[2]))
            ctrl = P(num(c[3]), num(c[4])) if bez else None
            col = 5 if bez else 3
            attrs = [int(num(x)) for x in c[col:col + 2]]
            paint = next((a for a in attrs if a < 100), 0)
            light = next((a for a in attrs if a >= 100), 0)
            ring.append((pt, ctrl, paint, light))
            if c[0] in ('113', '114', '115', '116'):
                chains.append((ring, c[0] in ('113', '114')))
                ring = []
            i += 1
        if ring:
            chains.append((ring, False))
    else:
        i += 1


def split_by(ring, closed, key):
    """按节点属性切段：一段的属性由段起点节点决定（同 build_layout.py）。"""
    nodes = ring + ([ring[0]] if closed else [])
    out, cur, val = [], None, None
    for (a, ac, pa, la), (b, bc, _, _) in zip(nodes, nodes[1:]):
        v = key(pa, la)
        if v != val:
            if cur and val:
                out.append((val, cur))
            cur, val = [[round(a[0], 1), round(a[1], 1)]], v
        if dist(a, b) >= 0.05:
            cur += [[round(q[0], 1), round(q[1], 1)] for q in seg_pts(a, ac, b, bc)]
    if cur and val:
        out.append((val, cur))
    return out


light_lines, hold_lines = [], []
HOLD_TYPES = {4, 5, 6, 54, 55, 56}
for ring, closed in chains:
    for v, pts in split_by(ring, closed, lambda pa, la: la if 101 <= la <= 108 else 0):
        light_lines.append(dict(light=v, pts=pts))
    for v, pts in split_by(ring, closed, lambda pa, la: pa if pa in HOLD_TYPES else 0):
        hold_lines.append(dict(type=v, pts=pts))

# ---------- 1204 活动区 -> 等待点 ----------
tnodes, tedges, cur = {}, [], None
for t in rows:
    if not t:
        continue
    if t[0] == '1201' and len(t) >= 5:
        tnodes[t[4]] = P(num(t[1]), num(t[2]))
    elif t[0] == '1202' and len(t) >= 5:
        cur = dict(a=t[1], b=t[2], runway=t[4] == 'runway', zones=set(), size=t[4][-1] if t[4].startswith('taxiway_') else '')
        tedges.append(cur)
    elif t[0] == '1204' and len(t) >= 3 and cur is not None:
        cls = 'ils' if t[1] == 'ils' else 'rwy'
        for rid in t[2].split(','):
            r = next((r for r in runways if rid in (r['ends'][0]['ident'], r['ends'][1]['ident'])), None)
            if r:
                cur['zones'].add((cls, r['name']))
    else:
        cur = None      # 1204 只跟在它所属的 1202 后面
inc = {}
for e in tedges:
    for n in (e['a'], e['b']):
        inc.setdefault(n, []).append(e)
holds, seen = [], set()
for n, es in sorted(inc.items()):
    if n not in tnodes:
        continue
    for cls in ('rwy', 'ils'):
        for rname in sorted({z[1] for e in es for z in e['zones'] if z[0] == cls}):
            z = (cls, rname)
            inside = [e for e in es if z in e['zones'] and not e['runway']]
            outside = [e for e in es if z not in e['zones'] and not e['runway']]
            if not inside or not outside:
                continue
            key = (n, cls, rname)
            if key in seen:
                continue
            seen.add(key)
            p = tnodes[n]
            r = next(r for r in runways if r['name'] == rname)
            s, lat, L = rwy_rel(r, p)
            near = -150 <= s <= L + 150 and lat <= 350
            # 画线用：朝跑道（进活动区）的方向、横跨宽度按滑行道等级（ICAO Annex 14 3.9.3 直线段道面宽：A 7.5 B 10.5 C 15/18 D 18/23 E 23 F 25）
            far = lambda e: tnodes.get(e['b'] if e['a'] == n else e['a'])
            ins = [far(e) for e in inside if far(e)]
            outs = [far(e) for e in outside if far(e)]
            hdg = None
            if ins:
                v = [sum(q[0] - p[0] for q in ins), sum(q[1] - p[1] for q in ins)]
                if outs:
                    v = [v[0] / len(ins) - sum(q[0] - p[0] for q in outs) / len(outs), v[1] / len(ins) - sum(q[1] - p[1] for q in outs) / len(outs)]
                hdg = round((math.degrees(math.atan2(v[0], -v[1])) + 360) % 360, 1)
            width = max([{'A': 7.5, 'B': 10.5, 'C': 18, 'D': 23, 'E': 23, 'F': 25}.get(e['size'], 23) for e in inside + outside] or [23])
            h = dict(id='%s-%s-%s' % ('ILS' if cls == 'ils' else 'RWY', rname.replace('/', '_'), n), p=p,
                     kind='ils' if cls == 'ils' else 'runway', runway=rname, src='apt.dat', tol=10, hdg=hdg, w=width)
            if not near:
                h['when'] = 'atc'
            holds.append(h)

# 同一节点同一跑道既是跑道活动区边界又是 ILS 活动区边界：现实中只有一道跑道等待位置（A 型），ILS 那条不再单列
# （否则画出两套标志叠在一起；模拟里跑道等待点已覆盖同一位置）
rwy_at = {(h['id'].split('-')[-1], h['runway']) for h in holds if h['kind'] == 'runway'}
n_dup = sum(1 for h in holds if h['kind'] == 'ils' and (h['id'].split('-')[-1], h['runway']) in rwy_at)
holds = [h for h in holds if not (h['kind'] == 'ils' and (h['id'].split('-')[-1], h['runway']) in rwy_at)]

# ---------- OSM 楼体 ----------
buildings, jet_bridges = [], []
if osm_path and os.path.exists(osm_path):
    osm = json.load(open(osm_path))
    ring = lambda g: [P(q['lat'], q['lon']) for q in g]
    for el in osm.get('elements', []):
        tg = el.get('tags') or {}
        kind = tg.get('aeroway')
        name = tg.get('name:en') or tg.get('name') or ''
        if kind in ('terminal', 'hangar', 'tower'):
            if el['type'] == 'way' and len(el.get('geometry') or []) >= 4:
                buildings.append(dict(kind=kind, name=name, rings=[ring(el['geometry'])]))
            elif el['type'] == 'relation':
                # 外环排在前面、内环（天井）在后：下游（页面楼过滤、sim 机身压楼判定、屋顶色）都按 rings[0] 当外轮廓。
                # OSM 成员顺序不定，ZHHH T3 是 6 个内环在前、外环最后，rings[0] 成了一个 7000 m² 的天井（12/28）
                ms = [m for m in el.get('members', []) if m.get('role') in ('outer', 'inner') and len(m.get('geometry') or []) >= 4]
                rs = [ring(m['geometry']) for m in sorted(ms, key=lambda m: m.get('role') != 'outer')]
                if rs:
                    buildings.append(dict(kind=kind, name=name, rings=rs))
        elif kind == 'jet_bridge' and el['type'] == 'way' and len(el.get('geometry') or []) >= 2:
            jet_bridges.append(dict(pts=ring(el['geometry'])))

# ---------- 输出 ----------
icao = layout.get('icao', '')
# 跑道标志画法按地区：美国（K / PA / PH / PG …）走 FAA，其余 ICAO（apt.dat 标志代码 1–3 不区分画法）
feat = dict(source=os.path.basename(src), icao=icao, std='faa' if icao[:1] in ('K', 'P') else 'icao', origin=[lat0, lon0], runways=runways, papi=papi, guards=guards, signs=signs,
            light_lines=light_lines, hold_lines=hold_lines, buildings=buildings, jet_bridges=jet_bridges,
            attribution=['X-Plane Scenery Gateway (GPL)'] + (['© OpenStreetMap contributors (ODbL)'] if buildings or jet_bridges else []))
json.dump(feat, open(feat_path, 'w'), ensure_ascii=False, separators=(',', ':'))
rules = json.load(open(rules_path)) if os.path.exists(rules_path) else {}
rules['holds'] = [h for h in rules.get('holds', []) if h.get('src') != 'apt.dat'] + holds
json.dump(rules, open(rules_path, 'w'), ensure_ascii=False, indent=1)
kinds = {}
for h in holds:
    k = h['kind'] + ('(atc)' if h.get('when') == 'atc' else '')
    kinds[k] = kinds.get(k, 0) + 1
print('%s: ILS 与跑道等待点重合去掉 %d；' % (os.path.basename(src), n_dup), end='')
print('%s: 跑道 %d，PAPI %d（未关联 %d），警戒灯 %d，标牌 %d，灯光线 %d 段，等待线画线 %d 段，OSM 楼 %d / 廊桥 %d；等待点 %s' % (
    os.path.basename(src), len(runways), len(papi), sum(1 for x in papi if not x['end']), len(guards), len(signs),
    len(light_lines), len(hold_lines), len(buildings), len(jet_bridges), kinds))
