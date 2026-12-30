"""apt.dat + 补丁 -> 机场布局 JSON（原型用；正式版由服务端下发同构数据）。

用法：build_layout.py <apt.dat> <patch.json 或 -> <out.json> [<DSF 文本 ICAO.txt>]
  不给 DSF 时自动找 input/gateway_packs/<ICAO>/<ICAO>.txt（tools/unpack_gateway_pack.py 解出来的）。

道面有两个来源：
  pavement        apt.dat 110 行
  pavement_extra  场景包 DSF 里的贴地道面 .pol（tools/build_pavement_dsf.py）。Gateway 机场的作者常把大片
                  机坪、联络道只画成 DSF 贴地多边形，只画 110 会缺块。格式、坐标系与 pavement 完全相同。
                  只留空侧：与滑行边、机位点、跑道矩形、110 道面任一相交或距离 <= 15 m 的整块保留，
                  都不沾的（陆侧道路、停车场）剔除；大块不切割。沾上了但平均宽度 2A/周长 < 10 m 的细长块
                  （服务道）再判一次：滑行边在块内走 >= 30 m，或一半以上边界点落在 110/跑道里，才保留。

guide_lines_extra：场景包 DSF 里的贴地画线（.lin），[{type, def, closed, pts}]，格式同 guide_lines。
  EGLL 的机坪滑行线、引入线大多只画在这里。只收 lib/airport/lines/ 下的画线，且不收道路标线
  （20–25、70–75 是机坪服务道路的白线）；pavement_FX / terrain_FX（排水沟、土路印、步道）也不收。
  type：X-Plane 库把这类 .lin 按 apt.dat 线型编号命名（1_single_taxi.lin = 1，51_single_taxi_b.lin = 51），
  取文件名前缀数字；没有数字前缀的按 LINE_TYPE_EXTRA 分配 1000 以上的自定义值。

guide_lines：apt.dat 120 标线链按线型切段，[{type, closed, pts}]。type 取节点行的第一个属性列
  （111/113/115 第 4 列，112/114/116 第 6 列），原样记录，含灯光 101–108；没有属性记 0。
  一段的线型由段起点节点决定；贝塞尔按 <= 2 m 弦长展开；坐标保留 1 位小数。
  道路标线（20–25、70–75，机坪服务道路的白线）不进 guide_lines，另存 road_lines（格式相同），与 guide_lines_extra 口径一致：
  guide_lines 会被模拟当成可滑行的画线追机位引入线，混进服务道路白线会沿道路补出滑行线（ZHHH 机坪边两条几乎重合的黄线）。

跑道（与 X-Plane 渲染一致的两条通用规则）：
  道肩      100 行第 4 列 = 道肩宽(m) × 100 + 道面类型（802 = 8 m 混凝土道肩，WED 2.x / apt.dat 1200 写法）。
            X-Plane 沿跑道两侧画道肩，作者的滑行道道面通常只画到道肩外沿；只画跑道本体会在跑道与滑行道之间留一条
            道肩宽的黑缝（ZHHH 05R/23L 全长 5–8 m）。道肩按数据宽度补成道面（两侧各一条，端到端，扣掉所有跑道矩形），
            写进 pavement 末尾，runways[].shoulder 记宽度；只写了类型没写宽度（< 100）的不补（宽度没有依据）。
  跑道在上  X-Plane 的跑道画在滑行道道面之上，作者画穿越跑道的滑行道时道面常斜切着伸进跑道（反正被跑道盖住）。
            页面先画跑道再画道面，这些斜块会露在跑道上。凡与跑道矩形相交的 110 / DSF 道面，扣掉跑道矩形后按折线输出；
            不相交的原样保留贝塞尔。透明跑道（道面类型 15）不扣。

拼接缝：相邻道面块之间宽度 < 1.5 m 的缝（作者没对齐 / 贝塞尔展开弦不同）补成道面，作为 pavement 末尾一条 path；
  只补两侧都是道面的缝，外缘不动，详见 SEAM_R 处注释。道面里作者画的洞环（110 / DSF 的内环，X-Plane 里露出地表）不补。

坐标：以第一个机位为原点的本地米制平面，x 向东，y 向南（直接对应 SVG）。
航向：真北顺时针度数。

补丁（patches/<ICAO>.json）是唯一的人工修正入口，原始 apt.dat 永远不改：
  remove_stands      [机位名, ...]                 删掉不要的机位
  stand_overrides    {机位名: {"op": "cargo"}}       改机位类型 / 等级
  runway_modes       {"27": {"arr": ["27R"], "dep": ["27L"]}}  按跑道方向指定起降分工
  closed_edges       [[节点a, 节点b], ...]           关掉坏掉的滑行边
  chart_fill         "ICAO.chart_fill.json"          航图补缺文件（tools/chart_fill.py 生成，与本补丁同目录）
"""
import json
import math
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # -I 模式不带脚本目录
import build_pavement_dsf  # noqa: E402

src, patch_path, out = sys.argv[1], sys.argv[2], sys.argv[3]
patch = json.load(open(patch_path)) if patch_path != "-" else {}
lines = [l.split() for l in open(src, encoding="utf-8", errors="replace")]

icao = name = None
for t in lines:
    if t and t[0] == "1":
        icao, name = t[4], " ".join(t[5:])
        break
lat0 = lon0 = None
for t in lines:
    if t and t[0] == "1300":
        lat0, lon0 = float(t[1]), float(t[2])
        break
cl = math.cos(math.radians(lat0))


def P(lat, lon):
    return [round((lon - lon0) * cl * 111320.0, 2), round(-(lat - lat0) * 110540.0, 2)]


# ---------- 道面 / 标线 ----------
def chains(code):
    shapes, i = [], 0
    while i < len(lines):
        t = lines[i]
        if t and t[0] == code:
            rings, ring = [], []
            i += 1
            while i < len(lines) and lines[i] and lines[i][0] in ("111", "112", "113", "114", "115", "116"):
                c = lines[i]
                pt = P(float(c[1]), float(c[2]))
                ctrl = P(float(c[3]), float(c[4])) if c[0] in ("112", "114", "116") else None
                ring.append((pt, ctrl))
                if c[0] in ("113", "114"):
                    rings.append((ring, True)); ring = []
                elif c[0] in ("115", "116"):
                    rings.append((ring, False)); ring = []
                i += 1
            shapes.append(rings)
        else:
            i += 1
    return shapes


def svg(ring, closed):
    pts = ring + ([ring[0]] if closed else [])
    d = "M%.1f %.1f" % tuple(pts[0][0])
    for (a, ac), (b, bc) in zip(pts, pts[1:]):
        if math.dist(a, b) < 0.05:
            # WED 把"一侧是曲线、一侧是直线"的节点写成同一位置的 111+112 两行；两行之间是零长度段，
            # 照常出 C 会沿控制柄冲出去再折回（最长约 0.44 倍柄长），标线上就是毛刺，直接跳过。
            continue
        if ac or bc:
            c1 = ac or a
            c2 = [2 * b[0] - bc[0], 2 * b[1] - bc[1]] if bc else b
            d += "C%.1f %.1f %.1f %.1f %.1f %.1f" % (c1[0], c1[1], c2[0], c2[1], b[0], b[1])
        else:
            d += "L%.1f %.1f" % tuple(b)
    return d + ("Z" if closed else "")


pavement = [" ".join(svg(r, c) for r, c in s if len(r) > 1) for s in chains("110")]
markings = [" ".join(svg(r, c) for r, c in s if len(r) > 1) for s in chains("120")]


def seg_pts(a, ac, b, bc, step=2.0):
    """a -> b 一段展开成折线（不含 a，含 b）。贝塞尔语义与 svg() 相同，弦长 <= step。"""
    if not (ac or bc):
        return [list(b)]
    c1 = ac or a
    c2 = [2 * b[0] - bc[0], 2 * b[1] - bc[1]] if bc else b
    n = max(1, math.ceil((math.dist(a, c1) + math.dist(c1, c2) + math.dist(c2, b)) / step))
    while True:
        pts = []
        for k in range(1, n + 1):
            t = k / n; u = 1 - t
            pts.append([u ** 3 * a[0] + 3 * u * u * t * c1[0] + 3 * u * t * t * c2[0] + t ** 3 * b[0],
                        u ** 3 * a[1] + 3 * u * u * t * c1[1] + 3 * u * t * t * c2[1] + t ** 3 * b[1]])
        if max(math.dist(p, q) for p, q in zip([a] + pts, pts)) <= step:
            return pts
        n *= 2


def flatten(ring, closed):
    """(pt, ctrl) 环 -> 折线点列；零长度段跳过（同 svg()）。闭合环不重复首点。"""
    pts = ring + ([ring[0]] if closed else [])
    out = [list(pts[0][0])]
    for (a, ac), (b, bc) in zip(pts, pts[1:]):
        if math.dist(a, b) < 0.05:
            continue
        out += seg_pts(a, ac, b, bc)
    if closed and len(out) > 1 and math.dist(out[0], out[-1]) < 0.05:
        out.pop()
    return out


# ---------- 带线型的标线 guide_lines ----------
def guide_chains():
    """120 链 -> [(节点列表 [(pt, ctrl, type)], closed)]。type 是节点行第一个属性列，没有记 0。"""
    res, i = [], 0
    while i < len(lines):
        if lines[i] and lines[i][0] == "120":
            ring = []
            i += 1
            while i < len(lines) and lines[i] and lines[i][0] in ("111", "112", "113", "114", "115", "116"):
                c = lines[i]
                bez = c[0] in ("112", "114", "116")
                pt = P(float(c[1]), float(c[2]))
                ctrl = P(float(c[3]), float(c[4])) if bez else None
                col = 5 if bez else 3
                try:
                    typ = int(c[col]) if len(c) > col else 0
                except ValueError:
                    typ = 0
                ring.append((pt, ctrl, typ))
                if c[0] in ("113", "114", "115", "116"):
                    res.append((ring, c[0] in ("113", "114"))); ring = []
                i += 1
            if ring:  # 链没有正常收尾，按开链处理
                res.append((ring, False))
        else:
            i += 1
    return res


def r1(p):
    return [round(p[0], 1), round(p[1], 1)]


ROAD_MARKING_TYPES = set(range(20, 26)) | set(range(70, 76))
guide_lines, road_lines = [], []
for nodes_, closed_ in guide_chains():
    if len(nodes_) < 2:
        continue
    seq = nodes_ + ([nodes_[0]] if closed_ else [])
    segs = []  # (type, 起点, 展开点)，零长度段整段丢掉，不参与线型切分
    for (a, ac, ta), (b, bc, _) in zip(seq, seq[1:]):
        if math.dist(a, b) < 0.05:
            continue
        segs.append((ta, a, seg_pts(a, ac, b, bc)))
    if not segs:
        continue
    whole_closed = closed_ and len({t for t, _, _ in segs}) == 1
    if closed_ and not whole_closed:
        # 闭合链从一个线型切换点开始切，避免首尾同线型被切成两段
        k = next(j for j in range(len(segs)) if segs[j][0] != segs[j - 1][0])
        segs = segs[k:] + segs[:k]
    runs = []
    for t, a, pts in segs:
        if runs and runs[-1][0] == t:
            runs[-1][1].extend(pts)
        else:
            runs.append([t, [list(a)] + pts])
    for t, pts in runs:
        q = []
        for p in map(r1, pts):
            if not q or q[-1] != p:
                q.append(p)
        if whole_closed and len(q) > 1 and q[0] == q[-1]:
            q.pop()
        if len(q) >= 2:
            (road_lines if t in ROAD_MARKING_TYPES else guide_lines).append(dict(type=t, closed=whole_closed, pts=q))


# ---------- 跑道 ----------
def bearing(a, b):
    return (math.degrees(math.atan2(b[0] - a[0], -(b[1] - a[1]))) + 360) % 360


runways = []
for t in lines:
    if t and t[0] == "100":
        a, b = P(float(t[9]), float(t[10])), P(float(t[18]), float(t[19]))
        runways.append(dict(
            name=f"{t[8]}/{t[17]}", width=float(t[1]), length=round(math.dist(a, b)),
            surface=int(float(t[2])), shoulder=int(float(t[3])) // 100,
            ends=[dict(ident=t[8], x=a[0], y=a[1], hdg=round(bearing(a, b), 1), displaced=float(t[11])),
                  dict(ident=t[17], x=b[0], y=b[1], hdg=round(bearing(b, a), 1), displaced=float(t[20]))]))

# ---------- 滑行网络 ----------
nodes, edges = {}, []
closed = {tuple(sorted(e)) for e in patch.get("closed_edges", [])}
for t in lines:
    if t and t[0] == "1201":
        nodes[t[4]] = P(float(t[1]), float(t[2]))
    elif t and t[0] == "1202":
        a, b = t[1], t[2]
        if tuple(sorted((a, b))) in closed:
            continue
        typ = t[4]
        cls = "R" if typ == "runway" else (typ[-1] if typ.startswith("taxiway_") else "F")
        edges.append([a, b, t[3] == "oneway", cls, " ".join(t[5:]) if len(t) > 5 else ""])
used = {e[0] for e in edges} | {e[1] for e in edges}
nodes = {k: v for k, v in nodes.items() if k in used}

# ---------- 机位 ----------
stands = []
for i, t in enumerate(lines):
    if t and t[0] == "1300":
        meta = lines[i + 1] if i + 1 < len(lines) and lines[i + 1] and lines[i + 1][0] == "1301" else None
        s = dict(name=" ".join(t[6:]) or f"S{len(stands)}", p=P(float(t[1]), float(t[2])), hdg=float(t[3]) % 360,
                 kind=t[4], cats=t[5], cls=(meta[1] if meta else "C"), op=(meta[2] if meta and len(meta) > 2 else "none"))
        stands.append(s)
removed = set(patch.get("remove_stands", []))
stands = [s for s in stands if s["name"] not in removed]
for s in stands:
    s.update(patch.get("stand_overrides", {}).get(s["name"], {}))

# ---------- 航图补缺（tools/chart_fill.py 生成，patch 的 "chart_fill" 键指向文件） ----------
# X-Plane 数据整块缺失的机坪：道面、滑行线、滑行边、机位从矢量航图补，已有数据不动（规则见 chart_fill.py 文件头）。
# joins：补进来的悬空节点接到现有滑行边上 —— 在投影点拆开那条边（继承原边属性），悬空节点并到拆分点上
# （不另连短边：航图引入弧和现有中线几乎相切，补一条短边会在接口处折返，质检 174° 急转）。
# SKIP_CHART_FILL=1 时不合并（chart_fill.py 自己要一份不带补缺的底图）。
chart_fill = {}
if patch.get("chart_fill") and os.environ.get("SKIP_CHART_FILL") != "1":
    chart_fill = json.load(open(os.path.join(os.path.dirname(os.path.abspath(patch_path)), patch["chart_fill"])))
    nodes.update(chart_fill.get("nodes", {}))
    edges.extend([list(e) for e in chart_fill.get("edges", [])])
    # joins：补进来的悬空节点接到现有滑行边上。按位置找当前最近的现有边（不按原边 id：同一条边被前一个接点拆开后，
    # 第二个接点按 id 找不到，会被静默跳过，留下悬空线头 —— 12/30 用户截图）；投影离边端点 < 6 m 就直接接到端点（路口转角）
    cf_ids_ = set(chart_fill.get("nodes", {}))
    n_join_ = 0
    for j_ in chart_fill.get("joins", []):
        Q_ = nodes[j_["node"]]
        best_ = None
        for k, e in enumerate(edges):
            if e[0] in cf_ids_ or e[1] in cf_ids_ or e[3] == "R":
                continue
            A_, B_ = nodes[e[0]], nodes[e[1]]
            dx_, dy_ = B_[0] - A_[0], B_[1] - A_[1]; L2_ = dx_ * dx_ + dy_ * dy_ or 1.0
            u_ = max(0.0, min(1.0, ((Q_[0] - A_[0]) * dx_ + (Q_[1] - A_[1]) * dy_) / L2_))
            pr_ = [A_[0] + dx_ * u_, A_[1] + dy_ * u_]
            dd_ = math.dist(pr_, Q_)
            if dd_ <= 20 and (best_ is None or dd_ < best_[0]):
                best_ = (dd_, k, u_, pr_)
        if best_ is None:
            print(icao, "join 找不到 20 m 内的现有滑行边：", j_["node"]); continue
        _, k_, u_, pr_ = best_
        e_ = edges[k_]; A_, B_ = nodes[e_[0]], nodes[e_[1]]
        if math.dist(pr_, A_) < 6:
            mid_ = e_[0]
        elif math.dist(pr_, B_) < 6:
            mid_ = e_[1]
        else:
            mid_ = f"CJ{k_}_{j_['node']}"
            nodes[mid_] = [round(pr_[0], 2), round(pr_[1], 2)]
            edges[k_:k_ + 1] = [[e_[0], mid_, *e_[2:]], [mid_, e_[1], *e_[2:]]]
        n_join_ += 1
        jn_ = j_["node"]
        edges = [[mid_ if x == jn_ else x for x in e[:2]] + e[2:] for e in edges]
        edges = [e for e in edges if e[0] != e[1]]
        nodes.pop(jn_, None)
    print(icao, f"航图补线接到现有滑行网 {n_join_}/{len(chart_fill.get('joins', []))} 处")
    cf_removed = set(chart_fill.get("remove_stands", []))
    stands = [s for s in stands if s["name"] not in cf_removed]
    for s in stands:
        s.update(chart_fill.get("stand_overrides", {}).get(s["name"], {}))
    have_ = {s["name"] for s in stands}
    stands.extend(s for s in chart_fill.get("stands", []) if s["name"] not in have_)
    guide_lines.extend(chart_fill.get("guide_lines", []))

# 隐藏区（航图上的施工区 / 临时停用区，chart_fill 的 hide_areas）：穿过的滑行边、引导线去掉，区内机位删掉，道面在拼缝前挖掉
hide_polys = []
if chart_fill.get("hide_areas"):
    from shapely.geometry import LineString as _LS, Point as _Pt, Polygon as _PG
    hide_polys = [_PG(a["ring"]) for a in chart_fill["hide_areas"]]
    _hit = lambda g: any(h.intersects(g) for h in hide_polys)
    n0_ = len(edges)
    edges = [e for e in edges if not _hit(_LS([nodes[e[0]], nodes[e[1]]]))]
    used_ = {e[0] for e in edges} | {e[1] for e in edges}
    nodes = {k: v for k, v in nodes.items() if k in used_}
    g0_ = len(guide_lines)
    guide_lines = [g for g in guide_lines if len(g["pts"]) < 2 or not _hit(_LS(g["pts"]))]
    m0_ = len(markings)
    _mpts = lambda d: [float(v) for v in re.findall(r"-?\d+\.?\d*", d)]
    markings = [d for d in markings if not (lambda v: len(v) >= 4 and _hit(_LS(list(zip(v[0::2], v[1::2])))))(_mpts(d))]
    s0_ = len(stands)
    stands = [s for s in stands if not _hit(_Pt(s["p"]))]
    print(icao, f"隐藏区 {len(hide_polys)} 块：去掉滑行边 {n0_ - len(edges)}、引导线 {g0_ - len(guide_lines)}、标线 {m0_ - len(markings)}、机位 {s0_ - len(stands)}")

# ---------- DSF 贴地画线 guide_lines_extra ----------
LINE_TYPE_EXTRA = {}  # 没有数字前缀的 lib/airport/lines/*.lin -> 1000+ 自定义 type（目前 4 个机场都没有）
guide_lines_extra, line_stat = [], {}
dsf_path = sys.argv[4] if len(sys.argv) > 4 else os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "..", "input", "gateway_packs", icao, icao + ".txt")
if os.path.exists(dsf_path):
    for defn, is_closed, raw in build_pavement_dsf.read_lines(dsf_path):
        ring = []
        for lon, lat, clon, clat in raw:
            pt = P(lat, lon)
            c = P(clat, clon) if clon is not None else None
            ring.append((pt, c if c != pt else None))
        pts = flatten(ring, is_closed)
        length = sum(math.dist(a, b) for a, b in zip(pts + (pts[:1] if is_closed else []), (pts + (pts[:1] if is_closed else []))[1:]))
        st = line_stat.setdefault(defn, [0, 0.0, ""])
        st[0] += 1; st[1] += length
        base = defn.rsplit("/", 1)[-1]
        if not defn.startswith("lib/airport/lines/"):
            st[2] = "skip:非画线"
            continue
        head = base.split("_", 1)[0]
        typ = int(head) if head.isdigit() else LINE_TYPE_EXTRA.setdefault(base, 1000 + len(LINE_TYPE_EXTRA))
        if typ in ROAD_MARKING_TYPES:
            st[2] = "skip:道路标线 type %d" % typ
            continue
        st[2] = "type %d" % typ
        q = []
        for p_ in map(r1, pts):
            if not q or q[-1] != p_:
                q.append(p_)
        if is_closed and len(q) > 1 and q[0] == q[-1]:
            q.pop()
        if len(q) >= 2:
            guide_lines_extra.append(dict(type=typ, def_=defn, closed=is_closed, pts=q))
    guide_lines_extra = [dict(type=g["type"], **{"def": g["def_"]}, closed=g["closed"], pts=g["pts"]) for g in guide_lines_extra]

# ---------- DSF 贴地道面（只留空侧） ----------
pavement_extra, dsf_stat = [], dict(total=0, kept=0, dropped=0, dropped_m2=0.0, kept_m2=0.0)
if os.path.exists(dsf_path):
    import numpy as np
    dsf_rings = build_pavement_dsf.local_rings(build_pavement_dsf.read_polygons(dsf_path), P)
    pave_flat = [[flatten(r, c) for r, c in shp if len(r) > 1 and c] for shp in chains("110")]
    pave_flat = [[r for r in rs if len(r) > 2] for rs in pave_flat]
    pave_flat = [rs for rs in pave_flat if rs]
    rwy_rects = []
    for r in runways:
        (ax, ay), (bx, by) = (r["ends"][0]["x"], r["ends"][0]["y"]), (r["ends"][1]["x"], r["ends"][1]["y"])
        L_ = math.hypot(bx - ax, by - ay) or 1.0
        nx, ny = -(by - ay) / L_ * r["width"] / 2, (bx - ax) / L_ * r["width"] / 2
        rwy_rects.append([[[ax + nx, ay + ny], [bx + nx, by + ny], [bx - nx, by - ny], [ax - nx, ay - ny]]])
    seg_list = [[nodes[a][0], nodes[a][1], nodes[b][0], nodes[b][1]] for a, b, *_ in edges if a in nodes and b in nodes]
    # 110 自己也可能画了陆侧路面（EGLL 北跑道以北那几块离滑行边 140 m 以上、谁都不挨），只拿"空侧"的 110 当依据，
    # 否则贴着它的陆侧 DSF 会被连带保留。110 的空侧按连通传递：直接沾滑行边/机位/跑道的算空侧，
    # 再把与空侧 110 相交或距离 <= 15 m 的 110 逐轮并进来（ZSAM 那块 30 万 m2 的机坪没有滑行节点和机位，
    # 但和主机坪连着，必须算空侧）。传递只在 110 之间做，DSF 不参与传递，免得经由道路一路连到停车场。
    base_segs = np.vstack([np.asarray(seg_list, float).reshape(-1, 4)] + [build_pavement_dsf._segs(r[0]) for r in rwy_rects])
    base_pts = np.array([s["p"] for s in stands] + list(nodes.values()), float).reshape(-1, 2)
    air = [build_pavement_dsf.airside_keep(rg, base_segs, base_pts, rwy_rects, 15.0)[0] for rg in pave_flat]
    changed = True
    while changed:
        changed = False
        air_rg = [rg for rg, ok in zip(pave_flat, air) if ok]
        if not air_rg:
            break
        a_segs = np.vstack([build_pavement_dsf._segs(r) for rg in air_rg for r in rg])
        a_pts = np.array([rg[0][0] for rg in air_rg], float)
        for k, rg in enumerate(pave_flat):
            if not air[k] and build_pavement_dsf.airside_keep(rg, a_segs, a_pts, air_rg, 15.0)[0]:
                air[k] = changed = True
    pave_n = len(pave_flat)
    pave_flat = [rg for rg, ok in zip(pave_flat, air) if ok]
    dsf_stat["pave110_used"] = "%d/%d" % (len(pave_flat), pave_n)
    for rg in pave_flat + rwy_rects:
        for ring in rg:
            seg_list.append(build_pavement_dsf._segs(ring))
    target_segs = np.vstack([np.atleast_2d(np.asarray(x, float)) for x in seg_list])
    target_pts = np.array([s["p"] for s in stands] + list(nodes.values()) + [rg[0][0] for rg in pave_flat + rwy_rects], float)
    taxi_samples = []  # 滑行边每 2 m 一个采样点，用来量"滑行边在多边形里走了多长"
    for a, b, *_ in edges:
        if a in nodes and b in nodes:
            (ax, ay), (bx, by) = nodes[a], nodes[b]
            k = max(1, int(math.hypot(bx - ax, by - ay) / 2.0))
            taxi_samples += [[ax + (bx - ax) * j / k, ay + (by - ay) * j / k] for j in range(k + 1)]
    taxi_samples = np.array(taxi_samples, float).reshape(-1, 2)
    dsf_stat.update(thin_dropped=0, thin_dropped_m2=0.0)
    for rs in dsf_rings:
        flat = [flatten(r, True) for r in rs]
        flat = [f for f in flat if len(f) > 2]
        if not flat:
            continue
        dsf_stat["total"] += 1
        area = build_pavement_dsf.poly_area(flat)
        keep, _why = build_pavement_dsf.airside_keep(flat, target_segs, target_pts, pave_flat + rwy_rects, 15.0)
        if keep and build_pavement_dsf.mean_width(flat) < 10.0 and not build_pavement_dsf.thin_is_airside(
                flat, taxi_samples, pave_flat + rwy_rects):
            keep = False
            dsf_stat["thin_dropped"] += 1; dsf_stat["thin_dropped_m2"] += area
        if keep:
            pavement_extra.append(" ".join(svg(r, True) for r in rs))
            dsf_stat["kept"] += 1; dsf_stat["kept_m2"] += area
        else:
            dsf_stat["dropped"] += 1; dsf_stat["dropped_m2"] += area
else:
    print("WARN 没有 DSF 文本，pavement_extra 为空：", dsf_path)

pavement_extra.extend(d for d in chart_fill.get("pavement_extra", []) if d)

# ---------- 跑道画在道面之上：扣掉压在跑道上的道面；道肩补成道面（规则见文件头） ----------
from shapely.geometry import LineString as _LS, Polygon as _Poly  # noqa: E402
from shapely.ops import unary_union as _union  # noqa: E402
from shapely.validation import make_valid as _valid  # noqa: E402


def _area_only(g):
    """make_valid 后只留面（可能带出线、点碎片）。"""
    g = _valid(g)
    return _union([x for x in getattr(g, "geoms", [g]) if x.geom_type in ("Polygon", "MultiPolygon")])


def _evenodd(rings):
    """一条 path 的若干闭合环 -> 页面 evenodd 填充出来的区域（环两两异或）。自交环用 make_valid 拆成各个瓣。"""
    g = None
    for r in rings:
        if len(r) < 3:
            continue
        p = _area_only(_Poly(r))
        g = p if g is None else _area_only(g.symmetric_difference(p))
    return g


def _page_rings(d):
    """path 字符串 -> 页面展开后的环（与 SIM.cleanPavePaths 一致）。"""
    import re
    tok = re.findall(r"[MLCZ]|-?\d*\.?\d+(?:e-?\d+)?", d)
    rings, cur, i, cmd = [], None, 0, None
    while i < len(tok):
        if tok[i] in "MLCZ":
            cmd = tok[i]; i += 1
        if cmd == "M":
            cur = [(float(tok[i]), float(tok[i + 1]))]; rings.append(cur); i += 2; cmd = "L"
        elif cmd == "L":
            cur.append((float(tok[i]), float(tok[i + 1]))); i += 2
        elif cmd == "C":
            p0 = cur[-1]; c1 = (float(tok[i]), float(tok[i + 1])); c2 = (float(tok[i + 2]), float(tok[i + 3]))
            p = (float(tok[i + 4]), float(tok[i + 5])); i += 6
            n = max(2, math.ceil((math.dist(p0, c1) + math.dist(c1, c2) + math.dist(c2, p)) / 4))
            for k in range(1, n + 1):
                t = k / n; a, b, c, e = (1 - t) ** 3, 3 * (1 - t) ** 2 * t, 3 * (1 - t) * t * t, t ** 3
                cur.append((a * p0[0] + b * c1[0] + c * c2[0] + e * p[0], a * p0[1] + b * c1[1] + c * c2[1] + e * p[1]))
        elif cmd == "Z":
            cmd = None
        else:
            i += 1
    return [r for r in rings if len(r) >= 3]


def _poly_svg(g):
    """面 -> 折线 path（外环 + 洞，evenodd）；坐标 2 位小数（1 位会让与相邻块的共边错开几厘米）。"""
    out = []
    for pg in getattr(g, "geoms", [g]):
        if pg.geom_type != "Polygon" or pg.area < 0.05:
            continue
        for ring in [pg.exterior] + list(pg.interiors):
            q = []
            for x, y in list(ring.coords)[:-1]:
                p_ = "%.2f %.2f" % (x, y)
                if not q or q[-1] != p_:
                    q.append(p_)
            if len(q) >= 3:
                out.append("M" + "L".join(q) + "Z")
    return " ".join(out)


rwy_geo = []  # (跑道矩形, 跑道)；透明跑道（15）不画在道面上，不参与扣除
for r in runways:
    a_, b_ = (r["ends"][0]["x"], r["ends"][0]["y"]), (r["ends"][1]["x"], r["ends"][1]["y"])
    rwy_geo.append((_LS([a_, b_]).buffer(r["width"] / 2, cap_style="flat"), r))
rwy_cover = _union([g for g, r in rwy_geo if r["surface"] != 15]) if rwy_geo else None
clip_stat = dict(n110=0, ndsf=0, m2=0.0)
# 作者画的洞环（110 / DSF 每条 path 第一个环以外的环，X-Plane 里露出地表）：在改动 path 之前记下，补拼接缝时不往里补
authored_holes = []
for d_ in pavement + pavement_extra:
    for r_ in (_page_rings(d_)[1:] if d_ else []):
        h_ = _area_only(_Poly(r_))
        if not h_.is_empty:
            authored_holes.append(h_)
if rwy_cover is not None and not rwy_cover.is_empty:
    for k in range(len(pavement)):
        if not pavement[k]:
            continue
        # 用页面展开后的几何来扣（不用 flatten 的 2 m 弦）：与相邻块的共边和页面原来画出来的完全一致，扣完不会多出细缝
        g = _evenodd(_page_rings(pavement[k]))
        if g is None or g.is_empty or not g.intersects(rwy_cover):
            continue
        cut = g.intersection(rwy_cover).area
        if cut < 0.5:
            continue
        pavement[k] = _poly_svg(_area_only(g.difference(rwy_cover))) or None   # 整块在跑道里：删
        clip_stat["n110"] += 1; clip_stat["m2"] += cut
    for k, d_ in enumerate(pavement_extra):
        g = _evenodd(_page_rings(d_))
        if g is None or g.is_empty or not g.intersects(rwy_cover):
            continue
        cut = g.intersection(rwy_cover).area
        if cut < 0.5:
            continue
        pavement_extra[k] = _poly_svg(_area_only(g.difference(rwy_cover))) or None
        clip_stat["ndsf"] += 1; clip_stat["m2"] += cut
    pavement = [d for d in pavement if d is not None]
    pavement_extra = [d for d in pavement_extra if d is not None]
# 道肩：跑道两侧各一条，从跑道边线往外 shoulder 米，端到端；交叉跑道处扣掉别的跑道（跑道在道肩之上）
shoulder_m2 = 0.0
for g_, r in rwy_geo:
    sw = r["shoulder"]
    if sw <= 0 or r["surface"] == 15:
        continue
    a_, b_ = (r["ends"][0]["x"], r["ends"][0]["y"]), (r["ends"][1]["x"], r["ends"][1]["y"])
    L_ = math.dist(a_, b_) or 1.0
    ux, uy = (b_[0] - a_[0]) / L_, (b_[1] - a_[1]) / L_
    nx, ny = -uy, ux
    hw = r["width"] / 2
    strips = []
    for sg in (1, -1):
        o1, o2 = sg * hw, sg * (hw + sw)
        strips.append(_Poly([(a_[0] + nx * o1, a_[1] + ny * o1), (b_[0] + nx * o1, b_[1] + ny * o1),
                             (b_[0] + nx * o2, b_[1] + ny * o2), (a_[0] + nx * o2, a_[1] + ny * o2)]))
    sh = _union(strips)
    if rwy_cover is not None:
        sh = _area_only(sh.difference(rwy_cover))
    if not sh.is_empty:
        pavement.append(_poly_svg(sh)); shoulder_m2 += sh.area


# ---------- 拼接缝：相邻道面块之间 <= 2×SEAM_R 宽的缝补成道面 ----------
# 作者的相邻多边形常差几厘米到 1 米没对上（贝塞尔边一侧切成两段、一侧整段，页面按 4 m 展开后弦也不一样），
# 页面上就是穿过滑行道的黑线 / 黑点（WSSS、KJFK 每场几百处）。只补两侧都是道面、宽度不到 1.5 m 的缝，
# 不改任何外缘：闭运算（先胀后缩，尖角用 mitre 保持原样）减去原道面，剩下的就是缝；不补跑道上（跑道在道面下层）。
# 补片往两侧各多铺 0.15 m 压住原道面边，免得补片与原道面共边处抗锯齿各留半个像素的底色。
# 道面几何按页面 SIM.cleanPavePaths 同一套展开算（C 段 n = max(2, ceil(控制多边形长 / 4))），缝才和页面上看到的一致。
SEAM_R = 0.75


import shapely  # noqa: E402
if hide_polys:
    _hu = _union(hide_polys)
    def _clip_hide(d):
        g = _evenodd(_page_rings(d)) if d else None
        if g is None or g.is_empty or not g.intersects(_hu):
            return d
        return _poly_svg(_area_only(g.difference(_hu))) or None
    pavement = [x for x in (_clip_hide(d) for d in pavement) if x]
    pavement_extra = [x for x in (_clip_hide(d) for d in pavement_extra) if x]
seam_stat = dict(n=0, m2=0.0)
_parts = [g for g in (_evenodd(_page_rings(d)) for d in pavement + pavement_extra if d) if g is not None and not g.is_empty]
if _parts:
    U_all = _union(_parts + ([rwy_cover] if rwy_cover is not None and not rwy_cover.is_empty else []))
    U_all = _area_only(shapely.set_precision(U_all, 0.01))
    closed_ = _area_only(shapely.set_precision(U_all.buffer(SEAM_R, join_style="mitre").buffer(-SEAM_R, join_style="mitre"), 0.01))
    seams = _area_only(closed_.difference(U_all))
    seams = [g for g in getattr(seams, "geoms", [seams]) if g.geom_type == "Polygon" and g.area >= 0.05]
    if seams and authored_holes:
        # 作者洞环的细尖头也会被闭运算填上：一半以上落在洞环里的不算缝，不补
        holes_u = _area_only(_union(authored_holes))
        seams = [g for g in seams if g.intersection(holes_u).area < 0.5 * g.area]
    if seams:
        fill = _union([g.buffer(0.15, join_style="mitre") for g in seams])
        if rwy_cover is not None and not rwy_cover.is_empty:
            fill = _area_only(fill.difference(rwy_cover))
        d_ = _poly_svg(fill)
        if d_:
            pavement.append(d_)
            seam_stat.update(n=len(seams), m2=sum(g.area for g in seams))

json.dump(dict(icao=icao, name=name, origin=[lat0, lon0], pavement=pavement, pavement_extra=pavement_extra,
               markings=markings, guide_lines=guide_lines, guide_lines_extra=guide_lines_extra, road_lines=road_lines, runways=runways,
               nodes=nodes, edges=edges, stands=stands, runway_modes=patch.get("runway_modes", {}),
               patch_note=patch.get("note", "")),
          open(out, "w"), separators=(",", ":"))
for d_, (n_, len_, how_) in sorted(line_stat.items(), key=lambda kv: -kv[1][1]):
    print("  LIN %5d 条 %9.0f m  %-60s %s" % (n_, len_, d_, how_))
if "thin_dropped" in dsf_stat:   # 没有 DSF 文本时不打印这行（统计键不全）
    print(icao, "DSF 道面 %(total)d 块：保留 %(kept)d（%(kept_m2).0f m2），剔除 %(dropped)d（%(dropped_m2).0f m2，其中细长服务道 %(thin_dropped)d 块 %(thin_dropped_m2).0f m2）；作依据的 110 %(pave110_used)s" % dsf_stat)
print(icao, "跑道压道面：扣除 110 %(n110)d 块、DSF %(ndsf)d 块，共 %(m2).0f m2" % clip_stat,
      "；道肩补道面 %.0f m2（%s）" % (shoulder_m2, ", ".join("%s %d m" % (r["name"], r["shoulder"]) for r in runways)),
      "；道路标线移出 guide_lines %d 段" % len(road_lines), "；补拼接缝 %(n)d 处 %(m2).0f m2" % seam_stat)
print(icao, name, "pave", len(pavement), "pave_extra", len(pavement_extra), "guide_lines", len(guide_lines), "guide_lines_extra", len(guide_lines_extra), "mark", len(markings), "rwy", len(runways), "nodes", len(nodes),
      "edges", len(edges), "stands", len(stands), "removed", len(removed))
