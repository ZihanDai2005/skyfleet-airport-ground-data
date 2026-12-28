#!/usr/bin/env python3
"""机场周边城市线框（OSM）：道路 / 铁路 / 河流 / 水面轮廓 / 海岸线，裁到机场外扩一圈的方框里，转成机场图同一套平面坐标。

用法：python3 tools/build_osm_context.py RCTP-CHART [--margin 5000] [--refetch]
输入：web/data/layout_<ID>.json（origin、机位、跑道端点，决定范围）
输出：web/data/osmctx_<ID>.json；原始 Overpass 回包缓存在 cache/osmctx_<ICAO>_<box>.json（重跑不重复拉）

坐标与页面 llToXY 一致：x 向东、y 向南（米），以 layout.origin 为原点。
数据 © OpenStreetMap contributors，ODbL；下发时必须带署名。
几何自己做（线段裁剪、按端点串接）；海 / 山纹理的栅格判定用 numpy，DEM 是 AWS Terrain Tiles（terrarium，公开数据），缓存在 cache/dem_terrarium/。
页面只画描边，不填色（12/27 用户定）。
"""
import argparse, json, math, os, subprocess, sys, time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
UA = 'airport-research-script/0.1'

# 道路分级：线宽/亮度在页面按级别给。隧道不画（地面上看不见）；service 只要普通辅路，停车场通道、私家车道太碎不要
ROAD_CLASS = {
    'motorway': 'major', 'trunk': 'major', 'primary': 'major',
    'motorway_link': 'major', 'trunk_link': 'major', 'primary_link': 'major',
    'secondary': 'mid', 'tertiary': 'mid', 'secondary_link': 'mid', 'tertiary_link': 'mid',
    'residential': 'minor', 'unclassified': 'minor', 'living_street': 'minor', 'service': 'minor', 'pedestrian': 'minor',
}
SKIP_SERVICE = {'parking_aisle', 'driveway', 'drive-through', 'emergency_access'}
RAIL = {'rail', 'light_rail', 'subway', 'narrow_gauge', 'monorail'}
RIVER = {'river': 'river', 'canal': 'river', 'stream': 'stream', 'drain': 'stream', 'ditch': 'stream'}


def curl(url, data, tries=4):
    for k in range(tries):
        r = subprocess.run(['curl', '-sS', '-m', '300', '-A', UA, '-w', '%{http_code}', '--data-urlencode', data, url],
                           capture_output=True, text=True)
        if r.stdout[-3:] == '200':
            return r.stdout[:-3]
        print(f'  overpass {r.stdout[-3:]} {r.stderr.strip()[:120]}，{20 * (k + 1)} 秒后重试', file=sys.stderr)
        time.sleep(20 * (k + 1))
    sys.exit('overpass 拉取失败')


def extent(L):
    xs, ys = [], []
    for s in L['stands']:
        p = s.get('p') or [s.get('x'), s.get('y')]
        xs.append(p[0]); ys.append(p[1])
    for r in L['runways']:
        for e in r['ends']:
            xs.append(e['x']); ys.append(e['y'])
    return min(xs), min(ys), max(xs), max(ys)


# ── 几何 ────────────────────────────────────────────────────────────────
def clip_seg(a, b, box):
    """Liang–Barsky：线段 ab 裁到 box，返回 (t0, t1) 或 None"""
    x0, y0, x1, y1 = box
    dx, dy = b[0] - a[0], b[1] - a[1]
    t0, t1 = 0.0, 1.0
    for p, q in ((-dx, a[0] - x0), (dx, x1 - a[0]), (-dy, a[1] - y0), (dy, y1 - a[1])):
        if p == 0:
            if q < 0: return None
            continue
        t = q / p
        if p < 0:
            if t > t1: return None
            t0 = max(t0, t)
        else:
            if t < t0: return None
            t1 = min(t1, t)
    return (t0, t1) if t0 <= t1 else None


def clip_line(pts, box):
    """折线裁到 box，返回框内的若干段"""
    out, cur = [], []
    lerp = lambda a, b, t: (a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t)
    for a, b in zip(pts, pts[1:]):
        c = clip_seg(a, b, box)
        if not c:
            if cur: out.append(cur); cur = []
            continue
        p, q = lerp(a, b, c[0]), lerp(a, b, c[1])
        if not cur: cur = [p]
        elif (cur[-1][0] - p[0]) ** 2 + (cur[-1][1] - p[1]) ** 2 > 1e-6:
            out.append(cur); cur = [p]
        cur.append(q)
        if c[1] < 1:
            out.append(cur); cur = []
    if cur: out.append(cur)
    return [s for s in out if len(s) >= 2]


def simplify(pts, tol):
    """Douglas–Peucker（迭代）"""
    if len(pts) < 3: return pts
    keep = [False] * len(pts); keep[0] = keep[-1] = True
    st = [(0, len(pts) - 1)]
    while st:
        i, j = st.pop()
        ax, ay = pts[i]; bx, by = pts[j]
        dx, dy = bx - ax, by - ay; L2 = dx * dx + dy * dy
        dm, km = -1, -1
        for k in range(i + 1, j):
            px, py = pts[k]
            if L2 == 0: d = (px - ax) ** 2 + (py - ay) ** 2
            else:
                t = max(0, min(1, ((px - ax) * dx + (py - ay) * dy) / L2))
                d = (px - ax - t * dx) ** 2 + (py - ay - t * dy) ** 2
            if d > dm: dm, km = d, k
        if dm > tol * tol:
            keep[km] = True; st += [(i, km), (km, j)]
    return [p for p, k in zip(pts, keep) if k]


def chain(lines):
    """按端点把线串起来（端点重合即连，必要时反转）。端点建索引，O(n)；只在恰好两条线相接的端点上连，路口（3 条以上）不连"""
    key = lambda p: (round(p[0], 2), round(p[1], 2))
    lines = [list(l) for l in lines if len(l) >= 2]
    at = {}
    for i, l in enumerate(lines):
        at.setdefault(key(l[0]), []).append(i); at.setdefault(key(l[-1]), []).append(i)
    used, out = set(), []

    def grow(cur, me):
        while True:
            k = key(cur[-1])
            nb = [j for j in at.get(k, []) if j not in used]
            if len(at.get(k, [])) != 2 or not nb or k == key(cur[0]): return cur
            j = nb[0]; used.add(j); l = lines[j]
            cur += (l if key(l[0]) == k else l[::-1])[1:]

    for i, l in enumerate(lines):
        if i in used: continue
        used.add(i)
        cur = grow(list(l), i)
        cur = grow(cur[::-1], i)
        out.append(cur)
    return out


# ── 海和山的波浪线纹理（12/28 用户：山和海铺规则的波浪线，不然空荡荡的）────────────────────
# 远景下海面、山区没有道路，空着不好看。这里只生成真实折线（App 原生端不认 SVG pattern），页面只描边不填色。
# 判定都在一张 RES 米的栅格上做：
#   海 = OSM 海岸线围出来的海侧（海岸线方向约定：陆地在左、海在右），离海岸 / 任何线要素太近的格子不铺；
#   山 = DEM（AWS Terrain Tiles terrarium，公开数据，缓存在 cache/dem_terrarium/）坡度够陡、起伏够大、并且附近没有道路的地方。
#        判不准（平地、城区、路网里）一律不铺。
#   海 = 连续的长波浪行（12/28 用户第二轮：断开的短纹组不连贯、太僵硬）：近岸大致平行于海岸线、离岸越远越水平；
#        波长、振幅沿行按低频噪声慢变，相邻行相位错开并漂移，只在碰到海岸 / 道路 / 河流的避让区时断开；
#   山 = 错位的短纹组：尖的三角折线（一排小山尖 /\/\/\），每行画 seg 个周期、断 gap 个周期，相邻行错开半组。
# 线条数量按「最远缩放（整框 ≈ 一屏，约 20 m/屏幕点）能看出纹理」的最少量给，近处不加密。
RES = 20.0                      # 判定栅格（米）
SEA = dict(row=260.0, wl=560.0, amp=30.0, step=9, var=0.3, wobble=0.16, coast_smooth=1200.0, follow=0.0, straight_rows=6, coast_gap=100.0, line_gap=120.0)
# row 行距 / wl 波长 / amp 振幅（米，波长:振幅 ≈ 16，波峰平缓）；step 每个波长几个点；var 波长、振幅沿行慢变的幅度（±30%）；
# wobble 行本身随低频噪声起伏（× 行距）；coast_smooth 海岸线平滑尺度（米）；follow 近岸行跟海岸走向的比例（1 = 完全平行，
# 斜得太多时正弦的一侧几乎躺平、看着像台阶，所以只跟一半）；straight_rows 离岸至少几行才拉成水平；
# coast_gap 离海岸线、line_gap 离码头路 / 河口多远才铺
HILL = dict(row=260.0, wl=180.0, amp=85.0, seg=3, gap=1, step=2, slope=0.07, relief=35.0, road_gap=40.0, smooth=2.0)
# 山尖：wl 一个山尖宽、amp 山尖高（米），step=2 即只有山脚和山尖两个点；
# slope 平滑后坡度下限；relief 600 m 窗口内起伏下限（米）；road_gap 离道路 / 铁路 / 池塘多远才算没人的山（溪流不挡）
DEM_Z = 13
DEM_URL = 'https://s3.amazonaws.com/elevation-tiles-prod/terrarium/{z}/{x}/{y}.png'


def _png_rgb(path):
    """8 位 RGB 非隔行 PNG → (H, W, 3) int 数组（terrarium 瓦片就是这种）。只用 zlib + numpy"""
    import struct, zlib
    import numpy as np
    b = open(path, 'rb').read()
    if b[:8] != b'\x89PNG\r\n\x1a\n': raise ValueError('not png: ' + path)
    i, idat, W, H = 8, b'', 0, 0
    while i < len(b):
        n, = struct.unpack('>I', b[i:i + 4]); t = b[i + 4:i + 8]; d = b[i + 8:i + 8 + n]; i += 12 + n
        if t == b'IHDR':
            W, H, bd, ct, _, _, il = struct.unpack('>IIBBBBB', d)
            if (bd, ct, il) != (8, 2, 0): raise ValueError(f'unsupported png {bd} {ct} {il}: {path}')
        elif t == b'IDAT': idat += d
    raw = np.frombuffer(zlib.decompress(idat), np.uint8).reshape(H, 1 + W * 3)
    out = np.zeros((H, W * 3), np.int32)
    zero = np.zeros(W * 3, np.int32)
    for y in range(H):
        f, s, prev = raw[y, 0], raw[y, 1:].astype(np.int32), out[y - 1] if y else zero
        if f == 0: out[y] = s; continue
        if f == 2: out[y] = (s + prev) & 255; continue
        r = [0] * (W * 3); sl, pl = s.tolist(), prev.tolist()
        for x in range(W * 3):
            a = r[x - 3] if x >= 3 else 0; up = pl[x]; c = pl[x - 3] if x >= 3 else 0
            if f == 1: p = a
            elif f == 3: p = (a + up) >> 1
            else:
                pa, pb, pc = abs(up - c), abs(a - c), abs(a + up - 2 * c)
                p = a if pa <= pb and pa <= pc else (up if pb <= pc else c)
            r[x] = (sl[x] + p) & 255
        out[y] = r
    return out.reshape(H, W, 3)


def dem_grid(lat0, lon0, kx, ky, xs, ys):
    """格心 (xs × ys) 的海拔（米），terrarium z13 瓦片双线性插值；瓦片缺了就下载到 cache/dem_terrarium/"""
    import numpy as np
    X, Y = np.meshgrid(xs, ys)
    lon, lat = lon0 + X / kx, lat0 - Y / ky
    n = 2 ** DEM_Z
    px = (lon + 180) / 360 * n * 256
    py = (1 - np.arcsinh(np.tan(np.radians(lat))) / np.pi) / 2 * n * 256
    tx0, ty0, tx1, ty1 = int(px.min() // 256), int(py.min() // 256), int(px.max() // 256) + 1, int(py.max() // 256) + 1
    M = np.zeros(((ty1 - ty0 + 1) * 256, (tx1 - tx0 + 1) * 256))
    d = os.path.join(ROOT, 'cache', 'dem_terrarium'); os.makedirs(d, exist_ok=True)
    for tx in range(tx0, tx1 + 1):
        for ty in range(ty0, ty1 + 1):
            p = os.path.join(d, f'{DEM_Z}_{tx}_{ty}.png')
            if not os.path.exists(p):
                r = subprocess.run(['curl', '-sS', '-f', '-m', '60', '-A', UA, '-o', p, DEM_URL.format(z=DEM_Z, x=tx, y=ty)])
                if r.returncode: sys.exit(f'DEM 瓦片下载失败 {tx},{ty}')
            a = _png_rgb(p)
            M[(ty - ty0) * 256:(ty - ty0 + 1) * 256, (tx - tx0) * 256:(tx - tx0 + 1) * 256] = a[..., 0] * 256 + a[..., 1] + a[..., 2] / 256 - 32768
    u, v = px - tx0 * 256 - 0.5, py - ty0 * 256 - 0.5
    i0, j0 = np.floor(u).astype(int), np.floor(v).astype(int); fu, fv = u - i0, v - j0
    return (M[j0, i0] * (1 - fu) * (1 - fv) + M[j0, i0 + 1] * fu * (1 - fv) + M[j0 + 1, i0] * (1 - fu) * fv + M[j0 + 1, i0 + 1] * fu * fv)


class Grid:
    def __init__(self, box):
        import numpy as np
        self.x0, self.y0 = box[0], box[1]
        self.W, self.H = int(math.ceil((box[2] - box[0]) / RES)), int(math.ceil((box[3] - box[1]) / RES))
        self.xs = self.x0 + (np.arange(self.W) + 0.5) * RES
        self.ys = self.y0 + (np.arange(self.H) + 0.5) * RES

    def cell(self, x, y):
        import numpy as np
        i = np.clip(((np.asarray(x) - self.x0) // RES).astype(int), 0, self.W - 1)
        j = np.clip(((np.asarray(y) - self.y0) // RES).astype(int), 0, self.H - 1)
        return j, i

    def burn(self, mask, lines):
        """折线经过的格子置 True（按半格步长采样，结果至少 8 连通，4 连通的漫水过不去）"""
        import numpy as np
        for l in lines:
            p = np.asarray(l, float)
            if len(p) < 2: continue
            a, b = p[:-1], p[1:]
            L = np.hypot(*(b - a).T); k = np.maximum(1, np.ceil(L / (RES / 2))).astype(int)
            t = np.concatenate([np.arange(kk) / kk for kk in k]); s = np.repeat(np.arange(len(a)), k)
            q = a[s] + (b[s] - a[s]) * t[:, None]
            q = np.vstack([q, p[-1:]])
            i = np.floor((q[:, 0] - self.x0) / RES).astype(int); j = np.floor((q[:, 1] - self.y0) / RES).astype(int)
            m = (i >= 0) & (i < self.W) & (j >= 0) & (j < self.H)          # 框外的点丢掉（不能夹到边上的格子）
            mask[j[m], i[m]] = True


def dilate(mask, r):
    """圆盘膨胀，半径 r 格"""
    import numpy as np
    r = int(math.ceil(r)); out = mask.copy(); H, W = mask.shape
    for dj in range(-r, r + 1):
        for di in range(-r, r + 1):
            if (dj or di) and dj * dj + di * di <= r * r:
                out[max(0, dj):H + min(0, dj), max(0, di):W + min(0, di)] |= mask[max(0, -dj):H + min(0, -dj), max(0, -di):W + min(0, -di)]
    return out


def box_filter(a, r):
    """(2r+1)² 方窗均值（积分图）"""
    import numpy as np
    H, W = a.shape; p = np.pad(a, r, mode='edge'); c = np.pad(p.cumsum(0).cumsum(1), ((1, 0), (1, 0)))
    k = 2 * r + 1
    return (c[k:k + H, k:k + W] - c[0:H, k:k + W] - c[k:k + H, 0:W] + c[0:H, 0:W]) / (k * k)


def sea_mask(G, coast_raw, box):
    """海岸线把框切成几块，按海岸线两侧投票定哪几块是海（右手边 = 海）。没有海岸线 → 没有海"""
    import numpy as np
    from collections import deque
    if not coast_raw: return np.zeros((G.H, G.W), bool)
    bar = np.zeros((G.H, G.W), bool)
    clipped = [s for c in coast_raw for s in clip_line(c, box)]
    G.burn(bar, clipped)
    lab = np.full((G.H, G.W), -1, np.int32); nlab = 0
    free = ~bar
    flat_free, flat_lab, W, H = free.ravel(), lab.ravel(), G.W, G.H
    for start in np.flatnonzero(flat_free):
        if flat_lab[start] >= 0: continue
        flat_lab[start] = nlab; dq = deque([start])
        while dq:
            c = dq.popleft(); y, x = divmod(c, W)
            for nb, ok in ((c - 1, x > 0), (c + 1, x < W - 1), (c - W, y > 0), (c + W, y < H - 1)):
                if ok and flat_free[nb] and flat_lab[nb] < 0: flat_lab[nb] = nlab; dq.append(nb)
        nlab += 1
    vote = np.zeros(nlab)
    for s in clipped:
        for a, b in zip(s, s[1:]):
            dx, dy = b[0] - a[0], b[1] - a[1]; L = math.hypot(dx, dy)
            if L < 1: continue
            nx, ny = -dy / L, dx / L               # x 东 y 南：前进方向的右手边 = (-dy, dx)
            mx, my = (a[0] + b[0]) / 2, (a[1] + b[1]) / 2
            for sg in (1, -1):
                for off in (1.5 * RES, 3 * RES):
                    j, i = G.cell(mx + sg * nx * off, my + sg * ny * off)
                    if lab[j, i] >= 0: vote[lab[j, i]] += sg * L
    sea = np.zeros((G.H, G.W), bool)
    for k in range(nlab):
        if vote[k] > 0: sea |= lab == k
    return sea


def _noise(seed, x, y, sx, sy):
    """平滑值噪声（-1..1）：sx × sy 米一格的随机格点，余弦插值。确定性（同 seed 同结果）"""
    import numpy as np
    gx, gy = np.asarray(x, float) / sx, np.asarray(y, float) / sy
    ix, iy = np.floor(gx).astype(np.int64), np.floor(gy).astype(np.int64)
    fx, fy = gx - ix, gy - iy
    fx, fy = (1 - np.cos(np.pi * fx)) / 2, (1 - np.cos(np.pi * fy)) / 2
    def h(i, j):
        v = (i * 374761393 + j * 668265263 + seed * 2246822519) & 0xFFFFFFFF
        v = ((v ^ (v >> 13)) * 1274126177) & 0xFFFFFFFF
        return ((v ^ (v >> 16)) & 0xFFFF) / 32767.5 - 1
    return (h(ix, iy) * (1 - fx) * (1 - fy) + h(ix + 1, iy) * fx * (1 - fy) + h(ix, iy + 1) * (1 - fx) * fy + h(ix + 1, iy + 1) * fx * fy)


def _smooth1d(v, r):
    import numpy as np
    for _ in range(3):
        p = np.pad(v, r, mode='edge'); c = np.concatenate([[0], np.cumsum(p)])
        v = (c[2 * r + 1:] - c[:-2 * r - 1]) / (2 * r + 1)
    return v


def sea_rows(G, sea, ok):
    """海面连续波浪行。
    行族 y_k(x) = 海岸基线 c(x) 往海里平移 k 个行距，并随 k 慢慢拉直成水平：y_k = (1-t_k)·c(x) + t_k·c̄ + 离岸方向·k·行距。
    c(x) 是每一列海面格子数折算出的海岸位置再大尺度平滑（海在北就是海面的南沿，海在南反之），c̄ 是它的均值。
    t_k 每行最多涨 Δt，Δt 按「相邻两行间距不小于 0.6 行距」反推，所以行与行之间不会交叉；
    行的低频起伏用同一张二维噪声场（相邻行起伏几乎一样，也不会交叉），波浪振幅 × 2 远小于最小行距。"""
    import numpy as np
    S = SEA
    if not sea.any(): return []
    cnt = sea.sum(0).astype(float)                   # 每列海面格子数
    ys = np.arange(G.H)
    rows_w_sea = (sea * ys[:, None]).sum(0) / np.maximum(cnt, 1)
    land_y = ((~sea) * ys[:, None]).sum(0) / np.maximum(G.H - cnt, 1)
    north = (rows_w_sea[cnt > 0] < land_y[cnt > 0]).mean() >= 0.5        # 海大体在北（y 小）
    off = -1.0 if north else 1.0                                          # 离岸方向（y 的正负）
    edge = np.where(north, G.y0 + cnt * RES, G.y0 + (G.H - cnt) * RES)   # 列上的海岸位置（海面压到一头的厚度）
    has = cnt > 0
    if has.sum() < 2: edge[:] = edge[has].mean() if has.any() else G.y0
    else: edge = np.interp(np.arange(G.W), np.flatnonzero(has), edge[has])
    c = _smooth1d(edge, max(1, int(S['coast_smooth'] / RES / 2)))
    cbar = float(c[has].mean()) if has.any() else float(c.mean())
    c = cbar + S['follow'] * (c - cbar)
    B = np.abs(c - cbar)[has].max() if has.any() else 0.0
    dt = min(1.0 / S['straight_rows'], 0.4 * S['row'] / B) if B > 1 else 1.0
    step = S['wl'] / S['step'] * (1 - S['var'])       # 按最短波长取采样间距
    xs = np.arange(G.x0, G.x0 + G.W * RES + step, step)
    cx = np.interp(xs, G.xs, c)
    span = G.H * RES + 2 * B + 4 * S['row']
    kmax = int(span / S['row']) + 2
    out = []
    for k in range(-kmax, kmax + 1):
        t = min(1.0, max(0, k) * dt)
        y = (1 - t) * cx + t * cbar + off * k * S['row']
        y = y + S['wobble'] * S['row'] * _noise(11, xs, y, 3200, 2600)
        if y.max() < G.y0 - S['row'] or y.min() > G.y0 + G.H * RES + S['row']: continue
        # 波浪沿行的弧长走、沿行的法向起伏（行是斜的，只在 y 方向起伏会把波形拉歪成台阶状）
        dy = np.gradient(y, xs); nrm = np.hypot(1, dy)
        sarc = np.concatenate([[0], np.cumsum(np.diff(xs) * (nrm[1:] + nrm[:-1]) / 2)])
        # 波长 / 振幅沿行慢变：噪声在 y 方向尺度短，相邻行的调制不同步 → 相位自然错开、漂移
        lam = S['wl'] * (1 + S['var'] * _noise(23, xs, y, 2200, 700))
        amp = S['amp'] * (1 + S['var'] * _noise(37, xs, y, 1900, 650))
        ph = np.concatenate([[0], np.cumsum(2 * np.pi * np.diff(sarc) / ((lam[1:] + lam[:-1]) / 2))])
        ph += 2 * np.pi * (0.5 + 0.5 * _noise(41, 0, k * 1.0, 1, 3.3))   # 行间相位偏移
        w = amp * np.sin(ph)
        xx, yy = xs - w * dy / nrm, y + w / nrm
        xm, ym = (xx[:-1] + xx[1:]) / 2, (yy[:-1] + yy[1:]) / 2
        inb = lambda X, Y: (X >= G.x0) & (X <= G.x0 + G.W * RES) & (Y >= G.y0) & (Y <= G.y0 + G.H * RES)
        j, i = G.cell(xx, yy); gv = inb(xx, yy) & ok[j, i]
        j, i = G.cell(xm, ym); gm = inb(xm, ym) & ok[j, i]
        good = gv.copy(); good[:-1] &= gm; good[1:] &= gm
        # 连续可画的点串；两端收到波浪过零处（端头干净），短于一个波长的不要
        zc = np.flatnonzero(np.diff(np.sign(np.sin(ph))) != 0)        # 过零点在 zc 与 zc+1 之间
        idx = np.flatnonzero(good)
        if not len(idx): continue
        brk = np.flatnonzero(np.diff(idx) > 1)
        for a_, b_ in zip(np.r_[idx[0], idx[brk + 1]], np.r_[idx[brk], idx[-1]]):
            za = zc[(zc >= a_) & (zc < b_)]
            if len(za) < 2: continue
            a2, b2 = za[0] + 1, za[-1]
            if sarc[b2] - sarc[a2] < S['wl']: continue
            out.append([(float(xx[q]), float(yy[q])) for q in range(a2, b2 + 1)])
    return out


def peak_rows(G, ok, P):
    """山：在 ok 格子上铺东西向的错位短纹组，尖三角（山尖朝北）。
    每行 seg 个周期一组、组间断 gap 个周期，相邻行错开半组；一组里压到不可铺的格子就在那里断开，
    断点收到山脚处，不足一个山尖的碎段不要"""
    import numpy as np
    wl, A, n, seg = P['wl'], P['amp'], P['step'], P['seg']
    period = (seg + P['gap']) * wl
    xe, ye = G.x0 + G.W * RES, G.y0 + G.H * RES
    unit = n                                          # 收边的粒度（点数）：一个山尖
    min_k = n                                         # 至少一个完整周期（山：单个山尖也留，山里路多，两个连着的放不下）
    out, row, y = [], 0, G.y0 + P['row'] / 2
    while y < ye:
        sh = (row % 2) * period / 2
        k0 = int(math.floor((G.x0 - sh) / period)) - 1
        while True:
            xa = sh + k0 * period; k0 += 1
            if xa > xe: break
            m = np.arange(seg * n + 1)
            xsamp = xa + m * (wl / n)
            ysamp = y - A * (m % 2)                        # 山尖朝北（y 向南，减 = 往上）
            # 顶点和各段中点都要落在可铺格子里（山尖的斜边长，只查顶点会跨过道路）
            xm, ym = (xsamp[:-1] + xsamp[1:]) / 2, (ysamp[:-1] + ysamp[1:]) / 2
            inb = lambda X: (X >= G.x0) & (X <= xe)
            j, i = G.cell(xsamp, ysamp); gv = inb(xsamp) & ok[j, i]
            j, i = G.cell(xm, ym); gm = inb(xm) & ok[j, i]
            good = gv.copy(); good[:-1] &= gm; good[1:] &= gm
            run = []
            for idx in list(np.flatnonzero(good)) + [None]:
                if idx is not None and run and idx == run[-1] + 1: run.append(idx); continue
                if run:
                    a_ = int(math.ceil(run[0] / unit) * unit); b_ = int(math.floor(run[-1] / unit) * unit)
                    if b_ - a_ >= min_k: out.append([(float(xsamp[q]), float(ysamp[q])) for q in range(a_, b_ + 1)])
                run = [idx] if idx is not None else []
        y += P['row']; row += 1
    return out


def hill_mask(G, E, sea):
    """山：平滑 DEM 上坡度够陡、600 m 窗口里起伏够大的地方（台地缓坡、池塘埂这种小起伏不算）"""
    import numpy as np
    H = HILL
    Es = E.copy()
    for _ in range(3): Es = box_filter(Es, int(H['smooth']))          # 三次方窗 ≈ 高斯
    gy, gx = np.gradient(Es, RES)
    slope = box_filter(np.hypot(gx, gy), 5)
    r = int(300 / RES)
    def slide(a, fn):          # 窗口内最大 / 最小（分离近似，步长 2 格）
        o = a.copy()
        for ax in (0, 1):
            p = np.pad(o, [(r, r) if k == ax else (0, 0) for k in range(2)], mode='edge')
            o = fn(np.stack([np.take(p, range(q, q + a.shape[ax]), axis=ax) for q in range(0, 2 * r + 1, 2)]), axis=0)
        return o
    relief = slide(Es, np.max) - slide(Es, np.min)
    hill = (slope > H['slope']) & (relief > H['relief']) & ~sea
    return dilate(~dilate(~hill, 2), 4)                  # 开运算去掉零星小块，再外扩一点把山脚接上


def textures(lat0, lon0, kx, ky, box, coast_raw, line_sets, water_rings):
    import numpy as np
    G = Grid(box)
    sea = sea_mask(G, coast_raw, box)
    roads = np.zeros((G.H, G.W), bool)
    G.burn(roads, [l for k in ('major', 'mid', 'minor', 'rail') for l in line_sets[k]])
    wet = np.zeros((G.H, G.W), bool)
    G.burn(wet, [l for k in ('river', 'stream') for l in line_sets[k]] + water_rings)
    coastm = np.zeros((G.H, G.W), bool)
    G.burn(coastm, [s for c in coast_raw for s in clip_line(c, box)])
    # 海：离海岸、码头 / 防波堤上的路、河口都留一圈空，波浪不贴线
    sea_block = dilate(coastm, SEA['coast_gap'] / RES) | dilate(roads | wet, SEA['line_gap'] / RES)
    waves = sea_rows(G, sea, sea & ~sea_block)
    E = dem_grid(lat0, lon0, kx, ky, G.xs, G.ys)
    pond = np.zeros((G.H, G.W), bool)
    G.burn(pond, list(line_sets['river']) + water_rings)
    hill_block = dilate(roads | pond, HILL['road_gap'] / RES) | dilate(sea | coastm, 200 / RES)
    hill_area = hill_mask(G, E, sea)
    hills = peak_rows(G, hill_area & ~hill_block, HILL)
    return waves, hills, dict(sea_km2=float(sea.sum()) * RES * RES / 1e6, hill_km2=float(hill_area.sum()) * RES * RES / 1e6)


# ── 主流程 ──────────────────────────────────────────────────────────────
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('id')
    ap.add_argument('--margin', type=float, default=5000, help='机场范围（机位+跑道端）向外扩多少米')
    ap.add_argument('--refetch', action='store_true')
    a = ap.parse_args()
    L = json.load(open(os.path.join(ROOT, 'web/data', f'layout_{a.id}.json')))
    lat0, lon0 = L['origin']
    kx, ky = 111320 * math.cos(math.radians(lat0)), 110540
    ex = extent(L)
    box = (ex[0] - a.margin, ex[1] - a.margin, ex[2] + a.margin, ex[3] + a.margin)       # y 向南
    # 经纬度框（多拉 300 m，裁剪时再精确裁）
    s, n = lat0 - (box[3] + 300) / ky, lat0 - (box[1] - 300) / ky
    w, e = lon0 + (box[0] - 300) / kx, lon0 + (box[2] + 300) / kx
    bb = f'{s:.5f},{w:.5f},{n:.5f},{e:.5f}'
    icao = L.get('icao') or a.id.split('-')[0]
    os.makedirs(os.path.join(ROOT, 'cache'), exist_ok=True)
    cp = os.path.join(ROOT, 'cache', f'osmctx_{icao}_{bb.replace(",", "_")}.json')
    if a.refetch or not os.path.exists(cp):
        q = f"""[out:json][timeout:240];
(
  way["highway"~"^(motorway|trunk|primary|secondary|tertiary|motorway_link|trunk_link|primary_link|secondary_link|tertiary_link|residential|unclassified|living_street|service|pedestrian)$"]({bb});
  way["railway"~"^(rail|light_rail|subway|narrow_gauge|monorail)$"]({bb});
  way["waterway"~"^(river|canal|stream|drain|ditch)$"]({bb});
  way["natural"="water"]({bb}); relation["natural"="water"]({bb});
  way["waterway"="riverbank"]({bb}); way["landuse"~"^(reservoir|basin)$"]({bb});
  way["natural"="coastline"]({bb});
);
out geom qt;"""
        print(f'拉取 Overpass {bb} …')
        txt = curl('https://overpass-api.de/api/interpreter', 'data=' + q)
        open(cp, 'w').write(txt)
    D = json.load(open(cp))

    toXY = lambda geom: [((g['lon'] - lon0) * kx, -(g['lat'] - lat0) * ky) for g in geom if g]
    lines = {k: [] for k in ('major', 'mid', 'minor', 'rail', 'river', 'stream')}
    water_ways, coast = [], []
    for el in D['elements']:
        t = el.get('tags', {})
        if el['type'] == 'way':
            g = toXY(el.get('geometry') or [])
            if len(g) < 2: continue
            if t.get('natural') == 'coastline': coast.append(g); continue
            if t.get('natural') == 'water' or t.get('waterway') == 'riverbank' or t.get('landuse') in ('reservoir', 'basin'):
                water_ways.append([g]); continue
            if t.get('tunnel') in ('yes', 'building_passage', 'culvert') or t.get('layer', '0').startswith('-'):
                continue
            hw, rw, ww = t.get('highway'), t.get('railway'), t.get('waterway')
            if hw in ROAD_CLASS:
                if hw == 'service' and t.get('service') in SKIP_SERVICE: continue
                if t.get('area') == 'yes': continue
                lines[ROAD_CLASS[hw]].append(g)
            elif rw in RAIL: lines['rail'].append(g)
            elif ww in RIVER: lines[RIVER[ww]].append(g)
        elif el['type'] == 'relation':
            outer = [toXY(m.get('geometry') or []) for m in el.get('members', []) if m.get('type') == 'way' and m.get('role') in ('outer', '')]
            inner = [toXY(m.get('geometry') or []) for m in el.get('members', []) if m.get('type') == 'way' and m.get('role') == 'inner']
            rings = chain(outer) + chain(inner)
            if t.get('natural') == 'water' or t.get('waterway') == 'riverbank' or t.get('landuse') in ('reservoir', 'basin'):
                water_ways.append(rings)

    q = lambda v: round(v * 2) / 2           # 0.5 m 量化
    flat = lambda pts: [c for p in pts for c in (q(p[0]), q(p[1]))]
    tol = {'major': 2.5, 'mid': 2.5, 'minor': 2.5, 'rail': 2.5, 'river': 3, 'stream': 3}
    out_lines = {}
    for k, ls in lines.items():
        arr = []
        for l in chain(ls) if k not in ('river', 'stream') else ls:
            for seg in clip_line(l, box):
                seg = simplify(seg, tol[k])
                if len(seg) >= 2: arr.append(flat(seg))
        out_lines[k] = arr

    def clip_ring_bbox_ok(r):     # 水面环：只要和框相交就整环保留（多边形填充不需要精确裁，页面会用框遮罩）
        xs = [p[0] for p in r]; ys = [p[1] for p in r]
        return not (max(xs) < box[0] or min(xs) > box[2] or max(ys) < box[1] or min(ys) > box[3])
    water = []
    for rings in water_ways:
        for r in rings:
            if len(r) >= 4 and clip_ring_bbox_ok(r):
                water.append(flat(simplify(r, 2)))

    coast_out = []
    for c in chain(coast):
        for seg in clip_line(c, box):
            coast_out.append(flat(simplify(seg, 2)))

    raw_lines = {k: chain(ls) if k not in ('river', 'stream') else ls for k, ls in lines.items()}
    waves, hills, st = textures(lat0, lon0, kx, ky, box, coast, raw_lines, [r for rings in water_ways for r in rings])
    tex = {'sea': [flat(simplify(l, 1.0)) for l in waves], 'hill': [flat(l) for l in hills]}

    res = {'id': a.id, 'icao': icao, 'origin': L['origin'], 'box': [q(v) for v in box], 'margin': a.margin,
           'extent': [q(v) for v in ex], 'lines': out_lines, 'water': water, 'coast': coast_out, 'tex': tex,
           'attribution': '© OpenStreetMap contributors (ODbL)', 'fetched': time.strftime('%Y-%m-%d', time.gmtime(os.path.getmtime(cp)))}
    op = os.path.join(ROOT, 'web/data', f'osmctx_{a.id}.json')
    json.dump(res, open(op, 'w'), separators=(',', ':'))
    n = {k: (len(v), sum(len(x) for x in v) // 2) for k, v in out_lines.items()}
    print(f'{op}  {os.path.getsize(op) / 1024:.0f} KB  box {box[2]-box[0]:.0f}×{box[3]-box[1]:.0f} m')
    print('  lines(条, 点):', n)
    print(f'  water {len(water)}  coast {len(coast_out)}')
    print(f"  纹理：海 {st['sea_km2']:.1f} km² → {len(tex['sea'])} 条 {sum(len(x) for x in tex['sea']) // 2} 点；"
          f"山 {st['hill_km2']:.1f} km² → {len(tex['hill'])} 条 {sum(len(x) for x in tex['hill']) // 2} 点")


if __name__ == '__main__':
    main()
