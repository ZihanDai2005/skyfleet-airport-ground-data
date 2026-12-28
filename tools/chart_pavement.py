"""航图布局的道面多边形：航图（海岛 / 建筑 / 跑道，几何精确）+ 卫星图（判道面 / 草地，定航图没画的外缘）+ X-Plane 机场边界（挡场外道路）。

用法：chart_pavement.py charts/<ICAO>.json      输出 config['pavement_out']（路径字符串数组，本地米制坐标），chart_layout.py 读入 layout.pavement

为什么要合成：eAIP 机场图只画草地「海岛」的轮廓、建筑和跑道，道面是「剩下的底色」，外缘不画（滑行道直接开到机坪、机坪贴着航站楼），
单靠航图围不出道面；X-Plane 的道面与航图海岛差得远（RCTP 中位 51 m）。卫星图能分出道面和草地，但颜色有噪声、分不清场内外。
步骤：
  1. 卫星瓦片拼成本地米制栅格（config.satellite：etiles.json 目录，瓦片带经纬度范围）
  2. 训练样本取自本场数据：滑行线 / 机位引入线上的像素 = 道面，航图海岛内缩 6 m = 草地；
     两类各拟合 4 簇高斯（RGB、饱和度、超绿指数，2.4 m 平均），按似然比打分
  3. 严阈值（score > 0）全场用；宽阈值（score > apron_loose）只在机位引入线 / 机位点 apron_radius_m 以内用（浅色混凝土与枯草相近）
  4. 去掉航图海岛、建筑；限在 apt.dat 130 机场边界内；开运算（半径 open_radius_m）断开窄路，只留与滑行线 / 引入线连通的部分，
     再按原掩码还原边缘（不把拐角磨圆）；填 < 1500 m² 的小洞（飞机、文字、标线）
  5. 海岛边上 4 m 以内的缝补成道面，矢量化（亚像素等值线 + 1 m 抽稀），再精确减去海岛、建筑、跑道（跑道另画）
卫星图只用来判断哪里是道面，不分发影像本身。
"""
import json, math, os, re, sys
import numpy as np
from PIL import Image, ImageDraw
from scipy import ndimage
from scipy.cluster.vq import kmeans2
from shapely.geometry import LineString, Polygon, MultiPolygon
from shapely.ops import unary_union, polygonize
from skimage import measure

cfg_path = sys.argv[1]
cfg = json.load(open(cfg_path))
base = os.path.dirname(os.path.abspath(cfg_path))
rel = lambda p: p if p.startswith('/') else os.path.join(base, p)
PC = cfg.get('pavement', {})
R = PC.get('res_m', 0.8)
V = json.load(open(rel(cfg['vectors'])))
A = json.load(open(rel(cfg['out'])))['affine']
LC = json.load(open(rel(cfg['layout_out'])))
lat0, lon0 = LC['origin']
KX, KY = math.cos(math.radians(lat0)) * 111320, 110540
ap = lambda p: (A[0] * p[0] + A[1] * p[1] + A[2], A[3] * p[0] + A[4] * p[1] + A[5])
st_edge = cfg['styles']['edge']

# 人工切线（config.pavement.cut_lines）：没有任何矢量数据把道面和旁边的工地 / 路分开时，对着卫星影像描的边线，只参与矢量面切分。
# 每条带 note 写明依据；两端各伸出面边界几米（悬空段 polygonize 会忽略）
MANUAL_CUT = [LineString(l['pts']) for l in PC.get('cut_lines', []) if len(l.get('pts', [])) >= 2]
# 人工填平区（config.pavement.fill_polys）：按定稿直接算道面的多边形（工地填成机坪、把折线外缘拉直），不经卫星投票。
# 每块带 note 写明依据和谁定的；不许压楼、海岛、跑道（后面统一扣掉）
MANUAL_FILL = [Polygon(f['pts']).buffer(0) for f in PC.get('fill_polys', []) if len(f.get('pts', [])) >= 3]
# ---------- 航图：海岛、建筑、跑道 ----------
raw = [LineString([ap(q) for q in s]) for p in V['paths'] if p['op'] == st_edge['op'] and p['sc'] == st_edge['sc'] and p['w'] == st_edge['w'] and not p['dash']
       for s in p['subs'] if len(s) >= 2]
rwys = []
for r in LC['runways']:
    a, b = r['ends']; dx, dy = b['x'] - a['x'], b['y'] - a['y']; l = math.hypot(dx, dy); n = (-dy / l * r['width'] / 2, dx / l * r['width'] / 2)
    rwys.append(Polygon([(a['x'] + n[0], a['y'] + n[1]), (b['x'] + n[0], b['y'] + n[1]), (b['x'] - n[0], b['y'] - n[1]), (a['x'] - n[0], a['y'] - n[1])]))
# 跑道两侧边在航图上不画边线，紧贴跑道的草带因此围不成闭合面；把跑道矩形边线也加进来一起闭合，跑道本身那个面后面排除
faces = [f for f in polygonize(unary_union(raw + [LineString(list(g.exterior.coords)) for g in rwys])) if not any(f.intersection(g).area > 0.5 * f.area for g in rwys)]
lines = [l['pts'] for l in LC['net_lines'] if l['kind'] != 'runway']
guides = [g['pts'] for g in LC['guide_lines']]
seedgeom = unary_union([LineString(c) for c in lines + guides])
islands = [f for f in faces if f.intersection(seedgeom).length < 1 and 300 < f.area < 300000]     # 闭合、里面没有滑行线的面 = 草地海岛
bld = []
for p in V['paths']:
    if p['op'] in ('B', 'f') and p['fc'] in ([0, 0, 0], [0.0, 0.0, 0.0]):
        for s_ in p['subs']:
            if len(s_) >= 3:
                g = Polygon([ap(q) for q in s_])
                if g.is_valid and g.area > 300: bld.append(g)                                   # 小块是文字
# OSM 楼体（features_<ID>.json，同一原点）：航站楼、货站等。机坪一直铺到楼前，楼本身不是道面
obld, tbld, jbl = [], [], []     # tbld：航站楼 / 机库，楼前就是机坪；jbl：廊桥折线
if PC.get('features') and os.path.exists(rel(PC['features'])):
    FE = json.load(open(rel(PC['features'])))
    if FE.get('origin') == LC['origin']:
        for b_ in FE.get('buildings', []):
            for r_ in b_.get('rings', []):
                g = Polygon(r_).buffer(0)
                if g.area > 100:
                    obld.append(g)
                    if b_.get('kind') in ('terminal', 'hangar'): tbld.append(g)
        jbl = [j_['pts'] for j_ in FE.get('jet_bridges', []) if len(j_.get('pts', [])) >= 2]
# 同一栋楼航图和 OSM 都有（重叠 / 并集 > 0.5）：像素判定两份都扣；矢量阶段（切面、扣楼）只用一份，见 dupP_ 的取舍
dupP_ = [(g, h) for g in obld for h in bld if g.intersects(h) and g.intersection(h).area / max(1e-6, g.union(h).area) > 0.5]
bld = bld + obld
# ---------- apt.dat 机场边界 ----------
bnd = []
if PC.get('boundary_dat'):
    rows = [l.split() for l in open(rel(PC['boundary_dat']), encoding='utf-8', errors='replace')]
    for i, t in enumerate(rows):
        if t and t[0] == '130':
            ring = []
            for u in rows[i + 1:]:
                if not u or u[0] not in ('111', '112', '113', '114', '115', '116'): break
                ring.append(((float(u[2]) - lon0) * KX, -(float(u[1]) - lat0) * KY))
                if u[0] in ('113', '114', '115', '116'): bnd.append(ring); ring = []

# ---------- 卫星栅格 ----------
allx = [q[0] for c in lines + guides for q in c] + [e['x'] for r in LC['runways'] for e in r['ends']]
ally = [q[1] for c in lines + guides for q in c] + [e['y'] for r in LC['runways'] for e in r['ends']]
M = 300
x0, y0, x1, y1 = min(allx) - M, min(ally) - M, max(allx) + M, max(ally) + M
W, H = int((x1 - x0) / R), int((y1 - y0) / R)
T = lambda p: ((p[0] - x0) / R, (p[1] - y0) / R)
xs = x0 + (np.arange(W) + 0.5) * R; ys = y0 + (np.arange(H) + 0.5) * R
lon = lon0 + xs / KX; lat = lat0 - ys / KY
sat = np.zeros((H, W, 3), np.uint8); have = np.zeros((H, W), bool)
SD = rel(PC['satellite'])
for t in json.load(open(os.path.join(SD, 'etiles.json')))['tiles']:
    ci = np.where((lon >= t['w']) & (lon < t['e']))[0]; ri = np.where((lat >= t['s']) & (lat < t['n']))[0]
    if not len(ci) or not len(ri): continue
    im = np.asarray(Image.open(os.path.join(SD, t['file'])).convert('RGB')); th, tw = im.shape[:2]
    px = np.minimum(tw - 1, ((lon[ci] - t['w']) / (t['e'] - t['w']) * tw).astype(int))
    py = np.minimum(th - 1, ((t['n'] - lat[ri]) / (t['n'] - t['s']) * th).astype(int))
    sat[np.ix_(ri, ci)] = im[np.ix_(py, px)]; have[np.ix_(ri, ci)] = True

def rast(fn):
    im = Image.new('L', (W, H), 0); fn(ImageDraw.Draw(im)); return np.array(im) > 0
isl = rast(lambda d: [d.polygon([T(q) for q in f.exterior.coords], fill=1) for f in islands])
bl = rast(lambda d: [d.polygon([T(q) for q in g.exterior.coords], fill=1) for g in bld])
inb = rast(lambda d: [d.polygon([T(q) for q in r], fill=1) for r in bnd]) if bnd else np.ones((H, W), bool)
rw = rast(lambda d: [d.polygon([T(q) for q in g.exterior.coords], fill=1) for g in rwys])
seed = rast(lambda d: [d.line([T(q) for q in c], fill=1, width=2) for c in lines + guides])
gl = rast(lambda d: [d.line([T(q) for q in c], fill=1, width=2) for c in guides] + [d.ellipse([T(s['p'])[0] - 2, T(s['p'])[1] - 2, T(s['p'])[0] + 2, T(s['p'])[1] + 2], fill=1) for s in LC['stands']])

# ---------- 分类 ----------
f = sat.astype(np.float32)
f = np.stack([ndimage.uniform_filter(f[..., k], 3) for k in range(3)], -1)
mx, mn = f.max(-1), f.min(-1)
# 纹理：草地粗糙、混凝土 / 沥青平整（浅色混凝土和枯草颜色接近，只能靠纹理分）。亮度局部标准差，3×3 与 9×9 两个尺度
lum = sat.astype(np.float32).mean(-1)
def lstd(k):
    m1 = ndimage.uniform_filter(lum, k); m2 = ndimage.uniform_filter(lum * lum, k)
    return np.sqrt(np.maximum(0, m2 - m1 * m1))
feat = np.stack([f[..., 0], f[..., 1], f[..., 2], 100 * (mx - mn) / (mx + 1), 2 * f[..., 1] - f[..., 0] - f[..., 2], 3 * lstd(3), 3 * lstd(9)], -1)
pav_s = rast(lambda d: [d.line([T(q) for q in c], fill=1, width=3) for c in lines + guides]) & have
grs_s = rast(lambda d: [d.polygon([T(q) for q in g.exterior.coords], fill=1) for f_ in islands for g in [f_.buffer(-6)] if not g.is_empty and g.geom_type == 'Polygon']) & have
def fit(X, k):
    rng = np.random.default_rng(1); X = X[rng.choice(len(X), min(len(X), 60000), replace=False)]
    C, lab = kmeans2(X, k, seed=1, minit='++')
    out = []
    for i in range(k):
        Z = X[lab == i]
        if len(Z) < 50: continue
        cov = np.cov(Z.T) + np.eye(X.shape[1])
        out.append((Z.mean(0), np.linalg.inv(cov), np.linalg.slogdet(cov)[1], len(Z) / len(X)))
    return out
def ll(X, comps):
    return np.logaddexp.reduce(np.stack([np.log(w) - 0.5 * (np.einsum('ij,jk,ik->i', X - m, ic, X - m) + ld) for m, ic, ld, w in comps]), 0)
Cp, Cg = fit(feat[pav_s], 4), fit(feat[grs_s], 4)
fl = feat.reshape(-1, feat.shape[-1]); score = np.empty(len(fl), np.float32)
for a in range(0, len(fl), 2_000_000): score[a:a + 2_000_000] = ll(fl[a:a + 2_000_000], Cp) - ll(fl[a:a + 2_000_000], Cg)
score = score.reshape(H, W)
print('分类：样本上道面判对 %.3f，草地判对 %.3f' % ((score[pav_s] > 0).mean(), (score[grs_s] <= 0).mean()))

# ---------- 掩码 ----------
sm = ndimage.uniform_filter(score, 5)                                  # 4 m 平均后的得分，判「明确是草」
pq = lambda m_, q: float(np.percentile(sm[m_], q))
print('平滑得分：道面样本 P1 %.1f P5 %.1f，草地样本 P50 %.1f P90 %.1f' % (pq(pav_s, 1), pq(pav_s, 5), pq(grs_s, 50), pq(grs_s, 90)))

apr = ndimage.distance_transform_edt(~gl) * R <= PC.get('apron_radius_m', 45)
# 线旁区：滑行线 taxi_zone_m 内、引入线 / 机位 apron_radius_m 内。浅色混凝土与枯草颜色接近，单像素分类在这里漏判多；
# 区内只要 4 m 平均得分不低于「已知道面样本的 P2」（即明确是草才排除）就算道面。区外仍用严阈值
tx = rast(lambda d: [d.line([T(q) for q in c], fill=1, width=2) for c in lines])
zone = (ndimage.distance_transform_edt(~tx) * R <= PC.get('taxi_zone_m', 12)) | apr
G_TH = PC.get('grass_th', pq(pav_s, 2))
print('线旁区明确草地阈值 %.1f' % G_TH)
def path_rings(d):
    # SVG 路径（M / L / C / Z，绝对坐标）→ 折线环；三次贝塞尔按 12 段展开
    toks = re.findall(r'[MLCZ]|-?[0-9.]+(?:e-?[0-9]+)?', d); rings, cur, i, cmd = [], [], 0, None
    num = lambda: float(toks[i])
    while i < len(toks):
        t = toks[i]
        if t in 'MLCZ':
            cmd = t; i += 1
            if t == 'Z':
                if len(cur) >= 3: rings.append(cur)
                cur = []
            elif t == 'M' and cur:
                if len(cur) >= 3: rings.append(cur)
                cur = []
            continue
        if cmd in ('M', 'L'):
            cur.append((float(toks[i]), float(toks[i + 1]))); i += 2
        elif cmd == 'C':
            c1 = (float(toks[i]), float(toks[i + 1])); c2 = (float(toks[i + 2]), float(toks[i + 3])); b = (float(toks[i + 4]), float(toks[i + 5])); i += 6
            a = cur[-1]
            for k in range(1, 13):
                u = k / 12; v = 1 - u
                cur.append((v ** 3 * a[0] + 3 * v * v * u * c1[0] + 3 * v * u * u * c2[0] + u ** 3 * b[0], v ** 3 * a[1] + 3 * v * v * u * c1[1] + 3 * v * u * u * c2[1] + u ** 3 * b[1]))
        else: i += 1
    if len(cur) >= 3: rings.append(cur)
    return rings
# X-Plane 道面（同场 apt.dat 生成的布局，已展开贝塞尔）：机坪外缘和卫星图对得上，内部草岛是旧版布局、对不上。
# 所以只把它当「候选区」：区内不是明确草地就算道面；内部草岛以航图海岛为准（后面精确减掉）
xpl = np.zeros((H, W), bool); xplFull = None
if PC.get('xplane_layout') and os.path.exists(rel(PC['xplane_layout'])):
    XL = json.load(open(rel(PC['xplane_layout'])))
    if XL.get('origin') == LC['origin']:
        for d_ in XL.get('pavement', []) + XL.get('pavement_extra', []):
            acc_ = np.zeros((H, W), bool)
            for pts_ in path_rings(d_):
                pts_ = [T(q) for q in pts_]
                if len(pts_) >= 3: acc_ ^= rast(lambda d: d.polygon(pts_, fill=1))    # evenodd：洞
            xpl |= acc_
        # X-Plane 外缘画得比实际略松：内缩 xplane_inset_m 再用，外缘交给卫星图
        xplFull = xpl.copy()
        xpl = ndimage.binary_erosion(xpl, iterations=max(0, int(PC.get('xplane_inset_m', 2) / R)))
    print('X-Plane 候选区 %.2f km²' % (xpl.sum() * R * R / 1e6))
G_TH_XP = PC.get('grass_th_xplane', pq(grs_s, 50))     # X-Plane 机坪区内：低于草地样本中位才算草，外缘跟 X-Plane 的直线走
print('X-Plane 区明确草地阈值 %.1f' % G_TH_XP)
# 停着的飞机（接近白）和阴影（接近黑）不是草：线旁区 / X-Plane 区里这类像素也算道面候选（草地不会这么亮或这么暗）
lum5 = ndimage.uniform_filter(lum, 5)
# 阴影：暗且几乎不带颜色（RCTP 华航维修坪机库前阴影亮度 37–72、饱和度 5–20；草地亮度 80–140、饱和度 25–55）。
# 以前只认亮度 < 45 的纯黑，机库前的阴影被判成草，机坪边缘被啃进去 10–20 m、锯齿状
sat5 = ndimage.uniform_filter(mx - mn, 5)
# 调试：PAVE_NPZ=文件 PAVE_WIN=x0,y0,x1,y1 时，把窗口内各步的掩码存下来，查某处是哪一步丢的
_DBG = {}
def dbg(name, arr):
    if not os.environ.get('PAVE_NPZ'): return
    x0_, y0_, x1_, y1_ = map(float, os.environ.get('PAVE_WIN', '-700,-520,-430,-270').split(','))
    (c0, r0), (c1, r1) = T((x0_, y0_)), T((x1_, y1_))
    _DBG[name] = np.asarray(arr)[int(r0):int(r1), int(c0):int(c1)].copy()
    np.savez_compressed(os.environ['PAVE_NPZ'], **_DBG)
shadow = (lum5 < PC.get('shadow_lum', 80)) & (sat5 < PC.get('shadow_sat', 25))
odd = (lum5 > PC.get('bright_lum', 200)) | (lum5 < PC.get('dark_lum', 45)) | shadow
# 新铺的浅色混凝土（RCTP 三航站楼西侧停机坪）亮、几乎无色，分类器的道面样本多是深色沥青，判不成道面。
# 滑行线 conc_near_m 以内、亮度 > conc_lum 且饱和度 < conc_sat 的算道面候选；更远的浅色屋顶不受影响，航图 / OSM 楼体照样精确扣掉
# 航站楼 / 机库 conc_bld_m 以内也算：在建航站楼前的新机坪航图里还没有滑行线和机位（RCTP 三航站楼北廊前沿 12/22 自检）
tbm = rast(lambda d: [d.polygon([T(q) for q in g.exterior.coords], fill=1) for g in tbld]) if tbld else np.zeros((H, W), bool)
conc = (lum5 > PC.get('conc_lum', 140)) & (sat5 < PC.get('conc_sat', 18)) & (ndimage.distance_transform_edt(~seed) * R <= PC.get('conc_near_m', 100))
if tbm.any():
    # 楼前：离楼 conc_bld_m 以内、从滑行线绕开楼体走 conc_bld_geo_m 以内（楼背面的陆侧道路绕不过来）、够亮，饱和度放宽到 conc_bld_sat（新混凝土偏米色）
    from skimage.graph import MCP_Geometric
    dtb_ = ndimage.distance_transform_edt(~tbm) * R
    lb_, nb_ = ndimage.label(dtb_ <= PC.get('conc_bld_geo_m', 200))
    for sl_ in ndimage.find_objects(lb_):
        sub_t = tbm[sl_]; sub_s = seed[sl_] & ~sub_t
        if not sub_s.any(): continue
        g_, _ = MCP_Geometric(np.where(sub_t, np.inf, 1.0), fully_connected=True).find_costs(np.argwhere(sub_s))
        cand_ = (g_ * R <= PC.get('conc_bld_geo_m', 200)) & (dtb_[sl_] <= PC.get('conc_bld_m', 60)) & ~sub_t
        conc[sl_] |= cand_ & (lum5[sl_] > PC.get('conc_lum', 140)) & (sat5[sl_] < PC.get('conc_bld_sat', 26))
m = (conc | (score > 0) | ((score > PC.get('apron_loose', -4)) & apr) | (zone & ((sm > G_TH) | odd)) | (xpl & ((sm > G_TH_XP) | odd))) & have & inb & ~isl & ~bl
dbg('m0', m); dbg('conc', conc); dbg('odd', odd)
# 滑行线两侧 taxi_core_half_m 内必是道面（飞机就在这上面滑；取 ICAO C 类滑行道最小宽 15 m 的一半，比本场实际窄），
# 补上停在滑行道上的飞机和阴影造成的缺口；航图海岛、建筑照样精确扣掉
tcore = (ndimage.distance_transform_edt(~tx) * R <= PC.get('taxi_core_half_m', 7.5)) & ~isl & ~bl
m = ndimage.binary_closing(m) | rw | tcore
RO = max(1, int(round(PC.get('open_radius_m', 8) / R)))
disk = np.hypot(*np.mgrid[-RO:RO + 1, -RO:RO + 1]) <= RO
op = ndimage.binary_opening(m, structure=disk)
lab, _ = ndimage.label(op); ids = np.unique(lab[seed & op]); core = np.isin(lab, ids[ids > 0])
res = m & ndimage.binary_dilation(ndimage.binary_dilation(core, structure=disk), iterations=2)
lab2, _ = ndimage.label(res); ids2 = np.unique(lab2[core]); res = np.isin(lab2, ids2[ids2 > 0])
dbg('res1', res)
holes = ndimage.binary_fill_holes(res) & ~res
hl, hn = ndimage.label(holes)
if hn:
    sizes = ndimage.sum(holes, hl, range(1, hn + 1)) * R * R
    # 小洞多是飞机、标线、文字，填上；但航图没画的小草坪（卫星图明确是草，洞内得分中位 < 草地样本中位）不填
    med = ndimage.median(sm, hl, range(1, hn + 1))
    fill_ids = 1 + np.where((sizes < PC.get('fill_hole_m2', 1500)) & (np.asarray(med) > pq(grs_s, 50)))[0]
    res |= np.isin(hl, fill_ids) & ~isl & ~bl
# 航图里海岛轮廓就是道面边：道面与海岛之间 island_gap_m 以内的缝都是道面（卫星图常把道肩、浅色边条判成草）。
# 海岛是闭合且内无滑行线的面，场外草地不是海岛，所以不会往场外长
GAP = PC.get('island_gap_m', 15)
d_isl = ndimage.distance_transform_edt(~isl) * R
res |= (d_isl <= GAP) & (ndimage.distance_transform_edt(~res) * R <= GAP) & ~isl & ~bl & inb
# 楼前同理：道面与楼（航图建筑、OSM 楼体）之间 bldg_gap_m 以内、不是明确草地的缝补成道面。
# 楼前有登机桥阴影、车道、地面设备，卫星图判得一截一截，外缘绕着阴影走（12/22 自检：航站楼前 10 处锯齿）
BG = PC.get('bldg_gap_m', 30)
near_b = ndimage.distance_transform_edt(~bl) * R <= BG
grass_b = (sm < pq(grs_s, 50)) & ~odd
res |= near_b & (ndimage.distance_transform_edt(~res) * R <= BG) & ~grass_b & ~isl & ~bl & inb
dbg('res_gap', res)
# 外缘去噪：先闭后开，去掉卫星像素噪声造成的毛刺和小豁口；滑行线保底区、跑道不受影响
# 闭运算半径大一些（edge_close_m）：机坪上停放的地面设备在卫星图里是暗块，会在机坪边上咬出 10–20 m 的豁口；
# 开运算半径小（edge_open_m），免得把窄滑行道削窄
disk_ = lambda m_: np.hypot(*np.mgrid[-m_:m_ + 1, -m_:m_ + 1]) <= m_
EC, EO = max(1, int(round(PC.get('edge_close_m', 12) / R))), max(1, int(round(PC.get('edge_open_m', 5) / R)))
res = ndimage.binary_opening(ndimage.binary_closing(np.pad(res, EC), structure=disk_(EC))[EC:-EC, EC:-EC], structure=disk_(EO)) | tcore | rw
res &= ~isl & ~bl
dbg('res_oc', res)
# X-Plane 外缘以外只靠卫星图加出来的部分：沿外缘的细条（宽 < 2×ext_open_m）是卫星像素噪声（施工地、车辆、草地边），
# 外缘按 X-Plane 的直线走；成片的（X-Plane 没画的新机坪）才保留。滑行线保底区、跑道不受影响
if xplFull is not None and xplFull.any():
    ext = res & ~xplFull & ~tcore & ~rw
    EX = max(1, int(round(PC.get('ext_open_m', 10) / R)))
    keep = ndimage.binary_opening(np.pad(ext, EX), structure=disk_(EX))[EX:-EX, EX:-EX]
    keep = ndimage.binary_dilation(keep, structure=disk_(EX)) & ext       # 保留的大块恢复原边缘
    res = (res & ~ext) | keep
dbg('res_xpl', res)
# 明确是草的成片区域（得分低于草地样本中位、连片 > grass_patch_m2）最后再扣掉：航图没画的小草坪不会被闭运算 / 线旁区规则吃进来。
# 已知道面样本里得分这么低的不到 1%。滑行线保底区、跑道不扣
gc = ndimage.binary_opening((sm < pq(grs_s, 50)) & ~odd, structure=disk_(max(1, int(2 / R))))     # 阴影、停着的飞机不是草
gl_, gn_ = ndimage.label(gc)
if gn_:
    gs_ = ndimage.sum(gc, gl_, range(1, gn_ + 1)) * R * R
    gc = np.isin(gl_, 1 + np.where(gs_ > PC.get('grass_patch_m2', 200))[0])
    res &= ~(gc & ~tcore & ~rw)
dbg('res_grass', res)
# 航图滑行道边线外侧的细条：从滑行线 / 引入线出发、不穿过任何航图边线走到某处的路程比直线距离绕远很多（> 1.5 倍 + 20 m）或走不到，
# 那处在边线外侧。边线外侧的成片道面是真的（RCTP 三航站楼前、东侧维修坪停着飞机，航图边线只标滑行道边），保留；
# 宽度不到 2×edge_strip_m 的细条是卫星图在草带、服务道路边上判出来的锯齿（12/22 用户指出），切掉，外缘改沿航图边线走。
# 边线本身那几个像素不算外侧；滑行线保底区、跑道不动
if PC.get('edge_barrier', True):
    import time; t_ = time.time()
    from skimage.graph import MCP_Geometric
    bar = rast(lambda d: [d.line([T(q) for q in l.coords], fill=1, width=2) for l in raw])
    pas = res & ~bar
    starts = np.argwhere(seed & pas)
    geo, _ = MCP_Geometric(np.where(pas, 1.0, np.inf), fully_connected=True).find_costs(starts)
    euc = ndimage.distance_transform_edt(~(seed & pas))
    behind = pas & ~tcore & ~rw & ~(geo <= 1.5 * euc + PC.get('edge_detour_m', 20) / R)
    ES = max(1, int(round(PC.get('edge_strip_m', 12) / R)))
    big = ndimage.binary_opening(np.pad(behind, ES), structure=disk_(ES))[ES:-ES, ES:-ES]
    big = ndimage.binary_dilation(big, structure=disk_(ES)) & behind
    # 滑行道边线和草地海岛之间的道肩（RCTP 约 12 m）两侧都是航图矢量线，不是锯齿，保留
    strip = behind & ~big & ~(d_isl <= GAP)
    res &= ~strip
    dbg('res_strip', res)
    lab_, _ = ndimage.label(res); ids_ = np.unique(lab_[seed & res]); res = np.isin(lab_, ids_[ids_ > 0])
    print('航图边线外侧：成片保留 %.3f km²，细条切掉 %.3f km²（%.0f s）' % (big.sum() * R * R / 1e6, strip.sum() * R * R / 1e6, time.time() - t_))
# 最终形状清理：去掉宽度 < 2×final_clean_m 的尖刺和缺口（卫星外缘与 X-Plane 直边、航图边线交接处会留几米的小桩 / 小豁口，12/22 用户指出）。
# 先闭后开（闭运算 pad 防贴边），滑行线保底区、跑道并回；海岛、建筑矢量化后再精确扣
FC = max(1, int(round(PC.get('final_clean_m', 3) / R)))
res = ndimage.binary_opening(ndimage.binary_closing(np.pad(res, FC), structure=disk_(FC))[FC:-FC, FC:-FC], structure=disk_(FC)) | tcore | rw
lab_, _ = ndimage.label(res); ids_ = np.unique(lab_[seed & res]); res = np.isin(lab_, ids_[ids_ > 0])
# 外缘平滑分两档：沿矢量依据（航图边线 / 海岛 / 建筑 / 跑道 / X-Plane 外形 / 滑行线保底区）4 m 以内用小半径，保住拐角；
# 只靠卫星图定的外缘用大半径（smooth_sat_px），压掉阴影、车辆造成的来回抖动
sup_r = rast(lambda d: [d.line([T(q) for q in l.coords], fill=1, width=2) for l in raw]
             + [d.line([T(q) for q in g.exterior.coords], fill=1, width=2) for g in islands + bld + rwys])
if xplFull is not None: sup_r |= xplFull ^ ndimage.binary_erosion(xplFull)
sup_r |= tcore ^ ndimage.binary_erosion(tcore)
near_sup = ndimage.distance_transform_edt(~sup_r) * R <= 4
f_small = ndimage.gaussian_filter(res.astype(np.float32), PC.get('smooth_px', 3.0))
f_big = ndimage.gaussian_filter(res.astype(np.float32), PC.get('smooth_sat_px', 7.0))
wgt = ndimage.gaussian_filter(near_sup.astype(np.float32), 3)
field = wgt * f_small + (1 - wgt) * f_big

# ---------- 矢量化 ----------
def field_to_poly(fld):
    # 等值线（0.5）→ 多边形。等值线有外环也有洞：按嵌套深度的奇偶分（被偶数个更大的环包住 = 道面，奇数个 = 洞）
    polys = []
    for c in measure.find_contours(np.pad(fld, 1), 0.5):
        pts = [(x0 + (cx - 1 + 0.5) * R, y0 + (cy - 1 + 0.5) * R) for cy, cx in c]
        if len(pts) < 4: continue
        g = Polygon(pts).buffer(0)
        if g.area >= 50: polys.append(g)
    polys.sort(key=lambda g: -g.area)
    add, sub = [], []
    for k, g in enumerate(polys):
        pt = g.representative_point()
        depth = sum(1 for h in polys[:k] if h.contains(pt))
        (add if depth % 2 == 0 else sub).append(g)
    return unary_union(add).difference(unary_union(sub)) if sub else unary_union(add)
U = field_to_poly(field)
U = U.simplify(PC.get('simplify_m', 1.0), preserve_topology=True)
U = U.difference(unary_union(islands + bld + rwys)).buffer(0)
if PC.get('vector_faces', True):
    # 外缘只取矢量线：航图边线、海岛、建筑（航图 + OSM）、跑道、X-Plane 道面外形、apt.dat 机场边界一起切成闭合面，
    # 每个面按上面的像素判定（res）投票：道面像素占比 > face_paved 算道面。这样每段外缘都是某条真实矢量线，
    # 不会有卫星图像素带来的锯齿、圆包（12/22 自检：像素等值线外缘平滑后仍有 100 处来回抖动）。
    # 再并上滑行线两侧保底带和跑道、扣掉海岛和建筑。占比在 0.3–0.7 之间的大面说明矢量线没把道面和草地分开，列出来人工看
    xr_ = []
    if PC.get('xplane_layout') and os.path.exists(rel(PC['xplane_layout'])):
        XL_ = json.load(open(rel(PC['xplane_layout'])))
        if XL_.get('origin') == LC['origin']: xr_ = [r for d_ in XL_.get('pavement', []) + XL_.get('pavement_extra', []) for r in path_rings(d_)]
    # 同一栋楼两份轮廓只留一份：两份混用外缘会在两条线之间来回跳（12/22 自检：北廊前沿 5 m 台阶、西南角 3.6 m 回折）。
    # 留哪份按卫星定：各自独有的那块里像素更像道面的那份是画偏了（压到了机坪上），丢掉。固定只留 OSM 不行：
    # 有的 OSM 楼整体偏了十几米，真楼顶反倒成了空面被补成道面（RCTP (814,-1178)，12/22）
    def pvfrac_(x):
        x = x.buffer(0)
        ps_ = [p for p in getattr(x, 'geoms', [x]) if p.geom_type == 'Polygon' and p.area > 1]
        if not ps_ or x.area < 5: return None
        mk_ = rast(lambda d: [d.polygon([T(q) for q in p.exterior.coords], fill=1) for p in ps_]) & have
        return float((score[mk_] > 0).mean()) if mk_.sum() else None
    drop_ = set()
    for g, h in dupP_:
        fa_, fb_ = pvfrac_(g.difference(h)), pvfrac_(h.difference(g))
        if fa_ is None and fb_ is None: d_ = h
        elif fb_ is None: d_ = g if fa_ > 0.5 else h
        elif fa_ is None: d_ = h if fb_ > 0.5 else g
        else: d_ = g if fa_ > fb_ else h
        drop_.add(id(d_))
        c_ = g.representative_point()
        print('重复楼 (%d,%d)：OSM 独有部分像道面 %s、航图独有部分 %s → 用%s' % (c_.x, c_.y, '-' if fa_ is None else '%.2f' % fa_, '-' if fb_ is None else '%.2f' % fb_, '航图' if d_ is g else ' OSM'))
    bld_cut = [x for x in bld if id(x) not in drop_]
    cut = raw + [LineString(list(g.exterior.coords)) for g in islands + bld_cut + rwys] + [LineString(list(r) + [r[0]]) for r in xr_ if len(r) >= 3] \
        + [LineString(list(r) + [r[0]]) for r in bnd if len(r) >= 3] + MANUAL_CUT
    faces_ = list(polygonize(unary_union(cut)))
    # 判不清的面里用的卫星外缘：先按 face_reg_m 开闭（压掉台阶、阴影、车辆），再抽稀 face_simplify_m，成几段长直线
    FR_ = max(1, int(round(PC.get('face_reg_m', 25) / R)))
    # 机位上停着飞机、廊桥架在道面上：引入线 / 机位点 guide_fill_m 以内（不含海岛、建筑）按道面算。
    # 否则廊桥把近机位前沿切成一个个小口袋，开运算整块抹掉，外缘成斜楔（12/22 自检：一航站楼北廊前沿）
    res2 = res | ((ndimage.distance_transform_edt(~gl) * R <= PC.get('guide_fill_m', 18)) & ~isl & ~bl & have)
    # 廊桥架在机坪上：廊桥和它的影子 jb_fill_m 以内算道面。否则廊桥处是一道 8 m 以上的缺口，规整后外缘在每座廊桥处凹进一个 40 多米的 V（RCTP 三航站楼北廊 12/22 自检）
    if jbl:
        jbm = rast(lambda d: [d.line([T(q) for q in c], fill=1, width=2) for c in jbl])
        res2 |= (ndimage.distance_transform_edt(~jbm) * R <= PC.get('jb_fill_m', 10)) & ~isl & ~bl & have
    # 四周全是道面和楼的小口袋（廊桥、车辆、影子，没有矢量数据的新廊桥也一样）算道面，大半是草的除外。
    # 三航站楼北廊的粉色廊桥没有 OSM 数据，饱和度高判成非道面，规整后外缘在每座廊桥处凹进一个 V（12/22 自检）
    ref_ = res2 | bl
    pk_, npk_ = ndimage.label(ndimage.binary_fill_holes(ref_) & ~ref_)
    if npk_:
        ar_ = ndimage.sum(np.ones_like(pk_), pk_, index=np.arange(1, npk_ + 1)) * R * R
        # 是不是草按颜色看（绿通道明显高于红、蓝），不用得分：粉色廊桥、车辆的得分也低，按得分会被当成草
        sg_ = sat.astype(np.int16); green_ = (sg_[..., 1] > sg_[..., 0] + 4) & (sg_[..., 1] > sg_[..., 2] + 8)
        gr_ = ndimage.mean(green_.astype(np.float32), pk_, index=np.arange(1, npk_ + 1))
        keep_ = np.where((ar_ <= PC.get('pocket_m2', 2500)) & (gr_ < 0.3))[0] + 1
        res2 |= np.isin(pk_, keep_) & ~isl & have
    reg = ndimage.binary_closing(np.pad(res2, FR_), structure=disk_(FR_))[FR_:-FR_, FR_:-FR_]
    reg &= ndimage.binary_dilation(res2, structure=disk_(max(1, int(round(4 / R)))))     # 闭运算只补小缺口，不许越过 4 m 以上的空当（三航站楼北廊角上曾盖到路面上）
    # 开运算把楼当实心：贴着楼立面的窄道面带（三航站楼北廊前 7 m 浅色混凝土）在楼这一侧本来就到头了，不该被当成细条削掉；
    # 以前只削掉一段，外缘在立面前来回 5–7 m 跳（12/22 自检锯齿）。结果仍 ⊆ reg
    reg = ndimage.binary_opening(np.pad(reg | bl, FR_), structure=disk_(FR_))[FR_:-FR_, FR_:-FR_] & reg & ~bl
    Upix_s = field_to_poly(ndimage.gaussian_filter(reg.astype(np.float32), 3)).simplify(PC.get('face_simplify_m', 10.0), preserve_topology=True).buffer(0)
    dbg('res_final', res); dbg('res2', res2); dbg('reg', reg)
    guide_geom = unary_union([LineString(g_) for g_ in guides] + [LineString([st_['p'], [st_['p'][0] + 0.1, st_['p'][1]]]) for st_ in LC['stands']])
    resm = res2 & have     # 投票也按 res2：机位、引入线周边是道面（一航站楼北廊前沿浅色混凝土三角面曾整面判成非道面）
    paved, unsure = [], []
    for fc in faces_:
        if fc.area < 20: continue
        mm = rast(lambda d: d.polygon([T(q) for q in fc.exterior.coords], fill=1))
        for h in fc.interiors: mm &= ~rast(lambda d: d.polygon([T(q) for q in h.coords], fill=1))
        n_ = mm.sum()
        if n_ == 0: continue
        fr_ = resm[mm].sum() / max(1, (mm & have).sum()) if (mm & have).sum() > 0.5 * n_ else 0.0
        # 整面判：占比 > face_paved 整面是道面，否则整面不是——外缘永远是矢量线。
        # 例外：面里有机位 / 引入线、整面又判不成道面（矢量线没把机坪和旁边的工地、草地分开，RCTP 一航站楼西机坪与三航站楼工地同在一个 0.41 km² 的面里），
        # 只能取面内卫星判为道面的部分，外缘按 face_simplify_m 抽稀成直线段
        if fr_ > PC.get('face_paved', 0.5): paved.append(fc)
        elif fc.intersects(guide_geom) and fr_ > 0.05:
            # 矢量线没把道面和草地分开的面（RCTP 一航站楼西机坪与三航站楼工地同在一个 0.41 km² 的面里）：
            # 只取面内卫星判为道面的部分，外缘按 face_simplify_m 抽稀成直线段（像人画的折线，不是像素圆包）
            part = fc.intersection(Upix_s)
            # 卫星部分与面边界（矢量线）斜交处会留尖楔：矢量层面开运算 face_open_m（只削不补，免得补出新缺口）
            FO_ = PC.get('face_open_m', 10)
            part = part.buffer(-FO_, join_style=2).buffer(FO_, join_style=2).intersection(fc).buffer(0)
            if not part.is_empty: paved.append(part)
            if fc.area > 2000: unsure.append((fc, fr_))
    # 两条矢量线之间的细条面（宽 < 8 m，多是道肩）：自己投票不稳，按四周定——周长 60% 以上挨着道面面就算道面，
    # 否则道面中间会夹一条几米宽的暗缝（12/22 自检：滑行道西侧道肩）
    PU = unary_union([g for g in paved if g.geom_type in ('Polygon', 'MultiPolygon')]).buffer(0.5)
    for fc in faces_:
        if fc.area < 20 or not fc.buffer(-4).is_empty or PU.contains(fc.representative_point()): continue
        if fc.boundary.intersection(PU).length >= 0.6 * fc.boundary.length: paved.append(fc)
    # 贴着楼的机坪口袋面（地勤设备停放区，航图画了框线）：挨着楼 10 m 以上（停放条多是短边顶着楼）、周长一半以上挨着道面、合计 90% 以上，面内不绿、草地得分低，就算道面。
    # 停满设备的停放区卫星投票过不了（北廊东北端 15 m 宽的停放条，12/22）。必须挨着楼：不挨楼的口袋多是枯草岛（颜色和道面分不开），
    # 不要求挨楼时把 RCTP 东南角机坪边草条、滑行道间两个枯草岛都补成了道面
    PU = unary_union([g for g in paved if g.geom_type in ('Polygon', 'MultiPolygon')]).buffer(0.5)
    BU_ = unary_union(bld_cut).buffer(0.5)
    sgv_ = sat.astype(np.int16); greenv_ = (sgv_[..., 1] > sgv_[..., 0] + 4) & (sgv_[..., 1] > sgv_[..., 2] + 8)
    for fc in faces_:
        if fc.area < 100 or fc.area > PC.get('pocket_face_max_m2', 20000) or PU.contains(fc.representative_point()): continue
        tb_ = fc.boundary.length; lp_ = fc.boundary.intersection(PU).length
        lb_ = fc.boundary.intersection(BU_).length
        if lp_ < 0.5 * tb_ or lb_ < 10 or lp_ + lb_ < 0.9 * tb_: continue
        fm_ = rast(lambda d: [d.polygon([T(q) for q in fc.exterior.coords], fill=1)]) & have
        ok_ = bool(fm_.sum()) and greenv_[fm_].mean() < 0.15 and grass_b[fm_].mean() < 0.3
        c_ = fc.representative_point()
        print('口袋面 (%d,%d) %.0f m² 挨道面 %.0f%% 挨楼 %.0f m 绿 %.2f 草 %.2f → %s' % (c_.x, c_.y, fc.area, 100 * lp_ / tb_, lb_, greenv_[fm_].mean() if fm_.sum() else -1, grass_b[fm_].mean() if fm_.sum() else -1, '补' if ok_ else '不补'))
        if ok_: paved.append(fc)
    tz_ = unary_union([LineString(c) for c in lines]).buffer(PC.get('taxi_core_half_m', 7.5), resolution=8)
    U = unary_union(paved + [tz_] + rwys + MANUAL_FILL).buffer(0)
    U = U.difference(unary_union(islands + bld_cut + rwys)).buffer(0)
    # 矢量层收尾：先闭后开 vector_clean_m（斜接，直角不变圆），去掉面边界、楼角、跑道边交接处 10 m 以下的小台阶和尖楔（3 m 不够：北廊西南角 4 m 包角），再精确扣一次海岛、楼、跑道。
    # 像素层的 final_clean_m 管不到这里（12/22 自检：三航站楼北廊西南角 3.6 m 回折、前沿 5 m 台阶）
    VC_ = PC.get('vector_clean_m', 5)
    if VC_ > 0:
        U = U.buffer(VC_, join_style=2, mitre_limit=2).buffer(-2 * VC_, join_style=2, mitre_limit=2).buffer(VC_, join_style=2, mitre_limit=2)
        U = unary_union([U, tz_.difference(unary_union(islands + bld_cut + rwys))]).difference(unary_union(islands + bld_cut + rwys)).buffer(0)
    # 只留与滑行线 / 引入线相连的块
    U = unary_union([g for g in getattr(U, 'geoms', [U]) if g.intersects(seedgeom)])
    # 去台阶：外缘上短于 destep_m 的一段、两头反向各转 60° 以上（直角台阶），删掉它的一个端点，取面积变化小的那个。
    # 缓冲开闭运算去不掉直角台阶（偏移后台阶原样保留）：北廊西南角包过楼角 4 m 的小台阶就是这样留下的（12/22）。
    # 加出来的部分不许压楼、海岛、跑道；削掉的部分不许碰滑行线 / 引入线
    DS_ = PC.get('destep_m', 6)
    if DS_ > 0:
        noadd_ = unary_union(islands + bld_cut + rwys); nocut_ = unary_union([LineString(c) for c in lines]).buffer(2)
        def turn_(a, b, c):
            h1 = math.atan2(b[1] - a[1], b[0] - a[0]); h2 = math.atan2(c[1] - b[1], c[0] - b[0])
            return (math.degrees(h2 - h1) + 540) % 360 - 180
        def destep_ring(cs, shell):
            cs = list(cs[:-1]) if cs[0] == cs[-1] else list(cs); changed = True; guard = 0
            while changed and guard < 200 and len(cs) > 4:
                changed = False; guard += 1
                n = len(cs)
                for i in range(n):
                    p0, p1, p2, p3 = cs[i - 1], cs[i], cs[(i + 1) % n], cs[(i + 2) % n]
                    if math.dist(p1, p2) >= DS_: continue
                    t1, t2 = turn_(p0, p1, p2), turn_(p1, p2, p3)
                    if abs(t1) < 60 or abs(t2) < 60 or t1 * t2 > 0: continue
                    best_ = None
                    for drop in (i, (i + 1) % n):
                        cand = [q for k, q in enumerate(cs) if k != drop]
                        old_, new_ = Polygon(cs).buffer(0), Polygon(cand).buffer(0)
                        if not new_.is_valid or new_.is_empty: continue
                        add_, cut_ = (new_.difference(old_), old_.difference(new_)) if shell else (old_.difference(new_), new_.difference(old_))
                        if add_.intersection(noadd_).area > 0.5 or cut_.intersection(nocut_).area > 0.5: continue
                        dA = add_.area + cut_.area
                        if best_ is None or dA < best_[0]: best_ = (dA, cand)
                    if best_ is not None and best_[0] < DS_ * DS_ * 2:
                        cs = best_[1]; changed = True; break
            return cs
        out_ = []
        for g in getattr(U, 'geoms', [U]):
            if g.geom_type != 'Polygon': continue
            out_.append(Polygon(destep_ring(list(g.exterior.coords), True), [destep_ring(list(r.coords), False) for r in g.interiors if len(r.coords) > 4]).buffer(0))
        U = unary_union(out_)
    print('矢量面 %d 个，判为道面（含部分）%d；整面判不清、按卫星取部分的大面 %d 个：%s' % (len(faces_), len(paved), len(unsure),
          ' '.join('(%d,%d %.0f m² %.2f)' % (g.representative_point().x, g.representative_point().y, g.area, f) for g, f in unsure[:20])))
out = []
for g in getattr(U, 'geoms', [U]):
    if g.geom_type != 'Polygon' or g.area < 50: continue
    d = ''
    for ring in [g.exterior] + list(g.interiors):
        cs = list(ring.coords)[:-1]
        if len(cs) < 3: continue
        d += 'M' + 'L'.join('%.2f %.2f' % q for q in cs) + 'Z'
    out.append(d)
json.dump(out, open(rel(cfg['pavement_out']), 'w'))
if PC.get('support_out'):
    # 道面外缘的「矢量依据」：航图边线、海岛、建筑、跑道、X-Plane 道面外形、滑行线保底区边界。tools/check_pavement.py 用它区分
    # 外缘哪段沿矢量走、哪段是卫星图判出来的。含 X-Plane（GPL）几何，只放本地 input/，不下发
    xr = [r for d_ in (XL.get('pavement', []) + XL.get('pavement_extra', []) if PC.get('xplane_layout') and os.path.exists(rel(PC['xplane_layout'])) else []) for r in path_rings(d_)]
    tz = unary_union([LineString(c) for c in lines]).buffer(PC.get('taxi_core_half_m', 7.5))
    json.dump({'lines': [list(l.coords) for l in raw + MANUAL_CUT + [LineString(list(g.exterior.coords)) for g in MANUAL_FILL]] + [list(g.exterior.coords) for g in islands + globals().get('bld_cut', bld) + rwys] + [list(r) for r in xr] + [list(r) for r in bnd]
               + [list(r.coords) for g in getattr(tz, 'geoms', [tz]) for r in [g.exterior] + list(g.interiors)],
               'seed': [list(c) for c in lines + guides]}, open(rel(PC['support_out']), 'w'))
if os.environ.get('PAVE_DUMP'):      # 排查用：海岛、建筑、X-Plane 候选区、明确草地块的外形
    json.dump({'raw': [list(l.coords) for l in raw], 'islands': [list(f.exterior.coords) for f in islands], 'bld': [list(g.exterior.coords) for g in globals().get('bld_cut', bld)],
               'gc': [[(x0 + (cx + .5) * R, y0 + (cy + .5) * R) for cy, cx in c[::4]] for c in measure.find_contours(gc.astype(float), .5) if len(c) > 20]}, open(os.environ['PAVE_DUMP'], 'w'))
cov = unary_union([U] + rwys).intersection(seedgeom).length / seedgeom.length
print('道面 %d 块，%.2f km²，滑行线/引入线落在道面或跑道上 %.1f%% → %s' % (len(out), U.area / 1e6, cov * 100, cfg['pavement_out']))
if PC.get('preview'):
    vis = (sat * 0.55).astype(np.uint8)
    def draw_u(d):
        for g in getattr(U, 'geoms', [U]):
            if g.geom_type != 'Polygon': continue
            d.polygon([T(q) for q in g.exterior.coords], fill=1)
            for h in g.interiors: d.polygon([T(q) for q in h.coords], fill=0)
    pm = rast(draw_u)
    vis[pm] = (vis[pm] * 0.4 + np.array([255, 120, 0]) * 0.6).astype(np.uint8)
    Image.fromarray(vis).resize((W // 4, H // 4)).save(rel(PC['preview']))
