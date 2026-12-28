"""航图（矢量 PDF）配准：图面 pt → 本地米制平面（与 layout_<ICAO>.json 同原点）。

用法：chart_georef.py config.json

config（每个机场一份，放 charts/<ICAO>.json）：
  icao, vectors（pdf_vectors.py 输出）, layout（取原点）, out（georef 输出）
  styles: {层名: {op, sc, w, dash?}}         按绘制样式挑层，centerline 层必需
  runways: [{a:[lat,lon], b:[lat,lon], fill_bbox:[x0,y0,x1,y1]}]
           跑道入口实测坐标 + 图上跑道灰色填充的外框（只取未内移入口的跑道；外框两端中点 = 入口）
  points:  中线点表纯文本（"名字 DDMMSS.ssN DDDMMSS.ssE" 每行一个）
步骤：
  1. 用跑道入口两端求初始相似变换（旋转 + 等比缩放 + 平移）
  2. 迭代：每个表内点在当前变换下找最近的图上中线（含跑道中线），用点到线的残差拟合仿射；
     残差超过 max(3·中位数, 4 m) 的点剔除（表里有笔误，比如秒数写成 80.56）
  3. 输出仿射矩阵、每点残差；残差统计就是这张图的几何精度证据
"""
import json, math, os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from chart_common import runway_axis

cfg = json.load(open(sys.argv[1]))
base = sys.argv[1].rsplit('/', 1)[0] + '/'
P = lambda f: f if f.startswith('/') else base + f
V = json.load(open(P(cfg['vectors'])))
L = json.load(open(P(cfg['layout'])))
lat0, lon0 = L['origin']
KX, KY = math.cos(math.radians(lat0)) * 111320, 110540
def ll2m(lat, lon): return ((lon - lon0) * KX, -(lat - lat0) * KY)
def m2ll(x, y): return (lat0 - y / KY, lon0 + x / KX)

def pick(st):
    out = []
    for p in V['paths']:
        if p['op'] != st['op'] or p['sc'] != st['sc'] or p['w'] != st['w']: continue
        if 'dash' in st and p['dash'] != st['dash']: continue
        out += p['subs']
    return out

def dms(s):
    m = re.match(r'(\d+)(\d\d)(\d\d(?:\.\d+)?)([NSEW])', s)
    d, mi, se, h = m.groups(); v = int(d) + int(mi) / 60 + float(se) / 3600
    return -v if h in 'SW' else v

# 1. 初始相似变换：图上入口点 → 米
src, dst = [], []
rwy_cl = []
for r in cfg['runways']:
    e0, e1 = runway_axis(V, r['fill_bbox'])   # 未内移入口的跑道：填充两端中点 = 入口
    src += [e0, e1]; dst += [ll2m(*r['a']), ll2m(*r['b'])]
def sim_fit(src, dst):
    n = len(src); sx = sum(p[0] for p in src) / n; sy = sum(p[1] for p in src) / n
    dx = sum(p[0] for p in dst) / n; dy = sum(p[1] for p in dst) / n
    a = b = c = 0
    for (x, y), (u, v) in zip(src, dst):
        x -= sx; y -= sy; u -= dx; v -= dy
        a += x * u + y * v; b += x * v - y * u; c += x * x + y * y
    a /= c; b /= c
    return [a, -b, dx - a * sx + b * sy, b, a, dy - b * sx - a * sy]
# 页面 y 向上、米制 y 向南：先把页面 y 取反再做相似变换（否则差一个镜像）
B = sim_fit([(x, -y) for x, y in src], dst)
A = [B[0], -B[1], B[2], B[3], -B[4], B[5]]
def ap(A, p): return (A[0] * p[0] + A[1] * p[1] + A[2], A[3] * p[0] + A[4] * p[1] + A[5])

# 目标线：中线层 + 跑道中线（填充外框中线）
lines = pick(cfg['styles']['centerline']) + (pick(cfg['styles']['centerline_alt']) if 'centerline_alt' in cfg['styles'] else [])
for r in cfg['runways'] + cfg.get('runway_lines', []):
    lines.append([list(q) for q in runway_axis(V, r['fill_bbox'])])
segs = [(a, b) for s in lines for a, b in zip(s, s[1:]) if a != b]

pts = []
for ln in open(P(cfg['points'])):
    m = re.match(r'\s*(.+?)\s+(\d{6,7}\.?\d*[NS])\s+(\d{7}\.?\d*[EW])', ln)
    if not m: continue
    try: lat, lon = dms(m.group(2)), dms(m.group(3))
    except Exception: continue
    pts.append(dict(name=m.group(1).strip(), lat=lat, lon=lon, m=ll2m(lat, lon)))

def inv(A):
    det = A[0] * A[4] - A[1] * A[3]
    return [A[4] / det, -A[1] / det, (A[1] * A[5] - A[4] * A[2]) / det, -A[3] / det, A[0] / det, (A[3] * A[2] - A[0] * A[5]) / det]

def nearest(q, segsm):
    best = (1e18, None, None)
    for a, b in segsm:
        vx, vy = b[0] - a[0], b[1] - a[1]; L2 = vx * vx + vy * vy
        t = max(0, min(1, ((q[0] - a[0]) * vx + (q[1] - a[1]) * vy) / L2))
        c = (a[0] + t * vx, a[1] + t * vy); dd = (q[0] - c[0]) ** 2 + (q[1] - c[1]) ** 2
        if dd < best[0]: best = (dd, c, (a, b))
    return math.sqrt(best[0]), best[1], best[2]

import numpy as np
MODEL = cfg.get('model', 'similarity')   # 航图是按比例的 CAD 出图，默认只允许旋转 + 等比缩放 + 平移；affine 需有证据再开
segsm = [(ap(A, a), ap(A, b)) for a, b in segs]
r0 = sorted(nearest(p['m'], segsm)[0] for p in pts)
print(f"initial (runway thresholds only): median {r0[len(r0)//2]:.2f} m  p90 {r0[int(len(r0)*0.9)]:.2f} m")
keep = [True] * len(pts)
for it in range(8):
    segsm = [(ap(A, a), ap(A, b)) for a, b in segs]
    res = []; rows = []; rhs = []
    Ai = inv(A)
    for i, p in enumerate(pts):
        d, c, (a, b) = nearest(p['m'], segsm); p['res'] = d
        if not keep[i]: continue
        # 点到线残差：沿线法向约束；交点类（INT）附近两条线都有，直接用最近点做点对点
        ca = ap(Ai, c)   # 最近点回到图面
        if MODEL == 'affine': rows += [[ca[0], ca[1], 1, 0, 0, 0], [0, 0, 0, ca[0], ca[1], 1]]
        else: rows += [[ca[0], ca[1], 1, 0], [-ca[1], ca[0], 0, 1]]   # 相似变换（含页面 y 翻转）：X=a·px+b·py+c, Y=b·px−a·py+d
        rhs += [p['m'][0], p['m'][1]]
        res.append(d)
    sol = np.linalg.lstsq(np.array(rows), np.array(rhs), rcond=None)[0]
    A = list(sol) if MODEL == 'affine' else [sol[0], sol[1], sol[2], sol[1], -sol[0], sol[3]]
    med = sorted(res)[len(res) // 2]; thr = max(3 * med, 4.0)
    keep = [p['res'] <= thr for p in pts]
segsm = [(ap(A, a), ap(A, b)) for a, b in segs]
for p in pts: p['res'] = nearest(p['m'], segsm)[0]
ok = [p['res'] for p in pts if p['res'] <= max(3 * med, 4.0)]
ok.sort()
sc = math.sqrt(abs(A[0] * A[4] - A[1] * A[3]))
print(f"points {len(pts)} used {len(ok)} scale {sc:.4f} m/pt  residual median {ok[len(ok)//2]:.2f} m  p90 {ok[int(len(ok)*0.9)]:.2f} m  max {ok[-1]:.2f} m")
for p in sorted(pts, key=lambda p: -p['res'])[:12]: print(f"  {p['res']:7.1f} m  {p['name']}")
json.dump(dict(icao=cfg['icao'], origin=[lat0, lon0], chart=V['source'], media=V['media'], affine=A, **cfg.get('png', {}),
               note='x_m = a0*px + a1*py + a2, y_m = a3*px + a4*py + a5；px,py 为 PDF 页面 pt（y 向上）；米制坐标与 layout 同原点，y 向南',
               points=[dict(name=p['name'], m=[round(v, 2) for v in p['m']], res=round(p['res'], 2)) for p in pts]),
          open(P(cfg['out']), 'w'), ensure_ascii=False)
