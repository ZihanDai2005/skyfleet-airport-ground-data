"""从 FAA 机场图 PDF 抽出灰色道面填充（矢量），按 faa_georef.json 转成经纬度，写 faa_pave.json。

用法：faa_pavement.py AD.pdf faa_georef.json out.json
只处理 FlateDecode 内容流；跟踪 q/Q/cm，取填充色为灰（r=g=b 且 0.6–0.95）的 f/f* 路径。
"""
import json, re, sys, zlib

pdf, georef, out = sys.argv[1:4]
d = open(pdf, 'rb').read()
G = json.load(open(georef))
mb = re.search(rb'/MediaBox\s*\[\s*([\d.\-]+)\s+([\d.\-]+)\s+([\d.\-]+)\s+([\d.\-]+)', d)
x0, y0, x1, y1 = map(float, mb.groups())
sx, sy = G['px_w'] / (x1 - x0), G['px_h'] / (y1 - y0)

def mul(a, b):  # 2D 仿射 [a b c d e f]，先 a 后 b
    return [a[0]*b[0]+a[1]*b[2], a[0]*b[1]+a[1]*b[3], a[2]*b[0]+a[3]*b[2], a[2]*b[1]+a[3]*b[3],
            a[4]*b[0]+a[5]*b[2]+b[4], a[4]*b[1]+a[5]*b[3]+b[5]]

def to_ll(x, y, m):
    X = m[0]*x + m[2]*y + m[4]; Y = m[1]*x + m[3]*y + m[5]
    px, py = (X - x0) * sx, (y1 - Y) * sy
    lo, la = G['affine']['lon'], G['affine']['lat']
    return [lo[0] + lo[1]*px + lo[2]*py, la[0] + la[1]*px + la[2]*py]

polys = []; dark = []; colors = {}
num = re.compile(rb'^-?(\d+\.?\d*|\.\d+)$')
for m in re.finditer(rb'stream\r?\n(.*?)endstream', d, re.S):
    try: s = zlib.decompress(m.group(1))
    except Exception: continue
    ctm = [1, 0, 0, 1, 0, 0]; stack = []; fill = None; args = []; path = []; cur = []
    for t in re.findall(rb'\[[^\]]*\]|\([^)]*\)|<[^>]*>|/[^\s/\[\]()<>]+|[^\s\[\]()<>/]+', s):
        if num.match(t): args.append(float(t)); continue
        op = t.decode(errors='ignore')
        if op == 'q': stack.append((ctm, fill))
        elif op == 'Q' and stack: ctm, fill = stack.pop()
        elif op == 'cm' and len(args) >= 6: ctm = mul(args[-6:], ctm)
        elif op in ('rg',) and len(args) >= 3: fill = tuple(args[-3:])
        elif op == 'g' and args: fill = (args[-1],) * 3
        elif op == 'm' and len(args) >= 2:
            if len(cur) > 2: path.append(cur)
            cur = [to_ll(args[-2], args[-1], ctm)]
        elif op == 'l' and len(args) >= 2: cur.append(to_ll(args[-2], args[-1], ctm))
        elif op == 'c' and len(args) >= 6: cur.append(to_ll(args[-2], args[-1], ctm))
        elif op == 're' and len(args) >= 4:
            x, y, w, h = args[-4:]; path.append([to_ll(x, y, ctm), to_ll(x+w, y, ctm), to_ll(x+w, y+h, ctm), to_ll(x, y+h, ctm)])
        elif op in ('f', 'f*', 'F', 'B', 'B*', 'S', 's', 'n'):
            if len(cur) > 2: path.append(cur)
            if op in ('f', 'f*', 'F', 'B', 'B*') and fill and fill[0] == fill[1] == fill[2]:
                colors[fill[0]] = colors.get(fill[0], 0) + 1
                if 0.6 <= fill[0] <= 0.95: polys.append(path)
                elif fill[0] == 0.0: dark.append(path)
            path = []; cur = []
        if not num.match(t): args = []
print('gray fills by level', sorted(colors.items()), 'pavement polys', len(polys), 'rings', sum(len(p) for p in polys), 'pts', sum(len(r) for p in polys for r in p))
# 跑道在图上是黑色填充；文字字形也是黑色，按面积筛（>3000 m²）只留跑道这类大块
import math
def area(r):
    lat = r[0][1]; k = math.cos(math.radians(lat)) * 111320
    return abs(sum((r[i-1][0]*k)*(r[i][1]*110540) - (r[i][0]*k)*(r[i-1][1]*110540) for i in range(len(r)))) / 2
runways = [p for p in dark if sum(area(r) for r in p) > 3000]
print('dark fills', len(dark), 'runway-sized', len(runways), [round(sum(area(r) for r in p)) for p in runways])
json.dump(dict(source=pdf.split('/')[-1], polys=polys, runways=runways), open(out, 'w'))
