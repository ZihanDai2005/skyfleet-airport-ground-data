"""把单页矢量 PDF（航图）的路径全部抽出来，按绘制样式分组，写成 JSON。

用法：pdf_vectors.py chart.pdf out.json

只处理 FlateDecode 内容流（MicroStation / AutoCAD 导出的航图都是这种）。跟踪 q/Q/cm、描边色、填充色、线宽、虚线。
输出坐标是 PDF 页面坐标（pt，原点左下，y 向上），已乘上 cm 矩阵。
  paths: [{op: 'S'|'f'|'B', sc: 描边色, fc: 填充色, w: 线宽(pt, 已按 cm 缩放), dash: 虚线数组或 null, subs: [[ [x,y], ... ], ...]}]
  贝塞尔 c/v/y 按 8 段展开（航图里极少，弧线都已被 CAD 拆成折线）。
texts: 有真字体的文字及其页面位置（pypdf）；字形是轮廓的航图取不到。
"""
import json, re, sys, zlib

pdf, out = sys.argv[1:3]
d = open(pdf, 'rb').read()
mb = re.search(rb'/MediaBox\s*\[\s*([\d.\-]+)\s+([\d.\-]+)\s+([\d.\-]+)\s+([\d.\-]+)', d)
media = list(map(float, mb.groups()))

def mul(a, b):  # 先 a 后 b
    return [a[0]*b[0]+a[1]*b[2], a[0]*b[1]+a[1]*b[3], a[2]*b[0]+a[3]*b[2], a[2]*b[1]+a[3]*b[3],
            a[4]*b[0]+a[5]*b[2]+b[4], a[4]*b[1]+a[5]*b[3]+b[5]]

def ap(m, x, y): return [round(m[0]*x + m[2]*y + m[4], 3), round(m[1]*x + m[3]*y + m[5], 3)]

def bez(p0, p1, p2, p3, n=8):
    o = []
    for i in range(1, n + 1):
        t = i / n; u = 1 - t
        o.append([u*u*u*p0[0] + 3*u*u*t*p1[0] + 3*u*t*t*p2[0] + t*t*t*p3[0], u*u*u*p0[1] + 3*u*u*t*p1[1] + 3*u*t*t*p2[1] + t*t*t*p3[1]])
    return o

num = re.compile(rb'^-?(\d+\.?\d*|\.\d+)$')
tok = re.compile(rb'\[[^\]]*\]|\((?:\\.|[^\\)])*\)|<[^>]*>|/[^\s/\[\]()<>]+|[^\s\[\]()<>/]+')
paths = []
# 页面内容可能拆成多个流，规范要求按顺序拼成一条再解释（路径和图形状态会跨流延续）。
# 有 pypdf 就取页面 /Contents 的拼接结果；没有就退回逐个 Flate 流拼接（会混进字体等流，但它们没有合法绘图算子）。
try:
    from pypdf import PdfReader
    content = PdfReader(pdf).pages[0].get_contents().get_data()
except ImportError:
    content = b''
    for m in re.finditer(rb'stream\r?\n(.*?)endstream', d, re.S):
        try: content += zlib.decompress(m.group(1)) + b'\n'
        except Exception: pass
for s in [content]:
    G = dict(ctm=[1, 0, 0, 1, 0, 0], sc=(0,), fc=(0,), w=1.0, dash=None)
    stack = []; args = []; subs = []; cur = []; intext = False
    for t in tok.findall(s):
        if num.match(t): args.append(float(t)); continue
        op = t.decode(errors='ignore')
        if op.startswith('['):
            args.append([float(v) for v in re.findall(r'-?\d*\.?\d+', op)]); continue
        if op == 'BT': intext = True
        elif op == 'ET': intext = False
        elif intext: args = []; continue
        if op == 'q': stack.append(dict(G))
        elif op == 'Q' and stack: G = stack.pop()
        elif op == 'cm' and len(args) >= 6: G['ctm'] = mul(args[-6:], G['ctm'])
        elif op == 'RG' and len(args) >= 3: G['sc'] = tuple(round(v, 3) for v in args[-3:])
        elif op == 'G' and args: G['sc'] = (round(args[-1], 3),)
        elif op == 'K' and len(args) >= 4: G['sc'] = ('k',) + tuple(round(v, 3) for v in args[-4:])
        elif op == 'rg' and len(args) >= 3: G['fc'] = tuple(round(v, 3) for v in args[-3:])
        elif op == 'g' and args: G['fc'] = (round(args[-1], 3),)
        elif op == 'k' and len(args) >= 4: G['fc'] = ('k',) + tuple(round(v, 3) for v in args[-4:])
        elif op == 'w' and args: G['w'] = args[-1]
        elif op == 'd' and len(args) >= 2 and isinstance(args[-2], list): G['dash'] = args[-2] or None
        elif op == 'm' and len(args) >= 2:
            if len(cur) > 1: subs.append(cur)
            cur = [ap(G['ctm'], args[-2], args[-1])]; last = (args[-2], args[-1])
        elif op == 'l' and len(args) >= 2 and cur:
            cur.append(ap(G['ctm'], args[-2], args[-1])); last = (args[-2], args[-1])
        elif op in ('c', 'v', 'y') and cur:
            if op == 'c' and len(args) >= 6: p1, p2, p3 = args[-6:-4], args[-4:-2], args[-2:]
            elif op == 'v' and len(args) >= 4: p1, p2, p3 = last, args[-4:-2], args[-2:]
            elif op == 'y' and len(args) >= 4: p1, p2, p3 = args[-4:-2], args[-2:], args[-2:]
            else: args = []; continue
            for q in bez(last, p1, p2, p3): cur.append(ap(G['ctm'], *q))
            last = tuple(p3)
        elif op == 'h' and cur:
            cur.append(cur[0])
        elif op == 're' and len(args) >= 4:
            x, y, w, h = args[-4:]
            subs.append([ap(G['ctm'], x, y), ap(G['ctm'], x+w, y), ap(G['ctm'], x+w, y+h), ap(G['ctm'], x, y+h), ap(G['ctm'], x, y)])
        elif op in ('S', 's', 'f', 'f*', 'F', 'B', 'B*', 'b', 'b*', 'n'):
            if op in ('s', 'b', 'b*') and cur: cur.append(cur[0])
            if len(cur) > 1: subs.append(cur)
            if subs and op != 'n':
                k = 'S' if op in ('S', 's') else ('f' if op in ('f', 'f*', 'F') else 'B')
                sc = abs(G['ctm'][0] * G['ctm'][3] - G['ctm'][1] * G['ctm'][2]) ** 0.5
                paths.append(dict(op=k, sc=G['sc'] if k != 'f' else None, fc=G['fc'] if k != 'S' else None,
                                  w=round(G['w'] * sc, 3) if k != 'f' else None, dash=G['dash'] if k != 'f' else None, subs=subs))
            subs = []; cur = []
        args = []
# 文字（有真字体的才取得到；字形是轮廓的航图这里为空）：[{t, x, y}] 页面 pt
texts = []
try:
    from pypdf import PdfReader
    def _v(text, cm, tm, fd, fs):
        t = text.strip()
        if t: texts.append(dict(t=t, x=round(tm[4] * cm[0] + tm[5] * cm[2] + cm[4], 2), y=round(tm[4] * cm[1] + tm[5] * cm[3] + cm[5], 2)))
    PdfReader(pdf).pages[0].extract_text(visitor_text=_v)
except ImportError:
    print('没装 pypdf，不取文字')
import collections
st = collections.Counter((p['op'], str(p['sc']), str(p['fc']), p['w'], str(p['dash'])) for p in paths)
for k, v in st.most_common(25): print(v, k)
json.dump(dict(source=pdf.split('/')[-1], media=media, paths=paths, texts=texts), open(out, 'w'))
print('texts', len(texts))
print('paths', len(paths), '→', out)
