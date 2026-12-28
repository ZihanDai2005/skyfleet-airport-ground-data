#!/usr/bin/env python3
"""生成 web/data/buildings_<ICAO>.json：楼体补充与屋顶颜色（页面可热更新，没有就按默认画）。

用法：python3 tools/build_buildings.py RCTP

输入
  ../osm_airports/osm_<ICAO>_buildings.json   Overpass 取的机场范围内全部 building=*（out tags geom；公开数据，ODbL，须署名）
  ../osm_airports/osm_<ICAO>.json             原 aeroway=terminal/hangar/tower（features 里已有的楼，用来判断「连着航站楼」）
  web/data/buildings_<ICAO>.override.json      可选，人工指定屋顶色：
                                               {"roof_default": "#rrggbb", "roof": [{"pt": [lat, lon], "color": "#rrggbb", "name": "..."}]}
                                               首都 T3、波士顿这类有特殊屋顶色的楼照这个写；没写的楼一律用 roof_default（再没有就用页面默认灰白）

输出 {add: [{kind, name, osm, rings_ll}], roof_default, roof: [{pt: [lat, lon], color, name}]}
  add   OSM 里没标 aeroway、但和航站楼贴着的楼（连接楼、廊道、观景台等）。features 只收 aeroway=terminal/hangar/tower，
        RCTP 的 T1 / T2 主楼到两侧廊道的连接段（OSM building=yes, layer=1）因此漏掉，主楼和廊道之间空着一截
  roof  页面按「哪栋楼包含 pt」套色，所以和布局用哪个原点无关

屋顶色不从卫星图逐栋取：取出来花里胡哨（每栋一个色、还会采到旁边工地），用户 12/25 否决，改为全场一个色 + 个别人工指定。
"""
import json, math, os, sys

from shapely.geometry import Polygon

ICAO = sys.argv[1]
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OSM = os.path.join(os.path.dirname(ROOT), 'osm_airports')
TOUCH_M = 2.0          # 离航站楼 ≤2 m 算贴着
M_PER_DEG = 111320.0


def ways(path):
    if not os.path.exists(path):
        return []
    out = []
    for el in json.load(open(path)).get('elements', []):
        g = el.get('geometry') or []
        if el['type'] == 'way' and len(g) >= 4:
            p = Polygon([(q['lon'], q['lat']) for q in g]).buffer(0)
            if p.is_valid and p.area > 0:
                out.append((el, p))
    return out


base = ways(os.path.join(OSM, f'osm_{ICAO}.json'))
allb = ways(os.path.join(OSM, f'osm_{ICAO}_buildings.json'))
if not allb:
    sys.exit(f'缺 {OSM}/osm_{ICAO}_buildings.json')
lat0 = (base or allb)[0][1].centroid.y
kx = math.cos(math.radians(lat0)) * M_PER_DEG
terms = [p for el, p in base if (el.get('tags') or {}).get('aeroway') == 'terminal']
base_ids = {el['id'] for el, _ in base}


def dist_m(a, b):
    o = b.centroid
    f = lambda pg: Polygon([((x - o.x) * kx, (y - o.y) * M_PER_DEG) for x, y in pg.exterior.coords])
    return f(a).distance(f(b))


add = []
for el, p in allb:
    tg = el.get('tags') or {}
    if el['id'] in base_ids or tg.get('aeroway') in ('terminal', 'hangar', 'tower'):
        continue
    if any(t.contains(p) for t in terms):        # 楼里面的小店之类，被航站楼盖住，不用补
        continue
    if terms and min(dist_m(p, t) for t in terms) <= TOUCH_M:
        add.append(dict(kind='terminal', name=tg.get('name:en') or tg.get('name') or '', osm=el['id'],
                        rings_ll=[[round(q['lat'], 7), round(q['lon'], 7)] for q in el['geometry']]))

ov_path = os.path.join(ROOT, 'web', 'data', f'buildings_{ICAO}.override.json')
ov = json.load(open(ov_path)) if os.path.exists(ov_path) else {}
out = dict(_doc='楼体补充与屋顶颜色，tools/build_buildings.py 生成；OSM 数据 © OpenStreetMap contributors (ODbL)',
           icao=ICAO, add=add, roof_default=ov.get('roof_default'), roof=ov.get('roof', []))
dst = os.path.join(ROOT, 'web', 'data', f'buildings_{ICAO}.json')
json.dump(out, open(dst, 'w'), ensure_ascii=False, indent=1)
print(dst, 'add', len(add), [a['name'] or a['osm'] for a in add], 'roof_default', out['roof_default'], 'roof', len(out['roof']))
