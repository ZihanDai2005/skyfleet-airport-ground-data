"""每个机场的除冰方式：气候上要不要除冰 + 有没有专门除冰坪。规则可批量套到 Gateway 全部机场，查不到的记"未知"并写明默认处理。

用法：
  build_deice.py fetch    # 下载 / 更新原始资料到 SkyFleet-research-data/deice_sources/（NOAA GSOM、FAA AM、OSM）
  build_deice.py build    # 只读缓存，生成 web/data/deice_sites.json

判断规则（结果里 rules 字段原样写出）：
  1) 气候 climate：机场 25 km 内最近的 GHCN 站，取 NOAA GSOM 月表 DT32（当月最低气温 ≤ 0 °C 的天数），
     1995–2024 年中 12 个月齐全的年份 ≥ 5 年才算数，求年均冻日 frostDays。
     取站顺序：① 5 km 内的 GHCN 站（基本就是机场站）→ ② NOAA GSOD 里 ICAO 码就是本机场的站 → ③ 25 km 内 GHCN 站 → ④ 25 km 内 GSOD 站；
     GSOD 的口径：
     2015–2024 年中有效日 ≥ 300 的年份 ≥ 5 年，冻日 = 当日 MIN ≤ 32 °F（GSOD 的 MIN 取自报文，可能比真实最低温略偏高）。
     frostDays < 1 → warm（气候上基本不用除冰，演示不出除冰车）；≥ 1 → cold。
     四步都没有站时用 NASA POWER 格点气候（MERRA-2，2001–2025，约 50 km 格）FROST_DAYS：< 0.5 → warm，≥ 10 → cold，中间 → unknown。
     格点值和站点对照（RCTP 0/0、ZBAA 128/137、EGLL 25/43、RJTT 3/26、ZSPD 19/3、KPHX 0.6/5.9），冻日少的地方误差大，所以留灰区。
     阈值 1 天 / 年是本项目判断，不是规章数值。
  2) 地点 location：以下任一来源在机场 6 km 内找到除冰坪 → pad（带坐标的给坐标）；都没有 → unknown。
     - X-Plane Gateway apt.dat：110 铺面多边形名、1300 停机位名、120 标线名、20 标牌文字含 de-ice / deicing 等
     - FAA ADDS AM_Apron 的 DESIGNATOR 含 DE-ICE / DEICING（仅美国，公有领域）
     - OSM aeroway 要素的 name / ref / description / apron 含除冰字样（ODbL）
     只有标牌、没有区域的记 pad 但 pads 为空（知道有、不知道在哪）。
  3) 生效方式 mode：warm → none；cold / unknown 气候 + pad → pad；cold / unknown 气候 + 地点未知 → stand（默认：关舱门后、推出前在机位除冰）。
     default 字段标出哪些结论是默认值而不是查到的。
  4) 人工补录 web/data/deice_overrides.json（玩家反馈、AIP 等）优先于以上全部；结果里 override 字段写明依据。
数据许可：Gateway 布局是 GPL，只能服务端下发；NOAA、FAA 公有领域；OSM ODbL 需署名。
"""
import csv, gzip, json, math, os, re, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor

RD = os.environ.get('RESEARCH_DATA_ROOT', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
GW = f'{RD}/xplane_gateway_20261129/dat'
SRC = f'{RD}/deice_sources'
OUT = f'{RD}/airport_ground_prototype/web/data/deice_sites.json'
OVR = f'{RD}/airport_ground_prototype/web/data/deice_overrides.json'
UA = 'airport-research-script/0.1'
KW = re.compile(r'de-?\s?ic(e|ing)|deic(e|ing)|enteis|d[ée]givr|除冰|防冰|облед|deshielo|descongel', re.I)
STATION_KM, PAD_KM, FROST_MIN, YEARS = 25, 6, 1.0, (1995, 2024)


def hav(a, b, c, d):
    p = math.pi / 180
    x = math.sin((c - a) * p / 2) ** 2 + math.cos(a * p) * math.cos(c * p) * math.sin((d - b) * p / 2) ** 2
    return 12742 * math.asin(math.sqrt(x))


def curl(url, out=None, data=None, tries=4):
    for k in range(tries):
        cmd = ['curl', '-sS', '-m', '300', '-A', UA, '-w', '%{http_code}']
        if out: cmd += ['-o', out]
        if data: cmd += ['--data-urlencode', data]
        r = subprocess.run(cmd + [url], capture_output=True, text=True)
        code = r.stdout[-3:]
        if code == '200': return r.stdout[:-3] if not out else True
        if code == '404': return None
        time.sleep(20 * (k + 1))
    return None


# ───── 机场坐标（Gateway 1302 datum，没有就取跑道两端中点的平均）─────
def airports():
    A = {}
    for fn in sorted(os.listdir(GW)):
        if not fn.endswith('.dat'): continue
        icao, lat, lon, rw = fn[:-4], None, None, []
        for ln in open(f'{GW}/{fn}', encoding='utf-8', errors='replace'):
            f = ln.split()
            if not f: continue
            if f[0] == '1302' and len(f) > 2 and f[1] == 'datum_lat': lat = float(f[2])
            elif f[0] == '1302' and len(f) > 2 and f[1] == 'datum_lon': lon = float(f[2])
            elif f[0] == '100' and len(f) > 19: rw += [(float(f[9]), float(f[10])), (float(f[18]), float(f[19]))]
        if lat is None or lon is None:
            if not rw: continue
            lat, lon = sum(p[0] for p in rw) / len(rw), sum(p[1] for p in rw) / len(rw)
        A[icao] = (lat, lon)
    return A


# ───── 气候：GHCN 站 + GSOM DT32 ─────
def stations():
    inv = {}
    for ln in open(f'{SRC}/ghcnd-inventory.txt'):
        if ln[31:35] == 'TMIN': inv[ln[:11]] = (int(ln[36:40]), int(ln[41:45]))
    S = []
    for ln in open(f'{SRC}/ghcnd-stations.txt'):
        sid = ln[:11]
        if sid not in inv: continue
        y0, y1 = inv[sid]
        if y1 < YEARS[0] + 5 or y0 > YEARS[1] - 5: continue
        S.append((sid, float(ln[12:20]), float(ln[21:30]), ln[41:71].strip(), y0, y1))
    return S


def pick_station(S, lat, lon, skip=()):
    best = None
    for s in S:
        if s[0] in skip or abs(s[1] - lat) > 0.3: continue
        d = hav(lat, lon, s[1], s[2])
        if d <= STATION_KM and (best is None or d < best[1]): best = (s, d)
    return best


def frost(sid):
    fn = f'{SRC}/gsom/{sid}.csv'
    if not os.path.exists(fn) or os.path.getsize(fn) < 50: return None
    yrs = {}
    with open(fn) as f:
        for r in csv.DictReader(f):
            y, m = r['DATE'][:4], r['DATE'][5:7]
            v = r.get('DT32', '')
            if not v or not (YEARS[0] <= int(y) <= YEARS[1]): continue
            yrs.setdefault(y, {})[m] = float(v)
    full = {y: sum(ms.values()) for y, ms in yrs.items() if len(ms) == 12}
    if len(full) < 5: return None
    return {'frostDays': round(sum(full.values()) / len(full), 1), 'years': len(full), 'maxYear': max(full.values())}


GSOD_YEARS = range(2015, 2025)


def isd():
    by_icao, rows = {}, []
    with open(f'{SRC}/isd-history.csv') as f:
        for r in csv.DictReader(f):
            if r['END'][:4] < '2020' or not r['LAT'] or not r['LON']: continue
            sid = r['USAF'] + r['WBAN']
            row = (sid, float(r['LAT']), float(r['LON']), r['STATION NAME'])
            rows.append(row)
            if r['ICAO']: by_icao.setdefault(r['ICAO'], row)
    return by_icao, rows


def pick_isd(I, icao, lat, lon):
    by_icao, rows = I
    if icao in by_icao: return by_icao[icao], hav(lat, lon, by_icao[icao][1], by_icao[icao][2]), 'icao'
    best = None
    for s in rows:
        if abs(s[1] - lat) > 0.3: continue
        d = hav(lat, lon, s[1], s[2])
        if d <= STATION_KM and (best is None or d < best[1]): best = (s, d, 'nearest')
    return best


def frost_gsod(sid):
    full = {}
    for y in GSOD_YEARS:
        fn = f'{SRC}/gsod/{sid}_{y}.csv'
        if not os.path.exists(fn) or os.path.getsize(fn) < 50: continue
        n = fd = 0
        with open(fn) as f:
            for r in csv.DictReader(f):
                v = (r.get('MIN') or '').strip()
                if not v or v.startswith('9999'): continue
                n += 1; fd += float(v) <= 32.0
        if n >= 300: full[y] = fd * 365 / n
    if len(full) < 5: return None
    return {'frostDays': round(sum(full.values()) / len(full), 1), 'years': len(full), 'maxYear': round(max(full.values()), 1), 'dataset': 'GSOD'}


def gsom_clim(S, lat, lon, maxkm, skip=()):
    skip = set(skip)
    for _ in range(4):
        b = pick_station(S, lat, lon, skip)
        if not b or b[1] > maxkm: return None
        fr = frost(b[0][0])
        if fr: return dict(fr, dataset='GSOM', station=b[0][0], stationName=b[0][3], km=round(b[1], 1))
        skip.add(b[0][0])
    return None


def gsod_clim(I, icao, lat, lon, by_icao_only):
    b = pick_isd(I, icao, lat, lon)
    if not b or (by_icao_only and b[2] != 'icao'): return None
    fr = frost_gsod(b[0][0])
    return dict(fr, station=b[0][0], stationName=b[0][3], km=round(b[1], 1), match=b[2]) if fr else None


def power_clim(icao):
    fn = f'{SRC}/power/{icao}.json'
    if not os.path.exists(fn) or os.path.getsize(fn) < 50: return None
    try: v = json.load(open(fn))['properties']['parameter']['FROST_DAYS']['ANN']
    except Exception: return None
    if v is None or v < 0: return None
    return {'frostDays': round(v, 1), 'dataset': 'POWER', 'stationName': 'NASA POWER 格点', 'km': None, 'years': 25}


def climate_of(S, I, icao, lat, lon):
    return (gsom_clim(S, lat, lon, 5) or gsod_clim(I, icao, lat, lon, True) or gsom_clim(S, lat, lon, STATION_KM)
            or gsod_clim(I, icao, lat, lon, False) or power_clim(icao))


def climate_class(c):
    if not c: return 'unknown'
    if c['dataset'] == 'POWER': return 'warm' if c['frostDays'] < 0.5 else 'cold' if c['frostDays'] >= 10 else 'unknown'
    return 'warm' if c['frostDays'] < FROST_MIN else 'cold'


# ───── 除冰坪：Gateway / FAA / OSM ─────
def gateway_pads(icao):
    out, signs, cur = [], 0, None
    for ln in open(f'{GW}/{icao}.dat', encoding='utf-8', errors='replace'):
        f = ln.split()
        if not f: continue
        c = f[0]
        if c == '110':
            name = ' '.join(f[4:]); cur = {'name': name, 'pts': []} if KW.search(name) else None
            if cur: out.append(cur)
        elif c in ('111', '112', '113', '114', '115', '116') and cur is not None and len(f) > 2:
            cur['pts'].append((float(f[1]), float(f[2])))
            if c in ('113', '114'): cur = None
        elif c in ('120', '130'):
            cur = None
        elif c == '1300' and len(f) > 6 and KW.search(' '.join(f[6:])):
            out.append({'name': ' '.join(f[6:]), 'pts': [(float(f[1]), float(f[2]))]})
        elif c == '20' and KW.search(ln):
            signs += 1
    pads = []
    for o in out:
        if not o['pts']: continue
        lat = sum(p[0] for p in o['pts']) / len(o['pts']); lon = sum(p[1] for p in o['pts']) / len(o['pts'])
        pads.append({'name': o['name'], 'lat': round(lat, 6), 'lon': round(lon, 6), 'src': 'gateway'})
    return pads, signs


def faa_fetch():
    B = 'https://services6.arcgis.com/ssFJjBXIUyZDrSYZ/arcgis/rest/services/AM_Apron/FeatureServer/0/query'
    feats, off = [], 0
    while True:
        q = (f"{B}?where=UPPER(DESIGNATOR)+LIKE+%27%25IC%25%27&outFields=ICAO_ID,DESIGNATOR,APRON_OPER"
             f"&returnCentroid=true&returnGeometry=false&outSR=4326&resultOffset={off}&f=json")
        d = json.loads(curl(q) or '{}')
        F = d.get('features', [])
        feats += [x for x in F if KW.search(x['attributes']['DESIGNATOR'] or '')]
        if not d.get('exceededTransferLimit'): break
        off += len(F)
    json.dump(feats, open(f'{SRC}/faa_am_deice.json', 'w'))
    print('FAA 除冰区', len(feats))


def osm_fetch(A):
    out, items = [], list(A.items())
    for i in range(0, len(items), 40):
        parts = []
        for icao, (lat, lon) in items[i:i + 40]:
            dl, do = 0.055, 0.055 / max(0.2, math.cos(lat * math.pi / 180))
            bb = f'{lat - dl:.4f},{lon - do:.4f},{lat + dl:.4f},{lon + do:.4f}'
            parts.append(f'nwr["aeroway"]({bb});')
        q = '[out:json][timeout:180];(' + ''.join(parts) + ');out center tags;'
        r = curl('https://overpass-api.de/api/interpreter', data=f'data={q}')
        if r is None: print('OSM 批次失败', i, file=sys.stderr); continue
        for e in json.loads(r).get('elements', []):
            t = e.get('tags', {})
            txt = ' '.join(str(t.get(k, '')) for k in ('name', 'ref', 'description', 'apron', 'name:en'))
            if KW.search(txt) or t.get('aeroway') == 'deicing_pad' or 'deicing' in t:
                c = e.get('center') or {'lat': e.get('lat'), 'lon': e.get('lon')}
                if c.get('lat') is not None: out.append({'name': t.get('name') or t.get('ref') or t.get('apron') or 'deicing', 'lat': c['lat'], 'lon': c['lon'], 'aeroway': t.get('aeroway')})
        print('OSM', i + 40, '/', len(items), len(out), flush=True); time.sleep(5)
    json.dump(out, open(f'{SRC}/osm_deice.json', 'w'), ensure_ascii=False)


def fetch():
    os.makedirs(f'{SRC}/gsom', exist_ok=True)
    A, S = airports(), stations()
    need = set()
    for icao, (lat, lon) in A.items():
        b = pick_station(S, lat, lon)
        if b: need.add(b[0][0])
    todo = [s for s in sorted(need) if not os.path.exists(f'{SRC}/gsom/{s}.csv')]
    print('机场', len(A), '站', len(need), '待下载', len(todo), flush=True)
    def get(sid):
        ok = curl(f'https://www.ncei.noaa.gov/data/global-summary-of-the-month/access/{sid}.csv', out=f'{SRC}/gsom/{sid}.csv')
        if not ok: open(f'{SRC}/gsom/{sid}.csv', 'w').close()
    with ThreadPoolExecutor(6) as ex:
        for k, _ in enumerate(ex.map(get, todo)):
            if k % 100 == 0: print('GSOM', k, flush=True)
    # GHCN 拿不到的机场用 GSOD 补
    I, gs = isd(), set()
    for icao, (lat, lon) in A.items():
        if gsom_clim(S, lat, lon, 5): continue
        b = pick_isd(I, icao, lat, lon)
        if b: gs.add(b[0][0])
    os.makedirs(f'{SRC}/gsod', exist_ok=True)
    todo = [(sid, y) for sid in sorted(gs) for y in GSOD_YEARS if not os.path.exists(f'{SRC}/gsod/{sid}_{y}.csv')]
    print('GSOD 站', len(gs), '待下载文件', len(todo), flush=True)
    def get2(a):
        sid, y = a
        ok = curl(f'https://www.ncei.noaa.gov/data/global-summary-of-the-day/access/{y}/{sid}.csv', out=f'{SRC}/gsod/{sid}_{y}.csv')
        if not ok: open(f'{SRC}/gsod/{sid}_{y}.csv', 'w').close()
    with ThreadPoolExecutor(6) as ex:
        for k, _ in enumerate(ex.map(get2, todo)):
            if k % 200 == 0: print('GSOD', k, flush=True)
    # 还是没有站的机场：NASA POWER 格点气候
    os.makedirs(f'{SRC}/power', exist_ok=True)
    for icao, (lat, lon) in A.items():
        if os.path.exists(f'{SRC}/power/{icao}.json') or (gsom_clim(S, lat, lon, STATION_KM) or gsod_clim(I, icao, lat, lon, False)): continue
        curl(f'https://power.larc.nasa.gov/api/temporal/climatology/point?parameters=FROST_DAYS&community=AG&longitude={lon:.3f}&latitude={lat:.3f}&format=JSON', out=f'{SRC}/power/{icao}.json')
        time.sleep(1)
    if not os.path.exists(f'{SRC}/faa_am_deice.json'): faa_fetch()
    if not os.path.exists(f'{SRC}/osm_deice.json'): osm_fetch(A)


def build():
    A, S, I = airports(), stations(), isd()
    faa = json.load(open(f'{SRC}/faa_am_deice.json'))
    osm = json.load(open(f'{SRC}/osm_deice.json'))
    R = {}
    for icao, (lat, lon) in A.items():
        clim = climate_of(S, I, icao, lat, lon)
        climate = climate_class(clim)
        pads, signs = gateway_pads(icao)
        for x in faa:
            if x['attributes']['ICAO_ID'] == icao and x.get('centroid'):
                pads.append({'name': x['attributes']['DESIGNATOR'], 'lat': round(x['centroid']['y'], 6), 'lon': round(x['centroid']['x'], 6), 'src': 'faa_am'})
        for o in osm:
            if hav(lat, lon, o['lat'], o['lon']) <= PAD_KM:
                pads.append({'name': o['name'], 'lat': round(o['lat'], 6), 'lon': round(o['lon'], 6), 'src': 'osm'})
        pads = [p for p in pads if hav(lat, lon, p['lat'], p['lon']) <= PAD_KM]
        location = 'pad' if (pads or signs) else 'unknown'
        if climate == 'warm': mode, dflt = 'none', []
        elif location == 'pad': mode, dflt = 'pad', (['climate'] if climate == 'unknown' else [])
        else: mode, dflt = 'stand', ['location'] + (['climate'] if climate == 'unknown' else [])
        R[icao] = {'mode': mode, 'default': dflt, 'climate': climate, 'clim': clim, 'location': location,
                   'padSigns': signs, 'pads': pads}
    for icao, o in json.load(open(OVR))['airports'].items():
        if o.get('mode') not in ('none', 'stand', 'pad') or not o.get('src'):
            sys.exit(f'deice_overrides.json {icao}: mode 必须是 none/stand/pad，src 必填')
        for p in o.get('pads', []):
            if not (isinstance(p.get('lat'), (int, float)) and isinstance(p.get('lon'), (int, float))):
                sys.exit(f'deice_overrides.json {icao}: pads 需要数字 lat / lon')
        v = R.setdefault(icao, {'climate': 'unknown', 'clim': None, 'location': 'unknown', 'padSigns': 0, 'pads': []})
        v['auto'] = {'mode': v.get('mode'), 'default': v.get('default')}
        v['mode'], v['default'] = o['mode'], []
        if o['mode'] == 'pad':
            v['location'] = 'pad'
            v['pads'] = [dict(p, src='override') for p in o.get('pads', [])]
        v['override'] = {'src': o['src'], 'date': o.get('date')}
    C = {}
    for v in R.values(): C[v['mode']] = C.get(v['mode'], 0) + 1
    doc = {
        'rules': __doc__.split('判断规则（结果里 rules 字段原样写出）：')[1].split('数据许可')[0].strip(),
        'sources': {
            'climate': 'NOAA NCEI Global Summary of the Month（GHCN-Daily 汇总）字段 DT32；兜底 NOAA GSOD 日值 MIN、NASA POWER 格点 FROST_DAYS；站表 ghcnd-stations / ghcnd-inventory / isd-history',
            'gateway': 'X-Plane Scenery Gateway apt.dat（2026-11-29 本地快照，GPL，只能服务端下发）',
            'faa_am': 'FAA ADDS Airport Mapping AM_Apron（公有领域，仅美国）',
            'osm': 'OpenStreetMap aeroway 要素（ODbL）',
        },
        'counts': dict(C, total=len(R), climateUnknown=sum(v['climate'] == 'unknown' for v in R.values()),
                       padWithPositions=sum(bool(v['pads']) for v in R.values()), padSignsOnly=sum(v['location'] == 'pad' and not v['pads'] for v in R.values()),
                       overridden=sum('override' in v for v in R.values())),
        'airports': R,
    }
    json.dump(doc, open(OUT, 'w'), ensure_ascii=False, indent=1)
    print(json.dumps(doc['counts'], ensure_ascii=False))


if __name__ == '__main__':
    {'fetch': fetch, 'build': build}[sys.argv[1]]()
