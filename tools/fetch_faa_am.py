"""拉 FAA ADDS 机场测绘（Airport Mapping）多边形图层，限流 429 时等待重试。
用法：fetch_faa_am.py OUTDIR ICAO [LAYER ...]；默认 Taxiway Apron Runway Building Hotspot Stopway。公共领域。"""
import json, os, subprocess, sys, time
out, icao = sys.argv[1], sys.argv[2]
layers = sys.argv[3:] or ['AM_Taxiway', 'AM_Apron', 'AM_Runway', 'AM_Building', 'AM_Hotspot', 'AM_Stopway']
B = 'https://services6.arcgis.com/ssFJjBXIUyZDrSYZ/arcgis/rest/services'
for L in layers:
    fn = os.path.join(out, f'{icao}_{L}.geojson')
    for k in range(12):
        u = f"{B}/{L}/FeatureServer/0/query?where=ICAO_ID%3D%27{icao}%27&outFields=*&outSR=4326&f=geojson"
        r = subprocess.run(['curl', '-sS', '-m', '120', '-A', 'airport-map-research/1.0', u], capture_output=True, text=True)
        try: d = json.loads(r.stdout)
        except Exception: d = {'error': r.stdout[:200]}
        if 'features' in d:
            json.dump(d, open(fn, 'w')); print(L, len(d['features']), flush=True); break
        print(L, 'retry', k, str(d.get('error'))[:120], flush=True); time.sleep(70)
    time.sleep(20)
