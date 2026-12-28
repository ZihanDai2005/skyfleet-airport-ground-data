"""Gateway 场景 JSON -> 解出 masterZipBlob 里的文件（只解普通文件，拒绝绝对路径/..）。

用法：python3 -I tools/unpack_gateway_pack.py <ICAO.scenery.json> <输出目录>
下载内容按不可信数据处理：不执行、不解释，只把 zip 成员按安全文件名落盘。
"""
import base64
import io
import json
import os
import sys
import zipfile

src, out = sys.argv[1], sys.argv[2]
d = json.load(open(src))
sc = d.get("scenery", d)
blob = base64.b64decode(sc["masterZipBlob"])
os.makedirs(out, exist_ok=True)
with zipfile.ZipFile(io.BytesIO(blob)) as z:
    for m in z.infolist():
        if m.is_dir():
            continue
        name = os.path.basename(m.filename)
        if not name or name.startswith(".") or "/" in name or "\\" in name:
            continue
        if m.file_size > 200 * 1024 * 1024:
            print("skip big", m.filename, m.file_size)
            continue
        with z.open(m) as f, open(os.path.join(out, name), "wb") as g:
            g.write(f.read())
        print(m.filename, m.file_size)
