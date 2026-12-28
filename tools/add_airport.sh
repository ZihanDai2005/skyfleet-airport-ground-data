#!/bin/bash
# 新增 / 重建一个机场的地面数据（原型流程）。
# 用法：tools/add_airport.sh ICAO
#   1. 场景包：input/gateway_packs/ICAO.scenery.json 不存在才从 Gateway 拉一次（推荐场景 id 取自本地 meta，不每天调 API）
#   2. 解包到 input/gateway_packs/ICAO/（apt.dat + DSF 文本），下载内容按不可信数据处理
#   3. build_layout：apt.dat + patches/ICAO.json（没有就不用补丁）→ web/data/layout_ICAO.json
#   4. build_prep：离线静态预处理 → web/data/prep_ICAO.json
#   5. 有航班数据（web/data/flights_ICAO.json）就跑质检 qa.mjs 与机头方向检查
set -euo pipefail
ICAO="${1:?用法: tools/add_airport.sh ICAO}"
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
META="$ROOT/../xplane_gateway_20261129/meta/$ICAO.json"
PACK="$ROOT/input/gateway_packs/$ICAO.scenery.json"
cd "$ROOT"

if [ ! -s "$PACK" ]; then
  [ -f "$META" ] || { echo "没有 $META：这个机场不在全量拉取清单里" >&2; exit 1; }
  ID=$(python3 -I -c "import json,sys;print(json.load(open(sys.argv[1]))['recommended'])" "$META")
  echo "拉取 Gateway 场景包 $ICAO（scenery $ID）"
  curl -sS --max-time 180 -o "$PACK" "https://gateway.x-plane.com/apiv1/scenery/$ID"
fi
python3 -I tools/unpack_gateway_pack.py "$PACK" "input/gateway_packs/$ICAO" > /dev/null

PATCH="patches/$ICAO.json"; [ -f "$PATCH" ] || PATCH="-"
python3 -I tools/build_layout.py "input/gateway_packs/$ICAO/$ICAO.dat" "$PATCH" "web/data/layout_$ICAO.json" | tail -1
node tools/build_prep.mjs "$ICAO"

if [ -f "web/data/flights_$ICAO.json" ]; then
  node tools/qa.mjs "$ICAO" --top 3
  node tools/check_heading.mjs "$ICAO"
else
  echo "没有 web/data/flights_$ICAO.json，跳过质检"
fi
