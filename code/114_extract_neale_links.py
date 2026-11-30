import html
import json
import re
from pathlib import Path

root = Path(__file__).resolve().parents[1]
p = root / "analysis_cache" / "independent_direction" / "neale_ldsc_downloads.html"
s = p.read_text(encoding="utf-8")
blocks = re.findall(r'<script type="application/json"[^>]*>(.*?)</script>', s, flags=re.S)
print("blocks", [(i, len(x)) for i, x in enumerate(blocks)])
for i, block in enumerate(blocks):
    try:
        obj = json.loads(html.unescape(block))
    except Exception as exc:
        print("bad", i, exc)
        continue
    print("block", i, "top", obj.keys())
    x = obj.get("x", {})
    print("x keys", x.keys())
    if "data" in x:
        data = x["data"]
        print("data type", type(data), "length", len(data))
        print("data preview", str(data)[:1000])
        text = json.dumps(data)
        for query in ["N95", "Menopausal and other perimenopausal disorders", "N92"]:
            pos = text.find(query)
            print(query, pos, text[pos-300:pos+800] if pos >= 0 else "")
        ids = [re.sub(r"<[^>]+>", "", z) for z in data[0]]
        for query in ["N95", "N92"]:
            if query in ids:
                k = ids.index(query)
                row = {"id": ids[k], "phenotype": data[1][k], "ldsc": data[2][k], "gwas": data[3][k]}
                print("ROW", json.dumps(row, ensure_ascii=False))

