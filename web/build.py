#!/usr/bin/env python3
"""Inject data/*.json presets into web/studio_template.html -> web/studio.html"""
import json, pathlib

ROOT = pathlib.Path(__file__).resolve().parents[1]
tpl = (ROOT / "web" / "studio_template.html").read_text()
preset = json.loads((ROOT / "data" / "e46m3_stock.json").read_text())

# every preset in data/ becomes selectable in the studio: the E46 stock first,
# then other engines, then the E46 variants
presets = []
for f in sorted((ROOT / "data").glob("*.json")):
    try:
        presets.append([f.name, json.loads(f.read_text())])
    except Exception as e:  # never break the studio build on one bad file
        print("skip", f.name, e)
presets.sort(key=lambda q: (0 if q[0] == "e46m3_stock.json" else 2 if q[0].startswith("e46m3_") else 1, q[0]))

out = tpl.replace("__PRESET_JSON__", json.dumps(preset)).replace("__PRESETS_JSON__", json.dumps(presets))
(ROOT / "web" / "studio.html").write_text(out)
print("wrote", ROOT / "web" / "studio.html", len(out), "bytes,", len(presets), "presets")
