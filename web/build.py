#!/usr/bin/env python3
"""Inject data/*.json presets into web/studio_template.html -> web/studio.html"""
import json, pathlib

ROOT = pathlib.Path(__file__).resolve().parents[1]
tpl = (ROOT / "web" / "studio_template.html").read_text()
preset = json.loads((ROOT / "data" / "e46m3_stock.json").read_text())
out = tpl.replace("__PRESET_JSON__", json.dumps(preset))
(ROOT / "web" / "studio.html").write_text(out)
print("wrote", ROOT / "web" / "studio.html", len(out), "bytes")
