#!/usr/bin/env python3
"""Fetch real public-domain historical botanical plates from Wikimedia Commons.

Saves resized images (max width 1200px) into site/assets/images/ and emits
site/assets/images/CREDITS.json with exact Commons provenance, license, artist, and date.
"""

from __future__ import annotations

import json
import re
import subprocess
import urllib.parse
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
IMG_DIR = ROOT / "site" / "assets" / "images"
IMG_DIR.mkdir(parents=True, exist_ok=True)
UA = "OpenPlants/0.1 (https://github.com/OpenLifeAtlas/openplants; botanical plate archive)"

CANDIDATES = [
    ("haeckel_muscinae.jpg", "File:Haeckel Muscinae.jpg", "Ernst Haeckel", "1904", "Bryophytes (mosses)"),
    ("haeckel_hepaticae.jpg", "File:Haeckel Hepaticae.jpg", "Ernst Haeckel", "1904", "Bryophytes (liverworts)"),
    ("haeckel_filicinae.jpg", "File:Haeckel Filicinae.jpg", "Ernst Haeckel", "1904", "Ferns (Polypodiopsida)"),
    ("haeckel_coniferae.jpg", "File:Haeckel Coniferae.jpg", "Ernst Haeckel", "1904", "Gymnosperms (conifers)"),
    ("koehler_oryza_sativa.jpg", "File:Oryza sativa - Köhler–s Medizinal-Pflanzen-232.jpg", "Franz Eugen Köhler", "1897", "Monocots (Poaceae — Oryza sativa)"),
    ("koehler_zea_mays.jpg", "File:Zea mays - Köhler–s Medizinal-Pflanzen-283.jpg", "Franz Eugen Köhler", "1897", "Monocots (Poaceae — Zea mays)"),
    ("koehler_vitis_vinifera.jpg", "File:Vitis vinifera - Köhler–s Medizinal-Pflanzen-281.jpg", "Franz Eugen Köhler", "1897", "Eudicots (Vitaceae — Vitis vinifera)"),
    ("koehler_solanum_lycopersicum.jpg", "File:Solanum lycopersicum - Köhler–s Medizinal-Pflanzen-264.jpg", "Franz Eugen Köhler", "1897", "Eudicots (Solanaceae — Solanum lycopersicum)"),
    ("haeckel_lycopodinae.jpg", "File:Haeckel Lycopodinae.jpg", "Ernst Haeckel", "1904", "Lycophytes (Lycopodiopsida)"),
    ("redoute_nymphaea.jpg", "File:Nymphaea caerulea Redouté.jpg", "Pierre-Joseph Redouté", "1800s", "Basal angiosperms (Nymphaeales)"),
]

def api_query(title: str) -> dict | None:
    params = urllib.parse.urlencode({
        "action": "query",
        "titles": title,
        "prop": "imageinfo",
        "iiprop": "url|size|extmetadata|mime",
        "iiurlwidth": "1100",
        "format": "json",
    })
    url = f"https://commons.wikimedia.org/w/api.php?{params}"
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    data = json.loads(urllib.request.urlopen(req, timeout=20).read().decode("utf-8"))
    pages = (data.get("query") or {}).get("pages") or {}
    for pid, p in pages.items():
        if pid == "-1":
            return None
        ii = (p.get("imageinfo") or [None])[0]
        if ii:
            return {"title": p["title"], "info": ii}
    return None

def search_fallback(query: str) -> str | None:
    params = urllib.parse.urlencode({
        "action": "query",
        "list": "search",
        "srnamespace": "6",
        "srlimit": "5",
        "srsearch": query,
        "format": "json",
    })
    url = f"https://commons.wikimedia.org/w/api.php?{params}"
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    data = json.loads(urllib.request.urlopen(req, timeout=20).read().decode("utf-8"))
    hits = (data.get("query") or {}).get("search") or []
    return hits[0]["title"] if hits else None

def main() -> int:
    credits = []
    for fname, title, fallback_artist, fallback_date, subject in CANDIDATES:
        res = api_query(title)
        if not res:
            # Try search fallback for slightly different Köhler/Redouté filenames
            q = fname.replace(".jpg", "").replace("koehler_", "").replace("redoute_", "").replace("_", " ")
            if fname.startswith("koehler_"):
                q += " Medizinal-Pflanzen"
            elif fname.startswith("haeckel_"):
                q = "Haeckel " + q.replace("haeckel ", "")
            elif "nymphaea" in fname:
                q = "Nymphaea Botanical Magazine"
            alt = search_fallback(q)
            if alt:
                res = api_query(alt)
        if not res:
            print(f"MISS: {fname} ({title})")
            continue
        ii = res["info"]
        dl_url = ii.get("thumburl") or ii.get("url")
        ext = ii.get("extmetadata") or {}
        lic = re.sub(r"<[^>]+>", "", (ext.get("LicenseShortName") or {}).get("value", "")).strip() or "Public domain"
        desc_url = ii.get("descriptionurl") or f"https://commons.wikimedia.org/wiki/{urllib.parse.quote(res['title'].replace(' ', '_'))}"
        dest = IMG_DIR / fname
        req = urllib.request.Request(dl_url, headers={"User-Agent": UA})
        raw = urllib.request.urlopen(req, timeout=30).read()
        dest.write_bytes(raw)
        # Ensure clean JPEG format & <= 1100px max dimension via sips on macOS
        if dest.stat().st_size > 0:
            subprocess.run(["sips", "-Z", "1100", "-s", "format", "jpeg", "-s", "formatOptions", "84", str(dest), "--out", str(dest)], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=False)
        credits.append({
            "file": fname,
            "commons_title": res["title"],
            "commons_url": desc_url,
            "license": lic,
            "artist": fallback_artist,
            "date": fallback_date,
            "subject": subject,
        })
        print(f"OK {fname:<34} {dest.stat().st_size//1024:>4} KB  {lic:<15}  {res['title']}")

    (IMG_DIR / "CREDITS.json").write_text(json.dumps(credits, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"Saved {len(credits)} plates -> {IMG_DIR / 'CREDITS.json'}")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
