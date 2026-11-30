"""Look up candidate references on Crossref (one request every 2 s, generic user agent) and print the best match."""
import json, sys, time, urllib.parse, urllib.request

Q = [l.strip() for l in open(sys.argv[1], encoding="utf-8") if l.strip()]
out = []
for q in Q:
    url = "https://api.crossref.org/works?rows=1&query.bibliographic=" + urllib.parse.quote(q)
    req = urllib.request.Request(url, headers={"User-Agent": "reference-check/1.0"})
    try:
        it = json.load(urllib.request.urlopen(req, timeout=30))["message"]["items"][0]
        auth = "; ".join(f"{a.get('family','')}, {a.get('given','')}" for a in it.get("author", []))
        yr = (it.get("issued", {}).get("date-parts") or [[None]])[0][0]
        rec = {"query": q, "title": (it.get("title") or [""])[0], "authors": auth, "journal": (it.get("container-title") or [""])[0],
               "year": yr, "volume": it.get("volume"), "issue": it.get("issue"), "pages": it.get("page"),
               "article": it.get("article-number"), "doi": it.get("DOI"), "type": it.get("type"), "publisher": it.get("publisher")}
    except Exception as e:
        rec = {"query": q, "error": str(e)}
    out.append(rec)
    print(json.dumps(rec, ensure_ascii=False), flush=True)
    time.sleep(2)
json.dump(out, open(sys.argv[2], "w", encoding="utf-8"), indent=1, ensure_ascii=False)
