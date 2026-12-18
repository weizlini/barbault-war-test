"""Build a cleaned birth-date table for Archigos 4.1 leaders using Wikidata.

Step 1: leaders with a DBpedia link -> English Wikipedia title -> Wikidata item.
Step 2: everyone else (and links whose birth year disagrees with Archigos) -> match
        against every holder of a country's head-of-state or head-of-government office
        in Wikidata: same birth year as Archigos yrborn and a shared name token; ties
        broken by the most shared tokens, then the most sitelinks, and flagged.
        (A per-name search API was tried first and was rate-limited.)

Only day-precision Wikidata dates are used. Every row records how it was matched,
and Archigos/Wikidata disagreements are flagged, never silently resolved.

Step 3: overrides.csv fixes individual matches found wrong on manual review.

Output: leader_birthdates.csv (one row per Archigos leadid).
Cache:  wikidata_cache.json (so reruns don't re-query).
"""
import json
import re
import unicodedata
import time
import urllib.parse
import urllib.request
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
ARCH = HERE.parent / "data-sets" / "archigos" / "1March_Archigos_4.1.txt"
CACHE = HERE / "wikidata_cache.json"
OUT = HERE / "leader_birthdates.csv"
UA = "research-script/0.1 (leader birth-date matching; python urllib)"
SPARQL = "https://query.wikidata.org/sparql"
API = "https://www.wikidata.org/w/api.php"

cache = json.loads(CACHE.read_text()) if CACHE.exists() else {}


def http_json(url, data=None, tries=5):
    for i in range(tries):
        try:
            req = urllib.request.Request(url, data=data, headers={"User-Agent": UA, "Accept": "application/sparql-results+json"})
            with urllib.request.urlopen(req, timeout=90) as r:
                return json.loads(r.read().decode("utf-8"))
        except Exception as e:  # noqa: BLE001
            wait = 5 * (i + 1)
            print(f"  retry {i + 1} after error: {e}; waiting {wait}s")
            time.sleep(wait)
    raise RuntimeError(f"failed: {url[:120]}")


def sparql(q):
    key = "sparql:" + q
    if key not in cache:
        data = urllib.parse.urlencode({"query": q, "format": "json"}).encode()
        cache[key] = http_json(SPARQL, data=data)["results"]["bindings"]
        time.sleep(1)
    return cache[key]


def api(params):
    params = {**params, "format": "json"}
    url = API + "?" + urllib.parse.urlencode(params)
    if url not in cache:
        cache[url] = http_json(url)
        time.sleep(0.3)
    return cache[url]


def item_facts(qids):
    """Day-precision birth dates (all best-rank values), label, sitelinks, has P39."""
    out = {}
    qids = sorted(set(qids))
    for i in range(0, len(qids), 150):
        vals = " ".join(f"wd:{q}" for q in qids[i:i + 150])
        rows = sparql(f"""
SELECT ?item ?label ?dob ?prec ?links ?pos WHERE {{
  VALUES ?item {{ {vals} }}
  OPTIONAL {{ ?item p:P569 ?st . ?st a wikibase:BestRank ; psv:P569 [ wikibase:timeValue ?dob ; wikibase:timePrecision ?prec ] . }}
  OPTIONAL {{ ?item wikibase:sitelinks ?links . }}
  OPTIONAL {{ ?item rdfs:label ?label FILTER(lang(?label) = "en") }}
  BIND(EXISTS {{ ?item wdt:P39 [] }} AS ?pos)
}}""")
        for r in rows:
            q = r["item"]["value"].rsplit("/", 1)[1]
            f = out.setdefault(q, {"label": None, "dobs": set(), "coarse": set(), "links": 0, "pos": False})
            f["label"] = r.get("label", {}).get("value", f["label"])
            f["links"] = int(r.get("links", {}).get("value", 0))
            f["pos"] = r.get("pos", {}).get("value") == "true"
            if "dob" in r:
                d = r["dob"]["value"][:10].lstrip("+")
                (f["dobs"] if int(r["prec"]["value"]) >= 11 else f["coarse"]).add(d)
    return out


def title_from_uri(uri):
    t = urllib.parse.unquote(uri.rsplit("/resource/", 1)[1])
    return "https://en.wikipedia.org/wiki/" + urllib.parse.quote(t, safe="_(),'!:-.~*&$;@=+")


def qids_from_titles(uris):
    m = {}
    arts = {u: title_from_uri(u) for u in uris}
    items = list(arts.items())
    for i in range(0, len(items), 150):
        vals = " ".join(f"<{a}>" for _, a in items[i:i + 150])
        rows = sparql(f"SELECT ?a ?item WHERE {{ VALUES ?a {{ {vals} }} ?a schema:about ?item . }}")
        hit = {r["a"]["value"]: r["item"]["value"].rsplit("/", 1)[1] for r in rows}
        for u, a in items[i:i + 150]:
            if a in hit:
                m[u] = hit[a]
    return m


STOP = {"bin", "ibn", "abd", "abdul", "del", "von", "van", "der", "des", "los", "las", "y",
        "sultan", "king", "emir", "shah", "sheikh", "sheik", "prince", "general", "sir", "lord",
        "the", "and", "san", "santa", "don"}


def norm_tokens(s):
    s = unicodedata.normalize("NFKD", str(s)).encode("ascii", "ignore").decode().lower()
    return {t for t in re.split(r"[^a-z]+", s) if len(t) >= 3 and t not in STOP}


def key_tokens(name):
    """Surname-like tokens: the part before a comma, else every word but the first."""
    name = str(name)
    if "," in name:
        part = name.split(",", 1)[0]
    else:
        words = name.split()
        part = " ".join(words[1:]) if len(words) > 1 else name
    return norm_tokens(part) or norm_tokens(name)


def office_holders():
    """Everyone who held a head-of-state or head-of-government office of a country."""
    offices = sparql("""
SELECT DISTINCT ?office ?country WHERE {
  VALUES ?t { wd:Q6256 wd:Q3624078 wd:Q3024240 wd:Q7275 wd:Q417175 wd:Q1250464 wd:Q1763527 }
  ?country wdt:P31 ?t .
  ?country wdt:P1906|wdt:P1313 ?office .
}""")
    office_country = {}
    for r in offices:
        office_country.setdefault(r["office"]["value"].rsplit("/", 1)[1], set()).add(r["country"]["value"].rsplit("/", 1)[1])
    offices = sorted(office_country)
    holders = {}
    for i in range(0, len(offices), 40):
        vals = " ".join(f"wd:{q}" for q in offices[i:i + 40])
        rows = sparql(f"""
SELECT DISTINCT ?item ?office WHERE {{
  VALUES ?office {{ {vals} }}
  ?item wdt:P39 ?office ; wdt:P31 wd:Q5 .
}}""")
        for r in rows:
            q = r["item"]["value"].rsplit("/", 1)[1]
            holders.setdefault(q, set()).add(r["office"]["value"].rsplit("/", 1)[1])
    print(f"  {len(offices)} offices, {len(holders)} office holders")
    names = {}
    qs = sorted(holders)
    for i in range(0, len(qs), 300):
        vals = " ".join(f"wd:{q}" for q in qs[i:i + 300])
        rows = sparql(f"""
SELECT ?item ?n WHERE {{
  VALUES ?item {{ {vals} }}
  {{ ?item rdfs:label ?n }} UNION {{ ?item skos:altLabel ?n }}
  FILTER(lang(?n) IN ("en", "fr", "es", "de", "pt", "it"))
}}""")
        for r in rows:
            q = r["item"]["value"].rsplit("/", 1)[1]
            names.setdefault(q, set()).update(norm_tokens(r["n"]["value"]))
    countries = {q: set().union(*(office_country[o] for o in offs)) for q, offs in holders.items()}
    return holders, names, countries


def main():
    d = pd.read_csv(ARCH, sep="\t", encoding="latin-1")
    lead = (d.sort_values("startdate")
             .groupby("leadid")
             .agg(leader=("leader", "first"), idacr=("idacr", "first"), yrborn=("yrborn", "first"),
                  archigos_borndate=("borndate", "first"), dbpedia_uri=("dbpedia.uri", "first"),
                  first_start=("startdate", "first"))
             .reset_index())
    lead["archigos_borndate"] = lead.archigos_borndate.where(lead.archigos_borndate.ne("NA"))
    print(f"{len(lead)} leaders; {lead.dbpedia_uri.notna().sum()} with DBpedia links")

    # Step 1: via Wikipedia links
    uri_map = qids_from_titles(lead.dbpedia_uri.dropna().unique().tolist())
    lead["qid"] = lead.dbpedia_uri.map(uri_map)
    lead["match_method"] = lead.qid.notna().map({True: "wikipedia_link", False: None})
    print(f"step 1 matched {lead.qid.notna().sum()}")
    CACHE.write_text(json.dumps(cache))

    # Step 2: office-holder matching for the rest (and for links whose year disagrees)
    facts = item_facts(lead.qid.dropna())
    lead["n_candidates"] = pd.NA
    lead["link_qid_rejected"] = None
    lead["alt_candidates"] = None
    lead["country_check"] = None
    for i, r in lead.iterrows():
        if pd.notna(r.qid):
            f = facts.get(r.qid)
            yrs = {int(x[:4]) for x in (f["dobs"] | f["coarse"])} if f else set()
            if not (yrs and int(r.yrborn) in yrs):
                lead.at[i, "link_qid_rejected"] = r.qid
    holders, names, countries = office_holders()
    # Learn which Wikidata countries correspond to each Archigos country code from the
    # leaders already matched through their Wikipedia links.
    from collections import Counter
    cmap = {}
    for _, r in lead[lead.qid.notna() & lead.link_qid_rejected.isna()].iterrows():
        for c in countries.get(r.qid, ()):
            cmap.setdefault(r.idacr, Counter())[c] += 1
    cmap = {k: {c for c, n in v.items() if n >= 2 or n == max(v.values())} for k, v in cmap.items()}
    CACHE.write_text(json.dumps(cache))
    hf = item_facts(list(holders))
    CACHE.write_text(json.dumps(cache))
    by_year = {}
    for q, f in hf.items():
        for y in {int(x[:4]) for x in f["dobs"] | f["coarse"]}:
            by_year.setdefault(y, []).append(q)
    for i, r in lead.iterrows():
        if pd.notna(r.qid) and pd.isna(r.link_qid_rejected):
            continue
        toks = norm_tokens(r.leader)
        keys = key_tokens(r.leader)
        allowed = cmap.get(r.idacr)
        lead.at[i, "country_check"] = allowed is not None
        a_date = pd.to_datetime(r.archigos_borndate, errors="coerce") if isinstance(r.archigos_borndate, str) else pd.NaT
        scored = []
        for q in by_year.get(int(r.yrborn), []):
            if allowed is not None and not (countries.get(q, set()) & allowed):
                continue
            nm = names.get(q, set())
            if not (keys & nm):
                continue
            dist = 0
            if pd.notna(a_date) and len(hf[q]["dobs"]) >= 1:
                dist = min(abs((pd.Timestamp(x) - a_date).days) for x in hf[q]["dobs"])
            scored.append((len(keys & nm), len(toks & nm), -dist, hf[q]["links"], q))
        scored.sort(reverse=True)
        top = [x for x in scored if x[:3] == scored[0][:3]] if scored else []
        lead.at[i, "n_candidates"] = len(top)
        if top:
            best = top[0][-1]
            lead.at[i, "qid"] = best
            lead.at[i, "match_method"] = "office_holder" + ("" if len(top) == 1 else "_ambiguous")
            lead.at[i, "alt_candidates"] = ";".join(f"{x[-1]}:{hf[x[-1]]['label']}" for x in scored[1:4])
            facts[best] = hf[best]
        else:
            lead.at[i, "qid"] = None
            lead.at[i, "match_method"] = "unmatched"

    # Manual overrides, each with a written reason (overrides.csv)
    ov = pd.read_csv(HERE / "overrides.csv")
    of = item_facts(ov.qid.tolist())
    for _, o in ov.iterrows():
        m = (lead.leader == o.leader) & (lead.idacr == o.idacr)
        assert m.sum() == 1, f"override matches {m.sum()} rows: {o.leader}"
        lead.loc[m, ["qid", "match_method"]] = [o.qid, "manual_override"]
        facts[o.qid] = of[o.qid]

    # Assemble
    rows = []
    for _, r in lead.iterrows():
        f = facts.get(r.qid) if pd.notna(r.qid) else None
        dobs = sorted(f["dobs"]) if f else []
        wd = dobs[0] if len(dobs) == 1 else None
        a = r.archigos_borndate if isinstance(r.archigos_borndate, str) else None
        flags = []
        if len(dobs) > 1:
            flags.append("wikidata_multiple_dates")
        if f and not dobs and f["coarse"]:
            flags.append("wikidata_not_day_precision")
        if str(r.match_method).startswith("office_holder") and r.get("country_check") is not None and not bool(r.get("country_check")):
            flags.append("no_country_check")
        if r.match_method == "office_holder_ambiguous":
            flags.append("ambiguous_name_match")
        gap = None
        if wd and a and wd != a:
            flags.append("archigos_wikidata_disagree")
            ad = pd.to_datetime(a, errors="coerce")
            gap = int(abs((pd.Timestamp(wd) - ad).days)) if pd.notna(ad) else None
        if wd and int(wd[:4]) != int(r.yrborn) and r.match_method != "manual_override":
            flags.append("year_differs_from_archigos_yrborn")
        final, src = (wd, "wikidata") if wd else ((a, "archigos") if a else (None, None))
        rows.append({**r.drop(labels=["dbpedia_uri"]).to_dict(),
                     "wikidata_label": f["label"] if f else None,
                     "wikidata_borndate": wd or (";".join(dobs) if dobs else None),
                     "disagree_days": gap, "final_borndate": final, "final_source": src, "flags": ";".join(flags)})
    out = pd.DataFrame(rows)
    out.to_csv(OUT, index=False)
    print(out.match_method.value_counts(dropna=False).to_string())
    print(out.final_source.value_counts(dropna=False).to_string())
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
