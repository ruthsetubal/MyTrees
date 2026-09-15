import urllib.request
import urllib.parse
import json
import ssl

def fetch_papers_from_keywords(keywords_list, taxa_list):
    papers = []
    ctx = ssl.create_default_context()
    ctx.check_hostname = False
    ctx.verify_mode = ssl.CERT_NONE

    query_parts = []
    if keywords_list:
        clean_kw = [k.strip() for k in keywords_list if len(k.strip()) > 2]
        if clean_kw:
            kw_str = " OR ".join([f'"{k}"' for k in clean_kw])
            query_parts.append(f"({kw_str})")
    
    if taxa_list:
        clean_tx = [t for t in taxa_list if len(t) >= 4 and not t.lower().startswith('seq') and 'outgroup' not in t.lower()]
        if clean_tx:
            tx_str = " OR ".join([f'"{t}"' for t in clean_tx])
            query_parts.append(f"({tx_str})")

    if not query_parts:
        query_parts.append("phylogeny")

    query_str = " AND ".join(query_parts)
    print("Query String:", query_str)
    query = urllib.parse.quote(query_str)
    url = f"https://www.ebi.ac.uk/europepmc/webservices/rest/search?query={query}&format=json&resultType=core"
    try:
        req = urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0'})
        with urllib.request.urlopen(req, timeout=5, context=ctx) as response:
            data = json.loads(response.read().decode())
            results = data.get('resultList', {}).get('result', [])
            print("Number of results found:", len(results))
            if results:
                for paper in results[:2]:
                    print("-", paper.get('title'))
    except Exception as e:
        print("EuropePMC fetch error:", e)

fetch_papers_from_keywords(["phylogeny"], ["Tursiops truncatus", "Delphinapterus leucas"])
