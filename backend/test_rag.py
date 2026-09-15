import urllib.request
import json
import urllib.parse
import ssl

def fetch_paper(taxon):
    query = urllib.parse.quote(f"{taxon} phylogeny")
    url = f"https://www.ebi.ac.uk/europepmc/webservices/rest/search?query={query}&format=json&resultType=core"
    try:
        ctx = ssl.create_default_context()
        ctx.check_hostname = False
        ctx.verify_mode = ssl.CERT_NONE
        
        req = urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0 (Windows NT 10.0; Win64; x64)'})
        with urllib.request.urlopen(req, timeout=10, context=ctx) as response:
            data = json.loads(response.read().decode())
            results = data.get('resultList', {}).get('result', [])
            if results:
                paper = results[0]
                title = paper.get('title', 'Sem título')
                abstract = paper.get('abstractText', 'Sem resumo')
                return f"Título: {title}\nResumo: {abstract[:300]}..."
    except Exception as e:
        return f"Erro EuropePMC: {e}"
    return "Nenhum artigo."

print(fetch_paper("Drosophila melanogaster"))
