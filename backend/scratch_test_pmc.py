import sys
import os
sys.path.append(os.path.abspath(os.path.dirname(__file__)))
from app import fetch_papers_from_keywords

papers = fetch_papers_from_keywords(["phylogeny", "evolution"], ["Homo sapiens", "Pan troglodytes"])
print("Papers found:", len(papers))
if papers:
    print(papers[0])
else:
    print("No papers found.")
