import urllib.request
import json

url = "http://127.0.0.1:5000/api/build_tree"
data = {
    "inputType": "matrix",
    "taxa": ["A", "B", "C"],
    "matrix": [[0.0, 1.0, 1.0], [1.0, 0.0, 1.0], [1.0, 1.0, 0.0]],
    "outgroup": "A, B"
}

req = urllib.request.Request(url, data=json.dumps(data).encode('utf-8'), headers={'Content-Type': 'application/json'})
try:
    with urllib.request.urlopen(req) as f:
        print("Response:", f.read().decode('utf-8'))
except Exception as e:
    print("Error:", e)
