from pathlib import Path
from fastapi import FastAPI
from fastapi.responses import FileResponse
from fastapi.staticfiles import StaticFiles
import json
ROOT=Path(__file__).resolve().parents[1];WEB=ROOT/"web"
app=FastAPI(title="GeoClimate Urban")
app.mount("/data",StaticFiles(directory=WEB/"data"),name="data")
@app.get("/")
def home():return FileResponse(WEB/"index.html")
@app.get("/api/catalog")
def catalog():
    p=WEB/"data"/"catalog.json"
    return json.loads(p.read_text()) if p.exists() else []
