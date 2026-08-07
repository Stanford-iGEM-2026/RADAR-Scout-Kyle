"""Serve the built RADAR-Scout dashboard from a persistent Modal web endpoint.

    cd dashboard && npm run build         # produces dashboard/dist/
    modal deploy modal_app/serve_dashboard.py   # -> public https://<ws>--radar-scout-dashboard-serve.modal.run
    modal app stop radar-scout-dashboard  # take it down

Static SPA (no server-side routing): the whole dist/ tree — index.html, the JS/CSS
bundle, and data/*.json — is baked into the image and served as static files.
"""

import modal

app = modal.App("radar-scout-dashboard")

image = (
    modal.Image.debian_slim(python_version="3.11")
    .pip_install("fastapi[standard]==0.115.0")
    .add_local_dir("dashboard/dist", remote_path="/dist")
)


@app.function(image=image)   # scale-to-zero: only runs (and bills) when the URL is hit
@modal.asgi_app()
def serve():
    from fastapi import FastAPI
    from fastapi.staticfiles import StaticFiles

    web = FastAPI(title="RADAR-Scout")
    # html=True serves index.html at "/" and for directory requests
    web.mount("/", StaticFiles(directory="/dist", html=True), name="dashboard")
    return web
