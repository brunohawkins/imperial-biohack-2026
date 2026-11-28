"""Relay a file from the Modal volume to a presigned S3 PUT URL, server to server.

For when the local uplink is too slow. Modal CPU functions need no payment method.
    modal run src/fm_run/modal_relay_upload.py --url-file <file with presigned url> --path /fm_input_focus.h5ad
"""
import modal
app = modal.App("biohack-relay")
vol = modal.Volume.from_name("biohack-data")
image = modal.Image.debian_slim(python_version="3.12").apt_install("curl")

@app.function(image=image, volumes={"/data": vol}, timeout=1800)
def relay(url: str, path: str) -> str:
    import os, subprocess
    f = "/data" + path
    size = os.path.getsize(f)
    r = subprocess.run(["curl", "-sS", "-o", "/dev/null", "-w",
                        "HTTP %{http_code}, %{size_upload} bytes in %{time_total}s",
                        "-T", f, url], capture_output=True, text=True)
    return f"local size {size}; {r.stdout} {r.stderr}".strip()

@app.local_entrypoint()
def main(url_file: str, path: str = "/fm_input_focus.h5ad"):
    print(relay.remote(open(url_file).read().strip(), path))
