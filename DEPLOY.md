# Deploying the G-tract-AG scanner for free

**Recommended free host: Render.com.** As of 2026, Hugging Face Spaces charges
for Docker/Gradio apps (only Static Spaces are free, and this app needs a Python
backend, so Static won't work). Render still offers a genuinely free web-service
tier — no credit card — that runs the exact Dockerfile in this folder.

The one tradeoff: on the free tier the app **sleeps after 15 minutes idle** and
takes ~30-60 s to wake on the next visit. Fine for a shared research tool.

---

## Option A — Render (free, recommended)

You push the code to GitHub once, then connect Render to it.

### 1. Put the code on GitHub
1. Make a free account at https://github.com and create a new **empty** repo
   called `gtract-ag-scanner` (no README — you already have one).
2. From inside this folder, push it up:
   ```bash
   git init
   git add .
   git commit -m "G-tract-AG scanner"
   git branch -M main
   git remote add origin https://github.com/<your-github-username>/gtract-ag-scanner
   git push -u origin main
   ```
   When git asks for a password, use a **GitHub personal access token**
   (github.com/settings/tokens → "Generate new token (classic)" → check `repo`),
   not your account password. Paste it at the prompt — it stays hidden.

### 2. Deploy on Render
1. Sign up at https://render.com (you can sign in *with* your GitHub account —
   easiest, and it wires up repo access automatically). **No credit card.**
2. Click **New +** → **Blueprint**.
3. Pick your `gtract-ag-scanner` repo. Render finds `render.yaml` and shows a
   free web service. Click **Apply**.
4. Watch the build log. First build is ~3-5 min (it builds the Docker image and
   caches the dependency layer). When it says **Live**, your tool is at:
   ```
   https://gtract-ag-scanner.onrender.com
   ```
   (Render may add a random suffix; the exact URL is shown on the service page.)

That link is what you share. Click **Load PRMT5 example** to confirm it works.

### Updating later
```bash
git add . && git commit -m "update" && git push
```
Render rebuilds and redeploys automatically on every push.

---

## Option B — Hugging Face Spaces (now paid, ~$9/mo)

If you'd rather use Hugging Face and don't mind the PRO subscription, this app is
already configured as a **Docker Space** — the `Dockerfile` and the YAML
front-matter at the top of `README.md` are all it needs.

## One-time setup

1. Make a free account at https://huggingface.co and confirm your email.
2. Install the CLI and log in (creates an access token in your browser):
   ```bash
   pip install -U "huggingface_hub[cli]"
   huggingface-cli login
   ```

## Create the Space and push the code

1. Create a new Space at https://huggingface.co/new-space
   - **Owner:** your username
   - **Space name:** `repag-scanner` (or anything)
   - **SDK:** choose **Docker** → **Blank**
   - **Visibility:** Public (so others can use it) or Private
2. Push this folder to it. From inside `repag_scanner/`:
   ```bash
   git init
   git add .
   git commit -m "REPAG scanner"
   git remote add origin https://huggingface.co/spaces/<your-username>/repag-scanner
   git push --force origin main
   ```
   (Replace `<your-username>`. If the Space uses `master`, push to `master`.)

That's it. Hugging Face builds the Docker image automatically — watch the
**Building** log on the Space page. First build takes ~3-5 min (it compiles the
dependency layer once, then caches it). When it flips to **Running**, your tool
is live at:

```
https://<your-username>-repag-scanner.hf.space
```

Anyone with that URL can use it. The `Load PRMT5 example` button is the fastest
way to confirm it works.

## Updating later

Change a file, then:
```bash
git add . && git commit -m "update" && git push origin main
```
The Space rebuilds and redeploys on every push.

## Notes & limits

- **Free tier sleeps when idle** and wakes on the next visit (a few seconds'
  cold start). Fine for a shared research tool.
- **Region scans call the Ensembl REST API.** Spaces allows outbound HTTPS, so
  this works — but if the tool gets heavy traffic, add caching so you don't hit
  Ensembl's rate limits. Sequence input needs no network.
- **Input caps** (50 kb sequence / 50 kb region span) are already enforced in
  `app.py`; keep them to protect the shared instance.
- **Port:** the Dockerfile serves on `7860` and the README front-matter declares
  `app_port: 7860` — HF routes the public URL to that port. Don't change one
  without the other.

## Testing the container locally first (optional)

If you have Docker Desktop:
```bash
docker build -t repag-scanner .
docker run -p 7860:7860 repag-scanner
# open http://127.0.0.1:7860
```
This runs the exact image Hugging Face will build, so if it works here it works
there.
