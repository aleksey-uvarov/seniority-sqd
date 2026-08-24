# Quantum Simulation Environment (Dockerized)

This repository contains tools for quantum chemistry and quantum simulation, with support for:
- FCIDUMP Hamiltonians
- Seniority-based configuration interaction (SQD)
- Utilities for visualization and analysis
- Dockerized environment with **NumPy, SciPy, Matplotlib, Seaborn, and Qiskit**


## 🍎 Native macOS Setup (uv)

If you'd rather not run Docker, `pyproject.toml` at the repo root defines a
[uv](https://docs.astral.sh/uv/) project with the same Python dependencies as
`env/Dockerfile` (numpy, scipy, pyscf, ffsim, openfermion, qiskit, jupyterlab,
etc.), pinned to Python 3.11+.

```bash
brew install uv          # if you don't have it
uv sync                  # creates .venv/ and installs everything from PyPI
```

**PyCI needs one extra step.** It has no macOS wheels on PyPI (only
manylinux/musllinux), so `uv sync` can't install it — it must be built from
source, the same way `env/Dockerfile` does (`git clone` + `make` + install).
Two macOS-specific compiler issues also need working around (see comments in
the script for details: a real `uint64_t`/`unsigned long` type mismatch
under Apple's libc++, and a newer-clang incompatibility with PyCI's custom
sort iterator that Homebrew's GCC doesn't hit). Run:

```bash
brew install gcc         # if you don't have it — used only to build PyCI
./env/install_pyci_macos.sh
```

This clones PyCI into `.pyci-build/` (gitignored), patches and builds it
with `gcc-16`, and installs it into `.venv`. **Re-run it after every
`uv sync`** — since PyCI isn't a declared PyPI dependency, `uv sync` treats
it as extraneous and uninstalls it.

Then use `.venv/bin/python3` (or `uv run python3 ...`, `source .venv/bin/activate`)
in place of `/usr/bin/python3` throughout this doc and the main README.

## 🐳 Docker Setup

### 0. Option: VS Code Dev Container (recommended)

The repo root has `.devcontainer/devcontainer.json`, which builds this same `Dockerfile`, mounts the repo at `/workspace`, sets `PYTHONPATH`, sizes memory/shm per the [Memory & shared-memory sizing](#-memory--shared-memory-sizing) section below, and installs the `claude` CLI.

1. Install the **Dev Containers** extension in VS Code.
2. `Ctrl+Shift+P` → **Dev Containers: Reopen in Container**.
3. First time only: run `claude login` inside the container's integrated terminal. Credentials are stored in a named Docker volume (not your host `~/.claude`), so they persist across rebuilds — you only need to log in once.

If `claude` still can't authenticate, it's almost always one of:
- **Stale/no credentials** — rerun `claude login`.
- **Corporate proxy/VPN/firewall** blocking `api.anthropic.com` or `claude.ai` from inside Docker's network. Test with `curl -I https://api.anthropic.com` inside the container; if that fails, the host's proxy needs to be passed through (`HTTP_PROXY`/`HTTPS_PROXY` build args or `containerEnv` entries), not something fixable from inside the container alone.

Skip to Section 1 below if you'd rather build/run the container manually instead.

### 1. Build the Docker Image
From the project root, run:

```powershell# PowerShell (Windows)
docker build -t sqd-sim-env ./env
```
```bash

# Linux/macOS
docker build -t sqd-sim-env ./env
```


### 2. Run a Container

This setup ensures that your VS Code notebooks can connect to the container kernel, with your repo files correctly recognized by Python.

#### Windows (PowerShell)
```powershell
# Start the container with JupyterLab and PYTHONPATH
docker run -d -p 8888:8888 `
    --shm-size=2g `
    --memory=16g `
    --memory-swap=20g `
    -v "${PWD}:/workspace" `
    -e PYTHONPATH=/workspace `
    --name sqd-dev `
    sqd-sim-env `
    jupyter lab --ip=0.0.0.0 --no-browser --allow-root
```

#### Linux/macOS (Bash)
```bash
# Start the container with JupyterLab and PYTHONPATH
docker run -d -p 8888:8888 \
    --shm-size=2g \
    --memory=16g \
    --memory-swap=20g \
    -v "${PWD}:/workspace" \
    -e PYTHONPATH=/workspace \
    --name sqd-dev \
    sqd-sim-env \
    jupyter lab --ip=0.0.0.0 --no-browser --allow-root
```

**Notes:**
- `-v "${PWD}:/workspace"` mounts your current directory to `/workspace` in the container.
- `-e PYTHONPATH=/workspace` sets the Python path to include your project files.
- `-p 8888:8888` exposes the JupyterLab port.
- `--shm-size=2g` increases shared memory to 2GB (required for multiprocessing/joblib).
- `--memory=16g` / `--memory-swap=20g` set the container memory limit — see [Memory & shared-memory sizing](#-memory--shared-memory-sizing) for why.
- Use `docker logs sqd-dev` to get the Jupyter token URL.
- In VS Code, open your notebook → Select Kernel → Existing Jupyter Server → paste the URL from the logs.

### 3. Restart an Existing Container

If you've already created the container and just need to start it again:

```powershell
docker start sqd-dev
```

> ⚠️ **Note:** Memory settings (`--shm-size`, `--memory`) are set at container creation time and cannot be changed afterward. If you need different settings, you must recreate the container (see Troubleshooting section).

### 4. Configure VS Code to Use Docker Python Interpreter (Optional)

If you want to go further than just using Jupyter:

1. **Install the Dev Containers extension** in VS Code:
   - Open Extensions (`Ctrl+Shift+X` / `Cmd+Shift+X`)
   - Search for "Dev Containers" (`ms-vscode-remote.remote-containers`)
   - Install it

2. **Attach VS Code to the container**:
   - Press `F1` or `Ctrl+Shift+P` / `Cmd+Shift+P`
   - Type "Dev Containers: Attach to Running Container"
   - Select your running container (`sqd-dev`)
   - VS Code will reopen connected to the container

3. **Open your workspace folder**:
   - In the container VS Code window: File → Open Folder
   - Navigate to `/workspace`
   - Click OK

4. **Select the Python interpreter**:
   - Press `F1` or `Ctrl+Shift+P` / `Cmd+Shift+P`
   - Type "Python: Select Interpreter"
   - Choose `/usr/bin/python3`


## 🔧 Troubleshooting

### Container crashes during parallel/multiprocessing jobs (e.g., joblib)

Docker containers default to only 64MB of shared memory (`/dev/shm`), but Python's multiprocessing relies heavily on shared memory. This causes silent crashes.

**Solution:** Recreate the container with proper memory settings:

```powershell
# Stop and remove the old container
docker stop sqd-dev
docker rm sqd-dev

# Recreate with memory settings (use the docker run command from Section 2)
```

**Diagnostic commands** (run inside container or notebook):
```python
# Check shared memory size
!df -h /dev/shm

# Check total memory available
!free -h
```

### 📈 Memory & shared-memory sizing

Jobs with `seniority=2` and `shots=10M` have been observed getting SIGKILL'd (OOM) under ~12GB RAM / 3GB swap. 16GB+ is needed for comfortable parallel execution — that's what `.devcontainer/devcontainer.json`'s `runArgs` and the `docker run` command in Section 2 both use (`--shm-size=2g --memory=16g --memory-swap=20g`; bump higher if you still see OOM kills).

> ⚠️ For a manually-created container (Section 2/3), these settings are fixed at creation time — recreate the container to change them (see above). For the dev container, edit `runArgs` in `devcontainer.json` and **Dev Containers: Rebuild Container**. On Docker Desktop, the *host's* total memory budget is set separately under Settings → Resources → Memory.

Already-applied job-level optimizations (see `experiments/parameter_sweep_naive_grid_search.py`): joblib capped at 5GB/worker, temp folder on `/tmp/joblib` with cleanup, 2GB max memmapping threshold, limited pre-dispatch, and crash recovery so a killed sweep resumes rather than restarting.

**If you still can't get enough memory**, split the sweep into batches by shot count — the script skips already-completed jobs on rerun:
```bash
# Batch 1: low memory
--shots "1000,10000,100000,1000000"
# Batch 2: higher memory, after batch 1 completes
--shots "10000000" --max-seniority "0,2"
# Batch 3: highest memory
--shots "10000000" --max-seniority "4,6"
```

For long-running parameter sweeps, running directly from Python avoids Jupyter's subprocess overhead:

```bash
# Inside the container
cd /workspace/experiments
python3 parameter_sweep_naive_grid_search.py \
    --molecule-input /workspace/hamiltonians/ \
    --sample-only \
    --output-dir /workspace/experiments/results/ \
    --n-jobs 2
```

### 🧹 Purge Docker Images & Free Memory
If you need to free disk space and memory by removing all Docker containers and images:
```powershell
# PowerShell (Windows)
docker stop $(docker ps -aq)
docker rm -f $(docker ps -aq)
docker rmi -f $(docker images -aq)
docker system prune -a --volumes -f
```
```bash
# Linux/macOS
docker stop $(docker ps -aq)
docker rm -f $(docker ps -aq)
docker rmi -f $(docker images -aq)
docker system prune -a --volumes -f
```
⚠️ Warning: This will delete all Docker containers, images, volumes, and networks from your system.

✅ Notes
All project scripts (e.g. main.py, sqd.py) are available in /workspace inside the container.
