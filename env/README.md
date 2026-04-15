# Quantum Simulation Environment (Dockerized)

This repository contains tools for quantum chemistry and quantum simulation, with support for:
- FCIDUMP Hamiltonians
- Seniority-based configuration interaction (SQD)
- Utilities for visualization and analysis
- Dockerized environment with **NumPy, SciPy, Matplotlib, Seaborn, and Qiskit**


## 🐳 Docker Setup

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
    --memory=8g `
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
    --memory=8g \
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
- `--memory=8g` sets the container memory limit to 8GB.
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
