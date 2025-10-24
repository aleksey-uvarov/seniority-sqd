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
    -v "${PWD}:/workspace" \
    -e PYTHONPATH=/workspace \
    --name sqd-dev \
    sqd-sim-env \
    jupyter lab --ip=0.0.0.0 --no-browser --allow-root
```

Notes: 
- The `-v "${PWD}:/workspace"` flag mounts your current directory to `/workspace` in the container.
- The `-e PYTHONPATH=/workspace` sets the Python path to include your project files.
- The `-p 8888:8888` exposes the JupyterLab port.
- Use docker logs sqd-dev to get the Jupyter token URL.

- In VS Code, open your notebook → Select Kernel → Existing Jupyter Server → paste the URL from the logs.

### 3 (if you want to go further than just using Jupyter). Configure VS Code to Use Docker Python Interpreter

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
