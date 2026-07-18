# Docker Memory Configuration Guide

## Current Status
- **Container Memory**: ~12GB RAM + 3GB Swap
- **Issue**: Jobs with `seniority=2` + `shots=10M` get killed (SIGKILL -9)
- **Needed**: 16-24GB for comfortable parallel execution

## How to Increase Docker Memory (on HOST machine)

### Option 1: Docker Desktop (Windows/Mac)
```bash
1. Open Docker Desktop
2. Settings (⚙️) → Resources → Memory
3. Increase to 16GB or 24GB
4. Click "Apply & Restart"
```

### Option 2: Docker Compose (if using docker-compose.yml)
Create or edit `docker-compose.yml`:
```yaml
version: '3.8'
services:
  workspace:
    build: ./env
    mem_limit: 16g
    memswap_limit: 20g
    shm_size: 2g
    volumes:
      - .:/workspace
    environment:
      - JOBLIB_TEMP_FOLDER=/tmp/joblib
```

Then restart: `docker-compose down && docker-compose up -d`

### Option 3: Docker Run Command
```bash
docker run -d \
  --name my_workspace \
  --memory=16g \
  --memory-swap=20g \
  --shm-size=2g \
  -v $(pwd):/workspace \
  -e JOBLIB_TEMP_FOLDER=/tmp/joblib \
  your-image-name
```

### Option 4: If running in Dev Container (VSCode)
Edit `.devcontainer/devcontainer.json`:
```json
{
  "runArgs": [
    "--memory=16g",
    "--memory-swap=20g",
    "--shm-size=2g"
  ]
}
```
Then: Cmd/Ctrl+Shift+P → "Rebuild Container"

## Verify New Memory Allocation
After restarting container:
```bash
free -h
# Should show ~16GB total memory
```

## Already Applied Optimizations
✅ Joblib configured with memory limits (5GB per worker)
✅ Temp folder set to /tmp/joblib with proper cleanup
✅ Max memmapping threshold: 2GB
✅ Pre-dispatch limited to prevent memory spikes
✅ Crash recovery built into sweep script

## Alternative: Split the Workload
If you can't increase Docker memory, run the sweep in batches:

### Batch 1: Low memory jobs
```bash
--shots "1000,10000,100000,1000000"
```

### Batch 2: High memory jobs (after Batch 1 completes)
```bash
--shots "10000000" --max-seniority "0,2"
```

### Batch 3: Highest memory jobs
```bash
--shots "10000000" --max-seniority "4,6"
```

The script will automatically skip completed jobs thanks to crash recovery!
