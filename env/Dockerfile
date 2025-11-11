FROM ubuntu:22.04

# Prevent tzdata interactive prompt
ENV DEBIAN_FRONTEND=noninteractive

# Install system dependencies
RUN apt-get update && apt-get install -y \
    python3 python3-pip python3-dev build-essential \
    git wget curl vim less make gcc \
    && rm -rf /var/lib/apt/lists/*

# Upgrade pip
RUN pip3 install --upgrade pip

# Install Python packages (including PyCI dependencies)
RUN pip3 install \
    numpy scipy pytest pycodestyle pydocstyle \
    jupyterlab pyscf matplotlib ipykernel jupyter seaborn pandas scikit-learn openfermion qiskit optimparallel

# Install PyCI
RUN git clone https://github.com/theochem/pyci.git && \
    cd pyci && \
    make && \
    python3 -m pip install .

# Expose JupyterLab port
EXPOSE 8888

# Default command to launch JupyterLab
CMD ["jupyter", "lab", "--ip=0.0.0.0", "--no-browser", "--allow-root"]