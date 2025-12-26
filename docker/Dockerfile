# =============================================================================
# Computational Biology & AI-Driven Drug Design Platform
# =============================================================================
# Includes tools for:
# - Computational Drug Design
# - Structure Biology / Protein Structure Prediction
# - Antibody Engineering
# - Protein Drug Design
# =============================================================================

FROM nvidia/cuda:12.2.0-devel-ubuntu22.04

LABEL maintainer="CompBio Team"
LABEL description="Comprehensive platform for computational drug design and structural biology"

# Prevent interactive prompts during installation
ENV DEBIAN_FRONTEND=noninteractive
ENV TZ=UTC

# =============================================================================
# System Dependencies
# =============================================================================
RUN apt-get update && apt-get install -y --no-install-recommends \
    # Build essentials
    build-essential \
    cmake \
    git \
    wget \
    curl \
    vim \
    nano \
    htop \
    # Python
    python3.11 \
    python3.11-dev \
    python3.11-venv \
    python3-pip \
    # Scientific libraries system deps
    libopenblas-dev \
    liblapack-dev \
    libfftw3-dev \
    libgsl-dev \
    libboost-all-dev \
    libeigen3-dev \
    # Visualization
    libgl1-mesa-glx \
    libglu1-mesa \
    libxrender1 \
    libxcursor1 \
    libxft2 \
    libxinerama1 \
    xvfb \
    # Chemistry/Biology specific
    openbabel \
    libopenbabel-dev \
    pymol \
    # HDF5 for large datasets
    libhdf5-dev \
    # Image processing
    libpng-dev \
    libjpeg-dev \
    # Networking
    openssh-client \
    ca-certificates \
    # Clean up
    && apt-get clean \
    && rm -rf /var/lib/apt/lists/*

# Set Python 3.11 as default
RUN update-alternatives --install /usr/bin/python python /usr/bin/python3.11 1 \
    && update-alternatives --install /usr/bin/python3 python3 /usr/bin/python3.11 1

# =============================================================================
# Create Working Directory
# =============================================================================
WORKDIR /app

# =============================================================================
# Python Environment Setup
# =============================================================================
COPY requirements.txt /app/requirements.txt

RUN pip3 install --no-cache-dir --upgrade pip setuptools wheel \
    && pip3 install --no-cache-dir -r requirements.txt

# =============================================================================
# Install Additional ML/Scientific Packages
# =============================================================================

# Deep Learning Frameworks
RUN pip3 install --no-cache-dir \
    torch torchvision torchaudio --index-url https://download.pytorch.org/whl/cu121 \
    && pip3 install --no-cache-dir \
    tensorflow[and-cuda] \
    jax[cuda12_pip] -f https://storage.googleapis.com/jax-releases/jax_cuda_releases.html

# Protein Structure & Biology Tools
RUN pip3 install --no-cache-dir \
    biopython \
    biotite \
    prody \
    mdtraj \
    nglview \
    py3Dmol

# Molecular Dynamics & Simulation
RUN pip3 install --no-cache-dir \
    openmm \
    openmmtools \
    pdbfixer \
    parmed

# Cheminformatics
RUN pip3 install --no-cache-dir \
    rdkit \
    mordred \
    deepchem

# Graph Neural Networks for Molecules
RUN pip3 install --no-cache-dir \
    torch-geometric \
    dgl

# Antibody-specific tools
RUN pip3 install --no-cache-dir \
    abnumber \
    anarci \
    ImmuneBuilder

# =============================================================================
# Install ESMFold Dependencies (Meta's Protein Language Model)
# =============================================================================
RUN pip3 install --no-cache-dir \
    fair-esm \
    transformers \
    accelerate

# =============================================================================
# Install Additional Bioinformatics Tools
# =============================================================================

# HMMER for protein sequence analysis
RUN wget http://eddylab.org/software/hmmer/hmmer-3.4.tar.gz \
    && tar xzf hmmer-3.4.tar.gz \
    && cd hmmer-3.4 \
    && ./configure --prefix=/usr/local \
    && make && make install \
    && cd .. && rm -rf hmmer-3.4 hmmer-3.4.tar.gz

# MUSCLE for multiple sequence alignment
RUN wget https://github.com/rcedgar/muscle/releases/download/5.1.0/muscle5.1.linux_intel64 \
    -O /usr/local/bin/muscle \
    && chmod +x /usr/local/bin/muscle

# =============================================================================
# Jupyter & Visualization
# =============================================================================
RUN pip3 install --no-cache-dir \
    jupyterlab \
    jupyter-contrib-nbextensions \
    ipywidgets \
    plotly \
    bokeh \
    seaborn \
    matplotlib

# Enable Jupyter extensions
RUN jupyter contrib nbextension install --system || true

# =============================================================================
# Copy Application Code
# =============================================================================
COPY . /app

# =============================================================================
# Environment Variables
# =============================================================================
ENV PYTHONPATH=/app/src:$PYTHONPATH
ENV CUDA_VISIBLE_DEVICES=0
ENV NUMEXPR_MAX_THREADS=16

# Jupyter settings
ENV JUPYTER_ENABLE_LAB=yes

# =============================================================================
# Expose Ports
# =============================================================================
EXPOSE 8888 6006 5000

# =============================================================================
# Default Command
# =============================================================================
CMD ["jupyter", "lab", "--ip=0.0.0.0", "--port=8888", "--no-browser", "--allow-root", "--NotebookApp.token=''"]

