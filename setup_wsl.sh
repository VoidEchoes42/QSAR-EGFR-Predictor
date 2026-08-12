#!/bin/bash
set -e

echo "=========================================="
echo " NGS2Struct: WSL Conda Environment Setup  "
echo "=========================================="

# Check if conda is installed
if ! command -v conda &> /dev/null; then
    echo "Conda not found. Installing Miniconda..."
    wget https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh -O miniconda.sh
    bash miniconda.sh -b -p $HOME/miniconda
    rm miniconda.sh
    
    echo "Initializing conda..."
    eval "$($HOME/miniconda/bin/conda shell.bash hook)"
    conda init
    
    echo "Miniconda installed successfully. Please restart your terminal or run 'source ~/.bashrc' after this script finishes if you want conda in your PATH."
else
    echo "Conda is already installed."
    # Ensure conda commands are available in this script
    eval "$(conda shell.bash hook)"
fi

echo "Creating the 'ngs2struct' conda environment..."
# Check if environment.yml exists
if [ -f "environment.yml" ]; then
    conda env create -f environment.yml
    
    echo "Downloading GNINA binary (not available via Conda)..."
    mkdir -p bin
    wget -qO bin/gnina https://github.com/gnina/gnina/releases/download/v1.1/gnina
    chmod +x bin/gnina
    echo "GNINA downloaded to $(pwd)/bin/gnina"
    
    echo "=========================================="
    echo " Environment setup complete!              "
    echo " To activate, run: conda activate ngs2struct "
    echo " You can run gnina using: ./bin/gnina     "
    echo "=========================================="
else
    echo "Error: environment.yml not found. Please make sure you are running this script from the NGS_project directory."
    exit 1
fi
