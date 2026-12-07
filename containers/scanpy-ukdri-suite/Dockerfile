# Image: docker.io/nhecker/scanpy-ukdri-suite:1.11.4-2
#
# Build and push (from the repository root):
#   docker build --platform linux/amd64 -t docker.io/nhecker/scanpy-ukdri-suite:1.11.4-2 containers/scanpy-ukdri-suite && docker push docker.io/nhecker/scanpy-ukdri-suite:1.11.4-2
#
# The pipeline's scanpy/anndata generation (docker.io/gcfntnu/scanpy:1.11.4) plus Quarto and the Python
# tools of the h5ad steps that the base does not ship. See containers/README.md for the modules using it.
#
# 1.11.4-2: 1.11.4-1 plus scikit-image 0.25.2, which sc.pp.scrublet imports for its automatic threshold
# (skimage.filters.threshold_minimum) and the base does not ship.
FROM docker.io/gcfntnu/scanpy:1.11.4@sha256:a97059ba131a56b9c0e7b8ddaf41fd7d4d781d0ebb2bd04759d7afc7973c0e44

RUN apt update

RUN wget -qO /tmp/quarto-1.9.38-linux-amd64.deb https://github.com/quarto-dev/quarto-cli/releases/download/v1.9.38/quarto-1.9.38-linux-amd64.deb && \
    apt install -y /tmp/quarto-1.9.38-linux-amd64.deb && \
    rm /tmp/quarto-1.9.38-linux-amd64.deb && \
    rm -rf /var/lib/apt/lists/*

# Every package of the base is a constraint, so the tools and their dependencies resolve against the base
# versions and none of them changes. `pip list --format=freeze`, not `pip freeze`: pip freeze lists the conda
# packages as `@ file://` URLs, which pip rejects as constraints.
RUN pip list --format=freeze > /opt/base-constraints.txt && \
    pip install --no-cache-dir -c /opt/base-constraints.txt \
        celltypist==1.6.3 \
        harmonypy==0.0.10 \
        upsetplot==0.9.0 \
        mygene==3.2.2 \
        hugo-unifier==0.3.2 \
        cosg==1.2.1 \
        liana==1.6.1 \
        pydeseq2==0.5.4 \
        papermill==2.7.0 \
        nbconvert==7.17.1 \
        gprofiler-official==1.0.0 \
        scikit-image==0.25.2

RUN python -c "import celltypist, harmonypy, upsetplot, mygene, cosg, liana, pydeseq2, papermill, gprofiler, anndata, skimage; from skimage.filters import threshold_minimum; assert anndata.__version__ == '0.12.2', anndata.__version__; assert skimage.__version__ == '0.25.2', skimage.__version__" && \
    hugo-unifier --version && \
    quarto --version
