#FROM debian:unstable-20191118
FROM debian:stable-20251229

ENV JULIA_DEPOT_PATH=/opt/julia
RUN apt-get update && \
        apt-get install -y samtools minimap2 curl procps wget git parallel \
        python3 python3-pip python3-venv \
        build-essential python3-dev \
        libgdal-dev gdal-bin \
        libproj-dev libgeos-dev \
        libspatialindex-dev \
        libxml2-dev libxslt1-dev \
        libpq-dev \
        libzmq3-dev \
        libhdf5-dev \
        libjpeg-dev libpng-dev libfreetype6-dev

# Install Python packages
COPY requirements.txt /tmp/requirements.txt
RUN pip3 install --no-cache-dir --break-system-packages --ignore-installed -r /tmp/requirements.txt && \
    rm /tmp/requirements.txt

RUN wget https://julialang-s3.julialang.org/bin/linux/x64/1.10/julia-1.10.10-linux-x86_64.tar.gz && \
    tar xvf julia-*-linux-x86_64.tar.gz && rm julia-*.gz && \
    mv julia-* /opt/julia

ENV JULIA_PROJECT=/opt/Spid.jl
COPY src/*.jl $JULIA_PROJECT/src/
COPY Project.toml $JULIA_PROJECT/
COPY bin/spid.jl /usr/local/bin/
RUN /opt/julia/bin/julia -O3 -e 'using Pkg; Pkg.instantiate(); using Spid' && \
        # Patch FASTX Int32 bug - fix truncation of very long sequences
        sed -i 's/identifier_len::Int32/identifier_len::Int/g' /opt/julia/packages/FASTX/*/src/fasta/record.jl && \
        sed -i 's/description_len::Int32/description_len::Int/g' /opt/julia/packages/FASTX/*/src/fasta/record.jl && \
        sed -i 's/record.identifier_len = Int32(/record.identifier_len = Int(/g' /opt/julia/packages/FASTX/*/src/fasta/readrecord.jl && \
        sed -i 's/record.description_len = Int32(/record.description_len = Int(/g' /opt/julia/packages/FASTX/*/src/fasta/readrecord.jl && \
        # Remove compiled cache to force recompilation with patches
        rm -rf /opt/julia/compiled/v*/FASTX && \
        # Install and build IJulia kernel for Jupyter
        /opt/julia/bin/julia -e 'using Pkg; Pkg.add("IJulia"); Pkg.build("IJulia")' && \
        # Install IJulia kernel for system-wide Jupyter
        /opt/julia/bin/julia -e 'using IJulia; IJulia.installkernel("Julia", "--project=/opt/Spid.jl")' && \
        # Copy kernel to system-wide location so all users can access it
        mkdir -p /usr/local/share/jupyter/kernels && \
        cp -r /root/.local/share/jupyter/kernels/julia-* /usr/local/share/jupyter/kernels/ && \
        # Precompile all packages to avoid runtime compilation
        /opt/julia/bin/julia -e 'using Pkg; Pkg.precompile()' && \
        # Remove any stale pidfiles
        find /opt/julia -name "*.pidfile" -delete && \
        # change permissions AFTER installing julia packages
       chmod -R a+rw /opt/julia && \
        # Create symlink so julia is in PATH
       ln -s /opt/julia/bin/julia /usr/local/bin/julia
