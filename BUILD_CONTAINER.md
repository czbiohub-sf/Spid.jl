# Building the SPID Singularity Container

This guide explains how to build a new Singularity container with upgraded Python packages.

## Prerequisites

- Podman or Docker installed (to build the container image first)
- Singularity installed (to convert to Singularity format)
- Root/sudo access (required for building containers)

## Build Steps

### Method 1: Build via Podman/Docker, then convert to Singularity (Recommended)

1. **Build the container image:**
   ```bash
   cd /path/to/Spid.jl
   podman build -t spid:latest .
   # Or with Docker: docker build -t spid:latest .
   ```

2. **Convert to Singularity:**
   ```bash
   # For Podman:
   singularity build spid_container.sif docker-daemon://localhost/spid:latest

   # For Docker:
   singularity build spid_container.sif docker-daemon://spid:latest
   ```

3. **Test the new container:**
   ```bash
   # Check Python packages
   singularity exec spid_container.sif pip list

   # Verify numpy version (should be 2.x)
   singularity exec spid_container.sif python3 -c "import numpy; print(numpy.__version__)"

   # Test SPID functionality
   singularity exec spid_container.sif spid.jl --help

   # Test FASTX fixes for large sequences
   singularity exec spid_container.sif julia -e "using FASTX; r = FASTA.Record(\"test\", repeat('A', 10000)); println(typeof(r.description_len))"
   # Should output: Int64 (not Int32)
   ```

### Method 2: Build directly from Singularity definition file (Recommended for HPC)

This method works best on HPC systems and doesn't require Docker/Podman:

```bash
cd /path/to/Spid.jl
singularity build spid_container.sif spid.def
```

Note: This requires root/sudo or fakeroot privileges:
```bash
# With sudo:
sudo singularity build spid_container.sif spid.def

# With fakeroot (if available):
singularity build --fakeroot spid_container.sif spid.def
```

### Method 3: Use Docker Hub (for deployment)

1. **Push to Docker Hub:**
   ```bash
   docker tag spid:latest yourusername/spid:latest
   docker push yourusername/spid:latest
   ```

2. **Build Singularity from Docker Hub:**
   ```bash
   singularity build spid_container.sif docker://yourusername/spid:latest
   ```

## Upgraded Python Packages

The following key packages have been upgraded:

- **numpy**: 1.24.2 → ≥2.0.0
- **pandas**: 2.1.4 → ≥2.2.0
- **matplotlib**: 3.6.3 → ≥3.9.0
- **scipy**: 1.11.4 → ≥1.14.0
- **scikit-learn**: 1.4.1 → ≥1.5.0

## FASTX Bug Fixes (Version 2.1)

This container includes critical bug fixes for handling very large genomic sequences (37+ million base pairs):

### Issues Fixed:
- **FASTX.Writer Truncation**: Fixed truncation of sequences longer than ~2.1 GB due to Int32 overflow
- **FASTA.Record Int32 Limits**: Upgraded identifier_len and description_len from Int32 to Int for unlimited sequence lengths
- **Performance Optimization**: Optimized FASTA writing to avoid slow line-by-line output

### Technical Details:
- Patches FASTX.jl package to use Int instead of Int32 for sequence length fields
- Replaces FASTA.Writer with manual FASTA format writing in `combine_sample_fastas`
- Enables processing of sequences > 37 million base pairs without truncation
- Maintains compatibility with all existing SPID functionality

### Files Modified:
- `src/Spid.jl`: Updated `combine_sample_fastas` function
- Container patches: `/opt/julia/packages/FASTX/*/src/fasta/record.jl` and `readrecord.jl`

## Deployment

Once built and tested, deploy the new container:

```bash
# Copy to the production location (requires appropriate permissions)
sudo cp spid_container.sif /hpc/apps/spid/master/bin/spid_container.sif

# Or create a new versioned container
sudo cp spid_container.sif /hpc/apps/spid/master/bin/spid_container_v2.sif
```

## Troubleshooting

### Build fails due to missing packages

If certain Python packages fail to install, you may need to install additional system dependencies:

```dockerfile
# Add to Dockerfile before pip install
RUN apt-get install -y build-essential python3-dev libgdal-dev
```

### Container is too large

To reduce container size:
- Remove unnecessary type-checking packages from requirements.txt
- Use `--no-cache-dir` with pip (already included)
- Consider multi-stage Docker builds

### Permission issues

Singularity containers require root/sudo for building. If you don't have root access:
- Build on a system where you have root
- Use `--fakeroot` option if available: `singularity build --fakeroot spid_container.sif docker://...`
- Contact your HPC administrator

## Notes

- The `--break-system-packages` flag is used because Debian stable uses externally-managed Python environments
- Building may take 15-30 minutes depending on your system
- The container size will be approximately 2-3 GB
