# Installing and maintaining shared pPXF on Setonix

**pawsey1308 · 18 December 2026 · release 9.6.2**

For routine commands and an SDSS fitting example, see `README_ppxf_shared_install.md`. This document records the installation under `/software/projects/pawsey1308` and the steps to reproduce it on Linux x86-64. The release is already installed. Use a fresh staging area for rebuilds.

## 1. Design and release record

D1 runs an independent Conda prefix packaged as a compressed read-only SquashFS overlay on the existing Mambaforge SIF. D2 adds a private venv or a genuine Conda prefix. Users can alternate between D1 and D2. The nGIST overlay is never mounted by this wrapper. No changes to users' login files are required.

| Component | Deployed value |
|---|---|
| Pawsey modules | `pawseyenv/2026.11 singularity/4.3.5-slurm` |
| Base image | `containers/mambaforge_latest.sif` |
| Compressed overlay | `containers/ppxf-9.6.2.sqfs` (approximately 203 MiB) |
| Prefix in container | `/ppxfenv1308` |
| Python and installer | CPython 3.11.18, pip 26.3.1 |
| Fitting | pPXF 9.6.2, CapFit 3.0.2 |
| Numerical stack | NumPy 2.4.6, SciPy 1.17.1, Astropy 8.0.3, Matplotlib 3.11.2 |
| Other tools | h5py, pandas, joblib, PyYAML, threadpoolctl, tqdm |
| Host entry point | `bin/ppxfenv1308` |
| Inside dispatcher | `ppxf/inside.sh` |
| Conda explicit specification | `ppxf/python-explicit.txt` |
| Pip versions | `ppxf/requirements.txt` |
| Tests | `ppxf/check_ppxf.py`, `ppxf/verify.slurm` |
| Production checksums | `ppxf/SHA256SUMS` |

The [versioned pPXF release](https://pypi.org/project/ppxf/9.6.2/) requires CapFit ≥3.0.0. Check the solver, LOSVD penalty and clipping defaults before comparing with nGIST's pPXF 9.4.5.

The small deployment archive `ppxf-9.6.2-deployment.tar.gz` is kept in the project's `ppxf/` directory and beside the local guides. It contains the actual wrapper source, dispatcher, version lists, checksums, test programs and two Slurm results. It excludes binaries, credentials, personal environments, galaxy data and model grids.

```text
SHA-256
archive    2afa17a0512f53ecb7eb0f8233c58ce47668ca300eb28c17aa6fd45ddf5a024c
base SIF   deb6a01c153af7c0edb702009ac1395b2543ec47a360e6922fb76eed50867c4c
overlay    b25875a9b3a16530e54dc0fef77f8089dff3db7285a73331f3ecbe6e96c3c018
```

## 2. Inspect an existing installation

```bash
module load pawseyenv/2026.11 singularity/4.3.5-slurm
B=/software/projects/pawsey1308
cd "$B"
sha256sum -c ppxf/SHA256SUMS
ls -ld bin/ppxfenv1308 containers/ppxf-9.6.2.sqfs ppxf ppxf/*
id -nG
command -v mksquashfs
```

Use the existing SIF with the recorded digest. A fresh pull of `docker://condaforge/mambaforge:latest` can change the interpreter, libraries and package manager. Protect both image files against modification by ordinary project members. The overlay is group-readable (0640), the wrapper group-executable (0750) and the support directory 2750. The parent project controls traversal. Verify the group is `pawsey1308`.

## 3. Prepare an isolated build

Check project quota, scratch availability and access to conda-forge and PyPI. Use the project's supported build resources. Keep the host prefix in staging but mount it at its final absolute path during installation. This preserves Python script shebangs and Conda prefix references.

```bash
set -eo pipefail
module load pawseyenv/2026.11 singularity/4.3.5-slurm
B=/software/projects/pawsey1308
I=$B/containers/mambaforge_latest.sif
S=$(mktemp -d "/scratch/pawsey1308/$USER/ppxf-build.XXXXXXXX")
cd "$S"
mkdir -p root/ppxfenv1308 cache home
tar -xzf "$B/ppxf/ppxf-9.6.2-deployment.tar.gz"
bash -n ppxf/ppxfenv1308
bash -n ppxf/inside.sh
bash -n ppxf/verify.slurm
```

For recovery from the local archive, substitute the uploaded archive path. Inspect the scripts before installing them. The original build used `mamba create -y -p /ppxfenv1308 python=3.11 pip` and then `python -m pip install ppxf==9.6.2 h5py pandas joblib pyyaml threadpoolctl tqdm` in that prefix. To reproduce the resolved versions use the recorded lists instead.

```bash
singularity exec --cleanenv -B "$S:/build" \
    -B "$S/root/ppxfenv1308:/ppxfenv1308" "$I" bash -ec '
    export HOME=/build/home CONDA_PKGS_DIRS=/build/cache
    mamba create -y -p /ppxfenv1308 --file /build/ppxf/python-explicit.txt
    /ppxfenv1308/bin/python -m pip install -r /build/ppxf/requirements.txt
    /ppxfenv1308/bin/python -m pip check
    /ppxfenv1308/bin/python -m pip list --format=freeze > /build/versions.txt
'
```

The explicit Conda file fixes the Linux builds and includes packaging, pip, setuptools and wheel. The pip list omits the original build-host path for packaging. The pip pins record versions without wheel hashes. Rebuilding depends on upstream availability and can change the image digest. Retain the original image for exact rollback.

## 4. Package and check the overlay

The image root must contain `ppxfenv1308/`. Keep build caches outside this tree. The deployed image used two compression workers, root ownership and the permission actions below. The command adds `-no-xattrs` to skip Lustre-specific metadata warnings seen during the original build.

```bash
cd "$S"
mksquashfs root "$S/candidate.sqfs" -noappend -processors 2 \
    -no-progress -no-xattrs -all-root \
    -action 'chmod(0755)@type(d)' \
    -action 'chmod(a+r)@type(f)' \
    -action 'chmod(a+x)@type(f)&&pathname(*/bin/*)'
unsquashfs -ll "$S/candidate.sqfs" ppxfenv1308/bin/python3.11
singularity exec --cleanenv -B "$S:/build" --overlay "$S/candidate.sqfs:ro" \
    "$I" /ppxfenv1308/bin/python -m pip check
singularity exec --cleanenv -B "$S:/build" --overlay "$S/candidate.sqfs:ro" \
    "$I" /ppxfenv1308/bin/python /build/ppxf/check_ppxf.py
```

Run numerical tests in a suitable allocation. The package path assertion in `check_ppxf.py` expects 9.6.2. For a new release update the assertion, versioned paths and scientific expectations explicitly.

## 5. Publish a fresh installation

The following block is for an empty destination with the base image already present. It stops if this installation exists. For upgrades, follow section 8. Keep `S` and `B` from the previous sections.

```bash
(
set -e
cd "$S"
for dest in "$B/ppxf" "$B/bin/ppxfenv1308" "$B/containers/ppxf-9.6.2.sqfs"
do
    if [[ -e $dest || -L $dest ]]; then
        echo "Destination occupied: $dest" >&2
        exit 1
    fi
done
install -d -g pawsey1308 -m 2750 "$B/ppxf"
install -g pawsey1308 -m 640 candidate.sqfs "$B/containers/ppxf-9.6.2.sqfs"
install -g pawsey1308 -m 640 ppxf/{inside.sh,check_ppxf.py,python-explicit.txt,requirements.txt} "$B/ppxf/"
install -g pawsey1308 -m 750 ppxf/{verify.slurm,ppxfenv1308} "$B/ppxf/"
install -g pawsey1308 -m 750 ppxf/ppxfenv1308 "$B/bin/"
cd "$B"
sha256sum containers/{ppxf-9.6.2.sqfs,mambaforge_latest.sif} bin/ppxfenv1308 \
    ppxf/{inside.sh,check_ppxf.py,python-explicit.txt,requirements.txt,verify.slurm} > ppxf/SHA256SUMS
chmod 640 ppxf/SHA256SUMS
)
```

Place both Markdown guides under `docs/` and compare their SHA-256 hashes with the originals. Archive the new build record and test outputs alongside the source scripts.

## 6. Runtime and personal extensions

The wrapper uses a clean Singularity environment, hides the normal home mount, binds the project at `/work:ro`, binds project scratch at its existing path and mounts the compressed overlay read-only. The wrapper sets a private umask and uses versioned per-user scratch directories. The read-only bind protects that container path. Normal filesystem permissions still govern other host-visible paths.

D1 activates `/ppxfenv1308`. The shell command launches Bash without user startup scripts. The dispatcher sets one thread for OpenBLAS, MKL and OpenMP, disables user-site leakage and uses headless Matplotlib. Set application-specific overrides after the wrapper with `env`.

D2 requires an existing user-owned `$B/$USER`. The wrapper mounts only that user's versioned extension directory at `/personal`. It refuses duplicate names and invalid characters. Each prefix must be used through the same container path. The two supported creation commands are

```bash
ppxfenv1308 create myvenv
ppxfenv1308 create-conda myconda
```

The first uses the shared interpreter with `venv --system-site-packages`. The second creates a real personal Conda prefix from `python-explicit.txt`. A file named `shared-ppxf.pth` adds `/ppxfenv1308/lib/python3.11/site-packages` after local packages. Python and the small Conda core are duplicated. pPXF and the large scientific libraries are inherited. Conda cannot solve against these inherited dependencies. Use `python -m pip check`, verify import paths and rerun the fits after adding packages. Recreate extensions for a new Python ABI or a new image release. Keep personal package inventories in persistent storage.

## 7. Acceptance tests and measured results

Run from writable scratch. Use fresh names when repeating the personal tests.

```bash
export PATH=/software/projects/pawsey1308/bin:$PATH
ppxfenv1308 python -m pip check
ppxfenv1308 python -c 'import os,ppxf; print(ppxf.__file__); assert not os.access("/ppxfenv1308",os.W_OK)'
for name in myvenv myconda
do
    ppxfenv1308 run "$name" python -m pip install --no-deps colorama==0.4.6
    ppxfenv1308 run "$name" python -c 'import colorama,ppxf; print(colorama.__file__,ppxf.__file__)'
    ppxfenv1308 run "$name" python -m pip check
done
ppxfenv1308 python -c 'import importlib.util; assert importlib.util.find_spec("colorama") is None'
sbatch "$B/ppxf/verify.slurm"
ngistenv1308 python -B -c 'import ppxf; print(ppxf.__version__)'
```

In an allocation repeat `ppxfenv1308 run NAME python /work/ppxf/check_ppxf.py` for both prefixes. Verify `ppxfenv1308 shell` in a terminal. Follow the user guide for the observed-spectrum example.

| Check on 18 December 2026 | Result |
|---|---|
| Base, venv and Conda | All three passed dependency and numerical checks. Both personal environments imported local colorama and shared pPXF. The base had no colorama. |
| Interactive Bash | A terminal session imported 9.6.2 and exited normally. |
| Shared image | Base prefix was not writable. Duplicate creation and an invalid path-like name were refused. |
| Job 55255792 | Two simultaneous checks on nid002605, both PASS, job COMPLETED 0:0. See `verify-55255792.log`. |
| Synthetic stellar fit | Recovered 120.0000 and 89.9971 km/s, weights 0.650001 and 0.349999. |
| Synthetic gas fit | Recovered −60.0000 and 59.9993 km/s. Line integral 1.253332. |
| SDSS job 55255897 | Step launch failed before Python due to mismatched CPU settings. |
| SDSS job 55255953 | Four CPUs specified at allocation and step. COMPLETED 0:0. NGC 3522 with E-MILES gave V = 11 and σ = 98 km/s, h3 = −0.032, h4 = 0.041, χ²/DOF = 1.005, matching the bundled output at displayed precision. See `sdss-55255953.log`. |
| Existing nGIST | Separate wrapper still imported pPXF 9.4.5. |

All executions used rhuang. Group permissions were inspected. Independent use by another account remains unverified. The test suite checks operational behaviour, artificial spectra, FITS round-trip, plotting and one upstream observed-spectrum example. It does not validate a MAUVE science configuration, a physical population recovery or every future personal dependency combination.

## 8. Upgrade and rollback

1. Keep the current image and scripts available. Record the source version, base digest, exact dependency versions and scientific settings.
2. Build a new versioned image in a fresh directory. Give its dispatcher, personal directory, scratch directory and test wrapper distinct paths. Do not change the nGIST environment.
3. Check imports, dependency resolution, template paths, ordinary and personal fits, concurrent Slurm steps and access from a second authorized project account when available.
4. Compare the numerical results and any changed solver defaults. Preserve the previous wrapper and dispatcher. Schedule the switch so queued jobs use the intended release. Publish the tested wrapper last.
5. To roll back, select the saved wrapper with its matching dispatcher, environment and personal prefix paths. Verify checksums and repeat the tests. Keep deployment records until all dependent work has been accounted for.
6. Only clear identified build scratch and disposable test prefixes after confirming the image is independent of staging. Preserve personal science data, model provenance and release records.
