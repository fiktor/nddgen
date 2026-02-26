## Dependecies installation options

The following are the dependencies needed to build and use the NDDGen project:
* `cmake`
* `python3-dev` (with Development component)
* `python3-numpy` (with NumPy component)
* `pybind11-dev`
* `catch2`

You can use one of the below installation options to satisfy them

### Ubuntu/Debian
```bash
sudo apt install cmake python3-dev python3-numpy pybind11-dev catch2
```

### venv with pip
```bash
python3 -m venv venv
source venv/bin/activate
pip install numpy pybind11
```

### miniforge3 / mamba
```bash
# Create the environment (first time)
mamba create -n genftqc numpy pybind11 catch2 cmake

# or, if reusing existing env, to update packages:
# mamba install -n genftqc numpy pybind11 catch2 cmake

# Activate the environment before running cmake
source "$(conda info --base)/etc/profile.d/conda.sh"
# Depending on the prefix used for miniforge3 this could be, e.g.
# source /home/ubuntu/.local/opt/miniforge3/etc/profile.d/conda.sh
conda activate genftqc

# If build directory already existed, --fresh ignores the cache:
cmake -S . -B build --fresh
```

If you skip the cache reset (`--fresh`), an error like the following may occur.
```
CMake Error at /usr/share/cmake-3.28/Modules/FindPackageHandleStandardArgs.cmake:230 (message):
  Could NOT find Python3 (missing: Python3_NumPy_INCLUDE_DIRS NumPy) (found
  version "3.12.3")
```
A potential cause for it is that `cmake` is reusing a cached path to Python (e.g. using system `/usr/bin/python3` instead of the version from the environment). This can be confirmed by comparing Python versions and by looking at the output of `grep "Python3_EXECUTABLE" build/CMakeCache.txt` (Does it point to system python or python from the mamba env we activated?).
The easiest way to avoid this is to delete the `build` directory, then rerun `cmake -S . -B build` or use `--fresh` flag. If that doesn't help, when creating a new issue for this consider adding the output of the following diagnostic commands to the issue:
```
echo "CONDA_PREFIX=$CONDA_PREFIX"
which -a python3
python3 -c "import sys; print(sys.executable); print(sys.version)"
python3 -c "import numpy; print(numpy.__version__); print(numpy.get_include())"
which -a cmake; cmake --version
cmake -S . -B build --fresh --debug-find-pkg=Python3
grep "Python3_EXECUTABLE" build/CMakeCache.txt
```
"Escape hatch" workaround: `cmake -S . -B build --fresh -DPython3_EXECUTABLE="$CONDA_PREFIX/bin/python3"`
