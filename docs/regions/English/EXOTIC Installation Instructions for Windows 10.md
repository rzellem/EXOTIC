# Install EXOTIC on Windows

EXOTIC requires **Python 3.12 or newer**. The repository includes Windows x64
builds of the hybrid4 backend and its dependency wheels. EXOTIC automatically
loads the bundled DLL and the companion Microsoft runtime DLLs from the
extracted folder. Standard x64 Python is sufficient for this native setup.
UltraNest wheels are available for CPython 3.12, 3.13, and 3.14, plus a SEP
wheel for 3.14.
The instructions below use the latest Python 3.14 maintenance release.
See the [wheelhouse README](../../../wheelhouse/README.md) for details.

## Create a Python environment

If you already use Anaconda or Miniconda, run the following in Anaconda Prompt,
one command at a time. Wait for `conda create` to finish before activating.

```bat
conda create -n exotic python=3.14 pip
conda activate exotic
```

Once the prompt shows `(exotic)`, continue to
[Install and launch EXOTIC](#install-and-launch-exotic).

### Python install manager

Install the [Python install manager](https://www.python.org/downloads/windows/)
if you do not already have it. Open **Command Prompt** and install or update the
standard x64 Python 3.14 runtime:

```bat
pymanager install --update 3.14-64
```

This selects the latest 3.14 maintenance release rather than whichever Python
major/minor release is newest. `pymanager` selects the install manager even when
the older `py` launcher is also installed. You can alternatively install the
latest 3.14 **Windows installer (64-bit)** from
[Python's release list](https://www.python.org/downloads/windows/).

Create a dedicated environment and activate it:

```bat
pymanager exec -V:3.14-64 -m venv "%USERPROFILE%\.venvs\exotic314"
"%USERPROFILE%\.venvs\exotic314\Scripts\activate.bat"
python --version
python -m pip install --upgrade pip
```

Activating the environment makes its Python and installed commands available in
that terminal. If you used the traditional installer and older launcher, create
the environment with `py -3.14-64 -m venv "%USERPROFILE%\.venvs\exotic314"`
instead. For Python 3.12 or 3.13, replace `3.14-64` with `3.12-64` or `3.13-64`
and use a separate environment directory. The bundled wheels target standard
CPython on x64; ARM64 and free-threaded Python (`3.14t`) use different wheel tags.

## Install and launch EXOTIC

Download the [Magic branch ZIP](https://github.com/rzellem/EXOTIC/archive/refs/heads/michael_fitzgeralds_wonderful_branch_of_magic.zip)
and choose **Extract All** in File Explorer. Select your **Downloads** folder
as the destination. The ZIP already contains an EXOTIC folder.

In the same prompt, with the EXOTIC environment active, run these commands one
at a time. If you extracted somewhere else, use the path to the folder that
contains `requirements.txt`, `wheelhouse`, and the `exotic` directory.

```bat
cd /d "%USERPROFILE%\Downloads\EXOTIC-michael_fitzgeralds_wonderful_branch_of_magic"
python -m pip install --find-links wheelhouse --only-binary=ultranest,sep -r requirements.txt
python -m exotic.exotic --help
```

Pip installs the dependencies and uses the bundled UltraNest and SEP wheels
when they match your Python. The `python -m exotic.exotic` command runs EXOTIC
from the extracted folder. This workflow requires no Git installation.

## Run EXOTIC again

In a new prompt, activate the same environment with `conda activate exotic` or
`"%USERPROFILE%\.venvs\exotic314\Scripts\activate.bat"`, depending on how you
created it. Return to the extracted folder. For a reduction with an existing
initialization file, run:

```bat
python -m exotic.exotic --reduce "C:\path\to\inits.json"
```

Rerun the pip install command after updating EXOTIC if the dependencies change.

The activation commands above are for Command Prompt. In PowerShell, activate
with `& "$env:USERPROFILE\.venvs\exotic314\Scripts\Activate.ps1"`. You can also
use the environment without activation or changing PowerShell execution policy:

```powershell
& "$env:USERPROFILE\.venvs\exotic314\Scripts\python.exe" -m pip install --find-links wheelhouse --only-binary=ultranest,sep -r requirements.txt
& "$env:USERPROFILE\.venvs\exotic314\Scripts\python.exe" -m exotic.exotic --help
```

The [repository README](../../../README.md) also covers Conda, Google Colab,
sample data, and optional MPI support.

See [Python's Windows guide](https://docs.python.org/3.14/using/windows.html)
for install manager, runtime selection, and virtual environment details.
