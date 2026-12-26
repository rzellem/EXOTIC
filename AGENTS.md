# EXOTIC repository instructions

## Keep the Windows hybrid4 DLL current

- Rebuild the bundled x64 DLL when changing hybrid4 C++ sources, headers, the
  native ABI, or Windows compiler options. Follow the [maintainer build
  instructions](scripts/README.md#rebuild-the-windows-hybrid4-dll) and keep the
  DLL and `build_info.json` with the source changes. Windows users load this
  binary directly from the checkout or wheel.

## Provide prebuilt Windows dependency wheels

- Keep compatible UltraNest wheels in `wheelhouse/` for standard Windows x64
  CPython 3.12, 3.13, and 3.14 so users can install EXOTIC without Visual Studio
  C++ Build Tools. Keep the Windows x64 SEP wheel for Python 3.14 while PyPI
  has no compatible wheel. See the [Windows wheelhouse notes](wheelhouse/README.md).
- When changing these dependencies or the Windows install procedure, verify
  that pip selects a compatible wheel for each supported Python version on a
  clean install. Include the TransitLab pre-release installer when checking
  how Windows users receive the wheels.

## Keep the Colab wheel current

- Whenever you change EXOTIC Python code, native code, or packaging inputs used
  by Colab, rebuild the Linux x86-64 EXOTIC wheel from that same revision before
  handing off the change. A source-only update leaves Colab on the previous
  wheel. Notebook, documentation, and test-only edits need no rebuild unless
  they also change the installed package.
- Follow the [Colab build instructions](scripts/README.md#prebuilt-colab-wheels).
  Update the EXOTIC wheel, `wheelhouse/colab/index.json`, and
  `wheelhouse/colab/requirements.txt` together. Remove the superseded EXOTIC
  wheel and keep the tested dependency wheels when their versions still satisfy
  the new build.
- Run `python -m pytest -q tests/test_colab_wheelhouse.py` and check that the
  manifest selects the rebuilt wheel and that its installed version identifies
  the source revision. Report the build version and any verification you could
  not run.
- Keep the wheel and manifest updates with the source changes. A rebuild does
  not authorize a push or a release. Push only when the user specifically asks.

## Keep SciPy out of the code

This is an explicit user instruction from 2026-12-13.

- Do not import SciPy, add it as a dependency, or use a backend that loads
  it indirectly. Replace existing SciPy imports when working on those paths.
- Use the project's own numerical routines, NumPy or supported native code.
  Check the affected paths with SciPy imports blocked, including worker
  processes. A local installation does not make SciPy an available runtime
  dependency.

## Keep system paths out of console output

This is an explicit user instruction from 2026-12-16. Console output is
forwarded to the web.

- Never put local or network filesystem locations in console output, web
  console messages, or logs forwarded to the web. This covers stdout, stderr,
  startup messages, warnings, errors, exceptions, and subprocess output.
- When identifying a file, show only its filename. A recognized calibration
  temperature band can be shown separately. Refer to folders by their
  purpose without printing their locations.
- Review exceptions, tracebacks, and command lines for absolute or relative
  filesystem paths before displaying or forwarding them.

## Do not use remote desktop or remote access tools

- Never use RustDesk, TeamViewer, AnyDesk, Chrome Remote Desktop (Google
  Remote Desktop), SSH, or any other remote desktop or remote access tool
  for any task. This includes opening saved connections or existing sessions,
  viewing or controlling remote desktops, reading logs or consoles, entering
  commands, transferring files, and changing session settings.
- Requests to investigate failures, inspect logs, or work on a server do not
  authorize use of these tools.
